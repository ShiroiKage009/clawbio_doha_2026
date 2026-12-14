"""The pure functions of the level-2 validation script (validation/litev_level2.py).

No test here opens a connection or reads a run folder: cases and cache files are synthetic
rows in the layout the script reads (a phenopacket of the Monarch phenopacket-store as
downloaded on 2026-12-06; a cached Europe PMC answer as the skill's transport writes it).
"""

from __future__ import annotations

import importlib.util
import json
import math
import sys
from pathlib import Path

import pytest
from hypothesis import example, given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parents[1]


def _load(name: str, path: Path):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


level2 = _load("litev_level2", SKILL_DIR / "validation" / "litev_level2.py")


def row(value: float, tier: str | None, line: str = "same_gene_other_patients", pmid: str = "900001") -> dict:
    return {"value": value, "tier": tier, "line": line, "sources": [{"type": "pmid", "id": pmid, "verified": True}]}


def case(name: str, gene: str, terms: list[str]) -> dict:
    return {"case_id": name, "gene_symbol": gene, "observed": [{"hpo_id": t, "hpo_label": t} for t in terms]}


# ------------------------------------------------------------------ support S


@pytest.mark.parametrize("values,expected", [([0.5, 0.5, 0.3], 0.952), ([0.2, 0.3, 0.25, 0.15], 0.659), ([0.1], 0.073)])
def test_support_of_the_three_pilot_shuffles_as_the_final_review_computed_it(values, expected):
    """Known answers from outside the repository: the final review of 2026-12-06
    (section 3.1, table of shuffled pairs) lists the row values of the three pilot
    shuffles, all supporting, and S for each: 0.952, 0.659 and 0.073."""
    assert round(level2.support([row(v, "supporting") for v in values]), 3) == expected


def test_support_takes_its_odds_from_the_tier_table_and_is_capped_at_strong():
    """PLAN.md 7.1, tier table: ln odds 0.732 (supporting), 1.464 (moderate), 2.929
    (strong). PLAN.md 7.2: all five literature lines together are capped at strong."""
    assert round(level2.support([row(1.0, "supporting")]), 3) == 0.732
    assert round(level2.support([row(1.0, "moderate")]), 3) == round(math.log(4.33), 3)
    assert round(level2.support([row(1.0, "moderate"), row(1.0, "moderate"), row(1.0, "moderate")]), 3) == 2.929
    assert level2.support([]) == 0
    assert level2.support([row(0, None), row(-1.0, "supporting", line="same_variant")]) == 0, "only rows with a value above 0 are support"


@given(st.lists(st.tuples(st.floats(0, 1) | st.just(float("nan")) | st.just(float("inf")), st.sampled_from(["supporting", "moderate", "strong", None])), max_size=12))
def test_property_support_is_finite_bounded_and_never_falls_when_a_row_is_added(pairs):
    rows = [row(v, t) for v, t in pairs]
    total = level2.support(rows)
    assert 0 <= total <= level2.LN_ODDS["strong"] and math.isfinite(total)
    assert level2.support(rows[:-1]) <= total + 1e-12
    assert level2.support(list(reversed(rows))) == pytest.approx(total)


def test_support_can_leave_out_the_rows_that_cite_the_cases_own_paper():
    rows = [row(1.0, "moderate", pmid="111"), row(0.5, "supporting", pmid="222")]
    assert level2.support(rows, without_pmid="111") == pytest.approx(0.5 * math.log(2.08))


# ------------------------------------------------------------------- shuffles


CASES = {c["case_id"]: c for c in [case("L2-A", "A", ["HP:1", "HP:2"]), case("L2-B", "B", ["HP:2", "HP:3"]), case("L2-C", "C", ["HP:1"]), case("L2-D", "D", ["HP:4"]), case("L2-E", "E", ["HP:5", "HP:3"])]}


def test_partner_is_the_first_case_from_half_the_list_away_that_shares_no_observed_term():
    """PLAN.md 9.2, skill 4 (restated 2026-12-06): 'shuffled gene-phenotype pairs whose two
    patients share no observed HPO term'. From L2-A the case half the list away is L2-C,
    which shares HP:1; the next, L2-D, shares nothing."""
    assert level2.partner_of("L2-A", CASES) == "L2-D"
    assert level2.partner_of("L2-D", CASES) == "L2-A"
    only = {"L2-A": CASES["L2-A"], "L2-C": CASES["L2-C"]}
    assert level2.partner_of("L2-A", only) is None, "no partner is better than one that shares a term"


@settings(deadline=None)
@given(st.dictionaries(st.sampled_from([f"L2-{g}" for g in "ABCDEFGH"]), st.lists(st.sampled_from([f"HP:{i}" for i in range(6)]), max_size=4), min_size=1))
def test_property_a_partner_never_shares_a_term_or_the_gene_and_does_not_depend_on_the_order_of_the_cases(terms):
    cases = {name: case(name, name[3:], t) for name, t in terms.items()}
    backwards = dict(reversed(list(cases.items())))
    for name in cases:
        partner = level2.partner_of(name, cases)
        assert partner == level2.partner_of(name, backwards)
        if partner is not None:
            assert partner != name and cases[partner]["gene_symbol"] != cases[name]["gene_symbol"]
            assert not {t["hpo_id"] for t in cases[name]["observed"]} & {t["hpo_id"] for t in cases[partner]["observed"]}


# ---------------------------------------------------------------------- cases


def packet(**changes) -> dict:
    """One phenopacket in the layout of the store (fields as downloaded 2026-12-06), with invented values."""
    descriptor = {"id": "var_x", "geneContext": {"valueId": "HGNC:99999901", "symbol": "FAKE1"},
                  "expressions": [{"syntax": "hgvs.c", "value": "NM_999999.1:c.100 + 1G>T"}, {"syntax": "hgvs.g", "value": "NC_000001.11:g.1000G>T"}, {"syntax": "hgvs.p", "value": "NP_999999.1:p.(Arg34Trp)"}],
                  "vcfRecord": {"genomeAssembly": "hg38", "chrom": "chr1", "pos": "1000", "ref": "G", "alt": "T"}}
    base = {"id": "PMID_900001_P1", "subject": {"id": "P1"},
            "phenotypicFeatures": [{"type": {"id": "HP:9000001", "label": "Synthetic feature one"}}, {"type": {"id": "HP:9000002", "label": "Synthetic feature two"}},
                                   {"type": {"id": "HP:9000003", "label": "Synthetic feature three"}, "excluded": True}],
            "interpretations": [{"id": "i1", "diagnosis": {"genomicInterpretations": [{"interpretationStatus": "CAUSATIVE", "variantInterpretation": {"variationDescriptor": descriptor}}]}}],
            "metaData": {"resources": [{"namespacePrefix": "HP", "version": "2025-08-11"}], "externalReferences": [{"id": "PMID:900001", "description": "Synthetic report"}]}}
    base.update(changes)
    return base


def test_case_of_reads_variant_names_terms_and_the_source_paper():
    got = level2.case_of(packet(), "FAKE1", "PMID_900001_P1.json")
    assert (got["case_id"], got["gene_id"], got["variant_key"], got["transcript"], got["hgvs_c"], got["hgvs_p"], got["pmid"]) == ("L2-FAKE1", "HGNC:99999901", "1-1000-G-T", "NM_999999.1", "c.100+1G>T", "p.(Arg34Trp)", "900001")
    assert [t["hpo_id"] for t in got["observed"]] == ["HP:9000001", "HP:9000002"] and [t["hpo_id"] for t in got["excluded"]] == ["HP:9000003"]


def test_case_of_leaves_out_a_packet_that_lacks_what_the_test_needs():
    one_term = packet(phenotypicFeatures=[{"type": {"id": "HP:9000001", "label": "Synthetic feature one"}}])
    no_paper = packet(metaData={"resources": [], "externalReferences": []})
    assert level2.case_of(one_term, "FAKE1", "x.json") is None and level2.case_of(no_paper, "FAKE1", "x.json") is None
    assert level2.case_of(packet(), "OTHER", "x.json") is None, "the variant's gene is not the folder's gene"
    unknown_protein = packet()
    unknown_protein["interpretations"][0]["diagnosis"]["genomicInterpretations"][0]["variantInterpretation"]["variationDescriptor"]["expressions"][2]["value"] = "NP_999999.1:p.?"
    assert level2.case_of(unknown_protein, "FAKE1", "x.json")["hgvs_p"] is None, "'p.?' names no protein change"


# --------------------------------------------------------------------- survey


def test_survey_counts_publication_types_and_tag_names_of_cached_europe_pmc_answers(tmp_path):
    """The survey is where review_pub_types and europepmc_markup_tags of the defaults file
    come from: it prints what the cached answers hold. A comparison sign is not a tag."""
    body = {"hitCount": 2, "resultList": {"result": [
        {"pmid": "900001", "title": "A &lt;i&gt;FAKE1&lt;/i&gt; report", "abstractText": "<h4>Background</h4>Weight < 3 kg and age > 5.<br/>", "pubTypeList": {"pubType": ["Review", "Journal Article"]}},
        {"pmid": "900002", "title": "Plain", "pubTypeList": {"pubType": ["Journal Article"]}}]}}
    (tmp_path / "a.json").write_text(json.dumps({"request": {"method": "GET", "url": "https://www.ebi.ac.uk/europepmc/webservices/rest/search", "params": {}}, "status": 200, "captured": "2026-12-06", "body": json.dumps(body)}), encoding="utf-8")
    (tmp_path / "b.json").write_text(json.dumps({"request": {"method": "GET", "url": "https://www.ncbi.nlm.nih.gov/research/pubtator3-api/search/", "params": {}}, "status": 200, "captured": "2026-12-06", "body": "{}"}), encoding="utf-8")
    (tmp_path / "c.json").write_text(json.dumps({"request": {"method": "GET", "url": "https://www.ebi.ac.uk/europepmc/webservices/rest/search", "params": {}}, "status": 200, "captured": "2026-12-06", "body": "not json"}), encoding="utf-8")
    got = level2.survey(tmp_path)
    assert got["answers"] == 1 and got["records"] == 2
    assert got["pub_types"] == {"Journal Article": 2, "Review": 1}
    assert got["tags"] == {"br": 1, "h4": 2, "i": 2}


# ------------------------------------------------- folders of a second, held-out set


def test_folders_to_try_are_every_kth_from_the_offset_without_the_genes_of_an_earlier_set():
    """A held-out set is drawn by the same rule from another offset. The store grows
    (767 gene folders on 2026-12-06, 789 on 2026-12-13), so another offset alone does not
    keep the genes of the development set out: they are skipped by name."""
    genes = [f"G{i:02d}" for i in range(50)]
    assert level2.folders_to_try(genes, n=4, offset=0, skip=set()) == genes[0::10]
    assert level2.folders_to_try(genes, n=4, offset=3, skip={"G13", "G33"}) == ["G03", "G23", "G43"]


@given(st.integers(1, 30), st.integers(0, 60), st.sets(st.integers(0, 59)), st.randoms())
def test_property_folders_to_try_never_hold_a_skipped_gene_and_do_not_depend_on_listing_order(n, offset, skipped, rng):
    genes = [f"G{i:02d}" for i in range(60)]
    skip = {genes[i] for i in skipped}
    picked = level2.folders_to_try(genes, n=n, offset=offset, skip=skip)
    assert not set(picked) & skip and picked == sorted(picked) and len(set(picked)) == len(picked)
    shuffled = genes[:]
    rng.shuffle(shuffled)
    assert level2.folders_to_try(shuffled, n=n, offset=offset, skip=skip) == picked


# --------------------------------------------- folders a reader cannot tell apart


def _pair(run: Path, name: str, kind: str) -> Path:
    folder = run / "cases" / name / f"{kind}-default"
    (folder / "out" / "reading").mkdir(parents=True)
    (folder / "inputs").mkdir()
    (folder / "out" / "reading" / f"{name}__FAKE1__ANY.txt").write_text(f"synthetic reading file of {kind}\n", encoding="utf-8")
    (folder / "out" / "retrieval_bundle.json").write_text(json.dumps({"synthetic": kind}), encoding="utf-8")
    (folder / "inputs" / "candidates.tsv").write_text("synthetic\n", encoding="utf-8")
    return folder


@given(st.lists(st.tuples(st.sampled_from(["L2-FAKE1", "L2-FAKE2", "L2-FAKE3", "L2-FAKE4"]), st.sampled_from(["true", "shuffled"])), unique=True, min_size=1))
def test_property_a_read_label_names_neither_the_case_nor_the_kind_and_is_one_per_pair(pairs):
    """The pilot of 2026-12-06 named its folders P1 to P6 by hand so that a reader could
    not tell a true pair from a shuffled one. The label does that for any list."""
    labels = {pair: level2.read_label(*pair) for pair in pairs}
    assert len(set(labels.values())) == len(pairs)
    for (name, kind), label in labels.items():
        assert label.startswith("R-") and name not in label and "FAKE" not in label and kind not in label
        assert label == level2.read_label(name, kind)


def test_read_folders_hold_the_same_files_for_both_kinds_and_claims_go_back_by_the_key(tmp_path):
    for kind in ("true", "shuffled"):
        _pair(tmp_path, "L2-FAKE1", kind)
    (tmp_path / "cases" / "L2-FAKE1" / "shuffled-default" / "pair.json").write_text("{}", encoding="utf-8")
    _pair(tmp_path, "L2-FAKE2", "true")  # retrieved for the retrieval figures only: no shuffled pair was prepared, so it is no read
    key = level2.blind_reads(tmp_path)
    assert sorted(key.values()) == ["L2-FAKE1/shuffled-default", "L2-FAKE1/true-default"]
    assert json.loads((tmp_path / "reads_key.json").read_text(encoding="utf-8")) == key
    listings = []
    for label in key:
        folder = tmp_path / "reads" / label
        listings.append(sorted(str(f.relative_to(folder)) for f in folder.rglob("*") if f.is_file()))
        assert not folder.is_symlink() and (folder / "reader_note.txt").read_text(encoding="utf-8") == level2.READER_NOTE
    assert listings[0] == listings[1] == ["candidates.tsv", "reader_note.txt", "reading/L2-FAKE1__FAKE1__ANY.txt", "retrieval_bundle.json"]
    label = next(k for k, v in key.items() if v == "L2-FAKE1/shuffled-default")
    (tmp_path / "reads" / label / "claims.json").write_text('{"synthetic": "claims"}', encoding="utf-8")
    assert level2.collect_claims(tmp_path) == ["L2-FAKE1/shuffled-default"]
    assert json.loads((tmp_path / "cases" / "L2-FAKE1" / "shuffled-default" / "claims.json").read_text(encoding="utf-8")) == {"synthetic": "claims"}
    assert not (tmp_path / "cases" / "L2-FAKE1" / "true-default" / "claims.json").exists()


# ------------------------------------------------ which pairs are read, fixed by rule

FOUR = ["gene_function", "gene_models", "gene_phenotype", "variant"]
# found, access and lead_of of the 20 development cases as the retrieval of 2026-12-06 gave them
DEV = {"ATP6V1A": (True, "abstract", FOUR), "CAPN1": (True, "abstract", FOUR), "CHD8": (True, "abstract", FOUR), "COQ7": (True, "full_text", FOUR), "EIPR1": (True, "abstract", FOUR),
       "FBXO11": (True, "abstract", FOUR), "GALE": (False, None, ["gene_phenotype"]), "GUK1": (True, "abstract", FOUR), "IRAK2": (False, None, ["gene_function"]),
       "KLHL20": (True, "abstract", ["gene_phenotype", "variant"]), "LZTR1": (True, "full_text", FOUR), "MPV17": (True, "abstract", FOUR), "NHS": (False, None, ["gene_phenotype"]),
       "PLS3": (True, "abstract", FOUR), "PSMD12": (True, "abstract", FOUR), "RGS9": (True, "abstract", ["gene_function", "gene_models", "gene_phenotype"]),
       "SEC61A1": (True, "full_text", FOUR), "SMAD4": (False, None, []), "STK11": (False, None, []), "TGFB3": (False, None, [])}


def _results(table):
    return {f"L2-{gene}": {"found": found, "access": access, "lead_of": lead_of} for gene, (found, access, lead_of) in table.items()}


def test_pairs_to_read_are_the_eight_the_final_review_fixed_for_the_development_set():
    """Final review of 2026-12-06, 3.3: 'Fix the choice beforehand from the 11 unread cases
    whose source paper was fetched: the three with full text: COQ7, LZTR1, SEC61A1; the two
    found by fewer searches: KLHL20, RGS9; the first three alphabetically of the rest:
    EIPR1, FBXO11, GUK1.' The three cases of the pilot had been read and are left out."""
    read = level2.pairs_to_read(_results(DEV), n=8, skip={"L2-ATP6V1A", "L2-CAPN1", "L2-CHD8"})
    assert read == ["L2-COQ7", "L2-EIPR1", "L2-FBXO11", "L2-GUK1", "L2-KLHL20", "L2-LZTR1", "L2-RGS9", "L2-SEC61A1"]


@given(st.dictionaries(st.sampled_from(sorted(DEV)), st.tuples(st.booleans(), st.sampled_from(["abstract", "full_text"]), st.lists(st.sampled_from(FOUR), unique=True)), max_size=20),
       st.integers(0, 10), st.randoms())
def test_property_pairs_to_read_are_fetched_cases_only_and_do_not_depend_on_the_order(table, n, rng):
    """A case whose source paper was not fetched cannot show 'quoted' and is a failure on
    record, not a read; the choice must not move with the order of the results file."""
    results = _results(table)
    read = level2.pairs_to_read(results, n=n, skip=set())
    assert len(read) == min(n, sum(r["found"] for r in results.values())) and all(results[name]["found"] for name in read) and read == sorted(set(read))
    items = list(results.items())
    rng.shuffle(items)
    assert level2.pairs_to_read(dict(items), n=n, skip=set()) == read


# ------------------------------- can the fetched source paper be quoted on line 1 at all


def _bundle(passages: list[str] | None) -> dict:
    variant = {"variant_key": "1-1000-A-G", "hgvs_c": "c.100A>G", "names": ["100A>G", "K34E", "Lys34Glu", "c.100A>G", "p.Lys34Glu"], "coding_names": ["100A>G", "c.100A>G"]}
    docs = {} if passages is None else {"pmid:999999901": {"access": "abstract", "passages": [{"n": i, "section": "ABSTRACT", "text": t} for i, t in enumerate(passages)]}}
    return {"candidates": [{"gene_symbol": "FAKE1", "variants": [variant]}], "documents": docs}


@pytest.mark.parametrize("passages,expected", [
    (None, "not_fetched"),
    (["A cohort of 20 individuals with de novo FAKE1 variants.", "All had syndactyly."], "variant_not_named"),
    (["The proband carried FAKE1 p.Lys34Glu."], "other_name_only"),
    (["FAKE1 p.K34E (c.A100G) was found in the proband."], "other_name_only"),            # as GALE 'p.R51W (c.C151T' in PMID 30247636: the old-style coding name is not the coding change
    (["Family 3\tc.100A>G\tp.K34E\tmaternal"], "coding_change_without_gene"),
    (["Family 3 carried c.200A>G in FAKE1.", "Family 4\tc.100A > G"], "coding_change_without_gene"),
    (["The proband carried the heterozygous c.100A>G variant in FAKE1."], "possible"),
])
def test_line_1_possible_says_what_the_fetched_text_of_the_source_paper_allows(passages, expected):
    """SKILL.md, agent procedure step 6, and the grader: a same-variant quote must spell the
    coding change, and the gene symbol must stand in the quote or its passage. Whether any
    passage of the source paper allows that is a property of the fetched text, and bounds
    'found and quoted' before any reader is asked."""
    assert level2.line_1_possible(_bundle(passages), "999999901") == expected


@given(st.lists(st.sampled_from(["A cohort with FAKE1 variants.", "FAKE1 p.Lys34Glu.", "c.100A>G\tmaternal", "c.100A>G in FAKE1.", "Syndactyly in all."]), max_size=5), st.randoms())
def test_property_line_1_possible_does_not_depend_on_passage_order_and_more_text_never_lowers_it(passages, rng):
    order = ["variant_not_named", "other_name_only", "coding_change_without_gene", "possible"]
    got = level2.line_1_possible(_bundle(passages), "999999901")
    shuffled = passages[:]
    rng.shuffle(shuffled)
    assert level2.line_1_possible(_bundle(shuffled), "999999901") == got
    more = level2.line_1_possible(_bundle([*passages, "c.100A>G in FAKE1."]), "999999901")
    assert more == "possible" and order.index(more) >= order.index(got)


# ------------------------- criterion "quoted": the ratio quoted / quotable (14 December 2026)

# What `report` printed for the default arm of the development run on 2026-12-13
# (/data/runs/lit-level2-dev/report.txt: the lines "possible", "coding_change_without_gene" and
# "other_name_only", and the three cases with found=False); the other nine are 'variant_not_named'.
DEV_LINE_1 = {**{f"L2-{gene}": "variant_not_named" for gene in DEV},
              **{f"L2-{gene}": "possible" for gene in ("COQ7", "EIPR1", "KLHL20", "SEC61A1")},
              "L2-LZTR1": "coding_change_without_gene",
              **{f"L2-{gene}": "other_name_only" for gene in ("GALE", "MPV17", "STK11")},
              **{f"L2-{gene}": "not_fetched" for gene in ("IRAK2", "SMAD4", "TGFB3")}}


def test_the_criterion_is_registered_with_its_date_the_users_words_and_the_plans():
    """The user, 14 December 2026 (BUILD_STATUS.md, decisions of that day): 'Use abstracts but
    make sure that this is clearly denoted as a ratio of quotable vs unquotable evidence.'
    PLAN.md 9.2, skill 4: 'the paper is found and quoted with no cutoff'. The pass mark stands
    in the script header and is the text `report` prints."""
    text = " ".join(level2.QUOTED_CRITERION.split())
    assert "14 December 2026" in text
    assert "Use abstracts but make sure that this is clearly denoted as a ratio of quotable vs unquotable evidence." in text
    assert "the paper is found and quoted with no cutoff" in text
    assert "Pass mark" in text and "not assessable" in text
    assert level2.QUOTED_CRITERION in level2.__doc__, "the script header holds the registered text itself"
    assert level2.QUOTED_CRITERION in (SKILL_DIR / "VALIDATION.md").read_text(encoding="utf-8"), "VALIDATION.md gives the registered text word for word"


def test_quoted_figures_of_the_development_set_before_any_read():
    """BUILD_STATUS.md, 14 December 2026: 'On the 20 development cases a quote was possible in
    4 (13 of 17 fetched source papers were abstracts)'; the kinds per case are those of the
    development run's report.txt of 2026-12-13. So: quotable 4, unquotable 16, of which 13
    with a fetched source paper (17 - 4) and 3 without. Nothing of 0.2.0 was read, so there is
    no ratio and no verdict."""
    got = level2.quoted_figures(DEV_LINE_1, {})
    assert got["cases"] == 20
    assert got["quotable"] == ["L2-COQ7", "L2-EIPR1", "L2-KLHL20", "L2-SEC61A1"]
    assert {kind: len(names) for kind, names in got["unquotable"].items()} == {"coding_change_without_gene": 1, "other_name_only": 3, "variant_not_named": 9, "not_fetched": 3}
    assert sum(len(names) for names in got["unquotable"].values()) == 16
    assert sum(len(names) for kind, names in got["unquotable"].items() if kind != "not_fetched") == 13
    assert got["read"] == [] and got["quotable_not_read"] == got["quotable"]
    assert (got["numerator"], got["denominator"]) == (0, 0)
    assert got["verdict"] == "not_assessable", "no quotable case was read: neither passed nor failed"


def test_quoted_figures_worked_by_hand():
    """Worked by hand from the registered text: of the 8 development cases the final review
    fixed for reading (COQ7, EIPR1, FBXO11, GUK1, KLHL20, LZTR1, RGS9, SEC61A1), 4 are
    quotable. With a rule-passing quote in COQ7, EIPR1 and SEC61A1 and none in KLHL20 the
    ratio is 3/4 and the mark is missed; the plain count is 3 of 20. With KLHL20 quoted too
    it is 4/4 and passes."""
    read = ["L2-COQ7", "L2-EIPR1", "L2-FBXO11", "L2-GUK1", "L2-KLHL20", "L2-LZTR1", "L2-RGS9", "L2-SEC61A1"]
    quoted = {name: name in ("L2-COQ7", "L2-EIPR1", "L2-SEC61A1") for name in read}
    got = level2.quoted_figures(DEV_LINE_1, quoted)
    assert got["read_quotable"] == ["L2-COQ7", "L2-EIPR1", "L2-KLHL20", "L2-SEC61A1"]
    assert got["read_unquotable"] == ["L2-FBXO11", "L2-GUK1", "L2-LZTR1", "L2-RGS9"]
    assert got["quoted"] == ["L2-COQ7", "L2-EIPR1", "L2-SEC61A1"] and got["quotable_not_read"] == []
    assert (got["numerator"], got["denominator"], got["cases"]) == (3, 4, 20)
    assert got["verdict"] == "fail"
    assert level2.quoted_figures(DEV_LINE_1, {**quoted, "L2-KLHL20": True})["verdict"] == "pass"


def test_quoted_figures_never_pass_on_nothing_and_never_count_a_quote_where_none_is_possible():
    assert level2.quoted_figures({}, {})["verdict"] == "not_assessable"
    only_unquotable = level2.quoted_figures(DEV_LINE_1, {"L2-FBXO11": False, "L2-LZTR1": False})
    assert only_unquotable["denominator"] == 0 and only_unquotable["verdict"] == "not_assessable", "an unquotable case that was not quoted is no failure and no pass"
    odd = level2.quoted_figures(DEV_LINE_1, {"L2-COQ7": True, "L2-LZTR1": True})
    assert odd["quoted"] == ["L2-COQ7"] and odd["quoted_where_unquotable"] == ["L2-LZTR1"]
    assert odd["verdict"] == "not_assessable", "the two rules disagree on a case: the measurement is not to be trusted either way"
    unfinished = level2.quoted_figures({**DEV_LINE_1, "L2-NEW": "not_retrieved"}, {"L2-COQ7": True})
    assert unfinished["not_retrieved"] == ["L2-NEW"] and unfinished["cases"] == 21 and unfinished["verdict"] == "not_assessable"
    all_four = {name: True for name in ("L2-COQ7", "L2-EIPR1", "L2-KLHL20", "L2-SEC61A1")}
    assert level2.quoted_figures(DEV_LINE_1, all_four)["verdict"] == "pass"
    waiting = level2.quoted_figures(DEV_LINE_1, all_four, pending=["L2-LZTR1"])
    assert waiting["prepared_not_graded"] == ["L2-LZTR1"] and waiting["verdict"] == "not_assessable", "no verdict while a pair prepared for reading has no graded claims file"


_KINDS = st.sampled_from(["possible", "coding_change_without_gene", "other_name_only", "variant_not_named", "not_fetched"])


@given(st.dictionaries(st.sampled_from([f"L2-G{i:02d}" for i in range(12)]), st.tuples(_KINDS, st.sampled_from(["unread", "read", "quoted"])), max_size=12), st.randoms())
def test_property_quoted_figures(table, rng):
    """The ratio is over the quotable cases that were read and over nothing else: the split
    covers every case once; a case that was not read, and a case code calls unquotable and
    no reader quoted, move neither the ratio nor the verdict; one more quoted case never
    lowers the ratio; the order of the files does not matter."""
    allowed = {name: kind for name, (kind, _) in table.items()}
    quoted = {name: state == "quoted" for name, (_, state) in table.items() if state != "unread"}
    got = level2.quoted_figures(allowed, quoted)
    unquotable = [name for names in got["unquotable"].values() for name in names]
    assert sorted(got["quotable"] + unquotable) == sorted(allowed) and got["cases"] == len(allowed)
    assert sorted(got["read_quotable"] + got["read_unquotable"]) == got["read"] == sorted(quoted)
    assert sorted(got["read_quotable"] + got["quotable_not_read"]) == got["quotable"]
    assert 0 <= got["numerator"] == len(got["quoted"]) <= got["denominator"] == len(got["read_quotable"]) <= len(got["quotable"]) <= got["cases"]
    assert set(got["quoted"]) <= set(got["quotable"]) and not set(got["quoted_where_unquotable"]) & set(got["quotable"])
    if got["verdict"] == "pass":
        assert got["denominator"] >= 1 and got["numerator"] == got["denominator"] and not got["quoted_where_unquotable"]
    if got["verdict"] == "fail":
        assert got["numerator"] < got["denominator"]
    # not assessable is never negative: unread cases and unquoted unquotable cases change nothing
    kept = [n for n in quoted if allowed[n] == "possible" or quoted[n]]
    core = level2.quoted_figures({n: allowed[n] for n in kept}, {n: quoted[n] for n in kept})
    assert (core["numerator"], core["denominator"], core["verdict"]) == (got["numerator"], got["denominator"], got["verdict"])
    # more evidence in one direction never moves the result the other way
    for name in got["read_quotable"]:
        more = level2.quoted_figures(allowed, {**quoted, name: True})
        assert more["denominator"] == got["denominator"] and more["numerator"] >= got["numerator"]
    items, reads = list(allowed.items()), list(quoted.items())
    rng.shuffle(items)
    rng.shuffle(reads)
    assert level2.quoted_figures(dict(items), dict(reads)) == got


def _row(line: str, quote: str, pmid: str = "999999901", verified: bool = True, value: float = 0) -> dict:
    return {"line": line, "value": value, "sources": [{"type": "pmid", "id": pmid, "quote": quote, "verified": verified}]}


GOOD = "The proband carried the heterozygous c.100A>G variant in FAKE1."
BOTH = "Not the c.2100A>G variant in FAKE1 but the c.100A>G variant was inherited."


@pytest.mark.parametrize("passages,rows,expected", [
    ([GOOD], [_row("same_variant", "heterozygous c.100A>G variant in FAKE1")], True),
    ([GOOD], [_row("same_variant", "The proband carried the heterozygous c.100A>G variant")], True),      # the gene stands in the passage
    ([GOOD], [_row("same_variant", "heterozygous c.100A>G variant in FAKE1", value=0.5)], True),          # whatever the row scored
    ([GOOD], [_row("same_gene_other_patients", "heterozygous c.100A>G variant in FAKE1")], False),        # another line
    ([GOOD], [_row("same_variant", "heterozygous c.100A>G variant in FAKE1", pmid="999999902")], False),  # another paper
    ([GOOD], [_row("same_variant", "heterozygous c.100A>G variant in FAKE1", verified=False)], False),
    ([GOOD], [_row("same_variant", "The proband carried the heterozygous")], False),                      # verified, but spells no coding change
    ([GOOD], [_row("same_variant", "a heterozygous c.100A>G variant in FAKE1")], False),                  # not in the text, whatever 'verified' says
    (["FAKE1 p.Lys34Glu was found in the proband and her mother."], [_row("same_variant", "FAKE1 p.Lys34Glu was found in the proband")], False),
    (["Family 3\tc.100A>G\tp.K34E\tmaternal"], [_row("same_variant", "Family 3\tc.100A>G\tp.K34E\tmaternal")], False),  # no gene in the passage
    (["The c.2100A>G variant in FAKE1 was inherited."], [_row("same_variant", "100A>G variant in FAKE1 was inherited")], False),  # cut inside another allele's number
    ([BOTH], [_row("same_variant", "100A>G variant in FAKE1 but")], False),      # cut inside another allele's number, in a passage that spells this allele as well (0.2.1: True)
    ([BOTH], [_row("same_variant", "100A>G variant was inherited")], True),      # cut after the 'c.' of the allele itself
    (["The c.2100A>G variant in FAKE1 was inherited.", GOOD], [_row("same_variant", "100A>G variant in FAKE1")], True),  # the words stand in two passages; one writes the allele whole
    (["The c.88+100A>G variant in FAKE1 was inherited."], [_row("same_variant", "The c.88+100A>G variant in FAKE1")], False),  # an intronic position (HGVS numbering) is not c.100
    (["The c.100A>G variant in FAKE12 was inherited."], [_row("same_variant", "The c.100A>G variant in FAKE1")], False),      # the symbol cut out of a longer one
    ([GOOD], [], False),
    (None, [_row("same_variant", "heterozygous c.100A>G variant in FAKE1")], False),
])
def test_line_1_quoted_is_the_graders_rule_on_the_source_paper(passages, rows, expected):
    """'Quoted' of the registered criterion: a same-variant row cites the source paper with a
    quote that stands in its fetched text and spells the coding change, in a passage that
    spells it and names the gene (litev_defaults.json, variant_named_tags)."""
    assert level2.line_1_quoted(_bundle(passages), "999999901", rows) is expected


@given(st.lists(st.sampled_from(["A cohort with FAKE1 variants.", "FAKE1 p.Lys34Glu.", "c.100A>G\tmaternal", "c.100A>G in FAKE1.", "The c.2100A>G variant in FAKE1.", "Syndactyly in all."]), max_size=5),
       st.lists(st.sampled_from(["c.100A>G", "100A>G", "c.100A>G in FAKE1", "100A>G variant in FAKE1", "FAKE1 p.Lys34Glu", "c.100A>G\tmaternal", "FAKE1"]), max_size=4), st.randoms())
def test_property_a_quoted_case_is_a_quotable_case(passages, quotes, rng):
    """The numerator can never leave the denominator: whatever a reader quotes, 'quoted'
    holds only where code, from the text alone, says a quote is possible."""
    bundle = _bundle(passages)
    rows = [_row("same_variant", q) for q in quotes]
    got = level2.line_1_quoted(bundle, "999999901", rows)
    if got:
        assert level2.line_1_possible(bundle, "999999901") == "possible"
    rng.shuffle(rows)
    assert level2.line_1_quoted(bundle, "999999901", rows) is got


# ---------------- 'quoted' and the grader ask one function (version 0.2.2, open question 5)

POOL = [GOOD, BOTH, "The c.2100A>G variant in FAKE1 was inherited from the mother.", "Family 3\tc.100A>G\tp.K34E\tmaternal\theterozygous",
        "A c.100A>G variant of FAKE12 was found in a boy with syndactyly.", "The c.88+100A>G variant in FAKE1 affects splicing in the proband.", "All affected children had syndactyly of both hands."]
LINES = ["same_variant", "similar_variants", "same_gene_other_patients", "model_organism", "gene_function"]


def _gradeable(passages: list[str]) -> dict:
    """A synthetic bundle the grader takes (bundle_version 2, as litev_retrieval writes it):
    one candidate, FAKE1 c.100A>G, and one publication with the given passages."""
    doc = {"type": "pmid", "id": "999999901", "title": "Synthetic report", "published": "2026-03-14", "access": "abstract", "url": "https://example.org/1", "pub_types": ["Journal Article"],
           "retrieved": "2026-12-06", "passages": [{"n": i, "section": "ABSTRACT", "type": "abstract", "text": t} for i, t in enumerate(passages)]}
    variant = {"variant_key": "1-12345-A-G", "hgvs_c": "c.100A>G", "hgvs_p": None, "rs_id": None, "names": ["100A>G", "c.100A>G"], "coding_names": ["100A>G", "c.100A>G"], "searchable": True,
               "litvar": {"status": "ok", "id": None, "detail": None}, "clinvar": {"status": "not_found", "variation_id": None, "detail": None}, "clinvar_documents": []}
    cand = {"key": "CASE001|HGNC:99999901|AD", "case_id": "CASE001", "gene_id": "HGNC:99999901", "gene_symbol": "FAKE1", "moi": "AD", "genome_build": "GRCh38", "variants": [variant], "lookups": [],
            "failed_services": [], "line_status": {line: {"failed_services": [], "not_asked": []} for line in LINES}, "leads": {}, "leads_not_fetched": 0, "leads_left_out": 0,
            "documents": ["pmid:999999901"], "gene_facts": {"status": "not_given", "n_facts": 0}}
    return {"bundle_version": "2", "retrieved": "2026-12-06", "cutoff": None, "excluded_sources": [], "inputs": {}, "max_documents_per_candidate": 30,
            "hpo_terms": {"observed": [{"hpo_id": "HP:0001159", "hpo_label": "Syndactyly"}], "n_excluded_not_shown": 0}, "candidates": [cand], "documents": {"pmid:999999901": doc}}


def _graded(bundle: dict, quote: str) -> dict:
    grading = level2._load("litev_grading")
    cfg = {k: v["value"] for k, v in json.loads((SKILL_DIR / "litev_defaults.json").read_text(encoding="utf-8")).items() if not k.startswith("_")}
    claim = {"claim_id": "c1", "case_id": "CASE001", "gene_id": "HGNC:99999901", "moi": "AD", "line": "same_variant", "basis": ["published_patient_same_variant"], "variant_keys": ["1-12345-A-G"],
             "direction": "for", "proposed_tier": "moderate", "item": "the family", "share": 1.0, "rationale": "Synthetic claim.", "matched_hpo_ids": ["HP:0001159"],
             "sources": [{"document": "pmid:999999901", "quote": quote}]}
    claims = {"claims_version": "1", "bundle_sha256": "a" * 64, "producer": {"model": "synthetic-model", "effort": "high"},
              "reviewed": [{"case_id": "CASE001", "gene_id": "HGNC:99999901", "moi": "AD", "lines": LINES}], "claims": [claim]}
    return grading.grade(bundle, claims, cfg, bundle_sha256="a" * 64, similar_status={}, skill_version="0.0.0", schema_dir=SKILL_DIR / "schemas")


def test_the_grader_and_line_1_quoted_ask_one_function(monkeypatch):
    """VALIDATION.md, open question 5 (closed in 0.2.2): 'quoted' is 'the grader's rule for
    that line' (registered text, item 2), so both must ask the same function and neither
    may keep a copy of the rule. With that function answering 'no' for everything, the
    grader counts nothing on the line and nothing is quoted; with 'yes', both follow."""
    grading = level2._load("litev_grading")
    bundle = _gradeable([GOOD])
    counted = _graded(bundle, GOOD)
    assert counted["decisions"][0]["outcome"] == "counted" and level2.line_1_quoted(bundle, "999999901", counted["rows"]) is True
    asked = []

    def never(quote, passages, coding, symbol):
        asked.append(quote)
        return ("not_spelled", [])

    monkeypatch.setattr(grading, "same_variant_quote", never)
    refused = _graded(bundle, GOOD)
    assert refused["decisions"][0]["outcome"] == "zero" and asked == [GOOD]
    assert level2.line_1_quoted(bundle, "999999901", counted["rows"]) is False and asked == [GOOD, GOOD]
    monkeypatch.setattr(grading, "same_variant_quote", lambda quote, passages, coding, symbol: (grading.SAME_VARIANT_QUOTE[0], []))
    nothing = "All affected children had syndactyly of both hands."
    anything = _graded(_gradeable([nothing]), nothing)
    assert anything["decisions"][0]["outcome"] == "counted" and level2.line_1_quoted(_gradeable([nothing]), "999999901", anything["rows"]) is True


@given(passages=st.lists(st.sampled_from(POOL), min_size=1, max_size=3, unique=True), which=st.integers(0, 2), start=st.integers(0, 80), length=st.integers(1, 80))
@example(passages=[POOL[2]], which=0, start=7, length=30)        # '100A>G variant in FAKE1 was inher' out of 'c.2100A>G': 0.2.1 counted it and did not call it quoted
@example(passages=[POOL[4]], which=0, start=0, length=27)        # 'A c.100A>G variant of FAKE1' out of '... FAKE12'
@example(passages=[POOL[5]], which=0, start=0, length=80)        # the whole passage about c.88+100A>G
@example(passages=[BOTH, GOOD], which=0, start=10, length=27)    # '100A>G variant in FAKE1 but' stands inside 'c.2100A>G' only
@settings(deadline=None, max_examples=200)
def test_property_a_same_variant_claim_counts_exactly_when_its_quote_is_quoted_by_the_rule(passages, which, start, length):
    """For one claim that is in order in every other way (a publication, a share, a matched
    term, not the case's own patient), the grader counts it exactly when line_1_quoted calls
    its quote a quote of the source paper. The one difference the registered text allows
    ('whatever the row scored') is kept visible: a quote under 20 characters is verified
    and can be 'quoted', and scores zero."""
    passage = passages[which % len(passages)]
    begin = start % len(passage)
    quote = passage[begin:begin + length]
    bundle = _gradeable(passages)
    result = _graded(bundle, quote)
    counted = result["decisions"][0]["outcome"] == "counted"
    quoted = level2.line_1_quoted(bundle, "999999901", result["rows"])
    if counted:
        assert quoted
    if quoted and (len(quote) >= 20 or quote == passage):
        assert counted
    if quoted:
        assert level2.line_1_possible(bundle, "999999901") == "possible"


# ------------------------------------------------ what `report` prints of the criterion


def _run_folder(tmp_path, kinds: dict[str, str], pairs: dict | None = None):
    """A run folder in the layout cases, retrieve and grade write, with synthetic cases."""
    texts = {"possible": [GOOD], "coding_change_without_gene": ["Family 3\tc.100A>G\tp.K34E\tmaternal"], "other_name_only": ["The proband carried FAKE1 p.Lys34Glu."],
             "variant_not_named": ["A cohort of 20 individuals with de novo FAKE1 variants."], "not_fetched": None}
    cases, results = [], {}
    for i, (name, kind) in enumerate(sorted(kinds.items())):
        cases.append({"case_id": name, "gene_symbol": f"FAKE{i}", "gene_id": f"HGNC:9999990{i}", "variant_key": "1-1000-A-G", "transcript": "NM_999999.1", "hgvs_c": "c.100A>G", "hgvs_p": "p.Lys34Glu",
                      "pmid": "999999901", "phenopacket": f"FAKE{i}/phenopackets/x.json", "observed": [{"hpo_id": f"HP:999990{i}", "hpo_label": "x"}], "excluded": []})
        if kind == "not_retrieved":
            continue
        results[name] = {"gene": f"FAKE{i}", "pmid": "999999901", "published": "2020-01-01", "found": kind != "not_fetched", "access": None if kind == "not_fetched" else "abstract",
                         "lead_of": ["variant"], "rank": 1, "n_leads": 3, "n_documents": 1, "failed_services": [], "clinvar": "found", "litvar": "ok", "names_searched": 4}
        folder = tmp_path / "cases" / name / "true-default" / "out"
        folder.mkdir(parents=True)
        (folder / "retrieval_bundle.json").write_text(json.dumps(_bundle(texts[kind])), encoding="utf-8")
    (tmp_path / "cases.json").write_text(json.dumps({"selected": "2026-12-14", "store_commit": "0" * 40, "rule": "synthetic", "cases": cases}), encoding="utf-8")
    if results:
        (tmp_path / "retrieval_results.json").write_text(json.dumps({"default": results}), encoding="utf-8")
    if pairs is not None:
        (tmp_path / "pair_results.json").write_text(json.dumps(pairs), encoding="utf-8")
    return tmp_path


def _pair_result(quoted: bool) -> dict:
    return {"claims": 1, "counted": 0, "zero": 1, "duplicate": 0, "not_assessable": 0, "zero_reasons": [], "positive_rows": 0, "negative_rows": 0, "positive_by_line": {}, "S": 0.0, "S_without_source_paper": 0.0,
            "source_paper_quoted_on_line_1": quoted, "source_paper_quoted_by_the_line_1_rule": quoted, "counted_patient_rows_citing_source_paper": [], "quotes_of_counted_rows": 0, "quotes_in_fetched_text": 0,
            "model": [], "effort": []}


KINDS = {"L2-A": "possible", "L2-B": "possible", "L2-C": "possible", "L2-D": "variant_not_named", "L2-E": "other_name_only", "L2-F": "not_fetched"}


def test_report_words_quoted_as_a_ratio_over_the_quotable_cases_read(tmp_path, capsys):
    """The user, 14 December 2026: 'clearly denoted as a ratio of quotable vs unquotable
    evidence'. Six cases: three quotable, three not; A, B and D were read; A is quoted."""
    pairs = {"L2-A/true-default": _pair_result(True), "L2-B/true-default": _pair_result(False), "L2-D/true-default": _pair_result(False),
             "L2-A/shuffled-default": _pair_result(False), "L2-B/shuffled-default": _pair_result(False), "L2-D/shuffled-default": _pair_result(False)}
    level2.cmd_report(_run_folder(tmp_path, KINDS, pairs))
    out = capsys.readouterr().out
    assert level2.QUOTED_CRITERION.strip().splitlines()[0].strip() in out, "the registered text is printed with the figure"
    assert "quotable : unquotable = 3 : 3 (of 6 cases" in out
    assert "quoted / quotable, over the quotable cases that were read: 1/2" in out
    assert "quotable cases not read: 1 (L2-C)" in out
    assert "quoted, plain count out of all cases: 1/6" in out and "not the ratio" in out
    assert "source paper fetched, no same-variant quote possible: 2" in out and "source paper not fetched: 1" in out
    assert "result: FAIL" in out
    assert "a case not read is not counted as quoted" not in out, "the wording of 0.2.0 is gone"


def test_report_gives_the_split_and_no_verdict_before_any_read(tmp_path, capsys):
    level2.cmd_report(_run_folder(tmp_path, KINDS))
    out = capsys.readouterr().out
    assert "quotable : unquotable = 3 : 3 (of 6 cases" in out
    assert "quoted / quotable, over the quotable cases that were read: no case was read" in out
    assert "quoted, plain count out of all cases: no case was read" in out
    assert "by the rule of pairs_to_read, shuffle would prepare 5 cases for reading (L2-A, L2-B, L2-C, L2-D, L2-E); quotable among them: 3" in out
    assert "result: NOT ASSESSABLE" in out and "result: PASS" not in out and "result: FAIL" not in out


def test_report_passes_only_when_every_quotable_case_read_is_quoted(tmp_path, capsys):
    pairs = {"L2-A/true-default": _pair_result(True), "L2-B/true-default": _pair_result(True), "L2-D/true-default": _pair_result(False)}
    level2.cmd_report(_run_folder(tmp_path, KINDS, pairs))
    out = capsys.readouterr().out
    assert "quoted / quotable, over the quotable cases that were read: 2/2" in out and "result: PASS" in out
    assert "quoted, plain count out of all cases: 2/6" in out


def test_report_counts_a_refused_claims_file_as_read_and_not_quoted(tmp_path, capsys):
    """A claims file the grader refused is a read without a quote, not a case to leave out."""
    pairs = {"L2-A/true-default": _pair_result(True), "L2-B/true-default": {"refused": "claims.json was made for another bundle"}}
    level2.cmd_report(_run_folder(tmp_path, KINDS, pairs))
    out = capsys.readouterr().out
    assert "quoted / quotable, over the quotable cases that were read: 1/2" in out and "result: FAIL" in out
    assert "refused by the grader: 1 (L2-B)" in out


def test_report_says_when_the_retrieval_is_not_complete(tmp_path, capsys):
    level2.cmd_report(_run_folder(tmp_path, {**KINDS, "L2-G": "not_retrieved"}))
    out = capsys.readouterr().out
    assert "not retrieved yet: 1 (L2-G)" in out and "of 7 cases" in out and "result: NOT ASSESSABLE" in out


def test_report_gives_no_verdict_while_a_prepared_pair_is_not_graded(tmp_path, capsys):
    """shuffle prepared the true pairs of A and B (reads_key.json); only A's claims file came
    back. A pass on the reads that happened to arrive would be a pass on part of the test."""
    run = _run_folder(tmp_path, KINDS, {"L2-A/true-default": _pair_result(True), "L2-A/shuffled-default": _pair_result(False)})
    (run / "reads_key.json").write_text(json.dumps({"R-1": "L2-A/true-default", "R-2": "L2-A/shuffled-default", "R-3": "L2-B/true-default", "R-4": "L2-B/shuffled-default"}), encoding="utf-8")
    level2.cmd_report(run)
    out = capsys.readouterr().out
    assert "quoted / quotable, over the quotable cases that were read: 1/1" in out
    assert "prepared for reading and not graded: 1 (L2-B)" in out and "result: NOT ASSESSABLE" in out and "result: PASS" not in out
    (run / "pair_results.json").write_text(json.dumps({"L2-A/true-default": _pair_result(True), "L2-B/true-default": _pair_result(True)}), encoding="utf-8")
    level2.cmd_report(run)
    assert "result: PASS" in capsys.readouterr().out


def test_report_refuses_pair_results_graded_before_the_criterion(tmp_path):
    old = {k: v for k, v in _pair_result(True).items() if k != "source_paper_quoted_by_the_line_1_rule"}
    with pytest.raises(SystemExit, match="run grade again"):
        level2.cmd_report(_run_folder(tmp_path, KINDS, {"L2-A/true-default": old}))


def test_grade_and_report_tell_a_quote_that_passes_the_rule_from_any_quote_on_the_demo_bundle(tmp_path, capsys, monkeypatch):
    """grade and report end to end on rows the grader itself writes, for the demo's bundle
    (recorded responses, no connection). SKILL.md, Gotchas: the demo's claim c01 'cites an
    abstract that lists p.Ser252Trp and scores zero' (PMID 43017432), and a same-variant
    claim that quotes a review's sentence 'First discovered in 1995 were the alterations
    ser252trp of 755C>G (S252W) ...' (PMID 38021759) passes every check. Taking each paper in
    turn as the source paper of a case: the review is quotable and quoted; the abstract is
    unquotable, and its verified quote, which version 0.2.0 counted, is no quote by the rule."""
    import socket

    def no_connection(*args, **kwargs):
        raise AssertionError("this test must not open a connection")

    skill = level2._load("literature_evidence")
    demo = tmp_path / "demo"
    assert skill.main(["--demo", "--output", str(demo)]) == 0
    monkeypatch.setattr(socket.socket, "connect", no_connection)
    claims = json.loads((SKILL_DIR / "demo" / "claims.json").read_text(encoding="utf-8"))
    c01 = next(c for c in claims["claims"] if c["claim_id"] == "c01")
    review = {**c01, "claim_id": "c20", "item": "history sentence of a review", "rationale": "A review restating the first reports.", "proposed_tier": "supporting",
              "sources": [{"document": "pmid:38021759", "quote": "First discovered in 1995 were the alterations ser252trp of 755C>G (S252W) and pro253arg of 758C>G (P253R).", "restates_published": "1995"}]}
    claims["claims"] = [c01, review]
    run, cases = tmp_path / "run", []
    for name, pmid in (("L2-REVIEW", "38021759"), ("L2-ABSTRACT", "43017432")):
        pair = run / "cases" / name / "true-default"
        (pair / "inputs").mkdir(parents=True)
        (pair / "out").mkdir()
        (pair / "inputs" / "candidates.tsv").write_bytes((SKILL_DIR / "demo" / "candidates.tsv").read_bytes())
        (pair / "out" / "retrieval_bundle.json").write_bytes((demo / "retrieval_bundle.json").read_bytes())
        (pair / "claims.json").write_text(json.dumps(claims), encoding="utf-8")
        cases.append({"case_id": name, "gene_symbol": name, "gene_id": "HGNC:3689", "hgvs_c": "c.755C>G", "hgvs_p": "p.Ser252Trp", "pmid": pmid, "observed": [{"hpo_id": "HP:0001363", "hpo_label": "Craniosynostosis"}], "excluded": []})
    (run / "cases.json").write_text(json.dumps({"selected": "2026-12-14", "store_commit": None, "rule": "synthetic", "cases": cases}), encoding="utf-8")
    result = {"gene": "FGFR2", "published": "2020-01-01", "found": True, "access": "abstract", "lead_of": ["variant"], "rank": 1, "n_leads": 3, "n_documents": 1, "failed_services": [], "clinvar": "found", "litvar": "ok", "names_searched": 4}
    (run / "retrieval_results.json").write_text(json.dumps({"default": {c["case_id"]: {**result, "pmid": c["pmid"]} for c in cases}}), encoding="utf-8")
    level2.cmd_grade(run)
    pairs = json.loads((run / "pair_results.json").read_text(encoding="utf-8"))
    assert pairs["L2-REVIEW/true-default"]["source_paper_quoted_by_the_line_1_rule"] is True
    assert pairs["L2-ABSTRACT/true-default"]["source_paper_quoted_by_the_line_1_rule"] is False
    assert pairs["L2-ABSTRACT/true-default"]["source_paper_quoted_on_line_1"] is True, "any verified quote on a same-variant claim: the count of 0.2.0"
    capsys.readouterr()
    level2.cmd_report(run)
    out = capsys.readouterr().out
    assert "quotable : unquotable = 1 : 1 (of 2 cases" in out
    assert "quoted / quotable, over the quotable cases that were read: 1/1 (quoted: L2-REVIEW; not quoted: -)" in out
    assert "quoted, plain count out of all cases: 1/2" in out and "result: PASS" in out
    assert "2 (L2-ABSTRACT, L2-REVIEW) of 2 read" in out
