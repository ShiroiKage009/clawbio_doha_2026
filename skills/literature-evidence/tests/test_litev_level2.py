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
from hypothesis import given, settings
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
