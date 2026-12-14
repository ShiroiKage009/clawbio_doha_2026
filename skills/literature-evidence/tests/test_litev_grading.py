"""Verification and grading of literature-evidence: claims in, evidence rows out.

The bundles here are synthetic (reserved FAKE genes, invented sentences) in the layout
litev_retrieval writes. Expected tiers are typed from the table of PLAN.md 7.2 and from
contracts/README.md, never computed with the code under test.
"""

from __future__ import annotations

import copy
import importlib.util
import json
import math
import sys
from pathlib import Path

import pytest
from hypothesis import example, given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parents[1]
SCHEMAS = SKILL_DIR / "schemas"


def _load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


grading = _load("litev_grading")
cio = _load("litev_contract_io")
CFG = {k: v["value"] for k, v in json.loads((SKILL_DIR / "litev_defaults.json").read_text(encoding="utf-8")).items() if not k.startswith("_")}

LINES = ["same_variant", "similar_variants", "same_gene_other_patients", "model_organism", "gene_function"]
RANK = {None: 0, "supporting": 1, "moderate": 2, "strong": 3, "very_strong": 4}
SHA = "a" * 64
VARIANT = "1-12345-A-G"
P_PATIENT = "The proband carried the heterozygous c.100A>G (p.Lys34Glu) variant in FAKE1 and had syndactyly and craniosynostosis."
P_RESIDUE = "A de novo p.Lys34Arg change of the same residue was found in an affected child with syndactyly."
P_MOUSE = "Fake1 knockout mice showed syndactyly and craniosynostosis in every litter that was examined."
P_RESCUE = "Re-expression of the wild-type transcript restored digit separation in the mutant embryos."
P_ASSAY = "In a minigene assay the FAKE1 c.100A>G variant showed no effect on splicing or protein abundance."
P_FUNCTION = "FAKE1 binds FAKE9, a regulator of digit separation, in co-immunoprecipitation experiments."
P_FAMILY = "Two siblings with a different FAKE1 frameshift variant had syndactyly of both hands."
PASSAGES = [P_PATIENT, P_RESIDUE, P_MOUSE, P_RESCUE, P_ASSAY, P_FUNCTION, P_FAMILY]
ALL_TEXT = "\n".join(PASSAGES)
# passages of a third publication, one each, for the line-1 naming rule (final review F8)
P_PROTEIN_ONLY = "The proband carried the heterozygous p.Lys34Glu change in FAKE1 and had syndactyly and craniosynostosis."
P_OTHER_CODING = "The c.101A>G transition in FAKE1 also gives p.Lys34Glu and was found in a child with syndactyly."
P_OTHER_GENE = "A c.100A>G variant of the neighbouring gene FAKE2 was found in a boy with syndactyly of both hands."
P_LEGACY = "The patient with syndactyly carried the FAKE1 mutation written 97A-G in the numbering of the first report."
P_RSID = "Carriers of rs999 in FAKE1 had syndactyly in two unrelated families of the registry."
NAMING = [P_PROTEIN_ONLY, P_OTHER_CODING, P_OTHER_GENE, P_LEGACY, P_RSID]


def make_bundle(*, failed=(), variants=True, documents=True, searchable=True, second_candidate=False, observed=True, not_asked=(), leads_not_fetched=0, review=False,
                coding=True) -> dict:
    """A synthetic bundle in the layout litev_retrieval writes (bundle_version 2).
    ``not_asked`` holds (service, purpose, detail) of searches that were not asked;
    ``review`` marks the second publication a review (Europe PMC pubType 'Review')."""
    docs = {}
    if documents:
        docs["pmid:999999901"] = {"type": "pmid", "id": "999999901", "title": "Synthetic report one", "published": "2026-03-14", "access": "abstract", "url": "https://example.org/1", "pub_types": ["Journal Article"],
                                  "retrieved": "2026-12-06", "passages": [{"n": i, "section": "ABSTRACT", "type": "abstract", "text": t} for i, t in enumerate(PASSAGES)]}
        docs["pmid:999999902"] = {"type": "pmid", "id": "999999902", "title": "Synthetic report two", "published": "2022-08-30", "access": "abstract", "url": "https://example.org/2",
                                  "pub_types": ["Review", "Journal Article"] if review else ["Journal Article"],
                                  "retrieved": "2026-12-06", "passages": [{"n": 0, "section": "ABSTRACT", "type": "abstract", "text": P_PATIENT + " " + P_FAMILY}]}
        docs["pmid:999999903"] = {"type": "pmid", "id": "999999903", "title": "Synthetic report three", "published": "2024-02-02", "access": "abstract", "url": "https://example.org/3", "pub_types": ["Journal Article"],
                                  "retrieved": "2026-12-06", "passages": [{"n": i, "section": "ABSTRACT", "type": "abstract", "text": t} for i, t in enumerate(NAMING)]}
        docs["fact:HGNC:99999901:f1"] = {"type": "database", "id": "SYN:0001", "database": "SyntheticAssayDB", "release": "2026-01", "title": "SyntheticAssayDB SYN:0001", "published": "2025-01-01",
                                         "access": "record", "url": "https://example.org/f1", "retrieved": "2026-12-06", "passages": [{"n": 0, "section": "fact f1, statement", "type": "field", "text": P_ASSAY}]}
    variant = {"variant_key": VARIANT, "hgvs_c": "c.100A>G", "hgvs_p": "p.(Lys34Glu)", "rs_id": None, "names": ["100A>G", "K34E", "Lys34Glu", "c.100A>G", "p.K34E", "p.Lys34Glu", "rs999"] if searchable else [],
               "coding_names": ["100A>G", "c.100A>G"] if searchable and coding else [],
               "searchable": searchable, "litvar": {"status": "ok", "id": None, "detail": None}, "clinvar": {"status": "not_found", "variation_id": None, "detail": None}, "clinvar_documents": []}
    failed = sorted(failed)
    asked = [{"service": service, "purpose": purpose, "variant_key": VARIANT if purpose == "variant" else None, "detail": detail} for service, purpose, detail in not_asked]
    cand = {"key": "CASE001|HGNC:99999901|AD", "case_id": "CASE001", "gene_id": "HGNC:99999901", "gene_symbol": "FAKE1", "moi": "AD", "genome_build": "GRCh38",
            "variants": [variant] if variants else [], "lookups": [], "failed_services": failed,
            "line_status": {line: {"failed_services": [s for s in CFG["line_services"][line] if s in failed], "not_asked": [a for a in asked if a["purpose"] in CFG["line_searches"][line]]} for line in LINES},
            "leads": {}, "leads_not_fetched": leads_not_fetched, "leads_left_out": 0, "documents": sorted(docs), "gene_facts": {"status": "not_given", "n_facts": 0}}
    cands = [cand]
    if second_candidate:
        cands.append({"key": "CASE001|HGNC:99999905|ANY", "case_id": "CASE001", "gene_id": "HGNC:99999905", "gene_symbol": "FAKE5", "moi": "ANY", "genome_build": "GRCh38", "variants": [], "lookups": [],
                      "failed_services": [], "line_status": {line: {"failed_services": [], "not_asked": []} for line in LINES}, "leads": {}, "leads_not_fetched": 0, "leads_left_out": 0, "documents": [],
                      "gene_facts": {"status": "not_given", "n_facts": 0}})
    terms = [{"hpo_id": "HP:0001159", "hpo_label": "Syndactyly"}, {"hpo_id": "HP:0001363", "hpo_label": "Craniosynostosis"}] if observed else []
    return {"bundle_version": "2", "retrieved": "2026-12-06", "cutoff": None, "excluded_sources": [], "inputs": {}, "max_documents_per_candidate": 30,
            "hpo_terms": {"observed": terms, "n_excluded_not_shown": 0}, "candidates": cands, "documents": docs}


def claim(claim_id: str, line: str, basis: list[str], quote: str, *, doc: str = "pmid:999999901", tier: str = "very_strong", direction: str = "for", hpo=("HP:0001159",), **more) -> dict:
    """One claim. Unless a test says otherwise it is its own item (``item`` is its id) with
    a full share, so that tests of other rules are not about merging or the share."""
    out = {"claim_id": claim_id, "case_id": "CASE001", "gene_id": "HGNC:99999901", "moi": "AD", "line": line, "basis": basis,
           "variant_keys": [VARIANT] if line in ("same_variant", "similar_variants") else [], "direction": direction, "proposed_tier": tier, "item": f"item of {claim_id}", "share": 1.0,
           "rationale": "Synthetic claim.", "matched_hpo_ids": list(hpo), "sources": [{"document": doc, "quote": quote}]}
    out.update(more)
    return {k: v for k, v in out.items() if v is not DROP}


DROP = object()  # claim(..., share=DROP) leaves the field out


def claims_doc(claims: list[dict], reviewed_lines=tuple(LINES)) -> dict:
    return {"claims_version": "1", "bundle_sha256": SHA, "producer": {"model": "synthetic-model", "effort": "high"},
            "reviewed": [{"case_id": "CASE001", "gene_id": "HGNC:99999901", "moi": "AD", "lines": list(reviewed_lines)}], "claims": claims}


LYS34ARG = {"gene_symbol": "FAKE1", "hgvs_p": "p.(Lys34Arg)", "hgvs_c": None}
PARALOGUE = {"gene_symbol": "FAKE7", "hgvs_p": "p.(Lys34Arg)", "hgvs_c": None}
STATUS = {grading.similar_key(v): {"status": "not_in_clinvar", "variation_ids": []} for v in (LYS34ARG, PARALOGUE)}


def grade(bundle, doc, similar=None, cfg=CFG):
    return grading.grade(bundle, doc, cfg, bundle_sha256=SHA, similar_status=STATUS if similar is None else similar, skill_version="0.2.0", schema_dir=SCHEMAS)


def rows_of(result, line, counted=None):
    rows = [r for r in result["rows"] if r["line"] == line]
    return rows if counted is None else [r for r in rows if (r["value"] != 0) == counted]


# ------------------------------------------------------- known answers, PLAN 7.2

KNOWN = [
    # line, basis, quote, extra, expected tier, expected sign: PLAN.md 7.2 "Cap for" and "Cap against", one item alone
    ("same_variant", ["published_patient_same_variant"], P_PATIENT, {}, "moderate", 1),            # "Moderate; strong with two independent lines"
    ("same_variant", ["functional_assay_same_variant"], P_ASSAY, {}, "moderate", 1),
    ("same_variant", ["functional_assay_same_variant"], P_ASSAY, {"hpo": (), "direction": "against"}, "supporting", -1),  # cap against: "Supporting"
    ("similar_variants", ["same_residue_variant"], P_RESIDUE, {"similar_variant": LYS34ARG}, "moderate", 1),       # "Moderate"
    ("similar_variants", ["same_domain_variant"], P_RESIDUE, {"similar_variant": LYS34ARG}, "supporting", 1),      # "supporting for the same domain, cluster or paralogue-equivalent position"
    ("similar_variants", ["variant_cluster"], P_RESIDUE, {"similar_variant": LYS34ARG}, "supporting", 1),
    ("similar_variants", ["paralogue_equivalent_variant"], P_RESIDUE, {"similar_variant": PARALOGUE}, "supporting", 1),
    ("same_gene_other_patients", ["other_patient_same_gene"], P_FAMILY, {}, "supporting", 1),         # "supporting with one"
    ("model_organism", ["mouse_model"], P_MOUSE, {"hpo": ("HP:0001159", "HP:0001363")}, "moderate", 1),  # "reproduces at least two of the patient's specific features"
    ("model_organism", ["mouse_model"], P_MOUSE, {"hpo": ("HP:0001159",)}, "supporting", 1),          # "supporting for a partial match"
    ("model_organism", ["rescue_experiment"], P_RESCUE, {"hpo": ("HP:0001159",)}, "moderate", 1),     # "or a rescue experiment"
    ("model_organism", ["cell_model"], P_RESCUE, {"hpo": ("HP:0001159", "HP:0001363")}, "supporting", 1),  # "or a cell-level model only"
    ("gene_function", ["direct_interaction"], P_FUNCTION, {}, "supporting", 1),                       # "Supporting"
    ("gene_function", ["direct_function"], P_FUNCTION, {}, "supporting", 1),
]


@pytest.mark.parametrize("line,basis,quote,extra,tier,sign", KNOWN)
def test_one_item_is_graded_as_the_table_of_plan_7_2_says(line, basis, quote, extra, tier, sign):
    """PLAN.md 7.2, table 'Evidence lines and caps': every claim here proposes very_strong
    and the row comes out at the cap the table gives one item of that kind."""
    result = grade(make_bundle(), claims_doc([claim("c1", line, basis, quote, **extra)]))
    (row,) = rows_of(result, line, counted=True)
    assert row["tier"] == tier
    assert (row["value"] > 0) == (sign > 0) and abs(row["value"]) == 1.0
    assert all(s["verified"] for s in row["sources"]) and row["sources"]
    assert row["producer"] == {"skill": "literature-evidence", "version": "0.2.0", "model": "synthetic-model", "effort": "high"}
    assert row["sources"][0]["published"] == "2026-03-14" and row["sources"][0]["locator"]


def test_a_proposed_tier_below_the_cap_is_kept():
    result = grade(make_bundle(), claims_doc([claim("c1", "same_variant", ["published_patient_same_variant"], P_PATIENT, tier="supporting", share=0.5)]))
    (row,) = rows_of(result, "same_variant", counted=True)
    assert (row["tier"], row["value"]) == ("supporting", 0.5)


@pytest.mark.parametrize("line,basis,quote", [
    ("same_variant", ["published_patient_same_variant"], P_PATIENT),
    ("similar_variants", ["same_residue_variant"], P_RESIDUE),
    ("same_gene_other_patients", ["other_patient_same_gene"], P_FAMILY),
    ("model_organism", ["mouse_model"], P_MOUSE),
    ("gene_function", ["direct_function"], P_FUNCTION),
])
def test_only_a_functional_assay_of_the_same_variant_can_count_against(line, basis, quote):
    """PLAN.md 7.2 'Cap against': None on lines 2 to 5; contracts/README.md: 'a patient
    report is not evidence against'."""
    extra = {"similar_variant": LYS34ARG} if line == "similar_variants" else {}
    result = grade(make_bundle(), claims_doc([claim("c1", line, basis, quote, direction="against", **extra)]))
    assert all(r["value"] == 0 for r in rows_of(result, line))
    assert any("against" in d["reasons"][0] for d in result["decisions"] if d["claim_id"] == "c1")


# --------------------------------------------------------------- verification


def test_a_quote_that_is_not_in_the_text_scores_zero_and_stays_on_record():
    altered = P_PATIENT.replace("syndactyly", "polydactyly")
    result = grade(make_bundle(), claims_doc([claim("c1", "same_variant", ["published_patient_same_variant"], altered)]))
    (row,) = rows_of(result, "same_variant")
    assert (row["value"], row["tier"], row["assessable"]) == (0, None, True)
    assert row["sources"][0]["verified"] is False and row["sources"][0]["quote"] == altered
    assert "quote" in result["decisions"][0]["reasons"][0]


@pytest.mark.parametrize("change,word", [
    ({"doc": "pmid:123"}, "document"),                      # not a document of the bundle
    ({"hpo": ()}, "phenotype"),                             # no feature of the patient
    ({"hpo": ("HP:0000001",)}, "phenotype"),                # a term the patient does not have
])
def test_a_patient_claim_that_fails_a_check_scores_zero(change, word):
    result = grade(make_bundle(), claims_doc([claim("c1", "same_variant", ["published_patient_same_variant"], P_PATIENT, **change)]))
    assert not rows_of(result, "same_variant", counted=True)
    assert word in " ".join(result["decisions"][0]["reasons"])


def test_a_patient_report_that_does_not_spell_the_variant_scores_zero():
    """AGENTS.md: 'Evidence for one allele is never read from another'. P_RESIDUE reports
    p.Lys34Arg, another change at the residue of the candidate's p.Lys34Glu."""
    result = grade(make_bundle(), claims_doc([claim("c1", "same_variant", ["published_patient_same_variant"], P_RESIDUE)]))
    assert not rows_of(result, "same_variant", counted=True)
    assert "spell" in " ".join(result["decisions"][0]["reasons"])


def test_a_short_quote_verifies_nothing_unless_it_is_a_whole_field():
    result = grade(make_bundle(), claims_doc([claim("c1", "gene_function", ["direct_function"], "FAKE1 binds FAKE9")]))
    assert not rows_of(result, "gene_function", counted=True)


def test_a_database_record_supports_an_assay_and_not_a_patient():
    """contracts/README.md: a functional-assay row 'cites a publication or a record of an
    assay database'; a patient row 'cites at least one publication'."""
    bundle = make_bundle()
    ok = grade(bundle, claims_doc([claim("c1", "same_variant", ["functional_assay_same_variant"], P_ASSAY, doc="fact:HGNC:99999901:f1")]))
    (row,) = rows_of(ok, "same_variant", counted=True)
    assert (row["sources"][0]["type"], row["sources"][0]["id"], row["sources"][0]["database"]) == ("database", "SYN:0001", "SyntheticAssayDB")
    bad = grade(bundle, claims_doc([claim("c1", "same_gene_other_patients", ["other_patient_same_gene"], P_ASSAY, doc="fact:HGNC:99999901:f1")]))
    assert not rows_of(bad, "same_gene_other_patients", counted=True)


@given(quote=st.text(alphabet=st.sampled_from(sorted(set(ALL_TEXT))), min_size=1, max_size=60), line=st.sampled_from(LINES))
@settings(deadline=None, max_examples=150)
def test_property_a_quote_absent_from_the_fetched_text_never_scores(quote, line):
    """Built from the letters of the text itself, so near misses are common; whenever the
    quote is not a substring of a passage of the cited document, no row has a value."""
    basis = {"same_variant": ["published_patient_same_variant"], "similar_variants": ["same_residue_variant"], "same_gene_other_patients": ["other_patient_same_gene"],
             "model_organism": ["rescue_experiment"], "gene_function": ["direct_function"]}[line]
    extra = {"similar_variant": LYS34ARG} if line == "similar_variants" else {}
    result = grade(make_bundle(), claims_doc([claim("c1", line, basis, quote, **extra)]))
    if not any(quote in p for p in PASSAGES):
        assert all(r["value"] == 0 for r in result["rows"])
    for row in result["rows"]:
        if row["value"] != 0:
            assert all(s["verified"] and s["quote"] in ALL_TEXT for s in row["sources"])


# ------------------------------------------------- not assessable, never negative


@given(failed=st.sets(st.sampled_from(["europepmc", "pubtator3", "litvar2", "clinvar"])), with_claims=st.booleans(), documents=st.booleans(), variants=st.booleans(), searchable=st.booleans())
@settings(deadline=None, max_examples=120)
def test_property_a_missing_or_failed_service_gives_not_assessable_never_negative(failed, with_claims, documents, variants, searchable):
    """PLAN.md 7.4: not assessable is never negative. Whatever failed and whatever was or
    was not read, no filler row has a value, and a line one of whose services failed is
    never reported as 'looked and found nothing'."""
    bundle = make_bundle(failed=failed, documents=documents, variants=variants, searchable=searchable)
    result = grade(bundle, claims_doc([]) if with_claims else None)
    assert {r["line"] for r in result["rows"]} == set(LINES)
    for row in result["rows"]:
        assert row["value"] == 0 and row["tier"] is None and not row["sources"]
        line_failed = [s for s in CFG["line_services"][row["line"]] if s in failed]
        if line_failed:
            assert row["assessable"] is False and row["not_assessable_reason"]
        if row["line"] in ("same_variant", "similar_variants") and (not variants or not searchable):
            assert row["assessable"] is False
        if documents and not with_claims:
            assert row["assessable"] is False, "documents that nobody read are not 'nothing found'"


def test_filler_rows_say_who_looked():
    """contracts/README.md: 'value 0 with no sources when it looked and found nothing,
    assessable false when it could not look'; producer model and effort are null for rows
    written by code alone."""
    read = grade(make_bundle(), claims_doc([]))
    assert all(r["assessable"] and r["producer"]["model"] == "synthetic-model" for r in read["rows"])
    unread = grade(make_bundle(), None)
    assert all(not r["assessable"] and r["producer"]["model"] is None and "not read" in r["not_assessable_reason"] for r in unread["rows"])
    part = grade(make_bundle(), claims_doc([], reviewed_lines=("gene_function",)))
    assert {r["line"] for r in part["rows"] if r["assessable"]} == {"gene_function"}
    empty = grade(make_bundle(documents=False), None)
    assert all(r["assessable"] and r["producer"]["model"] is None for r in empty["rows"]), "the services answered and returned nothing: code can say so"
    gene_only = grade(make_bundle(variants=False), claims_doc([]))
    assert [r["assessable"] for r in gene_only["rows"] if r["line"] in ("same_variant", "similar_variants")] == [False, False]
    assert all(r["variant_keys"] == [VARIANT] for r in read["rows"] if r["line"] in ("same_variant", "similar_variants"))


# ------------------------------------------------------------ similar variants


def test_similar_variant_rows_carry_the_clinvar_status_code_found():
    c = claim("c1", "similar_variants", ["same_residue_variant"], P_RESIDUE, similar_variant=LYS34ARG)
    key = grading.similar_key(LYS34ARG)
    absent = grade(make_bundle(), claims_doc([c]), similar={key: {"status": "not_in_clinvar", "variation_ids": []}})
    assert rows_of(absent, "similar_variants", counted=True)[0]["basis"] == ["same_residue_variant", "similar_variant_not_in_clinvar"]
    held = grade(make_bundle(), claims_doc([c]), similar={key: {"status": "in_clinvar", "variation_ids": ["999999903"]}})
    assert "similar_variant_in_clinvar" in rows_of(held, "similar_variants", counted=True)[0]["basis"]
    for unknown in ({key: {"status": "undetermined", "variation_ids": []}}, {}):
        result = grade(make_bundle(), claims_doc([c]), similar=unknown)
        (row,) = rows_of(result, "similar_variants")
        assert row["assessable"] is False and row["value"] == 0, "an unknown ClinVar status is not 'not in ClinVar'"


@pytest.mark.parametrize("basis,similar,quote,counts", [
    (["same_residue_variant"], {"gene_symbol": "FAKE1", "hgvs_p": "p.(Lys34Arg)", "hgvs_c": None}, P_RESIDUE, True),
    (["same_residue_variant"], {"gene_symbol": "FAKE1", "hgvs_p": "p.(Lys35Arg)", "hgvs_c": None}, P_RESIDUE, False),   # another residue
    (["same_residue_variant"], {"gene_symbol": "FAKE1", "hgvs_p": "p.(Lys34Glu)", "hgvs_c": None}, P_PATIENT, False),   # the same change is not 'a different change'
    (["same_amino_acid_change"], {"gene_symbol": "FAKE1", "hgvs_p": "p.(Lys34Glu)", "hgvs_c": "c.100A>G"}, P_PATIENT, False),  # the candidate's own variant
    (["same_residue_variant"], {"gene_symbol": "FAKE1", "hgvs_p": None, "hgvs_c": None}, P_RESIDUE, False),             # no name to confirm with
])
def test_the_kind_of_a_similar_variant_is_confirmed_from_its_name(basis, similar, quote, counts):
    status = {grading.similar_key(similar): {"status": "not_in_clinvar", "variation_ids": []}}
    result = grade(make_bundle(), claims_doc([claim("c1", "similar_variants", basis, quote, similar_variant=similar)]), similar=status)
    assert bool(rows_of(result, "similar_variants", counted=True)) is counts


# ------------------------------------------------------------- items and order


def test_claims_the_reader_gives_one_identity_are_one_item_and_a_report_plus_an_assay_are_two():
    """PLAN.md 7.2 line 1: 'strong with two independent lines (two reports, or a report
    plus functional data)'. contracts/README.md, 'Evidence rows': 'A report and a functional
    assay of the same variant are two rows'. Two claims the reader files under one item
    are one row; a family the reader names differently is, by the reader's statement,
    another family."""
    a = claim("c1", "same_variant", ["published_patient_same_variant"], P_PATIENT, item="family 1")
    b = claim("c2", "same_variant", ["published_patient_same_variant"], P_PATIENT, hpo=("HP:0001363",), item="Family  1")
    other = claim("c3", "same_variant", ["published_patient_same_variant"], P_PATIENT, doc="pmid:999999902", item="family 2")
    assay = claim("c4", "same_variant", ["functional_assay_same_variant"], P_ASSAY, item="family 1")
    result = grade(make_bundle(), claims_doc([a, b, other, assay]))
    counted = rows_of(result, "same_variant", counted=True)
    assert sorted(r["sources"][0]["id"] + ":" + r["basis"][0] for r in counted) == ["999999901:functional_assay_same_variant", "999999901:published_patient_same_variant", "999999902:published_patient_same_variant"]
    (dup,) = [d for d in result["decisions"] if d["claim_id"] == "c2"]
    assert dup["outcome"] == "duplicate" and dup["duplicate_of"] == "c1" and "family 1" in dup["reasons"][0]
    assert dup["evidence_id"] == next(d["evidence_id"] for d in result["decisions"] if d["claim_id"] == "c1"), "the merged claim points at the row that holds its item"


def test_several_families_of_one_paper_are_several_rows():
    """contracts/README.md, 'Evidence rows': 'A paper with three unrelated families is three
    rows citing the same source at different places.' (final review F1.1)"""
    claims = [claim(f"c{i}", "same_gene_other_patients", ["other_patient_same_gene"], P_FAMILY, item=f"family {i}") for i in (1, 2, 3)]
    rows = rows_of(grade(make_bundle(), claims_doc(claims)), "same_gene_other_patients", counted=True)
    assert len(rows) == 3 and {r["sources"][0]["id"] for r in rows} == {"999999901"}


def test_one_family_cited_by_two_documents_is_one_row_with_both_sources():
    """contracts/README.md, 'Evidence rows': 'Two papers on the same family are one row with
    two sources'; 'Of several sources for one item the earliest decides whether the base can
    already hold it', so the merged row keeps the source of 2022 beside that of 2026
    (final review F1.2)."""
    a = claim("c1", "same_gene_other_patients", ["other_patient_same_gene"], P_FAMILY, item="the two siblings")
    b = claim("c2", "same_gene_other_patients", ["other_patient_same_gene"], P_FAMILY, doc="pmid:999999902", item="The two siblings")
    (row,) = rows_of(grade(make_bundle(), claims_doc([a, b])), "same_gene_other_patients", counted=True)
    assert sorted((s["id"], s["published"]) for s in row["sources"]) == [("999999901", "2026-03-14"), ("999999902", "2022-08-30")]
    assert all(s["verified"] for s in row["sources"])


def test_a_review_quoted_for_two_families_does_not_make_them_one():
    """Final review F1.3: two families in two papers are two rows; a quote from one shared
    document on both claims must leave them two (PLAN.md 7.4, more evidence never lowers)."""
    a = claim("c1", "same_gene_other_patients", ["other_patient_same_gene"], P_FAMILY, item="family A")
    b = claim("c2", "same_gene_other_patients", ["other_patient_same_gene"], P_FAMILY, doc="pmid:999999902", item="family B")
    before = rows_of(grade(make_bundle(), claims_doc([a, b])), "same_gene_other_patients", counted=True)
    shared = {"document": "pmid:999999902", "quote": P_PATIENT}
    a2, b2 = copy.deepcopy(a), copy.deepcopy(b)
    a2["sources"].append(shared)
    b2["sources"].append(shared)
    after = rows_of(grade(make_bundle(), claims_doc([a2, b2])), "same_gene_other_patients", counted=True)
    assert len(before) == len(after) == 2


def _random_claims():
    kinds = [
        ("same_variant", ["published_patient_same_variant"], P_PATIENT), ("same_variant", ["functional_assay_same_variant"], P_ASSAY),
        ("similar_variants", ["same_residue_variant"], P_RESIDUE), ("similar_variants", ["same_domain_variant"], P_RESIDUE), ("similar_variants", ["same_residue_variant", "variant_cluster"], P_RESIDUE),
        ("same_gene_other_patients", ["other_patient_same_gene"], P_FAMILY), ("model_organism", ["mouse_model"], P_MOUSE), ("model_organism", ["zebrafish_model"], P_MOUSE),
        ("model_organism", ["rescue_experiment", "cell_model"], P_RESCUE), ("model_organism", ["cell_model"], P_RESCUE), ("gene_function", ["direct_function", "direct_interaction"], P_FUNCTION),
        ("gene_function", ["interactome_proximity"], P_FUNCTION), ("gene_function", ["direct_function"], "this sentence is in no passage of the bundle"),
    ]

    @st.composite
    def one(draw, index):
        line, basis, quote = draw(st.sampled_from(kinds))
        extra = {"similar_variant": LYS34ARG} if line == "similar_variants" else {}
        share = draw(st.sampled_from([None, 0.25, 0.5, 1.0]))
        extra["share"] = DROP if share is None else share
        extra["item"] = draw(st.sampled_from(["family A", "family B", "Family  a", "the knockout line"]))
        return claim(f"c{index}", line, basis, quote, doc=draw(st.sampled_from(["pmid:999999901", "pmid:999999902", "pmid:404"])), tier=draw(st.sampled_from(["supporting", "moderate", "strong", "very_strong"])),
                     direction=draw(st.sampled_from(["for", "for", "against"])), hpo=draw(st.sampled_from([(), ("HP:0001159",), ("HP:0001159", "HP:0001363"), ("HP:0000001",)])), **extra)

    return st.integers(0, 6).flatmap(lambda n: st.tuples(*[one(i) for i in range(n)])).map(list)


@given(claims=_random_claims())
@settings(deadline=None, max_examples=150)
def test_property_no_row_counts_when_no_matched_term_is_an_observed_term_of_the_patient(claims):
    """Set membership only: a claim counts for a candidate only if one of its
    ``matched_hpo_ids`` is among the patient's observed terms (PLAN.md 7.4, 'Evidence must
    be phenotype-specific'). Here the patient's one term is none the claims list. Whether
    the quoted text really reports the listed feature is the reader's statement and no
    code checks it (SKILL.md, Known limits), so this is not a test of the shuffled-pair
    criterion of PLAN.md 9.2."""
    bundle = make_bundle()
    bundle["hpo_terms"]["observed"] = [{"hpo_id": "HP:0000252", "hpo_label": "Microcephaly"}]
    assert all(r["value"] <= 0 for r in grade(bundle, claims_doc(claims))["rows"])


# PLAN.md 7.2: the most one row of each line can be, for and against
LINE_CAP = {"same_variant": "moderate", "similar_variants": "moderate", "same_gene_other_patients": "supporting", "model_organism": "moderate", "gene_function": "supporting"}


@given(claims=_random_claims())
@settings(deadline=None, max_examples=200)
def test_property_no_tier_exceeds_its_cap_and_every_row_is_contract_valid(claims):
    result = grade(make_bundle(second_candidate=True), claims_doc(claims))
    rows = result["rows"]
    assert cio.validate_rows(rows, cio.load_schema("evidence-row", SCHEMAS)) == []
    for row in rows:
        assert RANK[row["tier"]] <= RANK[LINE_CAP[row["line"]]]
        if row["value"] < 0:
            assert row["line"] == "same_variant" and row["basis"] == ["functional_assay_same_variant"] and row["tier"] == "supporting"
        if row["value"] != 0:
            assert row["sources"] and all(s["verified"] for s in row["sources"]) and row["tier"] is not None
        else:
            assert row["tier"] is None
    assert {(r["gene_id"], r["line"]) for r in rows} == {(g, line) for g in ("HGNC:99999901", "HGNC:99999905") for line in LINES}


@given(claims=_random_claims(), seed=st.randoms(use_true_random=False))
@settings(deadline=None, max_examples=100)
def test_property_output_does_not_depend_on_input_order(claims, seed):
    bundle = make_bundle(second_candidate=True)
    expected = grade(bundle, claims_doc(claims))
    shuffled_claims = list(claims)
    seed.shuffle(shuffled_claims)
    other = copy.deepcopy(bundle)
    other["candidates"].reverse()
    other["documents"] = dict(reversed(list(other["documents"].items())))
    for cand in other["candidates"]:
        cand["documents"].reverse()
    doc = claims_doc(shuffled_claims)
    for c in doc["claims"]:
        c["matched_hpo_ids"].reverse()
        c["basis"] = list(reversed(c["basis"]))
    assert grade(other, doc)["rows"] == expected["rows"]


# PLAN.md 7.1, tier table, column Odds, typed from the plan (supporting 2.08, moderate 4.33,
# strong 18.7, very strong 350), and its formula "D_modality = sum over its lines of ln(tier
# odds) x value": what a row adds is its value times the logarithm of the odds of its tier.
PLAN_ODDS = {"supporting": 2.08, "moderate": 4.33, "strong": 18.7, "very_strong": 350}


def adds(row: dict) -> float:
    return math.log(PLAN_ODDS[row["tier"]]) * abs(row["value"]) if row["tier"] else 0.0


def _best(result) -> dict:
    best = {}
    for row in result["rows"]:
        key = (row["gene_id"], row["line"], row["value"] < 0)
        best[key] = max(best.get(key, 0.0), adds(row))
    return best


SUPPORTING_IN_FULL = claim("c0", "same_variant", ["published_patient_same_variant"], P_PATIENT, tier="supporting", item="family A", share=1.0)
MODERATE_IN_PART = claim("c0", "same_variant", ["published_patient_same_variant"], P_PATIENT, tier="moderate", item="family A", share=0.25)


@given(claims=_random_claims(), more=_random_claims())
@example(claims=[SUPPORTING_IN_FULL], more=[MODERATE_IN_PART])  # gate 1 of 0.2.2, 2026-12-14: the row fell from supporting at 1.0 to moderate at 0.25 (0.2.1 does the same)
@example(claims=[MODERATE_IN_PART], more=[SUPPORTING_IN_FULL])
@settings(deadline=None, max_examples=150)
def test_property_more_evidence_never_lowers_a_row(claims, more):
    """PLAN.md 7.4, required tests: 'monotonicity (more supporting evidence never lowers a
    score)'. Adding claims never lowers the best row of a line, in either direction, by the
    plan's own measure (PLAN.md 7.1: ln(tier odds) x value); and a claim with one more
    matched feature or a higher proposed tier never grades lower."""
    claims, more = copy.deepcopy(claims), copy.deepcopy(more)
    for i, c in enumerate(more):
        c["claim_id"] = f"m{i}"
    before = _best(grade(make_bundle(), claims_doc(claims)))
    after = _best(grade(make_bundle(), claims_doc(claims + more)))
    for key, weight in before.items():
        assert after.get(key, 0.0) >= weight - 1e-9, key
    stronger = copy.deepcopy(claims)
    for c in stronger:
        c["matched_hpo_ids"] = sorted(set(c["matched_hpo_ids"]) | {"HP:0001159", "HP:0001363"})
        c["proposed_tier"] = "very_strong"
        c["share"] = 1.0
    raised = _best(grade(make_bundle(), claims_doc(stronger)))
    for key, weight in before.items():
        assert raised.get(key, 0.0) >= weight


@pytest.mark.parametrize("first,second,tier,value", [
    # by the ln(odds) column: supporting in full adds 0.732 x 1.0 = 0.732; moderate at a quarter adds 1.464 x 0.25 = 0.366
    (("supporting", 1.0), ("moderate", 0.25), "supporting", 1.0),
    # moderate at 0.9 adds 1.464 x 0.9 = 1.318, supporting in full 0.732
    (("moderate", 0.9), ("supporting", 1.0), "moderate", 0.9),
    # the same tier: the larger share
    (("moderate", 0.25), ("moderate", 0.5), "moderate", 0.5),
    # supporting at 0.6 adds 0.732 x 0.6 = 0.439, moderate at a quarter 0.366
    (("supporting", 0.6), ("moderate", 0.25), "supporting", 0.6),
])
def test_of_several_claims_about_one_item_the_one_that_adds_most_gives_the_row(first, second, tier, value):
    """Known answers worked by hand from PLAN.md 7.1 (tier table: ln(odds) 0.732 supporting,
    1.464 moderate; 'D_modality = sum over its lines of ln(tier odds) x value'), none of
    them near a tie. SKILL.md,
    Methodology, 'Items': claims of one item are one row and 'the best graded gives tier and
    value'. The best graded is the claim whose row would add most; until 0.2.1 it was the
    one of the highest tier, so that a moderate claim at a quarter replaced a supporting
    claim in full and the row added half of what it had (gate 1, 2026-12-14). The row
    carries the sources of both claims, whichever comes first."""
    a = claim("c1", "same_variant", ["published_patient_same_variant"], P_PATIENT, tier=first[0], share=first[1], item="family A")
    b = claim("c2", "same_variant", ["published_patient_same_variant"], P_PATIENT, tier=second[0], share=second[1], item="Family  a", doc="pmid:999999902")
    for claims in ([a, b], [b, a]):
        result = grade(make_bundle(), claims_doc(claims))
        (row,) = rows_of(result, "same_variant", counted=True)
        assert (row["tier"], row["value"]) == (tier, value)
        assert sorted(s["id"] for s in row["sources"]) == ["999999901", "999999902"]
        assert sorted(d["outcome"] for d in result["decisions"]) == ["counted", "duplicate"]


@given(grades=st.lists(st.tuples(st.sampled_from(["supporting", "moderate", "strong", "very_strong"]), st.sampled_from([0.1, 0.25, 0.5, 0.75, 1.0])), min_size=1, max_size=4), rng=st.randoms())
@settings(deadline=None, max_examples=60)
def test_property_the_row_of_an_item_adds_what_its_best_claim_adds(grades, rng):
    """One item, several claims with any proposed tiers and shares: the one row adds exactly
    what the best of them adds alone (PLAN.md 7.1 measure), in any order of the claims. So a
    further claim about an item can raise its row and can never lower it."""
    claims = [claim(f"c{i}", "same_variant", ["published_patient_same_variant"], P_PATIENT, tier=tier, share=share, item="family A") for i, (tier, share) in enumerate(grades)]
    alone = [adds(rows_of(grade(make_bundle(), claims_doc([c])), "same_variant", counted=True)[0]) for c in claims]
    (row,) = rows_of(grade(make_bundle(), claims_doc(claims)), "same_variant", counted=True)
    assert adds(row) == pytest.approx(max(alone))
    rng.shuffle(claims)
    (again,) = rows_of(grade(make_bundle(), claims_doc(claims)), "same_variant", counted=True)
    assert (again["tier"], again["value"]) == (row["tier"], row["value"])


# ------------------------------------------------------------ refused claims


@pytest.mark.parametrize("change,word", [
    ({"gene_id": "HGNC:99999999"}, "candidate"),
    ({"basis": ["mouse_model"]}, "line"),
    ({"variant_keys": ["9-9-A-G"]}, "variant_keys"),
    ({"variant_keys": []}, "variant_keys"),
    ({"basis": ["published_patient_same_variant", "functional_assay_same_variant"]}, "one tag"),
])
def test_a_claim_that_no_row_could_hold_is_refused(change, word):
    with pytest.raises(grading.ClaimsError, match=word):
        grade(make_bundle(), claims_doc([{**claim("c1", "same_variant", ["published_patient_same_variant"], P_PATIENT), **change}]))


def test_claims_for_another_bundle_or_with_repeated_ids_are_refused():
    doc = claims_doc([claim("c1", "gene_function", ["direct_function"], P_FUNCTION)])
    with pytest.raises(grading.ClaimsError, match="bundle"):
        grading.grade(make_bundle(), doc, CFG, bundle_sha256="b" * 64, similar_status={}, skill_version="0.2.0", schema_dir=SCHEMAS)
    doc["claims"].append(copy.deepcopy(doc["claims"][0]))
    with pytest.raises(grading.ClaimsError, match="claim_id"):
        grade(make_bundle(), doc)
    with pytest.raises(grading.ClaimsError, match="mouse_model"):
        grade(make_bundle(), claims_doc([claim("c1", "model_organism", ["mouse_model", "cell_model"], P_MOUSE)]))
    with pytest.raises(grading.ClaimsError):
        grade(make_bundle(), {"claims_version": "1", "claims": []})


# ------------------------------------------------------------ ClinVar label


def test_the_clinvar_label_is_recorded_by_code_and_never_counted():
    """contracts/README.md: 'a clinvar_assertion row has value 0 and cites ClinVar only'.
    The record is the real ClinVar Variation 13272 as recorded on 2026-12-06 (recorded/):
    NM_000141.5(FGFR2):c.755C>G (p.Ser252Trp), germline classification 'Pathogenic'."""
    clients, retrieval = _load("litev_clients"), _load("litev_retrieval")
    transport = clients.Transport("replay", replay_dir=SKILL_DIR / "recorded", config=CFG)
    status, _lookups, documents = retrieval.clinvar_exact(transport, CFG, "GRCh38", "10-121520163-G-C", "2026-12-06")
    assert status == {"status": "found", "variation_id": "13272", "detail": None}
    bundle = make_bundle()
    bundle["documents"].update(documents)
    cand = bundle["candidates"][0]
    cand["documents"] = sorted([*cand["documents"], *documents])
    cand["variants"][0].update(clinvar=status, clinvar_documents=sorted(documents))
    result = grade(bundle, None)
    (row,) = [r for r in result["rows"] if r["basis"] == ["clinvar_assertion"]]
    assert (row["line"], row["value"], row["tier"], row["assessable"]) == ("same_variant", 0, None, True)
    (source,) = row["sources"]
    assert (source["type"], source["id"], source["quote"], source["verified"]) == ("clinvar", "13272", "Pathogenic", True)
    assert row["producer"]["model"] is None and row["producer"]["effort"] is None
    cited = claim("c1", "same_variant", ["published_patient_same_variant"], "NM_000141.5(FGFR2):c.755C>G (p.Ser252Trp)", doc="clinvar:13272")
    assert not rows_of(grade(bundle, claims_doc([cited])), "same_variant", counted=True), "a ClinVar record alone is the label under another name"


# ---------------------------------------------- items and sources (final review F1)

GOOD_SOURCES = [{"document": "pmid:999999901", "quote": q} for q in PASSAGES] + [{"document": "pmid:999999902", "quote": q} for q in (P_PATIENT, P_FAMILY)]
BAD_SOURCES = [{"document": "pmid:999999901", "quote": "this sentence is in no passage of the bundle"}, {"document": "pmid:404", "quote": P_PATIENT}]


def _per_line(result, counted_only: bool) -> dict:
    return {line: sum(1 for r in result["rows"] if r["line"] == line and (r["value"] != 0 or not counted_only)) for line in LINES}


@given(claims=_random_claims(), data=st.data())
@settings(deadline=None, max_examples=200)
def test_property_adding_a_source_never_reduces_the_counted_rows_and_never_merges_items(claims, data):
    """PLAN.md 7.4 (more evidence never lowers) as contracts/README.md states it over rows:
    a row is one independent item. What is one item is the reader's ``item``, so a source
    added to a claim never changes how many rows a line has. A source whose quote is in the
    fetched text never takes a counted row away; where the claim already counted, the rows
    of every line stay as many as they were and no other claim changes its outcome
    (final review F1.3)."""
    if not claims:
        return
    index = data.draw(st.integers(0, len(claims) - 1))
    good = data.draw(st.booleans())
    source = dict(data.draw(st.sampled_from(GOOD_SOURCES if good else BAD_SOURCES)))
    before = grade(make_bundle(), claims_doc(claims))
    more = copy.deepcopy(claims)
    more[index]["sources"].append(source)
    after = grade(make_bundle(), claims_doc(more))
    was = next(d["outcome"] for d in before["decisions"] if d["claim_id"] == claims[index]["claim_id"])
    if good:
        for line in LINES:
            assert _per_line(after, True)[line] >= _per_line(before, True)[line]
        if was in ("counted", "duplicate"):
            assert _per_line(after, True) == _per_line(before, True) and _per_line(after, False) == _per_line(before, False)
            others_before = {d["claim_id"]: d["outcome"] for d in before["decisions"]}
            others_after = {d["claim_id"]: d["outcome"] for d in after["decisions"]}
            assert others_after == others_before


# ------------------------- missing phenotype and searches not asked (final review F3)

NOT_ASKED = [("litvar2", "variant", "LitVar2 is asked by rsID or by a protein substitution; the variant has neither"),
             ("europepmc", "gene_phenotype", "no observed HPO term was given"),
             ("pubtator3", "gene_phenotype", "PubTator3 holds no gene entity of this symbol"),
             ("europepmc", "gene_models", "the gene symbol cannot be quoted")]


@given(observed=st.booleans(), not_asked=st.sets(st.sampled_from(range(len(NOT_ASKED)))), leads=st.sampled_from([0, 7, 57]), with_claims=st.booleans(), documents=st.booleans())
@settings(deadline=None, max_examples=150)
def test_property_a_missing_phenotype_or_a_search_not_asked_is_never_assessed_with_nothing_found(observed, not_asked, leads, with_claims, documents):
    """PLAN.md 7.4: not assessable is never negative. PLAN.md 7.2 defines full support on
    lines 1 and 3 by an 'overlapping phenotype', on line 4 by 'the patient's specific
    features' and on line 5 by 'the phenotype's known biology'; this skill binds line 2 to a
    feature as well (phenotype_bound_tags). Without an observed term none of them can be
    judged, so none is 'assessed, nothing found'. A row that found nothing names every
    search of its line that was not asked and how many leads were not fetched, and never
    says that every search answered when one was not asked (final review F3)."""
    asked = [NOT_ASKED[i] for i in sorted(not_asked)]
    bundle = make_bundle(observed=observed, not_asked=asked, leads_not_fetched=leads if documents else 0, documents=documents)
    result = grade(bundle, claims_doc([]) if with_claims else None)
    assert {r["line"] for r in result["rows"]} == set(LINES)
    for row in result["rows"]:
        assert row["value"] == 0 and row["tier"] is None
        text = row["rationale"] + " " + row.get("not_assessable_reason", "")
        if not observed:
            assert row["assessable"] is False and "observed HPO term" in row["not_assessable_reason"]
        mine = [a for a in asked if a[1] in CFG["line_searches"][row["line"]]]
        for service, _purpose, detail in mine:
            assert service in text and detail in text
        if mine:
            assert "every search" not in text.lower()
        if leads and documents:
            assert f"{leads} further leads were not fetched" in text
        if documents and not with_claims:
            assert row["assessable"] is False


def test_a_claim_for_a_patient_without_observed_terms_is_not_assessable_and_not_a_zero():
    """PLAN.md 7.4: not assessable is never negative. With no observed term the overlap of
    a published patient with this patient was not judged; that is not a failed claim."""
    result = grade(make_bundle(observed=False), claims_doc([claim("c1", "same_gene_other_patients", ["other_patient_same_gene"], P_FAMILY, hpo=())]))
    (row,) = rows_of(result, "same_gene_other_patients")
    assert (row["assessable"], row["value"]) == (False, 0) and "observed HPO term" in row["not_assessable_reason"]
    assert result["decisions"][0]["outcome"] == "not_assessable"


def test_nothing_found_is_said_in_full_only_when_every_search_was_asked():
    read = grade(make_bundle(documents=False), claims_doc([]))
    assert all("Every search was asked and answered" in r["rationale"] for r in read["rows"])
    part = grade(make_bundle(documents=False, not_asked=[NOT_ASKED[0]]), claims_doc([]))
    (row,) = rows_of(part, "same_variant")
    assert row["assessable"] is True and "Every search" not in row["rationale"] and "Not asked: litvar2 variant" in row["rationale"]
    assert "Every search was asked and answered" in rows_of(part, "gene_function")[0]["rationale"], "LitVar2 is not a search of the function line"


# ------------------------------------------------------- share (final review F6)


def test_a_claim_without_a_share_is_refused_and_never_counts_in_full():
    """Decision of the main session on F6: ``share`` is required on every counted claim;
    without it the claim is a zero row with the reason, never a row of value 1."""
    result = grade(make_bundle(), claims_doc([claim("c1", "same_gene_other_patients", ["other_patient_same_gene"], P_FAMILY, share=DROP)]))
    (row,) = rows_of(result, "same_gene_other_patients")
    assert (row["value"], row["tier"], row["assessable"]) == (0, None, True)
    (decision,) = result["decisions"]
    assert decision["outcome"] == "zero" and "share" in " ".join(decision["reasons"])


# ----------------------------------------- restated reports (final review F5)


def test_a_review_that_restates_a_patient_report_must_give_the_date_of_that_report():
    """contracts/README.md, 'published': 'A source that restates an earlier report, such as
    a review or a database entry curated from a paper, takes the date of the report it
    restates and not its own.' The second publication is marked a review as Europe PMC
    marks one (pubType 'Review' in its answers of 2026-12-06)."""
    bundle = make_bundle(review=True)

    def one(**source_extra):
        c = claim("c1", "same_gene_other_patients", ["other_patient_same_gene"], P_FAMILY, doc="pmid:999999902")
        c["sources"][0].update(source_extra)
        return grade(bundle, claims_doc([c]))

    silent = one()
    assert not rows_of(silent, "same_gene_other_patients", counted=True)
    assert "restates_published" in " ".join(silent["decisions"][0]["reasons"])
    (dated,) = rows_of(one(restates_published="2019"), "same_gene_other_patients", counted=True)
    assert dated["sources"][0]["published"] == "2019", "the date of the report restated, not the review's 2022-08-30"
    (undated,) = rows_of(one(restates_published=None), "same_gene_other_patients", counted=True)
    assert undated["sources"][0]["published"] is None, "the review gives no date for the report: unknown, never the review's own date"
    later = one(restates_published="2024")
    assert not rows_of(later, "same_gene_other_patients", counted=True) and "later" in " ".join(later["decisions"][0]["reasons"])
    primary = grade(bundle, claims_doc([claim("c1", "same_gene_other_patients", ["other_patient_same_gene"], P_FAMILY)]))
    (row,) = rows_of(primary, "same_gene_other_patients", counted=True)
    assert row["sources"][0]["published"] == "2026-03-14", "a primary report keeps its own date and needs no restates_published"
    function = grade(bundle, claims_doc([claim("c1", "gene_function", ["direct_function"], P_PATIENT, doc="pmid:999999902")]))
    assert rows_of(function, "gene_function", counted=True), "the rule is for the kinds whose date the integrator reads (review_restates_tags)"


# ------------------------------------- naming the allele on line 1 (final review F8)


def _naming(quote: str, basis="published_patient_same_variant", **more):
    return grade(make_bundle(), claims_doc([claim("c1", "same_variant", [basis], quote, doc="pmid:999999903", **more)]))


def test_a_protein_name_or_an_rsid_alone_does_not_pass_line_1():
    """PLAN.md 7.2: line 1 is 'the same variant'; 'a causal variant at the same residue',
    and by 7.3 the 'same amino-acid change', is line 2. A protein-level name is shared by
    every nucleotide change that gives it, and an rsID by every allele at the site (final
    review F8: in the level-2 cache rs137853083 is on two STK11 records, c.738C>G and
    c.738C>T), so neither identifies the allele."""
    for quote in (P_PROTEIN_ONLY, P_RSID):
        result = _naming(quote)
        assert not rows_of(result, "same_variant", counted=True), quote
        assert "coding change" in " ".join(result["decisions"][0]["reasons"])


def test_a_protein_name_beside_another_coding_change_is_not_this_variant():
    """Final review F8, first test: the quote names the candidate's protein change with a
    different nucleotide change. That is PLAN.md 7.2 line 2, never line 1."""
    assert not rows_of(_naming(P_OTHER_CODING), "same_variant", counted=True)


def test_the_coding_change_in_another_gene_is_not_this_variant():
    """Final review F8, second test: 'c.100A>G' is a name in every gene. The quote, or the
    passage it stands in, must name the candidate's gene."""
    result = _naming(P_OTHER_GENE)
    assert not rows_of(result, "same_variant", counted=True)
    assert "FAKE1" in " ".join(result["decisions"][0]["reasons"])
    part = "The proband carried the heterozygous c.100A>G (p.Lys34Glu) variant"
    tied = grade(make_bundle(), claims_doc([claim("c1", "same_variant", ["published_patient_same_variant"], part)]))
    assert rows_of(tied, "same_variant", counted=True), "the gene is named in the passage the quote was cut from"


def test_a_variant_written_in_legacy_numbering_cannot_pass_line_1():
    """Final review F8, third test, and a known limit (SKILL.md): ClinVar Variation 12474,
    NM_003239.5(TGFB3):c.-30G>A, carries the alias '-36G-A, 5-PRIME UTR' (esummary of
    2026-12-06). A paper that writes a variant only in such older numbering gives no
    line-1 row. The row is a zero with its reason on record, never a negative."""
    result = _naming(P_LEGACY)
    (row,) = rows_of(result, "same_variant")
    assert (row["value"], row["assessable"]) == (0, True) and "coding change" in row["rationale"]


def test_a_variant_without_a_coding_name_cannot_pass_line_1():
    result = grade(make_bundle(coding=False), claims_doc([claim("c1", "same_variant", ["published_patient_same_variant"], P_PATIENT)]))
    assert not rows_of(result, "same_variant", counted=True)
    assert "coding" in " ".join(result["decisions"][0]["reasons"])


# ------------------- a quote cut out of a longer name (version 0.2.2, VALIDATION.md question 5)

FOURTH = "pmid:999999904"
P_LONGER = "The proband carried the heterozygous c.2100A>G variant in FAKE1 and had syndactyly and craniosynostosis."
P_WHOLE = "Her cousin carried the c.100A>G variant in FAKE1 and had syndactyly of both hands."
CUT = "100A>G variant in FAKE1 and had syndactyly"
P_LONGER_SYMBOL = "A c.100A>G variant of FAKE12 was found in a boy with syndactyly of both hands."


def bundle_with(passages: list[str], hgvs_c: str = "c.100A>G", elsewhere: list[str] | None = None) -> dict:
    """make_bundle() with a fourth publication that holds ``passages`` (and a fifth with
    ``elsewhere``); the candidate's variant is named ``hgvs_c``, with the two coding
    spellings the retrieval writes for it (the name and the name without ``c.``)."""
    bundle = make_bundle()
    for key, texts in ((FOURTH, passages), ("pmid:999999905", elsewhere)):
        if texts is not None:
            bundle["documents"][key] = {"type": "pmid", "id": key.split(":")[1], "title": "Synthetic report", "published": "2025-05-05", "access": "full_text", "url": "https://example.org/x",
                                        "pub_types": ["Journal Article"], "retrieved": "2026-12-06", "passages": [{"n": i, "section": "RESULTS", "type": "paragraph", "text": t} for i, t in enumerate(texts)]}
    bundle["candidates"][0]["documents"] = sorted(bundle["documents"])
    variant = bundle["candidates"][0]["variants"][0]
    variant.update(hgvs_c=hgvs_c, hgvs_p=None, names=sorted([hgvs_c, hgvs_c[2:]]), coding_names=sorted([hgvs_c, hgvs_c[2:]]))
    return bundle


def same_variant(quote: str, bundle: dict, doc: str = FOURTH, **more) -> dict:
    return grade(bundle, claims_doc([claim("c1", "same_variant", ["published_patient_same_variant"], quote, doc=doc, **more)]))


def test_a_quote_cut_out_of_a_longer_position_scores_zero_with_the_reason():
    """Known answer, from the rule and not from the code. PLAN.md 7.2, line 1, is 'Same
    variant', and AGENTS.md: 'Evidence for one allele is never read from another'. HGVS
    Nomenclature numbers the nucleotides of a coding sequence one by one
    (https://hgvs-nomenclature.org/stable/background/numbering/, read 2026-12-14), so
    c.2100 is another nucleotide than c.100. The passage reports c.2100A>G; the quote
    begins two characters into that name and reads '100A>G variant in FAKE1 ...'. Version
    0.2.1 counted it for c.100A>G at the proposed tier with value 1.0 (reproduced on this
    synthetic bundle on 2026-12-14; no such claim has been seen from a reader). By the
    rule it shows nothing about c.100A>G: value 0, no tier, the reason on record. The
    quote is still verified: its words are in the text."""
    result = same_variant(CUT, bundle_with([P_LONGER]), tier="supporting")
    (decision,) = result["decisions"]
    assert (decision["outcome"], decision["value"], decision["tier"]) == ("zero", 0, None)
    (row,) = rows_of(result, "same_variant")
    assert (row["value"], row["tier"], row["assessable"], row["basis"]) == (0, None, True, ["published_patient_same_variant"])
    assert row["sources"][0]["verified"] is True
    reason = " ".join(decision["reasons"])
    assert "c.2100A>G" in reason and "c.100A>G" in reason and "longer" in reason
    assert row["rationale"].startswith("Not counted:") and "c.2100A>G" in row["rationale"]


@pytest.mark.parametrize("hgvs_c,written,quote", [
    # https://hgvs-nomenclature.org/stable/background/numbering/ (read 2026-12-14): 'c.-1', 'c.*1', 'c.87+1', 'c.88-1' are positions of their own
    ("c.100A>G", "c.-100A>G", "100A>G variant in FAKE1 and had"),
    ("c.100A>G", "c.*100A>G", "100A>G variant in FAKE1 and had"),
    ("c.100A>G", "c.88+100A>G", "100A>G variant in FAKE1 and had"),
    ("c.100A>G", "c.88-100A>G", "100A>G variant in FAKE1 and had"),
    # the same names quoted whole: the quote is honest and still shows another position
    ("c.100A>G", "c.88+100A>G", "heterozygous c.88+100A>G variant in FAKE1"),
    ("c.100A>G", "c.2100A>G", "heterozygous c.2100A>G variant in FAKE1"),
    # https://hgvs-nomenclature.org/stable/recommendations/general/ (read 2026-12-14): "`_` (underscore) is used to indicate a range"; g. is a genomic reference sequence
    ("c.100del", "c.90_100del", "100del variant in FAKE1 and had"),
    ("c.100A>G", "g.100A>G", "100A>G variant in FAKE1 and had"),
    # https://hgvs-nomenclature.org/stable/recommendations/DNA/delins/ (read 2026-12-14): 'NC_000001.11:g.123delinsAC' is a deletion-insertion, not the deletion
    ("c.100del", "c.100delinsAC", "carried the heterozygous c.100del"),
])
def test_a_quote_from_inside_or_of_a_longer_hgvs_name_scores_zero(hgvs_c, written, quote):
    """Known answers from the HGVS pages named above: each passage reports the variant in
    ``written``, which is not the candidate's ``hgvs_c``."""
    passage = f"The proband carried the heterozygous {written} variant in FAKE1 and had syndactyly and craniosynostosis."
    assert quote in passage
    result = same_variant(quote, bundle_with([passage], hgvs_c=hgvs_c))
    (decision,) = result["decisions"]
    assert (decision["outcome"], decision["value"]) == ("zero", 0)
    assert not rows_of(result, "same_variant", counted=True)
    whole = f"The proband carried the heterozygous {hgvs_c} variant in FAKE1 and had syndactyly and craniosynostosis."
    assert rows_of(same_variant(whole[12:60], bundle_with([whole], hgvs_c=hgvs_c)), "same_variant", counted=True), "the candidate's own name in the same sentence counts"


def test_a_quote_counts_where_one_passage_of_its_document_writes_the_change_whole():
    """The quote is tested where it stands. The same words can stand twice in a document,
    once inside 'c.2100A>G' and once after the 'c.' of 'c.100A>G': then they are a quote of
    c.100A>G too, whichever passage comes first. A passage of another document is not the
    source the claim cites."""
    for passages in ([P_LONGER, P_WHOLE], [P_WHOLE, P_LONGER]):
        result = same_variant(CUT, bundle_with(passages))
        (row,) = rows_of(result, "same_variant", counted=True)
        assert (row["value"], row["tier"]) == (1.0, "moderate")
    apart = same_variant(CUT, bundle_with([P_LONGER], elsewhere=[P_WHOLE]))
    assert apart["decisions"][0]["outcome"] == "zero" and "c.2100A>G" in " ".join(apart["decisions"][0]["reasons"])


def test_a_gene_symbol_cut_out_of_a_longer_symbol_does_not_tie_the_quote_to_the_gene():
    """The same fault on the gene tie: the passage is about FAKE12, and a quote that ends
    after 'FAKE1' named the candidate's gene when the symbol was looked for in the quote
    (version 0.2.1 counted it). The symbol is looked for in the passage the quote stands in."""
    quote = "A c.100A>G variant of FAKE1"
    assert quote in P_LONGER_SYMBOL
    result = same_variant(quote, bundle_with([P_LONGER_SYMBOL]))
    (decision,) = result["decisions"]
    assert (decision["outcome"], decision["value"]) == ("zero", 0)
    assert "FAKE1" in " ".join(decision["reasons"]) and "c.100A>G" in " ".join(decision["reasons"])


GOOD = "The proband carried the heterozygous c.100A>G variant in FAKE1."
TABLE_ROW = "Family 3\tc.100A>G\tp.K34E\tmaternal"
INHERITED = "The c.2100A>G variant in FAKE1 was inherited."


@pytest.mark.parametrize("quote,passages,expected", [
    ("heterozygous c.100A>G variant in FAKE1", [GOOD], ("shows_the_allele", [])),
    ("The proband carried the heterozygous c.100A>G variant", [GOOD], ("shows_the_allele", [])),          # the gene stands in the passage
    ("100A>G variant in FAKE1", [GOOD], ("shows_the_allele", [])),                                        # cut after the 'c.' of the name itself
    (TABLE_ROW, [TABLE_ROW], ("gene_not_named", [])),
    ("c.100A>G variant in FAKE1", ["The c.100A>G variant in FAKE12 was inherited."], ("gene_not_named", [])),
    ("100A>G variant in FAKE1", [INHERITED], ("inside_a_longer_name", ["c.2100A>G"])),
    ("The c.2100A>G variant in FAKE1", [INHERITED], ("inside_a_longer_name", ["c.2100A>G"])),
    ("variant in FAKE1 was inherited", [INHERITED], ("not_spelled", [])),
    ("FAKE1 p.Lys34Glu was found", ["FAKE1 p.Lys34Glu was found in the proband."], ("not_spelled", [])),
    ("100A>G variant in FAKE1", [INHERITED, GOOD], ("shows_the_allele", [])),
    ("100A>G variant in FAKE1", [INHERITED, TABLE_ROW], ("inside_a_longer_name", ["c.2100A>G"])),
    ("not in any passage", [GOOD], ("not_spelled", [])),
    ("heterozygous c.100A>G variant in FAKE1", [], ("not_spelled", [])),
])
def test_same_variant_quote_says_how_a_quote_stands_to_the_allele(quote, passages, expected):
    """The one function behind the grader's same-variant rule and 'quoted' of the level-2
    validation, worked by hand: a quote shows the allele where a passage that holds it
    writes the coding change whole inside the quote and names the gene."""
    names = ["100A>G", "c.100A>G"]
    assert grading.same_variant_quote(quote, passages, names, "FAKE1") == expected
    assert grading.same_variant_quote(quote, passages[::-1], names, "FAKE1") == expected, "the order of the passages does not matter"
    assert expected[0] in grading.SAME_VARIANT_QUOTE


@st.composite
def a_longer_name(draw):
    """A coding change c.<n><edit> and a longer HGVS name that holds its characters: more
    digits, a leading - or *, a + or - offset or the end of a range before it, letters
    after it, or the same characters on a genomic or non-coding reference (HGVS
    Nomenclature, background/numbering/ and recommendations/general/, read 2026-12-14)."""
    number, n = draw(st.integers(1, 999)), draw(st.integers(1, 999))
    is_del = draw(st.booleans())
    body = f"{number}del" if is_del else f"{number}{draw(st.sampled_from('ACGT'))}>{draw(st.sampled_from('ACGT'))}"
    lefts = [str(n), "-", "*", f"{n}+", f"{n}-", f"-{n}+"] + ([f"{n}_"] if is_del else [])
    rights = [draw(st.sampled_from("ACGT"))] + (["insAT", "insT"] if is_del else [])
    how = draw(st.sampled_from(["left", "right", "both", "type"]))
    left = draw(st.sampled_from(lefts)) if how in ("left", "both") else ""
    right = draw(st.sampled_from(rights)) if how in ("right", "both") else ""
    return f"c.{body}", f"{draw(st.sampled_from('gn')) if how == 'type' else 'c'}.{left}{body}{right}"


@given(pair=a_longer_name(), start=st.integers(0, 150), extra=st.integers(0, 150))
@example(pair=("c.100A>G", "c.2100A>G"), start=40, extra=22)   # the reproduction: '100A>G variant in FAKE1 and had syndactyly'
@example(pair=("c.100del", "c.100delinsAT"), start=16, extra=9)  # 'ied the heterozygous c.100del'
@settings(deadline=None, max_examples=150)
def test_property_no_quote_taken_from_a_longer_variant_name_counts_for_the_shorter_variant(pair, start, extra):
    """AGENTS.md: 'Evidence for one allele is never read from another'. The passage reports
    the longer name; whatever part of that passage a reader quotes, with the gene, a matched
    term, a share and a full tier, no same-variant row counts for the shorter variant.
    Beside it a second passage reports the shorter variant itself, and its quote counts."""
    shorter, longer = pair
    passage = f"The proband carried the heterozygous {longer} variant in FAKE1 and had syndactyly and craniosynostosis."
    other = f"A second child had the {shorter} change of FAKE1 together with craniosynostosis."
    begin = start % (len(passage) - 19)
    quote = passage[begin:begin + 20 + extra % (len(passage) - begin - 19)]
    assert len(quote) >= 20 and quote in passage
    bundle = bundle_with([passage, other], hgvs_c=shorter)
    result = same_variant(quote, bundle)
    assert result["decisions"][0]["outcome"] == "zero" and result["decisions"][0]["value"] == 0
    assert not rows_of(result, "same_variant", counted=True)
    assert rows_of(same_variant(other, bundle), "same_variant", counted=True), "the shorter variant's own passage is a quote of it"


# -------------------------------------- the case's own patient (final review F1.4)


@pytest.mark.parametrize("line,basis,quote", [("same_variant", "published_patient_same_variant", P_PATIENT), ("same_gene_other_patients", "other_patient_same_gene", P_FAMILY)])
def test_a_published_patient_the_reader_marks_as_this_patient_does_not_count(line, basis, quote):
    """PLAN.md 7.2: line 1 counts 'an unrelated patient', line 3 'other patients'. Where
    the reader marks the published patient as the patient of this case, the claim is a
    zero on record. Unmarked, relatedness is not checked by any code (Known limits)."""
    result = grade(make_bundle(), claims_doc([claim("c1", line, [basis], quote, is_case_patient=True)]))
    assert not rows_of(result, line, counted=True)
    assert "patient of this case" in " ".join(result["decisions"][0]["reasons"])
    assert rows_of(grade(make_bundle(), claims_doc([claim("c1", line, [basis], quote, is_case_patient=False)])), line, counted=True)


def test_an_item_marked_as_this_patient_on_one_claim_does_not_count_through_another_claim():
    """Found on the demo bundle (2026-12-13): with one of two claims about one family
    marked is_case_patient, the unmarked claim of the same item still counted. An item is
    one family; if the reader says on any claim that it is the case's own, no claim about
    it is another patient. Another family in the same paper is not touched."""
    claims = [claim("c1", "same_variant", ["published_patient_same_variant"], P_PATIENT, item="Family A", is_case_patient=True),
              claim("c2", "same_variant", ["published_patient_same_variant"], P_PATIENT, item="family  a", doc="pmid:999999902", share=0.5),
              claim("c3", "same_gene_other_patients", ["other_patient_same_gene"], P_FAMILY, item="FAMILY A", doc="pmid:999999902"),
              claim("c4", "same_gene_other_patients", ["other_patient_same_gene"], P_FAMILY, item="Family B", doc="pmid:999999902")]
    result = grade(make_bundle(), claims_doc(claims))
    outcome = {d["claim_id"]: d for d in result["decisions"]}
    assert [outcome[c]["outcome"] for c in ("c1", "c2", "c3", "c4")] == ["zero", "zero", "zero", "counted"]
    assert "c1" in " ".join(outcome["c2"]["reasons"]) and "patient of this case" in " ".join(outcome["c2"]["reasons"])
    assert not rows_of(result, "same_variant", counted=True) and len(rows_of(result, "same_gene_other_patients", counted=True)) == 1


@given(st.permutations(["c1", "c2", "c3"]), st.sampled_from(["c1", "c2", "c3"]))
def test_property_marking_one_claim_of_an_item_as_this_patient_never_raises_the_support(order, marked):
    """More reason to doubt a row never adds a row: whichever claim of a family carries the
    mark and in whatever order the claims stand, nothing of that family counts."""
    quotes = {"c1": (P_PATIENT, "pmid:999999901"), "c2": (P_PATIENT, "pmid:999999902"), "c3": (P_PATIENT, "pmid:999999902")}
    def doc(mark):
        return claims_doc([claim(c, "same_variant", ["published_patient_same_variant"], quotes[c][0], doc=quotes[c][1], item="Family A", **({"is_case_patient": True} if c == mark else {})) for c in order])
    unmarked, with_mark = grade(make_bundle(), doc(None)), grade(make_bundle(), doc(marked))
    assert len(rows_of(unmarked, "same_variant", counted=True)) == 1
    assert rows_of(with_mark, "same_variant", counted=True) == []


# ------------------------------------------ unusable document keys (final review F12)


@pytest.mark.parametrize("key", ["the 2016 paper", "doi:10.1000/x", "pmid:0", "fact:HGNC:99999905:f9"])
def test_a_claims_file_with_an_unusable_document_key_is_refused(key):
    """A source must be nameable in an evidence row. A key that is neither a document of the
    candidate nor a PubMed or ClinVar identifier has no identifier to write; the file is
    refused and no address is made up for it."""
    bundle = make_bundle(second_candidate=True)
    bundle["documents"]["fact:HGNC:99999905:f9"] = {"type": "database", "id": "SYN:0009", "database": "SyntheticDB", "title": "SyntheticDB SYN:0009", "published": None, "access": "record",
                                                    "url": None, "retrieved": "2026-12-06", "passages": [{"n": 0, "section": "fact f9, statement", "type": "field", "text": P_FUNCTION}]}
    bundle["candidates"][1]["documents"] = ["fact:HGNC:99999905:f9"]
    with pytest.raises(grading.ClaimsError, match="document"):
        grade(bundle, claims_doc([claim("c1", "gene_function", ["direct_function"], P_FUNCTION, doc=key)]))


def test_a_publication_that_is_not_in_the_bundle_keeps_its_own_identifier_in_a_zero_row():
    result = grade(make_bundle(), claims_doc([claim("c1", "gene_function", ["direct_function"], P_FUNCTION, doc="pmid:123")]))
    (row,) = rows_of(result, "gene_function")
    assert (row["value"], row["sources"][0]["type"], row["sources"][0]["id"], row["sources"][0]["verified"]) == (0, "pmid", "123", False)
    assert "invalid.example" not in json.dumps(result["rows"])
