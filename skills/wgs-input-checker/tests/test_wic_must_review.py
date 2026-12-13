"""Tests for wic_must_review: repeat expansions, SMN1 and the mitochondrial deletion screen as
must-review/0.9 rows."""

from __future__ import annotations

import pytest

from wic_test_helpers import SMOKE_PED, SMOKE_RESULTS

PED = [
    {"family_id": "democase", "individual_id": "FATHER", "paternal_id": "0", "maternal_id": "0", "sex": "1", "phenotype": "1"},
    {"family_id": "democase", "individual_id": "MOTHER", "paternal_id": "0", "maternal_id": "0", "sex": "2", "phenotype": "1"},
    {"family_id": "democase", "individual_id": "PROBAND", "paternal_id": "FATHER", "maternal_id": "MOTHER", "sex": "1", "phenotype": "2"},
]
PARAMS = {"skip_tools": "germlinecnvcaller,ngsbits,smncopynumbercaller", "variant_catalog": "synthetic_variant_catalog.json"}
VERSIONS = {"expansionhunter": "5.0.0", "stranger": "0.10.0", "mitodel": "1.0", "mitosalt": "1.1.1"}


def _tools(case):
    return {"expansionhunter_vcf": [{"path": case / "repeat_expansions" / f"{s}_repeat_expansion.vcf", "sample": s} for s in ("PROBAND", "MOTHER", "FATHER")],
            "mt_deletions": [{"path": case / "call_sv" / f"{s}_mitochondria_deletions.txt", "sample": s} for s in ("PROBAND", "MOTHER", "FATHER")]}


def _rows(mr, defaults, case, ped=PED):
    return mr.must_review_rows(_tools(case), case_id="democase", pedigree=ped, proband="PROBAND", defaults=defaults, versions=VERSIONS, params=PARAMS,
                               sv_vcf=case / "rank_and_filter" / "democase_sv_ranked_research.vcf.gz",
                               stranger_vcf=case / "repeat_expansions" / "democase_repeat_expansion_stranger.vcf.gz")


@pytest.fixture()
def rows(mr, defaults, demo_dir):
    return _rows(mr, defaults, demo_dir)


def _find(rows, **kw):
    return [r for r in rows if all(r[k] == v for k, v in kw.items())]


def test_rows_pass_the_contract(rows, cio, tmp_path):
    path = tmp_path / "must_review.tsv"
    cio.write_tsv(rows, cio.load_schema("must-review"), path)
    assert cio.validate_file(path, cio.load_schema("must-review")) == []


def test_repeat_call_carries_values_intervals_and_stranger_facts(rows):
    [row] = _find(rows, sample_id="PROBAND", call_type="repeat_expansion", locus="FAKEREP1")
    assert row["status"] == "call"
    assert row["values"] == [12.0, 95.0]
    assert row["value_intervals"] == [[12.0, 12.0], [80.0, 110.0]]
    assert row["locus_coverage"] == 28.4
    assert row["filters"] == ["PASS"]
    # Stranger's class of each ALT record the proband carries, verbatim.
    assert row["tool_calls"] == ["normal", "full_mutation"]
    assert (row["catalogue_normal_max"], row["catalogue_pathologic_min"]) == (30.0, 60.0)
    assert row["gene_id"] == "HGNC:99999901"
    assert row["inheritance_mode"] == "AD"
    assert row["contig"] == "12" and row["start"] == 38721000 and row["end"] == 38721035
    assert row["sample_role"] == "proband"
    assert "synthetic_variant_catalog.json" in row["reference_source"]


def test_low_depth_locus_is_not_assessed_with_values_kept(rows):
    [row] = _find(rows, sample_id="MOTHER", locus="FAKEREP2")
    assert row["status"] == "not_assessed"
    assert row["filters"] == ["LowDepth"]
    assert row["values"] == [5.0, 6.0]
    assert row["tool_calls"] == []
    assert "LowDepth" in row["detail"]
    assert row["sample_role"] == "relative"


def test_no_call_is_not_assessed_and_has_no_values(rows):
    [row] = _find(rows, sample_id="FATHER", locus="FAKEREPX")
    assert row["status"] == "not_assessed"
    assert row["values"] == []


def test_locus_without_stranger_annotation_keeps_no_class(rows):
    [row] = _find(rows, sample_id="PROBAND", locus="FAKEREPX")
    assert row["status"] == "call"
    assert row["values"] == [7.0]          # hemizygous chrX: one allele
    assert row["tool_calls"] == [] and row["gene_id"] is None and row["catalogue_normal_max"] is None


def test_skipped_smn_caller_is_not_assessed_for_every_sample(rows):
    smn = _find(rows, call_type="smn1_copy_number")
    assert sorted(r["sample_id"] for r in smn) == ["FATHER", "MOTHER", "PROBAND"]
    assert all(r["status"] == "not_assessed" and "smncopynumbercaller" in r["detail"] for r in smn)


def test_mitochondrial_screen_gives_three_measurements_per_sample(rows):
    mt = _find(rows, sample_id="PROBAND", call_type="mitochondrial_deletion", status="measurement")
    assert {r["measure"]: r["values"] for r in mt} == {"intermediate discordant": [12.0], "normal": [7988.0], "ratio ppk": [1.5]}
    assert all(r["contig"] == "MT" and r["source_file"] == "PROBAND_mitochondria_deletions.txt" for r in mt)


def test_mitosalt_without_events_is_nothing_reported(rows):
    """The fixture's chrM SV record has no HF (it comes from CNVnator), as in the real run:
    MitoSAlt ran and reported no event."""
    for sample in ("PROBAND", "MOTHER", "FATHER"):
        [row] = _find(rows, sample_id=sample, call_type="mitochondrial_deletion", status="nothing_reported")
        assert "MitoSAlt" in row["reference_source"]


def test_rows_do_not_depend_on_pedigree_order(mr, defaults, demo_dir):
    assert _rows(mr, defaults, demo_dir) == _rows(mr, defaults, demo_dir, ped=list(reversed(PED)))


def test_no_repeat_or_screen_output_is_not_assessed(mr, defaults):
    rows = mr.must_review_rows({}, case_id="democase", pedigree=PED, proband="PROBAND", defaults=defaults, versions={}, params={},
                               sv_vcf=None, stranger_vcf=None)
    kinds = {(r["sample_id"], r["call_type"]): r["status"] for r in rows}
    assert set(kinds.values()) == {"not_assessed"}
    assert {k[1] for k in kinds} == {"repeat_expansion", "smn1_copy_number", "mitochondrial_deletion"}


@pytest.mark.integration
@pytest.mark.skipif(not SMOKE_RESULTS.is_dir(), reason="needs the step 0.5 smoke run outside the repository")
def test_known_answer_smoke_run_repeats(mr, defaults, cio, tmp_path):
    """Known answer from the real test-profile run, /data/runs/smoke-raredisease/results
    (2026-12-06): ACC13778A1's ExpansionHunter record for XYLT1 is REPCN 1/40, REPCI 1-1/38-53,
    LC 27.6486, PASS (repeat_expansions/ACC13778A1_repeat_expansion.vcf, read with grep); Stranger
    gives STR_STATUS normal, STR_NORMAL_MAX 60, STR_PATHOLOGIC_MIN 70, HGNCId 15516, AR; NOP56_CGCCTG
    has no Stranger annotation (contracts/README.md, 'What the real raredisease output showed')."""
    folder = SMOKE_RESULTS / "repeat_expansions"
    tools = {"expansionhunter_vcf": [{"path": folder / f"{s}_repeat_expansion.vcf", "sample": s} for s in ("ACC13778A1", "ACC13778A2", "ACC13778A3")]}
    rows = mr.must_review_rows(tools, case_id="amusingmarmoset", pedigree=SMOKE_PED, proband="ACC13778A1", defaults=defaults,
                               versions={"expansionhunter": "5.0.0", "stranger": "0.10.0"}, params={"skip_tools": "germlinecnvcaller,ngsbits,smncopynumbercaller"},
                               sv_vcf=None, stranger_vcf=folder / "amusingmarmoset_repeat_expansion_stranger.vcf.gz")
    [xylt1] = [r for r in rows if r["sample_id"] == "ACC13778A1" and r["locus"] == "XYLT1"]
    assert xylt1["values"] == [1.0, 40.0]
    assert xylt1["value_intervals"] == [[1.0, 1.0], [38.0, 53.0]]
    assert xylt1["locus_coverage"] == 27.6486
    assert xylt1["tool_calls"] == ["normal", "normal"]
    assert (xylt1["catalogue_normal_max"], xylt1["catalogue_pathologic_min"], xylt1["gene_id"], xylt1["inheritance_mode"]) == (60.0, 70.0, "HGNC:15516", "AR")
    [nop] = [r for r in rows if r["sample_id"] == "ACC13778A1" and r["locus"] == "NOP56_CGCCTG"]
    assert nop["tool_calls"] == [] and nop["gene_id"] is None
    path = tmp_path / "mr.tsv"
    cio.write_tsv(rows, cio.load_schema("must-review"), path)
    assert cio.validate_file(path, cio.load_schema("must-review")) == []
