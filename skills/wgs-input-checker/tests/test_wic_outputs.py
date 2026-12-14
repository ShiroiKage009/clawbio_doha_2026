"""Tests for wic_outputs: the input checks, then the contract files written from a checked case."""

from __future__ import annotations

import gzip
import json

import pytest

from wic_test_helpers import SMOKE_RESULTS, copy_demo


def _run(outputs, inputs, defaults, case, out, **kw):
    inv = inputs.collect(defaults, input_dir=case)
    return outputs.check_case(inv, out, defaults, producer_version="0.1.0", **kw)


def test_demo_case_passes_and_its_files_meet_the_contracts(outputs, inputs, defaults, cio, demo_dir, tmp_path):
    summary = _run(outputs, inputs, defaults, demo_dir, tmp_path)
    assert summary["blocked"] is False
    assert summary["contract_errors"] == []
    assert {c["status"] for c in summary["input_checks"]} <= {"pass", "warn"}
    assert cio.check_variant_calls(tmp_path / "variant_calls.json") == []
    assert cio.check_qc(tmp_path / "qc.json", tmp_path / "family.ped") == []
    assert cio.validate_file(tmp_path / "must_review.tsv", cio.load_schema("must-review")) == []
    manifest = json.loads((tmp_path / "variant_calls.json").read_text())
    assert (manifest["case_id"], manifest["proband_id"], manifest["genome_build"]) == ("democase", "PROBAND", "GRCh38")
    assert all(f["path"].startswith("calls/") for f in manifest["files"])
    snv = next(f for f in manifest["files"] if (f["variant_class"], f["selection"]) == ("snv_indel", "research"))
    assert snv["callers"] == ["deepvariant"] and snv["normalised"] is True
    assert {"CSQ", "RankScore", "FOUND_IN"} <= set(snv["info_fields"]) and "GT" not in snv["format_fields"]
    clinical = next(f for f in manifest["files"] if (f["variant_class"], f["selection"]) == ("snv_indel", "clinical"))
    assert "GNOMADAF_grpmax" in clinical["info_fields"]  # read from its own header, though it holds no record
    sv = next(f for f in manifest["files"] if (f["variant_class"], f["selection"]) == ("sv_cnv", "research"))
    assert sv["callers"] == ["cnvnator", "manta", "tiddit"]
    qc_doc = json.loads((tmp_path / "qc.json").read_text())
    assert qc_doc["overall_status"] == "pass"
    tools = {c["check"]: c["tool"] for c in qc_doc["checks"]}
    assert "estimate" in tools["sex"] and "estimate" in tools["relatedness"]
    assert tools["contamination"] == "GATK CalculateContamination" and tools["coverage"] == "mosdepth"


def test_annotation_fields_are_reported_per_file(outputs, inputs, defaults, demo_dir, tmp_path):
    summary = _run(outputs, inputs, defaults, demo_dir, tmp_path)
    snv = next(f for f in summary["vcf_reports"] if f["name"] == "democase_snv_ranked_research.vcf.gz")
    assert "CSQ" in snv["info_ids"] and snv["records"] > 300
    assert snv["records_with_field"]["CSQ"] < snv["records"]


def test_a_sample_missing_from_the_pedigree_blocks_the_contract_files(outputs, inputs, defaults, tmp_path):
    case = copy_demo(tmp_path)
    ped = case / "pedigree" / "democase.ped"
    ped.write_text("".join(line + "\n" for line in ped.read_text().splitlines() if "FATHER\t0\t0" not in line).replace("\tFATHER\tMOTHER", "\t0\tMOTHER"))
    out = tmp_path / "out"
    summary = _run(outputs, inputs, defaults, case, out)
    assert summary["blocked"] is True
    assert any(c["status"] == "fail" and "FATHER" in c["detail"] for c in summary["input_checks"])
    assert not (out / "variant_calls.json").exists() and not (out / "qc.json").exists()


def test_no_small_variant_vcf_blocks(outputs, inputs, defaults, tmp_path):
    case = copy_demo(tmp_path)
    (case / "rank_and_filter" / "democase_snv_ranked_research.vcf.gz").unlink()
    (case / "rank_and_filter" / "democase_snv_ranked_clinical.vcf.gz").unlink()
    summary = _run(outputs, inputs, defaults, case, tmp_path / "out")
    assert summary["blocked"] is True
    assert any(c["status"] == "fail" and "snv_indel" in c["detail"] for c in summary["input_checks"])


def test_a_swapped_sample_is_caught_by_the_estimates(outputs, inputs, defaults, tmp_path):
    """Sample swap: the VCF column labelled FATHER holds the mother's genotypes and the reverse.
    Names still match the pedigree; the genotypes do not."""
    case = copy_demo(tmp_path)
    path = case / "rank_and_filter" / "democase_snv_ranked_research.vcf.gz"
    text = gzip.decompress(path.read_bytes()).decode()
    text = text.replace("\tPROBAND\tMOTHER\tFATHER\n", "\tPROBAND\tFATHER\tMOTHER\n")
    path.write_bytes(gzip.compress(text.encode()))
    summary = _run(outputs, inputs, defaults, case, tmp_path / "out")
    assert summary["blocked"] is False
    qc_doc = summary["qc"]
    sex = {c["sample_ids"][0]: c["status"] for c in qc_doc["checks"] if c["check"] == "sex"}
    assert sex["FATHER"] == "fail" and sex["MOTHER"] == "fail"
    assert qc_doc["overall_status"] == "fail"


def test_case_id_must_match_the_pedigree(outputs, inputs, defaults, demo_dir, tmp_path):
    summary = _run(outputs, inputs, defaults, demo_dir, tmp_path, expected_case="othercase")
    assert summary["blocked"] is True
    assert any("othercase" in c["detail"] for c in summary["input_checks"] if c["status"] == "fail")


@pytest.mark.integration
@pytest.mark.skipif(not SMOKE_RESULTS.is_dir(), reason="needs the step 0.5 smoke run outside the repository")
def test_known_answer_smoke_run_is_accepted_with_a_cut_reference(outputs, inputs, defaults, cio, tmp_path):
    """Known answer from the real test-profile run, /data/runs/smoke-raredisease/results
    (2026-12-06): nine ranked or annotated VCFs; FOUND_IN deepvariant for small variants and mutect2
    for the mitochondrial file; the clinical small-variant file declares no RankScore; the contigs
    are a cut of GRCh38 (chr1 34001 bp), so the build check needs --cut-reference; peddy flags one
    parent pair and one duplication, so QC fails (contracts/README.md, 'What the real raredisease
    output showed')."""
    inv = inputs.collect(defaults, input_dir=SMOKE_RESULTS)
    summary = outputs.check_case(inv, tmp_path, defaults, producer_version="0.1.0", cut_reference=True)
    assert summary["blocked"] is False, [c for c in summary["input_checks"] if c["status"] == "fail"]
    assert summary["contract_errors"] == []
    manifest = json.loads((tmp_path / "variant_calls.json").read_text())
    assert len(manifest["files"]) == 9 and manifest["proband_id"] == "ACC13778A1"
    snv = {f["selection"]: f for f in manifest["files"] if f["variant_class"] == "snv_indel"}
    assert snv["research"]["callers"] == ["deepvariant"]
    assert "RankScore" not in snv["clinical"]["info_fields"]
    mt = next(f for f in manifest["files"] if (f["variant_class"], f["selection"]) == ("mitochondrial", "research"))
    assert mt["callers"] == ["mutect2"]
    assert json.loads((tmp_path / "qc.json").read_text())["overall_status"] == "fail"
    strict = outputs.check_case(inv, tmp_path / "strict", defaults, producer_version="0.1.0", cut_reference=False)
    assert strict["blocked"] is True


# ----------------------------------------------------- 0.1.1: versions, reference, normalisation


def _without_pipeline_info(tmp_path):
    case = copy_demo(tmp_path)
    for p in (case / "pipeline_info").iterdir():
        p.unlink()
    return case


def test_versions_table_fills_tool_versions_without_a_pipeline(outputs, inputs, defaults, cio, tmp_path):
    """The trio run's gap: QC files from tools run by hand, no software-versions file; 0.1.0 wrote
    'unknown' for every tool_version. Versions in the table are synthetic."""
    case = _without_pipeline_info(tmp_path)
    table = tmp_path / "tool_versions.tsv"
    table.write_text("tool\tversion\tsource\nGATK CalculateContamination\t9.9.9.9\tsynthetic\nmosdepth\t8.8.8\tsynthetic\nbcftools\t1.0\tx\n")
    inv = inputs.collect(defaults, input_dir=case)
    summary = outputs.check_case(inv, tmp_path / "out", defaults, producer_version="0.1.1", versions_table=table)
    assert summary["contract_errors"] == []
    doc = json.loads((tmp_path / "out" / "qc.json").read_text())
    got = {c["tool"]: c["tool_version"] for c in doc["checks"]}
    assert got["GATK CalculateContamination"] == "9.9.9.9" and got["mosdepth"] == "8.8.8"
    row = next(i for i in summary["input_checks"] if i["check"] == "tool versions" and i["status"] == "pass")
    assert "bcftools" in row["detail"]


def test_without_any_version_source_the_unknown_versions_are_reported(outputs, inputs, defaults, tmp_path):
    case = _without_pipeline_info(tmp_path)
    summary = outputs.check_case(inputs.collect(defaults, input_dir=case), tmp_path / "out", defaults, producer_version="0.1.1")
    doc = json.loads((tmp_path / "out" / "qc.json").read_text())
    assert {c["tool_version"] for c in doc["checks"] if c["tool"] == "mosdepth"} == {"unknown"}
    row = next(i for i in summary["input_checks"] if i["check"] == "tool versions")
    assert row["status"] == "warn" and "mosdepth" in row["detail"] and "--versions" in row["detail"]


def test_a_versions_table_disagreeing_with_the_pipeline_blocks(outputs, inputs, defaults, demo_dir, tmp_path):
    """The demo's software-versions file gives mosdepth 0.3.11."""
    table = tmp_path / "v.tsv"
    table.write_text("tool\tversion\nmosdepth\t0.3.10\n")
    summary = outputs.check_case(inputs.collect(defaults, input_dir=demo_dir), tmp_path / "out", defaults, producer_version="0.1.1",
                                 versions_table=table)
    assert summary["blocked"] is True
    assert any(i["check"] == "tool versions" and i["status"] == "fail" for i in summary["input_checks"])


def test_a_versions_table_without_its_columns_blocks(outputs, inputs, defaults, demo_dir, tmp_path):
    table = tmp_path / "v.tsv"
    table.write_text("name\trelease\nmosdepth\t0.3.10\n")
    summary = outputs.check_case(inputs.collect(defaults, input_dir=demo_dir), tmp_path / "out", defaults, producer_version="0.1.1",
                                 versions_table=table)
    assert summary["blocked"] is True


def test_reference_name_and_its_source(outputs, inputs, defaults, demo_dir, tmp_path):
    """The demo's params file names synthetic_reference.fasta; a stated name comes first."""
    inv = inputs.collect(defaults, input_dir=demo_dir)
    summary = outputs.check_case(inv, tmp_path / "a", defaults, producer_version="0.1.1")
    assert json.loads((tmp_path / "a" / "variant_calls.json").read_text())["reference"] == {"name": "synthetic_reference.fasta", "sha256": None}
    assert summary["reference"]["source"] == "pipeline params (fasta)"
    summary = outputs.check_case(inv, tmp_path / "b", defaults, producer_version="0.1.1", reference_name="stated.fa")
    assert json.loads((tmp_path / "b" / "variant_calls.json").read_text())["reference"]["name"] == "stated.fa"
    assert summary["reference"]["source"] == "--reference-name"
    assert any(i["check"] == "reference" and i["status"] == "warn" and "synthetic_reference.fasta" in i["detail"] for i in summary["input_checks"])


def test_reference_fasta_gives_its_sha256(outputs, inputs, defaults, cio, demo_dir, tmp_path):
    fasta = tmp_path / "synthetic.fasta"
    fasta.write_bytes(b">chr1\nACGTN\n")
    summary = outputs.check_case(inputs.collect(defaults, input_dir=demo_dir), tmp_path / "out", defaults, producer_version="0.1.1",
                                 reference_fasta=fasta)
    assert summary["contract_errors"] == []
    reference = json.loads((tmp_path / "out" / "variant_calls.json").read_text())["reference"]
    assert reference == {"name": "synthetic.fasta", "sha256": cio.sha256_of(fasta)}


def test_a_record_that_needs_realigning_makes_normalised_false(outputs, inputs, defaults, cio, tmp_path):
    """variant-calls/0.9: 'normalised' is the writer's statement that records are left-aligned and
    split; 0.1.1 states it only when no record has more than one ALT and none would be realigned or
    trimmed by bcftools norm."""
    case = copy_demo(tmp_path)
    path = case / "rank_and_filter" / "democase_snv_ranked_research.vcf.gz"
    lines = gzip.decompress(path.read_bytes()).decode().splitlines(keepends=True)
    first = next(i for i, line in enumerate(lines) if not line.startswith("#"))
    cols = lines[first].split("\t")
    cols[3], cols[4] = "AA", "A"  # a deletion in an A run: left-alignable
    lines[first] = "\t".join(cols)
    path.write_bytes(gzip.compress("".join(lines).encode()))
    summary = _run(outputs, inputs, defaults, case, tmp_path / "out")
    assert summary["contract_errors"] == []
    manifest = json.loads((tmp_path / "out" / "variant_calls.json").read_text())
    snv = next(f for f in manifest["files"] if (f["variant_class"], f["selection"]) == ("snv_indel", "research"))
    assert snv["normalised"] is False
    row = next(i for i in summary["input_checks"] if i["check"] == "normalisation" and i["subject"] == path.name)
    assert row["status"] == "warn" and "1 record" in row["detail"]
    report = next(f for f in summary["vcf_reports"] if f["name"] == path.name)
    assert report["realign_records"] == 1


def test_demo_files_are_normalised_and_say_how_it_was_checked(outputs, inputs, defaults, demo_dir, tmp_path):
    summary = _run(outputs, inputs, defaults, demo_dir, tmp_path)
    rows = [i for i in summary["input_checks"] if i["check"] == "normalisation"]
    assert rows and all(i["status"] == "pass" for i in rows)
    snv = next(i for i in rows if i["subject"] == "democase_snv_ranked_research.vcf.gz")
    assert "bcftools norm" in snv["detail"] and "REF" in snv["detail"] and snv["detail"].startswith("374 records")
