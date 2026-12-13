"""Tests for wic_inputs: finding the case's files in a folder or from explicit paths."""

from __future__ import annotations

import pytest

from wic_test_helpers import SMOKE_RESULTS, copy_demo


def test_folder_scan_finds_every_kind(inputs, defaults, demo_dir):
    inv = inputs.collect(defaults, input_dir=demo_dir)
    assert inv["pedigree"].name == "democase.ped"
    kinds = {(v["variant_class"], v["selection"]) for v in inv["vcfs"]}
    assert kinds == {("snv_indel", "clinical"), ("snv_indel", "research"), ("sv_cnv", "clinical"), ("sv_cnv", "research"),
                     ("mitochondrial", "clinical"), ("mitochondrial", "research"), ("mobile_element", "clinical"),
                     ("mobile_element", "research"), ("repeat_expansion", None)}
    assert sorted(p.name for p in inv["alignments"]) == ["FATHER_sorted_md.cram", "MOTHER_sorted_md.bam", "PROBAND_sorted_md.bam"]
    tools = inv["tool_outputs"]
    assert sorted(e["sample"] for e in tools["mosdepth_summary"]) == ["FATHER", "MOTHER", "PROBAND"]
    assert sorted(e["sample"] for e in tools["gatk_contamination"]) == ["FATHER", "MOTHER", "PROBAND"]
    assert sorted(e["sample"] for e in tools["expansionhunter_vcf"]) == ["FATHER", "MOTHER", "PROBAND"]
    assert sorted(e["sample"] for e in tools["mt_deletions"]) == ["FATHER", "MOTHER", "PROBAND"]
    assert len(tools["software_versions"]) == 1 and len(tools["pipeline_params"]) == 1
    assert "peddy_ped_check" not in tools


def test_the_mt_subsample_bam_is_not_an_alignment(inputs, defaults, tmp_path):
    case = copy_demo(tmp_path)
    (case / "alignment" / "PROBAND_mt_subsample.bam").write_bytes(b"x")
    inv = inputs.collect(defaults, input_dir=case)
    assert "PROBAND_mt_subsample.bam" not in [p.name for p in inv["alignments"]]


def test_explicit_files_need_no_name_pattern(inputs, defaults, demo_dir, tmp_path):
    snv = tmp_path / "my_calls.vcf.gz"
    snv.write_bytes((demo_dir / "rank_and_filter" / "democase_snv_ranked_research.vcf.gz").read_bytes())
    inv = inputs.collect(defaults, ped=demo_dir / "pedigree" / "democase.ped", vcfs={"snv_indel": [snv]},
                         alignments=[demo_dir / "alignment" / "PROBAND_sorted_md.bam"],
                         tool_outputs=[demo_dir / "qc_bam" / "PROBAND_mosdepth.mosdepth.summary.txt"])
    assert inv["vcfs"] == [{"variant_class": "snv_indel", "selection": None, "path": snv.resolve()}]
    assert [e["sample"] for e in inv["tool_outputs"]["mosdepth_summary"]] == ["PROBAND"]


def test_an_unrecognised_tool_output_is_refused(inputs, defaults, tmp_path):
    odd = tmp_path / "something.txt"
    odd.write_text("x")
    with pytest.raises(inputs.InputsError, match="something.txt"):
        inputs.collect(defaults, tool_outputs=[odd])


def test_a_missing_file_is_refused(inputs, defaults, tmp_path):
    with pytest.raises(inputs.InputsError, match="not found"):
        inputs.collect(defaults, ped=tmp_path / "absent.ped")


def test_explicit_paths_add_to_a_folder_without_doubles(inputs, defaults, demo_dir):
    ped = demo_dir / "pedigree" / "democase.ped"
    inv = inputs.collect(defaults, input_dir=demo_dir, ped=ped, alignments=[demo_dir / "alignment" / "PROBAND_sorted_md.bam"])
    assert len(inv["alignments"]) == 3
    assert inv["pedigree"] == ped.resolve()


def test_two_pedigrees_in_a_folder_are_refused(inputs, defaults, tmp_path):
    case = copy_demo(tmp_path)
    (case / "pedigree" / "other.ped").write_text("x\n")
    with pytest.raises(inputs.InputsError, match="pedigree"):
        inputs.collect(defaults, input_dir=case)


@pytest.mark.integration
@pytest.mark.skipif(not SMOKE_RESULTS.is_dir(), reason="needs the step 0.5 smoke run outside the repository")
def test_known_answer_smoke_results_folder(inputs, defaults):
    """Known answer from the real results tree, /data/runs/smoke-raredisease/results (2026-12-06):
    nine ranked or annotated VCFs (contracts/README.md, 'What the real raredisease output showed'),
    three <sample>_sorted_md.bam files, peddy ped_check and het_check, three mosdepth summaries."""
    inv = inputs.collect(defaults, input_dir=SMOKE_RESULTS)
    assert len(inv["vcfs"]) == 9
    assert inv["pedigree"].name == "amusingmarmoset.ped"
    assert sorted(p.name for p in inv["alignments"]) == [f"ACC13778A{i}_sorted_md.bam" for i in (1, 2, 3)]
    assert len(inv["tool_outputs"]["peddy_ped_check"]) == 1 and len(inv["tool_outputs"]["mosdepth_summary"]) == 3
