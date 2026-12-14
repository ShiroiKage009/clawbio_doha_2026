"""End-to-end tests of the command line."""

from __future__ import annotations

import json
import subprocess
import sys

import pytest
from inline_snapshot import snapshot

from wic_test_helpers import DEMO_CASE, SKILL_DIR, copy_demo

SCRIPT = SKILL_DIR / "wgs_input_checker.py"


def _run(*args, cwd=None):
    return subprocess.run([sys.executable, str(SCRIPT), *map(str, args)], capture_output=True, text=True, cwd=cwd, timeout=300)


def _files(folder):
    return sorted(p.relative_to(folder).as_posix() for p in folder.rglob("*") if p.is_file())


def test_demo_writes_everything_under_output_only(tmp_path):
    out, work = tmp_path / "out", tmp_path / "cwd"
    work.mkdir()
    proc = _run("--demo", "--output", out, cwd=work)
    assert proc.returncode == 0, proc.stderr[-3000:]
    assert _files(work) == []
    files = _files(out)
    for name in ("report.md", "result.json", "variant_calls.json", "qc.json", "must_review.tsv", "family.ped", "input_checks.tsv",
                 "reproducibility/commands.sh", "reproducibility/checksums.sha256", "reproducibility/environment.yml"):
        assert name in files, files
    result = json.loads((out / "result.json").read_text())
    assert result["summary"]["case_id"] == "democase"
    assert result["summary"]["qc_overall_status"] == "pass"
    assert result["summary"]["input_status"] == "pass"
    report = (out / "report.md").read_text()
    assert "not a medical device" in report and "estimate" in report.lower()
    for name in ("result.json", "report.md", "variant_calls.json", "qc.json", "must_review.tsv", "input_checks.tsv"):
        text = (out / name).read_text()
        assert str(DEMO_CASE) not in text and str(tmp_path) not in text, name
    check = subprocess.run(["sha256sum", "-c", "reproducibility/checksums.sha256"], cwd=out, capture_output=True, text=True)
    assert check.returncode == 0, check.stdout + check.stderr


def test_explicit_files_without_a_folder(tmp_path):
    d = DEMO_CASE
    out = tmp_path / "out"
    proc = _run("--ped", d / "pedigree" / "democase.ped", "--snv-vcf", d / "rank_and_filter" / "democase_snv_ranked_research.vcf.gz",
                "--alignment", d / "alignment" / "PROBAND_sorted_md.bam", "--alignment", d / "alignment" / "MOTHER_sorted_md.bam",
                "--alignment", d / "alignment" / "FATHER_sorted_md.cram",
                "--tool-output", d / "qc_bam" / "PROBAND_mosdepth.mosdepth.summary.txt", "--output", out)
    assert proc.returncode == 0, proc.stderr[-3000:]
    result = json.loads((out / "result.json").read_text())
    # Coverage of two samples and every contamination check were not given: incomplete, never pass.
    assert result["summary"]["qc_overall_status"] == "incomplete"
    manifest = json.loads((out / "variant_calls.json").read_text())
    assert [f["variant_class"] for f in manifest["files"]] == ["snv_indel"]


def test_a_mislabelled_pedigree_fails_qc(tmp_path):
    ped = tmp_path / "swapped.ped"
    ped.write_text("democase\tPROBAND\t0\t0\t1\t1\ndemocase\tMOTHER\t0\t0\t2\t1\ndemocase\tFATHER\tPROBAND\tMOTHER\t1\t2\n")
    out = tmp_path / "out"
    proc = _run("--input", DEMO_CASE, "--ped", ped, "--output", out)
    assert proc.returncode == 0, proc.stderr[-3000:]
    result = json.loads((out / "result.json").read_text())
    assert result["summary"]["qc_overall_status"] == "fail"
    assert result["summary"]["proband"] == "FATHER"


def test_a_failed_input_check_exits_1_with_a_report_and_no_contract_files(tmp_path):
    case = copy_demo(tmp_path)
    (case / "alignment" / "MOTHER_sorted_md.bam").replace(case / "alignment" / "OTHER_sorted_md.bam")
    (case / "alignment" / "MOTHER_sorted_md.bam.bai").replace(case / "alignment" / "OTHER_sorted_md.bam.bai")
    ped = case / "pedigree" / "democase.ped"
    ped.write_text(ped.read_text().replace("MOTHER", "MUM"))
    out = tmp_path / "out"
    proc = _run("--input", case, "--output", out)
    assert proc.returncode == 1
    assert "input check" in proc.stderr
    assert (out / "report.md").is_file() and (out / "result.json").is_file()
    assert not (out / "variant_calls.json").exists()
    assert json.loads((out / "result.json").read_text())["summary"]["input_status"] == "fail"


def test_existing_nonempty_output_is_refused(tmp_path):
    out = tmp_path / "out"
    out.mkdir()
    (out / "keep.txt").write_text("x")
    proc = _run("--demo", "--output", out)
    assert proc.returncode == 2
    assert "not empty" in proc.stderr
    assert (out / "keep.txt").read_text() == "x"


def test_unknown_config_key_is_refused(tmp_path):
    cfg = tmp_path / "c.json"
    cfg.write_text(json.dumps({"coverage_min_mean": 25, "no_such_key": 1}))
    proc = _run("--demo", "--config", cfg, "--output", tmp_path / "out")
    assert proc.returncode == 2
    assert "no_such_key" in proc.stderr


def test_config_override_moves_the_coverage_verdict(tmp_path):
    cfg = tmp_path / "c.json"
    cfg.write_text(json.dumps({"coverage_min_mean": 42.0}))
    proc = _run("--demo", "--config", cfg, "--output", tmp_path / "out")
    assert proc.returncode == 0, proc.stderr[-2000:]
    doc = json.loads((tmp_path / "out" / "qc.json").read_text())
    father = next(c for c in doc["checks"] if c["check"] == "coverage" and c["sample_ids"] == ["FATHER"])
    assert father["status"] == "fail" and doc["overall_status"] == "fail"


def test_no_input_at_all_is_a_usage_error(tmp_path):
    proc = _run("--output", tmp_path / "out")
    assert proc.returncode == 2


def _explicit(d, out, *extra):
    return _run("--ped", d / "pedigree" / "democase.ped", "--snv-vcf", d / "rank_and_filter" / "democase_snv_ranked_research.vcf.gz",
                "--tool-output", d / "qc_bam" / "PROBAND_mosdepth.mosdepth.summary.txt", *extra, "--output", out)


def test_versions_and_reference_options_without_a_pipeline(tmp_path):
    """0.1.1: the trio run's gaps. Explicit files, no pipeline_info: --versions fills tool_version,
    --reference-name fills reference.name, and the report and result.json say where each came from."""
    table = tmp_path / "tool_versions.tsv"
    table.write_text("tool\tversion\tsource\nmosdepth\t8.8.8\tsynthetic\n")
    out = tmp_path / "out"
    proc = _explicit(DEMO_CASE, out, "--versions", table, "--reference-name", "synthetic_full.fa")
    assert proc.returncode == 0, proc.stderr[-3000:]
    doc = json.loads((out / "qc.json").read_text())
    assert next(c for c in doc["checks"] if c["tool"] == "mosdepth")["tool_version"] == "8.8.8"
    assert json.loads((out / "variant_calls.json").read_text())["reference"] == {"name": "synthetic_full.fa", "sha256": None}
    result = json.loads((out / "result.json").read_text())
    assert result["data"]["reference"]["source"] == "--reference-name"
    assert result["data"]["tool_versions"]["mosdepth"] == "8.8.8"
    report = (out / "report.md").read_text()
    assert "synthetic_full.fa" in report and "--reference-name" in report
    commands = (out / "reproducibility" / "commands.sh").read_text()
    assert "--versions" in commands and "--reference-name" in commands


def test_reference_fasta_option_records_the_file_name_only(tmp_path):
    fasta = tmp_path / "synthetic.fasta"
    fasta.write_bytes(b">chr1\nACGT\n")
    out = tmp_path / "out"
    proc = _explicit(DEMO_CASE, out, "--reference-fasta", fasta)
    assert proc.returncode == 0, proc.stderr[-3000:]
    reference = json.loads((out / "variant_calls.json").read_text())["reference"]
    assert reference["name"] == "synthetic.fasta" and len(reference["sha256"]) == 64
    for name in ("result.json", "report.md", "variant_calls.json", "input_checks.tsv"):
        assert str(tmp_path) not in (out / name).read_text(), name


def test_reference_name_and_fasta_together_are_refused(tmp_path):
    fasta = tmp_path / "synthetic.fasta"
    fasta.write_bytes(b">chr1\nACGT\n")
    proc = _explicit(DEMO_CASE, tmp_path / "out", "--reference-fasta", fasta, "--reference-name", "x.fa")
    assert proc.returncode == 2 and "one of" in proc.stderr


@pytest.mark.parametrize("flag, value", [("--reference-name", "/abs/path/ref.fa"), ("--reference-name", " "),
                                         ("--versions", "missing.tsv"), ("--reference-fasta", "missing.fa")])
def test_bad_reference_or_versions_values_are_usage_errors(tmp_path, flag, value):
    proc = _explicit(DEMO_CASE, tmp_path / "out", flag, value)
    assert proc.returncode == 2, proc.stderr


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    from clawbio.common import demo_runner

    assert demo_runner.demo_outputs("wgs-input-checker", tmp_path) == snapshot({'family.ped': """\
democase	FATHER	0	0	1	1
democase	MOTHER	0	0	2	1
democase	PROBAND	FATHER	MOTHER	1	2
""", 'input_checks.tsv': """\
check	subject	status	detail
pedigree	democase.ped	pass	family democase, 3 individuals, proband PROBAND
variant classes	case	pass	given: ['mitochondrial', 'mobile_element', 'repeat_expansion', 'snv_indel', 'sv_cnv']; not given: none
contig names	FATHER_repeat_expansion.vcf	pass	25 contigs, primary ones in chr style
contig names	FATHER_sorted_md.cram	pass	25 contigs, primary ones in chr style
contig names	MOTHER_repeat_expansion.vcf	pass	25 contigs, primary ones in chr style
contig names	MOTHER_sorted_md.bam	pass	25 contigs, primary ones in chr style
contig names	PROBAND_repeat_expansion.vcf	pass	25 contigs, primary ones in chr style
contig names	PROBAND_sorted_md.bam	pass	25 contigs, primary ones in chr style
contig names	democase_me_pli_clinical.vcf.gz	pass	25 contigs, primary ones in chr style
contig names	democase_me_pli_research.vcf.gz	pass	25 contigs, primary ones in chr style
contig names	democase_mt_ranked_clinical.vcf.gz	pass	25 contigs, primary ones in chr style
contig names	democase_mt_ranked_research.vcf.gz	pass	25 contigs, primary ones in chr style
contig names	democase_repeat_expansion_stranger.vcf.gz	pass	25 contigs, primary ones in chr style
contig names	democase_snv_ranked_clinical.vcf.gz	pass	25 contigs, primary ones in chr style
contig names	democase_snv_ranked_research.vcf.gz	pass	25 contigs, primary ones in chr style
contig names	democase_sv_ranked_clinical.vcf.gz	pass	25 contigs, primary ones in chr style
contig names	democase_sv_ranked_research.vcf.gz	pass	25 contigs, primary ones in chr style
contig consistency	all files	pass	25 contig names agree on their lengths across 15 files
genome build	all files	pass	the 25 primary contigs present have the GRCh38 lengths
samples	FATHER_repeat_expansion.vcf	pass	one file per sample: ['FATHER']
samples	MOTHER_repeat_expansion.vcf	pass	one file per sample: ['MOTHER']
samples	PROBAND_repeat_expansion.vcf	pass	one file per sample: ['PROBAND']
samples	democase_me_pli_clinical.vcf.gz	pass	columns equal the pedigree's 3 individuals
samples	democase_me_pli_research.vcf.gz	pass	columns equal the pedigree's 3 individuals
samples	democase_mt_ranked_clinical.vcf.gz	pass	columns equal the pedigree's 3 individuals
samples	democase_mt_ranked_research.vcf.gz	pass	columns equal the pedigree's 3 individuals
samples	democase_repeat_expansion_stranger.vcf.gz	pass	columns equal the pedigree's 3 individuals
samples	democase_snv_ranked_clinical.vcf.gz	pass	columns equal the pedigree's 3 individuals
samples	democase_snv_ranked_research.vcf.gz	pass	columns equal the pedigree's 3 individuals
samples	democase_sv_ranked_clinical.vcf.gz	pass	columns equal the pedigree's 3 individuals
samples	democase_sv_ranked_research.vcf.gz	pass	columns equal the pedigree's 3 individuals
read groups	FATHER_sorted_md.cram	pass	@RG SM FATHER
read groups	MOTHER_sorted_md.bam	pass	@RG SM MOTHER
read groups	PROBAND_sorted_md.bam	pass	@RG SM PROBAND
required fields	FATHER_repeat_expansion.vcf	pass	declared: FORMAT GT, FORMAT REPCN
annotation fields	FATHER_repeat_expansion.vcf	pass	every field the nf-core/raredisease 4.0.0 files of this class declare
required fields	MOTHER_repeat_expansion.vcf	pass	declared: FORMAT GT, FORMAT REPCN
annotation fields	MOTHER_repeat_expansion.vcf	pass	every field the nf-core/raredisease 4.0.0 files of this class declare
required fields	PROBAND_repeat_expansion.vcf	pass	declared: FORMAT GT, FORMAT REPCN
annotation fields	PROBAND_repeat_expansion.vcf	pass	every field the nf-core/raredisease 4.0.0 files of this class declare
required fields	democase_me_pli_clinical.vcf.gz	pass	declared: FORMAT GT
annotation fields	democase_me_pli_clinical.vcf.gz	pass	every field the nf-core/raredisease 4.0.0 files of this class declare
required fields	democase_me_pli_research.vcf.gz	pass	declared: FORMAT GT
annotation fields	democase_me_pli_research.vcf.gz	pass	every field the nf-core/raredisease 4.0.0 files of this class declare
required fields	democase_mt_ranked_clinical.vcf.gz	pass	declared: FORMAT GT
annotation fields	democase_mt_ranked_clinical.vcf.gz	pass	every field the nf-core/raredisease 4.0.0 files of this class declare
required fields	democase_mt_ranked_research.vcf.gz	pass	declared: FORMAT GT
annotation fields	democase_mt_ranked_research.vcf.gz	pass	every field the nf-core/raredisease 4.0.0 files of this class declare
required fields	democase_repeat_expansion_stranger.vcf.gz	pass	declared: INFO REPID, FORMAT GT
annotation fields	democase_repeat_expansion_stranger.vcf.gz	pass	every field the nf-core/raredisease 4.0.0 files of this class declare
required fields	democase_snv_ranked_clinical.vcf.gz	pass	declared: FORMAT GT
annotation fields	democase_snv_ranked_clinical.vcf.gz	pass	every field the nf-core/raredisease 4.0.0 files of this class declare
required fields	democase_snv_ranked_research.vcf.gz	pass	declared: FORMAT GT
annotation fields	democase_snv_ranked_research.vcf.gz	pass	every field the nf-core/raredisease 4.0.0 files of this class declare
required fields	democase_sv_ranked_clinical.vcf.gz	pass	declared: FORMAT GT
annotation fields	democase_sv_ranked_clinical.vcf.gz	pass	every field the nf-core/raredisease 4.0.0 files of this class declare
required fields	democase_sv_ranked_research.vcf.gz	pass	declared: FORMAT GT
annotation fields	democase_sv_ranked_research.vcf.gz	pass	every field the nf-core/raredisease 4.0.0 files of this class declare
normalisation	democase_me_pli_clinical.vcf.gz	pass	no record: 'normalised' true holds vacuously
normalisation	democase_me_pli_research.vcf.gz	pass	1 record: one ALT each, none to realign or trim (checked over every record from the alleles, as bcftools norm -f would judge them; that REF matches the reference is not checked)
normalisation	democase_mt_ranked_clinical.vcf.gz	pass	1 record: one ALT each, none to realign or trim (checked over every record from the alleles, as bcftools norm -f would judge them; that REF matches the reference is not checked)
normalisation	democase_mt_ranked_research.vcf.gz	pass	1 record: one ALT each, none to realign or trim (checked over every record from the alleles, as bcftools norm -f would judge them; that REF matches the reference is not checked)
normalisation	democase_repeat_expansion_stranger.vcf.gz	pass	4 records: one ALT each, none to realign or trim (checked over every record from the alleles, as bcftools norm -f would judge them; that REF matches the reference is not checked)
normalisation	democase_snv_ranked_clinical.vcf.gz	pass	no record: 'normalised' true holds vacuously
normalisation	democase_snv_ranked_research.vcf.gz	pass	374 records: one ALT each, none to realign or trim (checked over every record from the alleles, as bcftools norm -f would judge them; that REF matches the reference is not checked)
normalisation	democase_sv_ranked_clinical.vcf.gz	pass	no record: 'normalised' true holds vacuously
normalisation	democase_sv_ranked_research.vcf.gz	pass	2 records: one ALT each, none to realign or trim (checked over every record from the alleles, as bcftools norm -f would judge them; that REF matches the reference is not checked)
reference	case	pass	synthetic_reference.fasta, from pipeline params (fasta)
tool versions	qc.json	pass	every tool output read has a stated version
""", 'must_review.tsv': """\
#contract=must-review/0.9
case_id	sample_id	sample_role	call_type	status	gene_id	gene_symbol	locus	genome_build	contig	start	end	measure	values	value_intervals	locus_coverage	filters	tool_calls	catalogue_normal_max	catalogue_pathologic_min	reference_source	inheritance_mode	disease_label	tool	tool_version	source_file	detail
democase	FATHER	relative	repeat_expansion	call	HGNC:99999901		FAKEREP1	GRCh38	12	38721000	38721035	REPCN	12.0;12.0	12.0,12.0;12.0,12.0	32.9	PASS	normal	30.0	60.0	ExpansionHunter variant catalogue synthetic_variant_catalog.json; Synthetic et al (2026); PubMed 99999901	AD	SYNTHETIC-DISEASE-1	ExpansionHunter + Stranger	5.0.0 + 0.10.0	FATHER_repeat_expansion.vcf	
democase	FATHER	relative	repeat_expansion	call	HGNC:99999902		FAKEREP2	GRCh38	16	5908000	5908015	REPCN	5.0;5.0	5.0,5.0;5.0,5.0	33.2	PASS		60.0	70.0	ExpansionHunter variant catalogue synthetic_variant_catalog.json; Synthetic et al (2026); PubMed 99999902	AR	SYNTHETIC-DISEASE-2	ExpansionHunter + Stranger	5.0.0 + 0.10.0	FATHER_repeat_expansion.vcf	
democase	FATHER	relative	repeat_expansion	not_assessed			FAKEREPX	GRCh38	X	4734000	4734024	REPCN			0.0	PASS				ExpansionHunter variant catalogue synthetic_variant_catalog.json			ExpansionHunter	5.0.0	FATHER_repeat_expansion.vcf	ExpansionHunter wrote no repeat count for this locus (REPCN missing)
democase	FATHER	relative	smn1_copy_number	not_assessed				GRCh38															SMNCopyNumberCaller	unknown		SMN copy-number caller not run: smncopynumbercaller is in the pipeline's skip_tools
democase	FATHER	relative	mitochondrial_deletion	measurement				GRCh38	MT			intermediate discordant	0.0										mt_deletion_script	1.0	FATHER_mitochondria_deletions.txt	
democase	FATHER	relative	mitochondrial_deletion	measurement				GRCh38	MT			normal	8154.0										mt_deletion_script	1.0	FATHER_mitochondria_deletions.txt	
democase	FATHER	relative	mitochondrial_deletion	measurement				GRCh38	MT			ratio ppk	0.0										mt_deletion_script	1.0	FATHER_mitochondria_deletions.txt	
democase	FATHER	relative	mitochondrial_deletion	nothing_reported				GRCh38												MitoSAlt 1.1.1: the whole mitochondrial genome			MitoSAlt	1.1.1	democase_sv_ranked_research.vcf.gz	
democase	MOTHER	relative	repeat_expansion	call	HGNC:99999901		FAKEREP1	GRCh38	12	38721000	38721035	REPCN	12.0;12.0	12.0,12.0;12.0,12.0	27.2	PASS	normal	30.0	60.0	ExpansionHunter variant catalogue synthetic_variant_catalog.json; Synthetic et al (2026); PubMed 99999901	AD	SYNTHETIC-DISEASE-1	ExpansionHunter + Stranger	5.0.0 + 0.10.0	MOTHER_repeat_expansion.vcf	
democase	MOTHER	relative	repeat_expansion	not_assessed	HGNC:99999902		FAKEREP2	GRCh38	16	5908000	5908015	REPCN	5.0;6.0	5.0,5.0;6.0,6.0	4.0	LowDepth		60.0	70.0	ExpansionHunter variant catalogue synthetic_variant_catalog.json; Synthetic et al (2026); PubMed 99999902	AR	SYNTHETIC-DISEASE-2	ExpansionHunter	5.0.0	MOTHER_repeat_expansion.vcf	the locus failed the caller's filter (LowDepth); the values are what ExpansionHunter wrote and are not a call
democase	MOTHER	relative	repeat_expansion	call			FAKEREPX	GRCh38	X	4734000	4734024	REPCN	4.0;4.0	4.0,4.0;4.0,4.0	29.0	PASS				ExpansionHunter variant catalogue synthetic_variant_catalog.json			ExpansionHunter + Stranger	5.0.0 + 0.10.0	MOTHER_repeat_expansion.vcf	
democase	MOTHER	relative	smn1_copy_number	not_assessed				GRCh38															SMNCopyNumberCaller	unknown		SMN copy-number caller not run: smncopynumbercaller is in the pipeline's skip_tools
democase	MOTHER	relative	mitochondrial_deletion	measurement				GRCh38	MT			intermediate discordant	0.0										mt_deletion_script	1.0	MOTHER_mitochondria_deletions.txt	
democase	MOTHER	relative	mitochondrial_deletion	measurement				GRCh38	MT			normal	8108.0										mt_deletion_script	1.0	MOTHER_mitochondria_deletions.txt	
democase	MOTHER	relative	mitochondrial_deletion	measurement				GRCh38	MT			ratio ppk	0.0										mt_deletion_script	1.0	MOTHER_mitochondria_deletions.txt	
democase	MOTHER	relative	mitochondrial_deletion	nothing_reported				GRCh38												MitoSAlt 1.1.1: the whole mitochondrial genome			MitoSAlt	1.1.1	democase_sv_ranked_research.vcf.gz	
democase	PROBAND	proband	repeat_expansion	call	HGNC:99999901		FAKEREP1	GRCh38	12	38721000	38721035	REPCN	12.0;95.0	12.0,12.0;80.0,110.0	28.4	PASS	normal;full_mutation	30.0	60.0	ExpansionHunter variant catalogue synthetic_variant_catalog.json; Synthetic et al (2026); PubMed 99999901	AD	SYNTHETIC-DISEASE-1	ExpansionHunter + Stranger	5.0.0 + 0.10.0	PROBAND_repeat_expansion.vcf	
democase	PROBAND	proband	repeat_expansion	call	HGNC:99999902		FAKEREP2	GRCh38	16	5908000	5908015	REPCN	5.0;6.0	5.0,5.0;6.0,6.0	27.6	PASS	normal	60.0	70.0	ExpansionHunter variant catalogue synthetic_variant_catalog.json; Synthetic et al (2026); PubMed 99999902	AR	SYNTHETIC-DISEASE-2	ExpansionHunter + Stranger	5.0.0 + 0.10.0	PROBAND_repeat_expansion.vcf	
democase	PROBAND	proband	repeat_expansion	call			FAKEREPX	GRCh38	X	4734000	4734024	REPCN	7.0	7.0,7.0	15.1	PASS				ExpansionHunter variant catalogue synthetic_variant_catalog.json			ExpansionHunter + Stranger	5.0.0 + 0.10.0	PROBAND_repeat_expansion.vcf	
democase	PROBAND	proband	smn1_copy_number	not_assessed				GRCh38															SMNCopyNumberCaller	unknown		SMN copy-number caller not run: smncopynumbercaller is in the pipeline's skip_tools
democase	PROBAND	proband	mitochondrial_deletion	measurement				GRCh38	MT			intermediate discordant	12.0										mt_deletion_script	1.0	PROBAND_mitochondria_deletions.txt	
democase	PROBAND	proband	mitochondrial_deletion	measurement				GRCh38	MT			normal	7988.0										mt_deletion_script	1.0	PROBAND_mitochondria_deletions.txt	
democase	PROBAND	proband	mitochondrial_deletion	measurement				GRCh38	MT			ratio ppk	1.5										mt_deletion_script	1.0	PROBAND_mitochondria_deletions.txt	
democase	PROBAND	proband	mitochondrial_deletion	nothing_reported				GRCh38												MitoSAlt 1.1.1: the whole mitochondrial genome			MitoSAlt	1.1.1	democase_sv_ranked_research.vcf.gz	
""", 'qc.json': """\
{
  "contract": "qc/0.9",
  "case_id": "democase",
  "genome_build": "GRCh38",
  "samples": [
    "FATHER",
    "MOTHER",
    "PROBAND"
  ],
  "overall_status": "pass",
  "checks": [
    {
      "check": "contamination",
      "sample_ids": [
        "FATHER"
      ],
      "status": "pass",
      "metric": "contamination",
      "value": 0.0012,
      "expected": null,
      "region": null,
      "tool": "GATK CalculateContamination",
      "tool_version": "4.6.2.0",
      "source_file": "FATHER_contamination.contamination.table",
      "detail": null
    },
    {
      "check": "contamination",
      "sample_ids": [
        "MOTHER"
      ],
      "status": "pass",
      "metric": "contamination",
      "value": 0.0031,
      "expected": null,
      "region": null,
      "tool": "GATK CalculateContamination",
      "tool_version": "4.6.2.0",
      "source_file": "MOTHER_contamination.contamination.table",
      "detail": null
    },
    {
      "check": "contamination",
      "sample_ids": [
        "PROBAND"
      ],
      "status": "pass",
      "metric": "contamination",
      "value": 0.0,
      "expected": null,
      "region": null,
      "tool": "GATK CalculateContamination",
      "tool_version": "4.6.2.0",
      "source_file": "PROBAND_contamination.contamination.table",
      "detail": null
    },
    {
      "check": "coverage",
      "sample_ids": [
        "FATHER"
      ],
      "status": "pass",
      "metric": "mean",
      "value": 38.9,
      "expected": null,
      "region": "total",
      "tool": "mosdepth",
      "tool_version": "0.3.11",
      "source_file": "FATHER_mosdepth.mosdepth.summary.txt",
      "detail": null
    },
    {
      "check": "coverage",
      "sample_ids": [
        "MOTHER"
      ],
      "status": "pass",
      "metric": "mean",
      "value": 41.0,
      "expected": null,
      "region": "total",
      "tool": "mosdepth",
      "tool_version": "0.3.11",
      "source_file": "MOTHER_mosdepth.mosdepth.summary.txt",
      "detail": null
    },
    {
      "check": "coverage",
      "sample_ids": [
        "PROBAND"
      ],
      "status": "pass",
      "metric": "mean",
      "value": 43.25,
      "expected": null,
      "region": "total",
      "tool": "mosdepth",
      "tool_version": "0.3.11",
      "source_file": "PROBAND_mosdepth.mosdepth.summary.txt",
      "detail": null
    },
    {
      "check": "sex",
      "sample_ids": [
        "FATHER"
      ],
      "status": "pass",
      "metric": "het_ratio",
      "value": 0.0,
      "expected": "male",
      "region": null,
      "tool": "wgs-input-checker VCF estimate",
      "tool_version": "0.1.1",
      "source_file": "democase_snv_ranked_research.vcf.gz",
      "detail": "predicted male. Estimate from the VCF genotypes (peddy 0.4.8 sex_check method), not a QC tool output: 0 het and 68 hom-alt calls on chrX outside the PARs over 115 counted sites; male below het_ratio 0.6; 12 non-reference calls on chrY"
    },
    {
      "check": "sex",
      "sample_ids": [
        "MOTHER"
      ],
      "status": "pass",
      "metric": "het_ratio",
      "value": 1.288889,
      "expected": "female",
      "region": null,
      "tool": "wgs-input-checker VCF estimate",
      "tool_version": "0.1.1",
      "source_file": "democase_snv_ranked_research.vcf.gz",
      "detail": "predicted female. Estimate from the VCF genotypes (peddy 0.4.8 sex_check method), not a QC tool output: 58 het and 45 hom-alt calls on chrX outside the PARs over 115 counted sites; male below het_ratio 0.6; 0 non-reference calls on chrY"
    },
    {
      "check": "sex",
      "sample_ids": [
        "PROBAND"
      ],
      "status": "pass",
      "metric": "het_ratio",
      "value": 0.0,
      "expected": "male",
      "region": null,
      "tool": "wgs-input-checker VCF estimate",
      "tool_version": "0.1.1",
      "source_file": "democase_snv_ranked_research.vcf.gz",
      "detail": "predicted male. Estimate from the VCF genotypes (peddy 0.4.8 sex_check method), not a QC tool output: 0 het and 75 hom-alt calls on chrX outside the PARs over 115 counted sites; male below het_ratio 0.6; 12 non-reference calls on chrY"
    },
    {
      "check": "relatedness",
      "sample_ids": [
        "FATHER",
        "MOTHER"
      ],
      "status": "pass",
      "metric": "ibs0_fraction",
      "value": 0.081633,
      "expected": false,
      "region": null,
      "tool": "wgs-input-checker VCF estimate",
      "tool_version": "0.1.1",
      "source_file": "democase_snv_ranked_research.vcf.gz",
      "detail": "Estimate from the VCF genotypes, not a QC tool output: n 245, ibs0 20, ibs2 78 (ibs2/n 0.318); predicted parent and child: False (ibs0/n below 0.012, peddy 0.4.8's cutoff, here over the VCF's own sites); the pedigree says parent and child: False"
    },
    {
      "check": "relatedness",
      "sample_ids": [
        "FATHER",
        "PROBAND"
      ],
      "status": "pass",
      "metric": "ibs0_fraction",
      "value": 0.0,
      "expected": true,
      "region": null,
      "tool": "wgs-input-checker VCF estimate",
      "tool_version": "0.1.1",
      "source_file": "democase_snv_ranked_research.vcf.gz",
      "detail": "Estimate from the VCF genotypes, not a QC tool output: n 231, ibs0 0, ibs2 103 (ibs2/n 0.446); predicted parent and child: True (ibs0/n below 0.012, peddy 0.4.8's cutoff, here over the VCF's own sites); the pedigree says parent and child: True"
    },
    {
      "check": "relatedness",
      "sample_ids": [
        "MOTHER",
        "PROBAND"
      ],
      "status": "pass",
      "metric": "ibs0_fraction",
      "value": 0.0,
      "expected": true,
      "region": null,
      "tool": "wgs-input-checker VCF estimate",
      "tool_version": "0.1.1",
      "source_file": "democase_snv_ranked_research.vcf.gz",
      "detail": "Estimate from the VCF genotypes, not a QC tool output: n 227, ibs0 0, ibs2 102 (ibs2/n 0.449); predicted parent and child: True (ibs0/n below 0.012, peddy 0.4.8's cutoff, here over the VCF's own sites); the pedigree says parent and child: True"
    },
    {
      "check": "other",
      "sample_ids": [
        "PROBAND",
        "FATHER",
        "MOTHER"
      ],
      "status": "pass",
      "metric": "mendelian_error_rate",
      "value": 0.008097,
      "expected": null,
      "region": null,
      "tool": "wgs-input-checker VCF estimate",
      "tool_version": "0.1.1",
      "source_file": "democase_snv_ranked_research.vcf.gz",
      "detail": "Estimate from the VCF genotypes, not a QC tool output: 2 Mendelian errors in 247 autosomal SNV sites for child PROBAND, father FATHER, mother MOTHER; passes at or below 0.05 (project prior)"
    }
  ],
  "producer": {
    "skill": "wgs-input-checker",
    "version": "0.1.1"
  }
}
""", 'report.md': """\
# WGS input check (wgs-input-checker 0.1.1)

> ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.

- Case: democase; proband: PROBAND; individuals: FATHER, MOTHER, PROBAND
- Mode: demo; options: --demo
- Input checks: **pass**
- Reference: synthetic_reference.fasta (source: pipeline params (fasta); sha256 not computed)
- QC overall status (qc/0.9): **pass**
- Must-review rows: 24

## Input checks

| Check | Subject | Status | Detail |
|---|---|---|---|
| pedigree | democase.ped | pass | family democase, 3 individuals, proband PROBAND |
| variant classes | case | pass | given: ['mitochondrial', 'mobile_element', 'repeat_expansion', 'snv_indel', 'sv_cnv']; not given: none |
| contig names | FATHER_repeat_expansion.vcf | pass | 25 contigs, primary ones in chr style |
| contig names | FATHER_sorted_md.cram | pass | 25 contigs, primary ones in chr style |
| contig names | MOTHER_repeat_expansion.vcf | pass | 25 contigs, primary ones in chr style |
| contig names | MOTHER_sorted_md.bam | pass | 25 contigs, primary ones in chr style |
| contig names | PROBAND_repeat_expansion.vcf | pass | 25 contigs, primary ones in chr style |
| contig names | PROBAND_sorted_md.bam | pass | 25 contigs, primary ones in chr style |
| contig names | democase_me_pli_clinical.vcf.gz | pass | 25 contigs, primary ones in chr style |
| contig names | democase_me_pli_research.vcf.gz | pass | 25 contigs, primary ones in chr style |
| contig names | democase_mt_ranked_clinical.vcf.gz | pass | 25 contigs, primary ones in chr style |
| contig names | democase_mt_ranked_research.vcf.gz | pass | 25 contigs, primary ones in chr style |
| contig names | democase_repeat_expansion_stranger.vcf.gz | pass | 25 contigs, primary ones in chr style |
| contig names | democase_snv_ranked_clinical.vcf.gz | pass | 25 contigs, primary ones in chr style |
| contig names | democase_snv_ranked_research.vcf.gz | pass | 25 contigs, primary ones in chr style |
| contig names | democase_sv_ranked_clinical.vcf.gz | pass | 25 contigs, primary ones in chr style |
| contig names | democase_sv_ranked_research.vcf.gz | pass | 25 contigs, primary ones in chr style |
| contig consistency | all files | pass | 25 contig names agree on their lengths across 15 files |
| genome build | all files | pass | the 25 primary contigs present have the GRCh38 lengths |
| samples | FATHER_repeat_expansion.vcf | pass | one file per sample: ['FATHER'] |
| samples | MOTHER_repeat_expansion.vcf | pass | one file per sample: ['MOTHER'] |
| samples | PROBAND_repeat_expansion.vcf | pass | one file per sample: ['PROBAND'] |
| samples | democase_me_pli_clinical.vcf.gz | pass | columns equal the pedigree's 3 individuals |
| samples | democase_me_pli_research.vcf.gz | pass | columns equal the pedigree's 3 individuals |
| samples | democase_mt_ranked_clinical.vcf.gz | pass | columns equal the pedigree's 3 individuals |
| samples | democase_mt_ranked_research.vcf.gz | pass | columns equal the pedigree's 3 individuals |
| samples | democase_repeat_expansion_stranger.vcf.gz | pass | columns equal the pedigree's 3 individuals |
| samples | democase_snv_ranked_clinical.vcf.gz | pass | columns equal the pedigree's 3 individuals |
| samples | democase_snv_ranked_research.vcf.gz | pass | columns equal the pedigree's 3 individuals |
| samples | democase_sv_ranked_clinical.vcf.gz | pass | columns equal the pedigree's 3 individuals |
| samples | democase_sv_ranked_research.vcf.gz | pass | columns equal the pedigree's 3 individuals |
| read groups | FATHER_sorted_md.cram | pass | @RG SM FATHER |
| read groups | MOTHER_sorted_md.bam | pass | @RG SM MOTHER |
| read groups | PROBAND_sorted_md.bam | pass | @RG SM PROBAND |
| required fields | FATHER_repeat_expansion.vcf | pass | declared: FORMAT GT, FORMAT REPCN |
| annotation fields | FATHER_repeat_expansion.vcf | pass | every field the nf-core/raredisease 4.0.0 files of this class declare |
| required fields | MOTHER_repeat_expansion.vcf | pass | declared: FORMAT GT, FORMAT REPCN |
| annotation fields | MOTHER_repeat_expansion.vcf | pass | every field the nf-core/raredisease 4.0.0 files of this class declare |
| required fields | PROBAND_repeat_expansion.vcf | pass | declared: FORMAT GT, FORMAT REPCN |
| annotation fields | PROBAND_repeat_expansion.vcf | pass | every field the nf-core/raredisease 4.0.0 files of this class declare |
| required fields | democase_me_pli_clinical.vcf.gz | pass | declared: FORMAT GT |
| annotation fields | democase_me_pli_clinical.vcf.gz | pass | every field the nf-core/raredisease 4.0.0 files of this class declare |
| required fields | democase_me_pli_research.vcf.gz | pass | declared: FORMAT GT |
| annotation fields | democase_me_pli_research.vcf.gz | pass | every field the nf-core/raredisease 4.0.0 files of this class declare |
| required fields | democase_mt_ranked_clinical.vcf.gz | pass | declared: FORMAT GT |
| annotation fields | democase_mt_ranked_clinical.vcf.gz | pass | every field the nf-core/raredisease 4.0.0 files of this class declare |
| required fields | democase_mt_ranked_research.vcf.gz | pass | declared: FORMAT GT |
| annotation fields | democase_mt_ranked_research.vcf.gz | pass | every field the nf-core/raredisease 4.0.0 files of this class declare |
| required fields | democase_repeat_expansion_stranger.vcf.gz | pass | declared: INFO REPID, FORMAT GT |
| annotation fields | democase_repeat_expansion_stranger.vcf.gz | pass | every field the nf-core/raredisease 4.0.0 files of this class declare |
| required fields | democase_snv_ranked_clinical.vcf.gz | pass | declared: FORMAT GT |
| annotation fields | democase_snv_ranked_clinical.vcf.gz | pass | every field the nf-core/raredisease 4.0.0 files of this class declare |
| required fields | democase_snv_ranked_research.vcf.gz | pass | declared: FORMAT GT |
| annotation fields | democase_snv_ranked_research.vcf.gz | pass | every field the nf-core/raredisease 4.0.0 files of this class declare |
| required fields | democase_sv_ranked_clinical.vcf.gz | pass | declared: FORMAT GT |
| annotation fields | democase_sv_ranked_clinical.vcf.gz | pass | every field the nf-core/raredisease 4.0.0 files of this class declare |
| required fields | democase_sv_ranked_research.vcf.gz | pass | declared: FORMAT GT |
| annotation fields | democase_sv_ranked_research.vcf.gz | pass | every field the nf-core/raredisease 4.0.0 files of this class declare |
| normalisation | democase_me_pli_clinical.vcf.gz | pass | no record: 'normalised' true holds vacuously |
| normalisation | democase_me_pli_research.vcf.gz | pass | 1 record: one ALT each, none to realign or trim (checked over every record from the alleles, as bcftools norm -f would judge them; that REF matches the reference is not checked) |
| normalisation | democase_mt_ranked_clinical.vcf.gz | pass | 1 record: one ALT each, none to realign or trim (checked over every record from the alleles, as bcftools norm -f would judge them; that REF matches the reference is not checked) |
| normalisation | democase_mt_ranked_research.vcf.gz | pass | 1 record: one ALT each, none to realign or trim (checked over every record from the alleles, as bcftools norm -f would judge them; that REF matches the reference is not checked) |
| normalisation | democase_repeat_expansion_stranger.vcf.gz | pass | 4 records: one ALT each, none to realign or trim (checked over every record from the alleles, as bcftools norm -f would judge them; that REF matches the reference is not checked) |
| normalisation | democase_snv_ranked_clinical.vcf.gz | pass | no record: 'normalised' true holds vacuously |
| normalisation | democase_snv_ranked_research.vcf.gz | pass | 374 records: one ALT each, none to realign or trim (checked over every record from the alleles, as bcftools norm -f would judge them; that REF matches the reference is not checked) |
| normalisation | democase_sv_ranked_clinical.vcf.gz | pass | no record: 'normalised' true holds vacuously |
| normalisation | democase_sv_ranked_research.vcf.gz | pass | 2 records: one ALT each, none to realign or trim (checked over every record from the alleles, as bcftools norm -f would judge them; that REF matches the reference is not checked) |
| reference | case | pass | synthetic_reference.fasta, from pipeline params (fasta) |
| tool versions | qc.json | pass | every tool output read has a stated version |

## Annotation fields per VCF

Declared in each header; the count is of records that carry the field.

Normalised: one ALT per record and no record that bcftools norm would realign or trim, judged from the alleles (REF is not compared with the reference).

| File | Class | Records | Multi-ALT | To realign or trim | INFO fields declared | Records carrying expected INFO fields |
|---|---|---|---|---|---|---|
| democase_mt_ranked_clinical.vcf.gz | mitochondrial/clinical | 1 | 0 | 0 | FOUND_IN, CSQ, most_severe_pli, GeneticModels, RankScore, RankScoreMinMax, RankResult | CSQ 1, RankScore 1, RankScoreMinMax 1, RankResult 0, GeneticModels 0, FOUND_IN 1, most_severe_pli 0 |
| democase_mt_ranked_research.vcf.gz | mitochondrial/research | 1 | 0 | 0 | FOUND_IN, CSQ, most_severe_pli, GeneticModels, RankScore, RankScoreMinMax, RankResult | CSQ 1, RankScore 1, RankScoreMinMax 1, RankResult 0, GeneticModels 0, FOUND_IN 1, most_severe_pli 0 |
| democase_me_pli_clinical.vcf.gz | mobile_element/clinical | 0 | 0 | 0 | MEINFO, SVTYPE, CSQ, most_severe_pli | SVTYPE 0, MEINFO 0, CSQ 0, most_severe_pli 0 |
| democase_me_pli_research.vcf.gz | mobile_element/research | 1 | 0 | 0 | MEINFO, SVTYPE, CSQ, most_severe_pli | SVTYPE 1, MEINFO 1, CSQ 1, most_severe_pli 0 |
| democase_repeat_expansion_stranger.vcf.gz | repeat_expansion/None | 4 | 0 | 0 | END, REF, REPID, RL, RU, SVTYPE, VARID, STR_STATUS, STR_NORMAL_MAX, STR_PATHOLOGIC_MIN, SourceDisplay, Source, SourceId, InheritanceMode, HGNCId, RankScore, Disease | END 4, REPID 4, RU 4, STR_STATUS 3, STR_NORMAL_MAX 3, STR_PATHOLOGIC_MIN 3, HGNCId 3, InheritanceMode 3, Disease 3, Source 3, SourceId 3, SourceDisplay 3 |
| democase_snv_ranked_clinical.vcf.gz | snv_indel/clinical | 0 | 0 | 0 | FOUND_IN, GNOMADAF, GNOMADAF_grpmax, CSQ, most_severe_pli, GeneticModels, RankScore, RankScoreMinMax, RankResult | CSQ 0, RankScore 0, RankScoreMinMax 0, RankResult 0, GeneticModels 0, FOUND_IN 0, GNOMADAF 0, GNOMADAF_grpmax 0, most_severe_pli 0 |
| democase_snv_ranked_research.vcf.gz | snv_indel/research | 374 | 0 | 0 | FOUND_IN, GNOMADAF, GNOMADAF_grpmax, CSQ, most_severe_pli, GeneticModels, RankScore, RankScoreMinMax, RankResult | CSQ 10, RankScore 10, RankScoreMinMax 10, RankResult 10, GeneticModels 10, FOUND_IN 374, GNOMADAF 374, GNOMADAF_grpmax 374, most_severe_pli 10 |
| democase_sv_ranked_clinical.vcf.gz | sv_cnv/clinical | 0 | 0 | 0 | END, SVTYPE, SVLEN, HF, svdb_origin, CSQ, most_severe_pli, GeneticModels, RankScore, RankScoreMinMax, RankResult | END 0, SVTYPE 0, SVLEN 0, CSQ 0, RankScore 0, RankScoreMinMax 0, RankResult 0, GeneticModels 0, most_severe_pli 0, svdb_origin 0 |
| democase_sv_ranked_research.vcf.gz | sv_cnv/research | 2 | 0 | 0 | END, SVTYPE, SVLEN, HF, svdb_origin, CSQ, most_severe_pli, GeneticModels, RankScore, RankScoreMinMax, RankResult | END 2, SVTYPE 2, SVLEN 2, CSQ 1, RankScore 2, RankScoreMinMax 2, RankResult 0, GeneticModels 0, most_severe_pli 0, svdb_origin 2 |

## BAM/CRAM headers

| File | Format | Read-group samples | Contigs | Read by |
|---|---|---|---|---|
| FATHER_sorted_md.cram | CRAM | FATHER | 25 | python |
| MOTHER_sorted_md.bam | BAM | MOTHER | 25 | python |
| PROBAND_sorted_md.bam | BAM | PROBAND | 25 | python |

## QC checks (qc.json)

Rows whose tool is 'wgs-input-checker VCF estimate' are estimates made from the small-variant VCF's genotypes, not outputs of a QC tool; their detail says how. Contamination is never estimated.

| Check | Samples | Status | Metric | Value | Expected | Tool |
|---|---|---|---|---|---|---|
| contamination | FATHER | pass | contamination | 0.0012 | None | GATK CalculateContamination |
| contamination | MOTHER | pass | contamination | 0.0031 | None | GATK CalculateContamination |
| contamination | PROBAND | pass | contamination | 0.0 | None | GATK CalculateContamination |
| coverage | FATHER | pass | mean | 38.9 | None | mosdepth |
| coverage | MOTHER | pass | mean | 41.0 | None | mosdepth |
| coverage | PROBAND | pass | mean | 43.25 | None | mosdepth |
| sex | FATHER | pass | het_ratio | 0.0 | male | wgs-input-checker VCF estimate |
| sex | MOTHER | pass | het_ratio | 1.288889 | female | wgs-input-checker VCF estimate |
| sex | PROBAND | pass | het_ratio | 0.0 | male | wgs-input-checker VCF estimate |
| relatedness | FATHER, MOTHER | pass | ibs0_fraction | 0.081633 | False | wgs-input-checker VCF estimate |
| relatedness | FATHER, PROBAND | pass | ibs0_fraction | 0.0 | True | wgs-input-checker VCF estimate |
| relatedness | MOTHER, PROBAND | pass | ibs0_fraction | 0.0 | True | wgs-input-checker VCF estimate |
| other | PROBAND, FATHER, MOTHER | pass | mendelian_error_rate | 0.008097 | None | wgs-input-checker VCF estimate |

## Must-review rows (must_review.tsv)

| Call type | Status | Rows |
|---|---|---|
| mitochondrial_deletion | measurement | 9 |
| mitochondrial_deletion | nothing_reported | 3 |
| repeat_expansion | call | 7 |
| repeat_expansion | not_assessed | 2 |
| smn1_copy_number | not_assessed | 3 |

Variant classes not given: none.

---

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "status": "ok",
  "ok": true,
  "skill": "wgs-input-checker",
  "version": "0.1.1",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "sha256:b6478c0fc9f1a8b20e8529f78e7a09b181cb2fe78074a8a2ef833cb351805018",
  "datasets": [
    {
      "namespace": "clawbio",
      "name": "skills/wgs-input-checker/demo/democase",
      "version": "0.1.1"
    }
  ],
  "summary": {
    "case_id": "democase",
    "proband": "PROBAND",
    "input_status": "pass",
    "qc_overall_status": "pass",
    "must_review_rows": 24,
    "contract_files_written": true,
    "contract_errors": 0
  },
  "data": {
    "mode": "demo",
    "options": [
      "--demo"
    ],
    "input_checks": [
      {
        "check": "pedigree",
        "subject": "democase.ped",
        "status": "pass",
        "detail": "family democase, 3 individuals, proband PROBAND"
      },
      {
        "check": "variant classes",
        "subject": "case",
        "status": "pass",
        "detail": "given: ['mitochondrial', 'mobile_element', 'repeat_expansion', 'snv_indel', 'sv_cnv']; not given: none"
      },
      {
        "check": "contig names",
        "subject": "FATHER_repeat_expansion.vcf",
        "status": "pass",
        "detail": "25 contigs, primary ones in chr style"
      },
      {
        "check": "contig names",
        "subject": "FATHER_sorted_md.cram",
        "status": "pass",
        "detail": "25 contigs, primary ones in chr style"
      },
      {
        "check": "contig names",
        "subject": "MOTHER_repeat_expansion.vcf",
        "status": "pass",
        "detail": "25 contigs, primary ones in chr style"
      },
      {
        "check": "contig names",
        "subject": "MOTHER_sorted_md.bam",
        "status": "pass",
        "detail": "25 contigs, primary ones in chr style"
      },
      {
        "check": "contig names",
        "subject": "PROBAND_repeat_expansion.vcf",
        "status": "pass",
        "detail": "25 contigs, primary ones in chr style"
      },
      {
        "check": "contig names",
        "subject": "PROBAND_sorted_md.bam",
        "status": "pass",
        "detail": "25 contigs, primary ones in chr style"
      },
      {
        "check": "contig names",
        "subject": "democase_me_pli_clinical.vcf.gz",
        "status": "pass",
        "detail": "25 contigs, primary ones in chr style"
      },
      {
        "check": "contig names",
        "subject": "democase_me_pli_research.vcf.gz",
        "status": "pass",
        "detail": "25 contigs, primary ones in chr style"
      },
      {
        "check": "contig names",
        "subject": "democase_mt_ranked_clinical.vcf.gz",
        "status": "pass",
        "detail": "25 contigs, primary ones in chr style"
      },
      {
        "check": "contig names",
        "subject": "democase_mt_ranked_research.vcf.gz",
        "status": "pass",
        "detail": "25 contigs, primary ones in chr style"
      },
      {
        "check": "contig names",
        "subject": "democase_repeat_expansion_stranger.vcf.gz",
        "status": "pass",
        "detail": "25 contigs, primary ones in chr style"
      },
      {
        "check": "contig names",
        "subject": "democase_snv_ranked_clinical.vcf.gz",
        "status": "pass",
        "detail": "25 contigs, primary ones in chr style"
      },
      {
        "check": "contig names",
        "subject": "democase_snv_ranked_research.vcf.gz",
        "status": "pass",
        "detail": "25 contigs, primary ones in chr style"
      },
      {
        "check": "contig names",
        "subject": "democase_sv_ranked_clinical.vcf.gz",
        "status": "pass",
        "detail": "25 contigs, primary ones in chr style"
      },
      {
        "check": "contig names",
        "subject": "democase_sv_ranked_research.vcf.gz",
        "status": "pass",
        "detail": "25 contigs, primary ones in chr style"
      },
      {
        "check": "contig consistency",
        "subject": "all files",
        "status": "pass",
        "detail": "25 contig names agree on their lengths across 15 files"
      },
      {
        "check": "genome build",
        "subject": "all files",
        "status": "pass",
        "detail": "the 25 primary contigs present have the GRCh38 lengths"
      },
      {
        "check": "samples",
        "subject": "FATHER_repeat_expansion.vcf",
        "status": "pass",
        "detail": "one file per sample: ['FATHER']"
      },
      {
        "check": "samples",
        "subject": "MOTHER_repeat_expansion.vcf",
        "status": "pass",
        "detail": "one file per sample: ['MOTHER']"
      },
      {
        "check": "samples",
        "subject": "PROBAND_repeat_expansion.vcf",
        "status": "pass",
        "detail": "one file per sample: ['PROBAND']"
      },
      {
        "check": "samples",
        "subject": "democase_me_pli_clinical.vcf.gz",
        "status": "pass",
        "detail": "columns equal the pedigree's 3 individuals"
      },
      {
        "check": "samples",
        "subject": "democase_me_pli_research.vcf.gz",
        "status": "pass",
        "detail": "columns equal the pedigree's 3 individuals"
      },
      {
        "check": "samples",
        "subject": "democase_mt_ranked_clinical.vcf.gz",
        "status": "pass",
        "detail": "columns equal the pedigree's 3 individuals"
      },
      {
        "check": "samples",
        "subject": "democase_mt_ranked_research.vcf.gz",
        "status": "pass",
        "detail": "columns equal the pedigree's 3 individuals"
      },
      {
        "check": "samples",
        "subject": "democase_repeat_expansion_stranger.vcf.gz",
        "status": "pass",
        "detail": "columns equal the pedigree's 3 individuals"
      },
      {
        "check": "samples",
        "subject": "democase_snv_ranked_clinical.vcf.gz",
        "status": "pass",
        "detail": "columns equal the pedigree's 3 individuals"
      },
      {
        "check": "samples",
        "subject": "democase_snv_ranked_research.vcf.gz",
        "status": "pass",
        "detail": "columns equal the pedigree's 3 individuals"
      },
      {
        "check": "samples",
        "subject": "democase_sv_ranked_clinical.vcf.gz",
        "status": "pass",
        "detail": "columns equal the pedigree's 3 individuals"
      },
      {
        "check": "samples",
        "subject": "democase_sv_ranked_research.vcf.gz",
        "status": "pass",
        "detail": "columns equal the pedigree's 3 individuals"
      },
      {
        "check": "read groups",
        "subject": "FATHER_sorted_md.cram",
        "status": "pass",
        "detail": "@RG SM FATHER"
      },
      {
        "check": "read groups",
        "subject": "MOTHER_sorted_md.bam",
        "status": "pass",
        "detail": "@RG SM MOTHER"
      },
      {
        "check": "read groups",
        "subject": "PROBAND_sorted_md.bam",
        "status": "pass",
        "detail": "@RG SM PROBAND"
      },
      {
        "check": "required fields",
        "subject": "FATHER_repeat_expansion.vcf",
        "status": "pass",
        "detail": "declared: FORMAT GT, FORMAT REPCN"
      },
      {
        "check": "annotation fields",
        "subject": "FATHER_repeat_expansion.vcf",
        "status": "pass",
        "detail": "every field the nf-core/raredisease 4.0.0 files of this class declare"
      },
      {
        "check": "required fields",
        "subject": "MOTHER_repeat_expansion.vcf",
        "status": "pass",
        "detail": "declared: FORMAT GT, FORMAT REPCN"
      },
      {
        "check": "annotation fields",
        "subject": "MOTHER_repeat_expansion.vcf",
        "status": "pass",
        "detail": "every field the nf-core/raredisease 4.0.0 files of this class declare"
      },
      {
        "check": "required fields",
        "subject": "PROBAND_repeat_expansion.vcf",
        "status": "pass",
        "detail": "declared: FORMAT GT, FORMAT REPCN"
      },
      {
        "check": "annotation fields",
        "subject": "PROBAND_repeat_expansion.vcf",
        "status": "pass",
        "detail": "every field the nf-core/raredisease 4.0.0 files of this class declare"
      },
      {
        "check": "required fields",
        "subject": "democase_me_pli_clinical.vcf.gz",
        "status": "pass",
        "detail": "declared: FORMAT GT"
      },
      {
        "check": "annotation fields",
        "subject": "democase_me_pli_clinical.vcf.gz",
        "status": "pass",
        "detail": "every field the nf-core/raredisease 4.0.0 files of this class declare"
      },
      {
        "check": "required fields",
        "subject": "democase_me_pli_research.vcf.gz",
        "status": "pass",
        "detail": "declared: FORMAT GT"
      },
      {
        "check": "annotation fields",
        "subject": "democase_me_pli_research.vcf.gz",
        "status": "pass",
        "detail": "every field the nf-core/raredisease 4.0.0 files of this class declare"
      },
      {
        "check": "required fields",
        "subject": "democase_mt_ranked_clinical.vcf.gz",
        "status": "pass",
        "detail": "declared: FORMAT GT"
      },
      {
        "check": "annotation fields",
        "subject": "democase_mt_ranked_clinical.vcf.gz",
        "status": "pass",
        "detail": "every field the nf-core/raredisease 4.0.0 files of this class declare"
      },
      {
        "check": "required fields",
        "subject": "democase_mt_ranked_research.vcf.gz",
        "status": "pass",
        "detail": "declared: FORMAT GT"
      },
      {
        "check": "annotation fields",
        "subject": "democase_mt_ranked_research.vcf.gz",
        "status": "pass",
        "detail": "every field the nf-core/raredisease 4.0.0 files of this class declare"
      },
      {
        "check": "required fields",
        "subject": "democase_repeat_expansion_stranger.vcf.gz",
        "status": "pass",
        "detail": "declared: INFO REPID, FORMAT GT"
      },
      {
        "check": "annotation fields",
        "subject": "democase_repeat_expansion_stranger.vcf.gz",
        "status": "pass",
        "detail": "every field the nf-core/raredisease 4.0.0 files of this class declare"
      },
      {
        "check": "required fields",
        "subject": "democase_snv_ranked_clinical.vcf.gz",
        "status": "pass",
        "detail": "declared: FORMAT GT"
      },
      {
        "check": "annotation fields",
        "subject": "democase_snv_ranked_clinical.vcf.gz",
        "status": "pass",
        "detail": "every field the nf-core/raredisease 4.0.0 files of this class declare"
      },
      {
        "check": "required fields",
        "subject": "democase_snv_ranked_research.vcf.gz",
        "status": "pass",
        "detail": "declared: FORMAT GT"
      },
      {
        "check": "annotation fields",
        "subject": "democase_snv_ranked_research.vcf.gz",
        "status": "pass",
        "detail": "every field the nf-core/raredisease 4.0.0 files of this class declare"
      },
      {
        "check": "required fields",
        "subject": "democase_sv_ranked_clinical.vcf.gz",
        "status": "pass",
        "detail": "declared: FORMAT GT"
      },
      {
        "check": "annotation fields",
        "subject": "democase_sv_ranked_clinical.vcf.gz",
        "status": "pass",
        "detail": "every field the nf-core/raredisease 4.0.0 files of this class declare"
      },
      {
        "check": "required fields",
        "subject": "democase_sv_ranked_research.vcf.gz",
        "status": "pass",
        "detail": "declared: FORMAT GT"
      },
      {
        "check": "annotation fields",
        "subject": "democase_sv_ranked_research.vcf.gz",
        "status": "pass",
        "detail": "every field the nf-core/raredisease 4.0.0 files of this class declare"
      },
      {
        "check": "normalisation",
        "subject": "democase_me_pli_clinical.vcf.gz",
        "status": "pass",
        "detail": "no record: 'normalised' true holds vacuously"
      },
      {
        "check": "normalisation",
        "subject": "democase_me_pli_research.vcf.gz",
        "status": "pass",
        "detail": "1 record: one ALT each, none to realign or trim (checked over every record from the alleles, as bcftools norm -f would judge them; that REF matches the reference is not checked)"
      },
      {
        "check": "normalisation",
        "subject": "democase_mt_ranked_clinical.vcf.gz",
        "status": "pass",
        "detail": "1 record: one ALT each, none to realign or trim (checked over every record from the alleles, as bcftools norm -f would judge them; that REF matches the reference is not checked)"
      },
      {
        "check": "normalisation",
        "subject": "democase_mt_ranked_research.vcf.gz",
        "status": "pass",
        "detail": "1 record: one ALT each, none to realign or trim (checked over every record from the alleles, as bcftools norm -f would judge them; that REF matches the reference is not checked)"
      },
      {
        "check": "normalisation",
        "subject": "democase_repeat_expansion_stranger.vcf.gz",
        "status": "pass",
        "detail": "4 records: one ALT each, none to realign or trim (checked over every record from the alleles, as bcftools norm -f would judge them; that REF matches the reference is not checked)"
      },
      {
        "check": "normalisation",
        "subject": "democase_snv_ranked_clinical.vcf.gz",
        "status": "pass",
        "detail": "no record: 'normalised' true holds vacuously"
      },
      {
        "check": "normalisation",
        "subject": "democase_snv_ranked_research.vcf.gz",
        "status": "pass",
        "detail": "374 records: one ALT each, none to realign or trim (checked over every record from the alleles, as bcftools norm -f would judge them; that REF matches the reference is not checked)"
      },
      {
        "check": "normalisation",
        "subject": "democase_sv_ranked_clinical.vcf.gz",
        "status": "pass",
        "detail": "no record: 'normalised' true holds vacuously"
      },
      {
        "check": "normalisation",
        "subject": "democase_sv_ranked_research.vcf.gz",
        "status": "pass",
        "detail": "2 records: one ALT each, none to realign or trim (checked over every record from the alleles, as bcftools norm -f would judge them; that REF matches the reference is not checked)"
      },
      {
        "check": "reference",
        "subject": "case",
        "status": "pass",
        "detail": "synthetic_reference.fasta, from pipeline params (fasta)"
      },
      {
        "check": "tool versions",
        "subject": "qc.json",
        "status": "pass",
        "detail": "every tool output read has a stated version"
      }
    ],
    "vcfs": [
      {
        "name": "democase_mt_ranked_clinical.vcf.gz",
        "variant_class": "mitochondrial",
        "selection": "clinical",
        "fileformat": "VCFv4.2",
        "samples": [
          "PROBAND",
          "MOTHER",
          "FATHER"
        ],
        "records": 1,
        "multi_alt_records": 0,
        "realign_records": 0,
        "info_ids": [
          "FOUND_IN",
          "CSQ",
          "most_severe_pli",
          "GeneticModels",
          "RankScore",
          "RankScoreMinMax",
          "RankResult"
        ],
        "format_ids": [
          "GT",
          "AD",
          "AF",
          "DP"
        ],
        "records_with_field": {
          "CSQ": 1,
          "RankScore": 1,
          "RankScoreMinMax": 1,
          "RankResult": 0,
          "GeneticModels": 0,
          "FOUND_IN": 1,
          "most_severe_pli": 0
        }
      },
      {
        "name": "democase_mt_ranked_research.vcf.gz",
        "variant_class": "mitochondrial",
        "selection": "research",
        "fileformat": "VCFv4.2",
        "samples": [
          "PROBAND",
          "MOTHER",
          "FATHER"
        ],
        "records": 1,
        "multi_alt_records": 0,
        "realign_records": 0,
        "info_ids": [
          "FOUND_IN",
          "CSQ",
          "most_severe_pli",
          "GeneticModels",
          "RankScore",
          "RankScoreMinMax",
          "RankResult"
        ],
        "format_ids": [
          "GT",
          "AD",
          "AF",
          "DP"
        ],
        "records_with_field": {
          "CSQ": 1,
          "RankScore": 1,
          "RankScoreMinMax": 1,
          "RankResult": 0,
          "GeneticModels": 0,
          "FOUND_IN": 1,
          "most_severe_pli": 0
        }
      },
      {
        "name": "democase_me_pli_clinical.vcf.gz",
        "variant_class": "mobile_element",
        "selection": "clinical",
        "fileformat": "VCFv4.2",
        "samples": [
          "PROBAND",
          "MOTHER",
          "FATHER"
        ],
        "records": 0,
        "multi_alt_records": 0,
        "realign_records": 0,
        "info_ids": [
          "MEINFO",
          "SVTYPE",
          "CSQ",
          "most_severe_pli"
        ],
        "format_ids": [
          "GQ",
          "GT"
        ],
        "records_with_field": {
          "SVTYPE": 0,
          "MEINFO": 0,
          "CSQ": 0,
          "most_severe_pli": 0
        }
      },
      {
        "name": "democase_me_pli_research.vcf.gz",
        "variant_class": "mobile_element",
        "selection": "research",
        "fileformat": "VCFv4.2",
        "samples": [
          "PROBAND",
          "MOTHER",
          "FATHER"
        ],
        "records": 1,
        "multi_alt_records": 0,
        "realign_records": 0,
        "info_ids": [
          "MEINFO",
          "SVTYPE",
          "CSQ",
          "most_severe_pli"
        ],
        "format_ids": [
          "GQ",
          "GT"
        ],
        "records_with_field": {
          "SVTYPE": 1,
          "MEINFO": 1,
          "CSQ": 1,
          "most_severe_pli": 0
        }
      },
      {
        "name": "democase_repeat_expansion_stranger.vcf.gz",
        "variant_class": "repeat_expansion",
        "selection": null,
        "fileformat": "VCFv4.1",
        "samples": [
          "PROBAND",
          "MOTHER",
          "FATHER"
        ],
        "records": 4,
        "multi_alt_records": 0,
        "realign_records": 0,
        "info_ids": [
          "END",
          "REF",
          "REPID",
          "RL",
          "RU",
          "SVTYPE",
          "VARID",
          "STR_STATUS",
          "STR_NORMAL_MAX",
          "STR_PATHOLOGIC_MIN",
          "SourceDisplay",
          "Source",
          "SourceId",
          "InheritanceMode",
          "HGNCId",
          "RankScore",
          "Disease"
        ],
        "format_ids": [
          "GT",
          "LC",
          "REPCI",
          "REPCN",
          "SO"
        ],
        "records_with_field": {
          "END": 4,
          "REPID": 4,
          "RU": 4,
          "STR_STATUS": 3,
          "STR_NORMAL_MAX": 3,
          "STR_PATHOLOGIC_MIN": 3,
          "HGNCId": 3,
          "InheritanceMode": 3,
          "Disease": 3,
          "Source": 3,
          "SourceId": 3,
          "SourceDisplay": 3
        }
      },
      {
        "name": "democase_snv_ranked_clinical.vcf.gz",
        "variant_class": "snv_indel",
        "selection": "clinical",
        "fileformat": "VCFv4.2",
        "samples": [
          "PROBAND",
          "MOTHER",
          "FATHER"
        ],
        "records": 0,
        "multi_alt_records": 0,
        "realign_records": 0,
        "info_ids": [
          "FOUND_IN",
          "GNOMADAF",
          "GNOMADAF_grpmax",
          "CSQ",
          "most_severe_pli",
          "GeneticModels",
          "RankScore",
          "RankScoreMinMax",
          "RankResult"
        ],
        "format_ids": [
          "AD",
          "DP",
          "GQ",
          "GT"
        ],
        "records_with_field": {
          "CSQ": 0,
          "RankScore": 0,
          "RankScoreMinMax": 0,
          "RankResult": 0,
          "GeneticModels": 0,
          "FOUND_IN": 0,
          "GNOMADAF": 0,
          "GNOMADAF_grpmax": 0,
          "most_severe_pli": 0
        }
      },
      {
        "name": "democase_snv_ranked_research.vcf.gz",
        "variant_class": "snv_indel",
        "selection": "research",
        "fileformat": "VCFv4.2",
        "samples": [
          "PROBAND",
          "MOTHER",
          "FATHER"
        ],
        "records": 374,
        "multi_alt_records": 0,
        "realign_records": 0,
        "info_ids": [
          "FOUND_IN",
          "GNOMADAF",
          "GNOMADAF_grpmax",
          "CSQ",
          "most_severe_pli",
          "GeneticModels",
          "RankScore",
          "RankScoreMinMax",
          "RankResult"
        ],
        "format_ids": [
          "AD",
          "DP",
          "GQ",
          "GT"
        ],
        "records_with_field": {
          "CSQ": 10,
          "RankScore": 10,
          "RankScoreMinMax": 10,
          "RankResult": 10,
          "GeneticModels": 10,
          "FOUND_IN": 374,
          "GNOMADAF": 374,
          "GNOMADAF_grpmax": 374,
          "most_severe_pli": 10
        }
      },
      {
        "name": "democase_sv_ranked_clinical.vcf.gz",
        "variant_class": "sv_cnv",
        "selection": "clinical",
        "fileformat": "VCFv4.2",
        "samples": [
          "PROBAND",
          "MOTHER",
          "FATHER"
        ],
        "records": 0,
        "multi_alt_records": 0,
        "realign_records": 0,
        "info_ids": [
          "END",
          "SVTYPE",
          "SVLEN",
          "HF",
          "svdb_origin",
          "CSQ",
          "most_severe_pli",
          "GeneticModels",
          "RankScore",
          "RankScoreMinMax",
          "RankResult"
        ],
        "format_ids": [
          "GT",
          "CN"
        ],
        "records_with_field": {
          "END": 0,
          "SVTYPE": 0,
          "SVLEN": 0,
          "CSQ": 0,
          "RankScore": 0,
          "RankScoreMinMax": 0,
          "RankResult": 0,
          "GeneticModels": 0,
          "most_severe_pli": 0,
          "svdb_origin": 0
        }
      },
      {
        "name": "democase_sv_ranked_research.vcf.gz",
        "variant_class": "sv_cnv",
        "selection": "research",
        "fileformat": "VCFv4.2",
        "samples": [
          "PROBAND",
          "MOTHER",
          "FATHER"
        ],
        "records": 2,
        "multi_alt_records": 0,
        "realign_records": 0,
        "info_ids": [
          "END",
          "SVTYPE",
          "SVLEN",
          "HF",
          "svdb_origin",
          "CSQ",
          "most_severe_pli",
          "GeneticModels",
          "RankScore",
          "RankScoreMinMax",
          "RankResult"
        ],
        "format_ids": [
          "GT",
          "CN"
        ],
        "records_with_field": {
          "END": 2,
          "SVTYPE": 2,
          "SVLEN": 2,
          "CSQ": 1,
          "RankScore": 2,
          "RankScoreMinMax": 2,
          "RankResult": 0,
          "GeneticModels": 0,
          "most_severe_pli": 0,
          "svdb_origin": 2
        }
      }
    ],
    "alignments": [
      {
        "name": "FATHER_sorted_md.cram",
        "format": "CRAM",
        "reader": "python",
        "read_group_samples": [
          "FATHER"
        ],
        "contigs": 25
      },
      {
        "name": "MOTHER_sorted_md.bam",
        "format": "BAM",
        "reader": "python",
        "read_group_samples": [
          "MOTHER"
        ],
        "contigs": 25
      },
      {
        "name": "PROBAND_sorted_md.bam",
        "format": "BAM",
        "reader": "python",
        "read_group_samples": [
          "PROBAND"
        ],
        "contigs": 25
      }
    ],
    "absent_classes": [],
    "contract_errors": [],
    "estimates": {
      "source_file": "democase_snv_ranked_research.vcf.gz",
      "sex": {
        "FATHER": {
          "hom_ref": 47,
          "het": 0,
          "hom_alt": 68,
          "chrY_nonref_calls": 12,
          "het_ratio": 0.0,
          "sites": 115,
          "predicted_sex": "male"
        },
        "MOTHER": {
          "hom_ref": 12,
          "het": 58,
          "hom_alt": 45,
          "chrY_nonref_calls": 0,
          "het_ratio": 1.288888888888889,
          "sites": 115,
          "predicted_sex": "female"
        },
        "PROBAND": {
          "hom_ref": 40,
          "het": 0,
          "hom_alt": 75,
          "chrY_nonref_calls": 12,
          "het_ratio": 0.0,
          "sites": 115,
          "predicted_sex": "male"
        }
      },
      "pairs": {
        "FATHER|MOTHER": {
          "n": 245,
          "ibs0": 20,
          "ibs2": 78
        },
        "FATHER|PROBAND": {
          "n": 231,
          "ibs0": 0,
          "ibs2": 103
        },
        "MOTHER|PROBAND": {
          "n": 227,
          "ibs0": 0,
          "ibs2": 102
        }
      },
      "trios": {
        "PROBAND": {
          "father": "FATHER",
          "mother": "MOTHER",
          "n": 247,
          "errors": 2
        }
      }
    },
    "reference": {
      "name": "synthetic_reference.fasta",
      "sha256": null,
      "source": "pipeline params (fasta)",
      "statements": [
        {
          "source": "pipeline params (fasta)",
          "name": "synthetic_reference.fasta"
        }
      ]
    },
    "tool_versions": {
      "bgzip": "1.22.1",
      "expansionhunter": "5.0.0",
      "gatk4": "4.6.2.0",
      "mitosalt": "1.1.1",
      "mosdepth": "0.3.11",
      "mitodel": "1.0",
      "samtools": "1.23",
      "stranger": "0.10.0",
      "tabix": "1.23",
      "nf-core/raredisease": "v4.0.0-g4846681",
      "Nextflow": "26.10.7"
    },
    "settings": {
      "genome_build": "GRCh38",
      "grch38_primary_contig_lengths": {
        "chr1": 248956422,
        "chr2": 242193529,
        "chr3": 198295559,
        "chr4": 190214555,
        "chr5": 181538259,
        "chr6": 170805979,
        "chr7": 159345973,
        "chr8": 145138636,
        "chr9": 138394717,
        "chr10": 133797422,
        "chr11": 135086622,
        "chr12": 133275309,
        "chr13": 114364328,
        "chr14": 107043718,
        "chr15": 101991189,
        "chr16": 90338345,
        "chr17": 83257441,
        "chr18": 80373285,
        "chr19": 58617616,
        "chr20": 64444167,
        "chr21": 46709983,
        "chr22": 50818468,
        "chrX": 156040895,
        "chrY": 57227415,
        "chrM": 16569
      },
      "primary_contigs_without_prefix": [
        "1",
        "2",
        "3",
        "4",
        "5",
        "6",
        "7",
        "8",
        "9",
        "10",
        "11",
        "12",
        "13",
        "14",
        "15",
        "16",
        "17",
        "18",
        "19",
        "20",
        "21",
        "22",
        "X",
        "Y",
        "M",
        "MT"
      ],
      "variant_vcf_patterns": {
        "snv_indel": "^(?P<case>.+)_snv_ranked_(?P<selection>clinical|research)\\\\.vcf\\\\.gz$",
        "sv_cnv": "^(?P<case>.+)_sv_ranked_(?P<selection>clinical|research)\\\\.vcf\\\\.gz$",
        "mitochondrial": "^(?P<case>.+)_mt_ranked_(?P<selection>clinical|research)\\\\.vcf\\\\.gz$",
        "mobile_element": "^(?P<case>.+)_me_pli_(?P<selection>clinical|research)\\\\.vcf\\\\.gz$",
        "repeat_expansion": "^(?P<case>.+)_repeat_expansion_stranger\\\\.vcf\\\\.gz$"
      },
      "tool_output_patterns": {
        "pedigree": "^(?P<case>[^.]+)(?<!_resolved)\\\\.ped$",
        "peddy_ped_check": "^(?P<case>.+)\\\\.ped_check\\\\.csv$",
        "peddy_het_check": "^(?P<case>.+)\\\\.het_check\\\\.csv$",
        "peddy_sex_check": "^(?P<case>.+)\\\\.sex_check\\\\.csv$",
        "mosdepth_summary": "^(?P<sample>.+)_mosdepth\\\\.mosdepth\\\\.summary\\\\.txt$",
        "gatk_contamination": "^(?P<sample>.+)_contamination\\\\.contamination\\\\.table$",
        "verifybamid_selfsm": "^(?P<sample>.+)\\\\.selfSM$",
        "ngsbits_sex": "^(?P<sample>.+)_ngsbits_sex\\\\.tsv$",
        "expansionhunter_vcf": "^(?P<sample>.+)_repeat_expansion\\\\.vcf$",
        "mt_deletions": "^(?P<sample>.+)_mitochondria_deletions\\\\.txt$",
        "software_versions": "^nf_core_raredisease_software_mqc_versions\\\\.yml$",
        "pipeline_params": "^params_.+\\\\.json$",
        "alignment": "^(?P<sample>.+)_sorted_md\\\\.(bam|cram)$"
      },
      "ignored_alignment_suffixes": [
        "_mt_subsample.bam"
      ],
      "required_variant_classes": [
        "snv_indel"
      ],
      "consumer_required_info_fields": {
        "repeat_expansion": [
          "REPID"
        ]
      },
      "consumer_required_format_fields": {
        "snv_indel": [
          "GT"
        ],
        "sv_cnv": [
          "GT"
        ],
        "mitochondrial": [
          "GT"
        ],
        "mobile_element": [
          "GT"
        ],
        "repeat_expansion": [
          "GT"
        ],
        "expansionhunter_vcf": [
          "GT",
          "REPCN"
        ]
      },
      "expected_info_fields": {
        "snv_indel": [
          "CSQ",
          "RankScore",
          "RankScoreMinMax",
          "RankResult",
          "GeneticModels",
          "FOUND_IN",
          "GNOMADAF",
          "GNOMADAF_grpmax",
          "most_severe_pli"
        ],
        "sv_cnv": [
          "END",
          "SVTYPE",
          "SVLEN",
          "CSQ",
          "RankScore",
          "RankScoreMinMax",
          "RankResult",
          "GeneticModels",
          "most_severe_pli",
          "svdb_origin"
        ],
        "mitochondrial": [
          "CSQ",
          "RankScore",
          "RankScoreMinMax",
          "RankResult",
          "GeneticModels",
          "FOUND_IN",
          "most_severe_pli"
        ],
        "mobile_element": [
          "SVTYPE",
          "MEINFO",
          "CSQ",
          "most_severe_pli"
        ],
        "repeat_expansion": [
          "END",
          "REPID",
          "RU",
          "STR_STATUS",
          "STR_NORMAL_MAX",
          "STR_PATHOLOGIC_MIN",
          "HGNCId",
          "InheritanceMode",
          "Disease",
          "Source",
          "SourceId",
          "SourceDisplay"
        ]
      },
      "expected_format_fields": {
        "snv_indel": [
          "AD",
          "DP",
          "GQ"
        ],
        "sv_cnv": [
          "CN"
        ],
        "mitochondrial": [
          "AD",
          "AF",
          "DP"
        ],
        "mobile_element": [
          "GQ"
        ],
        "repeat_expansion": [
          "REPCN"
        ],
        "expansionhunter_vcf": [
          "REPCN",
          "REPCI",
          "LC",
          "SO"
        ]
      },
      "sv_caller_info_field": "svdb_origin",
      "small_variant_caller_info_field": "FOUND_IN",
      "mobile_element_callers": [
        "retroseq"
      ],
      "repeat_callers": [
        "expansionhunter",
        "stranger"
      ],
      "coverage_min_mean": 20.0,
      "contamination_max": 0.02,
      "peddy_parent_ibs0_max": 0.012,
      "peddy_duplicate_rel_min": 0.75,
      "sex_par_regions": [
        [
          10000,
          2781479
        ],
        [
          154931044,
          156030895
        ]
      ],
      "sex_het_ratio_male_max": 0.6,
      "sex_min_depth": 7,
      "sex_min_call_rate": 0.5,
      "sex_min_aaf": 0.01,
      "sex_max_sites": 10000,
      "estimate_min_sites": 100,
      "duplicate_ibs2_min": 0.95,
      "mendelian_error_rate_max": 0.05
    }
  }
}\
""", 'variant_calls.json': """\
{
  "contract": "variant-calls/0.9",
  "case_id": "democase",
  "genome_build": "GRCh38",
  "contig_style": "chr",
  "reference": {
    "name": "synthetic_reference.fasta",
    "sha256": null
  },
  "proband_id": "PROBAND",
  "pedigree": {
    "path": "family.ped",
    "sha256": "92f93c4c337e86fb438efe5a97394987bb3102bc04c0237759889e734695a888"
  },
  "files": [
    {
      "path": "calls/democase_mt_ranked_clinical.vcf.gz",
      "sha256": "9ecf297254f9890073d5c3c75541e763cbb291e8cf2ffa8c095f59c872b3eb7a",
      "variant_class": "mitochondrial",
      "selection": "clinical",
      "samples": [
        "PROBAND",
        "MOTHER",
        "FATHER"
      ],
      "callers": [
        "mutect2"
      ],
      "normalised": true,
      "info_fields": [
        "CSQ",
        "RankScore",
        "RankScoreMinMax",
        "RankResult",
        "GeneticModels",
        "FOUND_IN",
        "most_severe_pli"
      ],
      "format_fields": [
        "AD",
        "AF",
        "DP"
      ]
    },
    {
      "path": "calls/democase_mt_ranked_research.vcf.gz",
      "sha256": "0c5fe4540b53976876563b05573ba50648360b2082bbde62298764a264c7379a",
      "variant_class": "mitochondrial",
      "selection": "research",
      "samples": [
        "PROBAND",
        "MOTHER",
        "FATHER"
      ],
      "callers": [
        "mutect2"
      ],
      "normalised": true,
      "info_fields": [
        "CSQ",
        "RankScore",
        "RankScoreMinMax",
        "RankResult",
        "GeneticModels",
        "FOUND_IN",
        "most_severe_pli"
      ],
      "format_fields": [
        "AD",
        "AF",
        "DP"
      ]
    },
    {
      "path": "calls/democase_me_pli_clinical.vcf.gz",
      "sha256": "b6f9c7b38050b72d629fb7a4a34b42c6d98c9a8c2a900c54784432a9cfa46e89",
      "variant_class": "mobile_element",
      "selection": "clinical",
      "samples": [
        "PROBAND",
        "MOTHER",
        "FATHER"
      ],
      "callers": [
        "retroseq"
      ],
      "normalised": true,
      "info_fields": [
        "SVTYPE",
        "MEINFO",
        "CSQ",
        "most_severe_pli"
      ],
      "format_fields": [
        "GQ"
      ]
    },
    {
      "path": "calls/democase_me_pli_research.vcf.gz",
      "sha256": "9f86060e0511038e9bcaafffeda710d99e27de27f47f17082febdd83ba1fc1b0",
      "variant_class": "mobile_element",
      "selection": "research",
      "samples": [
        "PROBAND",
        "MOTHER",
        "FATHER"
      ],
      "callers": [
        "retroseq"
      ],
      "normalised": true,
      "info_fields": [
        "SVTYPE",
        "MEINFO",
        "CSQ",
        "most_severe_pli"
      ],
      "format_fields": [
        "GQ"
      ]
    },
    {
      "path": "calls/democase_repeat_expansion_stranger.vcf.gz",
      "sha256": "ed64e3b958f851b9bee754ed63a05f575d5449bbedbbd9c0baa07ae7ecba929d",
      "variant_class": "repeat_expansion",
      "selection": null,
      "samples": [
        "PROBAND",
        "MOTHER",
        "FATHER"
      ],
      "callers": [
        "expansionhunter",
        "stranger"
      ],
      "normalised": true,
      "info_fields": [
        "END",
        "REPID",
        "RU",
        "STR_STATUS",
        "STR_NORMAL_MAX",
        "STR_PATHOLOGIC_MIN",
        "HGNCId",
        "InheritanceMode",
        "Disease",
        "Source",
        "SourceId",
        "SourceDisplay"
      ],
      "format_fields": [
        "REPCN"
      ]
    },
    {
      "path": "calls/democase_snv_ranked_clinical.vcf.gz",
      "sha256": "b6478c0fc9f1a8b20e8529f78e7a09b181cb2fe78074a8a2ef833cb351805018",
      "variant_class": "snv_indel",
      "selection": "clinical",
      "samples": [
        "PROBAND",
        "MOTHER",
        "FATHER"
      ],
      "callers": [],
      "normalised": true,
      "info_fields": [
        "CSQ",
        "RankScore",
        "RankScoreMinMax",
        "RankResult",
        "GeneticModels",
        "FOUND_IN",
        "GNOMADAF",
        "GNOMADAF_grpmax",
        "most_severe_pli"
      ],
      "format_fields": [
        "AD",
        "DP",
        "GQ"
      ]
    },
    {
      "path": "calls/democase_snv_ranked_research.vcf.gz",
      "sha256": "834b0e4492f69ef23923d8bb4055798a2ce089644aee63668adee909800f002d",
      "variant_class": "snv_indel",
      "selection": "research",
      "samples": [
        "PROBAND",
        "MOTHER",
        "FATHER"
      ],
      "callers": [
        "deepvariant"
      ],
      "normalised": true,
      "info_fields": [
        "CSQ",
        "RankScore",
        "RankScoreMinMax",
        "RankResult",
        "GeneticModels",
        "FOUND_IN",
        "GNOMADAF",
        "GNOMADAF_grpmax",
        "most_severe_pli"
      ],
      "format_fields": [
        "AD",
        "DP",
        "GQ"
      ]
    },
    {
      "path": "calls/democase_sv_ranked_clinical.vcf.gz",
      "sha256": "5b0ea756665c6e54b0c8959cb6556764794539785b302b08896c0f6baa8467ad",
      "variant_class": "sv_cnv",
      "selection": "clinical",
      "samples": [
        "PROBAND",
        "MOTHER",
        "FATHER"
      ],
      "callers": [],
      "normalised": true,
      "info_fields": [
        "END",
        "SVTYPE",
        "SVLEN",
        "CSQ",
        "RankScore",
        "RankScoreMinMax",
        "RankResult",
        "GeneticModels",
        "most_severe_pli",
        "svdb_origin"
      ],
      "format_fields": [
        "CN"
      ]
    },
    {
      "path": "calls/democase_sv_ranked_research.vcf.gz",
      "sha256": "a04cf9cecfca802dfcb80e085520e358f8a32ea5839d55ebe43b3d7f61c9d4c3",
      "variant_class": "sv_cnv",
      "selection": "research",
      "samples": [
        "PROBAND",
        "MOTHER",
        "FATHER"
      ],
      "callers": [
        "cnvnator",
        "manta",
        "tiddit"
      ],
      "normalised": true,
      "info_fields": [
        "END",
        "SVTYPE",
        "SVLEN",
        "CSQ",
        "RankScore",
        "RankScoreMinMax",
        "RankResult",
        "GeneticModels",
        "most_severe_pli",
        "svdb_origin"
      ],
      "format_fields": [
        "CN"
      ]
    }
  ],
  "producer": {
    "skill": "wgs-input-checker",
    "version": "0.1.1"
  }
}
"""})
