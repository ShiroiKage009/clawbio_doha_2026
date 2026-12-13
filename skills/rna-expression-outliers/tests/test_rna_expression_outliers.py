"""End-to-end tests of rna_expression_outliers.py: demo, the gate, the fit plumbing and the outputs."""

from __future__ import annotations

import json
import os
import shutil
import stat
import subprocess
import sys
from pathlib import Path

import pytest

from reo_test_helpers import DEMO, SCHEMA_DIR, SKILL_DIR, cohort, write_matrix, write_metadata

SCRIPT = SKILL_DIR / "rna_expression_outliers.py"


def _run(skill, args: list[str]) -> int:
    return skill.main([str(a) for a in args])


def _outputs(out: Path) -> tuple[list[dict], dict, str]:
    result = json.loads((out / "result.json").read_text(encoding="utf-8"))
    report = (out / "report.md").read_text(encoding="utf-8")
    return result, report


# ------------------------------------------------------------------ demo


@pytest.fixture(scope="module")
def demo_out(skill, tmp_path_factory):
    out = tmp_path_factory.mktemp("demo")
    assert _run(skill, ["--demo", "--output", out]) == 0
    return out


def test_demo_writes_a_valid_outliers_table(demo_out, cio):
    schema = cio.load_schema("outliers", SCHEMA_DIR)
    path = demo_out / "outliers.tsv"
    assert path.read_text(encoding="utf-8").startswith("#contract=outliers/0.9\n")
    assert cio.validate_file(path, schema) == []
    rows = cio.read_tsv(path, schema)
    assert rows, "the demo proband has tested genes"
    assert {r["sample_id"] for r in rows} == {"SYN01", "SYN02"}
    assert {r["outlier_type"] for r in rows} == {"expression"}
    called = [r for r in rows if r["is_outlier"]]
    assert [r["gene_symbol"] for r in called if r["sample_id"] == "SYN01"] == ["FAKE007"]


def test_demo_result_records_the_cohort_gate_and_what_is_not_assessable(demo_out):
    result, report = _outputs(demo_out)
    data = result["data"]
    assert data["status"] == "assessable"
    assert data["cohort"]["n_samples"] == 12 and data["cohort"]["minimum"] == 10 and data["cohort"]["recommended"] == 50
    assert data["gene_id_type"] == "symbol"
    assert data["kinds"]["splicing"]["status"] == "not_assessable"
    assert data["kinds"]["allelic"]["status"] == "not_assessable"
    assert data["kinds"]["expression"]["status"] == "tested"
    assert "contig" in data["fields_not_filled"] and "gene_split_reads" in data["fields_not_filled"]
    assert data["genes_not_tested"] == [{"gene": "FAKE999", "reason": "not in the count matrix"},
                                        {"gene": "FAKE120", "reason": "did not pass the expression filter"}]
    assert "not assessable" in report.lower() and "splicing" in report.lower()
    assert "not a medical device" in report
    assert "CC BY-NC 4.0" in report or "CC BY NC 4.0" in report
    assert "fewer than 50" in report


def test_demo_keeps_absolute_input_paths_out_of_shared_outputs(demo_out):
    for name in ("report.md", "result.json", "outliers.tsv"):
        text = (demo_out / name).read_text(encoding="utf-8")
        assert str(SKILL_DIR) not in text and str(demo_out) not in text


def test_demo_reproducibility_bundle_checks_out(demo_out):
    repro = demo_out / "reproducibility"
    for name in ("commands.sh", "environment.yml", "checksums.sha256"):
        assert (repro / name).is_file()
    check = subprocess.run(["sha256sum", "-c", "reproducibility/checksums.sha256"], cwd=demo_out, capture_output=True, text=True)
    assert check.returncode == 0, check.stdout + check.stderr
    assert "--demo" in (repro / "commands.sh").read_text(encoding="utf-8")


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    from inline_snapshot import snapshot

    from clawbio.common import demo_runner

    assert demo_runner.demo_outputs("rna-expression-outliers", tmp_path) == snapshot({'outliers.tsv': """\
#contract=outliers/0.9
case_id	sample_id	sample_role	gene_mapped	gene_id	gene_symbol	ensembl_gene_id	other_gene_names	outlier_type	is_outlier	padj_used	padj_cutoff	effect_cutoff	genome_build	contig	start	end	strand	variant_key	effect_size	effect_metric	p_value	padj	p_value_gene	padj_gene	junction_counts	junction_total_counts	gene_split_reads	raw_counts	norm_counts	ref_count	alt_count	tool	tool_version
REODEMO	SYN01	proband	false		FAKE007			expression	true	padj	0.05		GRCh38						-4.79	zScore	1.6924625121091415e-06	0.0010796280300890287						16	15.11			OUTRIDER	synthetic demo table in the OUTRIDER 1.26.3 layout
REODEMO	SYN01	proband	false		FAKE012			expression	false	padj	0.05		GRCh38						0.13	zScore	0.8938663402765932	1.0						280	264.39			OUTRIDER	synthetic demo table in the OUTRIDER 1.26.3 layout
REODEMO	SYN02	relative	false		FAKE007			expression	false	padj	0.05		GRCh38						0.55	zScore	0.5854265200272631	1.0						144	202.24			OUTRIDER	synthetic demo table in the OUTRIDER 1.26.3 layout
REODEMO	SYN02	relative	false		FAKE012			expression	false	padj	0.05		GRCh38						1.07	zScore	0.28558399612576213	1.0						270	379.2			OUTRIDER	synthetic demo table in the OUTRIDER 1.26.3 layout
""", 'report.md': """\
# RNA expression outliers (OUTRIDER)

- Mode: demo (bundled synthetic matrix and a synthetic results table; no OUTRIDER fit)
- Count matrix: counts.tsv (120 genes, 12 samples, gene identifiers: symbol)
- Metadata: metadata.tsv
- Proband: SYN01; relatives: SYN02
- Genome build: GRCh38

## Cohort

- 12 samples in the cohort; DROP's minimum is 10 and its recommendation 50.
- Warning: 12 samples, fewer than 50: DROP recommends at least 50, and power to call outliers is lower in a smaller cohort.

## Fit

- No fit: the demo reads a synthetic demo table in the OUTRIDER 1.26.3 layout made by demo/make_demo.py (leave-one-out z-scores), so its numbers are not OUTRIDER's.
- Genes tested: 119 of 120.
- Filter: OUTRIDER's minimum-count filter (no read in any sample, or fewer than one read per 100 samples). DROP's FPKM filter did not run: it needs gene lengths, so give --gtf with the annotation the counts were made with.
- Calls: padj (Benjamini-Yekutieli, transcriptome-wide, per sample) at most 0.05; no z-score cut-off (DROP's default 0).
- OUTRIDER is provided under the CC BY-NC 4.0 licence, for academic and non-commercial use (LICENSE file in the OUTRIDER 1.26.3 container, read 2026-12-06).

## Proband

- 2 gene rows written for SYN01 (genes of --genes only); 1 called.

| Gene | Ensembl | zScore | padj | raw | normalised |
|---|---|---|---|---|---|
| FAKE007 |  | -4.79 | 0.00108 | 16 | 15.1 |

## Genes of the list with no row

- FAKE999: not in the count matrix
- FAKE120: did not pass the expression filter

## Not assessable from this input

- **splicing**: not assessable: a gene count matrix holds no split-read or junction counts; FRASER needs junction counts from the RNA alignments. No row is written; this is never evidence that the proband has no splicing outlier.
- **allelic**: not assessable: a gene count matrix holds no allele-specific counts; mono-allelic expression needs read counts at heterozygous DNA variants. No row is written; this is never evidence that the proband has no allelic outlier.

## Contract

- outliers.tsv follows outliers/0.9; expression rows only.
- Columns this input cannot fill (always empty): other_gene_names, contig, start, end, strand, variant_key, p_value_gene, padj_gene, junction_counts, junction_total_counts, gene_split_reads, ref_count, alt_count.
- gene_id is the Ensembl identifier without version; a symbol matrix gives gene_mapped false.

## Warnings

- 12 samples, fewer than 50: DROP recommends at least 50, and power to call outliers is lower in a smaller cohort

---

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "rna-expression-outliers",
  "version": "0.1.0",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "sha256:4f0c20f148cb82e11322ac4ea6f2b11a4b32fb6112cb2953874d201893debf56",
  "datasets": [
    {
      "namespace": "clawbio",
      "name": "skills/rna-expression-outliers/demo",
      "version": "0.1.0"
    }
  ],
  "summary": {
    "mode": "demo",
    "status": "assessable",
    "n_samples": 12,
    "n_rows": 4,
    "n_called_proband": 1,
    "called_proband": [
      "FAKE007"
    ],
    "contract": "outliers/0.9",
    "warnings": [
      "12 samples, fewer than 50: DROP recommends at least 50, and power to call outliers is lower in a smaller cohort"
    ]
  },
  "data": {
    "status": "assessable",
    "cohort": {
      "status": "assessable",
      "n_samples": 12,
      "minimum": 10,
      "recommended": 50,
      "warning": "12 samples, fewer than 50: DROP recommends at least 50, and power to call outliers is lower in a smaller cohort",
      "reason": null
    },
    "gene_id_type": "symbol",
    "matrix_layout": "table",
    "n_genes_input": 120,
    "proband": "SYN01",
    "relatives": [
      "SYN02"
    ],
    "case_id": "REODEMO",
    "genome_build": "GRCh38",
    "kinds": {
      "expression": {
        "status": "tested",
        "reason": null
      },
      "splicing": {
        "status": "not_assessable",
        "reason": "a gene count matrix holds no split-read or junction counts; FRASER needs junction counts from the RNA alignments"
      },
      "allelic": {
        "status": "not_assessable",
        "reason": "a gene count matrix holds no allele-specific counts; mono-allelic expression needs read counts at heterozygous DNA variants"
      }
    },
    "fit": {
      "outrider_version": "synthetic demo table in the OUTRIDER 1.26.3 layout",
      "filter": "min_counts",
      "q": null,
      "n_genes_passed_filter": 119,
      "n_genes_input": 120,
      "genes_missing_from_gtf": 0,
      "n_samples": 12
    },
    "cut": {
      "padj_cutoff": 0.05,
      "effect_cutoff": null,
      "effect_metric": "zScore"
    },
    "genes_requested": 4,
    "genes_not_tested": [
      {
        "gene": "FAKE999",
        "reason": "not in the count matrix"
      },
      {
        "gene": "FAKE120",
        "reason": "did not pass the expression filter"
      }
    ],
    "skipped": {},
    "fields_not_filled": [
      "other_gene_names",
      "contig",
      "start",
      "end",
      "strand",
      "variant_key",
      "p_value_gene",
      "padj_gene",
      "junction_counts",
      "junction_total_counts",
      "gene_split_reads",
      "ref_count",
      "alt_count"
    ],
    "contract": "outliers/0.9",
    "metadata": {
      "batch": {
        "n_distinct": 2,
        "values": [
          "B1",
          "B2"
        ]
      },
      "sex": {
        "n_distinct": 2,
        "values": [
          "F",
          "M"
        ]
      }
    },
    "matrix_sha256": "bb6d2e81502914dfa550db0397c56ab26bf15334cffc60238e9f52830ac82267",
    "warnings": [
      "12 samples, fewer than 50: DROP recommends at least 50, and power to call outliers is lower in a smaller cohort"
    ],
    "settings": {
      "tool": "OUTRIDER",
      "outrider_version": "1.26.3",
      "image": "community.wave.seqera.io/library/bioconductor-genomicalignments_bioconductor-genomicfeatures_bioconductor-outrider_bioconductor-summarizedexperiment_pruned:a73c412fd56d7e1c",
      "engine": "docker",
      "implementation": "autoencoder",
      "q_method": "oht",
      "padj_cutoff": 0.05,
      "z_score_cutoff": 0,
      "effect_metric": "zScore",
      "fpkm_cutoff": 1,
      "fpkm_percentile": 0.95,
      "filter_without_gtf": "min_counts",
      "random_seed": 42,
      "round_digits": 2,
      "min_cohort": 10,
      "recommended_cohort": 50,
      "threads": 4,
      "fit_timeout_seconds": 86400,
      "genome_builds": [
        "GRCh38",
        "GRCh37"
      ],
      "single_value_columns": [
        "annotation",
        "gene_annotation",
        "strandedness",
        "strand",
        "count_mode"
      ],
      "demo": {
        "case_id": "REODEMO",
        "proband": "SYN01",
        "relatives": {
          "SYN02": "relative"
        },
        "genome_build": "GRCh38",
        "tool_version": "synthetic demo table in the OUTRIDER 1.26.3 layout"
      }
    },
    "inputs": {
      "counts": "counts.tsv",
      "metadata": "metadata.tsv",
      "genes": "genes.txt",
      "gtf": null
    }
  }
}\
"""})


def test_demo_files_are_what_the_generator_writes(tmp_path):
    """demo/make_demo.py regenerates every demo file byte for byte."""
    import shutil

    copy = tmp_path / "demo"
    shutil.copytree(DEMO, copy)
    names = ("counts.tsv", "metadata.tsv", "genes.txt", "outrider_results_all.tsv")
    for name in names:
        (copy / name).unlink()
    subprocess.run([sys.executable, str(copy / "make_demo.py")], check=True, capture_output=True)
    for name in names:
        assert (copy / name).read_bytes() == (DEMO / name).read_bytes(), name


# ------------------------------------------------------------------ inputs and the gate


def _inputs(tmp_path: Path, n: int, genes: int = 4) -> tuple[Path, Path, list[str]]:
    gene_ids, samples, values = cohort(n, genes=genes)
    counts = write_matrix(tmp_path / "counts.tsv.gz", gene_ids, samples, values)
    meta = write_metadata(tmp_path / "meta.tsv", list(reversed(samples)), {"sex": ["F"] * n})
    return counts, meta, samples


def _fake_rscript(folder: Path, log: Path) -> Path:
    """A stand-in for Rscript: the fit step writes fit_info.tsv and a placeholder .Rds; the export
    step writes a results table for the samples it is asked to keep, calling gene 1 in the first."""
    folder.mkdir(parents=True, exist_ok=True)
    body = f'''#!{sys.executable}
import csv, gzip, sys
from pathlib import Path
args = sys.argv[1:]
open({str(log)!r}, "a").write(" ".join(args) + "\\n")
if args[0].endswith("reo_fit_outrider.R"):
    kv = dict(a.split("=", 1) for a in args[1:])
    out = Path(kv["out"])
    with open(kv["counts"]) as h:
        rows = list(csv.reader(h, delimiter="\\t"))
    (out / "fit_genes.txt").write_text("\\n".join(r[0] for r in rows[1:]) + "\\n")
    (out / "fit_samples.txt").write_text("\\n".join(rows[0][1:]) + "\\n")
    (out / "outrider_results_all.Rds").write_text("placeholder")
    (out / "fit_info.tsv").write_text("key\\tvalue\\noutrider_version\\t1.26.3\\nr_version\\t4.4.3\\nn_genes_input\\t%d\\nn_genes_passed_filter\\t%d\\nfilter\\tmin_counts\\nq\\t2\\ngenes_missing_from_gtf\\t0\\n" % (len(rows) - 1, len(rows) - 1))
else:
    rds, tsv = Path(args[1]), Path(args[2])
    keep = args[3].split(",")
    genes = rds.with_name("fit_genes.txt").read_text().split()
    cols = ["geneID", "sampleID", "pValue", "padjust", "zScore", "l2fc", "rawcounts", "meanRawcounts", "normcounts", "meanCorrected", "theta", "aberrant", "AberrantBySample", "AberrantByGene", "padj_rank", "foldChange"]
    lines = ["\\t".join(cols)]
    for s in sorted(keep):
        for i, g in enumerate(genes):
            padj = 0.001 if (i == 0 and s == sorted(keep)[0]) else 0.7
            lines.append("\\t".join(map(str, [g, s, padj / 10, padj, -5 if padj < 0.05 else 0.1, -2, 3, 40.0, 3.1, 40.0, 30.0, "FALSE", 0, 0, 1, 0.25])))
    tsv.write_text("\\n".join(lines) + "\\n")
'''
    path = folder / "Rscript"
    path.write_text(body, encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return path


def test_fit_plumbing_with_a_stand_in_rscript(skill, cio, tmp_path, monkeypatch):
    counts, meta, samples = _inputs(tmp_path, 12)
    log = tmp_path / "rscript.log"
    _fake_rscript(tmp_path / "bin", log)
    monkeypatch.setenv("PATH", f"{tmp_path / 'bin'}{os.pathsep}{os.environ['PATH']}")
    out = tmp_path / "out"
    code = _run(skill, ["--input", counts, "--metadata", meta, "--proband", "S01", "--relatives", "S02", "--case-id", "C9",
                        "--genome-build", "GRCh38", "--engine", "rscript", "--output", out])
    assert code == 0
    calls = log.read_text(encoding="utf-8").splitlines()
    assert len(calls) == 2 and "reo_fit_outrider.R" in calls[0] and "reo_export_outrider.R" in calls[1]
    assert calls[1].split()[-1] == "S01,S02", "only the case's samples are exported"
    assert "seed=42" in calls[0] and "implementation=autoencoder" in calls[0] and "padj_cutoff=0.05" in calls[0]
    schema = cio.load_schema("outliers", SCHEMA_DIR)
    rows = cio.read_tsv(out / "outliers.tsv", schema)
    assert len(rows) == 8 and {r["case_id"] for r in rows} == {"C9"}
    assert [(r["sample_id"], r["gene_id"]) for r in rows if r["is_outlier"]] == [("S01", "ENSG90000000001")]
    assert {r["tool_version"] for r in rows} == {"1.26.3"}
    result, report = _outputs(out)
    assert result["data"]["fit"]["filter"] == "min_counts" and result["data"]["fit"]["q"] == 2
    assert "FPKM" in report, "the report says the FPKM filter did not run"


def test_fit_input_does_not_depend_on_matrix_order(skill, tmp_path, monkeypatch):
    gene_ids, samples, values = cohort(12, genes=4)
    order = [3, 1, 0, 2]
    a = write_matrix(tmp_path / "a.tsv", gene_ids, samples, values)
    b = write_matrix(tmp_path / "b.tsv", [gene_ids[i] for i in order], samples[::-1], [values[i][::-1] for i in order])
    meta = write_metadata(tmp_path / "m.tsv", samples)
    _fake_rscript(tmp_path / "bin", tmp_path / "log")
    monkeypatch.setenv("PATH", f"{tmp_path / 'bin'}{os.pathsep}{os.environ['PATH']}")
    seen = []
    for name, counts in (("oa", a), ("ob", b)):
        work = tmp_path / f"work_{name}"
        assert _run(skill, ["--input", counts, "--metadata", meta, "--proband", "S03", "--genome-build", "GRCh38", "--engine", "rscript",
                            "--work-dir", work, "--output", tmp_path / name]) == 0
        seen.append(((work / "fit_genes.txt").read_text(), (work / "fit_samples.txt").read_text(),
                     (tmp_path / name / "outliers.tsv").read_text()))
    assert seen[0] == seen[1]


def test_a_cohort_below_the_minimum_is_not_assessable_and_never_fitted(skill, cio, tmp_path, monkeypatch):
    counts, meta, _ = _inputs(tmp_path, 9)
    log = tmp_path / "rscript.log"
    _fake_rscript(tmp_path / "bin", log)
    monkeypatch.setenv("PATH", f"{tmp_path / 'bin'}{os.pathsep}{os.environ['PATH']}")
    out = tmp_path / "out"
    assert _run(skill, ["--input", counts, "--metadata", meta, "--proband", "S01", "--genome-build", "GRCh38", "--engine", "rscript", "--output", out]) == 0
    assert not log.exists()
    schema = cio.load_schema("outliers", SCHEMA_DIR)
    assert cio.validate_file(out / "outliers.tsv", schema) == []
    assert cio.read_tsv(out / "outliers.tsv", schema) == []
    result, report = _outputs(out)
    assert result["data"]["status"] == "not_assessable"
    assert result["data"]["kinds"]["expression"]["status"] == "not_assessable"
    assert "9" in report and "10" in report


def test_check_validates_without_fitting(skill, tmp_path, capsys):
    counts, meta, _ = _inputs(tmp_path, 12)
    out = tmp_path / "out"
    assert _run(skill, ["--input", counts, "--metadata", meta, "--proband", "S01", "--genome-build", "GRCh38", "--check", "--output", out]) == 0
    plan = json.loads(capsys.readouterr().out)
    assert plan["cohort"]["n_samples"] == 12 and plan["status"] == "assessable" and plan["gene_id_type"] == "ensembl_versioned"
    assert not (out / "outliers.tsv").exists()


@pytest.mark.parametrize("args,message", [
    (["--proband", "NOPE"], "NOPE"),
    (["--proband", "S01", "--relatives", "S01"], "proband"),
    (["--proband", "S01", "--genome-build", "hg19"], "genome"),
])
def test_bad_arguments_are_refused(skill, tmp_path, capsys, args, message):
    counts, meta, _ = _inputs(tmp_path, 12)
    base = ["--input", counts, "--metadata", meta, "--check", "--output", tmp_path / "o"]
    if "--genome-build" not in args:
        base += ["--genome-build", "GRCh38"]
    assert _run(skill, base + args) == 2
    assert message in capsys.readouterr().err


def test_mixed_annotation_in_the_metadata_is_warned(skill, defaults, tmp_path):
    gene_ids, samples, values = cohort(12, genes=3)
    counts = write_matrix(tmp_path / "c.tsv", gene_ids, samples, values)
    meta = write_metadata(tmp_path / "m.tsv", samples, {"Strandedness": ["reverse"] * 11 + ["unstranded"], "batch": list(range(12))})
    prepared = skill.prepare(counts, meta, "S01", [], defaults)
    assert len(prepared["warnings"]) == 1 and "Strandedness" in prepared["warnings"][0]
    assert prepared["metadata"]["batch"]["n_distinct"] == 12 and len(prepared["metadata"]["batch"]["values"]) == 10


def test_mismatched_metadata_is_refused(skill, tmp_path, capsys):
    counts, _, samples = _inputs(tmp_path, 12)
    meta = write_metadata(tmp_path / "short.tsv", samples[:11])
    assert _run(skill, ["--input", counts, "--metadata", meta, "--proband", "S01", "--genome-build", "GRCh38", "--check", "--output", tmp_path / "o"]) == 2
    assert "S12" in capsys.readouterr().err


def test_script_runs_from_any_directory(tmp_path):
    out = tmp_path / "o"
    done = subprocess.run([sys.executable, str(SCRIPT), "--demo", "--output", str(out)], cwd=tmp_path, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert sorted(p.name for p in tmp_path.iterdir()) == ["o"]


# ------------------------------------------------------------------ the real fit (needs Docker and the OUTRIDER image)


def _image_present(image: str) -> bool:
    if shutil.which("docker") is None:
        return False
    return subprocess.run(["docker", "image", "inspect", image], capture_output=True).returncode == 0


@pytest.mark.integration
@pytest.mark.slow
def test_real_outrider_fit_on_the_demo_counts(skill, defaults, cio, tmp_path):
    """A real fit of the 12-sample demo matrix in the OUTRIDER 1.26.3 image. Seen on 2026-12-06: the
    planted 10-fold drop of FAKE007 in SYN01 gets a negative z-score and a nominal p below 0.05, but
    padj 1, so it is not called; 12 samples give OUTRIDER little power (see Gotchas). The test pins the
    run, the version and the tested set, not a call."""
    if not _image_present(defaults["image"]):
        pytest.skip("needs Docker and the nf-core/drop 1.0.0 OUTRIDER image")
    out = tmp_path / "out"
    code = _run(skill, ["--input", DEMO / "counts.tsv", "--metadata", DEMO / "metadata.tsv", "--proband", "SYN01", "--genome-build", "GRCh38",
                        "--threads", "2", "--output", out])
    assert code == 0
    rows = cio.read_tsv(out / "outliers.tsv", cio.load_schema("outliers", SCHEMA_DIR))
    assert len(rows) == 119, "FAKE120 has no read and is filtered"
    planted = next(r for r in rows if r["gene_symbol"] == "FAKE007")
    assert planted["effect_size"] < 0 and planted["p_value"] < 0.05
    result = json.loads((out / "result.json").read_text(encoding="utf-8"))
    assert result["data"]["fit"]["outrider_version"] == "1.26.3" and result["data"]["fit"]["filter"] == "min_counts"
