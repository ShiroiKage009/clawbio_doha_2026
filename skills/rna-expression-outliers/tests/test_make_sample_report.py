"""Tests of docs/sample-report: the demo output and its printable report that every release ships.

Rule of the user (7 December 2026; PLAN.md 11.3 gate 2, item 10): a sample report of this version
is committed with the skill's documentation, rendered to PDF, with a test that fails while the
current version has none or while it no longer matches a fresh run. These tests are that check.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest

from clawbio.common.report import skill_version

SKILL_DIR = Path(__file__).resolve().parents[1]
DOCS = SKILL_DIR / "docs" / "sample-report"
VERSION = skill_version(SKILL_DIR / "rna_expression_outliers.py")
needs_reportlab = pytest.mark.skipif(importlib.util.find_spec("reportlab") is None,
                                     reason="needs reportlab (uv sync --extra rna-expression-outliers)")


def _load():
    spec = importlib.util.spec_from_file_location("reo_make_sample_report", DOCS / "make_sample_report.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules["reo_make_sample_report"] = module
    spec.loader.exec_module(module)
    return module


def _committed(msr) -> dict[str, str]:
    folder = DOCS / msr.OUTPUT_FOLDER
    return {p.relative_to(folder).as_posix(): p.read_text(encoding="utf-8")
            for p in sorted(folder.rglob("*")) if p.is_file()}


def test_the_current_version_has_a_sample_report():
    pdf = DOCS / f"sample-report-v{VERSION}.pdf"
    assert pdf.is_file(), f"no sample report for {VERSION}: run make_sample_report.py (SKILL.md, Maintenance)"
    assert pdf.read_bytes()[:5] == b"%PDF-"


def test_the_committed_demo_output_matches_a_fresh_run(tmp_path):
    msr = _load()
    fresh = msr.run_demo(tmp_path / "work")
    committed = _committed(msr)
    assert sorted(fresh) == sorted(committed)
    changed = [name for name in fresh if fresh[name] != committed[name]]
    assert changed == [], f"sample demo output out of date ({changed}): rerun make_sample_report.py"


def test_the_committed_demo_output_is_of_the_current_version_and_from_the_demo():
    msr = _load()
    result = json.loads((DOCS / msr.OUTPUT_FOLDER / "result.json").read_text(encoding="utf-8"))
    assert (result["skill"], result["version"]) == ("rna-expression-outliers", VERSION)
    assert result["summary"]["mode"] == "demo"
    assert result["datasets"] == [{"namespace": "clawbio", "name": "skills/rna-expression-outliers/demo", "version": VERSION}]


def test_the_committed_demo_output_carries_no_path_or_timestamp_of_the_run():
    msr = _load()
    texts = _committed(msr)
    assert {"outliers.tsv", "report.md", "result.json"} <= set(texts)
    assert not any(name.startswith("reproducibility/") or name.endswith(".log") for name in texts)
    for name, text in texts.items():
        assert "/tmp" not in text and str(Path.home()) not in text, name
    assert json.loads(texts["result.json"])["completed_at"] == "<TIMESTAMP>"


def test_gene_rows_take_the_call_from_is_outlier_and_list_one_role_by_padj():
    """The report must show the skill's own call (outliers.tsv is_outlier), never re-derive it."""
    msr = _load()
    header = "case_id\tsample_id\tsample_role\tgene_id\tgene_symbol\tis_outlier\tpadj_cutoff\teffect_cutoff\teffect_size\tp_value\tpadj\traw_counts\tnorm_counts"
    lines = ["#contract=outliers/0.9", header,
             "C\tP\tproband\t\tGENE_B\tfalse\t0.05\t\t0.1\t0.5\t0.01\t10\t11.5",
             "C\tP\tproband\tENSG1\tGENE_A\ttrue\t0.05\t\t-5.0\t1e-07\t0.002\t3\t2.5",
             "C\tR\trelative\t\tGENE_A\tfalse\t0.05\t\t0.2\t0.4\t1.0\t30\t29.0"]
    rows = msr.gene_rows("\n".join(lines) + "\n", "proband")
    assert [r[0] for r in rows] == ["GENE_A", "GENE_B"]
    assert rows[0][2] == "yes" and rows[1][2] == "no"
    assert rows[0][1] == "ENSG1"
    assert msr.gene_rows("\n".join(lines) + "\n", "relative")[0][:3] == ["GENE_A", "", "no"]


@needs_reportlab
def test_the_report_renders_identically_twice(tmp_path):
    msr = _load()
    a, b = tmp_path / "a.pdf", tmp_path / "b.pdf"
    msr.render(DOCS / msr.OUTPUT_FOLDER, a)
    msr.render(DOCS / msr.OUTPUT_FOLDER, b)
    assert a.read_bytes() == b.read_bytes()
    assert a.read_bytes()[:5] == b"%PDF-"


@needs_reportlab
def test_the_committed_report_is_the_rendering_of_the_committed_output(tmp_path):
    import reportlab

    msr = _load()
    assert reportlab.Version == msr.REPORTLAB_VERSION, (
        f"the committed PDF was rendered with reportlab {msr.REPORTLAB_VERSION}; installed {reportlab.Version}: "
        "regenerate it (SKILL.md, Maintenance) and update REPORTLAB_VERSION")
    out = tmp_path / "r.pdf"
    msr.render(DOCS / msr.OUTPUT_FOLDER, out)
    assert out.read_bytes() == (DOCS / f"sample-report-v{VERSION}.pdf").read_bytes()


@needs_reportlab
def test_main_writes_only_under_output(tmp_path, monkeypatch):
    msr = _load()
    monkeypatch.chdir(tmp_path)
    out = tmp_path / "out"
    assert msr.main(["--output", str(out)]) == 0
    assert sorted(p.name for p in out.iterdir()) == sorted([msr.OUTPUT_FOLDER, f"sample-report-v{VERSION}.pdf"])
    assert sorted(p.name for p in tmp_path.iterdir()) == ["out"]
    assert sorted(p.name for p in (out / msr.OUTPUT_FOLDER).iterdir()) == ["outliers.tsv", "report.md", "result.json"]
