"""Tests of docs/sample-report: the demo output and its printable report that every release ships.

Rule of the user (7 December 2026; PLAN.md 11.3 gate 2 item 10): a sample report of this version is
committed with the skill's documentation, rendered to PDF, with a test that fails while the current
version has none or while it no longer matches a fresh run.
"""

from __future__ import annotations

import csv
import importlib.util
import json
import re
import sys
from pathlib import Path

import pytest

from clawbio.common.report import skill_version

SKILL_DIR = Path(__file__).resolve().parents[1]
DOCS = SKILL_DIR / "docs" / "sample-report"
VERSION = skill_version(SKILL_DIR / "exomiser_prioritizer.py")
PDF = DOCS / f"sample-report-v{VERSION}.pdf"
DISCLAIMER = ("ClawBio is a research and educational tool. It is not a medical device and does not provide "
              "clinical diagnoses. Consult a healthcare professional before making any medical decisions.")
needs_reportlab = pytest.mark.skipif(importlib.util.find_spec("reportlab") is None,
                                     reason="needs reportlab (uv sync --extra exomiser-prioritizer)")


def _load():
    name = "exo_make_sample_report"
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, DOCS / "make_sample_report.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def _rows(path: Path) -> list[dict]:
    lines = [l for l in path.read_text(encoding="utf-8").splitlines() if not l.startswith("#contract")]
    return list(csv.DictReader(lines, delimiter="\t"))


# ------------------------------------------------------------ the committed files


def test_the_current_version_has_a_sample_report():
    assert PDF.is_file(), f"no sample report for {VERSION}: run make_sample_report.py (SKILL.md, Maintenance)"
    assert PDF.read_bytes()[:5] == b"%PDF-"


def test_the_committed_demo_output_matches_a_fresh_run(tmp_path):
    msr = _load()
    fresh = msr.demo_outputs(tmp_path)
    committed = msr.read_committed(DOCS / msr.OUTPUT_DIR)
    assert sorted(fresh) == sorted(committed), "demo output files changed: rerun make_sample_report.py"
    changed = [n for n in sorted(fresh) if fresh[n] != committed[n]]
    assert changed == [], f"demo output out of date ({changed}): rerun make_sample_report.py"


def test_the_committed_demo_output_is_of_the_current_version():
    msr = _load()
    result = json.loads((DOCS / msr.OUTPUT_DIR / "result.json").read_text(encoding="utf-8"))
    assert (result["skill"], result["version"]) == ("exomiser-prioritizer", VERSION)
    assert result["summary"]["mode"] == "demo"


def test_the_committed_demo_output_holds_no_timestamp_and_no_path():
    """Masked as the demo snapshot masks it (clawbio.common.demo_runner.mask)."""
    msr = _load()
    stamp = re.compile(r"\d{4}-\d{2}-\d{2}[T ]\d{2}:\d{2}")
    for path in sorted((DOCS / msr.OUTPUT_DIR).iterdir()):
        text = path.read_text(encoding="utf-8")
        assert not stamp.search(text), path.name
        assert str(Path.home()) not in text and "/tmp" not in text, path.name
    assert not (DOCS / msr.OUTPUT_DIR / "reproducibility").exists()


def test_the_sample_report_reads_only_the_bundled_synthetic_demo():
    msr = _load()
    assert msr.DEMO_ARGS == ["--demo"]
    result = json.loads((DOCS / msr.OUTPUT_DIR / "result.json").read_text(encoding="utf-8"))
    assert [d["name"] for d in result["datasets"]] == ["skills/exomiser-prioritizer/demo/exomiser_output"]
    assert all(r["gene_symbol"].startswith("FAKE") for r in _rows(DOCS / msr.OUTPUT_DIR / "base_scores.tsv"))


# --------------------------------------------------------- what the report shows


def test_the_report_content_holds_every_row_of_both_tables():
    msr = _load()
    out = DOCS / msr.OUTPUT_DIR
    content = msr.report_content(out)
    base = _rows(out / "base_scores.tsv")
    cand = _rows(out / "candidates.tsv")
    assert len(content["ranking"]) - 1 == len(base) == 9
    assert len(content["diseases_variants"]) - 1 == len(base)
    assert len(content["candidates"]) - 1 == len(cand) == 10
    assert [r[0] for r in content["ranking"][1:]] == [r["rank"] for r in base]
    assert [r[1] for r in content["ranking"][1:]] == [r["gene_symbol"] for r in base]


def test_the_report_content_keeps_the_unrounded_scores_of_base_scores():
    """FAKE-CLONE.4: genes.tsv and report.md print 0.0000, base_scores.tsv holds 1.3e-07 (SKILL.md Gotchas)."""
    msr = _load()
    content = msr.report_content(DOCS / msr.OUTPUT_DIR)
    header = content["ranking"][0]
    row = next(r for r in content["ranking"][1:] if r[1] == "FAKE-CLONE.4")
    assert row[header.index("Combined")] == "1.3e-07"


def test_the_report_content_has_the_settings_the_rs_id_line_and_the_disclaimer():
    msr = _load()
    out = DOCS / msr.OUTPUT_DIR
    content = msr.report_content(out)
    rs_line = next(l for l in (out / "report.md").read_text(encoding="utf-8").splitlines() if l.startswith("- RS_ID:"))
    assert content["rs_id_line"] == rs_line.removeprefix("- ")
    assert content["disclaimer"] == DISCLAIMER
    settings = dict((r[0], r[1]) for r in content["settings"][1:])
    assert settings["Exomiser version"] == "15.1.0"
    assert settings["hiPHIVE sources"] == "human, mouse, fish, ppi (default)"
    assert settings["Shortlist"] == "first 10 genes by best rank, ties kept"
    assert settings["Analysis mode"] == "PASS_ONLY"
    releases = {r[0]: r for r in content["releases"][1:]}
    assert releases["phenotype"][1:3] == ["2512", "2025-11-06"]
    assert releases["ClinVar"][1:3] == ["2512", "2025-12-04"]


# ---------------------------------------------------------------------- the PDF


@needs_reportlab
def test_the_report_renders_identically_twice(tmp_path):
    msr = _load()
    a, b = tmp_path / "a.pdf", tmp_path / "b.pdf"
    msr.render(DOCS / msr.OUTPUT_DIR, a)
    msr.render(DOCS / msr.OUTPUT_DIR, b)
    assert a.read_bytes() == b.read_bytes()
    assert a.read_bytes()[:5] == b"%PDF-"


@needs_reportlab
def test_the_committed_report_is_the_rendering_of_the_committed_demo_output(tmp_path):
    import reportlab

    msr = _load()
    if reportlab.Version != msr.REPORTLAB_VERSION:
        pytest.skip(f"the committed PDF was rendered with reportlab {msr.REPORTLAB_VERSION}")
    out = tmp_path / "r.pdf"
    msr.render(DOCS / msr.OUTPUT_DIR, out)
    assert out.read_bytes() == PDF.read_bytes()


@needs_reportlab
def test_main_writes_only_under_output(tmp_path, monkeypatch):
    msr = _load()
    monkeypatch.chdir(tmp_path)
    out = tmp_path / "out"
    assert msr.main(["--output", str(out)]) == 0
    assert sorted(p.name for p in out.iterdir()) == sorted([msr.OUTPUT_DIR, PDF.name])
    assert sorted(p.name for p in (out / msr.OUTPUT_DIR).iterdir()) == sorted(p.name for p in (DOCS / msr.OUTPUT_DIR).iterdir())
    assert sorted(p.name for p in tmp_path.iterdir()) == ["out"]
