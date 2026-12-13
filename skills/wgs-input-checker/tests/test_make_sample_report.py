"""Tests of docs/sample-report: the demo output and the printable report that every release ships.

Rule of the user (7 December 2026; PLAN.md 11.3, gate 2 item 10): a sample report of this version
is committed with the skill's documentation, rendered to PDF, with a test that fails while the
current version has none or while it no longer matches a fresh run.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest

from clawbio.common.report import DISCLAIMER, skill_version

SKILL_DIR = Path(__file__).resolve().parents[1]
DOCS = SKILL_DIR / "docs" / "sample-report"
VERSION = skill_version(SKILL_DIR / "wgs_input_checker.py")
needs_reportlab = pytest.mark.skipif(importlib.util.find_spec("reportlab") is None,
                                     reason="needs reportlab (uv sync --extra wgs-input-checker)")


def _load():
    name = "wic_make_sample_report"
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, DOCS / "make_sample_report.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def test_the_current_version_has_a_sample_report():
    pdf = DOCS / f"sample-report-v{VERSION}.pdf"
    assert pdf.is_file(), f"no sample report for {VERSION}: run make_sample_report.py (SKILL.md, Maintenance)"
    assert pdf.read_bytes()[:5] == b"%PDF-"


def test_no_sample_report_of_another_version_is_left_beside_it():
    assert sorted(p.name for p in DOCS.glob("sample-report-v*.pdf")) == [f"sample-report-v{VERSION}.pdf"]


def test_the_committed_demo_output_matches_a_fresh_run(tmp_path, monkeypatch):
    msr = _load()
    monkeypatch.chdir(tmp_path)
    fresh = msr.demo_outputs(tmp_path / "run")
    committed = msr.read_outputs(msr.COMMITTED)
    assert sorted(fresh) == sorted(committed)
    changed = [n for n in sorted(fresh) if fresh[n] != committed[n]]
    assert changed == [], f"committed demo output out of date ({changed}): rerun make_sample_report.py"


def test_the_committed_demo_output_is_of_the_current_version_and_from_the_demo():
    msr = _load()
    result = json.loads((msr.COMMITTED / "result.json").read_text())
    assert result["skill"] == "wgs-input-checker"
    assert result["version"] == VERSION
    assert result["data"]["mode"] == "demo"
    for name in ("qc.json", "variant_calls.json"):
        assert json.loads((msr.COMMITTED / name).read_text())["producer"] == {"skill": "wgs-input-checker", "version": VERSION}


def test_the_committed_demo_output_is_masked_and_holds_no_local_path():
    msr = _load()
    texts = msr.read_outputs(msr.COMMITTED)
    assert "result.json" in texts and "report.md" in texts
    assert "<TIMESTAMP>" in texts["result.json"]
    for name, text in texts.items():
        assert str(SKILL_DIR.parents[1]) not in text, name
        assert str(Path.home()) not in text, name
    assert not (msr.COMMITTED / "reproducibility").exists()


def test_the_demo_report_carries_the_disclaimer_the_pdf_prints():
    msr = _load()
    assert DISCLAIMER in " ".join((msr.COMMITTED / "report.md").read_text().split())


def test_not_assessable_collects_every_not_assessed_row_and_nothing_else():
    msr = _load()
    input_checks = [{"check": "genome build", "subject": "all files", "status": "not_assessed", "detail": "no header"},
                    {"check": "samples", "subject": "a.vcf", "status": "pass", "detail": ""}]
    qc = {"checks": [{"check": "contamination", "sample_ids": ["MOTHER"], "status": "not_assessed", "detail": "no table"},
                     {"check": "sex", "sample_ids": ["MOTHER"], "status": "fail", "detail": "predicted male"}]}
    must_review = [{"sample_id": "KID", "call_type": "smn1_copy_number", "status": "not_assessed", "locus": "",
                    "detail": "caller not run"},
                   {"sample_id": "KID", "call_type": "repeat_expansion", "status": "call", "locus": "R1", "detail": ""},
                   {"sample_id": "KID", "call_type": "mitochondrial_deletion", "status": "nothing_reported", "locus": "",
                    "detail": ""}]
    rows = msr.not_assessable(input_checks, qc, must_review, absent_classes=["sv_cnv"])
    assert rows == [["input check", "genome build", "all files", "no header"],
                    ["qc.json", "contamination", "MOTHER", "no table"],
                    ["must_review.tsv", "smn1_copy_number", "KID", "caller not run"],
                    ["variant class", "sv_cnv", "case", "not given"]]


def test_not_assessable_is_empty_when_everything_was_assessed():
    msr = _load()
    assert msr.not_assessable([{"check": "c", "subject": "s", "status": "pass", "detail": ""}],
                              {"checks": []}, [], absent_classes=[]) == []


def test_status_counts_keep_the_order_of_first_appearance():
    msr = _load()
    rows = [{"check": "b", "status": "pass"}, {"check": "a", "status": "fail"}, {"check": "b", "status": "pass"},
            {"check": "b", "status": "warn"}]
    assert msr.status_counts(rows) == [["b", 3, "pass 2, warn 1"], ["a", 1, "fail 1"]]


@needs_reportlab
def test_the_report_renders_identically_twice(tmp_path):
    msr = _load()
    a, b = tmp_path / "a.pdf", tmp_path / "b.pdf"
    msr.render(msr.COMMITTED, a)
    msr.render(msr.COMMITTED, b)
    assert a.read_bytes() == b.read_bytes()
    assert a.read_bytes()[:5] == b"%PDF-"


@needs_reportlab
def test_the_committed_report_is_the_rendering_of_the_committed_output(tmp_path):
    import reportlab

    msr = _load()
    assert reportlab.Version == msr.REPORTLAB_VERSION, (
        f"the committed PDF was rendered with reportlab {msr.REPORTLAB_VERSION}; run uv sync --extra wgs-input-checker")
    out = tmp_path / "r.pdf"
    msr.render(msr.COMMITTED, out)
    assert out.read_bytes() == (DOCS / f"sample-report-v{VERSION}.pdf").read_bytes()


@needs_reportlab
def test_main_writes_only_under_output(tmp_path, monkeypatch):
    msr = _load()
    monkeypatch.chdir(tmp_path)
    out = tmp_path / "out"
    msr.main(["--output", str(out)])
    assert sorted(p.name for p in out.iterdir()) == sorted([msr.OUTPUT_NAME, f"sample-report-v{VERSION}.pdf"])
    assert sorted(p.name for p in tmp_path.iterdir()) == ["out"]
    assert msr.read_outputs(out / msr.OUTPUT_NAME) == msr.read_outputs(msr.COMMITTED)
