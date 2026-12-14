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
VERSION = skill_version(SKILL_DIR / "literature_evidence.py")
PDF = DOCS / f"sample-report-v{VERSION}.pdf"
DISCLAIMER = ("ClawBio is a research and educational tool. It is not a medical device and does not provide "
              "clinical diagnoses. Consult a healthcare professional before making any medical decisions.")
needs_reportlab = pytest.mark.skipif(importlib.util.find_spec("reportlab") is None,
                                     reason="needs reportlab (uv sync --extra literature-evidence)")


def _load():
    name = "litev_make_sample_report"
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, DOCS / "make_sample_report.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def _tsv(path: Path) -> list[dict]:
    return list(csv.DictReader(path.read_text(encoding="utf-8").splitlines(), delimiter="\t"))


def _evidence(folder: Path) -> list[dict]:
    return [json.loads(line) for line in (folder / "evidence.jsonl").read_text(encoding="utf-8").splitlines() if line and not line.startswith("#")]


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
    assert (result["skill"], result["version"]) == ("literature-evidence", VERSION)
    assert result["summary"]["claims_read"] is True
    assert all(r["producer"]["version"] == VERSION for r in _evidence(DOCS / msr.OUTPUT_DIR))


def test_the_committed_demo_output_holds_no_timestamp_and_no_path():
    """Masked as the demo snapshot masks it (clawbio.common.demo_runner.mask)."""
    msr = _load()
    stamp = re.compile(r"\d{4}-\d{2}-\d{2}[T ]\d{2}:\d{2}")
    files = [p for p in sorted((DOCS / msr.OUTPUT_DIR).rglob("*")) if p.is_file()]
    assert files
    for path in files:
        text = path.read_text(encoding="utf-8")
        assert not stamp.search(text), path.name
        assert str(Path.home()) not in text and "/tmp" not in text and "/data/" not in text, path.name
    assert not (DOCS / msr.OUTPUT_DIR / "reproducibility").exists()


def test_the_sample_report_reads_only_the_bundled_demo():
    """The demo replays recorded/ and demo/claims.json: no network, no model call. The case is
    synthetic; FGFR2 c.755C>G and the publications are public records (recorded/NOTICE.md)."""
    msr = _load()
    assert msr.DEMO_ARGS == ["--demo"]
    rows = _evidence(DOCS / msr.OUTPUT_DIR)
    assert {r["case_id"] for r in rows} == {"DEMO001"} and {r["gene_symbol"] for r in rows} == {"FGFR2", "FAKE5"}
    notice = (SKILL_DIR / "recorded" / "NOTICE.md").read_text(encoding="utf-8")
    quoted = {s["id"] for r in rows for s in r["sources"] if s["type"] == "pmid" and s["verified"]}
    assert quoted and all(f"PMID {pmid} " in notice for pmid in quoted), "text is quoted only from articles NOTICE.md lists as CC BY"


# --------------------------------------------------------- what the report shows


def test_the_report_content_holds_every_row_claim_search_and_document():
    msr = _load()
    out = DOCS / msr.OUTPUT_DIR
    content = msr.report_content(out)
    rows = _evidence(out)
    assert len(content["evidence"]) - 1 == len(rows) == 14
    assert len(content["claims"]) - 1 == len(_tsv(out / "tables" / "claims.tsv")) == 9
    assert len(content["searches"]) - 1 == len(_tsv(out / "tables" / "lookups.tsv"))
    assert len(content["documents"]) - 1 == len(_tsv(out / "tables" / "documents.tsv")) == 13


def test_the_report_content_prints_every_quote_in_full_and_who_read_it():
    """report.md shortens long quotes; the printable report must not, and each row an agent
    made names the model and the effort (PLAN.md 6.2)."""
    msr = _load()
    out = DOCS / msr.OUTPUT_DIR
    content = msr.report_content(out)
    header = content["evidence"][0]
    printed = {r[header.index("Evidence ID")]: r for r in content["evidence"][1:]}
    counted = [r for r in _evidence(out) if r["value"] != 0]
    assert len(counted) == 4
    for row in counted:
        cells = printed[row["evidence_id"].rsplit(".", 1)[-1]]
        for source in row["sources"]:
            assert source["quote"] in cells[header.index("Sources and quotes, or the reason")]
        assert cells[header.index("Read by")] == "claude-fable-5-2, high"
        assert cells[header.index("Tier")] == "supporting" and cells[header.index("Value")] == "0.5"


def test_the_report_content_names_each_kind_of_zero():
    """The three kinds of zero are kept apart (SKILL.md, Core Capabilities 3)."""
    msr = _load()
    content = msr.report_content(DOCS / msr.OUTPUT_DIR)
    header = content["evidence"][0]
    results = [r[header.index("Result")] for r in content["evidence"][1:]]
    assert {x: results.count(x) for x in sorted(set(results))} == {"for": 4, "label, never counted": 1, "not assessable": 2, "nothing found": 3, "scored zero": 4}


def test_the_report_content_has_the_run_the_limits_and_the_disclaimer():
    msr = _load()
    out = DOCS / msr.OUTPUT_DIR
    content = msr.report_content(out)
    run = dict((r[0], r[1]) for r in content["run"][1:])
    assert run["Skill"] == f"literature-evidence {VERSION}"
    assert run["Retrieved"] == "2026-12-13" and run["Literature cutoff"] == "none"
    assert run["Claims read by"] == "claude-fable-5-2 at effort high"
    assert run["Leads found, not fetched, left out"] == "261, 249, 0"
    assert run["Settings overridden"] == "max_documents_per_candidate = 12"
    md = (out / "report.md").read_text(encoding="utf-8")
    assert content["limits"] and all(f"- {limit}" in md for limit in content["limits"])
    assert content["disclaimer"] == DISCLAIMER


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
    committed = sorted(p.relative_to(DOCS / msr.OUTPUT_DIR).as_posix() for p in (DOCS / msr.OUTPUT_DIR).rglob("*") if p.is_file())
    assert sorted(p.relative_to(out / msr.OUTPUT_DIR).as_posix() for p in (out / msr.OUTPUT_DIR).rglob("*") if p.is_file()) == committed
    assert sorted(p.name for p in tmp_path.iterdir()) == ["out"]
