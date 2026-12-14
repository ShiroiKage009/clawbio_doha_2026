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
VERSION = skill_version(SKILL_DIR / "phenotype_expression_matcher.py")
PDF = DOCS / f"sample-report-v{VERSION}.pdf"
DISCLAIMER = ("ClawBio is a research and educational tool. It is not a medical device and does not provide "
              "clinical diagnoses. Consult a healthcare professional before making any medical decisions.")
needs_reportlab = pytest.mark.skipif(importlib.util.find_spec("reportlab") is None,
                                     reason="needs reportlab (uv sync --extra phenotype-expression-matcher)")


def _load():
    name = "pem_make_sample_report"
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, DOCS / "make_sample_report.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def _rows(path: Path) -> list[dict]:
    lines = [line for line in path.read_text(encoding="utf-8").splitlines() if not line.startswith("#contract")]
    return list(csv.DictReader(lines, delimiter="\t"))


def _evidence(folder: Path) -> list[dict]:
    return [json.loads(line) for line in (folder / "evidence.jsonl").read_text(encoding="utf-8").splitlines() if line]


# ------------------------------------------------------------ the committed files


def test_the_current_version_has_a_sample_report():
    assert PDF.is_file(), f"no sample report for {VERSION}: run make_sample_report.py (SKILL.md, Maintenance)"
    assert PDF.read_bytes()[:5] == b"%PDF-"


def test_the_committed_demo_output_matches_a_fresh_run(tmp_path):
    msr = _load()
    fresh = msr.demo_outputs(tmp_path)
    committed = msr.read_committed(DOCS / msr.OUTPUT_DIR)
    assert sorted(fresh) == sorted(committed), "demo output files changed: rerun make_sample_report.py"
    changed = [name for name in sorted(fresh) if fresh[name] != committed[name]]
    assert changed == [], f"demo output out of date ({changed}): rerun make_sample_report.py"


def test_the_committed_demo_output_is_of_the_current_version():
    msr = _load()
    result = json.loads((DOCS / msr.OUTPUT_DIR / "result.json").read_text(encoding="utf-8"))
    assert (result["skill"], result["version"]) == ("phenotype-expression-matcher", VERSION)
    assert {row["producer"]["version"] for row in _evidence(DOCS / msr.OUTPUT_DIR)} == {VERSION}


def test_the_committed_demo_output_holds_no_timestamp_and_no_path():
    """Masked as the demo snapshot masks it (clawbio.common.demo_runner.mask)."""
    msr = _load()
    stamp = re.compile(r"\d{4}-\d{2}-\d{2}[T ]\d{2}:\d{2}")
    files = [path for path in sorted((DOCS / msr.OUTPUT_DIR).rglob("*")) if path.is_file()]
    assert files
    for path in files:
        text = path.read_text(encoding="utf-8")
        assert not stamp.search(text), path.name
        assert str(Path.home()) not in text and "/tmp" not in text, path.name
    assert not (DOCS / msr.OUTPUT_DIR / "reproducibility").exists()


def test_the_sample_report_reads_only_the_bundled_synthetic_demo():
    msr = _load()
    assert msr.DEMO_ARGS == ["--demo"]
    out = DOCS / msr.OUTPUT_DIR
    result = json.loads((out / "result.json").read_text(encoding="utf-8"))
    assert result["data"]["reference_table"]["synthetic"] is True
    assert all(entry["name"].startswith("skills/phenotype-expression-matcher/demo/refs/") for entry in result["datasets"])
    assert all(row["gene_symbol"].startswith("FAKE") for row in _evidence(out))
    assert all(row["gene_symbol"].startswith("FAKE") for row in _rows(out / "blood_expression.tsv"))


# --------------------------------------------------------- what the report shows


def test_the_report_content_holds_every_row_of_every_table():
    msr = _load()
    out = DOCS / msr.OUTPUT_DIR
    content = msr.report_content(out)
    evidence = _evidence(out)
    assert len(content["rows"]) - 1 == len(evidence) == 6
    assert len(content["evidence"]) == len(evidence)
    assert len(content["blood"]) - 1 == len(_rows(out / "blood_expression.tsv")) == 6
    assert len(content["links"]) - 1 == len(_rows(out / "tables" / "phenotype_links.tsv")) == 4       # four observed phenotypes since 0.2.0
    assert len(content["references"]) - 1 == 6
    header = content["rows"][0]
    assert [row[header.index("Gene")] for row in content["rows"][1:]] == [row["gene_symbol"] for row in evidence]


def test_the_report_content_takes_value_tier_and_state_from_the_evidence_rows():
    msr = _load()
    out = DOCS / msr.OUTPUT_DIR
    content = msr.report_content(out)
    header = content["rows"][0]
    shown = {row[header.index("Gene")]: row for row in content["rows"][1:]}
    for row in _evidence(out):
        line = shown[row["gene_symbol"]]
        assert float(line[header.index("Value")]) == row["value"]
        assert line[header.index("Tier")] == (row["tier"] or "")
        assert line[header.index("Assessable")] == ("yes" if row["assessable"] else "no")
        assert float(line[header.index("Value")]) >= 0     # the line has no value against


def test_the_report_content_says_why_a_row_is_not_assessable_and_never_calls_it_negative():
    """FAKE-CLONE.4 is in neither source: not assessable, value 0, blood unknown (SKILL.md, Gotchas)."""
    msr = _load()
    content = msr.report_content(DOCS / msr.OUTPUT_DIR)
    entry = next(e for e in content["evidence"] if e["gene"].startswith("FAKE-CLONE.4"))
    assert entry["assessable"] is False
    assert entry["reason"] == "Cell-type route: the gene is not in the slice. Anatomy route: the gene is not in the tissue table."
    assert entry["sources"] == []
    blood_header = content["blood"][0]
    line = next(row for row in content["blood"][1:] if row[blood_header.index("Gene")] == "FAKE-CLONE.4")
    assert line[blood_header.index("Blood status")] == "unknown" and line[blood_header.index("Median TPM")] == ""


def test_the_report_content_lists_every_source_of_a_counted_row_as_verified():
    msr = _load()
    out = DOCS / msr.OUTPUT_DIR
    content = msr.report_content(out)
    by_id = {row["evidence_id"]: row for row in _evidence(out)}
    for entry in content["evidence"]:
        row = by_id[entry["evidence_id"]]
        assert len(entry["sources"]) == len(row["sources"])
        assert all(source[-1] == "yes" for source in entry["sources"])
        if row["value"] > 0:
            assert entry["sources"], entry["gene"]


def test_the_report_content_has_the_cut_offs_the_limits_and_the_disclaimer():
    msr = _load()
    out = DOCS / msr.OUTPUT_DIR
    content = msr.report_content(out)
    md = (out / "report.md").read_text(encoding="utf-8")
    assert content["disclaimer"] == DISCLAIMER
    assert len(content["cut_offs"]) == 6 and all(f"- {line}" in md for line in content["cut_offs"])
    assert len(content["limits"]) == 8 and all(f"- {line}" in md for line in content["limits"])
    # the limits the final review of 0.1.0 asked for: the overlap with a phenotype-based
    # score for known disease genes, the lost developmental stage, and what part E of the
    # level-2 run measured on cases of many phenotypes
    assert any("only where the most of them point" in line and "part E" in line for line in content["limits"])
    assert any("not independent of a phenotype-based score" in line for line in content["limits"])
    assert any("stage prefix" in line for line in content["limits"])
    outcomes = {row[0]: row[1] for row in content["outcomes"][1:]}
    assert outcomes == {"cell type, enriched": "1", "cell type, enhanced": "1", "anatomy fallback, enriched": "1", "anatomy fallback, enhanced": "1",
                        "assessed, nothing": "1", "not assessable": "1"}
    run = dict((row[0], row[1]) for row in content["run"][1:])
    assert run["Skill"] == f"phenotype-expression-matcher {VERSION}"
    assert run["Reference bundle"] == "refs (synthetic)"
    # rows below the q cut-off and links are counted apart: the demo table has one row with a
    # negative coefficient, which is no link
    assert run["Cell-type table"] == "9 rows, 6 with q below 0.05, 5 of them links (estimate above 0), 4 phenotypes tested"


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
