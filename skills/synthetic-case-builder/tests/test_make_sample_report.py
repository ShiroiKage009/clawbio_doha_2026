"""Tests of docs/sample-report: the sample case and its printable report that every release ships.

Decision of the user (7 December 2026): a sample report is generated for each release as part
of the documentation. These tests fail when the current version has no sample report, or when
the committed sample case no longer matches what the builder writes from the committed plan.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

from clawbio.common.report import skill_version

SKILL_DIR = Path(__file__).resolve().parents[1]
DOCS = SKILL_DIR / "docs" / "sample-report"
VERSION = skill_version(SKILL_DIR / "synthetic_case_builder.py")
needs_reportlab = pytest.mark.skipif(importlib.util.find_spec("reportlab") is None,
                                     reason="needs reportlab (uv sync --extra synthetic-case-builder)")


def _load():
    spec = importlib.util.spec_from_file_location("scb_make_sample_report", DOCS / "make_sample_report.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules["scb_make_sample_report"] = module
    spec.loader.exec_module(module)
    return module


def test_the_current_version_has_a_sample_report():
    pdf = DOCS / f"sample-case-report-v{VERSION}.pdf"
    assert pdf.is_file(), f"no sample report for {VERSION}: run make_sample_report.py (SKILL.md, Maintenance)"
    assert pdf.read_bytes()[:5] == b"%PDF-"


def test_the_sample_plan_uses_only_the_bundled_synthetic_demo_files():
    msr = _load()
    plan = msr.read_plan()
    assert [c["case_id"] for c in plan["cases"]] == [msr.CASE_ID]
    for value in [plan["template_vcf"], plan["template_ped"]] + [c["phenopacket"] for c in plan["cases"]]:
        resolved = (msr.PLAN.parent / value).resolve()
        assert resolved.is_relative_to(SKILL_DIR / "demo"), value


def test_the_committed_sample_case_matches_a_fresh_build(tmp_path):
    msr = _load()
    built = msr.build_case(tmp_path / "build")
    committed = DOCS / msr.CASE_ID
    names = sorted(p.name for p in built.iterdir())
    assert names == sorted(p.name for p in committed.iterdir())
    changed = [n for n in names if (built / n).read_bytes() != (committed / n).read_bytes()]
    assert changed == [], f"sample case out of date ({changed}): rerun make_sample_report.py"


def test_the_committed_sample_case_is_of_the_current_version():
    import json

    msr = _load()
    truth = json.loads((DOCS / msr.CASE_ID / "truth.json").read_text())
    assert truth["producer"] == {"skill": "synthetic-case-builder", "version": VERSION}
    assert truth["planted"] is True


def test_family_rows_give_one_row_per_person_in_proband_father_mother_order():
    """PED columns as the PLINK/PED format defines them: family, sample, father, mother, sex (1 male,
    2 female), status (1 unaffected, 2 affected). The builder writes proband, mother, father."""
    msr = _load()
    ped = "C\tPROBAND\tFATHER\tMOTHER\t1\t2\nC\tMOTHER\t0\t0\t2\t1\nC\tFATHER\t0\t0\t1\t1\n"
    assert msr.family_rows(ped, "PROBAND") == [["proband", "PROBAND", "male", "affected"],
                                               ["father", "FATHER", "male", "unaffected"],
                                               ["mother", "MOTHER", "female", "unaffected"]]


def test_family_roles_come_from_the_pedigree_links_not_from_the_sample_names():
    msr = _load()
    ped = "C\tKID\tMOTHER\tFATHER\t2\t2\nC\tMOTHER\t0\t0\t1\t1\nC\tFATHER\t0\t0\t2\t1\nC\tAUNT\t0\t0\t2\t0\n"
    assert msr.family_rows(ped, "KID") == [["proband", "KID", "female", "affected"],
                                           ["father", "MOTHER", "male", "unaffected"],
                                           ["mother", "FATHER", "female", "unaffected"],
                                           ["relative", "AUNT", "female", "unknown"]]


@needs_reportlab
def test_the_report_renders_identically_twice(tmp_path):
    msr = _load()
    a, b = tmp_path / "a.pdf", tmp_path / "b.pdf"
    msr.render(DOCS / msr.CASE_ID, a)
    msr.render(DOCS / msr.CASE_ID, b)
    assert a.read_bytes() == b.read_bytes()
    assert a.read_bytes()[:5] == b"%PDF-"


@needs_reportlab
def test_the_committed_report_is_the_rendering_of_the_committed_case(tmp_path):
    import reportlab

    msr = _load()
    if reportlab.Version != msr.REPORTLAB_VERSION:
        pytest.skip(f"the committed PDF was rendered with reportlab {msr.REPORTLAB_VERSION}")
    out = tmp_path / "r.pdf"
    msr.render(DOCS / msr.CASE_ID, out)
    assert out.read_bytes() == (DOCS / f"sample-case-report-v{VERSION}.pdf").read_bytes()


def test_main_writes_only_under_output(tmp_path, monkeypatch):
    pytest.importorskip("reportlab")
    msr = _load()
    monkeypatch.chdir(tmp_path)
    out = tmp_path / "out"
    msr.main(["--output", str(out)])
    assert sorted(p.name for p in out.iterdir()) == sorted([msr.CASE_ID, f"sample-case-report-v{VERSION}.pdf"])
    assert sorted(p.name for p in tmp_path.iterdir()) == ["out"]
