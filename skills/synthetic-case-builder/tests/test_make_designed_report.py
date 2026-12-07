"""Tests of docs/sample-report/make_designed_report.py: the printable report of the designed cases of
one run (origin "designed", real genes on a real background). The run here is the tiny GRCh38-like
world of the designed-variant tests in test_synthetic_case_builder.py.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest

SKILL_DIR = Path(__file__).resolve().parents[1]
DOCS = SKILL_DIR / "docs" / "sample-report"
needs_reportlab = pytest.mark.skipif(importlib.util.find_spec("reportlab") is None,
                                     reason="needs reportlab (uv sync --extra synthetic-case-builder)")


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def _report():
    return _load("scb_make_designed_report", DOCS / "make_designed_report.py")


def _designed_run(tmp_path: Path) -> Path:
    t = _load("scb_test_builder_helpers", SKILL_DIR / "tests" / "test_synthetic_case_builder.py")
    inputs = t._designed_inputs(tmp_path)
    out = tmp_path / "designed_run"
    assert t._designed_build(inputs, out) == 0
    return out


VCF = """##fileformat=VCFv4.2
##contig=<ID=chr3,length=198295559>
##contig=<ID=chrX,length=156040895>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP\tF\tM
chr3\t100\t.\tA\tG\t30\t.\t.\tGT\t0/1\t0/0\t0/1
chr3\t200\t.\tC\tT\t30\t.\t.\tGT\t0/1\t0/0\t0/0
chr3\t200\t.\tC\tA\t30\t.\t.\tGT\t0/1\t0/1\t0/0
chrX\t300\t.\tGA\tG\t30\t.\t.\tGT\t1/1\t0/0\t0/1
"""


def test_scan_vcf_counts_records_per_contig_and_finds_exactly_the_planted_alleles(tmp_path):
    vcf = tmp_path / "calls.vcf"
    vcf.write_text(VCF)
    per_contig, samples, header, found = _report().scan_vcf(vcf, {"3-200-C-T", "X-300-GA-G"})
    assert dict(per_contig) == {"chr3": 3, "chrX": 1}
    assert samples == ["P", "F", "M"] and header[:2] == ["#CHROM", "POS"]
    assert [(r[0], r[1], r[3], r[4]) for r in found] == [("chr3", "200", "C", "T"), ("chrX", "300", "GA", "G")]


def test_scan_vcf_never_returns_another_allele_at_the_same_position(tmp_path):
    vcf = tmp_path / "calls.vcf"
    vcf.write_text(VCF)
    _, _, _, found = _report().scan_vcf(vcf, {"3-200-C-G"})
    assert found == []


@needs_reportlab
def test_part_one_does_not_give_the_answer_away(tmp_path):
    rep = _report()
    run = _designed_run(tmp_path)
    part1, part2 = rep.build_story(run)
    text1, text2 = rep.flowable_text(part1), rep.flowable_text(part2)
    truth = json.loads((run / "cases" / "DESIGNED-1" / "truth.json").read_text())
    pos = truth["variants"][0]["variant_key"].split("-")[1]
    for secret in (truth["gene_symbol"], truth["gene_id"], pos, truth["variants"][0]["variant_key"]):
        assert secret not in text1, secret
        assert secret in text2, secret
    assert "Seizure" in text1 and "HG002" not in text1  # the tiny world's background proband is SRC1
    assert "SRC1" in text1


@needs_reportlab
def test_the_report_renders_identically_twice_and_writes_only_its_output(tmp_path, monkeypatch):
    rep = _report()
    run = _designed_run(tmp_path)
    monkeypatch.chdir(tmp_path)
    before = sorted(p.name for p in tmp_path.iterdir())
    a, b = tmp_path / "out" / "a.pdf", tmp_path / "out" / "b.pdf"
    assert rep.main(["--run", str(run), "--output", str(a)]) == 0
    assert rep.main(["--run", str(run), "--output", str(b)]) == 0
    assert a.read_bytes() == b.read_bytes() and a.read_bytes()[:5] == b"%PDF-"
    assert sorted(p.name for p in tmp_path.iterdir()) == sorted(before + ["out"])


def test_a_run_without_designed_cases_is_refused(tmp_path):
    run = tmp_path / "run"
    run.mkdir()
    (run / "result.json").write_text(json.dumps({"skill": "synthetic-case-builder", "version": "0.3.0", "summary": {"seed": 1},
                                                 "data": {"cases": []}}))
    rep = _report()
    with pytest.raises(rep.ReportError, match="no designed cases"):
        rep.build_story(run)
    assert rep.main(["--run", str(run), "--output", str(tmp_path / "x.pdf")]) == 2
    assert not (tmp_path / "x.pdf").exists()


def test_without_reportlab_a_designed_run_exits_2_with_the_install_hint(tmp_path, monkeypatch, capsys):
    rep = _report()
    run = _designed_run(tmp_path)
    for name in [n for n in sys.modules if n == "reportlab" or n.startswith("reportlab.")] + ["reportlab"]:
        monkeypatch.setitem(sys.modules, name, None)  # None makes the import raise ImportError, loaded or not
    assert rep.main(["--run", str(run), "--output", str(tmp_path / "x.pdf")]) == 2
    assert "uv sync --extra synthetic-case-builder" in capsys.readouterr().err
    assert not (tmp_path / "x.pdf").exists()
