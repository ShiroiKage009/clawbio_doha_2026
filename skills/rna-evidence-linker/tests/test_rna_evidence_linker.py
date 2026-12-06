"""Tests of rna-evidence-linker: outliers.tsv, candidates.tsv and blood_expression.tsv in,
evidence rows on the RNA line out.

Every file is read and every row checked with the skill's own copy of the contract reader
(``rel_contract_io.py`` and ``schemas/``), never with the repository's ``contracts/``, so
these tests pass when the skill folder stands alone.
"""

from __future__ import annotations

import copy
import itertools
import hashlib
import importlib.util
import json
import random
import subprocess
import sys
from pathlib import Path

import pytest
from hypothesis import HealthCheck, given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parents[1]
SD = SKILL_DIR / "schemas"
DEMO = SKILL_DIR / "demo"
EXAMPLES = Path(__file__).resolve().parent / "fixtures" / "contract_examples"


def _load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


rel = _load("rna_evidence_linker")
cio = _load("rel_contract_io")
CASE = "C1"
_RUNS = itertools.count()


# ------------------------------------------------------------------ helpers


def gene(n: int) -> tuple[str, str, str]:
    return f"HGNC:9999990{n}", f"FAKE{n}", f"ENSG9999999990{n}"


def outlier(n: int, kind: str, called: bool, *, role: str = "proband", sample: str = "P1", case: str | None = CASE, **kw) -> dict:
    """One outlier row in the outliers/0.9 layout, its call consistent with its cut-offs."""
    gid, sym, ens = gene(n)
    row = dict.fromkeys(cio.load_schema("outliers", SD)["x-columns"])
    row.update(case_id=case, sample_id=sample, sample_role=role, gene_mapped=True, gene_id=gid, gene_symbol=sym,
               ensembl_gene_id=ens, other_gene_names=[], outlier_type=kind, is_outlier=called, genome_build="GRCh38",
               padj=0.001 if called else 1.0, p_value=1e-6 if called else 0.5)
    if kind == "splicing":
        row.update(padj_used="padj_gene", padj_cutoff=0.1, effect_cutoff=0.3, effect_metric="deltaPsi", effect_size=-0.4 if called else 0.01,
                   p_value_gene=1e-6 if called else 0.9, padj_gene=0.001 if called else 1.0, contig=str(n), start=n * 1_000_000,
                   end=n * 1_000_000 + 500, strand="+", junction_counts=10, junction_total_counts=40, gene_split_reads=500,
                   tool="FRASER", tool_version="synthetic")
    elif kind == "expression":
        row.update(padj_used="padj", padj_cutoff=0.05, effect_metric="zScore", effect_size=-4.0 if called else 0.2,
                   raw_counts=300, norm_counts=310.5, tool="OUTRIDER", tool_version="synthetic")
    else:
        row.update(padj_used="padj", padj_cutoff=0.05, effect_cutoff=0.8, effect_metric="altRatio", effect_size=0.95 if called else 0.5,
                   contig=str(n), start=n * 1_000_000 + 100, end=n * 1_000_000 + 100, variant_key=f"{n}-{n * 1_000_000 + 100}-A-G",
                   ref_count=2, alt_count=40, tool="MAE", tool_version="synthetic")
    row.update(kw)
    return row


def candidate(n: int, key: str | None = "default", *, moi: str = "AD", score: float | None = 0.5, consequence: str | None = "splice_region_variant", case: str | None = CASE, **kw) -> dict:
    gid, sym, ens = gene(n)
    if key == "default":
        key = f"{n}-{n * 1_000_000 + 100}-A-G"
    row = dict.fromkeys(cio.load_schema("candidates", SD)["x-columns"])
    row.update(case_id=case, gene_id=gid, gene_symbol=sym, ensembl_gene_id=ens, moi=moi, genome_build="GRCh38", variant_key=key,
               proband_genotype="0/1" if key else None, consequence=consequence if key else None,
               spliceai_score=score if key else None, spliceai_source="synthetic" if (key and score is not None) else None)
    row.update(kw)
    return row


def blood(n: int, status: str = "expressed", case: str | None = None) -> dict:
    gid, sym, ens = gene(n)
    return {"case_id": case, "gene_id": gid, "gene_symbol": sym, "ensembl_gene_id": ens, "blood_status": status,
            "tpm": None if status == "unknown" else (12.0 if status == "expressed" else 0.1),
            "source": "synthetic whole-blood reference", "source_release": "synthetic-1", "retrieved": "2026-12-06"}


def write_inputs(folder: Path, outliers: list[dict], candidates: list[dict], bloods: list[dict] | None) -> dict[str, Path | None]:
    folder.mkdir(parents=True, exist_ok=True)
    paths = {"outliers": folder / "outliers.tsv", "candidates": folder / "candidates.tsv", "blood": None}
    cio.write_tsv(outliers, cio.load_schema("outliers", SD), paths["outliers"])
    cio.write_tsv(cio.sorted_rows(candidates, cio.load_schema("candidates", SD)), cio.load_schema("candidates", SD), paths["candidates"])
    if bloods is not None:
        paths["blood"] = folder / "blood_expression.tsv"
        cio.write_tsv(bloods, cio.load_schema("blood-expression", SD), paths["blood"])
    return paths


def link(folder: Path, outliers: list[dict], candidates: list[dict], bloods: list[dict] | None = None, config: dict | None = None) -> list[dict]:
    paths = write_inputs(folder, outliers, candidates, bloods)
    defaults = rel.load_defaults(None)
    defaults.update(config or {})
    return rel.link_files(paths["outliers"], paths["candidates"], paths["blood"], defaults, retrieved="2026-12-06")


def of(rows: list[dict], n: int) -> list[dict]:
    return [r for r in rows if r["gene_id"] == gene(n)[0]]


def one(rows: list[dict], n: int) -> dict:
    found = of(rows, n)
    assert len(found) == 1, found
    return found[0]


def quoted_kinds(row: dict) -> list[str]:
    return sorted(s["quote"].split("\t")[8] for s in row["sources"] if s.get("contract", "").startswith("outliers/"))


# --------------------------------------------------------------------- demo


@pytest.fixture(scope="module")
def demo_out(tmp_path_factory) -> Path:
    out = tmp_path_factory.mktemp("demo") / "out"
    proc = subprocess.run([sys.executable, str(SKILL_DIR / "rna_evidence_linker.py"), "--demo", "--output", str(out)], capture_output=True, text=True, timeout=300)
    assert proc.returncode == 0, proc.stderr
    return out


@pytest.fixture(scope="module")
def demo_rows(demo_out) -> list[dict]:
    return cio.read_jsonl(demo_out / "evidence.jsonl")


def test_demo_writes_report_result_rows_and_bundle(demo_out):
    for name in ["report.md", "result.json", "evidence.jsonl", "tables/rna_links.tsv",
                 "reproducibility/commands.sh", "reproducibility/environment.yml", "reproducibility/checksums.sha256"]:
        assert (demo_out / name).is_file(), name
    report = (demo_out / "report.md").read_text()
    assert "not a medical device" in report
    assert "outliers/0.9" in report
    result = json.loads((demo_out / "result.json").read_text())
    assert result["summary"]["n_rows"] == len(cio.read_jsonl(demo_out / "evidence.jsonl"))
    for line in (demo_out / "reproducibility" / "checksums.sha256").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        assert hashlib.sha256((demo_out / name.strip()).read_bytes()).hexdigest() == digest, name


def test_demo_output_holds_no_absolute_input_path(demo_out):
    for name in ["report.md", "result.json", "evidence.jsonl", "tables/rna_links.tsv"]:
        assert str(SKILL_DIR) not in (demo_out / name).read_text(), name


def test_demo_covers_the_three_rule_cases_of_level_2(demo_rows):
    """PLAN.md 9.2, row 9: outlier with a fitting variant; expressed gene, predicted splice
    variant, no outlier; gene not expressed in blood."""
    fake1 = of(demo_rows, 1)
    assert {r["value"] > 0 for r in fake1} == {True}
    assert ["rna_splicing_outlier"] in [r["basis"] for r in fake1]
    fake3 = one(demo_rows, 3)
    assert fake3["value"] < 0 and sorted(fake3["basis"]) == ["rna_no_outlier", "splice_prediction"]
    fake4 = one(demo_rows, 4)
    assert fake4["assessable"] is False and "not expressed" in fake4["not_assessable_reason"]


def test_demo_other_cases(demo_rows):
    fake2 = of(demo_rows, 2)
    assert len(fake2) == 2 and all(r["value"] > 0 and r["basis"] == ["rna_expression_outlier"] for r in fake2)
    assert sorted(r["variant_keys"][0] for r in fake2) == ["2-2200500-CA-C", "2-2203000-G-T"]
    quotes = [[s["quote"] for s in r["sources"] if s["contract"].startswith("outliers/")] for r in fake2]
    assert quotes[0] == quotes[1], "a gene-level observation is repeated per variant with the same line"
    assert one(demo_rows, 5)["assessable"] is False
    fake6 = {r["variant_keys"][0]: r for r in of(demo_rows, 6)}
    assert (fake6["6-6600700-C-T"]["assessable"], fake6["6-6600700-C-T"]["value"]) == (True, 0), "covered, not a splicing candidate"
    assert (fake6["6-6640000-G-A"]["assessable"], fake6["6-6640000-G-A"]["value"]) == (False, 0), "a splicing candidate far from the tested junction"
    assert "within 250 bases" in fake6["6-6640000-G-A"]["not_assessable_reason"]
    fake7 = one(demo_rows, 7)
    assert fake7["assessable"] is False and fake7["variant_keys"] == []
    assert quoted_kinds(fake7) == ["expression"], "the gene-only candidate's row cites the called line of its gene"
    fake8 = {r["variant_keys"][0]: r for r in of(demo_rows, 8)}
    assert (fake8["8-8800100-A-T"]["assessable"], fake8["8-8800100-A-T"]["value"]) == (True, 0), "a call far from the variant"
    assert (fake8["8-8850120-C-T"]["value"], fake8["8-8850120-C-T"]["tier"]) == (0.5, "strong"), "a junction end at a variant with no predicted splice effect"


def test_demo_writes_only_under_output(tmp_path):
    before = {p for p in SKILL_DIR.rglob("*") if "__pycache__" not in p.parts and ".hypothesis" not in p.parts}
    out = tmp_path / "out"
    proc = subprocess.run([sys.executable, str(SKILL_DIR / "rna_evidence_linker.py"), "--demo", "--output", str(out)], capture_output=True, text=True, cwd=tmp_path, timeout=300)
    assert proc.returncode == 0, proc.stderr
    after = {p for p in SKILL_DIR.rglob("*") if "__pycache__" not in p.parts and ".hypothesis" not in p.parts}
    assert after == before
    assert sorted(p.name for p in tmp_path.iterdir()) == ["out"]


def test_demo_rows_pass_the_skills_own_contract_checks(demo_out, demo_rows):
    assert cio.validate_file(demo_out / "evidence.jsonl", cio.load_schema("evidence-row", SD)) == []
    files = {"outliers.tsv": DEMO / "outliers.tsv", "candidates.tsv": DEMO / "candidates.tsv", "blood_expression.tsv": DEMO / "blood_expression.tsv"}
    assert cio.check_file_sources(demo_rows, files, SD) == []
    candidates = cio.read_tsv(DEMO / "candidates.tsv", cio.load_schema("candidates", SD))
    assert cio.missing_evidence(candidates, demo_rows, ["observed_outlier"], SD) == []


def test_refuses_an_output_folder_that_already_holds_evidence(tmp_path):
    out = tmp_path / "out"
    assert rel.main(["--demo", "--output", str(out)]) == 0
    assert rel.main(["--demo", "--output", str(out)]) == 2


def test_input_folder_with_default_names_runs(tmp_path):
    out = tmp_path / "out"
    assert rel.main(["--input", str(DEMO), "--output", str(out)]) == 0
    assert (out / "evidence.jsonl").is_file()


# ---------------------------------------------- known answer: the contract's own example


def _example_rows() -> dict[tuple, dict]:
    """The RNA rows of contracts/examples/evidence.jsonl (its lines 29 to 34), copied
    verbatim into tests/fixtures/contract_examples/evidence_rna_rows.jsonl, by gene and
    variant. test_catalog_consistency.py holds the copy equal to the contract's file."""
    rows = cio.read_jsonl(EXAMPLES / "evidence_rna_rows.jsonl")
    return {(r["gene_symbol"], (r["variant_keys"] or [None])[0]): r for r in rows}


def _pin(row: dict) -> tuple:
    return row["value"], row["tier"], sorted(row["basis"]), row["assessable"]


def test_contract_example_tables_give_the_rows_the_contract_states(tmp_path):
    """Known answer from outside the skill: the example tables of the contracts and the
    example rows the contract author wrote for them (contracts/README.md, 'RNA evidence and
    the tested set'; contracts/examples/evidence.jsonl, lines 29 to 34), both copied
    unchanged into tests/fixtures/contract_examples. Every row is pinned by value, tier,
    tags and assessability. Where the skill's rules give something the example does not
    show, the test states both and why; nothing here is computed by the code under test."""
    example = _example_rows()
    assert len(example) == 6
    defaults = rel.load_defaults(None)
    rows = rel.link_files(EXAMPLES / "outliers.tsv", EXAMPLES / "candidates.tsv", EXAMPLES / "blood_expression.tsv", defaults, retrieved="2026-12-06")
    got: dict[tuple, list[dict]] = {}
    for row in rows:
        got.setdefault((row["gene_symbol"], (row["variant_keys"] or [None])[0]), []).append(row)
    assert set(got) == set(example), "one candidate row, one or more RNA rows"

    # Rows the skill writes exactly as the contract's example states them.
    for key in [("FAKE2", "2-20000-C-T"), ("FAKE2", "2-20500-25000-N-<DEL>"), ("FAKE3", "3-30000-G-A"), ("FAKE-CLONE.4", "4-40000-CT-C"), ("FAKE5", None)]:
        [row] = got[key]
        assert _pin(row) == _pin(example[key]), key
    assert _pin(example[("FAKE3", "3-30000-G-A")]) == (-0.5, "moderate", ["rna_no_outlier", "splice_prediction"], True)
    for key in [("FAKE2", "2-20000-C-T"), ("FAKE2", "2-20500-25000-N-<DEL>"), ("FAKE-CLONE.4", "4-40000-CT-C"), ("FAKE5", None)]:
        assert _pin(example[key]) == (0, None, [], False)

    # FAKE3, against: the same read support the example records, at gene and at junction
    # level. The example's splice cut-off of 0.5 is an illustration ("The examples use 100
    # split reads, 20 junction reads and a score of 0.5; these are illustrations"); the
    # skill records PLAN.md 5.2's 0.2.
    [fake3] = got[("FAKE3", "3-30000-G-A")]
    assert fake3["read_support"] == example[("FAKE3", "3-30000-G-A")]["read_support"]
    assert example[("FAKE3", "3-30000-G-A")]["splice_cutoff"] == {"score_name": "spliceai_score", "cutoff": 0.5}
    assert fake3["splice_cutoff"] == {"score_name": "spliceai_score", "cutoff": 0.2}
    assert quoted_kinds(fake3) == ["splicing"]

    # The not-assessable reasons: FAKE2 and FAKE-CLONE.4 word for word as the example.
    for key in [("FAKE2", "2-20000-C-T"), ("FAKE2", "2-20500-25000-N-<DEL>"), ("FAKE-CLONE.4", "4-40000-CT-C")]:
        assert got[key][0]["not_assessable_reason"] == example[key]["not_assessable_reason"], key
    assert got[("FAKE5", None)][0]["variant_keys"] == []

    # FAKE1: two differences from the example, both from this skill's rules.
    # 1. The example shows one row, splicing, value 1.0, strong, for a missense variant
    #    with no splice score 45 bases from the junction's first base. Since 0.1.1 a fit on
    #    position alone is half support (PLAN.md 7.2: full support fits 'position and
    #    predicted effect'; rel_defaults.json, positive.splicing.value_position_only).
    # 2. The example table also holds a called allelic line at the variant itself, which
    #    the skill writes as a row of its own (one row per observation); the example
    #    evidence file shows the splicing row only.
    assert _pin(example[("FAKE1", "1-12345-A-G")]) == (1.0, "strong", ["rna_splicing_outlier"], True)
    fake1 = sorted(got[("FAKE1", "1-12345-A-G")], key=lambda r: r["basis"])
    assert [_pin(r) for r in fake1] == [(1.0, "supporting", ["rna_allelic_outlier"], True), (0.5, "strong", ["rna_splicing_outlier"], True)]
    assert [quoted_kinds(r) for r in fake1] == [["allelic"], ["splicing"]]
    assert fake1[1]["call_cutoffs"] == example[("FAKE1", "1-12345-A-G")]["call_cutoffs"]

    files = {p.name: p for p in EXAMPLES.iterdir()}
    assert cio.check_file_sources(rows, files, SD) == []


# ------------------------------------------------------------------- rules


def test_a_called_outlier_counts_whatever_the_read_support(tmp_path):
    """contracts/README.md: 'The read-support cut-off limits evidence against only. A called
    outlier is evidence for, whatever the read support.'"""
    rows = link(tmp_path, [outlier(1, "splicing", True, gene_split_reads=3, junction_counts=1, junction_total_counts=2)], [candidate(1)], [blood(1)])
    assert one(rows, 1)["value"] > 0
    rows = link(tmp_path / "e", [outlier(1, "expression", True, raw_counts=2, norm_counts=1.5)], [candidate(1, consequence="stop_gained")], [blood(1)])
    assert one(rows, 1)["value"] > 0


@pytest.mark.parametrize("reads", [None, 0, 99])
def test_under_coverage_is_not_assessable_and_never_against(tmp_path, reads):
    rows = link(tmp_path, [outlier(1, "splicing", False, gene_split_reads=reads)], [candidate(1, score=0.9)], [blood(1)])
    row = one(rows, 1)
    assert row["assessable"] is False and row["value"] == 0


def test_coverage_at_the_cut_off_with_a_splice_candidate_is_against(tmp_path):
    rows = link(tmp_path, [outlier(1, "splicing", False, gene_split_reads=100)], [candidate(1, score=0.2)], [blood(1)])
    row = one(rows, 1)
    assert row["value"] < 0
    assert row["splice_cutoff"] == {"score_name": "spliceai_score", "cutoff": 0.2}
    assert row["read_support"] == [{"statistic": "gene_split_reads", "scope": "gene", "cutoff": 100},
                                   {"statistic": "junction_total_counts", "scope": "junction", "cutoff": 20}]


@pytest.mark.parametrize("score", [None, 0.0, 0.1, 0.19])
def test_covered_without_a_splice_candidate_is_assessed_and_zero(tmp_path, score):
    rows = link(tmp_path, [outlier(1, "splicing", False)], [candidate(1, score=score)], [blood(1)])
    row = one(rows, 1)
    assert row["assessable"] is True and row["value"] == 0 and row["basis"] == ["rna_no_outlier"]
    if score is None:
        assert "not scored" in row["rationale"]


def test_not_expressed_in_blood_is_not_assessable_even_when_covered(tmp_path):
    """PLAN.md 5.2: 'A gene not expressed in blood is not assessable, never negative.'"""
    rows = link(tmp_path, [outlier(1, "splicing", False, gene_split_reads=900)], [candidate(1, score=0.9)], [blood(1, "not_expressed")])
    row = one(rows, 1)
    assert row["assessable"] is False and "not expressed" in row["not_assessable_reason"]


def test_a_called_outlier_comes_before_the_blood_reference(tmp_path):
    rows = link(tmp_path, [outlier(1, "splicing", True)], [candidate(1)], [blood(1, "not_expressed")])
    assert one(rows, 1)["value"] > 0


def test_a_relatives_call_does_not_block_evidence_against(tmp_path):
    rows = link(tmp_path, [outlier(1, "splicing", False), outlier(1, "splicing", True, role="relative", sample="M1")], [candidate(1, score=0.6)], [blood(1)])
    assert one(rows, 1)["value"] < 0


def test_a_call_under_another_gene_name_blocks_evidence_against(tmp_path):
    other = outlier(2, "splicing", True, other_gene_names=["FAKE1"], contig="2")
    rows = link(tmp_path, [outlier(1, "splicing", False), other], [candidate(1, score=0.6)], [blood(1)])
    row = one(rows, 1)
    assert row["value"] == 0 and row["assessable"] is False


def test_a_call_that_does_not_fit_blocks_evidence_against(tmp_path):
    up = outlier(1, "expression", True, effect_size=4.0)
    rows = link(tmp_path, [outlier(1, "splicing", False), up], [candidate(1, score=0.6, consequence="missense_variant")], [blood(1)])
    row = one(rows, 1)
    assert row["value"] == 0 and row["assessable"] is True and row["basis"] == []


def test_a_far_junction_gives_no_evidence_against_unless_configured(tmp_path):
    far = outlier(1, "splicing", False, start=1_100_000, end=1_100_500)
    rows = link(tmp_path, [far], [candidate(1, score=0.6)], [blood(1)])
    assert one(rows, 1)["assessable"] is False
    rows = link(tmp_path / "b", [far], [candidate(1, score=0.6)], [blood(1)], config={"against_requires_nearby_junction": False})
    assert one(rows, 1)["value"] < 0


def test_a_far_splicing_outlier_does_not_fit(tmp_path):
    far = outlier(1, "splicing", True, start=1_100_000, end=1_100_500)
    row = one(link(tmp_path, [far], [candidate(1)], [blood(1)]), 1)
    assert row["value"] == 0 and row["assessable"] is True


def test_gene_matched_through_the_ensembl_identifier(tmp_path):
    line = outlier(1, "splicing", True, gene_id=gene(1)[2])
    rows = link(tmp_path, [line], [candidate(1)], [blood(1)])
    row = one(rows, 1)
    assert row["value"] > 0
    assert any(s["contract"].startswith("candidates/") for s in row["sources"])


def test_an_unmapped_call_with_the_symbol_counts_for_and_blocks_against(tmp_path):
    line = outlier(1, "splicing", True, gene_mapped=False, gene_id=None, ensembl_gene_id=None)
    rows = link(tmp_path, [line], [candidate(1)], [blood(1)])
    assert one(rows, 1)["value"] > 0


def test_lines_of_another_case_are_not_read(tmp_path):
    rows = link(tmp_path, [outlier(1, "splicing", True, case="OTHER")], [candidate(1)], [blood(1)])
    assert one(rows, 1)["assessable"] is False


def test_a_header_only_outlier_table_gives_no_evidence(tmp_path):
    rows = link(tmp_path, [], [candidate(1), candidate(2, score=0.9)], [blood(1), blood(2)])
    assert all(r["assessable"] is False and r["value"] == 0 for r in rows) and len(rows) == 2


def test_a_gene_only_candidate_is_not_assessable_even_with_a_call(tmp_path):
    rows = link(tmp_path, [outlier(1, "expression", True)], [candidate(1, None, moi="ANY")], [blood(1)])
    row = one(rows, 1)
    assert row["assessable"] is False and row["variant_keys"] == []


def test_one_row_per_variant_and_observation(tmp_path):
    """contracts/README.md, 'One observation, several rows': a gene-level observation is
    repeated per variant with the same line; a variant-level one is in its own row."""
    lines = [outlier(1, "expression", True), outlier(1, "splicing", True, start=1_000_050, end=1_000_150)]
    cands = [candidate(1, "1-1000100-A-G", moi="AR", consequence="stop_gained"), candidate(1, "1-1500000-C-T", moi="AR", consequence="stop_gained")]
    rows = link(tmp_path, lines, cands, [blood(1)])
    assert all(len(r["variant_keys"]) == 1 for r in rows)
    by_key = {}
    for r in rows:
        by_key.setdefault(r["variant_keys"][0], []).append(sorted(r["basis"]))
    assert sorted(by_key["1-1000100-A-G"]) == [["rna_expression_outlier"], ["rna_splicing_outlier"]]
    assert by_key["1-1500000-C-T"] == [["rna_expression_outlier"]]


def test_an_allelic_call_at_the_variant_fits_and_elsewhere_does_not(tmp_path):
    rows = link(tmp_path, [outlier(1, "allelic", True)], [candidate(1, consequence="missense_variant", score=None)], [blood(1)])
    assert one(rows, 1)["basis"] == ["rna_allelic_outlier"]
    rows = link(tmp_path / "b", [outlier(1, "allelic", True)], [candidate(1, "1-1000900-A-G", consequence="missense_variant", score=None)], [blood(1)])
    assert one(rows, 1)["value"] == 0


def test_positive_rows_copy_the_call_cutoffs_of_their_line(tmp_path):
    row = one(link(tmp_path, [outlier(1, "splicing", True)], [candidate(1)], [blood(1)]), 1)
    assert row["call_cutoffs"] == [{"tag": "rna_splicing_outlier", "p_statistic": "padj_gene", "p_at_most": 0.1, "effect_statistic": "deltaPsi", "effect_at_least": 0.3}]


def test_without_a_blood_table_the_rules_still_run(tmp_path):
    rows = link(tmp_path, [outlier(1, "splicing", False)], [candidate(1, score=0.6)], None)
    assert one(rows, 1)["value"] < 0


def test_evidence_ids_are_unique_and_stable(tmp_path):
    first = link(tmp_path / "a", [outlier(1, "expression", True)], [candidate(1, "1-1000100-A-G", consequence="stop_gained"), candidate(1, "1-1000200-A-G", consequence="stop_gained")], [blood(1)])
    second = link(tmp_path / "b", [outlier(1, "expression", True)], [candidate(1, "1-1000100-A-G", consequence="stop_gained"), candidate(1, "1-1000200-A-G", consequence="stop_gained")], [blood(1)])
    assert [r["evidence_id"] for r in first] == [r["evidence_id"] for r in second]
    assert len({r["evidence_id"] for r in first}) == len(first)


def test_a_mixture_of_builds_is_refused(tmp_path):
    with pytest.raises(rel.LinkError, match="build"):
        link(tmp_path, [outlier(1, "splicing", True, genome_build="GRCh37")], [candidate(1)], [blood(1)])


def test_an_invalid_input_is_refused(tmp_path):
    paths = write_inputs(tmp_path, [outlier(1, "splicing", True)], [candidate(1)], [blood(1)])
    text = paths["outliers"].read_text().replace("\ttrue\tpadj_gene", "\tfalse\tpadj_gene")
    paths["outliers"].write_text(text)
    with pytest.raises(rel.LinkError):
        rel.link_files(paths["outliers"], paths["candidates"], paths["blood"], rel.load_defaults(None), retrieved="2026-12-06")


def test_a_config_without_gene_level_read_support_is_refused(tmp_path):
    with pytest.raises(rel.LinkError, match="gene"):
        link(tmp_path, [outlier(1, "splicing", False)], [candidate(1)], [blood(1)], config={"read_support": [{"statistic": "junction_total_counts", "cutoff": 20}]})


def test_a_config_without_junction_level_read_support_is_refused(tmp_path):
    """Final review, finding 1: a row against must need reads at the junction itself, so a
    setting that asks only for gene-level reads is refused, not run."""
    with pytest.raises(rel.LinkError, match="junction"):
        link(tmp_path, [outlier(1, "splicing", False)], [candidate(1)], [blood(1)], config={"read_support": [{"statistic": "gene_split_reads", "cutoff": 100}]})


def test_tiers_above_the_caps_in_the_defaults_are_refused(tmp_path):
    """Final review, finding 8: the caps come from the defaults (tier_caps, PLAN.md 7.2),
    not from the code: lowering a cap there refuses a tier that passed before."""
    args = ([outlier(1, "splicing", False)], [candidate(1)], [blood(1)])
    with pytest.raises(rel.LinkError, match="cap against"):
        link(tmp_path / "a", *args, config={"negative": {"value": -0.5, "tier": "strong"}})
    caps = dict(rel.load_defaults(None)["tier_caps"], against="supporting")
    with pytest.raises(rel.LinkError, match="cap against"):
        link(tmp_path / "b", *args, config={"tier_caps": caps})
    caps = dict(rel.load_defaults(None)["tier_caps"], **{"for": "moderate"})
    with pytest.raises(rel.LinkError, match="cap for"):
        link(tmp_path / "c", *args, config={"tier_caps": caps})
    positive = rel.load_defaults(None)["positive"]
    positive = {**positive, "splicing": {**positive["splicing"], "value_position_only": 1.5}}
    with pytest.raises(rel.LinkError, match="value_position_only"):
        link(tmp_path / "d", *args, config={"positive": positive})


def test_config_file_overrides_the_read_support(tmp_path):
    config = tmp_path / "c.json"
    config.write_text(json.dumps({"read_support": [{"statistic": "gene_split_reads", "cutoff": 600}, {"statistic": "junction_total_counts", "cutoff": 20}]}))
    out = tmp_path / "out"
    assert rel.main(["--input", str(DEMO), "--output", str(out), "--config", str(config)]) == 0
    rows = cio.read_jsonl(out / "evidence.jsonl")
    assert one(rows, 3)["assessable"] is False


# --------------------------------------------------------------- properties

SCORES = [None, 0.0, 0.05, 0.1, 0.15, 0.19, 0.2, 0.5, 0.95]
READS = [None, 0, 50, 99, 100, 101, 800]
JUNCTION_READS = [0, 19, 20, 40, 40]  # outliers/0.9 asks an integer of every splicing line
CONSEQUENCES = ["missense_variant", "stop_gained", "splice_region_variant", "synonymous_variant"]


@st.composite
def cases(draw):
    """A small random case: up to three genes, each with variants, a blood status and
    splicing, expression and allelic lines that may or may not be called."""
    numbers = draw(st.lists(st.integers(1, 8), min_size=1, max_size=3, unique=True))
    outliers, cands, bloods = [], [], []
    for n in numbers:
        base = n * 1_000_000
        offsets = draw(st.lists(st.integers(-800, 1300), min_size=1, max_size=2, unique=True))
        moi = draw(st.sampled_from(["AD", "AR"]))
        for offset in offsets:
            cands.append(candidate(n, f"{n}-{base + offset}-A-G", moi=moi, score=draw(st.sampled_from(SCORES)), consequence=draw(st.sampled_from(CONSEQUENCES))))
        status = draw(st.sampled_from([None, "expressed", "not_expressed", "unknown"]))
        if status:
            bloods.append(blood(n, status))
        if draw(st.booleans()):
            start = base + draw(st.integers(-1500, 1500))
            width = draw(st.sampled_from([1, 60, 400, 900, 100_000, 150_000]))
            outliers.append(outlier(n, "splicing", draw(st.booleans()), gene_split_reads=draw(st.sampled_from(READS)), junction_total_counts=draw(st.sampled_from(JUNCTION_READS)),
                                    start=max(1, start), end=max(1, start) + width - 1))
        if draw(st.booleans()):
            called = draw(st.booleans())
            effect = draw(st.sampled_from([-5.0, -0.5, 0.5, 5.0]))
            outliers.append(outlier(n, "expression", called, effect_size=effect))
        if draw(st.booleans()):
            at = draw(st.sampled_from(offsets + [2000]))
            outliers.append(outlier(n, "allelic", draw(st.booleans()), start=base + at, end=base + at, variant_key=f"{n}-{base + at}-A-G"))
        if draw(st.booleans()):
            outliers.append(outlier(n, "splicing", True, role="relative", sample="M1"))
    return outliers, cands, bloods


def _proband_called(outliers: list[dict], n: int) -> bool:
    gid, sym, ens = gene(n)
    return any(o["sample_role"] == "proband" and o["is_outlier"] and (o["gene_id"] in (gid, ens) or o["gene_symbol"] == sym or sym in o["other_gene_names"]) for o in outliers)


PROPERTY = settings(max_examples=60, deadline=None, suppress_health_check=[HealthCheck.function_scoped_fixture, HealthCheck.too_slow])


@PROPERTY
@given(cases())
def test_property_not_assessable_and_not_expressed_are_never_negative(tmp_path, data):
    outliers, cands, bloods = data
    rows = link(tmp_path / hashlib.sha256(repr(data).encode()).hexdigest()[:10], outliers, cands, bloods)
    silent = {b["gene_id"] for b in bloods if b["blood_status"] == "not_expressed"}
    for row in rows:
        if not row["assessable"]:
            assert row["value"] == 0 and row["tier"] is None
        if row["gene_id"] in silent:
            assert row["value"] >= 0
            n = int(row["gene_id"][-1])
            if not _proband_called(outliers, n):
                assert row["assessable"] is False


@PROPERTY
@given(cases(), st.randoms(use_true_random=False))
def test_property_output_does_not_depend_on_input_order(tmp_path, data, rnd):
    outliers, cands, bloods = data
    folder = tmp_path / hashlib.sha256(repr(data).encode()).hexdigest()[:10]
    first = link(folder / "a", outliers, cands, bloods)
    shuffled_o, shuffled_b = outliers[:], bloods[:]
    rnd.shuffle(shuffled_o)
    rnd.shuffle(shuffled_b)
    second = link(folder / "b", shuffled_o, cands, shuffled_b)

    def strip(rows):
        rows = copy.deepcopy(rows)
        for r in rows:
            for s in r["sources"]:
                s.pop("sha256", None)
        return rows

    assert strip(first) == strip(second)


@PROPERTY
@given(cases())
def test_property_evidence_against_meets_every_guard(tmp_path, data):
    outliers, cands, bloods = data
    rows = link(tmp_path / hashlib.sha256(repr(data).encode()).hexdigest()[:10], outliers, cands, bloods)
    statuses = {b["gene_id"]: b["blood_status"] for b in bloods}
    scores = {(c["gene_id"], c["variant_key"]): c["spliceai_score"] for c in cands}
    for row in rows:
        assert len(row["variant_keys"]) <= 1
        if row["value"] != 0:
            assert len(row["variant_keys"]) == 1
        if row["value"] < 0:
            n = int(row["gene_id"][-1])
            assert statuses.get(row["gene_id"]) != "not_expressed"
            assert scores[(row["gene_id"], row["variant_keys"][0])] >= 0.2
            assert not _proband_called(outliers, n)
            cited = [cio.parse_tsv_line(s["quote"], cio.load_schema("outliers", SD)) for s in row["sources"] if s["contract"].startswith("outliers/")]
            [line] = cited
            assert line["outlier_type"] == "splicing" and line["is_outlier"] is False and (line["gene_split_reads"] or 0) >= 100
            # never without reads at the junction itself, at one of its ends, in a junction of one gene
            assert (line["junction_total_counts"] or 0) >= 20
            assert {e["scope"] for e in row["read_support"]} == {"gene", "junction"}
            pos = int(row["variant_keys"][0].split("-")[1])
            assert min(abs(pos - line["start"]), abs(pos - line["end"])) <= 250
            assert line["end"] - line["start"] + 1 <= 100_000


@PROPERTY
@given(cases())
def test_property_every_candidate_variant_has_a_row_and_every_row_passes_the_contract(tmp_path, data):
    outliers, cands, bloods = data
    folder = tmp_path / hashlib.sha256(repr(data).encode()).hexdigest()[:10]
    rows = link(folder, outliers, cands, bloods)
    assert cio.missing_evidence(cands, rows, ["observed_outlier"], SD) == []
    files = {p.name: p for p in folder.iterdir() if p.suffix == ".tsv"}
    assert cio.check_file_sources(rows, files, SD) == []
    assert cio.validate_rows(rows, cio.load_schema("evidence-row", SD)) == []


@PROPERTY
@given(cases())
def test_property_a_fitting_call_only_raises_a_variant(tmp_path, data):
    """More evidence in one direction never moves the result the other way: adding a
    called splicing outlier over every candidate variant makes each variant's best row
    positive, whatever it was before."""
    outliers, cands, bloods = data
    folder = tmp_path / hashlib.sha256(repr(data).encode()).hexdigest()[:10]
    added = list(outliers)
    for c in cands:
        n, pos = int(c["gene_id"][-1]), int(c["variant_key"].split("-")[1])
        added.append(outlier(n, "splicing", True, start=pos - 10, end=pos + 10))
    rows = link(folder, added, cands, bloods)
    best: dict[tuple, float] = {}
    for r in rows:
        key = (r["gene_id"], r["variant_keys"][0])
        best[key] = max(best.get(key, -2), r["value"])
    assert all(v > 0 for v in best.values()) and len(best) == len(cands)


# ------------------------------------------------------------------ snapshot


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    from inline_snapshot import snapshot

    from clawbio.common import demo_runner

    assert demo_runner.demo_outputs("rna-evidence-linker", tmp_path) == snapshot({'evidence.jsonl': """\
{"contract": "evidence-row/1.0", "evidence_id": "RNADEMO.rna-evidence-linker.08ba4b882db0eb86", "case_id": "RNADEMO", "gene_id": "HGNC:99999901", "gene_symbol": "FAKE1", "moi": "AD", "genome_build": "GRCh38", "variant_keys": ["1-1500250-G-A"], "modality": "rna", "line": "observed_outlier", "basis": ["rna_splicing_outlier"], "value": 1.0, "tier": "strong", "assessable": true, "rationale": "A called splicing outlier of the proband in FAKE1 at the junction 1:1500100-1500900, whose nearer end is 150 bases from the variant; the variant is scored 0.74 by SpliceAI and a splice effect is predicted.", "sources": [{"type": "file", "id": "outliers.tsv", "sha256": "78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4", "contract": "outliers/0.9", "published": null, "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999901\\tFAKE1\\tENSG99999999901\\t\\tsplicing\\ttrue\\tpadj_gene\\t0.1\\t0.3\\tGRCh38\\t1\\t1500100\\t1500900\\t+\\t\\t-0.42\\tdeltaPsi\\t1.2e-07\\t3.1e-05\\t2.4e-07\\t6e-05\\t18\\t96\\t640\\t\\t\\t\\t\\tFRASER\\tsynthetic", "locator": "RNA-PROBAND, FAKE1, splicing, called", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "candidates.tsv", "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09", "contract": "candidates/1.0", "published": null, "quote": "RNADEMO\\tHGNC:99999901\\tFAKE1\\tENSG99999999901\\tAD\\tGRCh38\\t1-1500250-G-A\\t0/1\\tsplice_region_variant\\tENST99999999901.1\\tc.250+5G>A\\tp.?\\t\\t0.74\\tsynthetic SpliceAI delta score", "locator": "FAKE1, 1-1500250-G-A, spliceai_score", "retrieved": "2026-12-06", "verified": true}], "producer": {"skill": "rna-evidence-linker", "version": "0.1.1", "model": null, "effort": null}, "call_cutoffs": [{"tag": "rna_splicing_outlier", "p_statistic": "padj_gene", "p_at_most": 0.1, "effect_statistic": "deltaPsi", "effect_at_least": 0.3}]}
{"contract": "evidence-row/1.0", "evidence_id": "RNADEMO.rna-evidence-linker.1d0f5178c68bfbac", "case_id": "RNADEMO", "gene_id": "HGNC:99999901", "gene_symbol": "FAKE1", "moi": "AD", "genome_build": "GRCh38", "variant_keys": ["1-1500250-G-A"], "modality": "rna", "line": "observed_outlier", "basis": ["rna_allelic_outlier"], "value": 1.0, "tier": "supporting", "assessable": true, "rationale": "A called allelic outlier of the proband in FAKE1 at the variant itself; the variant is scored 0.74 by SpliceAI.", "sources": [{"type": "file", "id": "outliers.tsv", "sha256": "78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4", "contract": "outliers/0.9", "published": null, "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999901\\tFAKE1\\tENSG99999999901\\t\\tallelic\\ttrue\\tpadj\\t0.05\\t0.8\\tGRCh38\\t1\\t1500250\\t1500250\\t\\t1-1500250-G-A\\t0.93\\taltRatio\\t2e-06\\t0.0004\\t\\t\\t\\t\\t\\t\\t\\t3\\t41\\tMAE\\tsynthetic", "locator": "RNA-PROBAND, FAKE1, allelic, called", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "candidates.tsv", "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09", "contract": "candidates/1.0", "published": null, "quote": "RNADEMO\\tHGNC:99999901\\tFAKE1\\tENSG99999999901\\tAD\\tGRCh38\\t1-1500250-G-A\\t0/1\\tsplice_region_variant\\tENST99999999901.1\\tc.250+5G>A\\tp.?\\t\\t0.74\\tsynthetic SpliceAI delta score", "locator": "FAKE1, 1-1500250-G-A, spliceai_score", "retrieved": "2026-12-06", "verified": true}], "producer": {"skill": "rna-evidence-linker", "version": "0.1.1", "model": null, "effort": null}, "call_cutoffs": [{"tag": "rna_allelic_outlier", "p_statistic": "padj", "p_at_most": 0.05, "effect_statistic": "altRatio", "effect_at_least": 0.8}]}
{"contract": "evidence-row/1.0", "evidence_id": "RNADEMO.rna-evidence-linker.74e230f35c8484da", "case_id": "RNADEMO", "gene_id": "HGNC:99999902", "gene_symbol": "FAKE2", "moi": "AR", "genome_build": "GRCh38", "variant_keys": ["2-2200500-CA-C"], "modality": "rna", "line": "observed_outlier", "basis": ["rna_expression_outlier"], "value": 1.0, "tier": "moderate", "assessable": true, "rationale": "A called expression outlier of the proband in FAKE2 (zScore -4.1), in the direction the variant's predicted effect gives; the variant is not scored for splicing.", "sources": [{"type": "file", "id": "outliers.tsv", "sha256": "78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4", "contract": "outliers/0.9", "published": null, "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999902\\tFAKE2\\tENSG99999999902\\t\\texpression\\ttrue\\tpadj\\t0.05\\t\\tGRCh38\\t\\t\\t\\t\\t\\t-4.1\\tzScore\\t1e-08\\t0.003\\t\\t\\t\\t\\t\\t37\\t35.2\\t\\t\\tOUTRIDER\\tsynthetic", "locator": "RNA-PROBAND, FAKE2, expression, called", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "candidates.tsv", "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09", "contract": "candidates/1.0", "published": null, "quote": "RNADEMO\\tHGNC:99999902\\tFAKE2\\tENSG99999999902\\tAR\\tGRCh38\\t2-2200500-CA-C\\t0/1\\tframeshift_truncation\\tENST99999999902.1\\tc.410del\\tp.(Gln137fs)\\t\\t\\t", "locator": "FAKE2, 2-2200500-CA-C, spliceai_score", "retrieved": "2026-12-06", "verified": true}], "producer": {"skill": "rna-evidence-linker", "version": "0.1.1", "model": null, "effort": null}, "call_cutoffs": [{"tag": "rna_expression_outlier", "p_statistic": "padj", "p_at_most": 0.05, "effect_statistic": "zScore", "effect_at_least": null}]}
{"contract": "evidence-row/1.0", "evidence_id": "RNADEMO.rna-evidence-linker.b2ff89d5d3dab848", "case_id": "RNADEMO", "gene_id": "HGNC:99999902", "gene_symbol": "FAKE2", "moi": "AR", "genome_build": "GRCh38", "variant_keys": ["2-2203000-G-T"], "modality": "rna", "line": "observed_outlier", "basis": ["rna_expression_outlier"], "value": 1.0, "tier": "moderate", "assessable": true, "rationale": "A called expression outlier of the proband in FAKE2 (zScore -4.1), in the direction the variant's predicted effect gives; the variant is scored 0.01 by SpliceAI.", "sources": [{"type": "file", "id": "outliers.tsv", "sha256": "78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4", "contract": "outliers/0.9", "published": null, "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999902\\tFAKE2\\tENSG99999999902\\t\\texpression\\ttrue\\tpadj\\t0.05\\t\\tGRCh38\\t\\t\\t\\t\\t\\t-4.1\\tzScore\\t1e-08\\t0.003\\t\\t\\t\\t\\t\\t37\\t35.2\\t\\t\\tOUTRIDER\\tsynthetic", "locator": "RNA-PROBAND, FAKE2, expression, called", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "candidates.tsv", "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09", "contract": "candidates/1.0", "published": null, "quote": "RNADEMO\\tHGNC:99999902\\tFAKE2\\tENSG99999999902\\tAR\\tGRCh38\\t2-2203000-G-T\\t0/1\\tstop_gained\\tENST99999999902.1\\tc.733G>T\\tp.(Glu245*)\\t\\t0.01\\tsynthetic SpliceAI delta score", "locator": "FAKE2, 2-2203000-G-T, spliceai_score", "retrieved": "2026-12-06", "verified": true}], "producer": {"skill": "rna-evidence-linker", "version": "0.1.1", "model": null, "effort": null}, "call_cutoffs": [{"tag": "rna_expression_outlier", "p_statistic": "padj", "p_at_most": 0.05, "effect_statistic": "zScore", "effect_at_least": null}]}
{"contract": "evidence-row/1.0", "evidence_id": "RNADEMO.rna-evidence-linker.3b6e81f34999849d", "case_id": "RNADEMO", "gene_id": "HGNC:99999903", "gene_symbol": "FAKE3", "moi": "AD", "genome_build": "GRCh38", "variant_keys": ["3-3300400-A-G"], "modality": "rna", "line": "observed_outlier", "basis": ["rna_no_outlier", "splice_prediction"], "value": -0.5, "tier": "moderate", "assessable": true, "rationale": "The proband's splicing of FAKE3 was tested at the junction 3:3300100-3300600, whose nearer end is 200 bases from the variant, with gene_split_reads 520, junction_total_counts 74, and nothing was called in the gene, although the variant's SpliceAI score of 0.45 is at or above 0.2.", "sources": [{"type": "file", "id": "outliers.tsv", "sha256": "78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4", "contract": "outliers/0.9", "published": null, "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999903\\tFAKE3\\tENSG99999999903\\t\\tsplicing\\tfalse\\tpadj_gene\\t0.1\\t0.3\\tGRCh38\\t3\\t3300100\\t3300600\\t-\\t\\t0.02\\tdeltaPsi\\t0.48\\t1.0\\t0.9\\t1.0\\t70\\t74\\t520\\t\\t\\t\\t\\tFRASER\\tsynthetic", "locator": "RNA-PROBAND, FAKE3, splicing, tested, not called", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "candidates.tsv", "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09", "contract": "candidates/1.0", "published": null, "quote": "RNADEMO\\tHGNC:99999903\\tFAKE3\\tENSG99999999903\\tAD\\tGRCh38\\t3-3300400-A-G\\t0/1\\tsplice_region_variant\\tENST99999999903.1\\tc.300-4A>G\\tp.?\\t\\t0.45\\tsynthetic SpliceAI delta score", "locator": "FAKE3, 3-3300400-A-G, spliceai_score", "retrieved": "2026-12-06", "verified": true}], "producer": {"skill": "rna-evidence-linker", "version": "0.1.1", "model": null, "effort": null}, "read_support": [{"statistic": "gene_split_reads", "scope": "gene", "cutoff": 100}, {"statistic": "junction_total_counts", "scope": "junction", "cutoff": 20}], "splice_cutoff": {"score_name": "spliceai_score", "cutoff": 0.2}}
{"contract": "evidence-row/1.0", "evidence_id": "RNADEMO.rna-evidence-linker.06af2048c0f2f2f4", "case_id": "RNADEMO", "gene_id": "HGNC:99999904", "gene_symbol": "FAKE4", "moi": "AD", "genome_build": "GRCh38", "variant_keys": ["4-4400300-T-C"], "modality": "rna", "line": "observed_outlier", "basis": [], "value": 0, "tier": null, "assessable": false, "rationale": "FAKE4 is not expressed in whole blood by the reference, so RNA from blood cannot test the variant.", "sources": [{"type": "file", "id": "blood_expression.tsv", "sha256": "8ebcae4f85a7d002c6c896d7837734f74332cdc04dafc89cff43427386dcdc66", "contract": "blood-expression/1.0", "published": null, "quote": "\\tHGNC:99999904\\tFAKE4\\tENSG99999999904\\tnot_expressed\\t0.2\\tsynthetic whole-blood reference\\tsynthetic-1\\t2026-12-06", "locator": "FAKE4, not_expressed", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "candidates.tsv", "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09", "contract": "candidates/1.0", "published": null, "quote": "RNADEMO\\tHGNC:99999904\\tFAKE4\\tENSG99999999904\\tAD\\tGRCh38\\t4-4400300-T-C\\t0/1\\tsplice_region_variant\\tENST99999999904.1\\tc.88+6T>C\\tp.?\\t\\t0.38\\tsynthetic SpliceAI delta score", "locator": "FAKE4, 4-4400300-T-C, spliceai_score", "retrieved": "2026-12-06", "verified": true}], "producer": {"skill": "rna-evidence-linker", "version": "0.1.1", "model": null, "effort": null}, "not_assessable_reason": "Gene not expressed in whole blood (blood_status not_expressed)."}
{"contract": "evidence-row/1.0", "evidence_id": "RNADEMO.rna-evidence-linker.f9ba43558953860c", "case_id": "RNADEMO", "gene_id": "HGNC:99999905", "gene_symbol": "FAKE5", "moi": "AR", "genome_build": "GRCh38", "variant_keys": ["5-5500200-G-A"], "modality": "rna", "line": "observed_outlier", "basis": [], "value": 0, "tier": null, "assessable": false, "rationale": "The proband's splicing test of FAKE5 has gene_split_reads 41, below the cut-off applied (gene_split_reads at least 100), and the variant is scored 0.03 by SpliceAI; the RNA says nothing either way.", "sources": [{"type": "file", "id": "outliers.tsv", "sha256": "78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4", "contract": "outliers/0.9", "published": null, "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999905\\tFAKE5\\tENSG99999999905\\t\\tsplicing\\tfalse\\tpadj_gene\\t0.1\\t0.3\\tGRCh38\\t5\\t5500000\\t5500500\\t+\\t\\t-0.02\\tdeltaPsi\\t0.9\\t1.0\\t0.95\\t1.0\\t3\\t5\\t41\\t\\t\\t\\t\\tFRASER\\tsynthetic", "locator": "RNA-PROBAND, FAKE5, splicing, tested, not called", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "candidates.tsv", "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09", "contract": "candidates/1.0", "published": null, "quote": "RNADEMO\\tHGNC:99999905\\tFAKE5\\tENSG99999999905\\tAR\\tGRCh38\\t5-5500200-G-A\\t1/1\\tmissense_variant\\t\\t\\t\\t\\t0.03\\tsynthetic SpliceAI delta score", "locator": "FAKE5, 5-5500200-G-A, spliceai_score", "retrieved": "2026-12-06", "verified": true}], "producer": {"skill": "rna-evidence-linker", "version": "0.1.1", "model": null, "effort": null}, "not_assessable_reason": "Gene below the read-support cut-off applied (gene_split_reads 41); not assessable is never evidence against."}
{"contract": "evidence-row/1.0", "evidence_id": "RNADEMO.rna-evidence-linker.c0ab16bf65dca050", "case_id": "RNADEMO", "gene_id": "HGNC:99999906", "gene_symbol": "FAKE6", "moi": "AD", "genome_build": "GRCh38", "variant_keys": ["6-6600700-C-T"], "modality": "rna", "line": "observed_outlier", "basis": ["rna_no_outlier"], "value": 0, "tier": null, "assessable": true, "rationale": "The proband's splicing of FAKE6 was tested with gene_split_reads 410 and nothing was called in the gene; the variant is not a splicing candidate: its SpliceAI score of 0.05 argues against a splice effect.", "sources": [], "producer": {"skill": "rna-evidence-linker", "version": "0.1.1", "model": null, "effort": null}, "read_support": [{"statistic": "gene_split_reads", "scope": "gene", "cutoff": 100}]}
{"contract": "evidence-row/1.0", "evidence_id": "RNADEMO.rna-evidence-linker.e90709cd4dc608fd", "case_id": "RNADEMO", "gene_id": "HGNC:99999906", "gene_symbol": "FAKE6", "moi": "AD", "genome_build": "GRCh38", "variant_keys": ["6-6640000-G-A"], "modality": "rna", "line": "observed_outlier", "basis": [], "value": 0, "tier": null, "assessable": false, "rationale": "The proband's splicing test of FAKE6 reports the junction 6:6600500-6601100, which has no end within 250 bases of the variant; splicing at the variant was not shown to be tested.", "sources": [{"type": "file", "id": "outliers.tsv", "sha256": "78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4", "contract": "outliers/0.9", "published": null, "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999906\\tFAKE6\\tENSG99999999906\\t\\tsplicing\\tfalse\\tpadj_gene\\t0.1\\t0.3\\tGRCh38\\t6\\t6600500\\t6601100\\t+\\t\\t0.0\\tdeltaPsi\\t0.97\\t1.0\\t0.99\\t1.0\\t40\\t44\\t410\\t\\t\\t\\t\\tFRASER\\tsynthetic", "locator": "RNA-PROBAND, FAKE6, splicing, tested, not called", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "candidates.tsv", "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09", "contract": "candidates/1.0", "published": null, "quote": "RNADEMO\\tHGNC:99999906\\tFAKE6\\tENSG99999999906\\tAD\\tGRCh38\\t6-6640000-G-A\\t0/1\\tsplice_region_variant\\tENST99999999906.1\\tc.512+3G>A\\tp.?\\t\\t0.31\\tsynthetic SpliceAI delta score", "locator": "FAKE6, 6-6640000-G-A, spliceai_score", "retrieved": "2026-12-06", "verified": true}], "producer": {"skill": "rna-evidence-linker", "version": "0.1.1", "model": null, "effort": null}, "not_assessable_reason": "No tested junction with an end within 250 bases of the variant; gene-level read support does not show splicing was tested at the variant."}
{"contract": "evidence-row/1.0", "evidence_id": "RNADEMO.rna-evidence-linker.c6f0997cdb02c643", "case_id": "RNADEMO", "gene_id": "HGNC:99999907", "gene_symbol": "FAKE7", "moi": "ANY", "genome_build": "GRCh38", "variant_keys": [], "modality": "rna", "line": "observed_outlier", "basis": [], "value": 0, "tier": null, "assessable": false, "rationale": "The candidate names no variant, and an RNA row that counts names exactly one; 1 called outlier line(s) of the proband name the gene or its junction, and no variant can be tied to them.", "sources": [{"type": "file", "id": "outliers.tsv", "sha256": "78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4", "contract": "outliers/0.9", "published": null, "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999907\\tFAKE7\\tENSG99999999907\\t\\texpression\\ttrue\\tpadj\\t0.05\\t\\tGRCh38\\t\\t\\t\\t\\t\\t-3.6\\tzScore\\t3e-07\\t0.002\\t\\t\\t\\t\\t\\t52\\t49.8\\t\\t\\tOUTRIDER\\tsynthetic", "locator": "RNA-PROBAND, FAKE7, expression, called", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "blood_expression.tsv", "sha256": "8ebcae4f85a7d002c6c896d7837734f74332cdc04dafc89cff43427386dcdc66", "contract": "blood-expression/1.0", "published": null, "quote": "\\tHGNC:99999907\\tFAKE7\\t\\tunknown\\t\\tsynthetic whole-blood reference\\tsynthetic-1\\t2026-12-06", "locator": "FAKE7, unknown", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "candidates.tsv", "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09", "contract": "candidates/1.0", "published": null, "quote": "RNADEMO\\tHGNC:99999907\\tFAKE7\\t\\tANY\\tGRCh38\\t\\t\\t\\t\\t\\t\\t\\t\\t", "locator": "FAKE7, no variant, spliceai_score", "retrieved": "2026-12-06", "verified": true}], "producer": {"skill": "rna-evidence-linker", "version": "0.1.1", "model": null, "effort": null}, "not_assessable_reason": "Candidate without a variant: RNA evidence is tied to one variant. The called outlier lines of the gene are cited by this row and listed in the report."}
{"contract": "evidence-row/1.0", "evidence_id": "RNADEMO.rna-evidence-linker.2934581615233080", "case_id": "RNADEMO", "gene_id": "HGNC:99999908", "gene_symbol": "FAKE8", "moi": "AD", "genome_build": "GRCh38", "variant_keys": ["8-8800100-A-T"], "modality": "rna", "line": "observed_outlier", "basis": [], "value": 0, "tier": null, "assessable": true, "rationale": "The proband has called splicing outlier(s) in FAKE8, none that fits the variant's position and predicted effect; nothing in the RNA bears on this variant.", "sources": [], "producer": {"skill": "rna-evidence-linker", "version": "0.1.1", "model": null, "effort": null}}
{"contract": "evidence-row/1.0", "evidence_id": "RNADEMO.rna-evidence-linker.aefc0b9f67205c38", "case_id": "RNADEMO", "gene_id": "HGNC:99999908", "gene_symbol": "FAKE8", "moi": "AD", "genome_build": "GRCh38", "variant_keys": ["8-8850120-C-T"], "modality": "rna", "line": "observed_outlier", "basis": ["rna_splicing_outlier"], "value": 0.5, "tier": "strong", "assessable": true, "rationale": "A called splicing outlier of the proband in FAKE8 at the junction 8:8850000-8851000, whose nearer end is 120 bases from the variant; the variant is not scored for splicing and no splice effect is predicted, so the fit is on position alone.", "sources": [{"type": "file", "id": "outliers.tsv", "sha256": "78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4", "contract": "outliers/0.9", "published": null, "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999908\\tFAKE8\\tENSG99999999908\\t\\tsplicing\\ttrue\\tpadj_gene\\t0.1\\t0.3\\tGRCh38\\t8\\t8850000\\t8851000\\t+\\t\\t0.5\\tdeltaPsi\\t4e-07\\t0.0004\\t6e-07\\t0.001\\t33\\t40\\t290\\t\\t\\t\\t\\tFRASER\\tsynthetic", "locator": "RNA-PROBAND, FAKE8, splicing, called", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "candidates.tsv", "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09", "contract": "candidates/1.0", "published": null, "quote": "RNADEMO\\tHGNC:99999908\\tFAKE8\\tENSG99999999908\\tAD\\tGRCh38\\t8-8850120-C-T\\t0/1\\tmissense_variant\\t\\t\\t\\t\\t\\t", "locator": "FAKE8, 8-8850120-C-T, spliceai_score", "retrieved": "2026-12-06", "verified": true}], "producer": {"skill": "rna-evidence-linker", "version": "0.1.1", "model": null, "effort": null}, "call_cutoffs": [{"tag": "rna_splicing_outlier", "p_statistic": "padj_gene", "p_at_most": 0.1, "effect_statistic": "deltaPsi", "effect_at_least": 0.3}]}
""", 'report.md': """\
# RNA evidence linker report

**Inputs**: `outliers.tsv` (outliers/0.9), `candidates.tsv` (candidates/1.0), `blood_expression.tsv` (blood-expression/1.0)  \n\
**Skill version**: 0.1.1  \n\
**Rows written**: 12 on the RNA line (`evidence.jsonl`, evidence-row/1.0)

| Outcome | Rows | Meaning |
|---|---|---|
| evidence for | 5 | A called outlier of the proband fits the variant (a splicing outlier: full value with position and predicted effect, part of it with one) |
| evidence against | 1 | A splicing candidate, a tested junction with reads and an end at the variant, enough reads over the gene, nothing called in the gene |
| assessed, nothing | 2 | The RNA was read and bears on nothing for this variant (value 0) |
| not assessable | 4 | The RNA cannot say anything for this variant (value 0, never negative) |

## Rows

| Gene | Mode | Variant | Splice prediction | Blood | Outcome | Observation | Value | Tier | Reason |
|---|---|---|---|---|---|---|---|---|---|
| FAKE1 (HGNC:99999901) | AD | 1-1500250-G-A | candidate | expressed | positive | splicing | 1 | strong | called_splicing |
| FAKE1 (HGNC:99999901) | AD | 1-1500250-G-A | candidate | expressed | positive | allelic | 1 | supporting | called_allelic |
| FAKE2 (HGNC:99999902) | AR | 2-2200500-CA-C | not_scored | expressed | positive | expression | 1 | moderate | called_expression |
| FAKE2 (HGNC:99999902) | AR | 2-2203000-G-T | argues_against | expressed | positive | expression | 1 | moderate | called_expression |
| FAKE3 (HGNC:99999903) | AD | 3-3300400-A-G | candidate | expressed | negative | - | -0.5 | moderate | covered_no_outlier_predicted |
| FAKE4 (HGNC:99999904) | AD | 4-4400300-T-C | candidate | not_expressed | not_assessable | - | 0 | - | not_expressed |
| FAKE5 (HGNC:99999905) | AR | 5-5500200-G-A | argues_against | expressed | not_assessable | - | 0 | - | under_covered |
| FAKE6 (HGNC:99999906) | AD | 6-6600700-C-T | argues_against | expressed | no_effect | - | 0 | - | covered_no_outlier |
| FAKE6 (HGNC:99999906) | AD | 6-6640000-G-A | candidate | expressed | not_assessable | - | 0 | - | junction_not_near |
| FAKE7 (HGNC:99999907) | ANY | - | - | unknown | not_assessable | - | 0 | - | no_variant |
| FAKE8 (HGNC:99999908) | AD | 8-8800100-A-T | not_scored | expressed | no_effect | - | 0 | - | called_not_fitting |
| FAKE8 (HGNC:99999908) | AD | 8-8850120-C-T | not_scored | expressed | positive | splicing | 0.5 | strong | called_splicing_position_only |

## Called outliers that no row counts

Called outlier lines of the proband that a row of value 0 looked at: a call in the gene of a candidate without a variant, a call that does not fit the variant, one that cannot be compared with it, or one that names the gene under another name or at its junction. None of them counts; each is cited or traced in `tables/rna_links.tsv`.

| Gene | Variant | Reason | Sample | Kind | Where | Effect | Adjusted p | Called at | Gene on the line |
|---|---|---|---|---|---|---|---|---|---|
| FAKE7 (HGNC:99999907) | - | no_variant | RNA-PROBAND | expression | - | zScore -3.6 | 0.002 | padj at most 0.05 | FAKE7 |
| FAKE8 (HGNC:99999908) | 8-8800100-A-T | called_not_fitting | RNA-PROBAND | splicing | 8:8850000-8851000 | deltaPsi 0.5 | 0.001 | padj_gene at most 0.1, absolute effect at least 0.3 | FAKE8 |

## Cut-offs applied

- Splicing candidate: spliceai_score at least 0.2; at most 0.1 argues against (PLAN.md 5.2, Walker 2023).
- Read support before 'tested, nothing called' counts against: gene_split_reads at least 100 (gene level), junction_total_counts at least 20 (junction level), all on one line (project prior).
- A variant is at a junction when it lies within 250 bases of the junction's first or last base (project prior); evidence against needs such a tested junction, and never rests on a junction longer than 100000 bases.
- A called splicing outlier counts 1 with a junction end at the variant and a predicted splice effect, 0.5 on position alone, 0.5 for a variant with a predicted splice effect inside a junction of at most 100000 bases, and nothing otherwise (project prior).
- No blood measurement for a gene: the proband's own reads decide; `not_expressed` always makes the gene not assessable.
- Whether a line is a called outlier is the outlier table's own call, with the cut-offs each line records; positive rows copy them into `call_cutoffs`.

## Limits

- `outliers/0.9` is provisional: its gene-level read count (`gene_split_reads`) has not yet been computed on real data, so evidence against rests on a column no real run has filled.
- Blood RNA cannot show splicing or expression specific to another tissue: a not-assessable or zero row is no statement about the variant.
- A tested junction at the variant is checked from the one junction a splicing line reports; other junctions of the gene are not seen.
- Rows that cite different lines of the outlier table for what may be one event (an expression and an allelic outlier at one variant, lines of two proband samples, two uncalled splicing lines of one gene) are not merged here.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "rna-evidence-linker",
  "version": "0.1.1",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "sha256:78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4",
  "datasets": [],
  "summary": {
    "n_rows": 12,
    "n_candidates": 11,
    "outcomes": {
      "positive": 5,
      "negative": 1,
      "no_effect": 2,
      "not_assessable": 4
    },
    "contracts": {
      "outliers": "outliers/0.9",
      "candidates": "candidates/1.0",
      "blood": "blood-expression/1.0",
      "evidence": "evidence-row/1.0"
    },
    "provisional_contracts": [
      "outliers/0.9"
    ],
    "warnings": []
  },
  "data": {
    "inputs": {
      "outliers": "outliers.tsv",
      "candidates": "candidates.tsv",
      "blood": "blood_expression.tsv"
    },
    "retrieved": "2026-12-06",
    "defaults": {
      "splice_candidate_min": 0.2,
      "splice_against_max": 0.1,
      "read_support": [
        {
          "statistic": "gene_split_reads",
          "cutoff": 100
        },
        {
          "statistic": "junction_total_counts",
          "cutoff": 20
        }
      ],
      "junction_flank_bp": 250,
      "junction_max_span_bp": 100000,
      "against_requires_nearby_junction": true,
      "against_when_blood_unknown": true,
      "positive": {
        "splicing": {
          "tier": "strong",
          "value": 1.0,
          "value_position_only": 0.5,
          "value_inside_junction": 0.5
        },
        "expression": {
          "value": 1.0,
          "tier": "moderate"
        },
        "allelic": {
          "value": 1.0,
          "tier": "supporting"
        }
      },
      "splice_effect_consequences": [
        "exon_loss_variant",
        "splice_acceptor_variant",
        "splice_donor_variant"
      ],
      "negative": {
        "value": -0.5,
        "tier": "moderate"
      },
      "tier_caps": {
        "for": "strong",
        "against": "moderate",
        "order": [
          "supporting",
          "moderate",
          "strong",
          "very_strong"
        ]
      },
      "expression_down_consequences": [
        "exon_loss_variant",
        "feature_truncation",
        "frameshift_elongation",
        "frameshift_truncation",
        "frameshift_variant",
        "splice_acceptor_variant",
        "splice_donor_variant",
        "start_lost",
        "stop_gained",
        "transcript_ablation"
      ],
      "expression_up_consequences": [
        "direct_tandem_duplication",
        "transcript_amplification"
      ],
      "expression_down_symbolic": [
        "<DEL>"
      ],
      "expression_up_symbolic": [
        "<DUP>"
      ],
      "demo_retrieved": "2026-12-06"
    },
    "rows": [
      {
        "evidence_id": "RNADEMO.rna-evidence-linker.08ba4b882db0eb86",
        "case_id": "RNADEMO",
        "gene_id": "HGNC:99999901",
        "gene_symbol": "FAKE1",
        "moi": "AD",
        "variant_key": "1-1500250-G-A",
        "outcome": "positive",
        "reason": "called_splicing",
        "observation": "splicing",
        "value": 1.0,
        "tier": "strong",
        "splice_class": "candidate",
        "blood_status": "expressed",
        "called_not_counted": [],
        "looked_at": [
          {
            "id": "outliers.tsv",
            "sha256": "78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4",
            "locator": "RNA-PROBAND, FAKE1, splicing, called",
            "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999901\\tFAKE1\\tENSG99999999901\\t\\tsplicing\\ttrue\\tpadj_gene\\t0.1\\t0.3\\tGRCh38\\t1\\t1500100\\t1500900\\t+\\t\\t-0.42\\tdeltaPsi\\t1.2e-07\\t3.1e-05\\t2.4e-07\\t6e-05\\t18\\t96\\t640\\t\\t\\t\\t\\tFRASER\\tsynthetic"
          },
          {
            "id": "candidates.tsv",
            "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09",
            "locator": "FAKE1, 1-1500250-G-A, spliceai_score",
            "quote": "RNADEMO\\tHGNC:99999901\\tFAKE1\\tENSG99999999901\\tAD\\tGRCh38\\t1-1500250-G-A\\t0/1\\tsplice_region_variant\\tENST99999999901.1\\tc.250+5G>A\\tp.?\\t\\t0.74\\tsynthetic SpliceAI delta score"
          }
        ]
      },
      {
        "evidence_id": "RNADEMO.rna-evidence-linker.1d0f5178c68bfbac",
        "case_id": "RNADEMO",
        "gene_id": "HGNC:99999901",
        "gene_symbol": "FAKE1",
        "moi": "AD",
        "variant_key": "1-1500250-G-A",
        "outcome": "positive",
        "reason": "called_allelic",
        "observation": "allelic",
        "value": 1.0,
        "tier": "supporting",
        "splice_class": "candidate",
        "blood_status": "expressed",
        "called_not_counted": [],
        "looked_at": [
          {
            "id": "outliers.tsv",
            "sha256": "78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4",
            "locator": "RNA-PROBAND, FAKE1, allelic, called",
            "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999901\\tFAKE1\\tENSG99999999901\\t\\tallelic\\ttrue\\tpadj\\t0.05\\t0.8\\tGRCh38\\t1\\t1500250\\t1500250\\t\\t1-1500250-G-A\\t0.93\\taltRatio\\t2e-06\\t0.0004\\t\\t\\t\\t\\t\\t\\t\\t3\\t41\\tMAE\\tsynthetic"
          },
          {
            "id": "candidates.tsv",
            "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09",
            "locator": "FAKE1, 1-1500250-G-A, spliceai_score",
            "quote": "RNADEMO\\tHGNC:99999901\\tFAKE1\\tENSG99999999901\\tAD\\tGRCh38\\t1-1500250-G-A\\t0/1\\tsplice_region_variant\\tENST99999999901.1\\tc.250+5G>A\\tp.?\\t\\t0.74\\tsynthetic SpliceAI delta score"
          }
        ]
      },
      {
        "evidence_id": "RNADEMO.rna-evidence-linker.74e230f35c8484da",
        "case_id": "RNADEMO",
        "gene_id": "HGNC:99999902",
        "gene_symbol": "FAKE2",
        "moi": "AR",
        "variant_key": "2-2200500-CA-C",
        "outcome": "positive",
        "reason": "called_expression",
        "observation": "expression",
        "value": 1.0,
        "tier": "moderate",
        "splice_class": "not_scored",
        "blood_status": "expressed",
        "called_not_counted": [],
        "looked_at": [
          {
            "id": "outliers.tsv",
            "sha256": "78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4",
            "locator": "RNA-PROBAND, FAKE2, expression, called",
            "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999902\\tFAKE2\\tENSG99999999902\\t\\texpression\\ttrue\\tpadj\\t0.05\\t\\tGRCh38\\t\\t\\t\\t\\t\\t-4.1\\tzScore\\t1e-08\\t0.003\\t\\t\\t\\t\\t\\t37\\t35.2\\t\\t\\tOUTRIDER\\tsynthetic"
          },
          {
            "id": "candidates.tsv",
            "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09",
            "locator": "FAKE2, 2-2200500-CA-C, spliceai_score",
            "quote": "RNADEMO\\tHGNC:99999902\\tFAKE2\\tENSG99999999902\\tAR\\tGRCh38\\t2-2200500-CA-C\\t0/1\\tframeshift_truncation\\tENST99999999902.1\\tc.410del\\tp.(Gln137fs)\\t\\t\\t"
          }
        ]
      },
      {
        "evidence_id": "RNADEMO.rna-evidence-linker.b2ff89d5d3dab848",
        "case_id": "RNADEMO",
        "gene_id": "HGNC:99999902",
        "gene_symbol": "FAKE2",
        "moi": "AR",
        "variant_key": "2-2203000-G-T",
        "outcome": "positive",
        "reason": "called_expression",
        "observation": "expression",
        "value": 1.0,
        "tier": "moderate",
        "splice_class": "argues_against",
        "blood_status": "expressed",
        "called_not_counted": [],
        "looked_at": [
          {
            "id": "outliers.tsv",
            "sha256": "78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4",
            "locator": "RNA-PROBAND, FAKE2, expression, called",
            "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999902\\tFAKE2\\tENSG99999999902\\t\\texpression\\ttrue\\tpadj\\t0.05\\t\\tGRCh38\\t\\t\\t\\t\\t\\t-4.1\\tzScore\\t1e-08\\t0.003\\t\\t\\t\\t\\t\\t37\\t35.2\\t\\t\\tOUTRIDER\\tsynthetic"
          },
          {
            "id": "candidates.tsv",
            "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09",
            "locator": "FAKE2, 2-2203000-G-T, spliceai_score",
            "quote": "RNADEMO\\tHGNC:99999902\\tFAKE2\\tENSG99999999902\\tAR\\tGRCh38\\t2-2203000-G-T\\t0/1\\tstop_gained\\tENST99999999902.1\\tc.733G>T\\tp.(Glu245*)\\t\\t0.01\\tsynthetic SpliceAI delta score"
          }
        ]
      },
      {
        "evidence_id": "RNADEMO.rna-evidence-linker.3b6e81f34999849d",
        "case_id": "RNADEMO",
        "gene_id": "HGNC:99999903",
        "gene_symbol": "FAKE3",
        "moi": "AD",
        "variant_key": "3-3300400-A-G",
        "outcome": "negative",
        "reason": "covered_no_outlier_predicted",
        "observation": "",
        "value": -0.5,
        "tier": "moderate",
        "splice_class": "candidate",
        "blood_status": "expressed",
        "called_not_counted": [],
        "looked_at": [
          {
            "id": "outliers.tsv",
            "sha256": "78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4",
            "locator": "RNA-PROBAND, FAKE3, splicing, tested, not called",
            "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999903\\tFAKE3\\tENSG99999999903\\t\\tsplicing\\tfalse\\tpadj_gene\\t0.1\\t0.3\\tGRCh38\\t3\\t3300100\\t3300600\\t-\\t\\t0.02\\tdeltaPsi\\t0.48\\t1.0\\t0.9\\t1.0\\t70\\t74\\t520\\t\\t\\t\\t\\tFRASER\\tsynthetic"
          },
          {
            "id": "candidates.tsv",
            "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09",
            "locator": "FAKE3, 3-3300400-A-G, spliceai_score",
            "quote": "RNADEMO\\tHGNC:99999903\\tFAKE3\\tENSG99999999903\\tAD\\tGRCh38\\t3-3300400-A-G\\t0/1\\tsplice_region_variant\\tENST99999999903.1\\tc.300-4A>G\\tp.?\\t\\t0.45\\tsynthetic SpliceAI delta score"
          }
        ]
      },
      {
        "evidence_id": "RNADEMO.rna-evidence-linker.06af2048c0f2f2f4",
        "case_id": "RNADEMO",
        "gene_id": "HGNC:99999904",
        "gene_symbol": "FAKE4",
        "moi": "AD",
        "variant_key": "4-4400300-T-C",
        "outcome": "not_assessable",
        "reason": "not_expressed",
        "observation": "",
        "value": 0,
        "tier": "",
        "splice_class": "candidate",
        "blood_status": "not_expressed",
        "called_not_counted": [],
        "looked_at": [
          {
            "id": "blood_expression.tsv",
            "sha256": "8ebcae4f85a7d002c6c896d7837734f74332cdc04dafc89cff43427386dcdc66",
            "locator": "FAKE4, not_expressed",
            "quote": "\\tHGNC:99999904\\tFAKE4\\tENSG99999999904\\tnot_expressed\\t0.2\\tsynthetic whole-blood reference\\tsynthetic-1\\t2026-12-06"
          },
          {
            "id": "candidates.tsv",
            "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09",
            "locator": "FAKE4, 4-4400300-T-C, spliceai_score",
            "quote": "RNADEMO\\tHGNC:99999904\\tFAKE4\\tENSG99999999904\\tAD\\tGRCh38\\t4-4400300-T-C\\t0/1\\tsplice_region_variant\\tENST99999999904.1\\tc.88+6T>C\\tp.?\\t\\t0.38\\tsynthetic SpliceAI delta score"
          }
        ]
      },
      {
        "evidence_id": "RNADEMO.rna-evidence-linker.f9ba43558953860c",
        "case_id": "RNADEMO",
        "gene_id": "HGNC:99999905",
        "gene_symbol": "FAKE5",
        "moi": "AR",
        "variant_key": "5-5500200-G-A",
        "outcome": "not_assessable",
        "reason": "under_covered",
        "observation": "",
        "value": 0,
        "tier": "",
        "splice_class": "argues_against",
        "blood_status": "expressed",
        "called_not_counted": [],
        "looked_at": [
          {
            "id": "outliers.tsv",
            "sha256": "78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4",
            "locator": "RNA-PROBAND, FAKE5, splicing, tested, not called",
            "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999905\\tFAKE5\\tENSG99999999905\\t\\tsplicing\\tfalse\\tpadj_gene\\t0.1\\t0.3\\tGRCh38\\t5\\t5500000\\t5500500\\t+\\t\\t-0.02\\tdeltaPsi\\t0.9\\t1.0\\t0.95\\t1.0\\t3\\t5\\t41\\t\\t\\t\\t\\tFRASER\\tsynthetic"
          },
          {
            "id": "candidates.tsv",
            "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09",
            "locator": "FAKE5, 5-5500200-G-A, spliceai_score",
            "quote": "RNADEMO\\tHGNC:99999905\\tFAKE5\\tENSG99999999905\\tAR\\tGRCh38\\t5-5500200-G-A\\t1/1\\tmissense_variant\\t\\t\\t\\t\\t0.03\\tsynthetic SpliceAI delta score"
          }
        ]
      },
      {
        "evidence_id": "RNADEMO.rna-evidence-linker.c0ab16bf65dca050",
        "case_id": "RNADEMO",
        "gene_id": "HGNC:99999906",
        "gene_symbol": "FAKE6",
        "moi": "AD",
        "variant_key": "6-6600700-C-T",
        "outcome": "no_effect",
        "reason": "covered_no_outlier",
        "observation": "",
        "value": 0,
        "tier": "",
        "splice_class": "argues_against",
        "blood_status": "expressed",
        "called_not_counted": [],
        "looked_at": [
          {
            "id": "outliers.tsv",
            "sha256": "78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4",
            "locator": "RNA-PROBAND, FAKE6, splicing, tested, not called",
            "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999906\\tFAKE6\\tENSG99999999906\\t\\tsplicing\\tfalse\\tpadj_gene\\t0.1\\t0.3\\tGRCh38\\t6\\t6600500\\t6601100\\t+\\t\\t0.0\\tdeltaPsi\\t0.97\\t1.0\\t0.99\\t1.0\\t40\\t44\\t410\\t\\t\\t\\t\\tFRASER\\tsynthetic"
          },
          {
            "id": "candidates.tsv",
            "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09",
            "locator": "FAKE6, 6-6600700-C-T, spliceai_score",
            "quote": "RNADEMO\\tHGNC:99999906\\tFAKE6\\tENSG99999999906\\tAD\\tGRCh38\\t6-6600700-C-T\\t0/1\\tmissense_variant\\t\\t\\t\\t\\t0.05\\tsynthetic SpliceAI delta score"
          }
        ]
      },
      {
        "evidence_id": "RNADEMO.rna-evidence-linker.e90709cd4dc608fd",
        "case_id": "RNADEMO",
        "gene_id": "HGNC:99999906",
        "gene_symbol": "FAKE6",
        "moi": "AD",
        "variant_key": "6-6640000-G-A",
        "outcome": "not_assessable",
        "reason": "junction_not_near",
        "observation": "",
        "value": 0,
        "tier": "",
        "splice_class": "candidate",
        "blood_status": "expressed",
        "called_not_counted": [],
        "looked_at": [
          {
            "id": "outliers.tsv",
            "sha256": "78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4",
            "locator": "RNA-PROBAND, FAKE6, splicing, tested, not called",
            "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999906\\tFAKE6\\tENSG99999999906\\t\\tsplicing\\tfalse\\tpadj_gene\\t0.1\\t0.3\\tGRCh38\\t6\\t6600500\\t6601100\\t+\\t\\t0.0\\tdeltaPsi\\t0.97\\t1.0\\t0.99\\t1.0\\t40\\t44\\t410\\t\\t\\t\\t\\tFRASER\\tsynthetic"
          },
          {
            "id": "candidates.tsv",
            "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09",
            "locator": "FAKE6, 6-6640000-G-A, spliceai_score",
            "quote": "RNADEMO\\tHGNC:99999906\\tFAKE6\\tENSG99999999906\\tAD\\tGRCh38\\t6-6640000-G-A\\t0/1\\tsplice_region_variant\\tENST99999999906.1\\tc.512+3G>A\\tp.?\\t\\t0.31\\tsynthetic SpliceAI delta score"
          }
        ]
      },
      {
        "evidence_id": "RNADEMO.rna-evidence-linker.c6f0997cdb02c643",
        "case_id": "RNADEMO",
        "gene_id": "HGNC:99999907",
        "gene_symbol": "FAKE7",
        "moi": "ANY",
        "variant_key": "",
        "outcome": "not_assessable",
        "reason": "no_variant",
        "observation": "",
        "value": 0,
        "tier": "",
        "splice_class": "",
        "blood_status": "unknown",
        "called_not_counted": [
          {
            "sample_id": "RNA-PROBAND",
            "outlier_type": "expression",
            "gene_symbol": "FAKE7",
            "gene_id": "HGNC:99999907",
            "where": "",
            "effect": "zScore -3.6",
            "padj_used": "padj",
            "padj": 0.002,
            "padj_cutoff": 0.05,
            "effect_cutoff": null
          }
        ],
        "looked_at": [
          {
            "id": "outliers.tsv",
            "sha256": "78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4",
            "locator": "RNA-PROBAND, FAKE7, expression, called",
            "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999907\\tFAKE7\\tENSG99999999907\\t\\texpression\\ttrue\\tpadj\\t0.05\\t\\tGRCh38\\t\\t\\t\\t\\t\\t-3.6\\tzScore\\t3e-07\\t0.002\\t\\t\\t\\t\\t\\t52\\t49.8\\t\\t\\tOUTRIDER\\tsynthetic"
          },
          {
            "id": "blood_expression.tsv",
            "sha256": "8ebcae4f85a7d002c6c896d7837734f74332cdc04dafc89cff43427386dcdc66",
            "locator": "FAKE7, unknown",
            "quote": "\\tHGNC:99999907\\tFAKE7\\t\\tunknown\\t\\tsynthetic whole-blood reference\\tsynthetic-1\\t2026-12-06"
          },
          {
            "id": "candidates.tsv",
            "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09",
            "locator": "FAKE7, no variant, spliceai_score",
            "quote": "RNADEMO\\tHGNC:99999907\\tFAKE7\\t\\tANY\\tGRCh38\\t\\t\\t\\t\\t\\t\\t\\t\\t"
          }
        ]
      },
      {
        "evidence_id": "RNADEMO.rna-evidence-linker.2934581615233080",
        "case_id": "RNADEMO",
        "gene_id": "HGNC:99999908",
        "gene_symbol": "FAKE8",
        "moi": "AD",
        "variant_key": "8-8800100-A-T",
        "outcome": "no_effect",
        "reason": "called_not_fitting",
        "observation": "",
        "value": 0,
        "tier": "",
        "splice_class": "not_scored",
        "blood_status": "expressed",
        "called_not_counted": [
          {
            "sample_id": "RNA-PROBAND",
            "outlier_type": "splicing",
            "gene_symbol": "FAKE8",
            "gene_id": "HGNC:99999908",
            "where": "8:8850000-8851000",
            "effect": "deltaPsi 0.5",
            "padj_used": "padj_gene",
            "padj": 0.001,
            "padj_cutoff": 0.1,
            "effect_cutoff": 0.3
          }
        ],
        "looked_at": [
          {
            "id": "outliers.tsv",
            "sha256": "78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4",
            "locator": "RNA-PROBAND, FAKE8, splicing, called",
            "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999908\\tFAKE8\\tENSG99999999908\\t\\tsplicing\\ttrue\\tpadj_gene\\t0.1\\t0.3\\tGRCh38\\t8\\t8850000\\t8851000\\t+\\t\\t0.5\\tdeltaPsi\\t4e-07\\t0.0004\\t6e-07\\t0.001\\t33\\t40\\t290\\t\\t\\t\\t\\tFRASER\\tsynthetic"
          },
          {
            "id": "candidates.tsv",
            "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09",
            "locator": "FAKE8, 8-8800100-A-T, spliceai_score",
            "quote": "RNADEMO\\tHGNC:99999908\\tFAKE8\\tENSG99999999908\\tAD\\tGRCh38\\t8-8800100-A-T\\t0/1\\tmissense_variant\\t\\t\\t\\t\\t\\t"
          }
        ]
      },
      {
        "evidence_id": "RNADEMO.rna-evidence-linker.aefc0b9f67205c38",
        "case_id": "RNADEMO",
        "gene_id": "HGNC:99999908",
        "gene_symbol": "FAKE8",
        "moi": "AD",
        "variant_key": "8-8850120-C-T",
        "outcome": "positive",
        "reason": "called_splicing_position_only",
        "observation": "splicing",
        "value": 0.5,
        "tier": "strong",
        "splice_class": "not_scored",
        "blood_status": "expressed",
        "called_not_counted": [],
        "looked_at": [
          {
            "id": "outliers.tsv",
            "sha256": "78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4",
            "locator": "RNA-PROBAND, FAKE8, splicing, called",
            "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999908\\tFAKE8\\tENSG99999999908\\t\\tsplicing\\ttrue\\tpadj_gene\\t0.1\\t0.3\\tGRCh38\\t8\\t8850000\\t8851000\\t+\\t\\t0.5\\tdeltaPsi\\t4e-07\\t0.0004\\t6e-07\\t0.001\\t33\\t40\\t290\\t\\t\\t\\t\\tFRASER\\tsynthetic"
          },
          {
            "id": "candidates.tsv",
            "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09",
            "locator": "FAKE8, 8-8850120-C-T, spliceai_score",
            "quote": "RNADEMO\\tHGNC:99999908\\tFAKE8\\tENSG99999999908\\tAD\\tGRCh38\\t8-8850120-C-T\\t0/1\\tmissense_variant\\t\\t\\t\\t\\t\\t"
          }
        ]
      }
    ]
  }
}\
""", 'tables/rna_links.tsv': """\
evidence_id	case_id	gene_id	gene_symbol	moi	variant_key	outcome	reason	observation	value	tier	splice_class	blood_status	n_called_not_counted	looked_at
RNADEMO.rna-evidence-linker.08ba4b882db0eb86	RNADEMO	HGNC:99999901	FAKE1	AD	1-1500250-G-A	positive	called_splicing	splicing	1.0	strong	candidate	expressed	0	[{"id":"outliers.tsv","sha256":"78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4","locator":"RNA-PROBAND, FAKE1, splicing, called","quote":"RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999901\\tFAKE1\\tENSG99999999901\\t\\tsplicing\\ttrue\\tpadj_gene\\t0.1\\t0.3\\tGRCh38\\t1\\t1500100\\t1500900\\t+\\t\\t-0.42\\tdeltaPsi\\t1.2e-07\\t3.1e-05\\t2.4e-07\\t6e-05\\t18\\t96\\t640\\t\\t\\t\\t\\tFRASER\\tsynthetic"},{"id":"candidates.tsv","sha256":"62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09","locator":"FAKE1, 1-1500250-G-A, spliceai_score","quote":"RNADEMO\\tHGNC:99999901\\tFAKE1\\tENSG99999999901\\tAD\\tGRCh38\\t1-1500250-G-A\\t0/1\\tsplice_region_variant\\tENST99999999901.1\\tc.250+5G>A\\tp.?\\t\\t0.74\\tsynthetic SpliceAI delta score"}]
RNADEMO.rna-evidence-linker.1d0f5178c68bfbac	RNADEMO	HGNC:99999901	FAKE1	AD	1-1500250-G-A	positive	called_allelic	allelic	1.0	supporting	candidate	expressed	0	[{"id":"outliers.tsv","sha256":"78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4","locator":"RNA-PROBAND, FAKE1, allelic, called","quote":"RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999901\\tFAKE1\\tENSG99999999901\\t\\tallelic\\ttrue\\tpadj\\t0.05\\t0.8\\tGRCh38\\t1\\t1500250\\t1500250\\t\\t1-1500250-G-A\\t0.93\\taltRatio\\t2e-06\\t0.0004\\t\\t\\t\\t\\t\\t\\t\\t3\\t41\\tMAE\\tsynthetic"},{"id":"candidates.tsv","sha256":"62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09","locator":"FAKE1, 1-1500250-G-A, spliceai_score","quote":"RNADEMO\\tHGNC:99999901\\tFAKE1\\tENSG99999999901\\tAD\\tGRCh38\\t1-1500250-G-A\\t0/1\\tsplice_region_variant\\tENST99999999901.1\\tc.250+5G>A\\tp.?\\t\\t0.74\\tsynthetic SpliceAI delta score"}]
RNADEMO.rna-evidence-linker.74e230f35c8484da	RNADEMO	HGNC:99999902	FAKE2	AR	2-2200500-CA-C	positive	called_expression	expression	1.0	moderate	not_scored	expressed	0	[{"id":"outliers.tsv","sha256":"78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4","locator":"RNA-PROBAND, FAKE2, expression, called","quote":"RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999902\\tFAKE2\\tENSG99999999902\\t\\texpression\\ttrue\\tpadj\\t0.05\\t\\tGRCh38\\t\\t\\t\\t\\t\\t-4.1\\tzScore\\t1e-08\\t0.003\\t\\t\\t\\t\\t\\t37\\t35.2\\t\\t\\tOUTRIDER\\tsynthetic"},{"id":"candidates.tsv","sha256":"62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09","locator":"FAKE2, 2-2200500-CA-C, spliceai_score","quote":"RNADEMO\\tHGNC:99999902\\tFAKE2\\tENSG99999999902\\tAR\\tGRCh38\\t2-2200500-CA-C\\t0/1\\tframeshift_truncation\\tENST99999999902.1\\tc.410del\\tp.(Gln137fs)\\t\\t\\t"}]
RNADEMO.rna-evidence-linker.b2ff89d5d3dab848	RNADEMO	HGNC:99999902	FAKE2	AR	2-2203000-G-T	positive	called_expression	expression	1.0	moderate	argues_against	expressed	0	[{"id":"outliers.tsv","sha256":"78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4","locator":"RNA-PROBAND, FAKE2, expression, called","quote":"RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999902\\tFAKE2\\tENSG99999999902\\t\\texpression\\ttrue\\tpadj\\t0.05\\t\\tGRCh38\\t\\t\\t\\t\\t\\t-4.1\\tzScore\\t1e-08\\t0.003\\t\\t\\t\\t\\t\\t37\\t35.2\\t\\t\\tOUTRIDER\\tsynthetic"},{"id":"candidates.tsv","sha256":"62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09","locator":"FAKE2, 2-2203000-G-T, spliceai_score","quote":"RNADEMO\\tHGNC:99999902\\tFAKE2\\tENSG99999999902\\tAR\\tGRCh38\\t2-2203000-G-T\\t0/1\\tstop_gained\\tENST99999999902.1\\tc.733G>T\\tp.(Glu245*)\\t\\t0.01\\tsynthetic SpliceAI delta score"}]
RNADEMO.rna-evidence-linker.3b6e81f34999849d	RNADEMO	HGNC:99999903	FAKE3	AD	3-3300400-A-G	negative	covered_no_outlier_predicted		-0.5	moderate	candidate	expressed	0	[{"id":"outliers.tsv","sha256":"78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4","locator":"RNA-PROBAND, FAKE3, splicing, tested, not called","quote":"RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999903\\tFAKE3\\tENSG99999999903\\t\\tsplicing\\tfalse\\tpadj_gene\\t0.1\\t0.3\\tGRCh38\\t3\\t3300100\\t3300600\\t-\\t\\t0.02\\tdeltaPsi\\t0.48\\t1.0\\t0.9\\t1.0\\t70\\t74\\t520\\t\\t\\t\\t\\tFRASER\\tsynthetic"},{"id":"candidates.tsv","sha256":"62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09","locator":"FAKE3, 3-3300400-A-G, spliceai_score","quote":"RNADEMO\\tHGNC:99999903\\tFAKE3\\tENSG99999999903\\tAD\\tGRCh38\\t3-3300400-A-G\\t0/1\\tsplice_region_variant\\tENST99999999903.1\\tc.300-4A>G\\tp.?\\t\\t0.45\\tsynthetic SpliceAI delta score"}]
RNADEMO.rna-evidence-linker.06af2048c0f2f2f4	RNADEMO	HGNC:99999904	FAKE4	AD	4-4400300-T-C	not_assessable	not_expressed		0		candidate	not_expressed	0	[{"id":"blood_expression.tsv","sha256":"8ebcae4f85a7d002c6c896d7837734f74332cdc04dafc89cff43427386dcdc66","locator":"FAKE4, not_expressed","quote":"\\tHGNC:99999904\\tFAKE4\\tENSG99999999904\\tnot_expressed\\t0.2\\tsynthetic whole-blood reference\\tsynthetic-1\\t2026-12-06"},{"id":"candidates.tsv","sha256":"62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09","locator":"FAKE4, 4-4400300-T-C, spliceai_score","quote":"RNADEMO\\tHGNC:99999904\\tFAKE4\\tENSG99999999904\\tAD\\tGRCh38\\t4-4400300-T-C\\t0/1\\tsplice_region_variant\\tENST99999999904.1\\tc.88+6T>C\\tp.?\\t\\t0.38\\tsynthetic SpliceAI delta score"}]
RNADEMO.rna-evidence-linker.f9ba43558953860c	RNADEMO	HGNC:99999905	FAKE5	AR	5-5500200-G-A	not_assessable	under_covered		0		argues_against	expressed	0	[{"id":"outliers.tsv","sha256":"78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4","locator":"RNA-PROBAND, FAKE5, splicing, tested, not called","quote":"RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999905\\tFAKE5\\tENSG99999999905\\t\\tsplicing\\tfalse\\tpadj_gene\\t0.1\\t0.3\\tGRCh38\\t5\\t5500000\\t5500500\\t+\\t\\t-0.02\\tdeltaPsi\\t0.9\\t1.0\\t0.95\\t1.0\\t3\\t5\\t41\\t\\t\\t\\t\\tFRASER\\tsynthetic"},{"id":"candidates.tsv","sha256":"62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09","locator":"FAKE5, 5-5500200-G-A, spliceai_score","quote":"RNADEMO\\tHGNC:99999905\\tFAKE5\\tENSG99999999905\\tAR\\tGRCh38\\t5-5500200-G-A\\t1/1\\tmissense_variant\\t\\t\\t\\t\\t0.03\\tsynthetic SpliceAI delta score"}]
RNADEMO.rna-evidence-linker.c0ab16bf65dca050	RNADEMO	HGNC:99999906	FAKE6	AD	6-6600700-C-T	no_effect	covered_no_outlier		0		argues_against	expressed	0	[{"id":"outliers.tsv","sha256":"78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4","locator":"RNA-PROBAND, FAKE6, splicing, tested, not called","quote":"RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999906\\tFAKE6\\tENSG99999999906\\t\\tsplicing\\tfalse\\tpadj_gene\\t0.1\\t0.3\\tGRCh38\\t6\\t6600500\\t6601100\\t+\\t\\t0.0\\tdeltaPsi\\t0.97\\t1.0\\t0.99\\t1.0\\t40\\t44\\t410\\t\\t\\t\\t\\tFRASER\\tsynthetic"},{"id":"candidates.tsv","sha256":"62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09","locator":"FAKE6, 6-6600700-C-T, spliceai_score","quote":"RNADEMO\\tHGNC:99999906\\tFAKE6\\tENSG99999999906\\tAD\\tGRCh38\\t6-6600700-C-T\\t0/1\\tmissense_variant\\t\\t\\t\\t\\t0.05\\tsynthetic SpliceAI delta score"}]
RNADEMO.rna-evidence-linker.e90709cd4dc608fd	RNADEMO	HGNC:99999906	FAKE6	AD	6-6640000-G-A	not_assessable	junction_not_near		0		candidate	expressed	0	[{"id":"outliers.tsv","sha256":"78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4","locator":"RNA-PROBAND, FAKE6, splicing, tested, not called","quote":"RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999906\\tFAKE6\\tENSG99999999906\\t\\tsplicing\\tfalse\\tpadj_gene\\t0.1\\t0.3\\tGRCh38\\t6\\t6600500\\t6601100\\t+\\t\\t0.0\\tdeltaPsi\\t0.97\\t1.0\\t0.99\\t1.0\\t40\\t44\\t410\\t\\t\\t\\t\\tFRASER\\tsynthetic"},{"id":"candidates.tsv","sha256":"62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09","locator":"FAKE6, 6-6640000-G-A, spliceai_score","quote":"RNADEMO\\tHGNC:99999906\\tFAKE6\\tENSG99999999906\\tAD\\tGRCh38\\t6-6640000-G-A\\t0/1\\tsplice_region_variant\\tENST99999999906.1\\tc.512+3G>A\\tp.?\\t\\t0.31\\tsynthetic SpliceAI delta score"}]
RNADEMO.rna-evidence-linker.c6f0997cdb02c643	RNADEMO	HGNC:99999907	FAKE7	ANY		not_assessable	no_variant		0			unknown	1	[{"id":"outliers.tsv","sha256":"78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4","locator":"RNA-PROBAND, FAKE7, expression, called","quote":"RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999907\\tFAKE7\\tENSG99999999907\\t\\texpression\\ttrue\\tpadj\\t0.05\\t\\tGRCh38\\t\\t\\t\\t\\t\\t-3.6\\tzScore\\t3e-07\\t0.002\\t\\t\\t\\t\\t\\t52\\t49.8\\t\\t\\tOUTRIDER\\tsynthetic"},{"id":"blood_expression.tsv","sha256":"8ebcae4f85a7d002c6c896d7837734f74332cdc04dafc89cff43427386dcdc66","locator":"FAKE7, unknown","quote":"\\tHGNC:99999907\\tFAKE7\\t\\tunknown\\t\\tsynthetic whole-blood reference\\tsynthetic-1\\t2026-12-06"},{"id":"candidates.tsv","sha256":"62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09","locator":"FAKE7, no variant, spliceai_score","quote":"RNADEMO\\tHGNC:99999907\\tFAKE7\\t\\tANY\\tGRCh38\\t\\t\\t\\t\\t\\t\\t\\t\\t"}]
RNADEMO.rna-evidence-linker.2934581615233080	RNADEMO	HGNC:99999908	FAKE8	AD	8-8800100-A-T	no_effect	called_not_fitting		0		not_scored	expressed	1	[{"id":"outliers.tsv","sha256":"78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4","locator":"RNA-PROBAND, FAKE8, splicing, called","quote":"RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999908\\tFAKE8\\tENSG99999999908\\t\\tsplicing\\ttrue\\tpadj_gene\\t0.1\\t0.3\\tGRCh38\\t8\\t8850000\\t8851000\\t+\\t\\t0.5\\tdeltaPsi\\t4e-07\\t0.0004\\t6e-07\\t0.001\\t33\\t40\\t290\\t\\t\\t\\t\\tFRASER\\tsynthetic"},{"id":"candidates.tsv","sha256":"62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09","locator":"FAKE8, 8-8800100-A-T, spliceai_score","quote":"RNADEMO\\tHGNC:99999908\\tFAKE8\\tENSG99999999908\\tAD\\tGRCh38\\t8-8800100-A-T\\t0/1\\tmissense_variant\\t\\t\\t\\t\\t\\t"}]
RNADEMO.rna-evidence-linker.aefc0b9f67205c38	RNADEMO	HGNC:99999908	FAKE8	AD	8-8850120-C-T	positive	called_splicing_position_only	splicing	0.5	strong	not_scored	expressed	0	[{"id":"outliers.tsv","sha256":"78e1bbcc2962d2f660472634c77b4db365d551997c2fba4db7be84bd4e00afd4","locator":"RNA-PROBAND, FAKE8, splicing, called","quote":"RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tHGNC:99999908\\tFAKE8\\tENSG99999999908\\t\\tsplicing\\ttrue\\tpadj_gene\\t0.1\\t0.3\\tGRCh38\\t8\\t8850000\\t8851000\\t+\\t\\t0.5\\tdeltaPsi\\t4e-07\\t0.0004\\t6e-07\\t0.001\\t33\\t40\\t290\\t\\t\\t\\t\\tFRASER\\tsynthetic"},{"id":"candidates.tsv","sha256":"62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09","locator":"FAKE8, 8-8850120-C-T, spliceai_score","quote":"RNADEMO\\tHGNC:99999908\\tFAKE8\\tENSG99999999908\\tAD\\tGRCh38\\t8-8850120-C-T\\t0/1\\tmissense_variant\\t\\t\\t\\t\\t\\t"}]
"""})


# ---------------------------------------------------- found in the stress runs


def test_a_case_missing_from_the_outlier_table_is_warned_about(tmp_path):
    """Stress run: an outlier table written outside a case and candidates of case C1 give
    only not-assessable rows; the run says why instead of reporting a finding."""
    out = tmp_path / "out"
    paths = write_inputs(tmp_path / "in", [outlier(1, "splicing", True, case=None)], [candidate(1)], [blood(1)])
    summary = rel.run(out, paths["outliers"], paths["candidates"], paths["blood"], retrieved="2026-12-06")
    assert summary["outcomes"]["not_assessable"] == 1
    assert summary["warnings"] == ["outliers.tsv holds no proband line for case C1; it holds proband lines of (no case): every candidate of that case is not assessable"]
    assert "## Warnings" in (out / "report.md").read_text()


def test_a_call_under_the_symbol_with_another_identifier_says_so(tmp_path):
    """Stress run: an outlier keyed by its Ensembl identifier meets a candidate without
    ensembl_gene_id. The row is not assessable and says how to tie the two."""
    row = one(link(tmp_path, [outlier(1, "splicing", True, gene_id=gene(1)[2])], [candidate(1, ensembl_gene_id=None)], [blood(1)]), 1)
    assert row["assessable"] is False and "ensembl_gene_id" in row["not_assessable_reason"]


def test_demo_writes_every_file_of_the_output_structure(demo_out):
    """The ``## Output Structure`` tree of SKILL.md is the output contract: every file it
    lists is written by the demo."""
    text = (SKILL_DIR / "SKILL.md").read_text(encoding="utf-8")
    tree = text.split("## Output Structure", 1)[1].split("```", 2)[1]
    stack: list[tuple[int, str]] = []
    expected = []
    for raw in tree.splitlines()[2:]:
        entry = raw.split("#")[0].rstrip()
        name = entry.lstrip("│├└─  ")
        if not name:
            continue
        depth = (len(entry) - len(name)) // 4
        stack = [item for item in stack if item[0] < depth]
        if name.endswith("/"):
            stack.append((depth, name.rstrip("/")))
        else:
            expected.append("/".join([folder for _, folder in stack] + [name]))
    assert "reproducibility/checksums.sha256" in expected
    assert "tables/rna_links.tsv" in expected
    for path in expected:
        assert (demo_out / path).is_file(), path


# ------------------------------------- assessed and found nothing: no sources


def _file_lines(path: Path) -> set[str]:
    return set(path.read_text(encoding="utf-8").splitlines())


def _check_looked_at(record: dict, paths: dict) -> None:
    """Every line the links table says a row looked at is a whole line of the named input,
    whose SHA-256 is the one given."""
    files = {p.name: p for p in paths.values() if p is not None}
    assert record["looked_at"], record
    for entry in record["looked_at"]:
        assert set(entry) == {"id", "sha256", "locator", "quote"}
        path = files[entry["id"]]
        assert entry["sha256"] == cio.sha256_of(path)
        assert entry["quote"] in _file_lines(path)


def _demo_records(demo_out: Path) -> list[dict]:
    lines = (demo_out / "tables" / "rna_links.tsv").read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    records = [dict(zip(header, line.split("\t"))) for line in lines[1:]]
    for record in records:
        record["looked_at"] = json.loads(record["looked_at"])
    return records


@pytest.mark.parametrize("case", ["covered_no_outlier", "called_not_fitting"])
def test_an_assessed_zero_row_cites_no_source_and_the_links_table_names_its_lines(tmp_path, case):
    """contracts/README.md: 'A row that was assessed and found nothing has `assessable:
    true`, `value` 0 and no sources' (line 79), and 'value 0 with no sources when it looked
    and found nothing' (line 270). What the row looked at is kept in tables/rna_links.tsv."""
    if case == "covered_no_outlier":
        outliers, cand = [outlier(1, "splicing", False)], candidate(1, score=0.05)
    else:
        outliers, cand = [outlier(1, "splicing", False), outlier(1, "expression", True, effect_size=4.0)], candidate(1, score=0.6, consequence="missense_variant")
    paths = write_inputs(tmp_path, outliers, [cand], [blood(1)])
    records: list[dict] = []
    rows = rel.link_files(paths["outliers"], paths["candidates"], paths["blood"], rel.load_defaults(None), "2026-12-06", records)
    row = one(rows, 1)
    assert row["assessable"] is True and row["value"] == 0 and row["sources"] == []
    record = next(r for r in records if r["evidence_id"] == row["evidence_id"])
    assert record["reason"] == case
    _check_looked_at(record, paths)
    assert {e["id"] for e in record["looked_at"]} >= {"outliers.tsv", "candidates.tsv"}
    # The lines that decided: the covering splicing test, or the calls that do not fit
    # (rule 3 is reached before coverage is read, so the uncalled test is not among them).
    decisive = [o for o in outliers if o["is_outlier"]] or outliers
    assert sorted(e["quote"].split("\t")[8] for e in record["looked_at"] if e["id"] == "outliers.tsv") == sorted(o["outlier_type"] for o in decisive)


def test_demo_links_table_names_the_lines_of_every_row(demo_out, demo_rows):
    """The links table carries, as JSON, the lines each row looked at. The demo's
    assessed-zero rows (FAKE6, FAKE8) cite nothing in evidence.jsonl and are traced there;
    every other row's looked-at lines are its sources."""
    records = _demo_records(demo_out)
    assert len(records) == len(demo_rows)
    by_id = {r["evidence_id"]: r for r in records}
    paths = {name: DEMO / name for name in ("outliers.tsv", "candidates.tsv", "blood_expression.tsv")}
    zero = [r["evidence_id"] for r in demo_rows if r["assessable"] and r["value"] == 0]
    assert sorted(r["gene_symbol"] for r in demo_rows if r["evidence_id"] in zero) == ["FAKE6", "FAKE8"]
    for row in demo_rows:
        record = by_id[row["evidence_id"]]
        _check_looked_at(record, paths)
        if row["evidence_id"] in zero:
            assert row["sources"] == []
        else:
            assert [(s["id"], s["quote"]) for s in row["sources"]] == [(e["id"], e["quote"]) for e in record["looked_at"]]


@PROPERTY
@given(cases())
def test_property_assessed_zero_rows_cite_nothing_and_are_traced(tmp_path, data):
    """Whatever the case: an assessable row with value 0 has no sources, every other row
    has some, and every row's looked-at lines are whole lines of the inputs."""
    outliers, cands, bloods = data
    folder = tmp_path / hashlib.sha256(repr(data).encode()).hexdigest()[:10]
    paths = write_inputs(folder, outliers, cands, bloods)
    records: list[dict] = []
    rows = rel.link_files(paths["outliers"], paths["candidates"], paths["blood"], rel.load_defaults(None), "2026-12-06", records)
    by_id = {r["evidence_id"]: r for r in records}
    for row in rows:
        _check_looked_at(by_id[row["evidence_id"]], paths)
        if row["assessable"] and row["value"] == 0:
            assert row["sources"] == []
        else:
            assert row["sources"]


# ------------------------------------------------ final review of 6 December 2026


def _run(tmp_path: Path, outliers: list[dict], candidates: list[dict], bloods: list[dict] | None) -> tuple[Path, dict, list[dict]]:
    """Run the skill as the CLI does and return the output folder, the summary and the rows."""
    out = tmp_path / "out"
    paths = write_inputs(tmp_path / "in", outliers, candidates, bloods)
    summary = rel.run(out, paths["outliers"], paths["candidates"], paths["blood"], retrieved="2026-12-06")
    return out, summary, cio.read_jsonl(out / "evidence.jsonl")


def _links(out: Path) -> list[dict]:
    return _demo_records(out)


def test_a_zero_of_zero_junction_gives_no_evidence_against(tmp_path):
    """Finding 1: 73 of the 165 lines of sample HG00106 in the real FRASER gene table have
    counts 0 and totalCounts 0 (NRIP1 among them). With the gene's split reads far above
    the cut-off and a splice candidate at the junction's end, the row is not assessable."""
    empty = outlier(1, "splicing", False, gene_split_reads=5000, junction_counts=0, junction_total_counts=0)
    out, summary, rows = _run(tmp_path, [empty], [candidate(1, score=0.9)], [blood(1)])
    row = one(rows, 1)
    assert (row["value"], row["tier"], row["assessable"]) == (0, None, False)
    assert "junction_total_counts 0" in row["not_assessable_reason"]
    assert _links(out)[0]["reason"] == "junction_under_covered"
    assert summary["outcomes"]["negative"] == 0


def test_a_junction_over_100_kb_gives_no_evidence_against(tmp_path):
    """Finding 1: the real table reports one junction of 2,445,977 bases (chr21:34637970-
    37083946) under 25 gene names. Neither a variant inside such a junction nor one at its
    end gets evidence against, whatever the reads."""
    mega = outlier(1, "splicing", False, start=1_000_000, end=3_445_976, gene_split_reads=5000, junction_total_counts=585)
    inside = candidate(1, "1-2000000-A-G", score=0.9)
    at_end = candidate(1, "1-1000010-A-G", score=0.9, moi="AR")
    out, _, rows = _run(tmp_path, [mega], [inside, at_end], [blood(1)])
    assert all((r["value"], r["assessable"]) == (0, False) for r in rows) and len(rows) == 2
    assert {r["variant_key"]: r["reason"] for r in _links(out)} == {"1-2000000-A-G": "junction_not_near", "1-1000010-A-G": "junction_too_long"}
    just_over = outlier(2, "splicing", False, start=2_000_000, end=2_100_000)  # 100,001 bases
    row = one(link(tmp_path / "b", [just_over], [candidate(2, score=0.9)], [blood(2)]), 2)
    assert (row["value"], row["assessable"]) == (0, False)


def test_a_call_under_another_gene_for_the_same_junction_blocks_when_symbols_differ(tmp_path):
    """Finding 2, the review's scenario: the candidate is keyed by HGNC identifier with
    Ensembl identifier A and symbol NEW1. The proband has an uncalled splicing line of
    Ensembl A under the tool's symbol OLD1, covered and near, and a called splicing line of
    gene B that lists OLD1 in other_gene_names, for the same junction. Version 0.1.0 never
    saw the called line and wrote a negative row."""
    gid, _, ens = gene(1)
    own = outlier(1, "splicing", False, gene_id=ens, gene_symbol="OLD1")
    called = outlier(2, "splicing", True, other_gene_names=["OLD1"], contig="1", start=own["start"], end=own["end"])
    cand = candidate(1, score=0.9, gene_symbol="NEW1")
    out, _, rows = _run(tmp_path, [own, called], [cand], [blood(1)])
    row = one(rows, 1)
    assert (row["value"], row["assessable"]) == (0, False)
    assert "another gene name" in row["not_assessable_reason"]
    assert [s["quote"].split("\t")[5] for s in row["sources"] if s["contract"].startswith("outliers/")] == ["FAKE2"]
    # the same junction alone is enough, with no shared name at all
    silent = outlier(2, "splicing", True, contig="1", start=own["start"], end=own["end"])
    out, _, rows = _run(tmp_path / "b", [own, silent], [cand], [blood(1)])
    assert (one(rows, 1)["value"], one(rows, 1)["assessable"]) == (0, False)
    assert _links(out)[0]["reason"] == "called_same_junction_other_gene"
    # and without the called line the row is against, so the guard is what decided
    assert one(link(tmp_path / "c", [own], [cand], [blood(1)]), 1)["value"] < 0


def test_a_missense_variant_inside_a_long_called_junction_gets_nothing(tmp_path):
    """Finding 3: a called junction of megabases must not give a missense candidate with
    SpliceAI 0 anywhere in its span a row at the cap. It is assessed, value 0, no sources."""
    mega = outlier(1, "splicing", True, start=1_000_000, end=3_445_976)
    row = one(link(tmp_path, [mega], [candidate(1, "1-2000000-A-G", score=0.0, consequence="missense_variant")], [blood(1)]), 1)
    assert (row["value"], row["tier"], row["assessable"], row["sources"]) == (0, None, True, [])


def test_a_positive_splicing_row_is_graded_by_position_and_predicted_effect(tmp_path):
    """Finding 3 and PLAN.md 7.2 ('fits the candidate variant's position and predicted
    effect'): full support at a junction end with a predicted splice effect; half on
    position alone, and half inside the junction with a predicted effect."""
    called = outlier(1, "splicing", True, start=1_000_000, end=1_030_000)
    cands = [candidate(1, "1-1000100-A-G", score=0.6, moi="AR"), candidate(1, "1-1000200-A-G", score=None, consequence="missense_variant", moi="AR"),
             candidate(1, "1-1015000-A-G", score=0.6, moi="AR"), candidate(1, "1-1016000-A-G", score=0.05, consequence="missense_variant", moi="AR")]
    out, _, rows = _run(tmp_path, [called], cands, [blood(1)])
    got = {r["variant_keys"][0]: (r["value"], r["tier"]) for r in rows}
    assert got == {"1-1000100-A-G": (1.0, "strong"), "1-1000200-A-G": (0.5, "strong"), "1-1015000-A-G": (0.5, "strong"), "1-1016000-A-G": (0, None)}
    reasons = {r["variant_key"]: r["reason"] for r in _links(out)}
    assert reasons == {"1-1000100-A-G": "called_splicing", "1-1000200-A-G": "called_splicing_position_only",
                       "1-1015000-A-G": "called_splicing_inside_junction", "1-1016000-A-G": "called_not_fitting"}
    assert "100 bases from the variant" in next(r for r in rows if r["variant_keys"] == ["1-1000100-A-G"])["rationale"]
    assert "position alone" in next(r for r in rows if r["variant_keys"] == ["1-1000200-A-G"])["rationale"]


def test_a_gene_only_candidate_has_its_called_lines_listed_in_the_report_and_the_links_table(tmp_path):
    """Finding 4: the row of a hand-added gene with a called outlier said 'listed in the
    report' and no output listed it. The row now cites the called lines, the links table
    holds them, and report.md lists each."""
    lines = [outlier(1, "expression", True), outlier(1, "splicing", True, start=1_000_050, end=1_000_650), outlier(1, "splicing", False, role="relative", sample="M1")]
    out, _, rows = _run(tmp_path, lines, [candidate(1, None, moi="ANY")], [blood(1)])
    row = one(rows, 1)
    assert (row["value"], row["assessable"], row["variant_keys"]) == (0, False, [])
    assert quoted_kinds(row) == ["expression", "splicing"]
    assert "listed in the report" in row["not_assessable_reason"]
    [record] = _links(out)
    assert record["reason"] == "no_variant" and record["n_called_not_counted"] == "2"
    looked = [e for e in record["looked_at"] if e["id"] == "outliers.tsv"]
    assert sorted(e["locator"] for e in looked) == ["P1, FAKE1, expression, called", "P1, FAKE1, splicing, called"]
    report = (out / "report.md").read_text()
    section = report.split("## Called outliers that no row counts", 1)[1].split("\n## ", 1)[0]
    assert "| FAKE1 (HGNC:99999901) | - | no_variant | P1 | expression | - | zScore -4 |" in section
    assert "| FAKE1 (HGNC:99999901) | - | no_variant | P1 | splicing | 1:1000050-1000650 | deltaPsi -0.4 |" in section
    result = json.loads((out / "result.json").read_text())
    assert len(result["data"]["rows"][0]["called_not_counted"]) == 2


def test_a_report_without_uncounted_calls_says_so(tmp_path):
    out, _, _ = _run(tmp_path, [outlier(1, "splicing", False)], [candidate(1, score=0.9)], [blood(1)])
    section = (out / "report.md").read_text().split("## Called outliers that no row counts", 1)[1].split("\n## ", 1)[0]
    assert "None." in section


def test_demo_lists_the_called_line_of_the_gene_only_candidate(demo_out):
    report = (demo_out / "report.md").read_text()
    section = report.split("## Called outliers that no row counts", 1)[1].split("\n## ", 1)[0]
    assert "| FAKE7 (HGNC:99999907) | - | no_variant | RNA-PROBAND | expression |" in section
    assert "| FAKE8 (HGNC:99999908) | 8-8800100-A-T | called_not_fitting | RNA-PROBAND | splicing | 8:8850000-8851000 |" in section


def test_blood_expression_is_joined_on_the_ensembl_identifier_too(tmp_path):
    """Finding 6: a reference table keyed by Ensembl identifier (gene_id ENSG...) must
    still veto a candidate keyed by HGNC identifier that carries that ensembl_gene_id."""
    gid, sym, ens = gene(1)
    reference = dict(blood(1, "not_expressed"), gene_id=ens)
    out, summary, rows = _run(tmp_path, [outlier(1, "splicing", False)], [candidate(1, score=0.9)], [reference])
    row = one(rows, 1)
    assert row["assessable"] is False and "not expressed" in row["not_assessable_reason"]
    assert summary["warnings"] == []
    assert any(s["id"] == "blood_expression.tsv" for s in row["sources"])
    # a line keyed by another gene's identifier with this gene's ensembl_gene_id column also joins
    other_key = dict(blood(1, "not_expressed"), gene_id="HGNC:99999977")
    row = one(link(tmp_path / "b", [outlier(1, "splicing", False)], [candidate(1, score=0.9)], [other_key]), 1)
    assert row["assessable"] is False
    # the candidate's own gene_id wins over an Ensembl-only match
    both = [dict(blood(1, "not_expressed"), gene_id=ens), blood(1, "expressed")]
    assert one(link(tmp_path / "c", [outlier(1, "splicing", False)], [candidate(1, score=0.9)], both), 1)["value"] < 0


def test_a_blood_table_that_matches_no_candidate_is_warned_about(tmp_path):
    """Finding 6: a reference that names none of the candidates reads like 'no measurement'
    for every gene; the run says so in the report, in result.json and on stderr."""
    out, summary, rows = _run(tmp_path, [outlier(1, "splicing", False)], [candidate(1, score=0.9)], [blood(5, "not_expressed")])
    assert summary["warnings"] == ["blood_expression.tsv matches no candidate by gene_id or ensembl_gene_id: every candidate is read as having no blood measurement"]
    assert "## Warnings" in (out / "report.md").read_text()
    assert one(rows, 1)["value"] < 0, "unknown blood status with enough reads is assessable (against_when_blood_unknown)"
    # a table that matches one candidate of two gives no warning
    _, summary, _ = _run(tmp_path / "b", [outlier(1, "splicing", False)], [candidate(1), candidate(2)], [blood(2)])
    assert summary["warnings"] == []


def test_a_called_expression_outlier_without_an_effect_size_is_not_assessable(tmp_path):
    """Finding 8: a call made on the adjusted p-value alone may carry no effect_size
    (outliers/0.9). Under a truncating variant its direction would decide the fit, so the
    row is not assessable and cites the line; under a missense variant nothing would fit
    either way, and the row stays assessed with no sources."""
    blind = outlier(1, "expression", True, effect_size=None, effect_metric=None)
    out, _, rows = _run(tmp_path, [blind], [candidate(1, score=None, consequence="stop_gained")], [blood(1)])
    row = one(rows, 1)
    assert (row["value"], row["assessable"]) == (0, False) and "effect_size" in row["not_assessable_reason"]
    assert quoted_kinds(row) == ["expression"]
    assert _links(out)[0]["reason"] == "called_not_comparable"
    row = one(link(tmp_path / "b", [blind], [candidate(1, score=None, consequence="missense_variant")], [blood(1)]), 1)
    assert (row["value"], row["assessable"], row["sources"]) == (0, True, [])


def test_no_rationale_claims_a_junction_within_the_flank_of_a_distant_variant(tmp_path):
    """Finding 8, wording: 0.1.0 wrote 'within 250 bases of the variant' for a variant
    deep inside a junction. The rationale now gives the distance it measured."""
    called = outlier(1, "splicing", True, start=1_000_000, end=1_030_000)
    row = one(link(tmp_path, [called], [candidate(1, "1-1015000-A-G", score=0.6)], [blood(1)]), 1)
    assert "within 250 bases" not in row["rationale"]
    assert "15000 bases from its nearer end" in row["rationale"]


@PROPERTY
@given(cases())
def test_property_the_report_lists_every_called_line_a_zero_row_looked_at(tmp_path, data):
    """Whatever the case: each called outlier line that a row of value 0 looked at is in
    the report's listing, once per row, and the links table counts them."""
    outliers, cands, bloods = data
    # a folder of its own for every call: the skill refuses an output folder that already holds rows
    folder = tmp_path / f"{hashlib.sha256(repr(data).encode()).hexdigest()[:10]}-{next(_RUNS)}"
    out, _, rows = _run(folder, outliers, cands, bloods)
    records = _links(out)
    wanted = sum(sum(1 for e in r["looked_at"] if e["id"] == "outliers.tsv" and e["locator"].endswith(", called")) for r in records if float(r["value"]) == 0)
    assert sum(int(r["n_called_not_counted"]) for r in records) == wanted
    section = (out / "report.md").read_text().split("## Called outliers that no row counts", 1)[1].split("\n## ", 1)[0]
    listed = [line for line in section.splitlines() if line.startswith("| FAKE")]
    assert len(listed) == wanted
