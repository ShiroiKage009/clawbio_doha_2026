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
    variant, no outlier; gene not expressed in blood.

    The demo table is as rna-expression-outliers writes it, expression rows only, so the
    second case has no splicing test behind it: it is not assessable, never against
    (contracts/README.md: 'In this project RNA therefore supports a gene or is silent')."""
    fake1 = one(demo_rows, 1)
    assert (fake1["value"], fake1["tier"], fake1["basis"]) == (1.0, "moderate", ["rna_expression_outlier"]), "a lower-expression outlier under a splicing candidate"
    fake3 = one(demo_rows, 3)
    assert (fake3["value"], fake3["tier"], fake3["basis"], fake3["assessable"]) == (0, None, [], False)
    assert "No splicing test" in fake3["not_assessable_reason"]
    assert "tested and not called, which is never evidence against" in fake3["rationale"]
    fake4 = one(demo_rows, 4)
    assert fake4["assessable"] is False and "not expressed" in fake4["not_assessable_reason"]
    assert all(r["value"] >= 0 for r in demo_rows)


def test_demo_other_cases(demo_rows):
    fake2 = of(demo_rows, 2)
    assert len(fake2) == 2 and all(r["value"] > 0 and r["basis"] == ["rna_expression_outlier"] for r in fake2)
    assert sorted(r["variant_keys"][0] for r in fake2) == ["2-2200500-CA-C", "2-2203000-G-T"]
    quotes = [[s["quote"] for s in r["sources"] if s["contract"].startswith("outliers/")] for r in fake2]
    assert quotes[0] == quotes[1], "a gene-level observation is repeated per variant with the same line"
    assert "\tproband\t" in quotes[0][0] and "\tENSG99999999902\tFAKE2\t" in quotes[0][0], "the proband's line, keyed by Ensembl identifier, joined through the candidate's ensembl_gene_id"
    fake5 = one(demo_rows, 5)
    assert (fake5["assessable"], fake5["value"], fake5["sources"]) == (True, 0, []), "a higher-expression outlier under a missense variant fits nothing"
    fake6 = {r["variant_keys"][0]: r for r in of(demo_rows, 6)}
    assert [(r["assessable"], r["value"]) for r in fake6.values()] == [(False, 0), (False, 0)], "tested for expression, nothing called: silent for a missense variant and for a splicing candidate alike"
    fake7 = one(demo_rows, 7)
    assert fake7["assessable"] is False and fake7["variant_keys"] == []
    assert quoted_kinds(fake7) == ["expression"], "the gene-only candidate's row cites the called line of its gene"
    fake8 = of(demo_rows, 8)
    assert [(r["assessable"], r["value"]) for r in fake8] == [(False, 0), (False, 0)], "a gene with no row in the table was not tested"
    assert all("tested and not called" not in r["rationale"] for r in fake8)
    result_kinds = {s["quote"].split("\t")[8] for r in demo_rows for s in r["sources"] if s["contract"].startswith("outliers/")}
    assert result_kinds == {"expression"}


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


# ------------------------- the exclusion of 13 December 2026: expression rows only
#
# contracts/README.md, "RNA evidence and the tested set" (and contracts/CHANGELOG.md, the
# user's answer 4 of 13 December 2026): "A table that someone writes by hand from DROP's
# results is out of scope: it is not an accepted input, and RNA evidence against a gene
# cannot come from one (user, 13 December 2026)." and "With expression rows only, skill 9
# has no splicing line to cite. It can write evidence for, from a called expression
# outlier, and never evidence against. In this project RNA therefore supports a gene or is
# silent." The project's only writer of outliers.tsv, rna-expression-outliers, writes
# expression rows only (PLAN.md 5.2, skill 8: splicing and mono-allelic expression "are
# reported not assessable, never as no outlier").
#
# Since 0.1.2 the skill reads the expression rows of the table and no other: a splicing or
# an allelic row, whatever it holds, is not read, and the run says so.

HAND = Path(__file__).resolve().parent / "fixtures" / "hand_table"  # the demo tables of 0.1.1, unchanged
FOREIGN = ("splicing", "allelic")
ALL_KINDS = frozenset({"splicing", "expression", "allelic"})


def _kinds_in(path: Path) -> dict[str, list[bool]]:
    """is_outlier of every data line of an outlier table, by outlier_type, read as text."""
    found: dict[str, list[bool]] = {}
    for line in path.read_text(encoding="utf-8").splitlines()[2:]:
        cells = line.split("\t")
        found.setdefault(cells[8], []).append(cells[9] == "true")
    return found


def _without_table_checksum(rows: list[dict]) -> list[dict]:
    """Rows without the SHA-256 of the outlier table: two tables that differ in the rows
    the skill does not read are two files, and nothing else of a row may differ."""
    rows = copy.deepcopy(rows)
    for row in rows:
        for source in row.get("sources", []) + row.get("looked_at", []):
            if source["id"] == "outliers.tsv":
                source.pop("sha256")
    return rows


def _quoted_kinds_anywhere(rows: list[dict], records: list[dict]) -> set[str]:
    quotes = [s["quote"] for r in rows for s in r["sources"] if s["contract"].startswith("outliers/")]
    quotes += [e["quote"] for r in records for e in r["looked_at"] if e["id"] == "outliers.tsv"]
    return {quote.split("\t")[8] for quote in quotes}


def test_known_answer_the_contract_examples_give_no_evidence_from_splicing_or_allelic_rows():
    """Known answer from the decision text (quoted above this section), not from the code.

    The contract's example tables, copied unchanged into tests/fixtures/contract_examples,
    hold splicing and allelic rows, and the example evidence rows the contract author wrote
    for them at the freeze show +1.0, strong, for FAKE1 from its called splicing line and
    -0.5, moderate, for FAKE3 from its uncalled one (contracts/examples/evidence.jsonl,
    lines 29 and 32). By the decision neither may be written from such a row: RNA 'supports
    a gene or is silent', evidence for comes 'from a called expression outlier', and
    evidence against 'cannot come from' a table with such rows. FAKE1's and FAKE3's
    expression lines are not called, so both genes are silent: value 0, no tier, no tag,
    and not assessable, because a splicing test that was not read was not made (PLAN.md 5.2,
    skill 8: 'reported not assessable, never as no outlier'; PLAN.md 7.4: not assessable is
    never negative)."""
    example = _example_rows()
    assert _pin(example[("FAKE1", "1-12345-A-G")]) == (1.0, "strong", ["rna_splicing_outlier"], True)
    assert _pin(example[("FAKE3", "3-30000-G-A")]) == (-0.5, "moderate", ["rna_no_outlier", "splice_prediction"], True)
    records: list[dict] = []
    rows = rel.link_files(EXAMPLES / "outliers.tsv", EXAMPLES / "candidates.tsv", EXAMPLES / "blood_expression.tsv", rel.load_defaults(None), "2026-12-06", records)
    got = {(r["gene_symbol"], (r["variant_keys"] or [None])[0]): r for r in rows}
    assert len(rows) == len(got) == 6, "one row per candidate row, and no second row from an allelic line"
    silent = (0, None, [], False)
    assert _pin(got[("FAKE1", "1-12345-A-G")]) == silent
    assert _pin(got[("FAKE3", "3-30000-G-A")]) == silent
    assert _pin(got[("FAKE-CLONE.4", "4-40000-CT-C")]) == silent
    assert all(row["value"] >= 0 for row in rows), "RNA supports a gene or is silent"
    assert _quoted_kinds_anywhere(rows, records) <= {"expression"}, "no row cites or looked at a splicing or an allelic line"
    # what the decision does not touch stays as the contract's example states it
    for key in [("FAKE2", "2-20000-C-T"), ("FAKE2", "2-20500-25000-N-<DEL>"), ("FAKE5", None)]:
        assert _pin(got[key]) == _pin(example[key]) == silent
    for key in [("FAKE2", "2-20000-C-T"), ("FAKE2", "2-20500-25000-N-<DEL>")]:
        assert got[key]["not_assessable_reason"] == example[key]["not_assessable_reason"]
    assert cio.check_file_sources(rows, {p.name: p for p in EXAMPLES.iterdir()}, SD) == []


def test_known_answer_the_hand_written_table_of_0_1_1_supports_only_through_its_expression_rows(tmp_path):
    """Known answer from the decision text, on the demo table that 0.1.1 shipped (kept
    unchanged as tests/fixtures/hand_table): 8 splicing and 1 allelic rows beside 7
    expression rows. Version 0.1.1 wrote two rows for from FAKE1's splicing and allelic
    lines, one against FAKE3 from its uncalled splicing line and half support for FAKE8
    from a called junction. By the decision the only evidence is 'from a called expression
    outlier': FAKE2's, under its two truncating variants. Every other gene is silent, and
    nothing is against."""
    kinds = _kinds_in(HAND / "outliers.tsv")
    assert {kind: len(calls) for kind, calls in kinds.items()} == {"splicing": 8, "expression": 7, "allelic": 1}
    out = tmp_path / "out"
    summary = rel.run(out, HAND / "outliers.tsv", HAND / "candidates.tsv", HAND / "blood_expression.tsv", retrieved="2026-12-06")
    rows = cio.read_jsonl(out / "evidence.jsonl")
    counted = sorted((r["gene_symbol"], r["variant_keys"][0], r["value"], r["tier"], r["basis"]) for r in rows if r["value"] != 0)
    assert counted == [("FAKE2", "2-2200500-CA-C", 1.0, "moderate", ["rna_expression_outlier"]),
                       ("FAKE2", "2-2203000-G-T", 1.0, "moderate", ["rna_expression_outlier"])]
    assert summary["outcomes"]["negative"] == 0
    for n in (1, 3, 5, 6, 8):
        assert all((r["value"], r["tier"], r["assessable"]) == (0, None, False) for r in of(rows, n)), n
    assert _quoted_kinds_anywhere(rows, _demo_records(out)) == {"expression"}
    assert cio.check_file_sources(rows, {p.name: p for p in HAND.iterdir()}, SD) == []


def test_the_rows_not_read_are_reported_in_the_summary_the_report_and_result_json(tmp_path):
    """The exclusion is visible: how many splicing and allelic rows the table held and how
    many of them were called, in the run's summary, in report.md and in result.json, and
    which candidate genes they name."""
    kinds = _kinds_in(HAND / "outliers.tsv")
    wanted = {kind: {"rows": len(kinds[kind]), "called": sum(kinds[kind])} for kind in FOREIGN}
    assert wanted == {"splicing": {"rows": 8, "called": 3}, "allelic": {"rows": 1, "called": 1}}
    out = tmp_path / "out"
    summary = rel.run(out, HAND / "outliers.tsv", HAND / "candidates.tsv", HAND / "blood_expression.tsv", retrieved="2026-12-06")
    assert summary["outlier_types_read"] == ["expression"]
    assert summary["outlier_rows_not_read"] == wanted
    [warning] = [w for w in summary["warnings"] if "not read" in w]
    assert "8 splicing" in warning and "1 allelic" in warning and "4 of them called" in warning and "rna-expression-outliers" in warning
    result = json.loads((out / "result.json").read_text())
    assert result["summary"]["outlier_rows_not_read"] == wanted and warning in result["summary"]["warnings"]
    named = {entry["gene_symbol"]: entry for entry in result["data"]["outlier_rows_not_read"]["candidate_genes"]}
    assert sorted(named) == ["FAKE1", "FAKE2", "FAKE3", "FAKE5", "FAKE6", "FAKE8"], "the mother's FAKE3 call is not the proband's; FAKE4 and FAKE7 have no such row"
    assert (named["FAKE1"]["rows"], named["FAKE1"]["called"]) == (2, 2)
    assert (named["FAKE3"]["rows"], named["FAKE3"]["called"]) == (1, 0)
    report = (out / "report.md").read_text()
    assert f"- {warning}" in report.split("## Warnings", 1)[1].split("\n## ", 1)[0]
    section = report.split("## Outlier rows not read", 1)[1].split("\n## ", 1)[0]
    assert "| splicing | 8 | 3 |" in section and "| allelic | 1 | 1 |" in section
    assert "| FAKE1 (HGNC:99999901) | 2 | 2 |" in section
    assert "no evidence" in section


def test_the_rows_not_read_are_said_on_stderr(tmp_path):
    proc = subprocess.run([sys.executable, str(SKILL_DIR / "rna_evidence_linker.py"), "--input", str(HAND), "--output", str(tmp_path / "out"), "--retrieved", "2026-12-06"],
                          capture_output=True, text=True, timeout=300)
    assert proc.returncode == 0, proc.stderr
    assert "warning: outliers.tsv holds 8 splicing and 1 allelic row(s)" in proc.stderr


def test_a_table_of_expression_rows_only_reports_no_row_unread(tmp_path):
    out, summary, _ = _run(tmp_path, [outlier(1, "expression", True), outlier(2, "expression", False)], [candidate(1, consequence="stop_gained")], [blood(1)])
    assert summary["outlier_rows_not_read"] == {"splicing": {"rows": 0, "called": 0}, "allelic": {"rows": 0, "called": 0}}
    assert summary["warnings"] == []
    section = (out / "report.md").read_text().split("## Outlier rows not read", 1)[1].split("\n## ", 1)[0]
    assert "None" in section


def test_no_setting_and_no_flag_reads_splicing_or_allelic_rows(tmp_path):
    """The exclusion is the user's decision, not a tunable: it is in no defaults entry, a
    --config that names it is refused like any unknown setting, and the CLI has no option
    for it."""
    assert rel.ACCEPTED_OUTLIER_TYPES == frozenset({"expression"})
    assert not [name for name in rel.load_defaults(None) if "outlier_type" in name or "accepted" in name]
    for name in ("accepted_outlier_types", "ACCEPTED_OUTLIER_TYPES", "outlier_types_read"):
        config = tmp_path / f"{name}.json"
        config.write_text(json.dumps({name: ["splicing", "expression", "allelic"]}))
        with pytest.raises(rel.LinkError, match="unknown settings"):
            rel.load_defaults(config)
        assert rel.main(["--input", str(HAND), "--output", str(tmp_path / name), "--config", str(config)]) == 2
    options = {option for action in rel.build_parser()._actions for option in action.option_strings}
    assert options == {"-h", "--help", "--input", "--outliers", "--candidates", "--blood-expression", "--output", "--demo", "--config", "--retrieved"}


def test_a_row_that_would_cite_a_line_not_read_is_refused(tmp_path, monkeypatch):
    """A second lock behind the first: were a splicing line ever to reach the rules, the
    row that cites it is refused and nothing is written."""
    paths = write_inputs(tmp_path, [outlier(1, "splicing", False)], [candidate(1, score=0.9)], [blood(1)])
    monkeypatch.setattr(rel, "read_lines", lambda outliers: (outliers, []))
    with pytest.raises(rel.LinkError, match="not read"):
        rel.link_files(paths["outliers"], paths["candidates"], paths["blood"], rel.load_defaults(None), retrieved="2026-12-06")


def test_known_answer_a_table_as_skill_8_writes_it_gives_evidence_for_through_the_ensembl_identifier(tmp_path):
    """Known answer from contracts/README.md, not from the code. 'After the scope change':
    skill 8's 'gene_id is the Ensembl identifier of the matrix row cut at the first dot,
    never an HGNC identifier', and 'effect_metric is zScore. At DROP's default, a z-score
    cut-off of 0, the skill records no effect_cutoff'. 'Provisional parts', outliers/0.9:
    'A call rests on one adjusted p-value and its cut-off, 0.05, and on no effect cut-off',
    and criterion 2: skill 9 reads the file 'with a candidates table that names a called
    gene by its HGNC identifier and carries its Ensembl identifier. It writes its row for
    the call, and check_file_sources accepts the row with its call_cutoffs entry.'

    The line is synthetic, in the layout of the file skill 8 wrote from its level-2 fit
    (/data/runs/reo-level2/output_gtf/outliers.tsv, read for the layout on 13 December
    2026): gene_mapped true, gene_id and ensembl_gene_id the same Ensembl identifier."""
    gid, sym, ens = gene(1)
    called = outlier(1, "expression", True, gene_id=ens, effect_size=-8.14, padj=2.2e-08, p_value=1.6e-13, raw_counts=932, norm_counts=385.86, tool_version="1.26.3")
    assert (called["padj_used"], called["padj_cutoff"], called["effect_cutoff"], called["effect_metric"]) == ("padj", 0.05, None, "zScore")
    others = [outlier(2, "expression", False, gene_id=gene(2)[2]), outlier(1, "expression", True, gene_id=ens, role="relative", sample="R1", effect_size=5.0)]
    paths = write_inputs(tmp_path, [called] + others, [candidate(1, score=None, consequence="stop_gained")], None)
    rows = rel.link_files(paths["outliers"], paths["candidates"], None, rel.load_defaults(None), retrieved="2026-12-06")
    [row] = rows
    assert (row["gene_id"], row["value"], row["basis"], row["assessable"]) == (gid, 1.0, ["rna_expression_outlier"], True)
    assert row["call_cutoffs"] == [{"tag": "rna_expression_outlier", "p_statistic": "padj", "p_at_most": 0.05, "effect_statistic": "zScore", "effect_at_least": None}]
    cited = [cio.parse_tsv_line(s["quote"], cio.load_schema("outliers", SD)) for s in row["sources"] if s["contract"].startswith("outliers/")]
    assert [(line["sample_role"], line["gene_id"], line["is_outlier"]) for line in cited] == [("proband", ens, True)]
    assert all(s["verified"] is True for s in row["sources"])
    assert cio.check_file_sources(rows, {p.name: p for p in paths.values() if p}, SD) == []


# ------------------------------- the rules for splicing and allelic lines, below the gate


@pytest.fixture
def below_the_gate(monkeypatch):
    """The rules for splicing and allelic lines are kept as 0.1.1 had them: outliers/0.9
    still defines those rows, and what becomes of them is decided at the promotion of the
    contract (contracts/README.md, 'Provisional parts', criterion 4). No file reaches them:
    ``ACCEPTED_OUTLIER_TYPES`` is a constant of the module that no flag, setting or argument
    changes. A test marked ``retained_rules`` sets it aside, in the test process only, to
    hold those rules as they were; it says nothing about what the skill writes."""
    monkeypatch.setattr(rel, "ACCEPTED_OUTLIER_TYPES", ALL_KINDS)


retained_rules = pytest.mark.usefixtures("below_the_gate")


@pytest.fixture(params=["as shipped", "below the gate"])
def either_side_of_the_gate(request, monkeypatch):
    """For a property that must hold of what the skill writes and of the retained rules
    alike: run once as shipped and once with the rules for splicing and allelic lines."""
    if request.param == "below the gate":
        monkeypatch.setattr(rel, "ACCEPTED_OUTLIER_TYPES", ALL_KINDS)


both_sides = pytest.mark.usefixtures("either_side_of_the_gate")


# ---------------------------------------------- known answer: the contract's own example


def _example_rows() -> dict[tuple, dict]:
    """The RNA rows of contracts/examples/evidence.jsonl (its lines 29 to 34), copied
    verbatim into tests/fixtures/contract_examples/evidence_rna_rows.jsonl, by gene and
    variant. test_catalog_consistency.py holds the copy equal to the contract's file."""
    rows = cio.read_jsonl(EXAMPLES / "evidence_rna_rows.jsonl")
    return {(r["gene_symbol"], (r["variant_keys"] or [None])[0]): r for r in rows}


def _pin(row: dict) -> tuple:
    return row["value"], row["tier"], sorted(row["basis"]), row["assessable"]


@retained_rules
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


@retained_rules
def test_a_called_outlier_counts_whatever_the_read_support(tmp_path):
    """contracts/README.md: 'The read-support cut-off limits evidence against only. A called
    outlier is evidence for, whatever the read support.'"""
    rows = link(tmp_path, [outlier(1, "splicing", True, gene_split_reads=3, junction_counts=1, junction_total_counts=2)], [candidate(1)], [blood(1)])
    assert one(rows, 1)["value"] > 0
    rows = link(tmp_path / "e", [outlier(1, "expression", True, raw_counts=2, norm_counts=1.5)], [candidate(1, consequence="stop_gained")], [blood(1)])
    assert one(rows, 1)["value"] > 0


@retained_rules
@pytest.mark.parametrize("reads", [None, 0, 99])
def test_under_coverage_is_not_assessable_and_never_against(tmp_path, reads):
    rows = link(tmp_path, [outlier(1, "splicing", False, gene_split_reads=reads)], [candidate(1, score=0.9)], [blood(1)])
    row = one(rows, 1)
    assert row["assessable"] is False and row["value"] == 0


@retained_rules
def test_coverage_at_the_cut_off_with_a_splice_candidate_is_against(tmp_path):
    rows = link(tmp_path, [outlier(1, "splicing", False, gene_split_reads=100)], [candidate(1, score=0.2)], [blood(1)])
    row = one(rows, 1)
    assert row["value"] < 0
    assert row["splice_cutoff"] == {"score_name": "spliceai_score", "cutoff": 0.2}
    assert row["read_support"] == [{"statistic": "gene_split_reads", "scope": "gene", "cutoff": 100},
                                   {"statistic": "junction_total_counts", "scope": "junction", "cutoff": 20}]


@retained_rules
@pytest.mark.parametrize("score", [None, 0.0, 0.1, 0.19])
def test_covered_without_a_splice_candidate_is_assessed_and_zero(tmp_path, score):
    rows = link(tmp_path, [outlier(1, "splicing", False)], [candidate(1, score=score)], [blood(1)])
    row = one(rows, 1)
    assert row["assessable"] is True and row["value"] == 0 and row["basis"] == ["rna_no_outlier"]
    if score is None:
        assert "not scored" in row["rationale"]


@retained_rules
def test_not_expressed_in_blood_is_not_assessable_even_when_covered(tmp_path):
    """PLAN.md 5.2: 'A gene not expressed in blood is not assessable, never negative.'"""
    rows = link(tmp_path, [outlier(1, "splicing", False, gene_split_reads=900)], [candidate(1, score=0.9)], [blood(1, "not_expressed")])
    row = one(rows, 1)
    assert row["assessable"] is False and "not expressed" in row["not_assessable_reason"]


def test_a_called_outlier_comes_before_the_blood_reference(tmp_path):
    """PLAN.md 5.2: 'Observed RNA evidence outranks prediction.' A called expression outlier
    counts although the reference says the gene is not expressed in blood."""
    rows = link(tmp_path, [outlier(1, "expression", True)], [candidate(1)], [blood(1, "not_expressed")])
    assert one(rows, 1)["value"] > 0


@retained_rules
def test_a_relatives_call_does_not_block_evidence_against(tmp_path):
    rows = link(tmp_path, [outlier(1, "splicing", False), outlier(1, "splicing", True, role="relative", sample="M1")], [candidate(1, score=0.6)], [blood(1)])
    assert one(rows, 1)["value"] < 0


@retained_rules
def test_a_call_under_another_gene_name_blocks_evidence_against(tmp_path):
    other = outlier(2, "splicing", True, other_gene_names=["FAKE1"], contig="2")
    rows = link(tmp_path, [outlier(1, "splicing", False), other], [candidate(1, score=0.6)], [blood(1)])
    row = one(rows, 1)
    assert row["value"] == 0 and row["assessable"] is False


@retained_rules
def test_a_call_that_does_not_fit_blocks_evidence_against(tmp_path):
    up = outlier(1, "expression", True, effect_size=4.0)
    rows = link(tmp_path, [outlier(1, "splicing", False), up], [candidate(1, score=0.6, consequence="missense_variant")], [blood(1)])
    row = one(rows, 1)
    assert row["value"] == 0 and row["assessable"] is True and row["basis"] == []


@retained_rules
def test_a_far_junction_gives_no_evidence_against_unless_configured(tmp_path):
    far = outlier(1, "splicing", False, start=1_100_000, end=1_100_500)
    rows = link(tmp_path, [far], [candidate(1, score=0.6)], [blood(1)])
    assert one(rows, 1)["assessable"] is False
    rows = link(tmp_path / "b", [far], [candidate(1, score=0.6)], [blood(1)], config={"against_requires_nearby_junction": False})
    assert one(rows, 1)["value"] < 0


@retained_rules
def test_a_far_splicing_outlier_does_not_fit(tmp_path):
    far = outlier(1, "splicing", True, start=1_100_000, end=1_100_500)
    row = one(link(tmp_path, [far], [candidate(1)], [blood(1)]), 1)
    assert row["value"] == 0 and row["assessable"] is True


@retained_rules
def test_gene_matched_through_the_ensembl_identifier(tmp_path):
    line = outlier(1, "splicing", True, gene_id=gene(1)[2])
    rows = link(tmp_path, [line], [candidate(1)], [blood(1)])
    row = one(rows, 1)
    assert row["value"] > 0
    assert any(s["contract"].startswith("candidates/") for s in row["sources"])


def test_an_unmapped_call_with_the_symbol_counts_for(tmp_path):
    """A count matrix keyed by gene symbols gives lines with gene_mapped false and no
    gene_id (contracts/README.md, 'After the scope change'); such a line stands behind
    evidence for the gene of that symbol."""
    line = outlier(1, "expression", True, gene_mapped=False, gene_id=None, ensembl_gene_id=None)
    rows = link(tmp_path, [line], [candidate(1)], [blood(1)])
    assert one(rows, 1)["value"] > 0 and one(rows, 1)["basis"] == ["rna_expression_outlier"]


def test_lines_of_another_case_are_not_read(tmp_path):
    rows = link(tmp_path, [outlier(1, "expression", True, case="OTHER")], [candidate(1)], [blood(1)])
    assert one(rows, 1)["assessable"] is False
    rows = link(tmp_path / "same", [outlier(1, "expression", True)], [candidate(1)], [blood(1)])
    assert one(rows, 1)["value"] > 0, "the same line in the candidate's case counts, so the case is what decided"


def test_a_relatives_call_is_not_the_probands(tmp_path):
    rows = link(tmp_path, [outlier(1, "expression", True, role="relative", sample="M1")], [candidate(1)], [blood(1)])
    assert (one(rows, 1)["value"], one(rows, 1)["assessable"]) == (0, False)


def test_a_header_only_outlier_table_gives_no_evidence(tmp_path):
    rows = link(tmp_path, [], [candidate(1), candidate(2, score=0.9)], [blood(1), blood(2)])
    assert all(r["assessable"] is False and r["value"] == 0 for r in rows) and len(rows) == 2


def test_a_gene_only_candidate_is_not_assessable_even_with_a_call(tmp_path):
    rows = link(tmp_path, [outlier(1, "expression", True)], [candidate(1, None, moi="ANY")], [blood(1)])
    row = one(rows, 1)
    assert row["assessable"] is False and row["variant_keys"] == []


@retained_rules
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


@retained_rules
def test_an_allelic_call_at_the_variant_fits_and_elsewhere_does_not(tmp_path):
    rows = link(tmp_path, [outlier(1, "allelic", True)], [candidate(1, consequence="missense_variant", score=None)], [blood(1)])
    assert one(rows, 1)["basis"] == ["rna_allelic_outlier"]
    rows = link(tmp_path / "b", [outlier(1, "allelic", True)], [candidate(1, "1-1000900-A-G", consequence="missense_variant", score=None)], [blood(1)])
    assert one(rows, 1)["value"] == 0


@retained_rules
def test_positive_rows_copy_the_call_cutoffs_of_their_line(tmp_path):
    row = one(link(tmp_path, [outlier(1, "splicing", True)], [candidate(1)], [blood(1)]), 1)
    assert row["call_cutoffs"] == [{"tag": "rna_splicing_outlier", "p_statistic": "padj_gene", "p_at_most": 0.1, "effect_statistic": "deltaPsi", "effect_at_least": 0.3}]


@retained_rules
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
        link(tmp_path, [outlier(1, "expression", True, genome_build="GRCh37")], [candidate(1)], [blood(1)])


def test_an_invalid_input_is_refused(tmp_path):
    """The whole table is validated before any line is set aside: a splicing row that
    breaks outliers/0.9 still refuses the file, as a broken expression row does."""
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


@retained_rules
def test_config_file_overrides_the_read_support(tmp_path):
    config = tmp_path / "c.json"
    config.write_text(json.dumps({"read_support": [{"statistic": "gene_split_reads", "cutoff": 600}, {"statistic": "junction_total_counts", "cutoff": 20}]}))
    out = tmp_path / "out"
    assert rel.main(["--input", str(HAND), "--output", str(out), "--config", str(config)]) == 0
    rows = cio.read_jsonl(out / "evidence.jsonl")
    assert one(rows, 3)["assessable"] is False
    assert rel.main(["--input", str(HAND), "--output", str(tmp_path / "plain")]) == 0
    assert one(cio.read_jsonl(tmp_path / "plain" / "evidence.jsonl"), 3)["value"] < 0, "FAKE3 has 520 reads: against at the default of 100, below the gate"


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


@both_sides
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


@both_sides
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


@retained_rules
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


@both_sides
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


@retained_rules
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


# ------------------------------ properties of the exclusion (expression rows only)


@st.composite
def foreign_rows(draw, cands: list[dict]):
    """Splicing and allelic rows of any shape outliers/0.9 allows, aimed at the candidates:
    any sample and case, the candidate's gene by either identifier, by symbol only, under
    another symbol or in other_gene_names; junctions and allelic sites at the variants and
    far from them; any read counts, effect sizes, p-values and cut-offs. is_outlier follows
    from the cut-offs, as the contract requires."""
    schema = cio.load_schema("outliers", SD)
    numbers = sorted({int(c["gene_id"][-1]) for c in cands})
    positions = [int(c["variant_key"].split("-")[1]) for c in cands if c["variant_key"]] or [1_000_000]
    keys = [c["variant_key"] for c in cands if c["variant_key"]]
    symbols = [gene(n)[1] for n in range(1, 10)] + ["OLD1"]
    unit = st.sampled_from([0.0, 1e-12, 0.001, 0.049, 0.05, 0.1, 0.5, 1.0])
    counts = st.sampled_from([0, 1, 19, 20, 99, 100, 5000])
    rows = []
    for _ in range(draw(st.integers(1, 6))):
        kind = draw(st.sampled_from(FOREIGN))
        n = draw(st.sampled_from(numbers + [9]))
        gid, sym, ens = gene(n)
        role = draw(st.sampled_from(["proband", "proband", "proband", "relative", "other"]))
        row = dict.fromkeys(schema["x-columns"])
        mapped = draw(st.booleans())
        row.update(case_id=draw(st.sampled_from([CASE, CASE, CASE, "OTHER", None])), sample_id={"proband": "P1", "relative": "M1", "other": "X1"}[role], sample_role=role,
                   gene_mapped=mapped, gene_id=draw(st.sampled_from([gid, ens])) if mapped else None, ensembl_gene_id=draw(st.sampled_from([ens, None])) if mapped else None,
                   gene_symbol=draw(st.sampled_from([sym, sym, "OLD1", gene(9)[1]])), other_gene_names=draw(st.lists(st.sampled_from(symbols), max_size=3, unique=True)),
                   outlier_type=kind, genome_build="GRCh38", padj_cutoff=draw(st.sampled_from([0.0, 0.01, 0.05, 0.1, 0.99])),
                   effect_cutoff=draw(st.sampled_from([None, 0.001, 0.3, 0.8, 50.0])), p_value=draw(st.none() | unit), padj=draw(unit),
                   effect_size=draw(st.none() | st.sampled_from([0.0, 0.3, -0.3, 0.95]) | st.floats(-1e6, 1e6, allow_nan=False)),
                   strand=draw(st.sampled_from(["+", "-", None])), tool=draw(st.sampled_from(["FRASER", "MAE", "by hand"])), tool_version="synthetic")
        row["effect_metric"] = draw(st.sampled_from(["deltaPsi", "altRatio", "log2FC"])) if row["effect_size"] is not None else draw(st.sampled_from([None, "deltaPsi"]))
        at = draw(st.sampled_from(positions)) + draw(st.sampled_from([0, 1, -1, 10, -250, 250, 251, 40_000, -2_000_000]))
        if kind == "splicing":
            start = max(1, at)
            row.update(padj_used=draw(st.sampled_from(["padj", "padj_gene"])), contig=draw(st.sampled_from([str(n), str(n), "X"])), start=start,
                       end=start + draw(st.sampled_from([0, 1, 60, 500, 99_999, 100_000, 2_445_976])), p_value_gene=draw(st.none() | unit), padj_gene=draw(unit),
                       junction_counts=draw(counts), junction_total_counts=draw(counts), gene_split_reads=draw(st.none() | counts))
        else:
            row.update(padj_used="padj", contig=str(n), start=max(1, at), end=max(1, at), variant_key=draw(st.sampled_from(keys + [f"{n}-{max(1, at)}-A-G", None])),
                       ref_count=draw(st.none() | counts), alt_count=draw(st.none() | counts))
        used, cut = row[row["padj_used"]], row["effect_cutoff"]
        row["is_outlier"] = used <= row["padj_cutoff"] and (cut is None or (row["effect_size"] is not None and abs(row["effect_size"]) >= cut))
        rows.append(row)
    unique: dict[tuple, dict] = {}
    for row in rows:
        unique.setdefault(tuple(json.dumps(row[column]) for column in schema["x-unique"]), row)
    rows = list(unique.values())
    assert cio.validate_rows(rows, schema) == [], "the strategy writes rows the contract accepts"
    return rows


@st.composite
def accepted_cases(draw):
    """A small case as the project's writer gives it: expression rows only, called or not,
    in either direction, for up to three genes with one or two variants each."""
    numbers = draw(st.lists(st.integers(1, 8), min_size=1, max_size=3, unique=True))
    outliers, cands, bloods = [], [], []
    for n in numbers:
        base = n * 1_000_000
        moi = draw(st.sampled_from(["AD", "AR"]))
        if draw(st.sampled_from([True, True, True, False])):
            for offset in draw(st.lists(st.integers(-800, 1300), min_size=1, max_size=2, unique=True)):
                cands.append(candidate(n, f"{n}-{base + offset}-A-G", moi=moi, score=draw(st.sampled_from(SCORES)), consequence=draw(st.sampled_from(CONSEQUENCES))))
        else:
            cands.append(candidate(n, None, moi="ANY"))
        status = draw(st.sampled_from([None, "expressed", "not_expressed", "unknown"]))
        if status:
            bloods.append(blood(n, status))
        if draw(st.booleans()):
            ens = gene(n)[2]
            effect = draw(st.sampled_from([None, -5.0, -0.5, 0.5, 5.0]))
            outliers.append(outlier(n, "expression", draw(st.booleans()), effect_size=effect, effect_metric="zScore" if effect is not None else None,
                                    gene_id=draw(st.sampled_from([gene(n)[0], ens]))))
        if draw(st.booleans()):
            outliers.append(outlier(n, "expression", True, role="relative", sample="M1"))
    return outliers, cands, bloods


@PROPERTY
@given(st.data())
def test_property_no_splicing_or_allelic_row_changes_the_evidence_rows(tmp_path, data):
    """Whatever a splicing or an allelic row holds, and however many there are, the
    evidence rows written for every gene are the rows written without it: same value,
    tier, tags, assessability, reason, rationale, cut-offs, identifier and quoted lines.
    Only the checksum of the table differs, because it is another file. No such line is
    quoted, the links table traces none, and the run counts each of them as not read."""
    outliers, cands, bloods = data.draw(accepted_cases())
    foreign = data.draw(foreign_rows(cands))
    mixed = outliers + foreign
    data.draw(st.randoms(use_true_random=False)).shuffle(mixed)
    folder = tmp_path / f"{hashlib.sha256(repr((outliers, cands, bloods, foreign)).encode()).hexdigest()[:10]}-{next(_RUNS)}"
    plain_paths = write_inputs(folder / "plain", outliers, cands, bloods)
    mixed_paths = write_inputs(folder / "mixed", mixed, cands, bloods)
    defaults = rel.load_defaults(None)
    plain_records, mixed_records, notes = [], [], {}
    plain = rel.link_files(plain_paths["outliers"], plain_paths["candidates"], plain_paths["blood"], defaults, "2026-12-06", plain_records)
    got = rel.link_files(mixed_paths["outliers"], mixed_paths["candidates"], mixed_paths["blood"], defaults, "2026-12-06", mixed_records, not_read_out=notes)
    assert _without_table_checksum(got) == _without_table_checksum(plain)
    assert _without_table_checksum(mixed_records) == _without_table_checksum(plain_records)
    assert all(row["value"] >= 0 for row in got)
    assert _quoted_kinds_anywhere(got, mixed_records) <= {"expression"}
    assert notes["counts"] == {kind: {"rows": sum(1 for r in foreign if r["outlier_type"] == kind),
                                      "called": sum(1 for r in foreign if r["outlier_type"] == kind and r["is_outlier"])} for kind in FOREIGN}
    assert cio.check_file_sources(got, {p.name: p for p in mixed_paths.values() if p}, SD) == []


@PROPERTY
@given(st.data())
def test_property_a_mixed_table_reads_as_its_expression_rows(tmp_path, data):
    """The same from the other side, on the cases the rules were tested with: a table of
    splicing, expression and allelic lines gives the rows of its expression lines alone."""
    outliers, cands, bloods = data.draw(cases())
    folder = tmp_path / f"{hashlib.sha256(repr((outliers, cands, bloods)).encode()).hexdigest()[:10]}-{next(_RUNS)}"
    full = link(folder / "full", outliers, cands, bloods)
    kept = link(folder / "kept", [o for o in outliers if o["outlier_type"] == "expression"], cands, bloods)
    assert _without_table_checksum(full) == _without_table_checksum(kept)
    assert all(row["value"] >= 0 for row in full)
    assert all(row["basis"] in ([], ["rna_expression_outlier"]) for row in full)


# ------------------------------------------------------------------ snapshot


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    from inline_snapshot import snapshot

    from clawbio.common import demo_runner

    assert demo_runner.demo_outputs("rna-evidence-linker", tmp_path) == snapshot({'evidence.jsonl': """\
{"contract": "evidence-row/1.0", "evidence_id": "RNADEMO.rna-evidence-linker.4f5a60cecac94c13", "case_id": "RNADEMO", "gene_id": "HGNC:99999901", "gene_symbol": "FAKE1", "moi": "AD", "genome_build": "GRCh38", "variant_keys": ["1-1500250-G-A"], "modality": "rna", "line": "observed_outlier", "basis": ["rna_expression_outlier"], "value": 1.0, "tier": "moderate", "assessable": true, "rationale": "A called expression outlier of the proband in FAKE1 (zScore -5.2), in the direction the variant's predicted effect gives; the variant is scored 0.74 by SpliceAI.", "sources": [{"type": "file", "id": "outliers.tsv", "sha256": "e032b4b8e13a7dffdc401b9040e843b8214d9f4aff59e3dad5549e8c1969dd38", "contract": "outliers/0.9", "published": null, "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tENSG99999999901\\tFAKE1\\tENSG99999999901\\t\\texpression\\ttrue\\tpadj\\t0.05\\t\\tGRCh38\\t\\t\\t\\t\\t\\t-5.2\\tzScore\\t4e-09\\t0.0004\\t\\t\\t\\t\\t\\t148\\t151.7\\t\\t\\tOUTRIDER\\tsynthetic", "locator": "RNA-PROBAND, FAKE1, expression, called", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "candidates.tsv", "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09", "contract": "candidates/1.0", "published": null, "quote": "RNADEMO\\tHGNC:99999901\\tFAKE1\\tENSG99999999901\\tAD\\tGRCh38\\t1-1500250-G-A\\t0/1\\tsplice_region_variant\\tENST99999999901.1\\tc.250+5G>A\\tp.?\\t\\t0.74\\tsynthetic SpliceAI delta score", "locator": "FAKE1, 1-1500250-G-A, spliceai_score", "retrieved": "2026-12-06", "verified": true}], "producer": {"skill": "rna-evidence-linker", "version": "0.1.2", "model": null, "effort": null}, "call_cutoffs": [{"tag": "rna_expression_outlier", "p_statistic": "padj", "p_at_most": 0.05, "effect_statistic": "zScore", "effect_at_least": null}]}
{"contract": "evidence-row/1.0", "evidence_id": "RNADEMO.rna-evidence-linker.942d91eb52765b5a", "case_id": "RNADEMO", "gene_id": "HGNC:99999902", "gene_symbol": "FAKE2", "moi": "AR", "genome_build": "GRCh38", "variant_keys": ["2-2200500-CA-C"], "modality": "rna", "line": "observed_outlier", "basis": ["rna_expression_outlier"], "value": 1.0, "tier": "moderate", "assessable": true, "rationale": "A called expression outlier of the proband in FAKE2 (zScore -4.1), in the direction the variant's predicted effect gives; the variant is not scored for splicing.", "sources": [{"type": "file", "id": "outliers.tsv", "sha256": "e032b4b8e13a7dffdc401b9040e843b8214d9f4aff59e3dad5549e8c1969dd38", "contract": "outliers/0.9", "published": null, "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tENSG99999999902\\tFAKE2\\tENSG99999999902\\t\\texpression\\ttrue\\tpadj\\t0.05\\t\\tGRCh38\\t\\t\\t\\t\\t\\t-4.1\\tzScore\\t1e-08\\t0.003\\t\\t\\t\\t\\t\\t37\\t35.2\\t\\t\\tOUTRIDER\\tsynthetic", "locator": "RNA-PROBAND, FAKE2, expression, called", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "candidates.tsv", "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09", "contract": "candidates/1.0", "published": null, "quote": "RNADEMO\\tHGNC:99999902\\tFAKE2\\tENSG99999999902\\tAR\\tGRCh38\\t2-2200500-CA-C\\t0/1\\tframeshift_truncation\\tENST99999999902.1\\tc.410del\\tp.(Gln137fs)\\t\\t\\t", "locator": "FAKE2, 2-2200500-CA-C, spliceai_score", "retrieved": "2026-12-06", "verified": true}], "producer": {"skill": "rna-evidence-linker", "version": "0.1.2", "model": null, "effort": null}, "call_cutoffs": [{"tag": "rna_expression_outlier", "p_statistic": "padj", "p_at_most": 0.05, "effect_statistic": "zScore", "effect_at_least": null}]}
{"contract": "evidence-row/1.0", "evidence_id": "RNADEMO.rna-evidence-linker.bfe99bf951147ba3", "case_id": "RNADEMO", "gene_id": "HGNC:99999902", "gene_symbol": "FAKE2", "moi": "AR", "genome_build": "GRCh38", "variant_keys": ["2-2203000-G-T"], "modality": "rna", "line": "observed_outlier", "basis": ["rna_expression_outlier"], "value": 1.0, "tier": "moderate", "assessable": true, "rationale": "A called expression outlier of the proband in FAKE2 (zScore -4.1), in the direction the variant's predicted effect gives; the variant is scored 0.01 by SpliceAI.", "sources": [{"type": "file", "id": "outliers.tsv", "sha256": "e032b4b8e13a7dffdc401b9040e843b8214d9f4aff59e3dad5549e8c1969dd38", "contract": "outliers/0.9", "published": null, "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tENSG99999999902\\tFAKE2\\tENSG99999999902\\t\\texpression\\ttrue\\tpadj\\t0.05\\t\\tGRCh38\\t\\t\\t\\t\\t\\t-4.1\\tzScore\\t1e-08\\t0.003\\t\\t\\t\\t\\t\\t37\\t35.2\\t\\t\\tOUTRIDER\\tsynthetic", "locator": "RNA-PROBAND, FAKE2, expression, called", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "candidates.tsv", "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09", "contract": "candidates/1.0", "published": null, "quote": "RNADEMO\\tHGNC:99999902\\tFAKE2\\tENSG99999999902\\tAR\\tGRCh38\\t2-2203000-G-T\\t0/1\\tstop_gained\\tENST99999999902.1\\tc.733G>T\\tp.(Glu245*)\\t\\t0.01\\tsynthetic SpliceAI delta score", "locator": "FAKE2, 2-2203000-G-T, spliceai_score", "retrieved": "2026-12-06", "verified": true}], "producer": {"skill": "rna-evidence-linker", "version": "0.1.2", "model": null, "effort": null}, "call_cutoffs": [{"tag": "rna_expression_outlier", "p_statistic": "padj", "p_at_most": 0.05, "effect_statistic": "zScore", "effect_at_least": null}]}
{"contract": "evidence-row/1.0", "evidence_id": "RNADEMO.rna-evidence-linker.83780cc55bf1eea3", "case_id": "RNADEMO", "gene_id": "HGNC:99999903", "gene_symbol": "FAKE3", "moi": "AD", "genome_build": "GRCh38", "variant_keys": ["3-3300400-A-G"], "modality": "rna", "line": "observed_outlier", "basis": [], "value": 0, "tier": null, "assessable": false, "rationale": "No splicing test of FAKE3 mapped to its identifier was read from the proband's RNA table; the RNA says nothing either way. The proband's expression of FAKE3 was tested and not called, which is never evidence against a variant.", "sources": [{"type": "file", "id": "blood_expression.tsv", "sha256": "8ebcae4f85a7d002c6c896d7837734f74332cdc04dafc89cff43427386dcdc66", "contract": "blood-expression/1.0", "published": null, "quote": "\\tHGNC:99999903\\tFAKE3\\tENSG99999999903\\texpressed\\t22.4\\tsynthetic whole-blood reference\\tsynthetic-1\\t2026-12-06", "locator": "FAKE3, expressed", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "candidates.tsv", "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09", "contract": "candidates/1.0", "published": null, "quote": "RNADEMO\\tHGNC:99999903\\tFAKE3\\tENSG99999999903\\tAD\\tGRCh38\\t3-3300400-A-G\\t0/1\\tsplice_region_variant\\tENST99999999903.1\\tc.300-4A>G\\tp.?\\t\\t0.45\\tsynthetic SpliceAI delta score", "locator": "FAKE3, 3-3300400-A-G, spliceai_score", "retrieved": "2026-12-06", "verified": true}], "producer": {"skill": "rna-evidence-linker", "version": "0.1.2", "model": null, "effort": null}, "not_assessable_reason": "No splicing test of the gene was read from the proband's RNA table."}
{"contract": "evidence-row/1.0", "evidence_id": "RNADEMO.rna-evidence-linker.06af2048c0f2f2f4", "case_id": "RNADEMO", "gene_id": "HGNC:99999904", "gene_symbol": "FAKE4", "moi": "AD", "genome_build": "GRCh38", "variant_keys": ["4-4400300-T-C"], "modality": "rna", "line": "observed_outlier", "basis": [], "value": 0, "tier": null, "assessable": false, "rationale": "FAKE4 is not expressed in whole blood by the reference, so RNA from blood cannot test the variant.", "sources": [{"type": "file", "id": "blood_expression.tsv", "sha256": "8ebcae4f85a7d002c6c896d7837734f74332cdc04dafc89cff43427386dcdc66", "contract": "blood-expression/1.0", "published": null, "quote": "\\tHGNC:99999904\\tFAKE4\\tENSG99999999904\\tnot_expressed\\t0.2\\tsynthetic whole-blood reference\\tsynthetic-1\\t2026-12-06", "locator": "FAKE4, not_expressed", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "candidates.tsv", "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09", "contract": "candidates/1.0", "published": null, "quote": "RNADEMO\\tHGNC:99999904\\tFAKE4\\tENSG99999999904\\tAD\\tGRCh38\\t4-4400300-T-C\\t0/1\\tsplice_region_variant\\tENST99999999904.1\\tc.88+6T>C\\tp.?\\t\\t0.38\\tsynthetic SpliceAI delta score", "locator": "FAKE4, 4-4400300-T-C, spliceai_score", "retrieved": "2026-12-06", "verified": true}], "producer": {"skill": "rna-evidence-linker", "version": "0.1.2", "model": null, "effort": null}, "not_assessable_reason": "Gene not expressed in whole blood (blood_status not_expressed)."}
{"contract": "evidence-row/1.0", "evidence_id": "RNADEMO.rna-evidence-linker.edc56a01d5dd63eb", "case_id": "RNADEMO", "gene_id": "HGNC:99999905", "gene_symbol": "FAKE5", "moi": "AR", "genome_build": "GRCh38", "variant_keys": ["5-5500200-G-A"], "modality": "rna", "line": "observed_outlier", "basis": [], "value": 0, "tier": null, "assessable": true, "rationale": "The proband has called expression outlier(s) in FAKE5, none that fits the variant's position and predicted effect; nothing in the RNA bears on this variant.", "sources": [], "producer": {"skill": "rna-evidence-linker", "version": "0.1.2", "model": null, "effort": null}}
{"contract": "evidence-row/1.0", "evidence_id": "RNADEMO.rna-evidence-linker.330390edf9d41889", "case_id": "RNADEMO", "gene_id": "HGNC:99999906", "gene_symbol": "FAKE6", "moi": "AD", "genome_build": "GRCh38", "variant_keys": ["6-6600700-C-T"], "modality": "rna", "line": "observed_outlier", "basis": [], "value": 0, "tier": null, "assessable": false, "rationale": "No splicing test of FAKE6 mapped to its identifier was read from the proband's RNA table; the RNA says nothing either way. The proband's expression of FAKE6 was tested and not called, which is never evidence against a variant.", "sources": [{"type": "file", "id": "blood_expression.tsv", "sha256": "8ebcae4f85a7d002c6c896d7837734f74332cdc04dafc89cff43427386dcdc66", "contract": "blood-expression/1.0", "published": null, "quote": "\\tHGNC:99999906\\tFAKE6\\tENSG99999999906\\texpressed\\t15.0\\tsynthetic whole-blood reference\\tsynthetic-1\\t2026-12-06", "locator": "FAKE6, expressed", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "candidates.tsv", "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09", "contract": "candidates/1.0", "published": null, "quote": "RNADEMO\\tHGNC:99999906\\tFAKE6\\tENSG99999999906\\tAD\\tGRCh38\\t6-6600700-C-T\\t0/1\\tmissense_variant\\t\\t\\t\\t\\t0.05\\tsynthetic SpliceAI delta score", "locator": "FAKE6, 6-6600700-C-T, spliceai_score", "retrieved": "2026-12-06", "verified": true}], "producer": {"skill": "rna-evidence-linker", "version": "0.1.2", "model": null, "effort": null}, "not_assessable_reason": "No splicing test of the gene was read from the proband's RNA table."}
{"contract": "evidence-row/1.0", "evidence_id": "RNADEMO.rna-evidence-linker.608b35304301a9d7", "case_id": "RNADEMO", "gene_id": "HGNC:99999906", "gene_symbol": "FAKE6", "moi": "AD", "genome_build": "GRCh38", "variant_keys": ["6-6640000-G-A"], "modality": "rna", "line": "observed_outlier", "basis": [], "value": 0, "tier": null, "assessable": false, "rationale": "No splicing test of FAKE6 mapped to its identifier was read from the proband's RNA table; the RNA says nothing either way. The proband's expression of FAKE6 was tested and not called, which is never evidence against a variant.", "sources": [{"type": "file", "id": "blood_expression.tsv", "sha256": "8ebcae4f85a7d002c6c896d7837734f74332cdc04dafc89cff43427386dcdc66", "contract": "blood-expression/1.0", "published": null, "quote": "\\tHGNC:99999906\\tFAKE6\\tENSG99999999906\\texpressed\\t15.0\\tsynthetic whole-blood reference\\tsynthetic-1\\t2026-12-06", "locator": "FAKE6, expressed", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "candidates.tsv", "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09", "contract": "candidates/1.0", "published": null, "quote": "RNADEMO\\tHGNC:99999906\\tFAKE6\\tENSG99999999906\\tAD\\tGRCh38\\t6-6640000-G-A\\t0/1\\tsplice_region_variant\\tENST99999999906.1\\tc.512+3G>A\\tp.?\\t\\t0.31\\tsynthetic SpliceAI delta score", "locator": "FAKE6, 6-6640000-G-A, spliceai_score", "retrieved": "2026-12-06", "verified": true}], "producer": {"skill": "rna-evidence-linker", "version": "0.1.2", "model": null, "effort": null}, "not_assessable_reason": "No splicing test of the gene was read from the proband's RNA table."}
{"contract": "evidence-row/1.0", "evidence_id": "RNADEMO.rna-evidence-linker.136380519d4db025", "case_id": "RNADEMO", "gene_id": "HGNC:99999907", "gene_symbol": "FAKE7", "moi": "ANY", "genome_build": "GRCh38", "variant_keys": [], "modality": "rna", "line": "observed_outlier", "basis": [], "value": 0, "tier": null, "assessable": false, "rationale": "The candidate names no variant, and an RNA row that counts names exactly one; 1 called outlier line(s) of the proband name the gene or its junction, and no variant can be tied to them.", "sources": [{"type": "file", "id": "outliers.tsv", "sha256": "e032b4b8e13a7dffdc401b9040e843b8214d9f4aff59e3dad5549e8c1969dd38", "contract": "outliers/0.9", "published": null, "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tENSG99999999907\\tFAKE7\\tENSG99999999907\\t\\texpression\\ttrue\\tpadj\\t0.05\\t\\tGRCh38\\t\\t\\t\\t\\t\\t-3.6\\tzScore\\t3e-07\\t0.002\\t\\t\\t\\t\\t\\t52\\t49.8\\t\\t\\tOUTRIDER\\tsynthetic", "locator": "RNA-PROBAND, FAKE7, expression, called", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "blood_expression.tsv", "sha256": "8ebcae4f85a7d002c6c896d7837734f74332cdc04dafc89cff43427386dcdc66", "contract": "blood-expression/1.0", "published": null, "quote": "\\tHGNC:99999907\\tFAKE7\\t\\tunknown\\t\\tsynthetic whole-blood reference\\tsynthetic-1\\t2026-12-06", "locator": "FAKE7, unknown", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "candidates.tsv", "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09", "contract": "candidates/1.0", "published": null, "quote": "RNADEMO\\tHGNC:99999907\\tFAKE7\\t\\tANY\\tGRCh38\\t\\t\\t\\t\\t\\t\\t\\t\\t", "locator": "FAKE7, no variant, spliceai_score", "retrieved": "2026-12-06", "verified": true}], "producer": {"skill": "rna-evidence-linker", "version": "0.1.2", "model": null, "effort": null}, "not_assessable_reason": "Candidate without a variant: RNA evidence is tied to one variant. The called outlier lines of the gene are cited by this row and listed in the report."}
{"contract": "evidence-row/1.0", "evidence_id": "RNADEMO.rna-evidence-linker.847451062bb6c9ac", "case_id": "RNADEMO", "gene_id": "HGNC:99999908", "gene_symbol": "FAKE8", "moi": "AD", "genome_build": "GRCh38", "variant_keys": ["8-8800100-A-T"], "modality": "rna", "line": "observed_outlier", "basis": [], "value": 0, "tier": null, "assessable": false, "rationale": "No splicing test of FAKE8 mapped to its identifier was read from the proband's RNA table; the RNA says nothing either way.", "sources": [{"type": "file", "id": "blood_expression.tsv", "sha256": "8ebcae4f85a7d002c6c896d7837734f74332cdc04dafc89cff43427386dcdc66", "contract": "blood-expression/1.0", "published": null, "quote": "\\tHGNC:99999908\\tFAKE8\\tENSG99999999908\\texpressed\\t6.6\\tsynthetic whole-blood reference\\tsynthetic-1\\t2026-12-06", "locator": "FAKE8, expressed", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "candidates.tsv", "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09", "contract": "candidates/1.0", "published": null, "quote": "RNADEMO\\tHGNC:99999908\\tFAKE8\\tENSG99999999908\\tAD\\tGRCh38\\t8-8800100-A-T\\t0/1\\tmissense_variant\\t\\t\\t\\t\\t\\t", "locator": "FAKE8, 8-8800100-A-T, spliceai_score", "retrieved": "2026-12-06", "verified": true}], "producer": {"skill": "rna-evidence-linker", "version": "0.1.2", "model": null, "effort": null}, "not_assessable_reason": "No splicing test of the gene was read from the proband's RNA table."}
{"contract": "evidence-row/1.0", "evidence_id": "RNADEMO.rna-evidence-linker.94ba24d7ddb2625d", "case_id": "RNADEMO", "gene_id": "HGNC:99999908", "gene_symbol": "FAKE8", "moi": "AD", "genome_build": "GRCh38", "variant_keys": ["8-8850120-C-T"], "modality": "rna", "line": "observed_outlier", "basis": [], "value": 0, "tier": null, "assessable": false, "rationale": "No splicing test of FAKE8 mapped to its identifier was read from the proband's RNA table; the RNA says nothing either way.", "sources": [{"type": "file", "id": "blood_expression.tsv", "sha256": "8ebcae4f85a7d002c6c896d7837734f74332cdc04dafc89cff43427386dcdc66", "contract": "blood-expression/1.0", "published": null, "quote": "\\tHGNC:99999908\\tFAKE8\\tENSG99999999908\\texpressed\\t6.6\\tsynthetic whole-blood reference\\tsynthetic-1\\t2026-12-06", "locator": "FAKE8, expressed", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "candidates.tsv", "sha256": "62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09", "contract": "candidates/1.0", "published": null, "quote": "RNADEMO\\tHGNC:99999908\\tFAKE8\\tENSG99999999908\\tAD\\tGRCh38\\t8-8850120-C-T\\t0/1\\tmissense_variant\\t\\t\\t\\t\\t\\t", "locator": "FAKE8, 8-8850120-C-T, spliceai_score", "retrieved": "2026-12-06", "verified": true}], "producer": {"skill": "rna-evidence-linker", "version": "0.1.2", "model": null, "effort": null}, "not_assessable_reason": "No splicing test of the gene was read from the proband's RNA table."}
""", 'report.md': """\
# RNA evidence linker report

**Inputs**: `outliers.tsv` (outliers/0.9), `candidates.tsv` (candidates/1.0), `blood_expression.tsv` (blood-expression/1.0)  \n\
**Skill version**: 0.1.2  \n\
**Rows written**: 11 on the RNA line (`evidence.jsonl`, evidence-row/1.0)

| Outcome | Rows | Meaning |
|---|---|---|
| evidence for | 3 | A called expression outlier of the proband fits the variant's predicted effect |
| evidence against | 0 | Needs a splicing test with reads at the variant. Splicing rows are not read, so no row is against: the RNA supports a variant or is silent |
| assessed, nothing | 1 | The RNA was read and bears on nothing for this variant (value 0) |
| not assessable | 7 | The RNA cannot say anything for this variant (value 0, never negative) |

## Rows

| Gene | Mode | Variant | Splice prediction | Blood | Outcome | Observation | Value | Tier | Reason |
|---|---|---|---|---|---|---|---|---|---|
| FAKE1 (HGNC:99999901) | AD | 1-1500250-G-A | candidate | expressed | positive | expression | 1 | moderate | called_expression |
| FAKE2 (HGNC:99999902) | AR | 2-2200500-CA-C | not_scored | expressed | positive | expression | 1 | moderate | called_expression |
| FAKE2 (HGNC:99999902) | AR | 2-2203000-G-T | argues_against | expressed | positive | expression | 1 | moderate | called_expression |
| FAKE3 (HGNC:99999903) | AD | 3-3300400-A-G | candidate | expressed | not_assessable | - | 0 | - | not_tested |
| FAKE4 (HGNC:99999904) | AD | 4-4400300-T-C | candidate | not_expressed | not_assessable | - | 0 | - | not_expressed |
| FAKE5 (HGNC:99999905) | AR | 5-5500200-G-A | argues_against | expressed | no_effect | - | 0 | - | called_not_fitting |
| FAKE6 (HGNC:99999906) | AD | 6-6600700-C-T | argues_against | expressed | not_assessable | - | 0 | - | not_tested |
| FAKE6 (HGNC:99999906) | AD | 6-6640000-G-A | candidate | expressed | not_assessable | - | 0 | - | not_tested |
| FAKE7 (HGNC:99999907) | ANY | - | - | unknown | not_assessable | - | 0 | - | no_variant |
| FAKE8 (HGNC:99999908) | AD | 8-8800100-A-T | not_scored | expressed | not_assessable | - | 0 | - | not_tested |
| FAKE8 (HGNC:99999908) | AD | 8-8850120-C-T | not_scored | expressed | not_assessable | - | 0 | - | not_tested |

## Called outliers that no row counts

Called outlier lines of the proband that a row of value 0 looked at: a call in the gene of a candidate without a variant, a call that does not fit the variant, one that cannot be compared with it, or one that names the gene under another name or at its junction. None of them counts; each is cited or traced in `tables/rna_links.tsv`.

| Gene | Variant | Reason | Sample | Kind | Where | Effect | Adjusted p | Called at | Gene on the line |
|---|---|---|---|---|---|---|---|---|---|
| FAKE5 (HGNC:99999905) | 5-5500200-G-A | called_not_fitting | RNA-PROBAND | expression | - | zScore 4.4 | 0.012 | padj at most 0.05 | FAKE5 |
| FAKE7 (HGNC:99999907) | - | no_variant | RNA-PROBAND | expression | - | zScore -3.6 | 0.002 | padj at most 0.05 | FAKE7 |

## Outlier rows not read

This skill reads the expression rows of the outlier table and no other kind. rna-expression-outliers, the project's only writer of the table, tests expression only; splicing and allele-specific expression are not assessable from its table, and the absence of such a test is never evidence that the proband has no such outlier.

None: the table holds expression rows only.

## Cut-offs applied

- Outlier rows read: expression. The cut-offs below on read support, junctions and splicing outliers belong to the rules for splicing rows; they are kept in the defaults and were applied to no row of this run.
- Splicing candidate: spliceai_score at least 0.2; at most 0.1 argues against (PLAN.md 5.2, Walker 2023). A called lower-expression outlier fits a splicing candidate.
- Read support before 'tested, nothing called' counts against: gene_split_reads at least 100 (gene level), junction_total_counts at least 20 (junction level), all on one line (project prior).
- A variant is at a junction when it lies within 250 bases of the junction's first or last base (project prior); evidence against needs such a tested junction, and never rests on a junction longer than 100000 bases.
- A called splicing outlier counts 1 with a junction end at the variant and a predicted splice effect, 0.5 on position alone, 0.5 for a variant with a predicted splice effect inside a junction of at most 100000 bases, and nothing otherwise (project prior).
- No blood measurement for a gene: the proband's own reads decide; `not_expressed` always makes the gene not assessable.
- Whether a line is a called outlier is the outlier table's own call, with the cut-offs each line records; positive rows copy them into `call_cutoffs`.

## Limits

- `outliers/0.9` is provisional. Its splicing and allelic rows have no writer in this project and are not read, so evidence against, which needs a splicing test, is never written.
- Splicing was not tested: a splice variant without an expression outlier is not assessable here, never negative.
- Blood RNA cannot show splicing or expression specific to another tissue: a not-assessable or zero row is no statement about the variant.
- The skill cannot tell who wrote a table. Expression rows are read as they stand, with the cut-offs each line records.
- Rows that cite lines of two proband samples for what may be one event are not merged here.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "rna-evidence-linker",
  "version": "0.1.2",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "sha256:e032b4b8e13a7dffdc401b9040e843b8214d9f4aff59e3dad5549e8c1969dd38",
  "datasets": [],
  "summary": {
    "n_rows": 11,
    "n_candidates": 11,
    "outcomes": {
      "positive": 3,
      "negative": 0,
      "no_effect": 1,
      "not_assessable": 7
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
    "outlier_types_read": [
      "expression"
    ],
    "outlier_rows_not_read": {
      "splicing": {
        "rows": 0,
        "called": 0
      },
      "allelic": {
        "rows": 0,
        "called": 0
      }
    },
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
    "outlier_rows_not_read": {
      "counts": {
        "splicing": {
          "rows": 0,
          "called": 0
        },
        "allelic": {
          "rows": 0,
          "called": 0
        }
      },
      "candidate_genes": []
    },
    "rows": [
      {
        "evidence_id": "RNADEMO.rna-evidence-linker.4f5a60cecac94c13",
        "case_id": "RNADEMO",
        "gene_id": "HGNC:99999901",
        "gene_symbol": "FAKE1",
        "moi": "AD",
        "variant_key": "1-1500250-G-A",
        "outcome": "positive",
        "reason": "called_expression",
        "observation": "expression",
        "value": 1.0,
        "tier": "moderate",
        "splice_class": "candidate",
        "blood_status": "expressed",
        "called_not_counted": [],
        "looked_at": [
          {
            "id": "outliers.tsv",
            "sha256": "e032b4b8e13a7dffdc401b9040e843b8214d9f4aff59e3dad5549e8c1969dd38",
            "locator": "RNA-PROBAND, FAKE1, expression, called",
            "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tENSG99999999901\\tFAKE1\\tENSG99999999901\\t\\texpression\\ttrue\\tpadj\\t0.05\\t\\tGRCh38\\t\\t\\t\\t\\t\\t-5.2\\tzScore\\t4e-09\\t0.0004\\t\\t\\t\\t\\t\\t148\\t151.7\\t\\t\\tOUTRIDER\\tsynthetic"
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
        "evidence_id": "RNADEMO.rna-evidence-linker.942d91eb52765b5a",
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
            "sha256": "e032b4b8e13a7dffdc401b9040e843b8214d9f4aff59e3dad5549e8c1969dd38",
            "locator": "RNA-PROBAND, FAKE2, expression, called",
            "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tENSG99999999902\\tFAKE2\\tENSG99999999902\\t\\texpression\\ttrue\\tpadj\\t0.05\\t\\tGRCh38\\t\\t\\t\\t\\t\\t-4.1\\tzScore\\t1e-08\\t0.003\\t\\t\\t\\t\\t\\t37\\t35.2\\t\\t\\tOUTRIDER\\tsynthetic"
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
        "evidence_id": "RNADEMO.rna-evidence-linker.bfe99bf951147ba3",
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
            "sha256": "e032b4b8e13a7dffdc401b9040e843b8214d9f4aff59e3dad5549e8c1969dd38",
            "locator": "RNA-PROBAND, FAKE2, expression, called",
            "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tENSG99999999902\\tFAKE2\\tENSG99999999902\\t\\texpression\\ttrue\\tpadj\\t0.05\\t\\tGRCh38\\t\\t\\t\\t\\t\\t-4.1\\tzScore\\t1e-08\\t0.003\\t\\t\\t\\t\\t\\t37\\t35.2\\t\\t\\tOUTRIDER\\tsynthetic"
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
        "evidence_id": "RNADEMO.rna-evidence-linker.83780cc55bf1eea3",
        "case_id": "RNADEMO",
        "gene_id": "HGNC:99999903",
        "gene_symbol": "FAKE3",
        "moi": "AD",
        "variant_key": "3-3300400-A-G",
        "outcome": "not_assessable",
        "reason": "not_tested",
        "observation": "",
        "value": 0,
        "tier": "",
        "splice_class": "candidate",
        "blood_status": "expressed",
        "called_not_counted": [],
        "looked_at": [
          {
            "id": "blood_expression.tsv",
            "sha256": "8ebcae4f85a7d002c6c896d7837734f74332cdc04dafc89cff43427386dcdc66",
            "locator": "FAKE3, expressed",
            "quote": "\\tHGNC:99999903\\tFAKE3\\tENSG99999999903\\texpressed\\t22.4\\tsynthetic whole-blood reference\\tsynthetic-1\\t2026-12-06"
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
        "evidence_id": "RNADEMO.rna-evidence-linker.edc56a01d5dd63eb",
        "case_id": "RNADEMO",
        "gene_id": "HGNC:99999905",
        "gene_symbol": "FAKE5",
        "moi": "AR",
        "variant_key": "5-5500200-G-A",
        "outcome": "no_effect",
        "reason": "called_not_fitting",
        "observation": "",
        "value": 0,
        "tier": "",
        "splice_class": "argues_against",
        "blood_status": "expressed",
        "called_not_counted": [
          {
            "sample_id": "RNA-PROBAND",
            "outlier_type": "expression",
            "gene_symbol": "FAKE5",
            "gene_id": "ENSG99999999905",
            "where": "",
            "effect": "zScore 4.4",
            "padj_used": "padj",
            "padj": 0.012,
            "padj_cutoff": 0.05,
            "effect_cutoff": null
          }
        ],
        "looked_at": [
          {
            "id": "outliers.tsv",
            "sha256": "e032b4b8e13a7dffdc401b9040e843b8214d9f4aff59e3dad5549e8c1969dd38",
            "locator": "RNA-PROBAND, FAKE5, expression, called",
            "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tENSG99999999905\\tFAKE5\\tENSG99999999905\\t\\texpression\\ttrue\\tpadj\\t0.05\\t\\tGRCh38\\t\\t\\t\\t\\t\\t4.4\\tzScore\\t6e-08\\t0.012\\t\\t\\t\\t\\t\\t310\\t298.4\\t\\t\\tOUTRIDER\\tsynthetic"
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
        "evidence_id": "RNADEMO.rna-evidence-linker.330390edf9d41889",
        "case_id": "RNADEMO",
        "gene_id": "HGNC:99999906",
        "gene_symbol": "FAKE6",
        "moi": "AD",
        "variant_key": "6-6600700-C-T",
        "outcome": "not_assessable",
        "reason": "not_tested",
        "observation": "",
        "value": 0,
        "tier": "",
        "splice_class": "argues_against",
        "blood_status": "expressed",
        "called_not_counted": [],
        "looked_at": [
          {
            "id": "blood_expression.tsv",
            "sha256": "8ebcae4f85a7d002c6c896d7837734f74332cdc04dafc89cff43427386dcdc66",
            "locator": "FAKE6, expressed",
            "quote": "\\tHGNC:99999906\\tFAKE6\\tENSG99999999906\\texpressed\\t15.0\\tsynthetic whole-blood reference\\tsynthetic-1\\t2026-12-06"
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
        "evidence_id": "RNADEMO.rna-evidence-linker.608b35304301a9d7",
        "case_id": "RNADEMO",
        "gene_id": "HGNC:99999906",
        "gene_symbol": "FAKE6",
        "moi": "AD",
        "variant_key": "6-6640000-G-A",
        "outcome": "not_assessable",
        "reason": "not_tested",
        "observation": "",
        "value": 0,
        "tier": "",
        "splice_class": "candidate",
        "blood_status": "expressed",
        "called_not_counted": [],
        "looked_at": [
          {
            "id": "blood_expression.tsv",
            "sha256": "8ebcae4f85a7d002c6c896d7837734f74332cdc04dafc89cff43427386dcdc66",
            "locator": "FAKE6, expressed",
            "quote": "\\tHGNC:99999906\\tFAKE6\\tENSG99999999906\\texpressed\\t15.0\\tsynthetic whole-blood reference\\tsynthetic-1\\t2026-12-06"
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
        "evidence_id": "RNADEMO.rna-evidence-linker.136380519d4db025",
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
            "gene_id": "ENSG99999999907",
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
            "sha256": "e032b4b8e13a7dffdc401b9040e843b8214d9f4aff59e3dad5549e8c1969dd38",
            "locator": "RNA-PROBAND, FAKE7, expression, called",
            "quote": "RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tENSG99999999907\\tFAKE7\\tENSG99999999907\\t\\texpression\\ttrue\\tpadj\\t0.05\\t\\tGRCh38\\t\\t\\t\\t\\t\\t-3.6\\tzScore\\t3e-07\\t0.002\\t\\t\\t\\t\\t\\t52\\t49.8\\t\\t\\tOUTRIDER\\tsynthetic"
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
        "evidence_id": "RNADEMO.rna-evidence-linker.847451062bb6c9ac",
        "case_id": "RNADEMO",
        "gene_id": "HGNC:99999908",
        "gene_symbol": "FAKE8",
        "moi": "AD",
        "variant_key": "8-8800100-A-T",
        "outcome": "not_assessable",
        "reason": "not_tested",
        "observation": "",
        "value": 0,
        "tier": "",
        "splice_class": "not_scored",
        "blood_status": "expressed",
        "called_not_counted": [],
        "looked_at": [
          {
            "id": "blood_expression.tsv",
            "sha256": "8ebcae4f85a7d002c6c896d7837734f74332cdc04dafc89cff43427386dcdc66",
            "locator": "FAKE8, expressed",
            "quote": "\\tHGNC:99999908\\tFAKE8\\tENSG99999999908\\texpressed\\t6.6\\tsynthetic whole-blood reference\\tsynthetic-1\\t2026-12-06"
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
        "evidence_id": "RNADEMO.rna-evidence-linker.94ba24d7ddb2625d",
        "case_id": "RNADEMO",
        "gene_id": "HGNC:99999908",
        "gene_symbol": "FAKE8",
        "moi": "AD",
        "variant_key": "8-8850120-C-T",
        "outcome": "not_assessable",
        "reason": "not_tested",
        "observation": "",
        "value": 0,
        "tier": "",
        "splice_class": "not_scored",
        "blood_status": "expressed",
        "called_not_counted": [],
        "looked_at": [
          {
            "id": "blood_expression.tsv",
            "sha256": "8ebcae4f85a7d002c6c896d7837734f74332cdc04dafc89cff43427386dcdc66",
            "locator": "FAKE8, expressed",
            "quote": "\\tHGNC:99999908\\tFAKE8\\tENSG99999999908\\texpressed\\t6.6\\tsynthetic whole-blood reference\\tsynthetic-1\\t2026-12-06"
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
RNADEMO.rna-evidence-linker.4f5a60cecac94c13	RNADEMO	HGNC:99999901	FAKE1	AD	1-1500250-G-A	positive	called_expression	expression	1.0	moderate	candidate	expressed	0	[{"id":"outliers.tsv","sha256":"e032b4b8e13a7dffdc401b9040e843b8214d9f4aff59e3dad5549e8c1969dd38","locator":"RNA-PROBAND, FAKE1, expression, called","quote":"RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tENSG99999999901\\tFAKE1\\tENSG99999999901\\t\\texpression\\ttrue\\tpadj\\t0.05\\t\\tGRCh38\\t\\t\\t\\t\\t\\t-5.2\\tzScore\\t4e-09\\t0.0004\\t\\t\\t\\t\\t\\t148\\t151.7\\t\\t\\tOUTRIDER\\tsynthetic"},{"id":"candidates.tsv","sha256":"62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09","locator":"FAKE1, 1-1500250-G-A, spliceai_score","quote":"RNADEMO\\tHGNC:99999901\\tFAKE1\\tENSG99999999901\\tAD\\tGRCh38\\t1-1500250-G-A\\t0/1\\tsplice_region_variant\\tENST99999999901.1\\tc.250+5G>A\\tp.?\\t\\t0.74\\tsynthetic SpliceAI delta score"}]
RNADEMO.rna-evidence-linker.942d91eb52765b5a	RNADEMO	HGNC:99999902	FAKE2	AR	2-2200500-CA-C	positive	called_expression	expression	1.0	moderate	not_scored	expressed	0	[{"id":"outliers.tsv","sha256":"e032b4b8e13a7dffdc401b9040e843b8214d9f4aff59e3dad5549e8c1969dd38","locator":"RNA-PROBAND, FAKE2, expression, called","quote":"RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tENSG99999999902\\tFAKE2\\tENSG99999999902\\t\\texpression\\ttrue\\tpadj\\t0.05\\t\\tGRCh38\\t\\t\\t\\t\\t\\t-4.1\\tzScore\\t1e-08\\t0.003\\t\\t\\t\\t\\t\\t37\\t35.2\\t\\t\\tOUTRIDER\\tsynthetic"},{"id":"candidates.tsv","sha256":"62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09","locator":"FAKE2, 2-2200500-CA-C, spliceai_score","quote":"RNADEMO\\tHGNC:99999902\\tFAKE2\\tENSG99999999902\\tAR\\tGRCh38\\t2-2200500-CA-C\\t0/1\\tframeshift_truncation\\tENST99999999902.1\\tc.410del\\tp.(Gln137fs)\\t\\t\\t"}]
RNADEMO.rna-evidence-linker.bfe99bf951147ba3	RNADEMO	HGNC:99999902	FAKE2	AR	2-2203000-G-T	positive	called_expression	expression	1.0	moderate	argues_against	expressed	0	[{"id":"outliers.tsv","sha256":"e032b4b8e13a7dffdc401b9040e843b8214d9f4aff59e3dad5549e8c1969dd38","locator":"RNA-PROBAND, FAKE2, expression, called","quote":"RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tENSG99999999902\\tFAKE2\\tENSG99999999902\\t\\texpression\\ttrue\\tpadj\\t0.05\\t\\tGRCh38\\t\\t\\t\\t\\t\\t-4.1\\tzScore\\t1e-08\\t0.003\\t\\t\\t\\t\\t\\t37\\t35.2\\t\\t\\tOUTRIDER\\tsynthetic"},{"id":"candidates.tsv","sha256":"62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09","locator":"FAKE2, 2-2203000-G-T, spliceai_score","quote":"RNADEMO\\tHGNC:99999902\\tFAKE2\\tENSG99999999902\\tAR\\tGRCh38\\t2-2203000-G-T\\t0/1\\tstop_gained\\tENST99999999902.1\\tc.733G>T\\tp.(Glu245*)\\t\\t0.01\\tsynthetic SpliceAI delta score"}]
RNADEMO.rna-evidence-linker.83780cc55bf1eea3	RNADEMO	HGNC:99999903	FAKE3	AD	3-3300400-A-G	not_assessable	not_tested		0		candidate	expressed	0	[{"id":"blood_expression.tsv","sha256":"8ebcae4f85a7d002c6c896d7837734f74332cdc04dafc89cff43427386dcdc66","locator":"FAKE3, expressed","quote":"\\tHGNC:99999903\\tFAKE3\\tENSG99999999903\\texpressed\\t22.4\\tsynthetic whole-blood reference\\tsynthetic-1\\t2026-12-06"},{"id":"candidates.tsv","sha256":"62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09","locator":"FAKE3, 3-3300400-A-G, spliceai_score","quote":"RNADEMO\\tHGNC:99999903\\tFAKE3\\tENSG99999999903\\tAD\\tGRCh38\\t3-3300400-A-G\\t0/1\\tsplice_region_variant\\tENST99999999903.1\\tc.300-4A>G\\tp.?\\t\\t0.45\\tsynthetic SpliceAI delta score"}]
RNADEMO.rna-evidence-linker.06af2048c0f2f2f4	RNADEMO	HGNC:99999904	FAKE4	AD	4-4400300-T-C	not_assessable	not_expressed		0		candidate	not_expressed	0	[{"id":"blood_expression.tsv","sha256":"8ebcae4f85a7d002c6c896d7837734f74332cdc04dafc89cff43427386dcdc66","locator":"FAKE4, not_expressed","quote":"\\tHGNC:99999904\\tFAKE4\\tENSG99999999904\\tnot_expressed\\t0.2\\tsynthetic whole-blood reference\\tsynthetic-1\\t2026-12-06"},{"id":"candidates.tsv","sha256":"62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09","locator":"FAKE4, 4-4400300-T-C, spliceai_score","quote":"RNADEMO\\tHGNC:99999904\\tFAKE4\\tENSG99999999904\\tAD\\tGRCh38\\t4-4400300-T-C\\t0/1\\tsplice_region_variant\\tENST99999999904.1\\tc.88+6T>C\\tp.?\\t\\t0.38\\tsynthetic SpliceAI delta score"}]
RNADEMO.rna-evidence-linker.edc56a01d5dd63eb	RNADEMO	HGNC:99999905	FAKE5	AR	5-5500200-G-A	no_effect	called_not_fitting		0		argues_against	expressed	1	[{"id":"outliers.tsv","sha256":"e032b4b8e13a7dffdc401b9040e843b8214d9f4aff59e3dad5549e8c1969dd38","locator":"RNA-PROBAND, FAKE5, expression, called","quote":"RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tENSG99999999905\\tFAKE5\\tENSG99999999905\\t\\texpression\\ttrue\\tpadj\\t0.05\\t\\tGRCh38\\t\\t\\t\\t\\t\\t4.4\\tzScore\\t6e-08\\t0.012\\t\\t\\t\\t\\t\\t310\\t298.4\\t\\t\\tOUTRIDER\\tsynthetic"},{"id":"candidates.tsv","sha256":"62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09","locator":"FAKE5, 5-5500200-G-A, spliceai_score","quote":"RNADEMO\\tHGNC:99999905\\tFAKE5\\tENSG99999999905\\tAR\\tGRCh38\\t5-5500200-G-A\\t1/1\\tmissense_variant\\t\\t\\t\\t\\t0.03\\tsynthetic SpliceAI delta score"}]
RNADEMO.rna-evidence-linker.330390edf9d41889	RNADEMO	HGNC:99999906	FAKE6	AD	6-6600700-C-T	not_assessable	not_tested		0		argues_against	expressed	0	[{"id":"blood_expression.tsv","sha256":"8ebcae4f85a7d002c6c896d7837734f74332cdc04dafc89cff43427386dcdc66","locator":"FAKE6, expressed","quote":"\\tHGNC:99999906\\tFAKE6\\tENSG99999999906\\texpressed\\t15.0\\tsynthetic whole-blood reference\\tsynthetic-1\\t2026-12-06"},{"id":"candidates.tsv","sha256":"62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09","locator":"FAKE6, 6-6600700-C-T, spliceai_score","quote":"RNADEMO\\tHGNC:99999906\\tFAKE6\\tENSG99999999906\\tAD\\tGRCh38\\t6-6600700-C-T\\t0/1\\tmissense_variant\\t\\t\\t\\t\\t0.05\\tsynthetic SpliceAI delta score"}]
RNADEMO.rna-evidence-linker.608b35304301a9d7	RNADEMO	HGNC:99999906	FAKE6	AD	6-6640000-G-A	not_assessable	not_tested		0		candidate	expressed	0	[{"id":"blood_expression.tsv","sha256":"8ebcae4f85a7d002c6c896d7837734f74332cdc04dafc89cff43427386dcdc66","locator":"FAKE6, expressed","quote":"\\tHGNC:99999906\\tFAKE6\\tENSG99999999906\\texpressed\\t15.0\\tsynthetic whole-blood reference\\tsynthetic-1\\t2026-12-06"},{"id":"candidates.tsv","sha256":"62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09","locator":"FAKE6, 6-6640000-G-A, spliceai_score","quote":"RNADEMO\\tHGNC:99999906\\tFAKE6\\tENSG99999999906\\tAD\\tGRCh38\\t6-6640000-G-A\\t0/1\\tsplice_region_variant\\tENST99999999906.1\\tc.512+3G>A\\tp.?\\t\\t0.31\\tsynthetic SpliceAI delta score"}]
RNADEMO.rna-evidence-linker.136380519d4db025	RNADEMO	HGNC:99999907	FAKE7	ANY		not_assessable	no_variant		0			unknown	1	[{"id":"outliers.tsv","sha256":"e032b4b8e13a7dffdc401b9040e843b8214d9f4aff59e3dad5549e8c1969dd38","locator":"RNA-PROBAND, FAKE7, expression, called","quote":"RNADEMO\\tRNA-PROBAND\\tproband\\ttrue\\tENSG99999999907\\tFAKE7\\tENSG99999999907\\t\\texpression\\ttrue\\tpadj\\t0.05\\t\\tGRCh38\\t\\t\\t\\t\\t\\t-3.6\\tzScore\\t3e-07\\t0.002\\t\\t\\t\\t\\t\\t52\\t49.8\\t\\t\\tOUTRIDER\\tsynthetic"},{"id":"blood_expression.tsv","sha256":"8ebcae4f85a7d002c6c896d7837734f74332cdc04dafc89cff43427386dcdc66","locator":"FAKE7, unknown","quote":"\\tHGNC:99999907\\tFAKE7\\t\\tunknown\\t\\tsynthetic whole-blood reference\\tsynthetic-1\\t2026-12-06"},{"id":"candidates.tsv","sha256":"62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09","locator":"FAKE7, no variant, spliceai_score","quote":"RNADEMO\\tHGNC:99999907\\tFAKE7\\t\\tANY\\tGRCh38\\t\\t\\t\\t\\t\\t\\t\\t\\t"}]
RNADEMO.rna-evidence-linker.847451062bb6c9ac	RNADEMO	HGNC:99999908	FAKE8	AD	8-8800100-A-T	not_assessable	not_tested		0		not_scored	expressed	0	[{"id":"blood_expression.tsv","sha256":"8ebcae4f85a7d002c6c896d7837734f74332cdc04dafc89cff43427386dcdc66","locator":"FAKE8, expressed","quote":"\\tHGNC:99999908\\tFAKE8\\tENSG99999999908\\texpressed\\t6.6\\tsynthetic whole-blood reference\\tsynthetic-1\\t2026-12-06"},{"id":"candidates.tsv","sha256":"62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09","locator":"FAKE8, 8-8800100-A-T, spliceai_score","quote":"RNADEMO\\tHGNC:99999908\\tFAKE8\\tENSG99999999908\\tAD\\tGRCh38\\t8-8800100-A-T\\t0/1\\tmissense_variant\\t\\t\\t\\t\\t\\t"}]
RNADEMO.rna-evidence-linker.94ba24d7ddb2625d	RNADEMO	HGNC:99999908	FAKE8	AD	8-8850120-C-T	not_assessable	not_tested		0		not_scored	expressed	0	[{"id":"blood_expression.tsv","sha256":"8ebcae4f85a7d002c6c896d7837734f74332cdc04dafc89cff43427386dcdc66","locator":"FAKE8, expressed","quote":"\\tHGNC:99999908\\tFAKE8\\tENSG99999999908\\texpressed\\t6.6\\tsynthetic whole-blood reference\\tsynthetic-1\\t2026-12-06"},{"id":"candidates.tsv","sha256":"62669dd7fe5f96a2ccfa3ee62abdbc2f521e95e1ee8136575a76c3c426150d09","locator":"FAKE8, 8-8850120-C-T, spliceai_score","quote":"RNADEMO\\tHGNC:99999908\\tFAKE8\\tENSG99999999908\\tAD\\tGRCh38\\t8-8850120-C-T\\t0/1\\tmissense_variant\\t\\t\\t\\t\\t\\t"}]
"""})


# ---------------------------------------------------- found in the stress runs


def test_a_case_missing_from_the_outlier_table_is_warned_about(tmp_path):
    """Stress run: an outlier table written outside a case and candidates of case C1 give
    only not-assessable rows; the run says why instead of reporting a finding."""
    out = tmp_path / "out"
    paths = write_inputs(tmp_path / "in", [outlier(1, "expression", True, case=None)], [candidate(1)], [blood(1)])
    summary = rel.run(out, paths["outliers"], paths["candidates"], paths["blood"], retrieved="2026-12-06")
    assert summary["outcomes"]["not_assessable"] == 1
    assert summary["warnings"] == ["outliers.tsv holds no proband expression line for case C1; it holds such lines of (no case): every candidate of that case is not assessable"]
    assert "## Warnings" in (out / "report.md").read_text()


def test_a_call_under_the_symbol_with_another_identifier_says_so(tmp_path):
    """Stress run: an outlier keyed by its Ensembl identifier meets a candidate without
    ensembl_gene_id. The row is not assessable and says how to tie the two."""
    row = one(link(tmp_path, [outlier(1, "expression", True, gene_id=gene(1)[2])], [candidate(1, ensembl_gene_id=None)], [blood(1)]), 1)
    assert row["assessable"] is False and "ensembl_gene_id" in row["not_assessable_reason"]
    assert quoted_kinds(row) == ["expression"]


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


@retained_rules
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
    assessed-zero row (FAKE5) cites nothing in evidence.jsonl and is traced there; every
    other row's looked-at lines are its sources."""
    records = _demo_records(demo_out)
    assert len(records) == len(demo_rows)
    by_id = {r["evidence_id"]: r for r in records}
    paths = {name: DEMO / name for name in ("outliers.tsv", "candidates.tsv", "blood_expression.tsv")}
    zero = [r["evidence_id"] for r in demo_rows if r["assessable"] and r["value"] == 0]
    assert sorted(r["gene_symbol"] for r in demo_rows if r["evidence_id"] in zero) == ["FAKE5"]
    for row in demo_rows:
        record = by_id[row["evidence_id"]]
        _check_looked_at(record, paths)
        if row["evidence_id"] in zero:
            assert row["sources"] == []
        else:
            assert [(s["id"], s["quote"]) for s in row["sources"]] == [(e["id"], e["quote"]) for e in record["looked_at"]]


@both_sides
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


@retained_rules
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


@retained_rules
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


@retained_rules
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


@retained_rules
def test_a_missense_variant_inside_a_long_called_junction_gets_nothing(tmp_path):
    """Finding 3: a called junction of megabases must not give a missense candidate with
    SpliceAI 0 anywhere in its span a row at the cap. It is assessed, value 0, no sources."""
    mega = outlier(1, "splicing", True, start=1_000_000, end=3_445_976)
    row = one(link(tmp_path, [mega], [candidate(1, "1-2000000-A-G", score=0.0, consequence="missense_variant")], [blood(1)]), 1)
    assert (row["value"], row["tier"], row["assessable"], row["sources"]) == (0, None, True, [])


@retained_rules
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


@retained_rules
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
    out, _, _ = _run(tmp_path, [outlier(1, "expression", False)], [candidate(1, score=0.9)], [blood(1)])
    section = (out / "report.md").read_text().split("## Called outliers that no row counts", 1)[1].split("\n## ", 1)[0]
    assert "None." in section


def test_demo_lists_the_called_line_of_the_gene_only_candidate(demo_out):
    report = (demo_out / "report.md").read_text()
    section = report.split("## Called outliers that no row counts", 1)[1].split("\n## ", 1)[0]
    assert "| FAKE7 (HGNC:99999907) | - | no_variant | RNA-PROBAND | expression |" in section
    assert "| FAKE5 (HGNC:99999905) | 5-5500200-G-A | called_not_fitting | RNA-PROBAND | expression | - | zScore 4.4 |" in section


@retained_rules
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


@retained_rules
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


@retained_rules
def test_no_rationale_claims_a_junction_within_the_flank_of_a_distant_variant(tmp_path):
    """Finding 8, wording: 0.1.0 wrote 'within 250 bases of the variant' for a variant
    deep inside a junction. The rationale now gives the distance it measured."""
    called = outlier(1, "splicing", True, start=1_000_000, end=1_030_000)
    row = one(link(tmp_path, [called], [candidate(1, "1-1015000-A-G", score=0.6)], [blood(1)]), 1)
    assert "within 250 bases" not in row["rationale"]
    assert "15000 bases from its nearer end" in row["rationale"]


@both_sides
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
