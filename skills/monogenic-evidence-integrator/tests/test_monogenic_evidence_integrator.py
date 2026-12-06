"""The command line of monogenic-evidence-integrator: files in, report and tables out.

The arithmetic is tested in test_monogenic_integrator_scoring.py. These tests cover what
the entry script adds: reading and refusing files, the outputs it promises in SKILL.md,
what the report must say, and the reproducibility bundle.
"""

from __future__ import annotations

import csv
import hashlib
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml
from hypothesis import example, given, settings
from hypothesis import strategies as st

_HERE = Path(__file__).resolve().parent


def _load(name: str, path: Path):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


kit = _load("monogenic_integrator_testkit", _HERE / "monogenic_integrator_testkit.py")

SKILL_DIR = kit.SKILL_DIR
EXAMPLES = kit.EXAMPLES
SCRIPT = SKILL_DIR / "monogenic_evidence_integrator.py"
# AGENTS.md, "Safety Boundaries", rule 2.
DISCLAIMER = "ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
TABLES = ("ranked_genes.tsv", "mode_scores.tsv", "evidence_trail.tsv", "gaps.tsv", "must_review_statements.tsv", "must_review_rows.tsv")
_CACHE = ("__pycache__", ".pytest_cache", ".hypothesis")


def cli():
    return kit.load("monogenic_evidence_integrator")


def run_cli(args: list[str], cwd: Path) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(SCRIPT), *args], cwd=str(cwd), capture_output=True, text=True, timeout=120)


def files_under(folder: Path) -> set[str]:
    return {p.relative_to(folder).as_posix() for p in folder.rglob("*") if p.is_file() and not any(part in _CACHE for part in p.relative_to(folder).parts)}


def table(path: Path) -> list[dict]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def copy_examples(folder: Path) -> dict[str, Path]:
    folder.mkdir(parents=True, exist_ok=True)
    names = ("base_scores.tsv", "candidates.tsv", "evidence.jsonl", "must_review.tsv", "demo_config.yaml")
    for name in names:
        shutil.copy(EXAMPLES / name, folder / name)
    return {name: folder / name for name in names}


def case_args(paths: dict[str, Path], out: Path, must_review: bool = True, config: bool = True) -> list[str]:
    args = ["--input", str(paths["base_scores.tsv"]), "--candidates", str(paths["candidates.tsv"]), "--evidence", str(paths["evidence.jsonl"])]
    if must_review:
        args += ["--must-review", str(paths["must_review.tsv"])]
    if config:
        args += ["--config", str(paths["demo_config.yaml"])]
    return args + ["--output", str(out)]


@pytest.fixture(scope="module")
def demo_out(tmp_path_factory) -> Path:
    out = tmp_path_factory.mktemp("demo") / "out"
    assert cli().main(["--demo", "--output", str(out)]) == 0
    return out


@pytest.fixture(scope="module")
def no_review_out(tmp_path_factory) -> Path:
    """The example case without must_review.tsv."""
    root = tmp_path_factory.mktemp("no_review")
    paths = copy_examples(root / "in")
    assert cli().main(case_args(paths, root / "out", must_review=False)) == 0
    return root / "out"


# ------------------------------------------------------------------ demo, outputs


def test_demo_runs_from_an_empty_directory_and_writes_only_under_output(tmp_path):
    cwd = tmp_path / "cwd"
    cwd.mkdir()
    out = tmp_path / "out"
    before = files_under(SKILL_DIR)
    proc = run_cli(["--demo", "--output", str(out)], cwd)
    assert proc.returncode == 0, proc.stderr
    assert list(cwd.iterdir()) == []
    assert files_under(SKILL_DIR) == before
    assert (out / "report.md").is_file()


def test_demo_writes_every_output(demo_out):
    expected = {"report.md", "result.json", *(f"tables/{name}" for name in TABLES), "reproducibility/commands.sh", "reproducibility/environment.yml", "reproducibility/checksums.sha256"}
    assert files_under(demo_out) == expected


def _parse_output_contract(skill_md: Path) -> list[str]:
    text = skill_md.read_text(encoding="utf-8")
    m = re.search(r"##\s*Output Structure\s*\n+```[^\n]*\n(.*?)\n```", text, re.S)
    if not m:
        return []
    found, parents = [], {}
    for raw in m.group(1).splitlines():
        if not raw.strip():
            continue
        parts = re.split(r"\s+#", raw, maxsplit=1)
        entry, comment = parts[0], (parts[1] if len(parts) > 1 else "")
        prefix, name = re.match(r"^([\s│├└─]*)(.*)$", entry).groups()
        name = name.strip()
        depth = len(prefix) // 4
        if not name or depth == 0:
            continue
        if name.endswith("/"):
            parents[depth] = name.rstrip("/")
            for d in [k for k in parents if k > depth]:
                del parents[d]
            continue
        if "optional" in comment.lower():
            continue
        rel = "/".join(parents[d] for d in sorted(parents) if d < depth)
        found.append(f"{rel}/{name}" if rel else name)
    return found


class TestOutputContract:
    def test_documented_outputs_are_produced(self, demo_out):
        promised = _parse_output_contract(SKILL_DIR / "SKILL.md")
        assert promised, "SKILL.md must document an Output Structure tree"
        missing = [p for p in promised if not (demo_out / p).exists()]
        assert not missing, "SKILL.md promises artifacts the skill did not produce: " + ", ".join(missing)

    def test_every_output_is_documented(self, demo_out):
        promised = set(_parse_output_contract(SKILL_DIR / "SKILL.md"))
        assert files_under(demo_out) <= promised

    def test_the_tree_lists_the_reproducibility_bundle(self):
        promised = _parse_output_contract(SKILL_DIR / "SKILL.md")
        assert {"reproducibility/commands.sh", "reproducibility/environment.yml", "reproducibility/checksums.sha256"} <= set(promised)


def test_explicit_files_give_the_same_tables_as_the_demo(tmp_path, demo_out):
    paths = copy_examples(tmp_path / "in")
    out = tmp_path / "out"
    assert cli().main(case_args(paths, out)) == 0
    for name in TABLES:
        assert (out / "tables" / name).read_bytes() == (demo_out / "tables" / name).read_bytes(), name


def test_two_runs_write_the_same_tables_and_report(tmp_path, demo_out):
    out = tmp_path / "again"
    assert cli().main(["--demo", "--output", str(out)]) == 0
    for name in TABLES:
        assert (out / "tables" / name).read_bytes() == (demo_out / "tables" / name).read_bytes(), name
    stamp = re.compile(r"\*\*Date\*\*: [^\n]*")
    assert stamp.sub("", (out / "report.md").read_text(encoding="utf-8")) == stamp.sub("", (demo_out / "report.md").read_text(encoding="utf-8"))


def test_the_order_of_the_evidence_lines_does_not_change_the_tables(tmp_path, demo_out):
    paths = copy_examples(tmp_path / "in")
    lines = paths["evidence.jsonl"].read_text(encoding="utf-8").splitlines()
    paths["evidence.jsonl"].write_text("\n".join(reversed(lines)) + "\n", encoding="utf-8")
    out = tmp_path / "out"
    assert cli().main(case_args(paths, out)) == 0
    for name in TABLES:
        assert (out / "tables" / name).read_bytes() == (demo_out / "tables" / name).read_bytes(), name


# ------------------------------------------------------------------------ tables


def test_ranked_genes_table_holds_the_ranking_of_the_scoring_module(demo_out):
    config = kit.scoring.load_defaults(EXAMPLES / "demo_config.yaml")
    expected = kit.scoring.integrate(*kit.examples(), config=config)
    rows = table(demo_out / "tables" / "ranked_genes.tsv")
    assert [(row["rank"], row["gene_symbol"], row["best_moi"]) for row in rows] == [(str(gene["rank"]), gene["gene_symbol"], gene["best_moi"]) for gene in expected["genes"]]
    for row, gene in zip(rows, expected["genes"]):
        assert float(row["score"]) == pytest.approx(gene["score"], abs=1e-6)
        assert float(row["base"]) == gene["base"]


def test_a_gene_with_no_counted_evidence_keeps_its_base_in_the_table(demo_out):
    """FAKE2 of the contract example has no counted row: its score is its base, 0.4127, the
    combined score in contracts/examples/base_scores.tsv."""
    row = next(row for row in table(demo_out / "tables" / "ranked_genes.tsv") if row["gene_symbol"] == "FAKE2")
    assert row["score"] == row["base"] == "0.4127"
    assert row["label"] == "known_gene_new_phenotype"
    assert row["in_must_review"] == "yes"


def test_every_evidence_row_is_in_the_trail(demo_out):
    given = {json.loads(line)["evidence_id"] for line in (EXAMPLES / "evidence.jsonl").read_text(encoding="utf-8").splitlines() if line.strip()}
    trail = table(demo_out / "tables" / "evidence_trail.tsv")
    assert {row["evidence_id"] for row in trail} == given
    assert all(row["decision"] and row["reason"] for row in trail)


def test_the_trail_terms_of_a_line_add_up_to_the_line_sum(demo_out):
    trail = table(demo_out / "tables" / "evidence_trail.tsv")
    modes = table(demo_out / "tables" / "mode_scores.tsv")
    for mode in modes:
        for line in kit.scoring.LINES:
            terms = [float(row["term"]) for row in trail if row["gene_symbol"] == mode["gene_symbol"] and row["base_moi"] == mode["moi"] and row["line"] == line]
            assert sum(terms) == pytest.approx(float(mode[f"sum_{line}"]), abs=1e-5), (mode["gene_symbol"], line)


def test_the_trail_carries_model_and_effort_of_every_producer(demo_out):
    trail = table(demo_out / "tables" / "evidence_trail.tsv")
    by_skill = {row["producer_skill"]: (row["producer_model"], row["producer_effort"]) for row in trail}
    given = {}
    for line in (EXAMPLES / "evidence.jsonl").read_text(encoding="utf-8").splitlines():
        producer = json.loads(line)["producer"]
        given[producer["skill"]] = (producer["model"] or "", producer["effort"] or "")
    assert by_skill == given


def test_the_statement_table_has_a_line_for_every_call_type(demo_out, no_review_out):
    types = kit.scoring.CALL_TYPES
    with_file = table(demo_out / "tables" / "must_review_statements.tsv")
    assert [row["call_type"] for row in with_file] == types
    without = table(no_review_out / "tables" / "must_review_statements.tsv")
    assert [row["call_type"] for row in without] == types
    assert {row["statement"] for row in without} == {"no_statement"}
    assert table(no_review_out / "tables" / "must_review_rows.tsv") == []


# ------------------------------------------------------------------------ report


def test_report_carries_the_disclaimer(demo_out):
    assert DISCLAIMER in (demo_out / "report.md").read_text(encoding="utf-8")


def test_report_marks_the_must_review_block_as_provisional(demo_out):
    report = (demo_out / "report.md").read_text(encoding="utf-8")
    block = report.split("## Must review", 1)[1].split("\n## ", 1)[0]
    assert "must-review/0.9" in block
    assert "provisional" in block.lower()
    assert "FAKE2_SYNTHETIC_REPEAT" in block and "pathological_range" in block


def test_without_the_file_the_report_makes_no_statement_and_never_says_normal(no_review_out):
    report = (no_review_out / "report.md").read_text(encoding="utf-8")
    block = report.split("## Must review", 1)[1].split("\n## ", 1)[0]
    assert "No `must_review.tsv` was given" in block
    assert "no statement" in block.lower()
    assert "must-review/0.9" in block
    for call_type in kit.scoring.CALL_TYPES:
        assert call_type in block
    assert "not a normal result" in block


def test_report_ranks_the_genes_and_says_why_rows_were_not_counted(demo_out):
    report = (demo_out / "report.md").read_text(encoding="utf-8")
    ranked = report.split("## Ranked genes", 1)[1].split("\n## ", 1)[0]
    order = [ranked.index(symbol) for symbol in ("FAKE1", "FAKE2", "FAKE3", "FAKE-CLONE.4")]
    assert order == sorted(order)
    zeroed = report.split("## Evidence that was not counted", 1)[1].split("\n## ", 1)[0]
    assert "CASE001.literature-evidence.005" in zeroed and "not_newer_than_release" in zeroed
    assert "CASE001.literature-evidence.007" in zeroed
    assert "CASE001.literature-evidence.002" in zeroed and "clinvar_label_never_counted" in zeroed


def test_report_says_not_assessable_is_not_negative_and_lists_unscored_candidates(demo_out):
    report = (demo_out / "report.md").read_text(encoding="utf-8")
    assert "Not assessable is never negative" in report
    assert "CASE001.rna-evidence-linker.002" in report
    unscored = report.split("## Not scored", 1)[1].split("\n## ", 1)[0]
    assert "FAKE5" in unscored and "no_base_row_for_gene" in unscored


def test_report_shows_the_cross_check_that_is_not_summed(demo_out):
    report = (demo_out / "report.md").read_text(encoding="utf-8")
    block = report.split("## Cross-checks", 1)[1].split("\n## ", 1)[0]
    assert "not summed" in block
    assert "1-12345-A-G" in block and "LIKELY_PATHOGENIC" in block


def test_report_names_model_and_effort_of_the_producers(demo_out):
    report = (demo_out / "report.md").read_text(encoding="utf-8")
    block = report.split("## Producers", 1)[1].split("\n## ", 1)[0]
    assert "literature-evidence" in block and "claude-fable-5-2" in block and "high" in block
    assert "rna-evidence-linker" in block


def test_report_lists_every_project_prior_and_every_overridden_default(demo_out):
    report = (demo_out / "report.md").read_text(encoding="utf-8")
    config = kit.scoring.load_defaults(EXAMPLES / "demo_config.yaml")
    block = report.split("## Defaults", 1)[1].split("\n## ", 1)[0]
    priors = [key for key, where in config["sources"].items() if where.startswith("project prior")]
    assert priors
    for key in priors:
        assert f"`{key}`" in block, key
    for key in config["overridden"]:
        assert f"`{key}`" in block.split("Overridden", 1)[1], key


def test_outputs_hold_no_absolute_path_of_an_input(tmp_path):
    paths = copy_examples(tmp_path / "in")
    out = tmp_path / "out"
    assert cli().main(case_args(paths, out)) == 0
    for name in ("report.md", "result.json", *(f"tables/{t}" for t in TABLES)):
        text = (out / name).read_text(encoding="utf-8")
        assert str(tmp_path) not in text, name
        assert str(SKILL_DIR) not in text, name
    assert "base_scores.tsv" in (out / "report.md").read_text(encoding="utf-8")


# ------------------------------------------------------------------- result.json


def test_result_json_holds_the_summary_the_ranking_and_what_was_read(demo_out):
    result = json.loads((demo_out / "result.json").read_text(encoding="utf-8"))
    assert result["skill"] == "monogenic-evidence-integrator"
    assert result["input_checksum"] == "sha256:" + hashlib.sha256((EXAMPLES / "base_scores.tsv").read_bytes()).hexdigest()
    summary = result["summary"]
    assert summary["genes_ranked"] == 4 and summary["evidence_rows"] == 39 and summary["must_review_provided"] is True
    assert summary["demo"] is True
    assert [gene["gene_symbol"] for gene in result["data"]["genes"]] == ["FAKE1", "FAKE2", "FAKE3", "FAKE-CLONE.4"]
    assert result["data"]["must_review"]["contract"] == "must-review/0.9" and result["data"]["must_review"]["provisional"] is True
    assert {entry["file"] for entry in result["data"]["inputs"]} == {"base_scores.tsv", "candidates.tsv", "evidence.jsonl", "must_review.tsv", "demo_config.yaml"}
    names = {entry["name"] for entry in result["datasets"]}
    assert any(name.endswith("monogenic_integrator_defaults.yaml") for name in names)
    assert {name.rsplit("/", 1)[-1] for name in names if name.endswith(".schema.json")} == {f"{c}.schema.json" for c in ("base-scores", "candidates", "evidence-row", "must-review")}


def test_result_json_holds_no_nan(demo_out):
    json.loads((demo_out / "result.json").read_text(encoding="utf-8"), parse_constant=lambda name: pytest.fail(f"result.json holds {name}"))


def test_a_config_is_recorded_in_the_result_and_the_report(tmp_path):
    paths = copy_examples(tmp_path / "in")
    config = yaml.safe_load(paths["demo_config.yaml"].read_text(encoding="utf-8"))
    config["labels"] = {"human_pheno_match_min": 0.9}
    paths["demo_config.yaml"].write_text(yaml.safe_dump(config), encoding="utf-8")
    out = tmp_path / "out"
    assert cli().main(case_args(paths, out)) == 0
    result = json.loads((out / "result.json").read_text(encoding="utf-8"))
    assert "labels.human_pheno_match_min" in result["summary"]["defaults_overridden"]
    assert result["data"]["defaults"]["labels"]["human_pheno_match_min"] == 0.9
    report = (out / "report.md").read_text(encoding="utf-8")
    assert "`labels.human_pheno_match_min`" in report.split("Overridden", 1)[1]
    # The config gives no source for the value it sets: the default's justification is
    # for 0.6, not for 0.9, and is not printed beside the new value (final review, item 7).
    block = report.split("## Defaults", 1)[1].split("\n## ", 1)[0]
    row = next(line for line in block.splitlines() if line.startswith("| `labels.human_pheno_match_min` |"))
    default_why = kit.scoring.load_defaults()["sources"]["labels.human_pheno_match_min"]
    assert "`0.9`" in row and default_why not in row and "--config" in row and "no source" in row
    listed = next(line for line in block.split("Overridden", 1)[1].splitlines() if "`labels.human_pheno_match_min`" in line)
    assert "no source" in listed
    demo_key = "rna_call.effect_floors.rna_splicing_outlier.synthetic change in splicing ratio"
    assert result["data"]["override_sources"]["labels.human_pheno_match_min"] is None
    assert result["data"]["override_sources"][demo_key].startswith("project prior, for the demo only")
    assert next(line for line in block.split("Overridden", 1)[1].splitlines() if demo_key in line).count("for the demo only") == 1


# ------------------------------------------------------------------ the bundle


def test_checksums_cover_every_output_and_verify(demo_out):
    lines = (demo_out / "reproducibility" / "checksums.sha256").read_text(encoding="utf-8").splitlines()
    listed = dict(reversed(line.split("  ", 1)) for line in lines)
    assert set(listed) == {"report.md", "result.json", *(f"tables/{name}" for name in TABLES)}
    for name, digest in listed.items():
        assert hashlib.sha256((demo_out / name).read_bytes()).hexdigest() == digest, name


def test_commands_sh_replays_the_demo_without_the_path_of_this_machine(demo_out):
    text = (demo_out / "reproducibility" / "commands.sh").read_text(encoding="utf-8")
    assert "--demo" in text and '"$OUTPUT_DIR"' in text
    assert "monogenic-evidence-integrator/monogenic_evidence_integrator.py" in text
    assert str(demo_out.parent) not in text and str(SKILL_DIR) not in text


def test_commands_sh_names_every_file_of_a_real_run(tmp_path):
    paths = copy_examples(tmp_path / "in")
    out = tmp_path / "out"
    assert cli().main(case_args(paths, out)) == 0
    text = (out / "reproducibility" / "commands.sh").read_text(encoding="utf-8")
    for flag in ("--input", "--candidates", "--evidence", "--must-review", "--config", "--output"):
        assert flag in text, flag
    assert str(paths["evidence.jsonl"]) in text


def test_environment_yml_names_the_declared_packages(demo_out):
    text = (demo_out / "reproducibility" / "environment.yml").read_text(encoding="utf-8")
    assert "jsonschema" in text


# ---------------------------------------------------------------------- refusals


def _refused(args: list[str], out: Path, capsys) -> str:
    assert cli().main(args) == 2
    assert not out.exists(), "a refused run writes nothing"
    return capsys.readouterr().err


def test_a_broken_json_line_is_refused(tmp_path, capsys):
    paths = copy_examples(tmp_path / "in")
    with paths["evidence.jsonl"].open("a", encoding="utf-8") as handle:
        handle.write('{"evidence_id": "broken"\n')
    err = _refused(case_args(paths, tmp_path / "out"), tmp_path / "out", capsys)
    assert "evidence.jsonl" in err


def test_an_unverified_source_on_a_counted_row_is_refused(tmp_path, capsys):
    paths = copy_examples(tmp_path / "in")
    rows = [json.loads(line) for line in paths["evidence.jsonl"].read_text(encoding="utf-8").splitlines()]
    row = next(row for row in rows if row["value"] > 0)
    row["sources"][0]["verified"] = False
    paths["evidence.jsonl"].write_text("".join(json.dumps(r) + "\n" for r in rows), encoding="utf-8")
    err = _refused(case_args(paths, tmp_path / "out"), tmp_path / "out", capsys)
    assert "evidence.jsonl" in err and f"row {rows.index(row) + 1} " in err and "verified" in err


def test_a_file_of_another_contract_is_refused(tmp_path, capsys):
    paths = copy_examples(tmp_path / "in")
    args = case_args({**paths, "base_scores.tsv": paths["candidates.tsv"]}, tmp_path / "out")
    err = _refused(args, tmp_path / "out", capsys)
    assert "#contract=base-scores" in err


def test_a_score_outside_zero_to_one_is_refused(tmp_path, capsys):
    paths = copy_examples(tmp_path / "in")
    text = paths["base_scores.tsv"].read_text(encoding="utf-8")
    assert "\t0.9131\t" in text
    paths["base_scores.tsv"].write_text(text.replace("\t0.9131\t", "\tNaN\t", 1), encoding="utf-8")
    err = _refused(case_args(paths, tmp_path / "out"), tmp_path / "out", capsys)
    assert "base_scores.tsv" in err


@pytest.mark.parametrize("missing", ["--candidates", "--evidence", "--input"])
def test_a_run_without_one_of_the_three_files_is_refused(tmp_path, capsys, missing):
    paths = copy_examples(tmp_path / "in")
    args = case_args(paths, tmp_path / "out")
    at = args.index(missing)
    err = _refused(args[:at] + args[at + 2 :], tmp_path / "out", capsys)
    assert missing in err


def test_a_file_that_does_not_exist_is_refused(tmp_path, capsys):
    paths = copy_examples(tmp_path / "in")
    paths["candidates.tsv"].unlink()
    err = _refused(case_args(paths, tmp_path / "out"), tmp_path / "out", capsys)
    assert "candidates.tsv" in err
    assert str(tmp_path) not in err


def test_a_config_with_an_unknown_key_is_refused(tmp_path, capsys):
    paths = copy_examples(tmp_path / "in")
    paths["demo_config.yaml"].write_text("tier_scale:\n  exponents:\n    decisive: 2\n", encoding="utf-8")
    err = _refused(case_args(paths, tmp_path / "out"), tmp_path / "out", capsys)
    assert "tier_scale" in err


def test_demo_with_input_files_is_refused(tmp_path, capsys):
    paths = copy_examples(tmp_path / "in")
    err = _refused(["--demo", *case_args(paths, tmp_path / "out")], tmp_path / "out", capsys)
    assert "--demo" in err


def test_a_refusal_exits_with_code_2_on_the_command_line(tmp_path):
    proc = run_cli(["--output", str(tmp_path / "out")], tmp_path)
    assert proc.returncode == 2
    assert "--input" in proc.stderr
    assert not (tmp_path / "out").exists()


# -------------------------------------------------------------------- edge cases


def test_a_base_file_with_no_row_ranks_nothing_and_says_so(tmp_path):
    paths = copy_examples(tmp_path / "in")
    lines = paths["base_scores.tsv"].read_text(encoding="utf-8").splitlines()
    paths["base_scores.tsv"].write_text("\n".join(lines[:2]) + "\n", encoding="utf-8")
    out = tmp_path / "out"
    assert cli().main(case_args(paths, out)) == 0
    assert table(out / "tables" / "ranked_genes.tsv") == []
    report = (out / "report.md").read_text(encoding="utf-8")
    assert "No gene was ranked" in report
    result = json.loads((out / "result.json").read_text(encoding="utf-8"))
    assert result["summary"]["genes_ranked"] == 0
    assert result["summary"]["evidence_rows_by_outcome"]["counted"] == 0


def test_without_the_demo_config_the_synthetic_statistic_is_reported_and_not_counted(tmp_path):
    paths = copy_examples(tmp_path / "in")
    out = tmp_path / "out"
    assert cli().main(case_args(paths, out, config=False)) == 0
    row = next(row for row in table(out / "tables" / "evidence_trail.tsv") if row["evidence_id"] == "CASE001.rna-evidence-linker.001")
    assert (row["decision"], row["reason"]) == ("not_counted", "no_default_for_statistic")
    assert "CASE001.rna-evidence-linker.001" in (out / "report.md").read_text(encoding="utf-8").split("## Evidence that was not counted", 1)[1]


def test_an_output_directory_that_holds_files_is_reported_and_reused(tmp_path, capsys):
    out = tmp_path / "out"
    out.mkdir()
    (out / "note.txt").write_text("kept\n", encoding="utf-8")
    assert cli().main(["--demo", "--output", str(out)]) == 0
    assert "already holds files" in capsys.readouterr().err
    assert (out / "note.txt").read_text(encoding="utf-8") == "kept\n"
    assert (out / "report.md").is_file()


def test_an_output_path_that_is_a_file_is_refused_and_left_alone(tmp_path, capsys):
    out = tmp_path / "out"
    out.write_text("kept\n", encoding="utf-8")
    assert cli().main(["--demo", "--output", str(out)]) == 2
    assert out.read_text(encoding="utf-8") == "kept\n"
    err = capsys.readouterr().err
    assert "--output" in err and str(tmp_path) not in err


def test_the_report_footer_is_the_disclaimer_of_clawbio():
    from clawbio.common import report as common_report

    assert common_report.DISCLAIMER == DISCLAIMER


# ------------------------------------------------- found by running varied inputs


def test_evidence_that_joins_no_base_row_at_all_is_a_warning_not_a_silent_base_ranking(tmp_path, capsys):
    """Found in a stress run: evidence written for another case joins nothing, the ranking
    is the base ranking, and the exit code is 0. The run must say so."""
    paths = copy_examples(tmp_path / "in")
    rows = [json.loads(line) for line in paths["evidence.jsonl"].read_text(encoding="utf-8").splitlines()]
    for row in rows:
        row["evidence_id"] = row["evidence_id"].replace("CASE001", "CASE002")
        row["case_id"] = "CASE002"
    paths["evidence.jsonl"].write_text("".join(json.dumps(r) + "\n" for r in rows), encoding="utf-8")
    out = tmp_path / "out"
    assert cli().main(case_args(paths, out)) == 0
    err = capsys.readouterr().err
    assert "WARNING" in err and "joins a row" in err
    report = (out / "report.md").read_text(encoding="utf-8")
    assert "joins a row" in report.split("## Warnings", 1)[1].split("\n## ", 1)[0]
    # Two warnings: this one, and the one on the base of exactly 0 the example case holds.
    assert json.loads((out / "result.json").read_text(encoding="utf-8"))["summary"]["warnings"] == 2


def test_a_run_without_warnings_has_no_warning_section(tmp_path, capsys):
    """The example case with its one base of exactly 0 moved inside 0 and 1."""
    paths = copy_examples(tmp_path / "in")
    _base_file_with(paths, {"FAKE-CLONE.4": "0.0003"})
    out = tmp_path / "out"
    assert cli().main(case_args(paths, out)) == 0
    assert "WARNING" not in capsys.readouterr().err
    assert "## Warnings" not in (out / "report.md").read_text(encoding="utf-8")
    assert json.loads((out / "result.json").read_text(encoding="utf-8"))["summary"]["warnings"] == 0


def test_a_message_names_the_file_as_it_was_given(tmp_path, capsys):
    """Found in a stress run: a base file given under another name was reported under the
    contract's file name."""
    paths = copy_examples(tmp_path / "in")
    renamed = paths["base_scores.tsv"].with_name("my_scores.tsv")
    renamed.write_text(paths["base_scores.tsv"].read_text(encoding="utf-8").replace("\t0.9131\t", "\t1.5\t", 1), encoding="utf-8")
    err = _refused(case_args({**paths, "base_scores.tsv": renamed}, tmp_path / "out"), tmp_path / "out", capsys)
    assert "my_scores.tsv" in err and "combined_score" in err


def test_a_second_rna_row_graded_lower_on_the_same_outlier_line_leaves_the_score(tmp_path, demo_out):
    """Found in a stress run: a second positive RNA row for FAKE1 that cited the same
    outlier line with a lower tier made the set 'disagree', none of it was counted and
    FAKE1 fell. Of rows that share a line the heaviest is counted, so nothing moves."""
    paths = copy_examples(tmp_path / "in")
    rows = [json.loads(line) for line in paths["evidence.jsonl"].read_text(encoding="utf-8").splitlines()]
    first = next(row for row in rows if row["evidence_id"] == "CASE001.rna-evidence-linker.001")
    second = {**json.loads(json.dumps(first)), "evidence_id": "CASE001.rna-evidence-linker.901", "tier": "moderate"}
    paths["evidence.jsonl"].write_text("".join(json.dumps(r) + "\n" for r in rows + [second]), encoding="utf-8")
    out = tmp_path / "out"
    assert cli().main(case_args(paths, out)) == 0
    scores = lambda folder: [(row["gene_symbol"], row["score"]) for row in table(folder / "tables" / "ranked_genes.tsv")]  # noqa: E731
    assert scores(out) == scores(demo_out)
    trail = {row["evidence_id"]: row for row in table(out / "tables" / "evidence_trail.tsv")}
    assert (trail["CASE001.rna-evidence-linker.001"]["decision"], trail["CASE001.rna-evidence-linker.001"]["reason"]) == ("counted", "counted")
    assert (trail["CASE001.rna-evidence-linker.901"]["decision"], trail["CASE001.rna-evidence-linker.901"]["reason"]) == ("covered", "same_observation_counted_once")
    ranked = next(row for row in table(out / "tables" / "ranked_genes.tsv") if row["gene_symbol"] == "FAKE1")
    assert ranked["covered"] == "1" and ranked["counted"] == next(row for row in table(demo_out / "tables" / "ranked_genes.tsv") if row["gene_symbol"] == "FAKE1")["counted"]
    assert trail["CASE001.rna-evidence-linker.901"]["covered_by"] == "CASE001.rna-evidence-linker.001"
    assert trail["CASE001.rna-evidence-linker.001"]["covered_by"] == ""
    data = json.loads((out / "result.json").read_text(encoding="utf-8"))
    assert data["summary"]["rna_rows_covered"] == 1 and data["summary"]["rna_packings_greedy"] == 0
    assert "rna_observation_sets" not in data and "rna_observation_sets_refused" not in data["summary"]
    assert "RNA rows that add nothing because a counted row cites the same line of the outlier table: 1." in (out / "report.md").read_text(encoding="utf-8")


@pytest.mark.parametrize("kind", ["windows_line_ends", "byte_order_mark"])
def test_a_file_saved_with_windows_line_ends_or_a_byte_order_mark_is_refused(tmp_path, capsys, kind):
    """Found in a stress run. The contract reader refuses both; the run stops and names the file."""
    paths = copy_examples(tmp_path / "in")
    data = paths["candidates.tsv"].read_bytes()
    paths["candidates.tsv"].write_bytes(data.replace(b"\n", b"\r\n") if kind == "windows_line_ends" else b"\xef\xbb\xbf" + data)
    err = _refused(case_args(paths, tmp_path / "out"), tmp_path / "out", capsys)
    assert "candidates.tsv" in err


def test_a_base_far_below_the_printed_decimals_is_scored_and_written_as_it_is(tmp_path):
    """Exomiser's JSON holds bases down to 1.3e-07 (contracts/README.md, 'The combined
    score as base'). FAKE1 reaches the total cap in the demo, so PLAN.md 7.1 gives odds
    of 350 * 1.3e-07 / (1 - 1.3e-07), a score of 4.55e-05, by hand. Neither number may be
    written as 0 or lifted to 0.0001."""
    paths = copy_examples(tmp_path / "in")
    text = paths["base_scores.tsv"].read_text(encoding="utf-8")
    assert "\t0.9131\t" in text
    paths["base_scores.tsv"].write_text(text.replace("\t0.9131\t", "\t1.3e-07\t", 1), encoding="utf-8")
    out = tmp_path / "out"
    assert cli().main(case_args(paths, out)) == 0
    row = next(row for row in table(out / "tables" / "ranked_genes.tsv") if row["gene_symbol"] == "FAKE1")
    assert (row["base"], float(f"{float(row['score']):.3g}")) == ("0.00000013", 4.55e-05)
    gene = next(gene for gene in json.loads((out / "result.json").read_text(encoding="utf-8"))["data"]["genes"] if gene["gene_symbol"] == "FAKE1")
    assert (gene["base"], float(f"{gene['score']:.3g}")) == (1.3e-07, 4.55e-05)
    report = (out / "report.md").read_text(encoding="utf-8")
    assert "| FAKE1 | 0.0000455 | AD | 0.00000013 |" in report


def test_a_base_variant_missing_from_the_candidates_file_is_written_as_a_gap(tmp_path):
    """The candidates file says what the evidence skills were given. With FAKE2's second
    variant taken out of it, that variant of the ranked mode was never examined: the gene
    is no longer complete, and the gap is in the table and the report with its reason."""
    paths = copy_examples(tmp_path / "in")
    lines = paths["candidates.tsv"].read_text(encoding="utf-8").splitlines(keepends=True)
    kept = [line for line in lines if "\t2-20500-25000-N-<DEL>\t" not in line]
    assert len(kept) == len(lines) - 1
    paths["candidates.tsv"].write_text("".join(kept), encoding="utf-8")
    out = tmp_path / "out"
    assert cli().main(case_args(paths, out)) == 0
    assert [(row["gene_symbol"], row["moi"], row["reason"], row["line"], row["variant_key"]) for row in table(out / "tables" / "gaps.tsv")] == [("FAKE2", "AR", "no_candidate_row_for_variant", "", "2-20500-25000-N-<DEL>")]
    ranked = next(row for row in table(out / "tables" / "ranked_genes.tsv") if row["gene_symbol"] == "FAKE2")
    assert (ranked["evidence_status"], ranked["n_gaps"], ranked["n_gaps_other_modes"]) == ("gaps", "1", "0")
    report = (out / "report.md").read_text(encoding="utf-8")
    assert "| CASE001 | FAKE2 | AR | no_candidate_row_for_variant | - | 2-20500-25000-N-<DEL> |" in report
    data = json.loads((out / "result.json").read_text(encoding="utf-8"))
    assert data["summary"]["gaps"] == 1 and data["summary"]["base_modes_without_candidate"] == 0
    assert {row["candidate_gap"] for row in table(out / "tables" / "mode_scores.tsv")} == {""}


def test_a_row_for_and_a_row_against_on_one_outlier_table_are_reported_and_not_netted(tmp_path, capsys, demo_out):
    """FAKE3 has a counted row against in the examples. A row for the same gene that cites
    the same outlier table says the table holds a called outlier of FAKE3, which the row
    against requires it not to hold: the row against is no longer counted, both rows are
    marked, and the run warns on stderr and in the report."""
    paths = copy_examples(tmp_path / "in")
    rows = [json.loads(line) for line in paths["evidence.jsonl"].read_text(encoding="utf-8").splitlines()]
    call = next(row for row in rows if row["evidence_id"] == "CASE001.rna-evidence-linker.001")
    against = next(row for row in rows if row["evidence_id"] == "CASE001.rna-evidence-linker.004")
    added = {**json.loads(json.dumps(call)), "evidence_id": "CASE001.rna-evidence-linker.904", "gene_id": against["gene_id"], "gene_symbol": against["gene_symbol"], "moi": against["moi"], "variant_keys": against["variant_keys"]}
    paths["evidence.jsonl"].write_text("".join(json.dumps(row) + "\n" for row in rows + [added]), encoding="utf-8")
    out = tmp_path / "out"
    assert cli().main(case_args(paths, out)) == 0
    trail = {row["evidence_id"]: row for row in table(out / "tables" / "evidence_trail.tsv")}
    assert (trail[against["evidence_id"]]["decision"], trail[against["evidence_id"]]["reason"]) == ("not_counted", "rna_call_in_same_table")
    assert trail[against["evidence_id"]]["conflicts_with"] == added["evidence_id"]
    assert trail[added["evidence_id"]]["conflicts_with"] == against["evidence_id"]
    before = next(row for row in table(demo_out / "tables" / "ranked_genes.tsv") if row["gene_symbol"] == "FAKE3")
    after = next(row for row in table(out / "tables" / "ranked_genes.tsv") if row["gene_symbol"] == "FAKE3")
    assert float(before["d_rna"]) < 0 < float(after["d_rna"])
    err = capsys.readouterr().err
    assert "WARNING: FAKE3: the RNA row against CASE001.rna-evidence-linker.004" in err and "cite the same outlier table" in err
    report = (out / "report.md").read_text(encoding="utf-8")
    assert "## Warnings" in report and "cite the same outlier table" in report
    data = json.loads((out / "result.json").read_text(encoding="utf-8"))
    # Two warnings: this one, and the one on the base of exactly 0 the example case holds.
    assert data["summary"]["rna_rows_in_conflict"] == 2 and data["summary"]["warnings"] == 2


def test_a_candidates_file_other_than_the_one_the_evidence_cites_is_said(tmp_path, capsys, demo_out):
    """The example evidence rows cite candidates.tsv by its checksum. Given a candidates
    file with other bytes, the run still scores and says, on stderr and in the report,
    that the evidence was written for another file. The demo, on the file cited, does not."""
    assert json.loads((demo_out / "result.json").read_text(encoding="utf-8"))["summary"]["evidence_rows_citing_other_candidates"] == 0
    paths = copy_examples(tmp_path / "in")
    text = paths["candidates.tsv"].read_text(encoding="utf-8")
    assert "\t0/1\t" in text
    paths["candidates.tsv"].write_text(text.replace("\t0/1\t", "\t1/1\t", 1), encoding="utf-8")
    out = tmp_path / "out"
    assert cli().main(case_args(paths, out)) == 0
    err = capsys.readouterr().err
    assert "WARNING" in err and "candidates.tsv" in err and "another checksum" in err
    data = json.loads((out / "result.json").read_text(encoding="utf-8"))
    cited = {source["sha256"] for line in paths["evidence.jsonl"].read_text(encoding="utf-8").splitlines() for source in json.loads(line)["sources"] if source.get("contract") == "candidates/1.0"}
    assert len(cited) == 1 and data["summary"]["evidence_rows_citing_other_candidates"] > 0
    assert "another checksum" in (out / "report.md").read_text(encoding="utf-8").split("## Warnings", 1)[1].split("\n## ", 1)[0]


def test_a_must_review_file_of_another_case_warns(tmp_path, capsys):
    paths = copy_examples(tmp_path / "in")
    text = paths["must_review.tsv"].read_text(encoding="utf-8")
    paths["must_review.tsv"].write_text(text.replace("CASE001\t", "CASE999\t"), encoding="utf-8")
    out = tmp_path / "out"
    assert cli().main(case_args(paths, out)) == 0
    err = capsys.readouterr().err
    assert "WARNING" in err and "CASE999" in err
    assert {row["in_must_review"] for row in table(out / "tables" / "ranked_genes.tsv")} == {"no"}


# ------------------------------------------- round 2: bases at 0 or 1, and how they print


def _base_file_with(paths: dict[str, Path], changes: dict[str, str]) -> None:
    """Rewrite the combined score of named genes in a copy of the example base file."""
    lines = paths["base_scores.tsv"].read_text(encoding="utf-8").split("\n")
    header = lines[1].split("\t")
    for index, line in enumerate(lines[2:], start=2):
        cells = line.split("\t")
        if len(cells) == len(header) and cells[header.index("gene_symbol")] in changes:
            cells[header.index("combined_score")] = changes[cells[header.index("gene_symbol")]]
            lines[index] = "\t".join(cells)
    paths["base_scores.tsv"].write_text("\n".join(lines), encoding="utf-8")


def test_base_rows_at_exactly_0_or_1_are_warned_about_on_stderr_in_the_report_and_in_the_result(tmp_path, capsys):
    """Re-check of 6 December 2026, finding 3. contracts/README.md, 'A base of 0 or 1': 'a
    base its writer rounded to 0 or 1 is read as exactly 0 or 1', and 'The combined score
    as base': 'genes.tsv rounds to four decimals: 123 of 264 rows read 0.0000 there.' Such
    a row stays below every other base whatever its evidence, so the run counts them and
    says so. The example case holds one base of exactly 0 (FAKE-CLONE.4)."""
    paths = copy_examples(tmp_path / "in")
    _base_file_with(paths, {"FAKE2": "1.0"})
    out = tmp_path / "out"
    assert cli().main(case_args(paths, out)) == 0
    err = capsys.readouterr().err
    message = next(line for line in err.splitlines() if line.startswith("WARNING") and "exactly 0" in line)
    assert "1 of 4 base rows" in message and "exactly 1" in message and "genes.tsv" in message
    report = (out / "report.md").read_text(encoding="utf-8")
    assert "exactly 0" in report.split("## Warnings", 1)[1].split("\n## ", 1)[0]
    assert "- Base rows at exactly 0: 1; at exactly 1: 1." in report
    summary = json.loads((out / "result.json").read_text(encoding="utf-8"))["summary"]
    assert (summary["base_rows_at_zero"], summary["base_rows_at_one"]) == (1, 1)


def test_the_demo_says_that_one_of_its_bases_is_exactly_0(demo_out):
    summary = json.loads((demo_out / "result.json").read_text(encoding="utf-8"))["summary"]
    assert (summary["base_rows_at_zero"], summary["base_rows_at_one"], summary["warnings"]) == (1, 0, 1)


def test_base_at_bound_is_a_column_of_the_gene_and_mode_tables(demo_out):
    """Re-check, finding 6: the hand-off claimed the column; it was in result.json only."""
    for name in ("ranked_genes.tsv", "mode_scores.tsv"):
        rows = {row["gene_symbol"]: row["base_at_bound"] for row in table(demo_out / "tables" / name)}
        assert rows == {"FAKE1": "no", "FAKE2": "no", "FAKE3": "no", "FAKE-CLONE.4": "yes"}


def test_a_base_of_0_with_evidence_never_prints_above_a_gene_that_outranks_it(tmp_path):
    """Re-check, finding 6. FAKE1 reaches the total cap in the example case. With a base
    of exactly 0 its score is far below 1e-300, and FAKE3 at a base of 1.3e-07 outranks
    it. The report printed FAKE1 as '<0.0001' under a gene printed in the 1e-07 range,
    which reads as the larger number."""
    paths = copy_examples(tmp_path / "in")
    _base_file_with(paths, {"FAKE1": "0.0", "FAKE3": "1.3e-07"})
    out = tmp_path / "out"
    assert cli().main(case_args(paths, out)) == 0
    ranked = {row["gene_symbol"]: row for row in table(out / "tables" / "ranked_genes.tsv")}
    assert int(ranked["FAKE3"]["rank"]) < int(ranked["FAKE1"]["rank"])
    assert ranked["FAKE1"]["base_at_bound"] == "yes" and ranked["FAKE1"]["score"] == "0"
    report = (out / "report.md").read_text(encoding="utf-8")
    line = next(line for line in report.splitlines() if line.startswith("| ") and "| FAKE1 |" in line)
    cells = [cell.strip() for cell in line.strip("|").split("|")]
    assert "<0.0001" not in line
    assert cells[3] == "<1e-30" and cells[5] == "0 (exact)"
    other = next(line for line in report.splitlines() if line.startswith("| ") and "| FAKE3 |" in line)
    assert float([cell.strip() for cell in other.strip("|").split("|")][3]) > 1e-30


def _reads_as(text: str) -> tuple[float, float]:
    """The lowest and the highest value a printed score may stand for."""
    if text.startswith("<"):
        return 0.0, float(text[1:])
    if text.startswith(">"):
        return float(text[1:]), 1.0
    return float(text), float(text)


@settings(deadline=None, max_examples=int(os.environ.get("MONOGENIC_INTEGRATOR_EXAMPLES", "100")))
@given(
    low=st.floats(0, 1) | st.floats(0, 1e-4) | st.floats(0, 1e-290) | st.floats(0.9999, 1),
    high=st.floats(0, 1) | st.floats(0, 1e-4) | st.floats(0, 1e-290) | st.floats(0.9999, 1),
)
@example(low=2.3e-322, high=1.3e-07)
def test_two_printed_scores_never_read_in_the_wrong_order(low, high):
    """The lower of two scores never prints as text that may stand for more than the text
    of the higher one, unless both print alike. Pinned: a base of 0 with every cap reached
    (about 2.3e-322) under a gene at 1.3e-07, printed '<0.0001' and '0.00000013' before."""
    low, high = sorted((low, high))
    shown = cli()._shown
    first, second = shown(low, True), shown(high, True)
    if first != second:
        assert _reads_as(first)[1] <= _reads_as(second)[0]
    assert (first == "0") == (low == 0) and (second == "1") == (high == 1)
