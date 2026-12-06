"""Tests that need the repository: the catalog entry and the CLI registry.

scripts/standalone_check.py leaves this file out, because a skill copied on its own has
neither (PLAN.md 5.1, "Proof").
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import yaml

SKILL_DIR = Path(__file__).resolve().parents[1]
REPO = SKILL_DIR.parents[1]
CATALOG = SKILL_DIR.parent / "catalog.json"


def _frontmatter() -> dict:
    text = (SKILL_DIR / "SKILL.md").read_text(encoding="utf-8")
    _, fm, _ = text.split("---", 2)
    return yaml.safe_load(fm)


def _entry() -> dict:
    catalog = json.loads(CATALOG.read_text(encoding="utf-8"))
    return next(e for e in catalog["skills"] if e["name"] == "rna-evidence-linker")


def test_catalog_entry_mirrors_skill_frontmatter():
    fm = _frontmatter()
    entry = _entry()
    assert entry["description"] == fm["description"]
    assert entry["version"] == fm["metadata"]["version"]
    assert entry["tags"] == fm["metadata"]["tags"]
    assert entry["trigger_keywords"] == fm["metadata"]["openclaw"]["trigger_keywords"]


def test_catalog_shows_the_skill_cli_registered_with_its_demo():
    entry = _entry()
    assert entry["maturity_tier"] == "cli-registered"
    assert entry["cli_alias"] == "rna-evidence"
    assert entry["demo_command"] == "python clawbio.py run rna-evidence --demo"


def test_cli_registry_points_at_the_script_and_allows_its_flags():
    from clawbio.cli import SKILLS

    spec = SKILLS["rna-evidence"]
    assert spec["script"] == SKILL_DIR / "rna_evidence_linker.py"
    assert spec["demo_args"] == ["--demo"]
    assert {"--outliers", "--candidates", "--blood-expression", "--config", "--retrieved"} <= spec["allowed_extra_flags"]


def test_clawbio_run_demo_writes_evidence(tmp_path):
    out = tmp_path / "out"
    proc = subprocess.run([sys.executable, str(REPO / "clawbio.py"), "run", "rna-evidence", "--demo", "--output", str(out)], capture_output=True, text=True, cwd=REPO, timeout=300)
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert (out / "evidence.jsonl").is_file()


def test_schema_copies_are_the_contracts():
    """The skill's schema copies and its contract_io copy match contracts/ (the drift test
    of step 0.6 checks the fingerprints; this checks the bytes)."""
    for name in ("outliers", "candidates", "blood-expression", "evidence-row"):
        assert (SKILL_DIR / "schemas" / f"{name}.schema.json").read_bytes() == (REPO / "contracts" / "schemas" / f"{name}.schema.json").read_bytes(), name
    assert (SKILL_DIR / "rel_contract_io.py").read_bytes() == (REPO / "contracts" / "contract_io.py").read_bytes()


def test_known_answer_fixtures_are_the_contract_examples():
    """The known-answer test of the skill reads tests/fixtures/contract_examples: the three
    example tables, and the RNA rows of the example evidence file as the expected rows.
    They are the contract author's files, byte for byte; when a promotion of `outliers`
    regenerates the examples, this test says the copies are stale."""
    fixtures = SKILL_DIR / "tests" / "fixtures" / "contract_examples"
    for name in ("outliers.tsv", "candidates.tsv", "blood_expression.tsv"):
        assert (fixtures / name).read_bytes() == (REPO / "contracts" / "examples" / name).read_bytes(), name
    lines = (REPO / "contracts" / "examples" / "evidence.jsonl").read_text(encoding="utf-8").splitlines()
    rna = [line for line in lines if json.loads(line).get("modality") == "rna"]
    assert (fixtures / "evidence_rna_rows.jsonl").read_text(encoding="utf-8").splitlines() == rna
    assert [lines.index(line) + 1 for line in rna] == [29, 30, 31, 32, 33, 34], "the test's docstring cites these line numbers"
