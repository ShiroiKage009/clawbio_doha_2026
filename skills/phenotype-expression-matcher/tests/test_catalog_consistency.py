"""Tests that need the repository: the catalog entry, the CLI registry and contracts/.

scripts/standalone_check.py leaves this file out, because a skill copied on its own has
none of them (PLAN.md 5.1, "Proof").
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
NAME = "phenotype-expression-matcher"
ALIAS = "expression-match"


def _frontmatter() -> dict:
    text = (SKILL_DIR / "SKILL.md").read_text(encoding="utf-8")
    _, fm, _ = text.split("---", 2)
    return yaml.safe_load(fm)


def _entry() -> dict:
    catalog = json.loads(CATALOG.read_text(encoding="utf-8"))
    return next(e for e in catalog["skills"] if e["name"] == NAME)


def test_catalog_entry_mirrors_skill_frontmatter():
    fm = _frontmatter()
    entry = _entry()
    assert entry["description"] == fm["description"]
    assert entry["version"] == fm["metadata"]["version"]
    assert entry["tags"] == fm["metadata"]["tags"]
    assert entry["trigger_keywords"] == fm["metadata"]["openclaw"]["trigger_keywords"]
    assert "model" not in fm and "effort" not in fm and "model" not in fm["metadata"] and "effort" not in fm["metadata"]


def test_catalog_shows_the_skill_cli_registered_with_its_demo():
    entry = _entry()
    assert entry["maturity_tier"] == "cli-registered"
    assert entry["cli_alias"] == ALIAS
    assert entry["demo_command"] == f"python clawbio.py run {ALIAS} --demo"


def test_cli_registry_points_at_the_script_and_allows_its_flags():
    from clawbio.cli import SKILLS

    spec = SKILLS[ALIAS]
    assert spec["script"] == SKILL_DIR / "phenotype_expression_matcher.py"
    assert spec["demo_args"] == ["--demo"]
    assert {"--candidates", "--hpo-terms", "--phenopacket", "--atlas", "--refs", "--config", "--retrieved"} <= spec["allowed_extra_flags"]


def test_clawbio_run_demo_writes_both_contract_files(tmp_path):
    out = tmp_path / "out"
    proc = subprocess.run([sys.executable, str(REPO / "clawbio.py"), "run", ALIAS, "--demo", "--output", str(out)], capture_output=True, text=True, cwd=REPO, timeout=300)
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert (out / "evidence.jsonl").is_file() and (out / "blood_expression.tsv").is_file()


def test_schema_copies_are_the_contracts():
    """The skill's schema copies and its contract_io copy match contracts/ (the drift test of
    step 0.6 checks the fingerprints; this checks the bytes), and they are the contracts
    contracts/index.json says the skill reads and writes."""
    index = json.loads((REPO / "contracts" / "index.json").read_text(encoding="utf-8"))
    named = sorted(c["name"] for c in index["contracts"] if NAME in c.get("read_by", []) + c.get("written_by", []))
    assert named == sorted(p.name.removesuffix(".schema.json") for p in (SKILL_DIR / "schemas").glob("*.schema.json"))
    for name in named:
        assert (SKILL_DIR / "schemas" / f"{name}.schema.json").read_bytes() == (REPO / "contracts" / "schemas" / f"{name}.schema.json").read_bytes(), name
    assert (SKILL_DIR / "pem_contract_io.py").read_bytes() == (REPO / "contracts" / "contract_io.py").read_bytes()


def test_blood_table_of_the_demo_is_read_by_the_contract_reader_of_its_consumer(tmp_path):
    """rna-evidence-linker reads blood_expression.tsv (PLAN.md 6.4). Its schema copy, not its
    code, is what this skill must match: the demo's table validates against that copy."""
    reader = REPO / "skills" / "rna-evidence-linker" / "schemas" / "blood-expression.schema.json"
    out = tmp_path / "out"
    proc = subprocess.run([sys.executable, str(SKILL_DIR / "phenotype_expression_matcher.py"), "--demo", "--output", str(out)], capture_output=True, text=True, timeout=300)
    assert proc.returncode == 0, proc.stderr[-2000:]
    sys.path.insert(0, str(REPO / "contracts"))
    try:
        import contract_io
    finally:
        sys.path.pop(0)
    schema = json.loads(reader.read_text(encoding="utf-8"))
    rows = contract_io.read_tsv(out / "blood_expression.tsv", schema)
    assert len(rows) == 6 and contract_io.validate_rows(rows, schema) == []
