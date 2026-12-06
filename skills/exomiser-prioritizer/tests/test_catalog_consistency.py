"""Tests that need the repository: the catalog entry, the CLI registry and the contract copies.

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
CONTRACTS = ("phenopacket", "hpo-terms", "variant-calls", "pedigree", "qc", "base-scores", "candidates")


def _frontmatter() -> dict:
    text = (SKILL_DIR / "SKILL.md").read_text(encoding="utf-8")
    _, fm, _ = text.split("---", 2)
    return yaml.safe_load(fm)


def _entry() -> dict:
    catalog = json.loads(CATALOG.read_text(encoding="utf-8"))
    return next(e for e in catalog["skills"] if e["name"] == "exomiser-prioritizer")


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
    assert entry["cli_alias"] == "exomiser"
    assert entry["demo_command"] == "python clawbio.py run exomiser --demo"


def test_cli_registry_points_at_the_script_and_allows_its_flags():
    from clawbio.cli import SKILLS

    spec = SKILLS["exomiser"]
    assert spec["script"] == SKILL_DIR / "exomiser_prioritizer.py"
    assert spec["demo_args"] == ["--demo"]
    assert {"--vcf", "--ped", "--phenopacket", "--hpo-terms", "--variant-calls", "--qc", "--parse", "--prefix", "--case-id", "--assembly",
            "--check", "--config", "--exomiser-home", "--exomiser-data", "--java"} <= spec["allowed_extra_flags"]


def test_clawbio_run_demo_writes_both_files(tmp_path):
    out = tmp_path / "out"
    proc = subprocess.run([sys.executable, str(REPO / "clawbio.py"), "run", "exomiser", "--demo", "--output", str(out)], capture_output=True, text=True, cwd=REPO, timeout=300)
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert (out / "base_scores.tsv").is_file() and (out / "candidates.tsv").is_file()


def test_schema_copies_and_module_copy_are_the_contracts():
    for name in CONTRACTS:
        assert (SKILL_DIR / "schemas" / f"{name}.schema.json").read_bytes() == (REPO / "contracts" / "schemas" / f"{name}.schema.json").read_bytes(), name
    assert (SKILL_DIR / "exo_contract_io.py").read_bytes() == (REPO / "contracts" / "contract_io.py").read_bytes()
    index = json.loads((REPO / "contracts" / "index.json").read_text(encoding="utf-8"))
    own = sorted(e["name"] for e in index["contracts"] if "exomiser-prioritizer" in e["written_by"] + e["read_by"])
    assert own == sorted(CONTRACTS)
