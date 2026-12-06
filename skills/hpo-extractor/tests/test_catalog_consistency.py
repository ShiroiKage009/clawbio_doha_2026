"""Tests that need the repository: the catalog entry and the CLI registry.

scripts/standalone_check.py leaves this file out, because a skill copied on its own has
neither (PLAN.md 5.1, "Proof").
"""

from __future__ import annotations

import json
from pathlib import Path

import yaml

SKILL_DIR = Path(__file__).resolve().parents[1]
CATALOG = SKILL_DIR.parent / "catalog.json"


def _frontmatter() -> dict:
    text = (SKILL_DIR / "SKILL.md").read_text(encoding="utf-8")
    _, fm, _ = text.split("---", 2)
    return yaml.safe_load(fm)


def _entry() -> dict:
    catalog = json.loads(CATALOG.read_text(encoding="utf-8"))
    return next(e for e in catalog["skills"] if e["name"] == "hpo-extractor")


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
    assert entry["cli_alias"] == "hpo-extractor"
    assert entry["demo_command"] == "python clawbio.py run hpo-extractor --demo"


def test_cli_registry_points_at_the_script_and_allows_its_flags():
    from clawbio.cli import SKILLS

    spec = SKILLS["hpo-extractor"]
    assert spec["script"] == SKILL_DIR / "hpo_extractor.py"
    assert spec["demo_args"] == ["--demo"]
    assert {"--proposals", "--extract", "--provider", "--model", "--hpo-obo", "--refs-dir", "--config"} <= spec["allowed_extra_flags"]
    assert spec["allowed_extra_flags_without_values"] == {"--extract"}
    assert {"--proposals", "--hpo-obo", "--refs-dir", "--config"} <= spec["extra_path_flags"]


def test_frontmatter_keeps_model_and_effort_out():
    fm = _frontmatter()
    assert "model" not in fm and "effort" not in fm
    assert "model" not in fm["metadata"] and "effort" not in fm["metadata"]
