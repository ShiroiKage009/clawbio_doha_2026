"""Tests that need the repository: the catalog entry, the CLI registry, the pyproject extra
and the contract copies.

scripts/standalone_check.py leaves this file out, because a skill copied on its own has
none of them (PLAN.md 5.1, "Proof").
"""

from __future__ import annotations

import json
import subprocess
import sys
import tomllib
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
    return next(e for e in catalog["skills"] if e["name"] == "cellxgene-census-fetch")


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
    assert entry["cli_alias"] == "census-fetch"
    assert entry["demo_command"] == "python clawbio.py run census-fetch --demo"


def test_cli_registry_points_at_the_script_and_allows_its_flags():
    from clawbio.cli import SKILLS

    spec = SKILLS["census-fetch"]
    assert spec["script"] == SKILL_DIR / "cellxgene_census_fetch.py"
    assert spec["demo_args"] == ["--demo"]
    assert {"--recorded", "--config", "--allow-large", "--estimate-only"} <= spec["allowed_extra_flags"]


def test_clawbio_run_demo_writes_the_slice(tmp_path):
    out = tmp_path / "out"
    proc = subprocess.run([sys.executable, str(REPO / "clawbio.py"), "run", "census-fetch", "--demo", "--output", str(out)], capture_output=True, text=True, cwd=REPO, timeout=300)
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert (out / "atlas_slice.json").is_file() and (out / "atlas_slice.h5ad").is_file()


def test_schema_and_module_copies_are_the_contracts():
    """The drift test of step 0.6 checks the fingerprints; this checks the bytes."""
    assert (SKILL_DIR / "schemas" / "atlas-slice.schema.json").read_bytes() == (REPO / "contracts" / "schemas" / "atlas-slice.schema.json").read_bytes()
    assert sorted(p.name for p in (SKILL_DIR / "schemas").iterdir()) == ["atlas-slice.schema.json"]
    assert (SKILL_DIR / "ccf_contract_io.py").read_bytes() == (REPO / "contracts" / "contract_io.py").read_bytes()


def test_the_contract_example_slice_passes_this_skills_checks():
    """The contract's own example manifest and .h5ad pass check_atlas_slice with this
    skill's schema copy, and the example's columns are the ones this skill writes."""
    import importlib.util

    spec = importlib.util.spec_from_file_location("ccf_contract_io", SKILL_DIR / "ccf_contract_io.py")
    cio = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(cio)
    example = REPO / "contracts" / "examples" / "atlas_slice.json"
    assert cio.check_atlas_slice(example, SKILL_DIR / "schemas") == []
    manifest = json.loads(example.read_text(encoding="utf-8"))
    assert manifest["obs_columns"]["cell_type_id"] == "cell_type_ontology_term_id"
    assert manifest["obs_columns"]["tissue_id"] == "tissue_general_ontology_term_id"
    assert manifest["var_columns"] == {"ensembl_gene_id": "feature_id", "gene_symbol": "feature_name"}


def test_pyproject_declares_the_extra():
    extras = tomllib.loads((REPO / "pyproject.toml").read_text(encoding="utf-8"))["project"]["optional-dependencies"]
    deps = extras["cellxgene-census-fetch"]
    assert any(d.startswith("cellxgene-census") for d in deps)
    assert any(d.startswith("tiledbsoma") for d in deps)
    assert any(d.startswith("jsonschema") for d in deps)


def test_data_handling_page_names_the_skill():
    assert "`cellxgene-census-fetch`" in (REPO / "docs" / "data-handling.md").read_text(encoding="utf-8")
