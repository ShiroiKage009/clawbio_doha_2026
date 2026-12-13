"""Tests that need the repository: the catalog entry, the CLI registry and the contract copies.

scripts/standalone_check.py leaves this file out, because a skill copied on its own has
none of them (PLAN.md 5.1, "Proof").
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

SKILL_DIR = Path(__file__).resolve().parents[1]
REPO = SKILL_DIR.parents[1]
CATALOG = SKILL_DIR.parent / "catalog.json"
CONTRACTS = ("outliers",)
DEMO = SKILL_DIR / "demo"
ALIAS = "rna-outliers"


def _frontmatter() -> dict:
    text = (SKILL_DIR / "SKILL.md").read_text(encoding="utf-8")
    _, fm, _ = text.split("---", 2)
    return yaml.safe_load(fm)


def _entry() -> dict:
    catalog = json.loads(CATALOG.read_text(encoding="utf-8"))
    return next(e for e in catalog["skills"] if e["name"] == "rna-expression-outliers")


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
    assert entry["cli_alias"] == ALIAS
    assert entry["demo_command"] == f"python clawbio.py run {ALIAS} --demo"


def test_cli_registry_points_at_the_script_and_allows_its_flags():
    from clawbio.cli import SKILLS

    spec = SKILLS[ALIAS]
    assert spec["script"] == SKILL_DIR / "rna_expression_outliers.py"
    assert spec["demo_args"] == ["--demo"]
    flags = {"--metadata", "--proband", "--relatives", "--genes", "--case-id", "--genome-build", "--gtf", "--engine", "--threads", "--work-dir",
             "--config", "--check"}
    assert flags <= spec["allowed_extra_flags"]
    assert {"--metadata", "--genes", "--gtf", "--work-dir", "--config"} <= spec["extra_path_flags"]


def test_clawbio_run_demo_writes_outliers(tmp_path):
    out = tmp_path / "out"
    proc = subprocess.run([sys.executable, str(REPO / "clawbio.py"), "run", ALIAS, "--demo", "--output", str(out)], capture_output=True, text=True,
                          cwd=REPO, timeout=300)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-2000:]
    assert (out / "outliers.tsv").is_file() and (out / "result.json").is_file()


def test_clawbio_run_check_with_user_files(tmp_path):
    proc = subprocess.run([sys.executable, str(REPO / "clawbio.py"), "run", ALIAS, "--input", str(DEMO / "counts.tsv"), "--metadata", str(DEMO / "metadata.tsv"),
                           "--proband", "SYN01", "--genome-build", "GRCh38", "--check", "--output", str(tmp_path / "out")],
                          capture_output=True, text=True, cwd=REPO, timeout=300)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-2000:]


def test_schema_copies_and_module_copy_are_the_contracts():
    for name in CONTRACTS:
        assert (SKILL_DIR / "schemas" / f"{name}.schema.json").read_bytes() == (REPO / "contracts" / "schemas" / f"{name}.schema.json").read_bytes(), name
    assert (SKILL_DIR / "reo_contract_io.py").read_bytes() == (REPO / "contracts" / "contract_io.py").read_bytes()


def test_index_names_this_skill_as_the_writer_of_outliers():
    index = json.loads((REPO / "contracts" / "index.json").read_text(encoding="utf-8"))
    own = sorted(e["name"] for e in index["contracts"] if "rna-expression-outliers" in e["written_by"] + e["read_by"])
    assert own == sorted(CONTRACTS)


def test_reads_the_contract_example_candidates_as_a_gene_list():
    """contracts/examples/candidates.tsv (candidates/1.0) is a valid --genes file: one item per gene."""
    sys.path.insert(0, str(SKILL_DIR / "tests"))
    from reo_test_helpers import load

    matrix = load("reo_matrix")
    items = matrix.read_genes(REPO / "contracts" / "examples" / "candidates.tsv")
    assert items and all(i["ensembl"] or i["symbol"] for i in items)
    assert len({(i["ensembl"], i["symbol"]) for i in items}) == len(items)

