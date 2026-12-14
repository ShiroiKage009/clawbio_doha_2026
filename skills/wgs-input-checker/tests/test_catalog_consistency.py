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
CONTRACTS = ("variant-calls", "pedigree", "qc", "must-review")
# contracts/index.json may still name the skill by its old name until the index is updated
# (BUILD_STATUS.md, Decisions, 2026-12-06); either name is accepted.
INDEX_NAMES = ("wgs-input-checker", "nfcore-raredisease-wrapper")


def _frontmatter() -> dict:
    text = (SKILL_DIR / "SKILL.md").read_text(encoding="utf-8")
    _, fm, _ = text.split("---", 2)
    return yaml.safe_load(fm)


def _entry() -> dict:
    catalog = json.loads(CATALOG.read_text(encoding="utf-8"))
    return next(e for e in catalog["skills"] if e["name"] == "wgs-input-checker")


def test_catalog_entry_mirrors_skill_frontmatter():
    fm = _frontmatter()
    entry = _entry()
    assert entry["description"] == fm["description"]
    assert entry["version"] == fm["metadata"]["version"]
    assert entry["trigger_keywords"] == fm["metadata"]["openclaw"]["trigger_keywords"]


def test_catalog_shows_the_skill_cli_registered_with_its_demo():
    entry = _entry()
    assert entry["maturity_tier"] == "cli-registered"
    assert entry["cli_alias"] == "wgs-check"
    assert entry["demo_command"] == "python clawbio.py run wgs-check --demo"


def test_cli_registry_points_at_the_script_and_allows_its_flags():
    from clawbio.cli import SKILLS

    spec = SKILLS["wgs-check"]
    assert spec["script"] == SKILL_DIR / "wgs_input_checker.py"
    assert spec["demo_args"] == ["--demo"]
    assert {"--ped", "--snv-vcf", "--sv-vcf", "--mt-vcf", "--me-vcf", "--repeat-vcf", "--alignment", "--tool-output", "--proband",
            "--case-id", "--cut-reference", "--config"} <= spec["allowed_extra_flags"]
    assert "--cut-reference" in spec["allowed_extra_flags_without_values"]
    # 0.1.1: options for QC files and references given without a pipeline.
    assert {"--versions", "--reference-name", "--reference-fasta"} <= spec["allowed_extra_flags"]
    assert {"--versions", "--reference-fasta"} <= spec["extra_path_flags"]
    # No stale registration of the superseded pipeline wrapper.
    assert "raredisease" not in SKILLS
    assert not any("nfcore-raredisease-wrapper" in str(s["script"]) for s in SKILLS.values())


def test_registration_timeout_covers_a_whole_genome_trio():
    """clawbio run's default timeout is 300 s (clawbio/cli.py, --timeout); a skill raises it with
    'default_timeout_seconds' in its registration. On the 1000 Genomes CEU trio (30x CRAMs, a
    6,013,535-record VCF) 0.1.0 took 8 min 41 s run directly and timed out under clawbio run
    (/data/runs/trio-qc/logs/wic.log and state.json, 2026-12-14)."""
    from clawbio.cli import SKILLS

    assert SKILLS["wgs-check"]["default_timeout_seconds"] >= 4 * 521


def test_clawbio_run_demo_works(tmp_path):
    out = tmp_path / "out"
    proc = subprocess.run([sys.executable, str(REPO / "clawbio.py"), "run", "wgs-check", "--demo", "--output", str(out)],
                          capture_output=True, text=True, cwd=REPO, timeout=300)
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert (out / "variant_calls.json").is_file()


def test_schema_copies_and_module_copy_are_the_contracts():
    for name in CONTRACTS:
        assert (SKILL_DIR / "schemas" / f"{name}.schema.json").read_bytes() == (REPO / "contracts" / "schemas" / f"{name}.schema.json").read_bytes(), name
    assert (SKILL_DIR / "wic_contract_io.py").read_bytes() == (REPO / "contracts" / "contract_io.py").read_bytes()
    index = json.loads((REPO / "contracts" / "index.json").read_text(encoding="utf-8"))
    own = sorted(e["name"] for e in index["contracts"] if set(INDEX_NAMES) & set(e["written_by"] + e["read_by"]))
    assert own == sorted(CONTRACTS)
