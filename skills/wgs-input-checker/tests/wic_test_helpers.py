"""Helpers for the wgs-input-checker tests (module name unique across skills)."""

from __future__ import annotations

import importlib.util
import shutil
import sys
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parents[1]
FIXTURES = Path(__file__).resolve().parent / "fixtures"
DEMO_CASE = SKILL_DIR / "demo" / "democase"
PEDDY_FIXTURES = FIXTURES / "peddy"
# Real outputs of nf-core/raredisease 4.0.0 on this machine, kept outside the repository
# (CLAUDE.md, fixtures rule). Tests that read them carry the integration marker and skip when
# the folders are absent.
SMOKE_RESULTS = Path("/data/runs/smoke-raredisease/results")
QC_TEST_RESULTS = Path("/data/runs/raredisease-qc-test/results")
SAMTOOLS = shutil.which("samtools")

DEMO_PED = [
    {"family_id": "democase", "individual_id": "FATHER", "paternal_id": "0", "maternal_id": "0", "sex": "1", "phenotype": "1"},
    {"family_id": "democase", "individual_id": "MOTHER", "paternal_id": "0", "maternal_id": "0", "sex": "2", "phenotype": "1"},
    {"family_id": "democase", "individual_id": "PROBAND", "paternal_id": "FATHER", "maternal_id": "MOTHER", "sex": "1", "phenotype": "2"},
]
SMOKE_PED = [
    {"family_id": "amusingmarmoset", "individual_id": i, "paternal_id": p, "maternal_id": m, "sex": s, "phenotype": ph}
    for i, p, m, s, ph in (("ACC13778A1", "ACC13778A3", "ACC13778A2", "1", "2"), ("ACC13778A2", "0", "0", "2", "1"), ("ACC13778A3", "0", "0", "1", "1"))
]


def load(name: str):
    """Import a module of the skill folder by file path, once."""
    if name in sys.modules:
        return sys.modules[name]
    if str(SKILL_DIR) not in sys.path:
        sys.path.insert(0, str(SKILL_DIR))
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def copy_demo(tmp_path: Path) -> Path:
    """A writable copy of the demo case."""
    target = tmp_path / "democase"
    shutil.copytree(DEMO_CASE, target)
    return target
