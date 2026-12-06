"""Helpers shared by the exomiser-prioritizer tests (a module name unique across skills, because
bare-name imports share sys.modules). Loads the skill's modules by path, so the tests run from
the repository and from a copy of the skill folder alone."""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parents[1]
DEMO_OUT = SKILL_DIR / "demo" / "exomiser_output"
FIXTURES = Path(__file__).resolve().parent / "fixtures"
DEFAULTS = json.loads((SKILL_DIR / "exo_defaults.json").read_text(encoding="utf-8"))


def load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def fake_install(tmp_path: Path, version="15.1.0", data_version="2512", assemblies=("hg38", "hg19"), java_major=21):
    """An Exomiser home with an empty jar, a data folder with every required file (empty), and a
    'java' that prints a version and nothing else."""
    home = tmp_path / f"exomiser-cli-{version}"
    home.mkdir()
    (home / f"exomiser-cli-{version}.jar").write_bytes(b"PK")
    (home / "application.properties").write_text("exomiser.phenotype.data-version=2512\n", encoding="utf-8")
    data = tmp_path / "data"
    files = DEFAULTS["required_data_files"]["value"]
    for rel in files["phenotype"]:
        p = data / rel.format(v=data_version)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(b"x")
    obo = data / f"{data_version}_phenotype" / "hp.obo"
    obo.write_text("format-version: 1.2\ndata-version: hp/releases/2025-05-06\n\n[Term]\nid: HP:0001159\nname: Syndactyly\n\n[Term]\nid: HP:0001250\nname: Seizure\n", encoding="utf-8")
    for a in assemblies:
        for rel in files["assembly"]:
            p = data / rel.format(v=data_version, a=a)
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(b"x")
    java = tmp_path / "java"
    java.write_text(f"#!/bin/sh\necho 'openjdk version \"{java_major}.0.13\" 2025-10-21' >&2\n", encoding="utf-8")
    java.chmod(0o755)
    return home, data, java
