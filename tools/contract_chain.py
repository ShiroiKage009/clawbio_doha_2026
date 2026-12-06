#!/usr/bin/env python3
"""Contract chain check of the monogenic project (PLAN.md 11.1, step 0.6).

Runs the demo of each skill that ``contracts/index.json`` lists in ``written_by`` and
checks every contract file in the demo output:

1. against its contract, with the canonical validators of ``contracts/contract_io.py``
   (``validate_file``, and the checks that need only files beside it:
   ``check_variant_calls`` for a VCF manifest, ``check_atlas_slice`` for an atlas
   manifest, ``check_qc`` when a pedigree sits beside the QC file);
2. against the schema copy of every skill present that index.json says reads it, so a
   writer and a reader on different versions of a contract are found without running
   any workflow.

A contract the skill writes, by index.json, must appear in its demo output. A file is
taken for a contract by its default name (index.json ``file``) or by the contract its
first line or ``contract`` field states; any ``*.ped`` file is a pedigree.

Demos run through the catalog's ``demo_command`` (``clawbio.common.demo_runner``), or
``clawbio.py run <name> --demo --output <dir>`` for a skill the catalog does not list.

Usage::

    uv run python scripts/contract_chain.py [--skills-dir DIR] [SKILL ...]
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import re
import shlex
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from types import ModuleType

REPO = Path(__file__).resolve().parents[1]
CONTRACTS = REPO / "contracts"
SKILLS_DIR = REPO / "skills"
DEMO_TIMEOUT = 900
_SNIFF_SUFFIXES = {".tsv", ".json", ".jsonl", ".yaml", ".yml"}
_SNIFF_MAX_BYTES = 64 * 1024 * 1024
_TSV_CONTRACT = re.compile(r"^#contract=([a-z][a-z0-9-]*)/")
_YAML_CONTRACT = re.compile(r"^contract:\s*['\"]?([a-z][a-z0-9-]*)/", re.M)

_CANONICAL: dict[Path, ModuleType] = {}


def load_canonical(contracts_dir: Path = CONTRACTS) -> ModuleType:
    """The canonical ``contract_io`` module, loaded by path once (``contracts/`` is no package)."""
    key = Path(contracts_dir).resolve()
    if key not in _CANONICAL:
        spec = importlib.util.spec_from_file_location("canonical_contract_io_for_chain", key / "contract_io.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        _CANONICAL[key] = module
    return _CANONICAL[key]


def load_index(contracts_dir: Path = CONTRACTS) -> dict:
    return json.loads((Path(contracts_dir) / "index.json").read_text(encoding="utf-8"))


def _entries(index: dict) -> dict[str, dict]:
    return {entry["name"]: entry for entry in index["contracts"]}


def writers_present(skills_dir: Path, index: dict) -> list[str]:
    """Sorted names of the skill folders that index.json lists as a writer of a contract."""
    skills_dir = Path(skills_dir)
    named = {name for entry in index["contracts"] for name in entry.get("written_by", [])}
    return sorted(name for name in named if (skills_dir / name).is_dir())


def needs_pipeline(skill_dir: Path) -> bool:
    """True when the skill's SKILL.md requires ``nextflow``: its demo is a pipeline test profile."""
    if str(REPO) not in sys.path:
        sys.path.insert(0, str(REPO))
    from clawbio.common.skill_manifest import SkillManifestError, read_skill_manifest

    try:
        manifest = read_skill_manifest(Path(skill_dir))
    except (SkillManifestError, FileNotFoundError, OSError):
        return False
    requires = manifest.openclaw.get("requires") if isinstance(manifest.openclaw, dict) else None
    bins = requires.get("bins") if isinstance(requires, dict) else None
    return isinstance(bins, list) and "nextflow" in [str(b) for b in bins]


def _stated_contract(path: Path) -> str | None:
    """The contract a file states in its first line or its ``contract`` field, or None."""
    if path.suffix not in _SNIFF_SUFFIXES or path.stat().st_size > _SNIFF_MAX_BYTES:
        return None
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError):
        return None
    if path.suffix == ".tsv":
        match = _TSV_CONTRACT.match(text)
        return match.group(1) if match else None
    if path.suffix in (".yaml", ".yml"):
        match = _YAML_CONTRACT.search(text)
        return match.group(1) if match else None
    candidates = [text]
    if path.suffix == ".jsonl":
        candidates = [text.split("\n", 1)[0]]
    for chunk in candidates:
        try:
            value = json.loads(chunk)
        except json.JSONDecodeError:
            return None
        if isinstance(value, dict) and isinstance(value.get("contract"), str):
            return value["contract"].split("/")[0]
    return None


def contract_files(out_dir: Path, index: dict) -> dict[str, list[Path]]:
    """Contract name -> sorted files of the output folder taken for that contract."""
    entries = _entries(index)
    by_file = {entry["file"]: name for name, entry in entries.items()}
    found: dict[str, set[Path]] = {}
    for path in sorted(Path(out_dir).rglob("*")):
        if not path.is_file() or "reproducibility" in path.relative_to(out_dir).parts:
            continue
        stated = _stated_contract(path)
        if stated in entries:
            contract = stated
        elif path.suffix == ".ped":
            contract = "pedigree"
        else:
            contract = by_file.get(path.name)
        if contract:
            found.setdefault(contract, set()).add(path)
    return {name: sorted(paths) for name, paths in sorted(found.items())}


def validate_contract_file(path: Path, contract: str, schema_dir: Path | None = None, *, cross_checks: bool = True) -> list[str]:
    """Error messages for one file against one contract, using the canonical validators with
    the schema in ``schema_dir`` (default: ``contracts/schemas``)."""
    cio = load_canonical()
    schema_path = Path(schema_dir or cio.SCHEMA_DIR) / f"{contract}.schema.json"
    if not schema_path.exists():
        return [f"no schema for {contract} in {schema_path.parent}"]
    schema = json.loads(schema_path.read_text(encoding="utf-8"))
    errors = list(cio.validate_file(path, schema))
    if errors or not cross_checks:
        return errors
    if contract == "variant-calls":
        errors += cio.check_variant_calls(path)
    elif contract == "atlas-slice":
        errors += cio.check_atlas_slice(path)
    elif contract == "qc":
        peds = sorted(path.parent.glob("*.ped"))
        if len(peds) == 1:
            errors += cio.check_qc(path, peds[0])
    return errors


def check_output(skill: str, out_dir: Path, *, skills_dir: Path = SKILLS_DIR, index: dict | None = None) -> list[str]:
    """Every chain problem of one skill's demo output, each naming the skill and the file."""
    index = load_index() if index is None else index
    entries = _entries(index)
    out_dir = Path(out_dir)
    found = contract_files(out_dir, index)
    problems = []
    for name in sorted(n for n, e in entries.items() if skill in e.get("written_by", [])):
        if not found.get(name):
            problems.append(f"{skill}: its demo output holds no file for {name} (default name {entries[name]['file']}), which index.json says it writes")
    for name, paths in found.items():
        readers = [r for r in entries[name].get("read_by", []) if r != skill and (Path(skills_dir) / r).is_dir()]
        for path in paths:
            rel = path.relative_to(out_dir).as_posix()
            for error in validate_contract_file(path, name):
                problems.append(f"{skill}: {rel} against contracts/{entries[name]['schema']}: {error}")
            for reader in sorted(readers):
                reader_schemas = Path(skills_dir) / reader / "schemas"
                if not (reader_schemas / f"{name}.schema.json").exists():
                    problems.append(f"{skill}: {rel}: the reader {reader} carries no schema for {name}")
                    continue
                for error in validate_contract_file(path, name, reader_schemas, cross_checks=False):
                    problems.append(f"{skill}: {rel} against the {name} schema {reader} carries: {error}")
    return problems


def _catalog_demo(name: str) -> str | None:
    catalog = REPO / "skills" / "catalog.json"
    try:
        skills = json.loads(catalog.read_text(encoding="utf-8"))["skills"]
    except (OSError, ValueError, KeyError):
        return None
    return next((s.get("demo_command") for s in skills if s.get("name") == name and s.get("demo_command")), None)


def run_demo(name: str, out_dir: Path, *, timeout: int = DEMO_TIMEOUT) -> dict:
    """Run a skill's demo with ``--output out_dir``; returns {command, exit_code, stderr_tail, passed}."""
    if str(REPO) not in sys.path:
        sys.path.insert(0, str(REPO))
    from clawbio.common import demo_runner

    if _catalog_demo(name):
        return demo_runner.run_demo(name, Path(out_dir), timeout=timeout)
    argv = [sys.executable, str(REPO / "clawbio.py"), "run", name, "--demo", "--output", str(out_dir)]
    started = time.time()
    try:
        proc = subprocess.run(argv, cwd=str(REPO), capture_output=True, text=True, timeout=timeout)
        code, tail = proc.returncode, (proc.stderr or proc.stdout)[-500:]
    except subprocess.TimeoutExpired:
        code, tail = -1, f"TIMEOUT after {timeout}s"
    return {"name": name, "command": shlex.join(argv), "exit_code": code, "elapsed": round(time.time() - started, 1), "stderr_tail": tail, "passed": code == 0}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("skills", nargs="*", help="skill names (default: every writer present)")
    parser.add_argument("--skills-dir", type=Path, default=SKILLS_DIR)
    args = parser.parse_args(argv)
    index = load_index()
    names = args.skills or writers_present(args.skills_dir, index)
    failed = 0
    for name in names:
        if needs_pipeline(args.skills_dir / name):
            print(f"SKIP {name}: requires nextflow; its demo is the pipeline's test profile")
            continue
        with tempfile.TemporaryDirectory(prefix=f"chain-{name}-") as tmp:
            out = Path(tmp) / "demo_output"
            run = run_demo(name, out)
            problems = [f"{name}: demo failed ({run['command']}): {run['stderr_tail']}"] if not run["passed"] else check_output(name, out, skills_dir=args.skills_dir, index=index)
        print(f"{'FAIL' if problems else 'PASS'} {name}")
        for problem in problems:
            print(f"  {problem}")
        failed += bool(problems)
    print(f"{len(names)} skills checked, {failed} failed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
