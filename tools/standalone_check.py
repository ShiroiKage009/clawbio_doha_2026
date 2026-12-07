#!/usr/bin/env python3
"""Standalone check of one skill (PLAN.md 5.1 "Proof", 11.3 gate 1 item 3).

Shows that a skill works with no other skill present. Steps, in order; the first that
fails ends the check:

1. ``validate``: the folder name is a skill name, SKILL.md has readable frontmatter whose
   ``name`` is the folder's, the declared Python requirement holds for this interpreter,
   every declared package is a valid requirement, the skill has a Python entry point
   that takes ``--demo`` and ``--output``, and a ``tests/`` folder with tests.
2. ``sources``: a static scan of the skill's Python files. Refused: an import of a module
   that only another skill folder provides; an import of ``clawbio.skills`` (the wheel
   can bundle other skills there); a string holding the absolute path of this checkout;
   a string naming another skill's folder (``skills/<other>``). Docstrings are not read.
3. ``environment``: copies the folder to ``<tmp>/skills/<name>`` in a new temporary
   directory outside the repository (in a git checkout only what git would commit:
   tracked files and untracked ones that are not ignored), and creates a virtual environment there with
   ``uv``, holding the ``clawbio`` package of this checkout (a wheel built with the
   build hooks off, so no other skill is bundled) and the packages the frontmatter
   declares (``metadata.dependencies.packages`` and ``metadata.openclaw.install``
   entries of kind ``pip`` or ``uv``), pinned to ``uv.lock`` where the lock has them.
4. ``demo``: runs ``<entry> --demo --output <tmp>/demo_output`` from an empty working
   directory. A wrapper whose SKILL.md requires ``nextflow`` runs ``--demo --check``
   instead, because its demo is the pipeline's own test profile (PLAN.md 5.1). The demo
   must exit 0, write something under ``--output``, and nothing anywhere else in the copy.
5. ``tests``: installs the test runners (pytest, hypothesis, inline-snapshot, pinned to
   ``uv.lock``) and runs the skill's tests without the ``demo_snapshot``, ``integration``
   and ``network`` markers and without any ``test_catalog_consistency.py``.

Prints one line per step and ``RESULT PASS`` or ``RESULT FAIL at <step>: <reason>``;
exits 0 on pass, 1 on failure. The temporary directory is removed unless ``--keep``.

Usage::

    uv run python scripts/standalone_check.py <skill> [--skills-dir DIR] [--keep]
                                              [--work-dir DIR] [--timeout SECONDS]
"""

from __future__ import annotations

import argparse
import ast
import configparser
import importlib.metadata
import os
import re
import shutil
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from clawbio.common.skill_entry import detect_entry_point, run_flags  # noqa: E402
from clawbio.common.skill_manifest import SkillManifestError, read_skill_manifest  # noqa: E402

STEPS = ("validate", "sources", "environment", "demo", "tests")
LEFT_OUT_MARKERS = "not demo_snapshot and not integration and not network"
LEFT_OUT_FILE = "test_catalog_consistency.py"
TEST_RUNNERS = ("pytest", "hypothesis", "inline-snapshot")
DEFAULT_TIMEOUT = 1800
_SKILL_NAME = re.compile(r"^[a-z0-9]+(?:-[a-z0-9]+)*$")
_INSTALLABLE_KINDS = {"pip", "uv"}
# Removed from the environment of every command run in the copy, so nothing points back
# at this checkout or its virtual environment.
_SCRUBBED_ENV = ("PYTHONPATH", "PYTHONHOME", "PYTHONSTARTUP", "VIRTUAL_ENV", "CLAWBIO_ROOT", "UV_PROJECT_ENVIRONMENT", "UV_PROJECT", "PYTEST_ADDOPTS", "PYTEST_PLUGINS", "CONDA_PREFIX")
_CACHE_DIRS = ("__pycache__", ".pytest_cache", ".hypothesis", ".mypy_cache", ".ruff_cache")


class StepFailed(Exception):
    def __init__(self, step: str, detail: str):
        super().__init__(f"{step}: {detail}")
        self.step = step
        self.detail = detail


@dataclass
class Plan:
    name: str
    skill_dir: Path
    entry: Path
    demo_args: list[str]
    packages: list[str]
    skipped: list[str]


# ----------------------------------------------------------------------- helpers


def declared_dependencies(skill_dir: Path) -> tuple[list[str], list[str]]:
    """The pip requirements the SKILL.md frontmatter declares, sorted and unique, and the
    install entries of another kind (conda, brew, ...), which the check does not install."""
    manifest = read_skill_manifest(Path(skill_dir))
    packages: set[str] = set()
    deps = manifest.dependencies
    if isinstance(deps, dict):
        listed = deps.get("packages") or []
        packages.update(str(p) for p in (listed if isinstance(listed, list) else [listed]) if p)
    elif isinstance(deps, list):
        packages.update(str(p) for p in deps if p)
    skipped = []
    install = (manifest.openclaw.get("install") if isinstance(manifest.openclaw, dict) else None) or []
    for item in install if isinstance(install, list) else []:
        if not isinstance(item, dict) or not item.get("package"):
            continue
        kind = str(item.get("kind") or "")
        if kind in _INSTALLABLE_KINDS:
            packages.add(str(item["package"]))
        else:
            skipped.append(f"{kind or 'unknown'}: {item['package']}")
    return sorted(packages), sorted(skipped)


def needs_pipeline(skill_dir: Path) -> bool:
    manifest = read_skill_manifest(Path(skill_dir))
    requires = manifest.openclaw.get("requires") if isinstance(manifest.openclaw, dict) else None
    bins = requires.get("bins") if isinstance(requires, dict) else None
    return isinstance(bins, list) and "nextflow" in [str(b) for b in bins]


def pytest_argv(python: Path, work: Path, name: str) -> list[str]:
    """The test command run in the copy."""
    return [
        str(python), "-m", "pytest", f"skills/{name}/tests",
        "-m", LEFT_OUT_MARKERS,
        f"--ignore-glob=*/{LEFT_OUT_FILE}",
        "-c", str(work / "pytest.ini"), "--rootdir", str(work),
        "-p", "no:cacheprovider", "-q",
    ]


def _clean_env() -> dict[str, str]:
    env = {k: v for k, v in os.environ.items() if k not in _SCRUBBED_ENV and not k.startswith("PYTEST_")}
    env["PYTHONNOUSERSITE"] = "1"
    env.setdefault("MPLBACKEND", "Agg")
    return env


def _run(argv: list[str], *, cwd: Path, timeout: int, env: dict[str, str] | None = None) -> subprocess.CompletedProcess:
    return subprocess.run(argv, cwd=str(cwd), capture_output=True, text=True, timeout=timeout, env=env or _clean_env())


def _tail(proc: subprocess.CompletedProcess, lines: int = 25) -> str:
    text = "\n".join(part for part in (proc.stdout, proc.stderr) if part).strip()
    return "\n".join(text.splitlines()[-lines:])


def _files(folder: Path) -> set[str]:
    return {p.relative_to(folder).as_posix() for p in folder.rglob("*") if p.is_file() and not any(part in _CACHE_DIRS for part in p.relative_to(folder).parts)}


# ---------------------------------------------------------------------- step 1


def validate(name: str, skills_dir: Path) -> Plan:
    if not _SKILL_NAME.match(name):
        raise StepFailed("validate", f"{name!r} is not a skill folder name (lowercase letters, digits and hyphens)")
    skill_dir = Path(skills_dir) / name
    if not skill_dir.is_dir():
        raise StepFailed("validate", f"no skill folder {name} in {skills_dir}")
    if not (skill_dir / "SKILL.md").is_file():
        raise StepFailed("validate", f"{name} has no SKILL.md")
    try:
        manifest = read_skill_manifest(skill_dir)
        packages, skipped = declared_dependencies(skill_dir)
        pipeline = needs_pipeline(skill_dir)
    except SkillManifestError as error:
        raise StepFailed("validate", str(error)) from error
    if manifest.name != name:
        raise StepFailed("validate", f"SKILL.md names the skill {manifest.name!r}, not {name!r}")
    try:
        from packaging.requirements import InvalidRequirement, Requirement
        from packaging.specifiers import InvalidSpecifier, SpecifierSet
    except ImportError:  # pragma: no cover - packaging comes with pytest and pip
        Requirement = None
    if Requirement is not None:
        for spec in packages:
            try:
                Requirement(spec)
            except InvalidRequirement as error:
                raise StepFailed("validate", f"declared package {spec!r} is not a requirement: {error}") from error
        wanted = manifest.dependencies.get("python") if isinstance(manifest.dependencies, dict) else None
        if wanted:
            try:
                ok = SpecifierSet(str(wanted)).contains(".".join(map(str, sys.version_info[:3])))
            except InvalidSpecifier as error:
                raise StepFailed("validate", f"python requirement {wanted!r} is not valid: {error}") from error
            if not ok:
                raise StepFailed("validate", f"SKILL.md needs python {wanted}; this interpreter is {sys.version.split()[0]}")
    entry = detect_entry_point(skill_dir, name)
    if entry is None or entry.suffix != ".py":
        raise StepFailed("validate", f"{name} has no Python entry point")
    flags = run_flags(entry)
    missing = [flag for flag in ("--demo", "--output") if flag not in flags]
    if missing:
        raise StepFailed("validate", f"the entry point {entry.name} does not define {', '.join(missing)}")
    tests = skill_dir / "tests"
    if not tests.is_dir() or not any(tests.rglob("test_*.py")):
        raise StepFailed("validate", f"{name} has no tests/ folder with test files")
    demo_args = ["--demo", "--check"] if pipeline else ["--demo"]
    return Plan(name, skill_dir, entry, demo_args, packages, skipped)


# ---------------------------------------------------------------------- step 2


def _top_modules(folder: Path) -> set[str]:
    """Names a folder offers to ``import`` when it is on sys.path: its root .py files and
    its root folders that hold Python files."""
    names = {p.stem for p in folder.glob("*.py")}
    names |= {p.name for p in folder.iterdir() if p.is_dir() and not p.name.startswith(".") and p.name not in _CACHE_DIRS and any(p.rglob("*.py"))}
    return names


def _own_modules(folder: Path) -> set[str]:
    names = set()
    for path in folder.rglob("*"):
        if any(part in _CACHE_DIRS for part in path.relative_to(folder).parts):
            continue
        if path.suffix == ".py":
            names.add(path.stem)
        elif path.is_dir():
            names.add(path.name)
    return names


def _docstring_nodes(tree: ast.AST) -> set[int]:
    found = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) and node.body:
            first = node.body[0]
            if isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant) and isinstance(first.value.value, str):
                found.add(id(first.value))
    return found


def scan_sources(plan: Plan, skills_dir: Path, repo: Path = REPO) -> list[str]:
    """Static evidence that the skill reaches outside its folder."""
    skills_dir = Path(skills_dir)
    others: dict[str, list[str]] = {}
    for folder in sorted(p for p in skills_dir.iterdir() if p.is_dir() and p.name != plan.name and not p.name.startswith(".")):
        for module in _top_modules(folder):
            others.setdefault(module, []).append(folder.name)
    other_names = sorted(f.name for f in skills_dir.iterdir() if f.is_dir() and f.name != plan.name and not f.name.startswith("."))
    own = _own_modules(plan.skill_dir)
    try:
        installed = set(importlib.metadata.packages_distributions())
    except Exception:  # pragma: no cover - metadata of a broken distribution
        installed = set()
    forbidden_paths = {str(Path(repo).resolve()), str(skills_dir.resolve())}
    other_path = re.compile(r"(?:^|[/\\])skills[/\\](" + "|".join(map(re.escape, other_names)) + r")(?:[/\\'\"]|$)") if other_names else None
    problems = []
    for path in sorted(plan.skill_dir.rglob("*.py")):
        rel = path.relative_to(plan.skill_dir).as_posix()
        if any(part in _CACHE_DIRS for part in path.relative_to(plan.skill_dir).parts):
            continue
        try:
            tree = ast.parse(path.read_text(encoding="utf-8"))
        except (SyntaxError, UnicodeDecodeError) as error:
            problems.append(f"{rel}: cannot be parsed: {error}")
            continue
        docstrings = _docstring_nodes(tree)
        for node in ast.walk(tree):
            modules = []
            if isinstance(node, ast.Import):
                modules = [alias.name for alias in node.names]
            elif isinstance(node, ast.ImportFrom) and not node.level and node.module:
                modules = [node.module] + [f"{node.module}.{alias.name}" for alias in node.names]
            for module in modules:
                root = module.split(".")[0]
                if module == "clawbio.skills" or module.startswith("clawbio.skills."):
                    problems.append(f"{rel}, line {node.lineno}: imports {module}; other skills are not part of the clawbio package a standalone skill may use")
                elif root in others and root not in own and root not in sys.stdlib_module_names and root not in installed:
                    problems.append(f"{rel}, line {node.lineno}: imports {root}, a module of skill {', '.join(others[root])}")
            if isinstance(node, ast.Constant) and isinstance(node.value, str) and id(node) not in docstrings:
                for forbidden in forbidden_paths:
                    if forbidden in node.value:
                        problems.append(f"{rel}, line {node.lineno}: a hard-coded path into the checkout ({forbidden})")
                if other_path and (match := other_path.search(node.value)):
                    problems.append(f"{rel}, line {node.lineno}: names the folder of skill {match.group(1)}")
    return sorted(set(problems))


# ---------------------------------------------------------------------- step 3


def make_work_dir(work_dir: Path | None, repo: Path = REPO) -> Path:
    base = Path(work_dir or tempfile.gettempdir()).resolve()
    repo = Path(repo).resolve()
    if base == repo or repo in base.parents:
        raise StepFailed("environment", f"the work directory {base} is inside the repository; the copy must stand outside it")
    base.mkdir(parents=True, exist_ok=True)
    return Path(tempfile.mkdtemp(prefix="clawbio-standalone-", dir=base))


def _pytest_markers(repo: Path) -> str:
    parser = configparser.ConfigParser()
    parser.read(Path(repo) / "pytest.ini", encoding="utf-8")
    return parser.get("pytest", "markers", fallback="").strip()


def files_to_copy(skill_dir: Path) -> set[str] | None:
    """The files of ``skill_dir`` that git would commit, relative to it, or None outside a git checkout.

    Tracked files plus untracked ones that are not ignored, as they are on disk; a deleted file
    is left out. An ignored file lives only on the builder's disk, and a test that needs it
    passes here and fails on the merge (synthetic-case-builder 0.2.0, 7 December 2026).
    """
    proc = subprocess.run(["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard", "--", "."],
                          cwd=skill_dir, capture_output=True, text=True)
    if proc.returncode != 0:
        return None
    files = set()
    for rel in proc.stdout.split("\0"):
        parts = Path(rel).parts
        if rel and (skill_dir / rel).is_file() and not set(parts) & set(_CACHE_DIRS) and not rel.endswith(".pyc"):
            files.add(Path(rel).as_posix())
    return files


def _copy_skill(skill_dir: Path, copy: Path) -> None:
    files = files_to_copy(skill_dir)
    if files is None:
        shutil.copytree(skill_dir, copy, ignore=shutil.ignore_patterns(*_CACHE_DIRS, "*.pyc"))
        return
    for rel in sorted(files):
        (copy / rel).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(skill_dir / rel, copy / rel)


def build_environment(plan: Plan, work: Path, repo: Path, timeout: int) -> Path:
    uv = shutil.which("uv")
    if not uv:
        raise StepFailed("environment", "uv is not on PATH (https://docs.astral.sh/uv/)")
    copy = work / "skills" / plan.name
    _copy_skill(plan.skill_dir, copy)
    (work / "run").mkdir()
    markers = _pytest_markers(repo).replace("\n", "\n    ")
    (work / "pytest.ini").write_text(f"[pytest]\naddopts = --import-mode=importlib\nmarkers =\n    {markers}\n", encoding="utf-8")

    env = _clean_env()
    wheel_env = {**env, "HATCH_BUILD_NO_HOOKS": "true"}
    steps = [
        ("build the clawbio wheel", [uv, "build", "--wheel", "--quiet", "--out-dir", str(work / "wheel"), str(repo)], wheel_env, work),
        ("export uv.lock as constraints", [uv, "export", "--frozen", "--no-hashes", "--no-emit-project", "--all-extras", "--all-groups", "--format", "requirements-txt", "--quiet", "--output-file", str(work / "constraints.txt")], env, repo),
        ("create the virtual environment", [uv, "venv", "--quiet", "--python", sys.executable, str(work / "venv")], env, work),
    ]
    for what, argv, step_env, cwd in steps:
        proc = _run(argv, cwd=cwd, timeout=timeout, env=step_env)
        if proc.returncode != 0:
            raise StepFailed("environment", f"could not {what}:\n{_tail(proc)}")
    python = work / "venv" / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
    wheels = sorted((work / "wheel").glob("clawbio-*.whl"))
    if len(wheels) != 1:
        raise StepFailed("environment", f"expected one clawbio wheel, found {[w.name for w in wheels]}")
    proc = _run([uv, "pip", "install", "--quiet", "--python", str(python), "--constraints", str(work / "constraints.txt"), str(wheels[0]), *plan.packages], cwd=work, timeout=timeout, env=env)
    if proc.returncode != 0:
        raise StepFailed("environment", f"could not install clawbio and {', '.join(plan.packages) or 'no declared packages'}:\n{_tail(proc)}")
    return python


# ---------------------------------------------------------------------- step 4


def run_demo(plan: Plan, python: Path, work: Path, timeout: int) -> str:
    copy = work / "skills" / plan.name
    entry = copy / plan.entry.relative_to(plan.skill_dir)
    out = work / "demo_output"
    before = _files(copy)
    argv = [str(python), str(entry), *plan.demo_args, "--output", str(out)]
    try:
        proc = _run(argv, cwd=work / "run", timeout=timeout)
    except subprocess.TimeoutExpired as error:
        raise StepFailed("demo", f"timed out after {timeout} s") from error
    if proc.returncode != 0:
        raise StepFailed("demo", f"exit {proc.returncode} from {' '.join(plan.demo_args)}:\n{_tail(proc)}")
    stray = sorted(_files(copy) - before) + sorted(f"(working directory) {p}" for p in _files(work / "run"))
    if stray:
        raise StepFailed("demo", f"wrote outside --output: {', '.join(stray)}")
    if not out.is_dir() or not any(out.rglob("*")):
        raise StepFailed("demo", "wrote nothing under --output")
    return f"{' '.join(plan.demo_args)} wrote {len(_files(out))} files under --output"


# ---------------------------------------------------------------------- step 5


def run_tests(plan: Plan, python: Path, work: Path, timeout: int) -> str:
    uv = shutil.which("uv")
    proc = _run([uv, "pip", "install", "--quiet", "--python", str(python), "--constraints", str(work / "constraints.txt"), *TEST_RUNNERS], cwd=work, timeout=timeout)
    if proc.returncode != 0:
        raise StepFailed("tests", f"could not install the test runners:\n{_tail(proc)}")
    try:
        proc = _run(pytest_argv(python, work, plan.name), cwd=work, timeout=timeout)
    except subprocess.TimeoutExpired as error:
        raise StepFailed("tests", f"timed out after {timeout} s") from error
    summary = (proc.stdout.strip().splitlines() or [""])[-1]
    if proc.returncode == 5:
        raise StepFailed("tests", "no test ran once the left-out markers and files were removed")
    if proc.returncode != 0:
        raise StepFailed("tests", f"pytest exit {proc.returncode}:\n{_tail(proc, 40)}")
    return summary


# ----------------------------------------------------------------------- driver


def check(name: str, *, skills_dir: Path, repo: Path = REPO, work_dir: Path | None = None, keep: bool = False, timeout: int = DEFAULT_TIMEOUT, emit=print) -> bool:
    """Run the five steps; print one line each; return True when all pass."""
    emit(f"standalone check of {name}")
    work: Path | None = None
    try:
        plan = validate(name, skills_dir)
        note = f"; not installed: {', '.join(plan.skipped)}" if plan.skipped else ""
        emit(f"PASS validate: entry {plan.entry.name}, demo {' '.join(plan.demo_args)}, declared packages: {', '.join(plan.packages) or 'none'}{note}")
        problems = scan_sources(plan, skills_dir, repo)
        if problems:
            raise StepFailed("sources", "the skill reaches outside its folder:\n" + "\n".join(f"  {p}" for p in problems))
        emit("PASS sources: no import from another skill and no path into the checkout")
        work = make_work_dir(work_dir, repo)
        emit(f"  work directory: {work} ({'kept' if keep else 'removed afterwards'})")
        python = build_environment(plan, work, Path(repo), timeout)
        emit("PASS environment: clawbio from this checkout and the declared packages only")
        emit(f"PASS demo: {run_demo(plan, python, work, timeout)}")
        emit(f"PASS tests: {run_tests(plan, python, work, timeout)}")
    except StepFailed as failure:
        emit(f"FAIL {failure.step}: {failure.detail}")
        emit(f"RESULT FAIL at {failure.step}: {failure.detail.splitlines()[0] if failure.detail else ''}")
        return False
    except subprocess.TimeoutExpired as error:
        emit(f"RESULT FAIL at environment: timed out: {error}")
        return False
    finally:
        if work is not None and not keep:
            shutil.rmtree(work, ignore_errors=True)
    emit("RESULT PASS")
    return True


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("skill", help="skill folder name")
    parser.add_argument("--skills-dir", type=Path, default=REPO / "skills", help="folder holding the skill (default: skills/)")
    parser.add_argument("--work-dir", type=Path, default=None, help="parent of the temporary directory (default: the system temporary folder); must be outside the repository")
    parser.add_argument("--keep", action="store_true", help="keep the temporary directory")
    parser.add_argument("--timeout", type=int, default=DEFAULT_TIMEOUT, help=f"seconds per command (default {DEFAULT_TIMEOUT})")
    args = parser.parse_args(argv)
    ok = check(args.skill, skills_dir=args.skills_dir, work_dir=args.work_dir, keep=args.keep, timeout=args.timeout)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
