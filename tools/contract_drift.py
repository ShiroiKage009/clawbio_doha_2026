#!/usr/bin/env python3
"""Contract drift check of the monogenic project (PLAN.md 5.1 "Own schemas", step 0.6).

A skill carries its own copy of every schema it reads or writes, and a copy of
``contracts/contract_io.py`` when one of those contracts has rules a schema cannot say
(``contracts/README.md``, "How a skill uses the contracts"). This module checks that
the copies are what ``contracts/`` froze:

(a) every schema ``contracts/index.json`` says the skill reads or writes is in its
    ``schemas/`` folder, identical by sha256 to ``contracts/schemas/``, or differing only
    in text the ``schema_fingerprint`` leaves out (a patch: it passes with a warning to
    copy the current file, as ``contracts/README.md`` promises); the folder holds no
    schema of another contract;
(b) when a carried contract has rules, the skill carries a copy of the module under a
    module name of its own, next to its ``schemas/`` folder; for every carried contract
    and for the shared rules, the copy's rule fingerprint, computed by the canonical
    module (``rule_fingerprint(contract, module_path=copy)``), matches index.json;
(c) the copy defines nothing outside the canonical RULES, SHARED_RULES and TOOLING;
    defines or binds no rule inside an ``if``, ``try`` or other block; binds no rule
    through an import, an unpacking assignment or ``:=``; binds no top-level name twice;
    has no other top-level statement than its docstring, imports, definitions and the
    ``__main__`` block; rebinds no rule at run time (``global``, ``globals()``,
    ``sys.modules``); imports only the standard library, ``jsonschema`` and ``yaml``;
    and keeps ``SCHEMA_DIR`` and ``load_schema`` as the canonical module has them.

What (c) adds to the canonical tooling. ``unlisted_definitions`` sees only top-level
functions, classes and plain assignments, so the rest of (c) is checked here, from the
copy's syntax tree. ``SCHEMA_DIR`` and ``load_schema`` are TOOLING, which no fingerprint
covers, yet they choose the schema every rule validates against; the check compares
their source text with the canonical module's (read with its ``_definition_sources``).

The skills checked: every folder under ``skills/`` that has a ``schemas/`` folder or a
copy of the module, or that index.json names in ``written_by`` or ``read_by``. Nothing
under ``contracts/`` is changed or needed beyond reading it.

Usage::

    uv run python scripts/contract_drift.py [--skills-dir DIR] [SKILL ...]
"""

from __future__ import annotations

import argparse
import ast
import importlib.util
import json
import re
import sys
from collections import Counter
from pathlib import Path
from types import ModuleType

REPO = Path(__file__).resolve().parents[1]
CONTRACTS = REPO / "contracts"
SKILLS_DIR = REPO / "skills"

_LIST_NAMES = {"RULES", "SHARED_RULES", "TOOLING"}
_SUPPORT = re.compile(r"^_.+_support$")
_ALLOWED_IMPORTS = {"jsonschema", "yaml", "__future__"}
# TOOLING that decides which schema a rule validates against.
_SCHEMA_LOOKUP = ("SCHEMA_DIR", "load_schema")
_MUTATORS = {"update", "setdefault", "pop", "popitem", "clear", "__setitem__", "__delitem__"}


def load_canonical(contracts_dir: Path = CONTRACTS) -> ModuleType:
    """The canonical ``contract_io`` module, loaded by path (``contracts/`` is no package)."""
    spec = importlib.util.spec_from_file_location("canonical_contract_io_for_drift", Path(contracts_dir) / "contract_io.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def load_index(contracts_dir: Path = CONTRACTS) -> dict:
    return json.loads((Path(contracts_dir) / "index.json").read_text(encoding="utf-8"))


def _entries(index: dict) -> dict[str, dict]:
    return {entry["name"]: entry for entry in index["contracts"]}


def contracts_of_skill(skill: str, index: dict) -> list[str]:
    """The contracts index.json says ``skill`` reads or writes, sorted."""
    return sorted(e["name"] for e in index["contracts"] if skill in e.get("written_by", []) or skill in e.get("read_by", []))


def _named_skills(index: dict) -> set[str]:
    return {name for e in index["contracts"] for name in (*e.get("written_by", []), *e.get("read_by", []))}


def _is_module_copy(path: Path) -> bool:
    if "contract_io" in path.stem:
        return True
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError):
        return False
    if "SHARED_RULES" not in text:
        return False
    try:
        tree = ast.parse(text)
    except SyntaxError:
        return False
    assigned = {t.id for node in tree.body if isinstance(node, ast.Assign) for t in node.targets if isinstance(t, ast.Name)}
    return {"RULES", "SHARED_RULES"} <= assigned


def find_module_copies(skill_dir: Path) -> list[Path]:
    """Copies of contract_io.py in a skill folder: a Python file named ``*contract_io*`` or
    one that assigns ``RULES`` and ``SHARED_RULES`` at its top level. Files under ``tests/``
    are fixtures, not the skill's copy."""
    skill_dir = Path(skill_dir)
    found = []
    for path in sorted(skill_dir.rglob("*.py")):
        parts = path.relative_to(skill_dir).parts
        if "tests" in parts or "__pycache__" in parts or any(p.startswith(".") for p in parts):
            continue
        if _is_module_copy(path):
            found.append(path)
    return found


def skills_in_scope(skills_dir: Path, index: dict) -> list[str]:
    """Sorted names of the skill folders the drift check covers."""
    skills_dir = Path(skills_dir)
    if not skills_dir.is_dir():
        return []
    named = _named_skills(index)
    scope = []
    for folder in sorted(skills_dir.iterdir()):
        if not folder.is_dir() or folder.name.startswith((".", "_")):
            continue
        if folder.name in named or (folder / "schemas").is_dir() or find_module_copies(folder):
            scope.append(folder.name)
    return scope


# ------------------------------------------------------------------- (a) schemas


def schema_problems(skill_dir: Path, index: dict, cio: ModuleType, contracts_dir: Path = CONTRACTS) -> tuple[list[str], list[str], list[str]]:
    """Problems with the schema copies, the contracts the skill carries, and warnings.

    A copy identical by sha256 passes. A copy whose sha256 differs but whose
    ``schema_fingerprint`` equals the canonical schema's passes with a warning: only text
    that says nothing about validity differs, which is a patch, and the README promises a
    patch does not fail the drift test. Any other difference fails."""
    skill = Path(skill_dir).name
    entries = _entries(index)
    expected = contracts_of_skill(skill, index)
    folder = Path(skill_dir) / "schemas"
    present = {p.name[: -len(".schema.json")]: p for p in sorted(folder.glob("*.schema.json"))} if folder.is_dir() else {}
    problems, warnings = [], []
    for name in expected:
        canonical = Path(contracts_dir) / entries[name]["schema"]
        copy = present.get(name)
        if copy is None:
            problems.append(f"schemas/{canonical.name} is missing; index.json says {skill} reads or writes {name}")
            continue
        have, want = cio.sha256_of(copy), cio.sha256_of(canonical)
        if have == want:
            continue
        try:
            same_meaning = cio.schema_fingerprint(json.loads(copy.read_text(encoding="utf-8"))) == cio.schema_fingerprint(cio.load_schema(name, canonical.parent))
        except (ValueError, KeyError, TypeError, AttributeError):
            same_meaning = False
        if same_meaning:
            warnings.append(f"schemas/{copy.name} differs from contracts/{entries[name]['schema']} only in text that says nothing about validity (same schema_fingerprint, a patch); copy the current file")
        else:
            problems.append(f"schemas/{copy.name} differs from contracts/{entries[name]['schema']} by sha256 ({have[:12]}, not {want[:12]}) and by schema_fingerprint, so it accepts other files than the contract")
    for name in sorted(set(present) - set(expected)):
        if name in entries:
            problems.append(f"schemas/{present[name].name} is the schema of {name}, which index.json does not say {skill} reads or writes")
    carried = sorted(set(expected) | (set(present) & set(entries)))
    return problems, carried, warnings


# ----------------------------------------------------- (b) copies and fingerprints


def fingerprint_problems(skill_dir: Path, copies: list[Path], carried: list[str], index: dict, cio: ModuleType) -> list[str]:
    skill_dir = Path(skill_dir)
    entries = _entries(index)
    with_rules = [name for name in carried if entries[name]["rules"]]
    problems = []
    if with_rules and not copies:
        problems.append(f"carries {', '.join(with_rules)}, which have rules of their own, but no copy of contract_io.py (README, 'How a skill uses the contracts')")
    for copy in copies:
        rel = copy.relative_to(skill_dir).as_posix()
        if copy.name == "contract_io.py":
            problems.append(f"{rel}: carry the copy under a module name of its own, such as {skill_dir.name.replace('-', '_')}_contract_io.py (bare module names are shared across skills)")
        if not (copy.parent / "schemas").is_dir():
            problems.append(f"{rel}: the copy must sit next to the skill's schemas/ folder")
        checks = [(None, index["shared_rules_sha256"])] + [(name, entries[name]["rules_sha256"]) for name in carried]
        for contract, pinned in checks:
            label = "the shared rules" if contract is None else f"the rules of {contract}"
            try:
                actual = cio.rule_fingerprint(contract, module_path=copy)
            except cio.ContractError as error:
                problems.append(f"{rel}: {label}: {error}")
                continue
            except SyntaxError as error:
                problems.append(f"{rel}: cannot be parsed: {error}")
                break
            if actual != pinned:
                key = "shared_rules_sha256" if contract is None else "rules_sha256"
                problems.append(f"{rel}: {label} differ from contracts/contract_io.py ({key} {actual[:12]}, index.json {pinned[:12]})")
    return problems


# ------------------------------------------------------------------ (c) structure


def _import_bindings(node: ast.Import | ast.ImportFrom) -> list[str]:
    names = []
    for alias in node.names:
        if alias.name == "*":
            names.append("*")
        elif isinstance(node, ast.Import):
            names.append(alias.asname or alias.name.split(".")[0])
        else:
            names.append(alias.asname or alias.name)
    return names


def _bindings(nodes: list[ast.AST]) -> list[tuple[str, int]]:
    """Every name the statements bind, at any depth, with its line."""
    found = []
    for root in nodes:
        for node in ast.walk(root):
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                found.append((node.name, node.lineno))
            elif isinstance(node, ast.Name) and isinstance(node.ctx, (ast.Store, ast.Del)):
                found.append((node.id, node.lineno))
            elif isinstance(node, (ast.Import, ast.ImportFrom)):
                found.extend((name, node.lineno) for name in _import_bindings(node))
            elif isinstance(node, ast.ExceptHandler) and node.name:
                found.append((node.name, node.lineno))
    return found


def _is_main_block(node: ast.AST) -> bool:
    return isinstance(node, ast.If) and ast.unparse(node.test) in ("__name__ == '__main__'", "'__main__' == __name__")


def _module_level_expressions(tree: ast.Module):
    """Nodes evaluated in the module's own scope: everything outside function bodies,
    lambdas and class bodies (whose names are not module globals)."""
    stack = list(tree.body)
    while stack:
        node = stack.pop()
        yield node
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            stack.extend(node.decorator_list)
            stack.extend(d for d in (*node.args.defaults, *node.args.kw_defaults) if d is not None)
            continue
        if isinstance(node, ast.Lambda):
            stack.extend(node.args.defaults)
            continue
        if isinstance(node, ast.ClassDef):
            stack.extend(node.decorator_list)
            stack.extend(node.bases)
            continue
        stack.extend(ast.iter_child_nodes(node))


def _is_globals_call(node: ast.AST) -> bool:
    return isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in ("globals", "vars") and not node.args


def copy_structure_problems(module_path: Path, cio: ModuleType) -> list[str]:
    """Why a copy of contract_io.py could run a rule that no fingerprint pins (part c)."""
    module_path = Path(module_path)
    label = module_path.name
    try:
        text = module_path.read_text(encoding="utf-8")
        tree = ast.parse(text)
    except (OSError, UnicodeDecodeError, SyntaxError) as error:
        return [f"{label}: cannot be parsed: {error}"]
    rules = {name for names in cio.RULES.values() for name in names} | set(cio.SHARED_RULES)
    guarded = rules | _LIST_NAMES

    def is_guarded(name: str) -> bool:
        return name in guarded or bool(_SUPPORT.match(name)) or name == "*"

    problems = []
    unlisted = cio.unlisted_definitions(module_path)
    if unlisted:
        problems.append(f"{label}: defines names outside RULES, SHARED_RULES and TOOLING: {', '.join(unlisted)}")

    bound: Counter[str] = Counter()
    for position, node in enumerate(tree.body):
        if position == 0 and isinstance(node, ast.Expr) and isinstance(node.value, ast.Constant) and isinstance(node.value.value, str):
            continue
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            bound[node.name] += 1
            continue
        if isinstance(node, ast.ImportFrom) and node.module == "__future__":
            continue
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            for name in _import_bindings(node):
                bound[name] += 1
                if is_guarded(name):
                    problems.append(f"{label}, line {node.lineno}: binds {name} through an import; a rule must be defined in the module, where its fingerprint sees it")
            continue
        if isinstance(node, (ast.Assign, ast.AnnAssign)):
            targets = node.targets if isinstance(node, ast.Assign) else [node.target]
            for target in targets:
                if isinstance(target, ast.Name):
                    bound[target.id] += 1
                    continue
                inside = sorted({n.id for n in ast.walk(target) if isinstance(n, ast.Name)})
                hit = [name for name in inside if is_guarded(name)]
                extra = f"; it binds the rule(s) {', '.join(hit)}" if hit else ""
                problems.append(f"{label}, line {node.lineno}: a top-level assignment to {ast.unparse(target)} is not a plain name, so no fingerprint sees what it binds or changes{extra}")
            continue
        if _is_main_block(node):
            for name, line in _bindings(node.body):
                if is_guarded(name):
                    problems.append(f"{label}, line {line}: binds the rule {name} inside the __main__ block")
            continue
        kind = type(node).__name__
        inner = sorted({name for name, _ in _bindings([node]) if is_guarded(name)})
        if inner:
            problems.append(f"{label}, line {node.lineno}: defines the rule(s) {', '.join(inner)} inside a top-level {kind} block")
        else:
            problems.append(f"{label}, line {node.lineno}: a top-level {kind} statement; only the docstring, imports, definitions and the __main__ block may stand at the top level")

    for name, count in sorted(bound.items()):
        if count > 1:
            what = "the rule" if is_guarded(name) else "the name"
            problems.append(f"{label}: {what} {name} is bound {count} times at the top level; it must be bound once, so that what the fingerprint reads is what runs and nothing is rebound after its definition")

    for node in _module_level_expressions(tree):
        if isinstance(node, ast.NamedExpr):
            problems.append(f"{label}, line {node.lineno}: ':=' binds {ast.unparse(node.target)} in the module scope, unseen by any fingerprint")

    for node in ast.walk(tree):
        if isinstance(node, ast.Global):
            hit = [name for name in node.names if is_guarded(name)]
            if hit:
                problems.append(f"{label}, line {node.lineno}: 'global {', '.join(hit)}' lets a function rebind a rule at run time")
        elif isinstance(node, ast.Subscript) and isinstance(node.ctx, (ast.Store, ast.Del)) and _is_globals_call(node.value):
            problems.append(f"{label}, line {node.lineno}: writes to {ast.unparse(node.value)}, which can rebind a rule at run time")
        elif isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) and node.func.attr in _MUTATORS and _is_globals_call(node.func.value):
            problems.append(f"{label}, line {node.lineno}: {ast.unparse(node.func)}() can rebind a rule at run time")
        elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in ("setattr", "delattr") and node.args and "sys.modules" in ast.unparse(node.args[0]):
            problems.append(f"{label}, line {node.lineno}: {node.func.id} on sys.modules can rebind a rule at run time")
        elif isinstance(node, ast.Attribute) and isinstance(node.ctx, (ast.Store, ast.Del)) and ast.unparse(node.value).startswith("sys.modules"):
            problems.append(f"{label}, line {node.lineno}: assigns through sys.modules, which can rebind a rule at run time")
        if isinstance(node, ast.ImportFrom) and node.level:
            problems.append(f"{label}, line {node.lineno}: a relative import; the module imports only the standard library, jsonschema and yaml")
        elif isinstance(node, (ast.Import, ast.ImportFrom)):
            modules = [alias.name for alias in node.names] if isinstance(node, ast.Import) else [node.module or ""]
            for module in modules:
                root = module.split(".")[0]
                if root not in sys.stdlib_module_names and root not in _ALLOWED_IMPORTS:
                    problems.append(f"{label}, line {node.lineno}: imports {module}; the module imports only the standard library, jsonschema and yaml (README: nothing from ClawBio or a skill)")

    canonical = cio._definition_sources()
    try:
        own = cio._definition_sources(module_path)
    except SyntaxError:
        own = {}
    for name in _SCHEMA_LOOKUP:
        if own.get(name) != canonical.get(name):
            problems.append(f"{label}: {name} differs from contracts/contract_io.py; it chooses the schema every rule validates against and must be kept as it is")
    return problems


# ----------------------------------------------------------------------- per skill


def skill_report(skill_dir: Path, *, index: dict | None = None, cio: ModuleType | None = None, contracts_dir: Path = CONTRACTS) -> tuple[list[str], list[str]]:
    """Drift problems and warnings of one skill folder, each prefixed with the skill's name.
    Problems fail the check; warnings (a schema copy one patch behind) do not."""
    skill_dir = Path(skill_dir)
    index = load_index(contracts_dir) if index is None else index
    cio = load_canonical(contracts_dir) if cio is None else cio
    problems, carried, warnings = schema_problems(skill_dir, index, cio, contracts_dir)
    copies = find_module_copies(skill_dir)
    problems += fingerprint_problems(skill_dir, copies, carried, index, cio)
    for copy in copies:
        rel = copy.relative_to(skill_dir).parent.as_posix()
        prefix = "" if rel == "." else f"{rel}/"
        problems += [prefix + p for p in copy_structure_problems(copy, cio)]
    return [f"{skill_dir.name}: {p}" for p in problems], [f"{skill_dir.name}: {w}" for w in warnings]


def skill_problems(skill_dir: Path, *, index: dict | None = None, cio: ModuleType | None = None, contracts_dir: Path = CONTRACTS) -> list[str]:
    """Every drift problem of one skill folder, each prefixed with the skill's name."""
    return skill_report(skill_dir, index=index, cio=cio, contracts_dir=contracts_dir)[0]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("skills", nargs="*", help="skill folder names (default: every skill in scope)")
    parser.add_argument("--skills-dir", type=Path, default=SKILLS_DIR, help="folder holding the skills (default: skills/)")
    args = parser.parse_args(argv)
    index = load_index()
    cio = load_canonical()
    names = args.skills or skills_in_scope(args.skills_dir, index)
    failed = 0
    for name in names:
        problems, warnings = skill_report(args.skills_dir / name, index=index, cio=cio)
        print(f"{'FAIL' if problems else 'PASS'} {name}")
        for problem in problems:
            print(f"  {problem}")
        for warning in warnings:
            print(f"  WARN {warning}")
        failed += bool(problems)
    print(f"{len(names)} skills checked, {failed} with drift")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
