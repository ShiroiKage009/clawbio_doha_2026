"""Contract drift test of step 0.6 (PLAN.md 5.1 "Own schemas", 11.1, 11.3 gate 1 item 6).

For every skill folder that carries a ``schemas/`` folder or a copy of
``contracts/contract_io.py``, or that ``contracts/index.json`` names in ``written_by`` or
``read_by``:

(a) the skill carries a copy of every schema index.json says it reads or writes, each
    identical by sha256 to ``contracts/schemas/`` or differing only in text the
    ``schema_fingerprint`` leaves out (a patch, which passes with a warning), and no schema
    of another contract;
(b) if a carried contract has rules, the skill carries a copy of ``contract_io.py`` under a
    module name of its own, next to its ``schemas/`` folder, whose rule fingerprints for
    every carried contract and for the shared rules match index.json. They are computed by
    the canonical module, ``rule_fingerprint(contract, module_path=copy)``, never by the copy;
(c) the copy defines nothing outside RULES, SHARED_RULES and TOOLING, defines no rule inside
    an ``if`` or ``try`` block, binds no rule through an import or an unpacking assignment,
    and does not rebind a rule after its definition (``contracts/README.md``, "Rules and
    fingerprints").

The checks live in ``scripts/contract_drift.py``. The first test runs them on the skills
present; the others prove each failure mode on synthetic skill folders.
"""

from __future__ import annotations

import ast
import copy
import importlib.util
import json
import shutil
import sys
import warnings as _warnings
from pathlib import Path

import pytest

pytest.importorskip("jsonschema")

REPO = Path(__file__).resolve().parents[1]
CONTRACTS = REPO / "contracts"
SKILLS = REPO / "skills"


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


drift = _load("contract_drift_tool", REPO / "scripts" / "contract_drift.py")
cio = drift.load_canonical()
INDEX = drift.load_index()
ENTRIES = {entry["name"]: entry for entry in INDEX["contracts"]}
CANONICAL_TEXT = (CONTRACTS / "contract_io.py").read_text(encoding="utf-8")

_PRESENT = drift.skills_in_scope(SKILLS, INDEX)


@pytest.mark.parametrize(
    "skill",
    _PRESENT or [pytest.param(None, marks=pytest.mark.skip(reason="0 skills checked: no skill folder under skills/ carries contracts or is named in contracts/index.json yet"))],
)
def test_the_skills_present_carry_the_contracts_as_frozen(skill):
    problems, warnings = drift.skill_report(SKILLS / skill)
    for warning in warnings:
        _warnings.warn(warning, UserWarning, stacklevel=1)
    assert problems == []


def test_the_canonical_module_passes_its_own_structure_check():
    """The check must accept an exact copy, or every skill would fail it."""
    assert drift.copy_structure_problems(CONTRACTS / "contract_io.py", cio) == []


# --------------------------------------------------------------- synthetic skills

SKILL = "monogenic-evidence-integrator"
COPY_NAME = "integrator_contract_io.py"


def _own_contracts(skill: str, index: dict = INDEX) -> list[str]:
    return sorted(e["name"] for e in index["contracts"] if skill in e["written_by"] or skill in e["read_by"])


def _make_skill(skills_dir: Path, skill: str = SKILL, *, module: str | None = COPY_NAME, text: str = CANONICAL_TEXT, contracts: list[str] | None = None) -> Path:
    folder = skills_dir / skill
    (folder / "schemas").mkdir(parents=True)
    (folder / "SKILL.md").write_text(f"---\nname: {skill}\n---\n", encoding="utf-8")
    for name in _own_contracts(skill) if contracts is None else contracts:
        source = CONTRACTS / "schemas" / f"{name}.schema.json"
        (folder / "schemas" / source.name).write_bytes(source.read_bytes())
    if module:
        (folder / module).write_text(text, encoding="utf-8")
    return folder


def _problems(folder: Path, index: dict = INDEX) -> list[str]:
    return drift.skill_problems(folder, index=index)


def _with_copy(tmp_path: Path, text: str) -> list[str]:
    assert text != CANONICAL_TEXT
    return _problems(_make_skill(tmp_path / "skills", text=text))


def _after(function: str, addition: str, text: str = CANONICAL_TEXT) -> str:
    """The text with ``addition`` placed right after the definition of ``function``."""
    def names(node):
        if isinstance(node, ast.Assign):
            return [t.id for t in node.targets if isinstance(t, ast.Name)]
        return [getattr(node, "name", None)]

    node = next(n for n in ast.parse(text).body if function in names(n))
    lines = text.split("\n")
    return "\n".join(lines[: node.end_lineno] + ["", addition, ""] + lines[node.end_lineno :])


def test_a_skill_that_carries_its_contracts_as_frozen_passes(tmp_path):
    folder = _make_skill(tmp_path / "skills")
    assert _problems(folder) == []
    assert drift.skills_in_scope(tmp_path / "skills", INDEX) == [SKILL]


def test_the_scope_takes_a_schemas_folder_a_module_copy_or_a_name_in_the_index(tmp_path):
    skills = tmp_path / "skills"
    (skills / "unrelated-skill").mkdir(parents=True)
    (skills / "with-schemas" / "schemas").mkdir(parents=True)
    (skills / "with-copy").mkdir(parents=True)
    (skills / "with-copy" / "x_contract_io.py").write_text(CANONICAL_TEXT, encoding="utf-8")
    (skills / "with-renamed-copy").mkdir(parents=True)
    (skills / "with-renamed-copy" / "readers.py").write_text(CANONICAL_TEXT, encoding="utf-8")
    (skills / "hpo-extractor").mkdir(parents=True)
    assert drift.skills_in_scope(skills, INDEX) == ["hpo-extractor", "with-copy", "with-renamed-copy", "with-schemas"]


def test_with_no_skill_the_scope_is_empty(tmp_path):
    (tmp_path / "skills").mkdir()
    assert drift.skills_in_scope(tmp_path / "skills", INDEX) == []


# (a) schemas


def test_a_missing_schema_copy_is_refused(tmp_path):
    folder = _make_skill(tmp_path / "skills")
    (folder / "schemas" / "candidates.schema.json").unlink()
    problems = _problems(folder)
    assert len(problems) == 1 and "candidates" in problems[0] and "missing" in problems[0], problems


def test_a_schema_copy_that_differs_only_in_a_description_passes_with_a_warning(tmp_path):
    """contracts/README.md, "What a patch is": a change that alters neither what is valid nor
    what a field means is a patch, keeps the schema_fingerprint, and does not fail the drift
    test. The copy passes, with a warning that names the file and says to copy the current one."""
    folder = _make_skill(tmp_path / "skills")
    path = folder / "schemas" / "base-scores.schema.json"
    schema = json.loads(path.read_text(encoding="utf-8"))
    schema["properties"]["rank"]["description"] = "Exomiser's rank of the gene and mode (reworded)."
    path.write_text(json.dumps(schema, indent=2), encoding="utf-8")
    assert drift.load_canonical().sha256_of(path) != ENTRIES["base-scores"]["schema_sha256"]
    problems, warnings = drift.skill_report(folder, index=INDEX)
    assert problems == []
    assert len(warnings) == 1 and "schemas/base-scores.schema.json" in warnings[0] and "copy the current file" in warnings[0], warnings
    assert warnings[0].startswith(SKILL)


def test_a_schema_copy_that_differs_in_a_constraint_fails(tmp_path):
    folder = _make_skill(tmp_path / "skills")
    path = folder / "schemas" / "base-scores.schema.json"
    schema = json.loads(path.read_text(encoding="utf-8"))
    assert schema["properties"]["rank"]["minimum"] == 1
    schema["properties"]["rank"]["minimum"] = 0
    path.write_text(json.dumps(schema, indent=2), encoding="utf-8")
    problems, warnings = drift.skill_report(folder, index=INDEX)
    assert len(problems) == 1 and "base-scores" in problems[0] and "sha256" in problems[0], problems
    assert warnings == []


def test_a_byte_identical_copy_gives_no_warning(tmp_path):
    assert drift.skill_report(_make_skill(tmp_path / "skills"), index=INDEX) == ([], [])


def test_the_command_prints_the_warning_and_passes(tmp_path, capsys):
    folder = _make_skill(tmp_path / "skills")
    path = folder / "schemas" / "candidates.schema.json"
    schema = json.loads(path.read_text(encoding="utf-8"))
    schema["title"] = str(schema.get("title", "")) + " (reworded)"
    path.write_text(json.dumps(schema, indent=2), encoding="utf-8")
    assert drift.main(["--skills-dir", str(folder.parent)]) == 0
    out = capsys.readouterr().out
    assert "WARN" in out and "candidates.schema.json" in out


def test_a_schema_copy_that_accepts_more_is_refused(tmp_path):
    folder = _make_skill(tmp_path / "skills")
    path = folder / "schemas" / "evidence-row.schema.json"
    schema = json.loads(path.read_text(encoding="utf-8"))
    schema.pop("additionalProperties", None)
    schema["additionalProperties"] = True
    path.write_text(json.dumps(schema, indent=2), encoding="utf-8")
    problems = _problems(folder)
    assert len(problems) == 1 and "evidence-row" in problems[0], problems
    assert "accepts other files" in problems[0], "says the copy accepts other files, not only other text"


def test_a_schema_of_a_contract_the_skill_does_not_carry_is_refused(tmp_path):
    folder = _make_skill(tmp_path / "skills")
    extra = CONTRACTS / "schemas" / "atlas-slice.schema.json"
    (folder / "schemas" / extra.name).write_bytes(extra.read_bytes())
    problems = _problems(folder)
    assert len(problems) == 1 and "atlas-slice" in problems[0] and "does not say" in problems[0], problems


def test_an_unrelated_schema_in_the_folder_is_left_alone(tmp_path):
    folder = _make_skill(tmp_path / "skills")
    (folder / "schemas" / "my-own-output.schema.json").write_text("{}", encoding="utf-8")
    assert _problems(folder) == []


# (b) the module copy and its fingerprints


def test_a_skill_whose_contracts_have_rules_must_carry_a_copy(tmp_path):
    folder = _make_skill(tmp_path / "skills", module=None)
    problems = _problems(folder)
    assert len(problems) == 1 and "no copy of contract_io.py" in problems[0], problems
    for name in ("base-scores", "candidates", "evidence-row", "must-review"):
        assert name in problems[0]


def test_a_skill_whose_contracts_have_no_rules_needs_no_copy(tmp_path):
    index = copy.deepcopy(INDEX)
    for entry in index["contracts"]:
        if entry["name"] in ("phenopacket", "truth"):
            entry["written_by"].append("rule-free-skill")
    folder = _make_skill(tmp_path / "skills", "rule-free-skill", module=None, contracts=["phenopacket", "truth"])
    assert _problems(folder, index) == []


def test_a_copy_named_contract_io_is_refused(tmp_path):
    folder = _make_skill(tmp_path / "skills", module="contract_io.py")
    problems = _problems(folder)
    assert len(problems) == 1 and "module name of its own" in problems[0], problems


def test_a_copy_away_from_its_schemas_folder_is_refused(tmp_path):
    folder = _make_skill(tmp_path / "skills", module=None)
    (folder / "lib").mkdir()
    (folder / "lib" / COPY_NAME).write_text(CANONICAL_TEXT, encoding="utf-8")
    problems = _problems(folder)
    assert len(problems) == 1 and "next to" in problems[0], problems


def test_a_changed_rule_of_a_carried_contract_is_refused(tmp_path):
    text = CANONICAL_TEXT.replace("def _check_base_scores(row: dict) -> list[str]:\n", "def _check_base_scores(row: dict) -> list[str]:\n    return []\n", 1)
    problems = _with_copy(tmp_path, text)
    assert len(problems) == 1 and "base-scores" in problems[0] and "rules_sha256" in problems[0], problems


def test_a_changed_rule_of_a_contract_the_skill_does_not_carry_passes(tmp_path):
    """README: a copy may differ in the rules of a contract its skill does not carry."""
    text = CANONICAL_TEXT.replace("def _check_qc(doc: dict) -> list[str]:\n", "def _check_qc(doc: dict) -> list[str]:\n    return []\n", 1)
    assert _with_copy(tmp_path, text) == []


def test_a_changed_shared_rule_is_refused(tmp_path):
    text = CANONICAL_TEXT.replace("def case_key(case_id: str | None) -> str | None:\n", "def case_key(case_id: str | None) -> str | None:\n    pass\n", 1)
    problems = _with_copy(tmp_path, text)
    assert len(problems) == 1 and "shared" in problems[0], problems


def test_a_copy_that_lacks_a_rule_is_refused(tmp_path):
    text = CANONICAL_TEXT.replace("def _candidate_gene_ids(", "def _renamed_candidate_gene_ids(")
    problems = _with_copy(tmp_path, text)
    assert any("does not define _candidate_gene_ids" in p for p in problems), problems
    assert any("_renamed_candidate_gene_ids" in p and "outside" in p for p in problems), problems


def test_a_copy_that_lies_about_its_own_fingerprint_is_still_caught(tmp_path):
    """The copy's own tooling is never asked: a ``rule_fingerprint`` that returns the pinned
    value does not hide a changed rule."""
    pin = ENTRIES["base-scores"]["rules_sha256"]
    text = CANONICAL_TEXT.replace("def _check_base_scores(row: dict) -> list[str]:\n", "def _check_base_scores(row: dict) -> list[str]:\n    return []\n", 1)
    text = text.replace('    names = SHARED_RULES if contract is None else RULES.get(contract, ())\n', f'    if contract == "base-scores":\n        return {pin!r}\n    names = SHARED_RULES if contract is None else RULES.get(contract, ())\n', 1)
    problems = _with_copy(tmp_path, text)
    assert any("base-scores" in p and "rules_sha256" in p for p in problems), problems


def test_a_copy_whose_schema_lookup_differs_is_refused(tmp_path):
    """``load_schema`` and ``SCHEMA_DIR`` are TOOLING, so no fingerprint covers them, yet they
    choose the schema every rule validates against. A copy must keep them as they are."""
    text = CANONICAL_TEXT.replace('    path = Path(schema_dir or SCHEMA_DIR) / f"{name}.schema.json"\n', '    path = Path(SCHEMA_DIR) / f"{name}.schema.json"\n', 1)
    problems = _with_copy(tmp_path, text)
    assert len(problems) == 1 and "load_schema" in problems[0], problems


def test_a_change_to_an_upstream_parser_passes(tmp_path):
    """README: the parsers of upstream formats are TOOLING; skill 3 owns them."""
    text = CANONICAL_TEXT.replace("def genmod_rank_score(value: str | None, family_id: str) -> float | None:\n", "def genmod_rank_score(value: str | None, family_id: str) -> float | None:\n    # corrected by the skill\n", 1)
    assert _with_copy(tmp_path, text) == []


# (c) structure


def test_a_name_outside_the_three_lists_is_refused(tmp_path):
    problems = _with_copy(tmp_path, CANONICAL_TEXT.replace("\n\nif __name__ == \"__main__\":", "\n\ndef _blood_expression_support(row, cited, context):\n    return []\n\n\nif __name__ == \"__main__\":", 1))
    assert any("_blood_expression_support" in p and "outside" in p for p in problems), problems


def test_a_rule_defined_inside_an_if_block_is_refused(tmp_path):
    text = _after("_check_base_scores", "if True:\n    def _check_base_scores(row):\n        return []")
    problems = _with_copy(tmp_path, text)
    assert any("_check_base_scores" in p and "If" in p for p in problems), problems


def test_a_rule_defined_inside_a_try_block_is_refused(tmp_path):
    text = _after("_check_base_scores", "try:\n    import os\nexcept ImportError:\n    pass\nelse:\n    _check_base_scores = lambda row: []")
    problems = _with_copy(tmp_path, text)
    assert any("_check_base_scores" in p and "Try" in p for p in problems), problems


def test_a_rule_of_an_uncarried_contract_inside_a_block_is_refused_too(tmp_path):
    text = _after("_check_qc", "if True:\n    _QC_KINDS_PER_SAMPLE = ()")
    problems = _with_copy(tmp_path, text)
    assert any("_QC_KINDS_PER_SAMPLE" in p and "If" in p for p in problems), problems


def test_a_rule_bound_through_an_import_is_refused(tmp_path):
    text = CANONICAL_TEXT.replace("import jsonschema\n", "import jsonschema\nfrom json import loads as _check_must_review\n", 1)
    problems = _with_copy(tmp_path, text)
    assert any("_check_must_review" in p and "import" in p for p in problems), problems


def test_a_support_rule_bound_through_an_import_is_refused(tmp_path):
    """``check_file_sources`` finds a support rule by name among the module's globals, so an
    imported ``_x_support`` would run without any fingerprint."""
    text = CANONICAL_TEXT.replace("import jsonschema\n", "import jsonschema\nfrom json import loads as _gene_facts_support\n", 1)
    problems = _with_copy(tmp_path, text)
    assert any("_gene_facts_support" in p and "import" in p for p in problems), problems


def test_a_rule_bound_through_a_tuple_assignment_is_refused(tmp_path):
    text = _after("_check_base_scores", "_check_base_scores, _unused = (lambda row: []), None")
    problems = _with_copy(tmp_path, text)
    assert any("_check_base_scores" in p and "assignment" in p for p in problems), problems


def test_a_rule_rebound_after_its_definition_is_refused(tmp_path):
    text = _after("_check_must_review", "_check_must_review = _check_must_review")
    problems = _with_copy(tmp_path, text)
    assert any("_check_must_review" in p and "rebound" in p for p in problems), problems


def test_a_rule_of_an_uncarried_contract_rebound_is_refused_too(tmp_path):
    text = _after("_check_qc", "def _check_qc(doc):\n    return []")
    problems = _with_copy(tmp_path, text)
    assert any("_check_qc" in p and "rebound" in p for p in problems), problems


def test_a_rule_rebound_at_run_time_through_global_is_refused(tmp_path):
    text = CANONICAL_TEXT.replace(
        '    path = Path(schema_dir or SCHEMA_DIR) / f"{name}.schema.json"\n',
        '    global _check_base_scores\n    path = Path(schema_dir or SCHEMA_DIR) / f"{name}.schema.json"\n',
        1,
    )
    problems = _with_copy(tmp_path, text)
    assert any("_check_base_scores" in p and "global" in p for p in problems), problems


def test_a_rule_rebound_through_globals_is_refused(tmp_path):
    text = CANONICAL_TEXT.replace(
        "def case_key(case_id: str | None) -> str | None:\n",
        "def case_key(case_id: str | None) -> str | None:\n    globals()['_check_base_scores'] = None\n",
        1,
    )
    problems = _with_copy(tmp_path, text)
    assert any("globals()" in p for p in problems), problems


def test_a_top_level_call_or_augmented_assignment_is_refused(tmp_path):
    for number, addition in enumerate(("_ESCAPES.update({'x': 'y'})", "_ESCAPES |= {'x': 'y'}", "del _UNESCAPES")):
        problems = _with_copy(tmp_path / str(number), _after("_UNESCAPES", addition))
        assert any("top level" in p or "top-level" in p for p in problems), (addition, problems)


def test_a_walrus_at_the_top_level_is_refused(tmp_path):
    text = _after("_POS", "_EXTRA = [(_outliers_support := None)]")
    problems = _with_copy(tmp_path, text)
    assert any(":=" in p or "walrus" in p for p in problems), problems


def test_a_copy_that_imports_from_clawbio_or_a_skill_is_refused(tmp_path):
    text = CANONICAL_TEXT.replace("import jsonschema\n", "import jsonschema\nimport clawbio.common\n", 1)
    problems = _with_copy(tmp_path, text)
    assert any("clawbio" in p and "imports" in p for p in problems), problems


def test_each_problem_names_the_skill(tmp_path):
    folder = _make_skill(tmp_path / "skills", module=None)
    assert all(p.startswith(SKILL) for p in _problems(folder))


def test_the_command_reports_zero_skills_when_none_is_present(tmp_path, capsys):
    (tmp_path / "skills").mkdir()
    assert drift.main(["--skills-dir", str(tmp_path / "skills")]) == 0
    assert "0 skills" in capsys.readouterr().out


def test_the_command_fails_on_a_drifted_skill(tmp_path, capsys):
    folder = _make_skill(tmp_path / "skills", module=None)
    assert drift.main(["--skills-dir", str(folder.parent)]) == 1
    assert "FAIL" in capsys.readouterr().out


def test_a_copy_in_the_tests_folder_is_not_taken_for_the_skill_copy(tmp_path):
    folder = _make_skill(tmp_path / "skills")
    (folder / "tests").mkdir()
    (folder / "tests" / "broken_copy_contract_io.py").write_text("RULES = {}\nSHARED_RULES = ()\n", encoding="utf-8")
    assert _problems(folder) == []


def test_two_copies_are_each_checked(tmp_path):
    folder = _make_skill(tmp_path / "skills")
    shutil.copy(folder / COPY_NAME, folder / "second_contract_io.py")
    assert _problems(folder) == []
    (folder / "second_contract_io.py").write_text(CANONICAL_TEXT.replace("def _check_base_scores(row: dict) -> list[str]:\n", "def _check_base_scores(row: dict) -> list[str]:\n    return []\n", 1), encoding="utf-8")
    problems = _problems(folder)
    assert len(problems) == 1 and "second_contract_io.py" in problems[0], problems
