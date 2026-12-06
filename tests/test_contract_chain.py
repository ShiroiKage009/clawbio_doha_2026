"""Contract chain test of step 0.6 (PLAN.md 11.1, 11.3 gate 1 item 6, 11.6).

Each skill that ``contracts/index.json`` lists in ``written_by`` runs its demo; every
contract file in the demo output must validate against its contract with the canonical
validators of ``contracts/contract_io.py``. Where index.json says another skill reads that
file, the file is checked again against the schema copy that reader carries, so a writer
and a reader on different versions of a contract fail here before any workflow runs.

Demos run through the catalog's ``demo_command`` (``clawbio.common.demo_runner``), or
``clawbio.py run <name> --demo`` for a skill the catalog does not list. A pipeline
wrapper whose SKILL.md requires ``nextflow`` is skipped: its demo is the pipeline's own
test profile, which needs containers and the network (PLAN.md 5.2); set
``CLAWBIO_CHAIN_PIPELINES=1`` to run it anyway.

The logic is ``scripts/contract_chain.py``; the synthetic tests below prove it on
output folders built in ``tmp_path``.
"""

from __future__ import annotations

import importlib.util
import json
import os
import shutil
import sys
from pathlib import Path

import pytest

pytest.importorskip("jsonschema")

REPO = Path(__file__).resolve().parents[1]
CONTRACTS = REPO / "contracts"
EXAMPLES = CONTRACTS / "examples"
SKILLS = REPO / "skills"


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


chain = _load("contract_chain_tool", REPO / "scripts" / "contract_chain.py")
INDEX = chain.load_index()

_WRITERS = chain.writers_present(SKILLS, INDEX)


@pytest.mark.slow
@pytest.mark.parametrize(
    "skill",
    _WRITERS or [pytest.param(None, marks=pytest.mark.skip(reason="0 skills checked: no skill that contracts/index.json lists as a writer exists under skills/ yet"))],
)
def test_each_demo_output_validates_against_its_contracts_and_its_readers(skill, tmp_path):
    if chain.needs_pipeline(SKILLS / skill) and os.environ.get("CLAWBIO_CHAIN_PIPELINES") != "1":
        pytest.skip(f"{skill} requires nextflow; its demo is the pipeline's test profile (set CLAWBIO_CHAIN_PIPELINES=1 to run it)")
    out = tmp_path / "demo_output"
    run = chain.run_demo(skill, out)
    assert run["passed"], f"{skill} demo failed: {run['command']}\n{run['stderr_tail']}"
    assert chain.check_output(skill, out, skills_dir=SKILLS, index=INDEX) == []


# --------------------------------------------------------------- synthetic folders

WRITER = "exomiser-prioritizer"  # writes base-scores and candidates
READER = "monogenic-evidence-integrator"  # reads both


def _skill(skills: Path, name: str, contracts: list[str]) -> Path:
    folder = skills / name
    (folder / "schemas").mkdir(parents=True)
    (folder / "SKILL.md").write_text(f"---\nname: {name}\n---\n", encoding="utf-8")
    for contract in contracts:
        source = CONTRACTS / "schemas" / f"{contract}.schema.json"
        (folder / "schemas" / source.name).write_bytes(source.read_bytes())
    return folder


def _output(tmp_path: Path, files: dict[str, str] | None = None) -> Path:
    out = tmp_path / "out"
    out.mkdir()
    for target, example in (files or {"base_scores.tsv": "base_scores.tsv", "candidates.tsv": "candidates.tsv"}).items():
        (out / target).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(EXAMPLES / example, out / target)
    return out


@pytest.fixture
def skills(tmp_path):
    folder = tmp_path / "skills"
    _skill(folder, WRITER, ["phenopacket", "hpo-terms", "variant-calls", "pedigree", "qc", "base-scores", "candidates"])
    _skill(folder, READER, ["base-scores", "candidates", "evidence-row", "must-review"])
    return folder


def test_valid_outputs_pass(tmp_path, skills):
    assert chain.check_output(WRITER, _output(tmp_path), skills_dir=skills, index=INDEX) == []


def test_the_writers_present_are_the_skill_folders_index_json_names_as_writers(tmp_path, skills):
    assert chain.writers_present(skills, INDEX) == [WRITER]
    (tmp_path / "empty").mkdir()
    assert chain.writers_present(tmp_path / "empty", INDEX) == []


def test_a_contract_the_skill_writes_must_be_in_its_demo_output(tmp_path, skills):
    out = _output(tmp_path, {"base_scores.tsv": "base_scores.tsv"})
    problems = chain.check_output(WRITER, out, skills_dir=skills, index=INDEX)
    assert len(problems) == 1 and "candidates" in problems[0] and "no file" in problems[0], problems


def test_an_invalid_output_is_refused(tmp_path, skills):
    out = _output(tmp_path)
    lines = (out / "candidates.tsv").read_text(encoding="utf-8").split("\n")
    cells = lines[2].split("\t")
    cells[4] = "SOMETIMES"  # moi
    lines[2] = "\t".join(cells)
    (out / "candidates.tsv").write_text("\n".join(lines), encoding="utf-8")
    problems = chain.check_output(WRITER, out, skills_dir=skills, index=INDEX)
    assert problems and all("candidates.tsv" in p for p in problems), problems
    assert any("contracts/" in p for p in problems) and any(READER in p for p in problems), "both the contract and the reader refuse it"


def test_a_reader_on_another_version_is_refused(tmp_path, skills):
    path = skills / READER / "schemas" / "candidates.schema.json"
    schema = json.loads(path.read_text(encoding="utf-8"))
    schema["x-contract"] = "candidates/0.8"
    path.write_text(json.dumps(schema), encoding="utf-8")
    problems = chain.check_output(WRITER, _output(tmp_path), skills_dir=skills, index=INDEX)
    assert len(problems) == 1 and READER in problems[0] and "candidates.tsv" in problems[0], problems


def test_a_reader_without_the_schema_is_refused(tmp_path, skills):
    (skills / READER / "schemas" / "base-scores.schema.json").unlink()
    problems = chain.check_output(WRITER, _output(tmp_path), skills_dir=skills, index=INDEX)
    assert len(problems) == 1 and READER in problems[0] and "base-scores" in problems[0], problems


def test_a_reader_that_is_not_built_yet_is_left_out(tmp_path, skills):
    shutil.rmtree(skills / READER)
    assert chain.check_output(WRITER, _output(tmp_path), skills_dir=skills, index=INDEX) == []


def test_a_renamed_file_is_found_by_the_contract_it_states(tmp_path, skills):
    out = _output(tmp_path, {"base_scores.tsv": "base_scores.tsv", "nested/case1_candidates.tsv": "candidates.tsv"})
    found = chain.contract_files(out, INDEX)
    assert [p.name for p in found["candidates"]] == ["case1_candidates.tsv"]
    assert chain.check_output(WRITER, out, skills_dir=skills, index=INDEX) == []


def test_contract_files_recognise_each_example_by_name_or_content(tmp_path):
    out = tmp_path / "out"
    shutil.copytree(EXAMPLES, out)
    found = chain.contract_files(out, INDEX)
    expected = {entry["name"] for entry in INDEX["contracts"]}
    assert set(found) == expected
    for entry in INDEX["contracts"]:
        assert Path(entry["example"]).name in [p.name for p in found[entry["name"]]], entry["name"]


def test_every_example_passes_the_chain_checks_as_written(tmp_path):
    """The examples are valid (tests/test_contracts.py), so the chain's validation, cross-file
    checks included, must return nothing for them."""
    out = tmp_path / "out"
    shutil.copytree(EXAMPLES, out)
    for contract, paths in chain.contract_files(out, INDEX).items():
        for path in paths:
            assert chain.validate_contract_file(path, contract) == [], (contract, path.name)


def test_a_qc_file_is_checked_against_the_pedigree_beside_it(tmp_path):
    out = tmp_path / "out"
    out.mkdir()
    shutil.copy(EXAMPLES / "qc.json", out / "qc.json")
    lines = (EXAMPLES / "family.ped").read_text(encoding="utf-8").split("\n")
    (out / "family.ped").write_text("\n".join(line for line in lines if "MOTHER" not in line.split("\t")[1:2]), encoding="utf-8")
    problems = chain.validate_contract_file(out / "qc.json", "qc")
    assert problems and any("MOTHER" in p for p in problems), problems


def test_a_pipeline_wrapper_is_recognised_by_its_nextflow_requirement(tmp_path):
    folder = tmp_path / "wrapper"
    folder.mkdir()
    (folder / "SKILL.md").write_text("---\nname: wrapper\nmetadata:\n  openclaw:\n    requires:\n      bins:\n        - python3\n        - nextflow\n---\n", encoding="utf-8")
    assert chain.needs_pipeline(folder)
    (folder / "SKILL.md").write_text("---\nname: wrapper\nmetadata:\n  openclaw:\n    requires:\n      bins:\n        - python3\n---\n", encoding="utf-8")
    assert not chain.needs_pipeline(folder)
