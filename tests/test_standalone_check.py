"""Tests for scripts/standalone_check.py (PLAN.md 5.1 "Proof", 11.3 gate 1 item 3).

The check copies one skill folder to an empty temporary directory outside the
repository, builds a fresh environment holding only the ``clawbio`` package of this
checkout and the dependencies the skill's SKILL.md declares, runs the demo there, then
the skill's tests without the ``demo_snapshot``, ``integration`` and ``network`` markers
and without ``tests/test_catalog_consistency.py``. It names the step that failed and
exits non-zero.

The skills here are throwaway folders built in ``tmp_path``. The tests that build an
environment are marked slow.
"""

from __future__ import annotations

import importlib.util
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "standalone_check.py"


def _load():
    spec = importlib.util.spec_from_file_location("standalone_check_tool", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


sc = _load()
needs_uv = pytest.mark.skipif(shutil.which("uv") is None, reason="needs uv")

SCRIPT_TEMPLATE = '''\
"""Throwaway skill for the standalone check's tests."""
import argparse
from pathlib import Path
{imports}

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input")
    parser.add_argument("--output", required=True)
    parser.add_argument("--demo", action="store_true")
    args = parser.parse_args()
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    {body}
    (out / "report.md").write_text("# demo\\n", encoding="utf-8")


if __name__ == "__main__":
    main()
'''

PASSING_TESTS = '''\
import pytest


def test_it_adds():
    assert 1 + 1 == 2


@pytest.mark.network
def test_left_out_network():
    raise AssertionError("network tests are left out")


@pytest.mark.integration
def test_left_out_integration():
    raise AssertionError("integration tests are left out")


@pytest.mark.demo_snapshot
def test_left_out_snapshot():
    raise AssertionError("snapshot tests are left out")
'''


def _skill(skills: Path, name: str, *, imports: str = "", body: str = "pass", tests: str = PASSING_TESTS, packages: list[str] | None = None, extra: dict[str, str] | None = None) -> Path:
    folder = skills / name
    (folder / "tests").mkdir(parents=True)
    deps = "\n".join(f"      - {p}" for p in packages or [])
    (folder / "SKILL.md").write_text(
        f"---\nname: {name}\ndescription: Throwaway skill.\nmetadata:\n  version: \"0.1.0\"\n  dependencies:\n    python: \">=3.12\"\n    packages:\n{deps}\n---\n\n# {name}\n",
        encoding="utf-8",
    )
    (folder / f"{name.replace('-', '_')}.py").write_text(SCRIPT_TEMPLATE.format(imports=imports, body=body), encoding="utf-8")
    (folder / "tests" / f"test_{name.replace('-', '_')}.py").write_text(tests, encoding="utf-8")
    (folder / "tests" / "test_catalog_consistency.py").write_text("def test_needs_the_catalog():\n    raise AssertionError('left out')\n", encoding="utf-8")
    for rel, text in (extra or {}).items():
        (folder / rel).parent.mkdir(parents=True, exist_ok=True)
        (folder / rel).write_text(text, encoding="utf-8")
    return folder


def _run(skill: str, skills: Path, *extra: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(SCRIPT), skill, "--skills-dir", str(skills), *extra], capture_output=True, text=True, timeout=900)


def _failed_step(result: subprocess.CompletedProcess) -> str | None:
    for line in result.stdout.splitlines():
        if line.startswith("RESULT FAIL at "):
            return line.removeprefix("RESULT FAIL at ").split(":")[0]
    return None


# ------------------------------------------------------------------ fast steps


def test_the_steps_run_in_order_and_validation_comes_before_the_sources():
    assert sc.STEPS == ("validate", "sources", "environment", "demo", "tests")


def test_declared_dependencies_come_from_the_frontmatter(tmp_path):
    folder = _skill(tmp_path / "skills", "dep-skill", packages=["jsonschema>=4.26", "pyyaml"])
    text = (folder / "SKILL.md").read_text(encoding="utf-8").replace(
        "---\n\n#", "  openclaw:\n    install:\n      - kind: pip\n        package: requests\n      - kind: uv\n        package: hypothesis\n      - kind: conda\n        package: samtools\n---\n\n#", 1
    )
    (folder / "SKILL.md").write_text(text, encoding="utf-8")
    packages, skipped = sc.declared_dependencies(folder)
    assert packages == ["hypothesis", "jsonschema>=4.26", "pyyaml", "requests"]
    assert skipped == ["conda: samtools"]


def test_the_pytest_command_leaves_out_the_markers_and_the_catalog_test():
    argv = sc.pytest_argv(Path("/w/venv/bin/python"), Path("/w"), "x-skill")
    joined = " ".join(argv)
    assert "not demo_snapshot and not integration and not network" in argv
    assert "test_catalog_consistency.py" in joined and "--ignore-glob" in joined
    assert "skills/x-skill/tests" in joined


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (lambda f: (f / "SKILL.md").unlink(), "SKILL.md"),
        (lambda f: (f / "SKILL.md").write_text("---\nname: another-name\n---\n", encoding="utf-8"), "another-name"),
        (lambda f: (f / "bad_skill.py").unlink(), "entry point"),
        (lambda f: shutil.rmtree(f / "tests"), "tests"),
        (lambda f: (f / "SKILL.md").write_text((f / "SKILL.md").read_text(encoding="utf-8").replace("    packages:\n", "    packages:\n      - 'not a requirement !!'\n"), encoding="utf-8"), "not a requirement"),
        (lambda f: (f / "SKILL.md").write_text((f / "SKILL.md").read_text(encoding="utf-8").replace('">=3.12"', '">=9.0"'), encoding="utf-8"), ">=9.0"),
    ],
)
def test_a_skill_that_is_not_well_formed_fails_at_validate(tmp_path, change, message):
    folder = _skill(tmp_path / "skills", "bad-skill")
    change(folder)
    result = _run("bad-skill", tmp_path / "skills")
    assert result.returncode == 1, result.stdout + result.stderr
    assert _failed_step(result) == "validate", result.stdout
    assert message in result.stdout


def test_a_missing_skill_fails_at_validate(tmp_path):
    (tmp_path / "skills").mkdir()
    result = _run("no-such-skill", tmp_path / "skills")
    assert result.returncode == 1 and _failed_step(result) == "validate", result.stdout


def test_a_name_that_is_not_a_skill_folder_name_is_refused(tmp_path):
    (tmp_path / "skills").mkdir()
    result = _run("../escape", tmp_path / "skills")
    assert result.returncode == 1 and _failed_step(result) == "validate", result.stdout


def test_an_import_from_another_skill_folder_fails_at_sources(tmp_path):
    skills = tmp_path / "skills"
    _skill(skills, "helper-skill", extra={"helper_tools.py": "VALUE = 1\n"})
    _skill(
        skills,
        "borrowing-skill",
        imports="import sys\nsys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'helper-skill'))\nimport helper_tools",
    )
    result = _run("borrowing-skill", skills)
    assert result.returncode == 1, result.stdout + result.stderr
    assert _failed_step(result) == "sources", result.stdout
    assert "helper_tools" in result.stdout and "helper-skill" in result.stdout


def test_a_hard_coded_path_into_the_checkout_fails_at_sources(tmp_path):
    skills = tmp_path / "skills"
    _skill(skills, "pinned-skill", body=f"Path({str(REPO / 'contracts' / 'index.json')!r}).read_text()")
    result = _run("pinned-skill", skills)
    assert result.returncode == 1 and _failed_step(result) == "sources", result.stdout


def test_an_import_of_a_skill_bundled_in_the_clawbio_wheel_fails_at_sources(tmp_path):
    skills = tmp_path / "skills"
    _skill(skills, "wheel-skill", imports="import clawbio.skills")
    result = _run("wheel-skill", skills)
    assert result.returncode == 1 and _failed_step(result) == "sources", result.stdout


# ------------------------------------------------------------------ full runs


@pytest.mark.slow
@needs_uv
def test_a_standalone_skill_passes_and_the_excluded_tests_stay_out(tmp_path):
    skills = tmp_path / "skills"
    _skill(skills, "good-skill", imports="import yaml", body="yaml.safe_dump({'a': 1})")
    result = _run("good-skill", skills)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "RESULT PASS" in result.stdout
    for step in sc.STEPS:
        assert f"PASS {step}" in result.stdout
    assert "1 passed" in result.stdout, "the network, integration, snapshot and catalog tests were left out"


@pytest.mark.slow
@needs_uv
def test_an_import_from_another_skill_that_the_scan_cannot_see_fails_at_the_demo(tmp_path):
    skills = tmp_path / "skills"
    _skill(skills, "helper-skill", extra={"helper_tools.py": "VALUE = 1\n"})
    _skill(
        skills,
        "sneaky-skill",
        imports="import importlib.util",
        body=(
            "where = Path(__file__).resolve().parents[1] / ('helper' + '-skill') / 'helper_tools.py'\n"
            "    spec = importlib.util.spec_from_file_location('h', where)\n"
            "    spec.loader.exec_module(importlib.util.module_from_spec(spec))"
        ),
    )
    result = _run("sneaky-skill", skills)
    assert result.returncode == 1, result.stdout + result.stderr
    assert _failed_step(result) == "demo", result.stdout


@pytest.mark.slow
@needs_uv
def test_a_skill_that_reads_a_file_outside_its_folder_fails_at_the_demo(tmp_path):
    (tmp_path / "shared_table.tsv").write_text("a\tb\n", encoding="utf-8")
    skills = tmp_path / "skills"
    _skill(skills, "reaching-skill", body="(Path(__file__).resolve().parents[2] / 'shared_table.tsv').read_text()")
    result = _run("reaching-skill", skills)
    assert result.returncode == 1, result.stdout + result.stderr
    assert _failed_step(result) == "demo", result.stdout
    assert "shared_table.tsv" in result.stdout


@pytest.mark.slow
@needs_uv
def test_an_undeclared_dependency_fails_and_a_declared_one_is_installed(tmp_path):
    """hypothesis is in this repository's dev group, not in clawbio's dependencies, so it is
    in the fresh environment only when the skill declares it."""
    skills = tmp_path / "skills"
    _skill(skills, "undeclared-skill", imports="import hypothesis")
    result = _run("undeclared-skill", skills)
    assert _failed_step(result) == "demo" and "hypothesis" in result.stdout, result.stdout
    _skill(tmp_path / "other", "declared-skill", imports="import hypothesis", packages=["hypothesis"])
    result = _run("declared-skill", tmp_path / "other")
    assert result.returncode == 0, result.stdout + result.stderr


@pytest.mark.slow
@needs_uv
def test_a_failing_test_fails_at_tests(tmp_path):
    skills = tmp_path / "skills"
    _skill(skills, "red-skill", tests="def test_red():\n    assert False, 'red'\n")
    result = _run("red-skill", skills)
    assert result.returncode == 1 and _failed_step(result) == "tests", result.stdout


@pytest.mark.slow
@needs_uv
def test_a_demo_that_writes_outside_its_output_fails(tmp_path):
    skills = tmp_path / "skills"
    _skill(skills, "messy-skill", body="(Path(__file__).resolve().parent / 'stray.txt').write_text('x')")
    result = _run("messy-skill", skills)
    assert result.returncode == 1 and _failed_step(result) == "demo", result.stdout
    assert "stray.txt" in result.stdout


@pytest.mark.slow
@needs_uv
def test_the_work_directory_is_outside_the_repository_and_removed(tmp_path):
    skills = tmp_path / "skills"
    _skill(skills, "tidy-skill")
    result = _run("tidy-skill", skills)
    assert result.returncode == 0, result.stdout + result.stderr
    work = next(line.split(": ", 1)[1].split(" (")[0] for line in result.stdout.splitlines() if "work directory" in line)
    assert REPO not in Path(work).resolve().parents
    assert not Path(work).exists()


def test_a_work_directory_inside_the_repository_is_refused(tmp_path):
    skills = tmp_path / "skills"
    _skill(skills, "inside-skill")
    result = _run("inside-skill", skills, "--work-dir", str(REPO / "skills"))
    assert result.returncode == 1 and _failed_step(result) == "environment", result.stdout


# ------------------------------------------------------------------ what is copied


def _git(cwd: Path, *args: str) -> None:
    subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@example.org", *args], cwd=cwd, check=True, capture_output=True)


def test_in_a_git_checkout_only_what_git_would_commit_is_copied(tmp_path):
    """An ignored file exists only on the builder's disk, so the copy leaves it out.

    synthetic-case-builder 0.2.0 at 9ec7cc1b (monogenic, 7 December 2026): its tests read a
    fixture under tests/data/, which the repository .gitignore ('data/') kept out of every
    commit; the check copied the working tree and passed, and gate 1 failed on the merge.
    An untracked file that is not ignored is copied: a builder may run the check before
    committing a new file.
    """
    skills = tmp_path / "repo" / "skills"
    folder = _skill(skills, "git-skill", extra={"tests/data/fixture.json": "{}", "notes/new.txt": "x"})
    (tmp_path / "repo" / ".gitignore").write_text("data/\n__pycache__/\n", encoding="utf-8")
    _git(tmp_path / "repo", "init", "-q")
    _git(tmp_path / "repo", "add", ".gitignore", "skills/git-skill/SKILL.md", "skills/git-skill/git_skill.py", "skills/git-skill/tests")
    _git(tmp_path / "repo", "commit", "-q", "-m", "skill")
    (folder / "__pycache__").mkdir()
    (folder / "__pycache__" / "x.pyc").write_bytes(b"")
    files = sc.files_to_copy(folder)
    assert "tests/data/fixture.json" not in files
    assert "notes/new.txt" in files
    assert {"SKILL.md", "git_skill.py", "tests/test_git_skill.py"} <= files
    assert not any(f.startswith("__pycache__") for f in files)


def test_outside_a_git_checkout_the_whole_folder_is_copied(tmp_path):
    folder = _skill(tmp_path / "skills", "plain-skill", extra={"tests/data/fixture.json": "{}"})
    assert sc.files_to_copy(folder) is None


def test_a_deleted_tracked_file_is_not_copied(tmp_path):
    skills = tmp_path / "repo" / "skills"
    folder = _skill(skills, "gone-skill", extra={"old.txt": "x"})
    _git(tmp_path / "repo", "init", "-q")
    _git(tmp_path / "repo", "add", ".")
    _git(tmp_path / "repo", "commit", "-q", "-m", "skill")
    (folder / "old.txt").unlink()
    assert "old.txt" not in sc.files_to_copy(folder)


@pytest.mark.slow
@needs_uv
def test_a_test_that_needs_an_ignored_fixture_fails_at_tests(tmp_path):
    skills = tmp_path / "repo" / "skills"
    reads = "from pathlib import Path\n\ndef test_fixture():\n    assert (Path(__file__).parent / 'data' / 'fixture.json').read_text() == '{}'\n"
    _skill(skills, "ignored-skill", tests=reads, extra={"tests/data/fixture.json": "{}"})
    (tmp_path / "repo" / ".gitignore").write_text("data/\n", encoding="utf-8")
    _git(tmp_path / "repo", "init", "-q")
    _git(tmp_path / "repo", "add", ".")
    _git(tmp_path / "repo", "commit", "-q", "-m", "skill")
    result = _run("ignored-skill", skills)
    assert result.returncode == 1 and _failed_step(result) == "tests", result.stdout
