"""Tests for scripts/export_clean_repo.py: the clean, ours-only export of the monogenic branch.

The export keeps only what this project added on top of an upstream ClawBio commit, under a
flat layout, plus a patch for the upstream files we changed and a layout map that turns the
export back into the full tree. These tests build a tiny synthetic git repository with a base
("upstream") commit and a source commit on top, so they run without the real history.
"""

from __future__ import annotations

import importlib.util
import subprocess
from pathlib import Path

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("export_clean_repo", ROOT / "scripts" / "export_clean_repo.py")
ecr = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ecr)

UPSTREAM_URL = "https://example.org/upstream/ClawBio.git"

BOARD = """# Build status

## Skills

| Order | # | Skill | State | Version | Tag or commit | Level-2 result | Known limits | Next action |
|---|---|---|---|---|---|---|---|---|
| A1 | 10 | `new-skill` | released 2026-12-06 (gate 2 passed) | 0.1.0 | `new-skill-v0.1.0` | PASS | none | none |
| A2 | 3 | `unbuilt-skill` | not started | | | | | build |
"""


def git(repo: Path, *args: str) -> str:
    return subprocess.run(["git", "-C", str(repo), *args], check=True, capture_output=True, text=True).stdout


def write(repo: Path, rel: str, text: str = "x\n") -> None:
    p = repo / rel
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text)


@pytest.fixture
def repo(tmp_path: Path) -> tuple[Path, str]:
    r = tmp_path / "src"
    r.mkdir()
    git(r, "init", "-q", "-b", "main")
    git(r, "config", "user.email", "t@example.org")
    git(r, "config", "user.name", "t")
    for rel in ["README.md", "scripts/up.py", "skills/old/SKILL.md", "skills/catalog.json", "clawbio/cli.py"]:
        write(r, rel, f"upstream {rel}\n")
    git(r, "add", "-A")
    git(r, "commit", "-q", "-m", "base")
    base = git(r, "rev-parse", "HEAD").strip()
    git(r, "checkout", "-q", "-b", "monogenic")
    for rel in [
        "skills/new-skill/SKILL.md",
        "skills/new-skill/new_skill.py",
        "contracts/README.md",
        "scripts/ours.py",
        "tests/test_ours.py",
        "conf/a.tsv",
        ".claude/agents/a.md",
        "PLAN.md",
        "CLAUDE.md",
        "showcase/deck/slide.html",
    ]:
        write(r, rel, f"ours {rel}\n")
    write(r, "BUILD_STATUS.md", BOARD)
    write(r, "clawbio/cli.py", "upstream clawbio/cli.py\nregister new-skill\n")
    write(r, "skills/catalog.json", '{"generated": true}\n')
    git(r, "add", "-A")
    git(r, "commit", "-q", "-m", "ours")
    return r, base


def export(repo_base: tuple[Path, str], tmp_path: Path) -> Path:
    r, base = repo_base
    dest = tmp_path / "clean"
    ecr.export(source_repo=r, source_ref="monogenic", base=base, dest=dest, upstream_url=UPSTREAM_URL)
    return dest


def files_under(d: Path) -> set[str]:
    return {p.relative_to(d).as_posix() for p in d.rglob("*") if p.is_file() and ".git" not in p.relative_to(d).parts}


def test_export_keeps_only_our_files_in_the_flat_layout(repo, tmp_path):
    dest = export(repo, tmp_path)
    got = files_under(dest)
    for rel in [
        "skills/new-skill/SKILL.md",
        "skills/new-skill/new_skill.py",
        "contracts/README.md",
        "tools/ours.py",
        "tests/test_ours.py",
        "conf/a.tsv",
        ".claude/agents/a.md",
        "docs/PLAN.md",
        "docs/BUILD_STATUS.md",
        "docs/CLAUDE.md",
        "showcase/deck/slide.html",
        "README.md",
        "setup.sh",
        "integration/clawbio.patch",
        "integration/layout.tsv",
    ]:
        assert rel in got, rel
    for rel in ["scripts/up.py", "skills/old/SKILL.md", "clawbio/cli.py", "skills/catalog.json", "tools/up.py"]:
        assert rel not in got, rel


def test_patch_carries_changed_upstream_files_but_not_generated_ones(repo, tmp_path):
    patch = (export(repo, tmp_path) / "integration" / "clawbio.patch").read_text()
    assert "clawbio/cli.py" in patch and "register new-skill" in patch
    assert "skills/catalog.json" not in patch


def test_layout_maps_each_export_path_back_to_its_place(repo, tmp_path):
    rows = dict(
        line.split("\t")
        for line in (export(repo, tmp_path) / "integration" / "layout.tsv").read_text().splitlines()
        if line and not line.startswith("#")
    )
    assert rows["tools/ours.py"] == "scripts/ours.py"
    assert rows["docs/PLAN.md"] == "PLAN.md"
    assert rows["skills/new-skill/SKILL.md"] == "skills/new-skill/SKILL.md"


def test_assembling_the_export_on_the_base_gives_back_the_source_tree(repo, tmp_path):
    r, base = repo
    dest = export(repo, tmp_path)
    diffs = ecr.verify(source_repo=r, source_ref="monogenic", base=base, export_dir=dest, work=tmp_path / "verify")
    assert diffs == []


def test_readme_names_upstream_commit_and_lists_skills_from_the_board(repo, tmp_path):
    r, base = repo
    text = (export(repo, tmp_path) / "README.md").read_text()
    assert UPSTREAM_URL in text and base in text
    assert "[`new-skill`](skills/new-skill/)" in text
    assert "released" in text
    assert "`unbuilt-skill`" in text and "(skills/unbuilt-skill/)" not in text
    assert "not a medical device" in text


def test_the_upstream_tree_is_a_pinned_submodule(repo, tmp_path):
    r, base = repo
    dest = export(repo, tmp_path)
    assert UPSTREAM_URL in (dest / ".gitmodules").read_text()
    assert git(dest, "ls-files", "-s", "ClawBio").split()[:2] == ["160000", base]


def test_a_second_export_of_an_unchanged_source_makes_no_new_commit(repo, tmp_path):
    r, base = repo
    dest = export(repo, tmp_path)
    before = git(dest, "rev-parse", "HEAD")
    ecr.export(source_repo=r, source_ref="monogenic", base=base, dest=dest, upstream_url=UPSTREAM_URL)
    assert git(dest, "rev-parse", "HEAD") == before


def test_a_file_over_5_mb_is_refused(repo, tmp_path):
    r, base = repo
    (r / "skills/new-skill/big.bin").write_bytes(b"0" * (5 * 1024 * 1024 + 1))
    git(r, "add", "-A")
    git(r, "commit", "-q", "-m", "big")
    with pytest.raises(ecr.ExportError, match="big.bin"):
        export(repo, tmp_path)


def test_an_added_file_with_no_place_in_the_layout_is_refused(repo, tmp_path):
    r, base = repo
    write(r, "random/notes.txt")
    git(r, "add", "-A")
    git(r, "commit", "-q", "-m", "stray")
    with pytest.raises(ecr.ExportError, match="random/notes.txt"):
        export(repo, tmp_path)


def test_a_deleted_upstream_file_is_refused(repo, tmp_path):
    r, base = repo
    git(r, "rm", "-q", "scripts/up.py")
    git(r, "commit", "-q", "-m", "delete")
    with pytest.raises(ecr.ExportError, match="scripts/up.py"):
        export(repo, tmp_path)


_seg = st.text(alphabet="abcdefghij-_", min_size=1, max_size=6)


@settings(max_examples=200)
@given(top=st.sampled_from(["skills", "contracts", "scripts", "tests", "conf", ".claude", "showcase"]), rest=st.lists(_seg, min_size=1, max_size=3))
def test_placing_a_path_and_mapping_it_back_round_trips(top, rest):
    original = "/".join([top, *rest])
    placed = ecr.place(original)
    assert placed is not None
    assert ecr.unplace(placed) == original


@pytest.mark.parametrize("name", ["PLAN.md", "BUILD_STATUS.md", "SETUP_REPORT.md", "CLAUDE.md", "machine_profile.json"])
def test_top_level_documents_go_under_docs_and_come_back(name):
    assert ecr.place(name) == f"docs/{name}"
    assert ecr.unplace(f"docs/{name}") == name


def test_readme_points_to_the_showcase_folder_when_there_is_one(repo, tmp_path):
    text = (export(repo, tmp_path) / "README.md").read_text()
    assert "| `showcase/` |" in text
