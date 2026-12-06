#!/usr/bin/env python3
"""Export this project's own work, and nothing else of ClawBio, into a clean repository.

The working fork carries all of upstream ClawBio plus our skills, contracts, tooling and
decisions. The clean repository keeps only what we added, in a flat layout, and refers to
ClawBio through a git submodule pinned at the upstream commit we built on:

    skills/<our skills>/      contracts/      tools/ (our scripts/)      tests/ (our tests/)
    conf/      docs/ (PLAN, BUILD_STATUS, ...)      .claude/ (agents, settings)
    integration/clawbio.patch   the changes we made to upstream files (CLI registration, deps)
    integration/layout.tsv      export path -> place in the ClawBio tree
    setup.sh                    builds a runnable workspace/ from the submodule plus the above
    ClawBio/                    submodule, upstream ClawBio at the pinned commit

`verify` rebuilds the full tree from the export and the base commit and compares it with the
source branch, so the export is known to lose nothing.

Usage:
    uv run python scripts/export_clean_repo.py --dest /data/work/clean-repo [--verify-into DIR]
"""

from __future__ import annotations

import argparse
import io
import os
import re
import shutil
import subprocess
import sys
import tarfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

MAX_BYTES = 5 * 1024 * 1024
SUBMODULE = "ClawBio"
# Upstream files that ClawBio regenerates from the skills; setup.sh rebuilds them.
GENERATED = {"skills/catalog.json", "skills/directory.json", "skills.html"}
DOCS = {"PLAN.md", "BUILD_STATUS.md", "SETUP_REPORT.md", "CLAUDE.md", "machine_profile.json"}
SAME_PLACE = ("skills/", "contracts/", "tests/", "conf/", ".claude/", "showcase/")
DISCLAIMER = (
    "ClawBio is a research and educational tool. It is not a medical device and does not provide "
    "clinical diagnoses. Consult a healthcare professional before making any medical decisions."
)


class ExportError(RuntimeError):
    """The source cannot be exported as it stands."""


def place(path: str) -> str | None:
    """Where an added file goes in the clean layout, or None if it has no place."""
    if path in DOCS:
        return f"docs/{path}"
    if path.startswith("scripts/"):
        return "tools/" + path[len("scripts/"):]
    if path.startswith(SAME_PLACE):
        return path
    return None


def unplace(placed: str) -> str:
    """Inverse of place(): where an export path goes back in the ClawBio tree."""
    if placed.startswith("docs/") and placed[len("docs/"):] in DOCS:
        return placed[len("docs/"):]
    if placed.startswith("tools/"):
        return "scripts/" + placed[len("tools/"):]
    return placed


def _git(repo: Path, *args: str, binary: bool = False, env: dict | None = None):
    out = subprocess.run(
        ["git", "-C", str(repo), *args], check=True, capture_output=True, env=env
    ).stdout
    return out if binary else out.decode()


def _changes(repo: Path, base: str, ref: str) -> list[tuple[str, str]]:
    rows = _git(repo, "diff", "--name-status", "--no-renames", base, ref).splitlines()
    return [tuple(r.split("\t", 1)) for r in rows if r]  # type: ignore[misc]


def _tree_entries(repo: Path, ref: str, paths: list[str]) -> dict[str, tuple[str, int]]:
    """path -> (mode, size) for blobs at ref."""
    out: dict[str, tuple[str, int]] = {}
    for i in range(0, len(paths), 200):
        chunk = paths[i : i + 200]
        for line in _git(repo, "ls-tree", "-l", "-z", ref, "--", *chunk).split("\0"):
            if not line:
                continue
            meta, path = line.split("\t", 1)
            mode, _kind, _sha, size = meta.split()
            out[path] = (mode, int(size) if size != "-" else 0)
    return out


def _plan(repo: Path, base: str, ref: str) -> tuple[dict[str, str], list[str]]:
    """(added path -> placed path, modified upstream paths for the patch); raises on refusal."""
    added: dict[str, str] = {}
    modified: list[str] = []
    errors: list[str] = []
    for status, path in _changes(repo, base, ref):
        if status == "A":
            placed = place(path)
            if placed is None:
                errors.append(f"added file has no place in the clean layout: {path}")
            else:
                added[path] = placed
        elif status == "M":
            if path not in GENERATED:
                modified.append(path)
        elif status == "D":
            errors.append(f"upstream file deleted on the source branch: {path}")
        else:
            errors.append(f"unexpected change {status}: {path}")
    entries = _tree_entries(repo, ref, sorted(added))
    for path in sorted(added):
        _mode, size = entries[path]
        name = Path(path).name
        if size > MAX_BYTES:
            errors.append(f"file over 5 MB: {path} ({size} bytes)")
        if name == ".env" or name.startswith(".env.") or path.startswith("data/"):
            errors.append(f"file not allowed in a repository: {path}")
    if errors:
        raise ExportError("\n".join(errors))
    return added, sorted(modified)


def _board_rows(text: str) -> list[tuple[str, str, str, str]]:
    """(number, skill, short state, version) from the Skills table of BUILD_STATUS.md."""
    rows = []
    for line in text.splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cells) < 5:
            continue
        m = re.fullmatch(r"`([a-z0-9-]+)`", cells[2])
        if not m or not cells[1].isdigit():
            continue
        state = re.split(r"[(:]", cells[3], maxsplit=1)[0].strip()
        rows.append((cells[1], m.group(1), state, cells[4]))
    return rows


def _web(url: str) -> str:
    return url[:-4] if url.endswith(".git") else url


def _readme(board: str, placed: set[str], base: str, upstream_url: str, ref: str, sha: str) -> str:
    rows = _board_rows(board)
    table = ["| # | Skill | State | Version |", "|---|---|---|---|"]
    for num, name, state, version in rows:
        shown = f"[`{name}`](skills/{name}/)" if any(p.startswith(f"skills/{name}/") for p in placed) else f"`{name}`"
        table.append(f"| {num} | {shown} | {state} | {version or ''} |")
    web = _web(upstream_url)
    showcase_row = "| `showcase/` | Presentation: slide deck sources, pitch script and a demo runner |\n" if any(p.startswith("showcase/") for p in placed) else ""
    return f"""# Monogenic variant prioritisation for ClawBio

Skills that rank candidate genes for a monogenic disease from trio whole-genome sequencing,
blood RNA-seq and a medical report, built as add-ons to [ClawBio]({web}). Each skill works on
its own; a workflow that chains them comes later.

This repository holds only this project's work. ClawBio itself is the `{SUBMODULE}/` submodule,
pinned at upstream commit [`{base}`]({web}/commit/{base}) of `{upstream_url}`. Our skills use ClawBio's runner,
reporting and reproducibility code, so they run inside a ClawBio tree that `setup.sh` builds.

## Skills

{chr(10).join(table)}

States: *built* means merged after gate 1; *released* means gate 2 passed and the version is
tagged `<skill>-v<version>`. The full board, with known limits and next steps, is
[docs/BUILD_STATUS.md](docs/BUILD_STATUS.md); the design is [docs/PLAN.md](docs/PLAN.md).

## Where things are

| Path | What |
|---|---|
| `skills/` | Our skills, one folder each: `SKILL.md` (method), code, `tests/`, `VALIDATION.md` |
| `contracts/` | The file formats the skills exchange: schemas, examples, `README.md` with the rules |
| `tools/` | Project tooling: contract checks, standalone check, repository check, download queue, this export |
| `tests/` | Tests for `tools/` and the contracts |
| `docs/` | Plan, build board, machine set-up report, agent instructions |
| `conf/` | Download list, container images, machine config, test baseline |
| `.claude/` | Subagent definitions and model settings used to build the skills |
{showcase_row}| `integration/` | `clawbio.patch` (our edits to upstream files: skill registration, dependencies) and `layout.tsv` |
| `{SUBMODULE}/` | Upstream ClawBio, pinned |

## Run it

```bash
git clone --recursive <this repository>
cd <this repository>
./setup.sh                      # needs git and uv; builds workspace/
cd workspace
uv run python clawbio.py list
uv run python clawbio.py run <skill> --demo --output /tmp/demo-<skill>
uv run pytest skills/<skill>/tests -q
```

`workspace/` is a git worktree of the submodule with our files copied in and the patch applied,
so `git -C workspace status` shows exactly what this project adds to ClawBio. It is not
tracked here; edit the files in this repository, not in `workspace/`.

## Data

Demo and test data are synthetic, with reserved fake identifiers. No patient data is in this
repository. Reports are written by the skills and carry this disclaimer:

> {DISCLAIMER}

---

Generated from branch `{ref}` at `{sha}` of the project's working fork by `tools/export_clean_repo.py`.
"""


SETUP_SH = f"""#!/usr/bin/env bash
# Build workspace/: upstream ClawBio at the pinned commit, plus this project's files and patch.
set -euo pipefail
ROOT="$(cd "$(dirname "${{BASH_SOURCE[0]}}")" && pwd)"
cd "$ROOT"
if [ -e workspace ]; then
  echo "workspace/ already exists. To rebuild: git -C {SUBMODULE} worktree remove --force \\"$ROOT/workspace\\"" >&2
  exit 1
fi
git submodule update --init {SUBMODULE}
git -C {SUBMODULE} worktree add --detach "$ROOT/workspace" HEAD
while IFS=$'\\t' read -r src dst; do
  case "$src" in ''|'#'*) continue ;; esac
  mkdir -p "workspace/$(dirname "$dst")"
  cp -p "$src" "workspace/$dst"
done < integration/layout.tsv
if [ -s integration/clawbio.patch ]; then
  git -C workspace apply "$ROOT/integration/clawbio.patch"
fi
cd workspace
uv sync
uv run python scripts/generate_catalog.py
echo "workspace ready: cd workspace && uv run python clawbio.py list"
"""

GITIGNORE = "workspace/\n.venv/\n__pycache__/\n*.pyc\n"


def _identity(source_repo: Path) -> dict:
    env = dict(os.environ)
    for key, var in (("user.name", "NAME"), ("user.email", "EMAIL")):
        try:
            val = _git(source_repo, "config", key).strip()
        except subprocess.CalledProcessError:
            continue
        env[f"GIT_AUTHOR_{var}"] = env[f"GIT_COMMITTER_{var}"] = val
    return env


def export(*, source_repo: Path, source_ref: str, base: str, dest: Path, upstream_url: str) -> bool:
    """Write the clean export of source_ref into the git repository dest. True if a commit was made."""
    source_repo = Path(source_repo)
    dest = Path(dest)
    base = _git(source_repo, "rev-parse", f"{base}^{{commit}}").strip()
    sha = _git(source_repo, "rev-parse", f"{source_ref}^{{commit}}").strip()
    added, modified = _plan(source_repo, base, source_ref)
    if not (dest / ".git").exists():
        dest.mkdir(parents=True, exist_ok=True)
        _git(dest, "init", "-q", "-b", "main")
    env = _identity(source_repo)

    keep = {".gitmodules", SUBMODULE}
    for rel in _git(dest, "ls-files", "-z").split("\0"):
        if rel and rel not in keep:
            (dest / rel).unlink(missing_ok=True)

    entries = _tree_entries(source_repo, source_ref, sorted(added))
    for path, placed in added.items():
        target = dest / placed
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(_git(source_repo, "show", f"{source_ref}:{path}", binary=True))
        target.chmod(0o755 if entries[path][0] == "100755" else 0o644)

    integ = dest / "integration"
    integ.mkdir(exist_ok=True)
    patch = _git(source_repo, "diff", "--binary", "--no-renames", base, source_ref, "--", *modified, binary=True) if modified else b""
    (integ / "clawbio.patch").write_bytes(patch)
    layout = ["# export path\tplace in the ClawBio tree"] + [f"{p}\t{o}" for o, p in sorted(added.items(), key=lambda kv: kv[1])]
    (integ / "layout.tsv").write_text("\n".join(layout) + "\n")

    board = _git(source_repo, "show", f"{source_ref}:BUILD_STATUS.md") if _exists(source_repo, source_ref, "BUILD_STATUS.md") else ""
    (dest / "README.md").write_text(_readme(board, set(added.values()), base, upstream_url, source_ref, sha))
    (dest / "setup.sh").write_text(SETUP_SH)
    (dest / "setup.sh").chmod(0o755)
    (dest / ".gitignore").write_text(GITIGNORE)
    (dest / ".gitmodules").write_text(f'[submodule "{SUBMODULE}"]\n\tpath = {SUBMODULE}\n\turl = {upstream_url}\n')

    (dest / SUBMODULE).mkdir(exist_ok=True)
    _git(dest, "add", "-A", "--", ".", f":(exclude){SUBMODULE}")
    _git(dest, "update-index", "--add", "--cacheinfo", f"160000,{base},{SUBMODULE}")
    if subprocess.run(["git", "-C", str(dest), "diff", "--cached", "--quiet"]).returncode == 0 and _has_head(dest):
        return False
    msg = (
        f"Export of {source_ref} at {sha[:8]}\n\nSource: {source_ref} {sha}\nUpstream: {upstream_url} at {base}\n\n"
        "Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>\n"
    )
    _git(dest, "commit", "-q", "-m", msg, env=env)
    return True


def _exists(repo: Path, ref: str, path: str) -> bool:
    return subprocess.run(["git", "-C", str(repo), "cat-file", "-e", f"{ref}:{path}"], capture_output=True).returncode == 0


def _has_head(repo: Path) -> bool:
    return subprocess.run(["git", "-C", str(repo), "rev-parse", "-q", "--verify", "HEAD"], capture_output=True).returncode == 0


def _extract(repo: Path, ref: str, into: Path) -> None:
    into.mkdir(parents=True, exist_ok=True)
    data = _git(repo, "archive", "--format=tar", ref, binary=True)
    with tarfile.open(fileobj=io.BytesIO(data)) as tf:
        tf.extractall(into, filter="data")


def _files(d: Path) -> dict[str, bytes]:
    return {
        p.relative_to(d).as_posix(): p.read_bytes()
        for p in d.rglob("*")
        if p.is_file() and ".git" not in p.relative_to(d).parts[:1]
    }


def verify(*, source_repo: Path, source_ref: str, base: str, export_dir: Path, work: Path) -> list[str]:
    """Rebuild the tree from base + export and compare with source_ref. Returns differing paths."""
    work = Path(work)
    if work.exists():
        shutil.rmtree(work)
    tree, expected = work / "tree", work / "expected"
    _extract(source_repo, base, tree)
    _extract(source_repo, source_ref, expected)
    for line in (export_dir / "integration" / "layout.tsv").read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        src, dst = line.split("\t")
        target = tree / dst
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(export_dir / src, target)
    patch = export_dir / "integration" / "clawbio.patch"
    if patch.stat().st_size:
        subprocess.run(["git", "init", "-q", str(tree)], check=True)
        subprocess.run(["git", "-C", str(tree), "apply", str(patch.resolve())], check=True, capture_output=True)
    got, want = _files(tree), _files(expected)
    paths = (set(got) | set(want)) - GENERATED
    return sorted(p for p in paths if got.get(p) != want.get(p))


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--source-repo", type=Path, default=ROOT)
    ap.add_argument("--source-ref", default="monogenic")
    ap.add_argument("--base", help="upstream commit the source is built on (default: merge-base of main and the source ref)")
    ap.add_argument("--dest", type=Path, required=True, help="the clean repository (created if missing)")
    ap.add_argument("--upstream-url", help="default: the URL of the 'upstream' remote")
    ap.add_argument("--verify-into", type=Path, help="also rebuild and compare the full tree in this scratch folder")
    a = ap.parse_args(argv)
    base = a.base or _git(a.source_repo, "merge-base", "main", a.source_ref).strip()
    url = a.upstream_url or _git(a.source_repo, "remote", "get-url", "upstream").strip()
    try:
        made = export(source_repo=a.source_repo, source_ref=a.source_ref, base=base, dest=a.dest, upstream_url=url)
    except ExportError as e:
        print(f"REFUSED\n{e}", file=sys.stderr)
        return 2
    print(("committed " + _git(a.dest, "rev-parse", "--short", "HEAD").strip()) if made else "no change")
    if a.verify_into:
        diffs = verify(source_repo=a.source_repo, source_ref=a.source_ref, base=base, export_dir=a.dest, work=a.verify_into)
        print("verify PASS" if not diffs else "verify FAIL\n" + "\n".join(diffs))
        return 0 if not diffs else 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
