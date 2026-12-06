#!/usr/bin/env python3
"""Repository check of the monogenic project (PLAN.md 10.9 and 11.1, step 0.6).

Refuses three kinds of git-tracked file:

- ``size``: a file over the size limit (default 5,000,000 bytes: PLAN.md 10.9 says
  "no file over 5 MB", read here as SI megabytes, the stricter reading);
- ``credentials``: a ``.env`` file or a file whose name marks it as holding
  credentials or a private key (``credentials.json``, ``id_rsa``, ``*.pem``, ...);
  templates such as ``.env.example`` are not refused;
- ``data-copy``: a file whose sha256 equals the ``sha256`` the download queue
  recorded for an item it fetched to ``/data`` (``/data/runs/prefetch/state.json``,
  written by ``scripts/prefetch_queue.py``). Where the state file does not exist,
  as in CI, this rule is skipped and the output says so.

Files inherited from upstream ClawBio that are over the limit are listed, with
their sha256, in ``conf/repository_check_allow.tsv``. A listed file passes the size
rule only while its checksum matches; the list excuses nothing else.

The check runs on ``git ls-files``. Its output is sorted, so it does not depend on
the order git lists the files in. Exit status: 0 when nothing is refused, 1 when
something is, 2 when the check could not run.

Usage::

    uv run python scripts/repository_check.py [--root DIR] [--state FILE]
                                              [--allow FILE] [--max-bytes N]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
DEFAULT_MAX_BYTES = 5_000_000
# Documented default; override with --state.
DEFAULT_STATE = Path("/data/runs/prefetch/state.json")
DEFAULT_ALLOW = REPO / "conf" / "repository_check_allow.tsv"

_SHA256 = re.compile(r"^[0-9a-f]{64}$")


class CheckError(RuntimeError):
    """The check could not run (no git repository, an unreadable state or allow file)."""


@dataclass(frozen=True, order=True)
class TrackedFile:
    path: str
    size: int
    sha256: str


@dataclass(frozen=True, order=True)
class Problem:
    path: str
    rule: str
    detail: str


# Names that mark a file as holding secrets. Each entry: a regular expression matched
# against the file's base name (case-insensitive), and the reason printed.
_TEMPLATE_SUFFIXES = ("example", "sample", "template", "dist", "defaults")
_CREDENTIAL_NAMES: tuple[tuple[re.Pattern[str], str], ...] = tuple(
    (re.compile(pattern, re.IGNORECASE), reason)
    for pattern, reason in (
        (r"^\.env$", "a .env file holds environment secrets"),
        (rf"^\.env\.(?!(?:{'|'.join(_TEMPLATE_SUFFIXES)})$)[^/]+$", "a .env file holds environment secrets"),
        (r"^[^/]+\.env$", "a .env file holds environment secrets"),
        (r"^(?:[^/]*[._-])?credentials?(?:\.(?:json|ya?ml|toml|ini|cfg|conf|txt|xml|csv))?$", "a credentials file"),
        (r"^\.git-credentials$", "a credentials file"),
        (r"^client_secret[^/]*\.json$", "an OAuth client secret"),
        (r"^\.?secrets?(?:\.(?:json|ya?ml|toml|ini|cfg|conf|txt|env))?$", "a secrets file"),
        (r"^(?:[^/]*[._-])?service[-_]account(?:[-_][^/]*)?\.json$", "a cloud service-account key"),
        (r"^id_(?:rsa|dsa|ecdsa|ed25519)$", "a private SSH key"),
        (r"^[^/]+\.(?:pem|key|p12|pfx|jks|keystore)$", "a private key or keystore"),
        (r"^[._]netrc$", "a .netrc file holds passwords"),
        (r"^\.pgpass$", "a .pgpass file holds passwords"),
        (r"^\.htpasswd$", "an .htpasswd file holds passwords"),
        (r"^\.pypirc$", "a .pypirc file holds an upload token"),
    )
)
# Paths refused whatever their base name says.
_CREDENTIAL_PATHS = {".claude/settings.local.json": "local Claude Code settings may hold secrets"}


def credential_reason(path: str) -> str | None:
    """Why a tracked path looks like a credentials file, or None."""
    normalised = path.replace("\\", "/")
    for suffix, reason in _CREDENTIAL_PATHS.items():
        if normalised == suffix or normalised.endswith("/" + suffix):
            return reason
    name = normalised.rsplit("/", 1)[-1]
    for pattern, reason in _CREDENTIAL_NAMES:
        if pattern.search(name):
            return reason
    return None


def fetched_checksums(state_path: Path) -> dict[str, list[str]] | None:
    """sha256 -> sorted ids of the queue items fetched with that checksum; None when the
    state file does not exist."""
    state_path = Path(state_path)
    if not state_path.exists():
        return None
    try:
        data = json.loads(state_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as error:
        raise CheckError(f"cannot read the prefetch state {state_path}: {error}") from error
    items = data.get("items") if isinstance(data, dict) else None
    if not isinstance(items, dict):
        raise CheckError(f"{state_path} has no 'items' mapping")
    by_sha: dict[str, set[str]] = {}
    for item_id, item in items.items():
        sha = item.get("sha256") if isinstance(item, dict) else None
        if isinstance(sha, str) and sha:
            by_sha.setdefault(sha.lower(), set()).add(str(item_id))
    return {sha: sorted(ids) for sha, ids in sorted(by_sha.items())}


def read_allow(path: Path) -> dict[str, str]:
    """The size exemptions: path -> sha256. An absent file allows nothing."""
    path = Path(path)
    if not path.exists():
        return {}
    allowed: dict[str, str] = {}
    lines = [line for line in path.read_text(encoding="utf-8").splitlines() if line.strip() and not line.startswith("#")]
    if not lines:
        return {}
    header = lines[0].split("\t")
    if header[:2] != ["path", "sha256"]:
        raise CheckError(f"{path}: the header must start with 'path<TAB>sha256'")
    for number, line in enumerate(lines[1:], start=2):
        cells = line.split("\t")
        if len(cells) < 2 or not _SHA256.match(cells[1]):
            raise CheckError(f"{path}: line {number} needs a path and a lower-case sha256")
        allowed[cells[0]] = cells[1]
    return allowed


def find_problems(files: Iterable[TrackedFile], *, max_bytes: int, fetched: dict[str, list[str]] | None, allowed: dict[str, str]) -> list[Problem]:
    """Every refused file and why, sorted by path, rule and detail, each problem once."""
    problems: set[Problem] = set()
    for tracked in files:
        if tracked.size > max_bytes:
            if allowed.get(tracked.path) != tracked.sha256:
                detail = f"{tracked.size} bytes, over the limit of {max_bytes}"
                if tracked.path in allowed:
                    detail += "; its sha256 differs from the allow list"
                problems.add(Problem(tracked.path, "size", detail))
        reason = credential_reason(tracked.path)
        if reason:
            problems.add(Problem(tracked.path, "credentials", reason))
        if fetched is not None and tracked.sha256.lower() in fetched:
            items = fetched[tracked.sha256.lower()]
            label = "item" if len(items) == 1 else "items"
            problems.add(Problem(tracked.path, "data-copy", f"same sha256 as the fetched {label} {', '.join(items)}"))
    return sorted(problems)


def tracked_paths(root: Path) -> list[str]:
    """``git ls-files`` of ``root``, sorted."""
    try:
        result = subprocess.run(["git", "-C", str(root), "ls-files", "-z"], capture_output=True, check=False)
    except OSError as error:
        raise CheckError(f"cannot run git: {error}") from error
    if result.returncode != 0:
        raise CheckError(f"git ls-files failed in {root}: {result.stderr.decode(errors='replace').strip()}")
    return sorted(name for name in result.stdout.decode("utf-8", errors="surrogateescape").split("\0") if name)


def scan(root: Path, paths: Iterable[str]) -> tuple[list[TrackedFile], list[str]]:
    """Size and sha256 of each tracked path as it is in the working tree; and the paths that
    are tracked but absent from it, which are not checked. A symbolic link is checked as git
    stores it: the text of its target."""
    files, missing = [], []
    for name in sorted(set(paths)):
        path = Path(root) / name
        if path.is_symlink():
            data = os.readlink(path).encode("utf-8", errors="surrogateescape")
            files.append(TrackedFile(name, len(data), hashlib.sha256(data).hexdigest()))
            continue
        if not path.is_file():
            missing.append(name)
            continue
        digest = hashlib.sha256()
        with open(path, "rb") as handle:
            for block in iter(lambda: handle.read(1 << 20), b""):
                digest.update(block)
        files.append(TrackedFile(name, path.stat().st_size, digest.hexdigest()))
    return files, missing


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0], formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--root", type=Path, default=REPO, help="repository to check (default: this checkout)")
    parser.add_argument("--state", type=Path, default=DEFAULT_STATE, help=f"prefetch state file (default: {DEFAULT_STATE})")
    parser.add_argument("--allow", type=Path, default=DEFAULT_ALLOW, help="size exemptions, path<TAB>sha256<TAB>reason (default: conf/repository_check_allow.tsv)")
    parser.add_argument("--max-bytes", type=int, default=DEFAULT_MAX_BYTES, help=f"size limit in bytes (default: {DEFAULT_MAX_BYTES})")
    args = parser.parse_args(argv)

    try:
        paths = tracked_paths(args.root)
        files, missing = scan(args.root, paths)
        fetched = fetched_checksums(args.state)
        allowed = read_allow(args.allow)
    except CheckError as error:
        print(f"ERROR {error}", file=sys.stderr)
        return 2

    if fetched is None:
        print(f"NOTE the prefetch state {args.state} does not exist; the check for copies of files fetched to /data is skipped")
    else:
        print(f"NOTE compared with the sha256 of {sum(len(ids) for ids in fetched.values())} fetched items in {args.state}")
    for name in missing:
        print(f"NOTE {name} is tracked but absent from the working tree; not checked")
    by_path = {f.path: f for f in files}
    for name in sorted(allowed):
        tracked = by_path.get(name)
        if tracked and tracked.size > args.max_bytes and tracked.sha256 == allowed[name]:
            print(f"NOTE {name}: {tracked.size} bytes, allowed by {args.allow.name}")
    problems = find_problems(files, max_bytes=args.max_bytes, fetched=fetched, allowed=allowed)
    for problem in problems:
        print(f"REFUSED {problem.rule} {problem.path}: {problem.detail}")
    if problems:
        print(f"FAILED {len(problems)} problem(s) in {len(files)} tracked files")
        return 1
    print(f"OK {len(files)} tracked files checked")
    return 0


if __name__ == "__main__":
    sys.exit(main())
