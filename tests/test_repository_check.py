"""Tests for scripts/repository_check.py, the repository check of step 0.6 (PLAN.md 10.9, 11.1).

The check refuses a git-tracked file over the size limit, a tracked ``.env`` or
credentials-like file, and a tracked file whose sha256 equals that of a file the
download queue fetched to ``/data`` (``/data/runs/prefetch/state.json``). Its output
must not depend on the order ``git ls-files`` lists the files in.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "repository_check.py"


def _load():
    spec = importlib.util.spec_from_file_location("repository_check_tool", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module  # dataclasses look their module up there
    spec.loader.exec_module(module)
    return module


rc = _load()


def _sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _file(path: str, size: int = 10, sha: str = "a" * 64):
    return rc.TrackedFile(path=path, size=size, sha256=sha)


# ----------------------------------------------------------------- credentials


@pytest.mark.parametrize(
    "path",
    [
        ".env",
        "skills/x/.env",
        ".env.local",
        ".env.production",
        "prod.env",
        "credentials",
        "credentials.json",
        "conf/gcp-credentials.json",
        "aws_credentials.ini",
        ".git-credentials",
        "client_secret_1234.apps.json",
        "secrets.yaml",
        ".secrets",
        "id_rsa",
        "keys/id_ed25519",
        "server.pem",
        "tls/private.key",
        "store.p12",
        "store.pfx",
        "app.jks",
        "release.keystore",
        ".netrc",
        ".pgpass",
        ".htpasswd",
        ".pypirc",
        ".claude/settings.local.json",
        "service-account.json",
        "my-service-account-key.json",
    ],
)
def test_a_credentials_like_path_is_refused(path):
    assert rc.credential_reason(path), path


@pytest.mark.parametrize(
    "path",
    [
        ".env.example",
        "skills/pubmed-summariser/examples/.env.example",
        ".env.sample",
        ".env.template",
        "environment.yml",
        "skills/fine-mapping/fine_mapping_core/credible_sets.py",
        "skills/gwas-lookup/tests/fixtures/open_targets_credsets.json",
        "id_rsa.pub",
        "keys/id_ed25519.pub",
        "clawbio/credentials.py",
        "docs/secrets-management.md",
        ".claude/settings.json",
        "tokenizer.json",
        "README.md",
    ],
)
def test_an_ordinary_path_is_not_taken_for_credentials(path):
    assert rc.credential_reason(path) is None, path


# ----------------------------------------------------------------- the rules


def test_a_file_over_the_limit_is_refused_and_one_at_the_limit_is_not():
    problems = rc.find_problems([_file("big.bin", 5_000_001), _file("edge.bin", 5_000_000)], max_bytes=5_000_000, fetched=None, allowed={})
    assert [(p.path, p.rule) for p in problems] == [("big.bin", "size")]


def test_the_default_limit_is_five_million_bytes():
    """PLAN.md 10.9: 'No file over 5 MB is committed (project default).' Read as SI megabytes,
    the stricter of the two readings."""
    assert rc.DEFAULT_MAX_BYTES == 5_000_000


def test_an_allowed_large_file_passes_only_while_its_checksum_matches():
    big = _file("img/movie.mp4", 20_000_000, "b" * 64)
    assert rc.find_problems([big], max_bytes=5_000_000, fetched=None, allowed={"img/movie.mp4": "b" * 64}) == []
    changed = rc.find_problems([big], max_bytes=5_000_000, fetched=None, allowed={"img/movie.mp4": "c" * 64})
    assert [(p.path, p.rule) for p in changed] == [("img/movie.mp4", "size")]
    assert "allow" in changed[0].detail


def test_the_allow_list_does_not_excuse_credentials_or_copies_from_data():
    env = _file(".env", 10, "d" * 64)
    copy = _file("ref.fa", 10, "e" * 64)
    problems = rc.find_problems([env, copy], max_bytes=5_000_000, fetched={"e" * 64: ["ref-item"]}, allowed={".env": "d" * 64, "ref.fa": "e" * 64})
    assert [(p.path, p.rule) for p in problems] == [(".env", "credentials"), ("ref.fa", "data-copy")]


def test_a_copy_of_a_fetched_file_is_refused_and_names_the_item():
    problems = rc.find_problems([_file("x/genes.tsv", 10, "f" * 64)], max_bytes=5_000_000, fetched={"f" * 64: ["hpo-annotations", "hpo-copy"]}, allowed={})
    assert [(p.path, p.rule) for p in problems] == [("x/genes.tsv", "data-copy")]
    assert "hpo-annotations" in problems[0].detail and "hpo-copy" in problems[0].detail


def test_without_the_state_file_the_copy_rule_is_not_applied():
    assert rc.find_problems([_file("x.tsv", 10, "f" * 64)], max_bytes=5_000_000, fetched=None, allowed={}) == []


def test_fetched_checksums_reads_the_sha256_of_every_item(tmp_path):
    """The layout scripts/prefetch_queue.py writes: ``items`` maps an id to a dict that holds
    ``sha256`` once the item is verified."""
    state = tmp_path / "state.json"
    state.write_text(json.dumps({"stage": "running", "items": {
        "a": {"state": "verified", "sha256": "A" * 64, "dest": "/data/refs/a"},
        "b": {"state": "waiting"},
        "c": {"state": "verified", "sha256": "a" * 64},
    }}))
    assert rc.fetched_checksums(state) == {"a" * 64: ["a", "c"]}
    assert rc.fetched_checksums(tmp_path / "absent.json") is None


def test_a_state_file_that_cannot_be_read_is_an_error_not_a_pass(tmp_path):
    state = tmp_path / "state.json"
    state.write_text("{not json")
    with pytest.raises(rc.CheckError):
        rc.fetched_checksums(state)


def test_the_allow_list_reads_path_and_checksum(tmp_path):
    allow = tmp_path / "allow.tsv"
    allow.write_text("# comment\npath\tsha256\treason\nimg/a.png\t" + "a" * 64 + "\tinherited\n")
    assert rc.read_allow(allow) == {"img/a.png": "a" * 64}
    assert rc.read_allow(tmp_path / "none.tsv") == {}
    bad = tmp_path / "bad.tsv"
    bad.write_text("path\tsha256\treason\nimg/a.png\tnot-a-checksum\tx\n")
    with pytest.raises(rc.CheckError):
        rc.read_allow(bad)


# ----------------------------------------------------------------- properties

_PATHS = st.sampled_from(["a.txt", ".env", "big.bin", "data/ref.fa", "credentials.json", "img/x.png", "ok/.env.example", "z.py"])
_SHAS = st.sampled_from(["1" * 64, "2" * 64, "3" * 64])
_FILES = st.lists(st.builds(rc.TrackedFile, path=_PATHS, size=st.integers(0, 12_000_000), sha256=_SHAS), unique_by=lambda f: f.path)
_FETCHED = st.none() | st.dictionaries(_SHAS, st.lists(st.sampled_from(["i1", "i2"]), min_size=1, unique=True).map(sorted))
_ALLOWED = st.dictionaries(_PATHS, _SHAS)


@settings(deadline=None, max_examples=200)
@given(_FILES, _FETCHED, _ALLOWED, st.randoms(use_true_random=False))
def test_the_result_does_not_depend_on_the_listing_order(files, fetched, allowed, random):
    shuffled = list(files)
    random.shuffle(shuffled)
    first = rc.find_problems(files, max_bytes=5_000_000, fetched=fetched, allowed=allowed)
    assert rc.find_problems(shuffled, max_bytes=5_000_000, fetched=fetched, allowed=allowed) == first
    assert first == sorted(set(first)), "sorted, each problem once"


@settings(deadline=None, max_examples=200)
@given(_FILES, _FILES, _FETCHED, _ALLOWED)
def test_more_files_never_remove_a_problem(files, more, fetched, allowed):
    known = {f.path for f in files}
    combined = files + [f for f in more if f.path not in known]
    before = set(rc.find_problems(files, max_bytes=5_000_000, fetched=fetched, allowed=allowed))
    after = set(rc.find_problems(combined, max_bytes=5_000_000, fetched=fetched, allowed=allowed))
    assert before <= after


# ----------------------------------------------------------------- the command

needs_git = pytest.mark.skipif(shutil.which("git") is None, reason="needs git")


def _git_repo(root: Path, files: dict[str, bytes]) -> Path:
    root.mkdir(parents=True, exist_ok=True)
    subprocess.run(["git", "init", "-q", str(root)], check=True)
    for name, data in files.items():
        path = root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    subprocess.run(["git", "-C", str(root), "add", "-A"], check=True)
    return root


def _run(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(SCRIPT), *args], capture_output=True, text=True)


@needs_git
def test_the_command_refuses_each_kind_of_file_in_a_real_repository(tmp_path):
    fetched = b">chr1\nACGT\n"
    repo = _git_repo(tmp_path / "repo", {
        "ok.txt": b"fine\n",
        "big.bin": b"\0" * 5_000_001,
        ".env": b"KEY=1\n",
        "conf/.env.example": b"KEY=\n",
        "copied/ref.fa": fetched,
    })
    state = tmp_path / "state.json"
    state.write_text(json.dumps({"items": {"grch38": {"state": "verified", "sha256": _sha(fetched)}}}))
    result = _run("--root", str(repo), "--state", str(state), "--allow", str(tmp_path / "no-allow.tsv"))
    assert result.returncode == 1, result.stdout + result.stderr
    refused = [line for line in result.stdout.splitlines() if line.startswith("REFUSED")]
    assert refused == [
        "REFUSED credentials .env: " + rc.credential_reason(".env"),
        "REFUSED size big.bin: 5000001 bytes, over the limit of 5000000",
        "REFUSED data-copy copied/ref.fa: same sha256 as the fetched item grch38",
    ]


@needs_git
def test_without_the_state_file_the_command_says_so_and_checks_the_rest(tmp_path):
    repo = _git_repo(tmp_path / "repo", {"ok.txt": b"fine\n"})
    result = _run("--root", str(repo), "--state", str(tmp_path / "absent" / "state.json"))
    assert result.returncode == 0, result.stdout + result.stderr
    assert "skipped" in result.stdout and "state.json" in result.stdout
    assert "OK" in result.stdout


@needs_git
def test_an_allowed_file_is_reported_as_allowed(tmp_path):
    big = b"\1" * 5_000_100
    repo = _git_repo(tmp_path / "repo", {"img/big.png": big})
    allow = tmp_path / "allow.tsv"
    allow.write_text(f"path\tsha256\treason\nimg/big.png\t{_sha(big)}\tinherited from upstream\n")
    result = _run("--root", str(repo), "--state", str(tmp_path / "absent.json"), "--allow", str(allow))
    assert result.returncode == 0, result.stdout + result.stderr
    assert "allowed" in result.stdout and "img/big.png" in result.stdout


@needs_git
def test_a_file_that_is_not_a_git_repository_is_an_error(tmp_path):
    result = _run("--root", str(tmp_path), "--state", str(tmp_path / "absent.json"))
    assert result.returncode == 2


@needs_git
def test_the_checkout_passes_the_repository_check():
    """Gate 1, item 6 (PLAN.md 11.3). Uses the default state file, so the copy rule runs on
    this machine and is skipped, with a message, where /data does not exist (CI)."""
    result = _run()
    assert result.returncode == 0, result.stdout + result.stderr
