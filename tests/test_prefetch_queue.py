"""Tests for scripts/prefetch_queue.py, the detached download queue (PLAN.md 10.6).

Transfers use file:// URLs, which curl fetches and resumes like HTTP, so the
tests need no network.
"""

from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import zipfile
from pathlib import Path

SCRIPT = Path(__file__).resolve().parent.parent / "scripts" / "prefetch_queue.py"
HEADER = ["id", "item", "release", "url", "source_doc", "size_bytes", "checksum",
          "dest", "first_needed", "gated", "unpack", "notes"]


def _manifest(path: Path, rows: list[dict[str, str]]) -> Path:
    lines = ["\t".join(HEADER)]
    for r in rows:
        lines.append("\t".join(r.get(c, "") for c in HEADER))
    path.write_text("\n".join(lines) + "\n")
    return path


def _row(iid: str, src: Path, dest: Path, **kw: str) -> dict[str, str]:
    row = {"id": iid, "item": iid, "release": "1", "url": src.as_uri(), "source_doc": "test",
           "size_bytes": str(src.stat().st_size), "checksum": "none", "dest": str(dest),
           "first_needed": "test", "gated": "no", "unpack": "none", "notes": ""}
    row.update(kw)
    return row


def _run(manifest: Path, state_dir: Path) -> dict:
    subprocess.run([sys.executable, "-I", str(SCRIPT), "--manifest", str(manifest),
                    "--state-dir", str(state_dir), "--retries", "1", "--poll", "0.2"],
                   check=True, timeout=120, capture_output=True)
    return json.loads((state_dir / "state.json").read_text())


def _make_zip(path: Path, top: str) -> None:
    with zipfile.ZipFile(path, "w") as zf:
        zf.writestr(f"{top}/a.txt", "alpha")
        zf.writestr(f"{top}/sub/b.txt", "beta")


def test_two_archives_share_a_target_and_only_their_own_entries_are_locked(tmp_path):
    src = tmp_path / "src"
    src.mkdir()
    _make_zip(src / "one.zip", "one")
    _make_zip(src / "two.zip", "two")
    refs = tmp_path / "refs"
    target = refs / "data"
    manifest = _manifest(tmp_path / "m.tsv", [
        _row("one", src / "one.zip", refs / "zips" / "one.zip", unpack=f"unzip:{target}"),
        _row("two", src / "two.zip", refs / "zips" / "two.zip", unpack=f"unzip:{target}"),
    ])
    state = _run(manifest, tmp_path / "state")
    assert {k: v["state"] for k, v in state["items"].items()} == {"one": "verified", "two": "verified"}
    assert os.access(target, os.W_OK), "shared unpack target must stay writable"
    assert os.access(refs / "zips", os.W_OK), "download folder must stay writable"
    assert not os.access(target / "one" / "a.txt", os.W_OK)
    assert not os.access(target / "two" / "sub", os.W_OK)
    assert not os.access(refs / "zips" / "one.zip", os.W_OK)
    assert (target / "two" / "sub" / "b.txt").read_text() == "beta"
    assert state["stage"] == "finished"


def test_sha256_is_recorded_and_a_published_checksum_is_enforced(tmp_path):
    src = tmp_path / "f.bin"
    src.write_bytes(b"x" * 1000)
    good = "sha256:" + hashlib.sha256(src.read_bytes()).hexdigest()
    manifest = _manifest(tmp_path / "m.tsv", [
        _row("good", src, tmp_path / "out" / "good.bin", checksum=good),
        _row("bad", src, tmp_path / "out" / "bad.bin", checksum="md5:" + "0" * 32),
    ])
    state = _run(manifest, tmp_path / "state")
    assert state["items"]["good"]["state"] == "verified"
    assert state["items"]["good"]["sha256"] == good.removeprefix("sha256:")
    assert state["items"]["good"]["checksum_source"] == "published"
    assert state["items"]["bad"]["state"] == "failed"
    assert "mismatch" in state["items"]["bad"]["error"]
    assert not (tmp_path / "out" / "bad.bin").exists()
    assert (tmp_path / "out" / "bad.bin.mismatch").exists()
    assert state["stage"] == "finished with failures"


def test_size_mismatch_fails_and_gated_rows_are_never_fetched(tmp_path):
    src = tmp_path / "f.bin"
    src.write_bytes(b"y" * 500)
    manifest = _manifest(tmp_path / "m.tsv", [
        _row("short", src, tmp_path / "out" / "s.bin", size_bytes="501"),
        _row("gated", src, tmp_path / "out" / "g.bin", gated="licence acceptance"),
        _row("later", src, tmp_path / "out" / "l.bin", url="deferred"),
    ])
    state = _run(manifest, tmp_path / "state")
    assert state["items"]["short"]["state"] == "failed"
    assert state["items"]["gated"]["state"] == "needs the user"
    assert state["items"]["later"]["state"] == "deferred"
    assert not (tmp_path / "out" / "g.bin").exists()


def test_rerun_skips_verified_rows(tmp_path):
    src = tmp_path / "f.bin"
    src.write_bytes(b"z" * 10)
    dest = tmp_path / "out" / "f.bin"
    manifest = _manifest(tmp_path / "m.tsv", [_row("f", src, dest)])
    first = _run(manifest, tmp_path / "state")
    finished = first["items"]["f"]["finished"]
    second = _run(manifest, tmp_path / "state")
    assert second["items"]["f"]["finished"] == finished


def test_any_listed_alternative_checksum_is_accepted(tmp_path):
    """GIAB publishes two md5 sets for the same FASTQs; either may be the true one."""
    src = tmp_path / "f.bin"
    src.write_bytes(b"w" * 100)
    real = hashlib.md5(src.read_bytes()).hexdigest()
    manifest = _manifest(tmp_path / "m.tsv", [
        _row("alt", src, tmp_path / "out" / "a.bin", checksum=f"md5:{'1' * 32}|{real}"),
    ])
    state = _run(manifest, tmp_path / "state")
    assert state["items"]["alt"]["state"] == "verified"
    assert state["items"]["alt"]["checksum_matched"] == real


def test_a_mismatched_file_is_kept_aside_not_deleted(tmp_path):
    src = tmp_path / "f.bin"
    src.write_bytes(b"v" * 100)
    dest = tmp_path / "out" / "v.bin"
    manifest = _manifest(tmp_path / "m.tsv", [_row("v", src, dest, checksum="md5:" + "2" * 32)])
    state = _run(manifest, tmp_path / "state")
    assert state["items"]["v"]["state"] == "failed"
    assert not dest.exists()
    assert (tmp_path / "out" / "v.bin.mismatch").stat().st_size == 100


def test_aria2c_rows_fetch_over_several_connections_from_mirrors(tmp_path):
    """Slow hosts (Ensembl from this VM) are fetched with aria2c from every listed mirror."""
    import functools
    import http.server
    import threading

    served = tmp_path / "www"
    served.mkdir()
    payload = bytes(range(256)) * 4096
    (served / "big.bin").write_bytes(payload)
    handler = functools.partial(http.server.SimpleHTTPRequestHandler, directory=str(served))
    httpd = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    try:
        base = f"http://127.0.0.1:{httpd.server_address[1]}"
        row = _row("ar", served / "big.bin", tmp_path / "out" / "big.bin",
                   checksum="md5:" + hashlib.md5(payload).hexdigest())
        row["url"] = f"{base}/big.bin"
        header = HEADER + ["transfer", "mirrors"]
        lines = ["\t".join(header),
                 "\t".join([row[c] for c in HEADER] + ["aria2c:4", f"{base}/big.bin"])]
        manifest = tmp_path / "m.tsv"
        manifest.write_text("\n".join(lines) + "\n")
        state = _run(manifest, tmp_path / "state")
    finally:
        httpd.shutdown()
    assert state["items"]["ar"]["state"] == "verified", state["items"]["ar"]
    assert (tmp_path / "out" / "big.bin").read_bytes() == payload
    assert not list((tmp_path / "out").glob("*.aria2"))
    assert state["items"]["ar"]["transfer"] == "aria2c:4"


def test_ensembl_bsd_sum_checksum_is_enforced(tmp_path):
    """Ensembl's CHECKSUMS files give the BSD `sum` (checksum and 1 KiB block count)."""
    src = tmp_path / "f.bin"
    src.write_bytes(b"ensembl" * 1000)
    real = subprocess.run(["sum", str(src)], capture_output=True, text=True, check=True).stdout.split()[:2]
    manifest = _manifest(tmp_path / "m.tsv", [
        _row("ok", src, tmp_path / "out" / "ok.bin", checksum=f"bsdsum:{real[0]} {real[1]}"),
        _row("no", src, tmp_path / "out" / "no.bin", checksum="bsdsum:1 7"),
    ])
    state = _run(manifest, tmp_path / "state")
    assert state["items"]["ok"]["state"] == "verified"
    assert state["items"]["no"]["state"] == "failed"


def test_a_complete_file_left_unverified_is_rechecked_not_fetched_again(tmp_path):
    """A queue stopped mid-unpack leaves the full file at dest; a restart must not re-download it."""
    src = tmp_path / "f.bin"
    src.write_bytes(b"q" * 300)
    dest = tmp_path / "out" / "f.bin"
    dest.parent.mkdir()
    dest.write_bytes(src.read_bytes())
    row = _row("f", src, dest)
    row["url"] = (tmp_path / "gone.bin").as_uri()  # fetching would fail
    state = _run(_manifest(tmp_path / "m.tsv", [row]), tmp_path / "state")
    assert state["items"]["f"]["state"] == "verified"
    assert dest.read_bytes() == b"q" * 300
