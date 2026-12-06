#!/usr/bin/env python3
"""Detached, resumable download queue for the monogenic project (PLAN.md 10.6).

Reads ``conf/downloads.tsv`` and fetches every row whose ``gated`` column is
``no`` and whose state is not yet ``verified``. Each transfer resumes a partial
file (``curl -C -``), is checked against the manifest size and checksum, gets a
recorded sha256, is optionally unpacked, and is then made read-only.

Progress lives in ``<state_dir>/state.json`` (default ``/data/runs/prefetch``),
so a new session can see where the queue stands without this process. The
manifest is re-read whenever a slot frees, so rows appended while the queue
runs are picked up. Run it again after it exits to fetch newly added rows;
verified rows are skipped.

Usage:
    setsid nohup python3 -I scripts/prefetch_queue.py --jobs 3 \
        > /data/runs/prefetch/queue.log 2>&1 &
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
import os
import shutil
import sys
import subprocess
import threading
import time
import urllib.parse
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
COLUMNS = [
    "id", "item", "release", "url", "source_doc", "size_bytes", "checksum",
    "dest", "first_needed", "gated", "unpack", "notes",
]
LOCK = threading.Lock()


def now() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


def read_manifest(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r.get("id") and not r["id"].startswith("#")]
    for r in rows:
        missing = [c for c in COLUMNS if c not in r]
        if missing:
            raise SystemExit(f"manifest row {r.get('id')} lacks columns {missing}")
    return rows


class State:
    def __init__(self, path: Path, command: str, log: str):
        self.path = path
        self.data: dict = {}
        if path.exists():
            self.data = json.loads(path.read_text())
        self.data.update({
            "stage": "running", "command": command, "pid": os.getpid(),
            "log": log, "started": now(), "last_update": now(),
        })
        self.data.setdefault("items", {})
        self.save()

    def item(self, iid: str) -> dict:
        return self.data["items"].setdefault(iid, {"state": "waiting"})

    def set(self, iid: str, **kw) -> None:
        with LOCK:
            self.item(iid).update(kw)
            self.save()

    def save(self) -> None:
        self.data["last_update"] = now()
        tmp = self.path.with_suffix(".tmp")
        tmp.write_text(json.dumps(self.data, indent=2, sort_keys=True))
        tmp.replace(self.path)


def file_hash(path: Path, algo: str) -> str:
    h = hashlib.new(algo)
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(8 << 20), b""):
            h.update(block)
    return h.hexdigest()


def log(msg: str) -> None:
    print(f"{now()} {msg}", flush=True)


def fetch(row: dict[str, str], state: State, retries: int) -> None:
    iid, url, dest = row["id"], row["url"], Path(row["dest"])
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + ".part")
    expected = int(row["size_bytes"]) if row["size_bytes"].strip().isdigit() else None
    state.set(iid, state="transferring", started=now(), dest=str(dest), size_expected=expected)
    log(f"start {iid} {url}")
    if dest.exists() and not part.exists():
        # A run stopped after the transfer but before verification ended
        # (for example mid-unpack): check the bytes already here again.
        dest.chmod(0o644)
        dest.replace(part)
    transfer = (row.get("transfer") or "").strip() or "curl"
    state.set(iid, transfer=transfer)
    control = part.with_name(part.name + ".aria2")
    for attempt in range(1, retries + 1):
        if transfer.startswith("aria2c"):
            if expected is not None and part.exists() and not control.exists() and part.stat().st_size == expected:
                break
            # Several connections, spread over the listed mirrors, for hosts that
            # cap each connection. The .aria2 control file makes it resumable;
            # with sparse allocation the size alone does not show completion.
            conns = transfer.partition(":")[2] or "8"
            mirrors = (row.get("mirrors") or "").split()
            cmd = ["aria2c", "-c", f"-x{conns}", "-s16", "-k1M", "--file-allocation=none",
                   "--auto-file-renaming=false", "--summary-interval=0", "--console-log-level=warn",
                   "--show-console-readout=false",
                   "--max-tries=10", "--retry-wait=20", "--lowest-speed-limit=1K",
                   "-d", str(part.parent), "-o", part.name, url,
                   *[m for m in mirrors if m != url]]
            rc = subprocess.run(cmd).returncode
            size = part.stat().st_size if part.exists() else 0
            state.set(iid, bytes=size, attempts=attempt)
            if rc == 0 and not control.exists() and (expected is None or size == expected):
                break
            log(f"{iid}: aria2c attempt {attempt} ended rc={rc}; retrying in 60 s")
            time.sleep(60)
            continue
        if expected is not None and part.exists() and part.stat().st_size == expected:
            break
        cmd = ["curl", "-fsSL", "--retry", "10", "--retry-delay", "20", "--retry-all-errors",
               "--connect-timeout", "60", "--speed-limit", "10000", "--speed-time", "300",
               "-C", "-", "-o", str(part), url]
        rc = subprocess.run(cmd).returncode
        size = part.stat().st_size if part.exists() else 0
        state.set(iid, bytes=size, attempts=attempt)
        if rc == 0 and (expected is None or size == expected):
            break
        if rc == 33 or (expected is not None and size > expected):
            # Server refused the range or the part file overshot: start over.
            log(f"{iid}: restarting from zero (curl rc={rc}, size={size})")
            part.unlink(missing_ok=True)
        log(f"{iid}: attempt {attempt} ended rc={rc} size={size}; retrying in 60 s")
        time.sleep(60)
    else:
        state.set(iid, state="failed", error=f"gave up after {retries} attempts", finished=now())
        log(f"FAILED {iid}")
        return

    size = part.stat().st_size
    if expected is not None and size != expected:
        state.set(iid, state="failed", error=f"size {size} != manifest {expected}", finished=now())
        return
    state.set(iid, state="checking", bytes=size)
    sha256 = file_hash(part, "sha256")
    want = row["checksum"].strip()
    matched = None
    if want and want != "none":
        # "md5:a|b" lists alternatives: the provider publishes more than one
        # checksum set and any one of them may be the true one.
        algo, _, values = want.partition(":")
        if algo == "sha256":
            got = sha256
        elif algo == "bsdsum":
            # BSD `sum`, as in Ensembl CHECKSUMS files: "<checksum> <1 KiB blocks>".
            out = subprocess.run(["sum", str(part)], capture_output=True, text=True, check=True).stdout
            got = " ".join(out.split()[:2])
        else:
            got = file_hash(part, algo)
        accepted = {v.strip().lower() for v in values.split("|") if v.strip()}
        if got.lower() not in accepted:
            # Keep the bytes: re-fetching a large file costs hours, and the
            # published checksum may be the thing that is wrong.
            aside = dest.with_name(dest.name + ".mismatch")
            part.replace(aside)
            state.set(iid, state="failed", error=f"{algo} mismatch: got {got}; file kept as {aside.name}",
                      finished=now())
            log(f"FAILED {iid}: checksum mismatch, kept as {aside}")
            return
        matched = got.lower()
    part.replace(dest)
    unpack = row["unpack"].strip()
    unpacked = None
    if unpack.startswith("unzip:"):
        target = Path(unpack.removeprefix("unzip:"))
        target.mkdir(parents=True, exist_ok=True)
        state.set(iid, state="unpacking")
        test = subprocess.run(["unzip", "-tq", str(dest)], capture_output=True, text=True)
        if test.returncode != 0:
            state.set(iid, state="failed", error=f"zip test failed: {test.stdout[-500:]}", finished=now())
            return
        listing = subprocess.run(["unzip", "-Z1", str(dest)], capture_output=True, text=True, check=True)
        tops = sorted({line.split("/", 1)[0] for line in listing.stdout.splitlines() if line.strip()})
        subprocess.run(["unzip", "-q", "-o", str(dest), "-d", str(target)], check=True)
        # Lock only what this archive created: the target may be shared by
        # several archives, and the queue may still be writing beside it.
        unpacked = [str(target / t) for t in tops]
    elif unpack and unpack != "none":
        state.set(iid, state="failed", error=f"unknown unpack rule {unpack}", finished=now())
        return
    dest.chmod(0o444)
    for entry in unpacked or []:
        subprocess.run(["chmod", "-R", "a-w", entry], check=False)
    state.set(iid, state="verified", sha256=sha256, checksum_source=("published" if want not in ("", "none") else "recorded on arrival"),
              checksum_matched=matched, unpacked=unpacked, finished=now())
    log(f"verified {iid} sha256={sha256}")


def fetch_safely(row: dict[str, str], state: State, retries: int) -> None:
    try:
        fetch(row, state, retries)
    except Exception as exc:  # a thread must never leave its row stuck mid-state
        state.set(row["id"], state="failed", error=f"{type(exc).__name__}: {exc}", finished=now())
        log(f"FAILED {row['id']}: {exc!r}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--manifest", type=Path, default=REPO / "conf" / "downloads.tsv")
    ap.add_argument("--state-dir", type=Path, default=Path("/data/runs/prefetch"))
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--per-host", type=int, default=2)
    ap.add_argument("--retries", type=int, default=30)
    ap.add_argument("--poll", type=float, default=15.0, help="seconds between queue checks")
    args = ap.parse_args()
    args.state_dir.mkdir(parents=True, exist_ok=True)
    state = State(args.state_dir / "state.json",
                  command=" ".join(["python3", "-I", *sys.argv]),
                  log=str(args.state_dir / "queue.log"))
    running: dict[str, threading.Thread] = {}
    hosts: dict[str, str] = {}
    while True:
        for iid in [i for i, t in running.items() if not t.is_alive()]:
            running.pop(iid)
            hosts.pop(iid, None)
        rows = read_manifest(args.manifest)
        pending = []
        for row in rows:
            iid = row["id"]
            st = state.item(iid)
            if st.get("state") == "verified" and Path(row["dest"]).exists():
                continue
            if row["gated"].strip().lower() != "no":
                if st.get("state") != "needs the user":
                    state.set(iid, state="needs the user", reason=row["gated"])
                continue
            if row["url"].strip() in ("", "deferred"):
                if st.get("state") != "deferred":
                    state.set(iid, state="deferred")
                continue
            if iid in running or st.get("state") == "failed":
                continue
            pending.append(row)
        if not pending and not running:
            break
        for row in pending:
            if len(running) >= args.jobs:
                break
            host = urllib.parse.urlparse(row["url"]).netloc
            if sum(1 for h in hosts.values() if h == host) >= args.per_host:
                continue
            free = shutil.disk_usage(Path(row["dest"]).parent if Path(row["dest"]).parent.exists() else "/").free
            need = int(row["size_bytes"]) * 3 if row["size_bytes"].strip().isdigit() else 0
            if free < need:
                state.set(row["id"], state="failed", error=f"not enough disk: free {free}, need {need}")
                continue
            t = threading.Thread(target=fetch_safely, args=(row, state, args.retries), daemon=False)
            running[row["id"]] = t
            hosts[row["id"]] = host
            t.start()
        time.sleep(args.poll)
    with LOCK:
        states = [v.get("state") for v in state.data["items"].values()]
        state.data["stage"] = "finished" if "failed" not in states else "finished with failures"
        state.data["pid"] = None
        state.save()
    log(f"queue done: {state.data['stage']}")


if __name__ == "__main__":
    main()
