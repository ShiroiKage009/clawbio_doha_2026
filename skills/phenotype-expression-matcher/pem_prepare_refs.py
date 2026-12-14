#!/usr/bin/env python3
"""Build the reference bundle of phenotype-expression-matcher from pinned public files.

    uv run --extra phenotype-expression-matcher python skills/phenotype-expression-matcher/pem_prepare_refs.py \
        --output <bundle_dir> --cache <download_dir>

Each file of ``reference_sources`` in pem_defaults.json is downloaded into the cache unless
it is already there, and is used only when its size and SHA-256 are the pinned ones. That
entry says where the addresses, sizes and checksums were read. The tissue list is a live
API response and has no pin: its checksum is recorded as fetched.

The bundle holds the HPO-to-cell-type table cut down to the rows with ``q`` below
``link_q_max`` of pem_defaults.json, whatever the sign of their coefficient (every line
verbatim, under the original column line; the skill's reader decides which of them are
links) plus the list of every phenotype the full table tested; the cell-type name map written out of its R data file as four tab-separated
columns; the two ontology files as they are; the tissue table unpacked; the tissue list;
and ``pem_refs.json``. Nothing here is committed to the repository: the table's data
licence is not stated, and GTEx's licence page could not be read by a script.
"""

from __future__ import annotations

import argparse
import datetime
import gzip
import hashlib
import json
import shutil
import sys
import urllib.request
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
USER_AGENT = "clawbio-pem-prepare/0.1"
LAYOUT = "pem-refs/1"
MANIFEST = "pem_refs.json"
DEFAULTS_FILE = SKILL_DIR / "pem_defaults.json"


class PrepareError(Exception):
    """A source that could not be fetched or is not the pinned file, or a setting that
    cannot be read."""


def settings(config: Path | None) -> dict:
    """The values of pem_defaults.json, with the entries of a --config file over them: the
    same file and the same override the skill itself reads, so the cut of a bundle
    (``link_q_max``) and the threshold of a run are one number."""
    raw = json.loads(DEFAULTS_FILE.read_text(encoding="utf-8"))
    values = {name: entry["value"] for name, entry in raw.items() if not name.startswith("_")}
    if config is not None:
        try:
            override = json.loads(Path(config).read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as error:
            raise PrepareError(f"cannot read --config {Path(config).name}: {error}") from error
        unknown = sorted(set(override) - set(values)) if isinstance(override, dict) else ["(not an object)"]
        if unknown:
            raise PrepareError(f"--config names unknown settings: {unknown}")
        values.update(override)
    return values


# The pinned public files: pem_defaults.json, "reference_sources" (address, size, checksum,
# release and where each was read).
SOURCES = settings(None)["reference_sources"]


def sha256_of(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def fetch(key: str, source: dict, cache: Path, offline: bool) -> Path:
    """The source file in the cache, downloaded when missing, checked against its pin."""
    path = cache / source["file"]
    if not path.is_file():
        if offline:
            raise PrepareError(f"{source['file']} is not in {cache} and --offline was given")
        print(f"fetching {source['url']}", file=sys.stderr)
        request = urllib.request.Request(source["url"], headers={"User-Agent": USER_AGENT})
        part = path.with_name(path.name + ".part")
        try:
            with urllib.request.urlopen(request, timeout=120) as response, part.open("wb") as handle:
                shutil.copyfileobj(response, handle)
        except OSError as error:
            raise PrepareError(f"{key}: could not fetch {source['url']}: {error}") from error
        part.rename(path)
    if source["bytes"] is not None and path.stat().st_size != source["bytes"]:
        raise PrepareError(f"{source['file']}: {path.stat().st_size} bytes, the pin says {source['bytes']}; the provider's file changed, or the transfer was cut")
    if source["sha256"] is not None and sha256_of(path) != source["sha256"]:
        raise PrepareError(f"{source['file']}: sha256 differs from the pin; the provider's file changed. Re-read its release notes before changing the pin")
    return path


def convert_celltype_map(rda: Path, out: Path) -> int:
    """Write the ``celltype_maps`` data frame as four tab-separated columns; returns its rows."""
    try:
        import rdata
    except ImportError as error:
        raise PrepareError("reading celltype_maps.rda needs the 'rdata' package: uv sync --extra phenotype-expression-matcher") from error
    frame = rdata.conversion.convert(rdata.parser.parse_file(rda))["celltype_maps"]
    columns = ["ctd", "author_celltype", "cl_id", "cl_name"]
    if list(frame.columns) != columns:
        raise PrepareError(f"celltype_maps has columns {list(frame.columns)}, expected {columns}")
    lines = ["\t".join(columns)] + ["\t".join(str(row[column]) for column in columns) for _, row in frame.iterrows()]
    if any(len(line.split("\t")) != 4 or "\n" in line for line in lines):
        raise PrepareError("celltype_maps holds a tab or a line break in a value")
    out.write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
    return len(lines) - 1


def cut_links(table: Path, out: Path, tested_out: Path, keep_below: float, q_column: str | None = None) -> dict:
    """Copy the column line and every row whose ``q`` is a number below ``keep_below``,
    verbatim, and list every phenotype of the full file. Rows of either direction are kept:
    the cut is on ``q`` alone."""
    q_column = q_column or settings(None)["link_q_column"]
    kept = rows = 0
    tested: set[str] = set()
    with gzip.open(table, "rt", encoding="utf-8", newline="") as handle, out.open("w", encoding="utf-8", newline="") as target:
        header = handle.readline().rstrip("\n")
        columns = header.split(",")
        target.write(header + "\n")
        q_at, hpo_at = columns.index(q_column), columns.index("hpo_id")
        for line in handle:
            line = line.rstrip("\n")
            cells = line.split(",")
            if len(cells) != len(columns):
                raise PrepareError(f"{table.name}: a line with {len(cells)} fields under a column line of {len(columns)}")
            rows += 1
            tested.add(cells[hpo_at])
            try:
                q = float(cells[q_at])
            except ValueError:
                continue
            if 0 <= q < keep_below:
                kept += 1
                target.write(line + "\n")
    tested_out.write_bytes(("\n".join(sorted(tested)) + "\n").encode("utf-8"))
    return {"rows": rows, "kept": kept, "phenotypes": len(tested)}


def build(output: Path, cache: Path, *, offline: bool = False, retrieved: str | None = None, sources: dict | None = None, keep_below: float | None = None,
          q_column: str | None = None) -> dict:
    """Build a bundle. ``keep_below`` is the cut of the HPO-to-cell-type table; without it,
    ``link_q_max`` of pem_defaults.json."""
    sources = sources or SOURCES
    defaults = settings(None)
    keep_below = defaults["link_q_max"] if keep_below is None else keep_below
    q_column = q_column or defaults["link_q_column"]
    if not isinstance(keep_below, (int, float)) or isinstance(keep_below, bool) or not 0 < keep_below <= 1:
        raise PrepareError("link_q_max must be above 0 and at most 1")
    retrieved = retrieved or datetime.date.today().isoformat()
    cache.mkdir(parents=True, exist_ok=True)
    if output.exists() and any(output.iterdir()):
        raise PrepareError(f"{output} is not empty; a bundle is written once")
    fetched = {key: fetch(key, source, cache, offline) for key, source in sources.items()}
    output.mkdir(parents=True, exist_ok=True)

    def entry(key: str, name: str, **more) -> dict:
        source, path = sources[key], output / name
        return {"path": name, "sha256": sha256_of(path), "bytes": path.stat().st_size, "database": source["database"], "release": source["release"], "url": source["url"],
                "published": source["published"], "retrieved": retrieved, "note": source["note"], "source_file": source["file"], "source_sha256": sha256_of(fetched[key]), **more}

    files = {}
    counts = cut_links(fetched["phenotype_celltype"], output / "phenomix_results.significant.csv", output / "phenomix_tested_hpo.txt", keep_below, q_column)
    files["phenotype_celltype"] = entry("phenotype_celltype", "phenomix_results.significant.csv", kept_q_below=keep_below, rows_in_source=counts["rows"], rows_kept=counts["kept"])
    files["tested_phenotypes"] = entry("phenotype_celltype", "phenomix_tested_hpo.txt", phenotypes=counts["phenotypes"])
    files["tested_phenotypes"]["database"] += ", phenotypes tested"
    n_map = convert_celltype_map(fetched["celltype_map"], output / "celltype_maps.tsv")
    files["celltype_map"] = entry("celltype_map", "celltype_maps.tsv", rows=n_map)
    for key in ("hpo", "anatomy", "tissue_map"):
        shutil.copyfile(fetched[key], output / sources[key]["file"])
        files[key] = entry(key, sources[key]["file"])
    table = sources["tissue_expression"]
    unpacked = output / table["file"].removesuffix(".gz")
    with gzip.open(fetched["tissue_expression"], "rb") as handle, unpacked.open("wb") as target:
        shutil.copyfileobj(handle, target)
    files["tissue_expression"] = entry("tissue_expression", unpacked.name)
    if table.get("unpacked_sha256") and files["tissue_expression"]["sha256"] != table["unpacked_sha256"]:
        raise PrepareError(f"{unpacked.name}: sha256 of the unpacked table differs from the pin")
    manifest = {"layout": LAYOUT, "synthetic": False, "built": retrieved, "note": "Built by pem_prepare_refs.py from the pinned public files named under each entry's url.", "files": files}
    (output / MANIFEST).write_bytes((json.dumps(manifest, indent=2) + "\n").encode("utf-8"))
    return {"output": str(output), "counts": counts, "celltype_map_rows": n_map, "files": {key: value["path"] for key, value in files.items()}}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build the reference bundle of phenotype-expression-matcher from pinned public files (about 200 MB of downloads).")
    parser.add_argument("--output", type=Path, required=True, help="bundle folder to create; must be empty or absent")
    parser.add_argument("--cache", type=Path, required=True, help="folder for the downloaded source files; a file already there is checked and reused")
    parser.add_argument("--offline", action="store_true", help="never download: fail when a source file is not in the cache")
    parser.add_argument("--retrieved", default=None, help="date the source files were fetched (YYYY-MM-DD); default today")
    parser.add_argument("--config", type=Path, default=None, help="JSON file of settings over pem_defaults.json, the one a run will be given: link_q_max is the cut of the table, "
                                                                  "reference_sources the pins")
    args = parser.parse_args(argv)
    try:
        if args.retrieved is not None:
            datetime.date.fromisoformat(args.retrieved)
        cfg = settings(args.config)
        summary = build(args.output, args.cache, offline=args.offline, retrieved=args.retrieved, sources=cfg["reference_sources"], keep_below=cfg["link_q_max"], q_column=cfg["link_q_column"])
    except (PrepareError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
