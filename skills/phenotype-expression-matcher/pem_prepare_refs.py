#!/usr/bin/env python3
"""Build the reference bundle of phenotype-expression-matcher from pinned public files.

    uv run --extra phenotype-expression-matcher python skills/phenotype-expression-matcher/pem_prepare_refs.py \
        --output <bundle_dir> --cache <download_dir>

Each file of ``SOURCES`` is downloaded into the cache unless it is already there, and is
used only when its size and SHA-256 are the pinned ones. The addresses, sizes and checksums
were read on 2026-12-06 from the providers' own metadata (the GitHub release and contents
APIs, the GTEx Portal API ``dataset/openAccessFilesMetadata``); the Uberon digest equals
the one its release publishes. The tissue list is a live API response and has no pin: its
checksum is recorded as fetched.

The bundle holds the HPO-to-cell-type table cut down to its significant rows (every line
verbatim, under the original column line) plus the list of every phenotype the full table
tested; the cell-type name map written out of its R data file as four tab-separated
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
KEEP_Q_BELOW = 0.05

SOURCES = {
    "phenotype_celltype": {
        "url": "https://github.com/neurogenomics/MSTExplorer/releases/download/v0.1.10/phenomix_results.tsv.gz",
        "file": "phenomix_results.tsv.gz", "bytes": 158389119, "sha256": "f9c0deaf2c82c8a6ffdbf5993908606daec9b8e1effb07aedb7f11fb0c038a13",
        "database": "MSTExplorer phenomix_results (Schilder 2026, doi:10.1186/s13073-026-01692-0)", "release": "v0.1.10", "published": "2024-03-10",
        "note": "Release asset 155929870 of neurogenomics/MSTExplorer, last updated 2024-03-10 (GitHub releases API). Comma-separated despite its name.",
    },
    "celltype_map": {
        "url": "https://raw.githubusercontent.com/neurogenomics/MSTExplorer/a2560ebab468364f07be518c75eb23a62df84f4d/data/celltype_maps.rda",
        "file": "celltype_maps.rda", "bytes": 3350, "sha256": "06d12cdae746de61d1e4ec33e922c4cf4e38d6facd14194215ab134151e95a18",
        "database": "MSTExplorer celltype_maps", "release": "a2560ebab468", "published": None,
        "note": "R data frame celltype_maps of the package at that commit (package licence GPL-3; the data's licence is not stated).",
    },
    "hpo": {
        "url": "https://github.com/obophenotype/human-phenotype-ontology/releases/download/v2025-05-06/hp-base.obo",
        "file": "hp-base.obo", "bytes": 10683081, "sha256": "01e72fefe2a34aace2d9bf42eab41ffd6c9d101041c965641a8c2ff3895ac47d",
        "database": "Human Phenotype Ontology (hp-base.obo)", "release": "v2025-05-06", "published": "2025-05-06",
        "note": "The release of the project's HPO pin. The file states its licence as https://hpo.jax.org/app/license.",
    },
    "anatomy": {
        "url": "https://github.com/obophenotype/uberon/releases/download/v2026-11-05/uberon-basic.obo",
        "file": "uberon-basic.obo", "bytes": 12161460, "sha256": "1f119822dc2dfd7acf973fa1534e692d971064caecae6b7701d3221f1810a397",
        "database": "Uberon (uberon-basic.obo)", "release": "v2026-11-05", "published": "2026-11-05",
        "note": "Latest Uberon release on 2026-12-06; the digest equals the one the release metadata publishes.",
    },
    "tissue_expression": {
        "url": "https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz",
        "file": "GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz", "bytes": 8846936, "sha256": "b951fd32aae5cad48435026e07225860596a411a75efd0519e00f330b7a98294",
        "unpacked_bytes": 22944434, "unpacked_sha256": "81b38a1a408abd3dfabc22c54a9eed24a3dcbad3dff988d887e0d45a55338bb0",
        "database": "GTEx gene median TPM", "release": "v10", "published": None,
        "note": "Listed by https://gtexportal.org/api/v2/dataset/openAccessFilesMetadata?project_id=adult-gtex: 'Median gene-level TPM by tissue.'",
    },
    "tissue_map": {
        "url": "https://gtexportal.org/api/v2/dataset/tissueSiteDetail?datasetId=gtex_v10&itemsPerPage=250",
        "file": "tissueSiteDetail_gtex_v10.json", "bytes": None, "sha256": None,
        "database": "GTEx Portal API tissueSiteDetail", "release": "gtex_v10", "published": None,
        "note": "Live API response, not a release file: no pinned checksum. 54 tissues on 2026-12-06, 52 with an UBERON identifier.",
    },
}


class PrepareError(Exception):
    """A source that could not be fetched or is not the pinned file."""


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


def cut_links(table: Path, out: Path, tested_out: Path, keep_below: float = KEEP_Q_BELOW) -> dict:
    """Copy the column line and every row whose ``q`` is a number below ``keep_below``,
    verbatim, and list every phenotype of the full file."""
    kept = rows = 0
    tested: set[str] = set()
    with gzip.open(table, "rt", encoding="utf-8", newline="") as handle, out.open("w", encoding="utf-8", newline="") as target:
        header = handle.readline().rstrip("\n")
        columns = header.split(",")
        target.write(header + "\n")
        q_at, hpo_at = columns.index("q"), columns.index("hpo_id")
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


def build(output: Path, cache: Path, *, offline: bool = False, retrieved: str | None = None, sources: dict | None = None) -> dict:
    sources = sources or SOURCES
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
    counts = cut_links(fetched["phenotype_celltype"], output / "phenomix_results.significant.csv", output / "phenomix_tested_hpo.txt")
    files["phenotype_celltype"] = entry("phenotype_celltype", "phenomix_results.significant.csv", kept_q_below=KEEP_Q_BELOW, rows_in_source=counts["rows"], rows_kept=counts["kept"])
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
    args = parser.parse_args(argv)
    try:
        if args.retrieved is not None:
            datetime.date.fromisoformat(args.retrieved)
        summary = build(args.output, args.cache, offline=args.offline, retrieved=args.retrieved)
    except (PrepareError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
