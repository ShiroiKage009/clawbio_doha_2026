#!/usr/bin/env python3
"""Record the offline capture of cellxgene-census-fetch from the live Census.

Fetches every cell of a few small cell types, in every tissue, primary or not, for a few
genes, from the pinned release, and writes into ``--out``:

- ``slice.h5ad``: the slice as the skill writes it, with the feature presence block of its
  datasets and genes in ``uns['feature_presence']``;
- ``NOTICE.md``: the data licence (CC BY 4.0), its sources and the credit of every source
  dataset;
- ``capture.json``: the query, the capture date, the package versions, the release's own
  metadata the tests compare with (census_info/summary; summary_cell_counts rows of the
  organism for categories all, cell_type and tissue_general; the var table's row count and
  the var rows of the genes), the source datasets with their citations, the documentation
  read, and the licence status.

Genes are named by symbol on the command line and resolved to Ensembl identifiers from the
release's own var table, so no identifier is typed by hand. A symbol that names more than
one feature in the release is refused.

    uv run --extra cellxgene-census-fetch python skills/cellxgene-census-fetch/validation/ccf_record_fixture.py \
        --out skills/cellxgene-census-fetch/recorded/census-2025-11-08 \
        --cell-types CL:0008024 CL:0002280 CL:0002457 --genes INS GCG SST CHGA CD207 GAPDH

Needs the network and the extra. Cost: about one minute and a few MB of transfer for the
metadata tables; the recorded slice is a few hundred kB.
"""

from __future__ import annotations

import argparse
import datetime
import importlib.util
import json
import sys
from importlib.metadata import version
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parents[1]


def _load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


DOCS_COMMIT = "2d356b05178dec539857982f6e8e3cb3ee58fd4b"
DOCS = "https://github.com/chanzuckerberg/cellxgene-census/blob/" + DOCS_COMMIT + "/docs/"
SOURCE_URLS = [
    "s3://cellxgene-census-public-us-west-2/cell-census/2025-11-08/soma/",
    "https://census.cellxgene.cziscience.com/cellxgene-census/v1/release.json",
    DOCS + "cellxgene_census_docsite_data_release_info.md",
    DOCS + "cellxgene_census_schema.md",
    DOCS + "cellxgene_census_docsite_quick_start.md",
    DOCS + "cellxgene_census_docsite_installation.md",
]
AWS_REGISTRY = "https://raw." + "githubusercontent.com/awslabs/open-data-registry/main/datasets/biohub-cellxgene-census.yaml"
README = "https://github.com/chanzuckerberg/cellxgene-census/blob/" + DOCS_COMMIT + "/README.md"
POLICY = "https://cellxgene.cziscience.com/docs/032__Contribute%20and%20Publish%20Data"
LICENCE = {
    "licence": "CC-BY-4.0",
    "url": "https://creativecommons.org/licenses/by/4.0/",
    "status": "CC BY 4.0, stated by three provider sources read 2026-12-06 (AWS Open Data registry entry, cellxgene-census README, Discover Data Submission Policy); attribution to the original data contributors required",
    "pages_read": [
        {"url": AWS_REGISTRY, "date": "2026-12-06", "finding": "License: CC-BY 4.0 (the registry entry was renamed from czi-cellxgene-census to biohub-cellxgene-census, which is why the czi- address returned 404)"},
        {"url": README, "date": "2026-12-06", "finding": "'Data in the Census are available for re-use under the CC-BY license.' (linking https://creativecommons.org/licenses/by/4.0/); the repository's code is MIT"},
        {"url": POLICY, "date": "2026-12-06", "finding": "Data Submission Policy, the contributor's statement: 'anyone will be able to access it subject to a CC-BY 4.0 license, meaning they can download, share, and use the data without restriction beyond providing attribution to the original data contributor(s)'; no last-updated date shown"},
        {"url": "https://chanzuckerberg.github.io/cellxgene-census/", "date": "2026-12-06", "finding": "no licence wording; citation guidelines only"},
        {"url": "https://chanzuckerberg.github.io/cellxgene-census/cellxgene_census_aws_open_data.html", "date": "2026-12-06", "finding": "no licence wording"},
        {"url": "https://chanzuckerberg.github.io/cellxgene-census/cellxgene_census_docsite_FAQ.html", "date": "2026-12-06", "finding": "no licence wording"},
        {"url": "https://registry.opendata.aws/czi-cellxgene-census/", "date": "2026-12-06", "finding": "HTTP 404; the registry's License field could not be read"},
        {"url": "https://cellxgene.cziscience.com/docs/01__CellxGene", "date": "2026-12-06", "finding": "no licence wording"},
        {"url": "https://cellxgene.cziscience.com/docs/03__Download%20Published%20Data", "date": "2026-12-06", "finding": "no licence wording"},
        {"url": "https://cellxgene.cziscience.com/docs/08__Cite%20cellxgene%20in%20your%20publications", "date": "2026-12-06", "finding": "citation entries only"},
        {"url": "https://cellxgene.cziscience.com/tos", "date": "2026-12-06", "finding": "Terms of Use, last updated 15 December 2025: 'The datasets made available in the service are publicly available and should not be personally identifiable.'; 'You further agree not to attempt to re-identify any individual from the datasets provided on the Site.'; no licence named"},
        {"url": "https://github.com/chanzuckerberg/cellxgene-census/blob/" + DOCS_COMMIT + "/LICENSE", "date": "2026-12-06", "finding": "MIT, for the code of the cellxgene-census repository, not the data"},
    ],
}


def notice_text(capture: dict) -> str:
    """NOTICE.md of a capture: the licence, its sources, the credit, every source dataset's
    citation string and collection DOI as capture.json holds them, and how the subset was made."""
    rel = capture["release"]
    n_cells = sum(rel["cell_types"][t]["total_cell_count"] for t in capture["covered"]["cell_types"])
    n_genes = len(capture["covered"]["genes"])
    lines = [
        "# Notice: recorded CELLxGENE Census capture",
        "",
        f"The files in this folder (`slice.h5ad`, `capture.json`) hold data from **CZ CELLxGENE Discover Census, release {rel['census_version']}** "
        f"(LTS; Census schema {rel['summary']['census_schema_version']}), curated and distributed by CZ CELLxGENE Discover.",
        "",
        "## Licence",
        "",
        f"The data are licensed under **CC BY 4.0** ({LICENCE['url']}). Re-use requires attribution to the original data contributors, given below.",
        "",
        "Sources, read 2026-12-06:",
        "",
        f"- AWS Open Data registry entry, {AWS_REGISTRY}: `License: CC-BY 4.0`.",
        f"- cellxgene-census README, {README}: \"Data in the Census are available for re-use under the CC-BY license.\" (The repository's code is MIT.)",
        f"- CZ CELLxGENE Discover Data Submission Policy, {POLICY}: \"anyone will be able to access it subject to a CC-BY 4.0 license, meaning they can download, share, and use the data without restriction beyond providing attribution to the original data contributor(s)\".",
        "",
        "## Source datasets",
        "",
        "Each citation string is the `citation` field of the release's `census_info/datasets` table, copied into `capture.json`.",
        "",
    ]
    for d in sorted(capture["datasets"], key=lambda x: x["dataset_id"]):
        lines += [
            f"### {d['dataset_title']}",
            "",
            f"- Collection: {d['collection_name']}; DOI {d['collection_doi']}",
            f"- Dataset {d['dataset_id']}, version {d['dataset_version_id']}",
            f"- Citation: {d['citation']}",
            "",
        ]
    lines += [
        "## Changes",
        "",
        f"This is a modified subset: {n_cells} cells x {n_genes} genes of the release. It was fetched on {capture['captured']} by "
        f"`{capture['recorder']}` with `cellxgene_census.get_anndata` (cellxgene-census {capture['packages']['cellxgene-census']}), "
        f"filtered to every cell of cell types {', '.join(capture['covered']['cell_types'])} (any tissue, primary and duplicate cells) and "
        f"genes {', '.join(g + ' (' + rel['genes'][g]['feature_name'] + ')' for g in capture['covered']['genes'])}. "
        "The raw counts were kept as float32; cell and gene metadata were cut to the columns of `ccf_defaults.json` and stored as plain strings; "
        "cells were ordered by `soma_joinid` and genes by `feature_id`; the feature presence matrix was cut to the slice's datasets and genes "
        "(`uns['feature_presence']`). `capture.json` adds rows of the release's own metadata tables.",
        "",
    ]
    return "\n".join(lines)


def refresh_notice(out: Path) -> None:
    """Update the licence block of an existing capture and write its NOTICE.md; no network."""
    path = out / "capture.json"
    capture = json.loads(path.read_text(encoding="utf-8"))
    capture["licence"] = LICENCE
    path.write_text(json.dumps(capture, indent=1, ensure_ascii=False, sort_keys=True) + "\n", encoding="utf-8")
    (out / "NOTICE.md").write_text(notice_text(capture), encoding="utf-8")


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--cell-types", nargs="+")
    p.add_argument("--genes", nargs="+", help="gene symbols, resolved in the release's var table")
    p.add_argument("--organism", default="Homo sapiens")
    p.add_argument("--notice-only", action="store_true", help="rewrite the licence block and NOTICE.md of an existing capture; no network")
    args = p.parse_args()
    if args.notice_only:
        refresh_notice(args.out)
        print(f"wrote {args.out / 'NOTICE.md'}")
        return 0
    if not args.cell_types or not args.genes:
        p.error("--cell-types and --genes are required to record")

    import cellxgene_census

    ccf = _load("cellxgene_census_fetch")
    sources = _load("ccf_sources")
    cq = _load("ccf_query")
    cfg = ccf.load_defaults(None)
    key = cq.organism_key(args.organism)
    captured = datetime.date.today().isoformat()

    with cellxgene_census.open_soma(census_version=cfg["census_version"]) as census:
        var = census["census_data"][key].ms["RNA"].var.read(column_names=["feature_id", "feature_name"]).concat().to_pandas()
        gene_ids = []
        for symbol in args.genes:
            hits = var[var["feature_name"].astype(str) == symbol]
            if len(hits) != 1:
                raise SystemExit(f"{symbol}: {len(hits)} features of that name in the release; give another symbol")
            gene_ids.append(str(hits["feature_id"].iloc[0]))
        counts = census["census_info"]["summary_cell_counts"].read(value_filter="category == 'cell_type'").concat().to_pandas()
    other = {}
    own = set(counts.loc[counts["organism"].astype(str) == key, "ontology_term_id"].astype(str))
    for _, r in counts[counts["organism"].astype(str) != key].sort_values(["ontology_term_id", "organism"]).iterrows():
        term = str(r["ontology_term_id"])
        if term not in own and term not in other:
            other[term] = {"organism": str(r["organism"]), "label": str(r["label"])}

    query = cq.normalise_query({"organism": args.organism, "cell_types": args.cell_types, "tissues": [], "genes": gene_ids, "primary_only": False}, cfg)
    result = sources.fetch_live(query, cfg, retrieved=captured, allow_large=False)
    # the full release tables for the organism, so a replay can label and count any term
    with cellxgene_census.open_soma(census_version=cfg["census_version"]) as census:
        all_counts = census["census_info"]["summary_cell_counts"].read(
            value_filter=f"organism == '{key}' and category in ['all', 'cell_type', 'tissue_general']"
        ).concat().to_pandas()
    release = dict(result.release)
    release["cell_types"] = sources._summary_terms(all_counts, "cell_type")
    release["tissues"] = sources._summary_terms(all_counts, "tissue_general")
    release["tissue_category"] = "tissue_general"
    release["other_organism_terms"] = {t: other[t] for t in sorted(other)}

    args.out.mkdir(parents=True, exist_ok=True)
    ccf.write_slice(result.adata, result.presence, args.out / "slice.h5ad", cfg["census_version"])
    capture = {
        "about": "Recorded capture of the CZ CELLxGENE Census for the offline tests and the demo of cellxgene-census-fetch: every cell of the covered cell types, in every tissue, primary or not, for the covered genes, read from the pinned release, with the release metadata it is checked against.",
        "captured": captured,
        "recorder": "skills/cellxgene-census-fetch/validation/ccf_record_fixture.py",
        "command": ["--out", args.out.name, "--cell-types", *args.cell_types, "--genes", *args.genes, "--organism", args.organism],
        "packages": {name: version(name) for name in ("cellxgene-census", "tiledbsoma", "anndata")},
        "query": {"organism": args.organism, "cell_types": [t["id"] for t in query["cell_types"]], "tissues": [], "genes": gene_ids, "gene_symbols": args.genes, "primary_only": False},
        "filter": {"obs_value_filter": result.obs_filter, "var_value_filter": result.var_filter},
        "covered": {"cell_types": [t["id"] for t in query["cell_types"]], "genes": sorted(gene_ids)},
        "source_urls": SOURCE_URLS,
        "licence": LICENCE,
        "release": release,
        "datasets": result.datasets,
    }
    (args.out / "capture.json").write_text(json.dumps(capture, indent=1, ensure_ascii=False, sort_keys=True) + "\n", encoding="utf-8")
    (args.out / "NOTICE.md").write_text(notice_text(capture), encoding="utf-8")
    print(f"recorded {result.adata.n_obs} cells x {result.adata.n_vars} genes from {len(result.datasets)} datasets into {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
