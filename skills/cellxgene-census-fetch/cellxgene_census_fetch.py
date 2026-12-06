#!/usr/bin/env python3
"""cellxgene-census-fetch: fetch a single-cell expression slice (cell types, tissues,
genes) from the CZ CELLxGENE Census at a pinned release, and write it as an AnnData file
with its atlas-slice/1.0 manifest.

    python cellxgene_census_fetch.py --input query.json --output out/            # live
    python cellxgene_census_fetch.py --input query.json --recorded DIR --output out/
    python cellxgene_census_fetch.py --demo --output out/                         # offline

Outputs: atlas_slice.h5ad, atlas_slice.json (contract atlas-slice/1.0), report.md,
result.json and reproducibility/. An empty match writes an empty slice (n_cells 0, not
assessable); a failed fetch writes report.md and result.json with status 'failed' and no
slice. See SKILL.md.
"""

from __future__ import annotations

import argparse
import datetime
import importlib.util
import json
import sys
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
SKILL_NAME = "cellxgene-census-fetch"
SCHEMA_DIR = SKILL_DIR / "schemas"
DEFAULTS_FILE = SKILL_DIR / "ccf_defaults.json"
SLICE_FILE = "atlas_slice.h5ad"
MANIFEST_FILE = "atlas_slice.json"
CENSUS_NAMESPACE = "s3://cellxgene-census-public-us-west-2"
SOURCE_NAME = "CZ CELLxGENE Discover Census"
DISCLAIMER = (
    "ClawBio is a research and educational tool. It is not a medical device and does not "
    "provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
)
LICENCE_NOTE = (
    "Census data are licensed under CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/): the AWS Open Data "
    "registry entry biohub-cellxgene-census says \"License: CC-BY 4.0\", the cellxgene-census README says "
    "\"Data in the Census are available for re-use under the CC-BY license.\", and the CZ CELLxGENE Discover Data "
    "Submission Policy allows use \"without restriction beyond providing attribution to the original data "
    "contributor(s)\" (all read 2026-12-06). Give attribution: cite the source datasets the report lists, with their "
    "collection DOIs, and CZ CELLxGENE Discover Census at the release above. The CELLxGENE Terms of Use "
    "(cellxgene.cziscience.com/tos, last updated 15 December 2025) add: \"You further agree not to attempt to "
    "re-identify any individual from the datasets provided on the Site.\""
)

try:
    from clawbio.common.report import Dataset, skill_version, write_result_json
    from clawbio.common.reproducibility import ReproCommand, ReproPath, write_checksums, write_environment_yml, write_portable_commands_sh
except ImportError:  # run from a checkout without the package installed
    sys.path.insert(0, str(SKILL_DIR.parents[1]))
    from clawbio.common.report import Dataset, skill_version, write_result_json
    from clawbio.common.reproducibility import ReproCommand, ReproPath, write_checksums, write_environment_yml, write_portable_commands_sh


def _load_sibling(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


cio = _load_sibling("ccf_contract_io")
cq = _load_sibling("ccf_query")
sources = _load_sibling("ccf_sources")
VERSION = skill_version(__file__)


class UsageError(ValueError):
    """Bad arguments, query or configuration: exit 2, nothing written."""


# ---------------------------------------------------------------------- configuration


def load_defaults(config: Path | None = None) -> dict:
    raw = json.loads(DEFAULTS_FILE.read_text(encoding="utf-8"))
    cfg = {k: v["value"] for k, v in raw.items() if not k.startswith("_")}
    if config is not None:
        try:
            override = json.loads(Path(config).read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as error:
            raise UsageError(f"--config: {error}") from error
        if not isinstance(override, dict):
            raise UsageError("--config must hold a JSON object {name: value}")
        unknown = sorted(set(override) - set(cfg))
        if unknown:
            raise UsageError(f"--config: unknown settings {', '.join(unknown)}")
        cfg.update(override)
    if cfg["x_layer"] not in ("raw", "normalized"):
        raise UsageError("x_layer must be 'raw' or 'normalized'")
    if cfg["tissue_match_column"] not in ("tissue_general_ontology_term_id", "tissue_ontology_term_id"):
        raise UsageError("tissue_match_column must be tissue_general_ontology_term_id or tissue_ontology_term_id")
    for column in ("cell_type_ontology_term_id", "cell_type", "dataset_id", "donor_id", "is_primary_data", cfg["tissue_match_column"]):
        if column not in cfg["obs_columns"]:
            raise UsageError(f"obs_columns must include {column}")
    for column in ("feature_id", "feature_name"):
        if column not in cfg["var_columns"]:
            raise UsageError(f"var_columns must include {column}")
    return cfg


def read_query(path: Path, cfg: dict) -> dict:
    try:
        raw = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        raise UsageError(f"query file {Path(path).name}: {error}") from error
    try:
        return cq.normalise_query(raw, {"organism": cfg["organism"], "primary_only": cfg["primary_only"]})
    except cq.QueryError as error:
        raise UsageError(f"query file {Path(path).name}: {error}") from error


# ---------------------------------------------------------------------- outputs


def _labelled(terms: list[dict], release_terms: dict, what: str, warnings: list[str]) -> list[dict]:
    out = []
    for t in terms:
        rel = release_terms.get(t["id"])
        if rel is not None:
            if t["label"] is not None and t["label"] != rel["label"]:
                warnings.append(f"{what} {t['id']}: the query says {t['label']!r}, the release {rel['label']!r}; the release's label is written")
            out.append({"id": t["id"], "label": rel["label"]})
        else:
            warnings.append(f"{what} {t['id']} is not listed in the release's summary for this organism: no cells")
            out.append({"id": t["id"], "label": t["label"] or t["id"]})
    return out


def _tissue_roles(tissue_column: str) -> dict:
    label = "tissue_general" if tissue_column.startswith("tissue_general") else "tissue"
    return {"tissue_id": tissue_column, "tissue_label": label}


def write_slice(adata, presence, path: Path, version: str) -> None:
    adata = adata.copy()
    adata.uns = {"census_version": version}
    if presence is not None:
        adata.uns["feature_presence"] = presence.astype(bool)
    adata.write_h5ad(path)


def build_manifest(query: dict, result, cfg: dict, warnings: list[str], slice_path: Path) -> dict:
    adata = result.adata
    tissue_column = cfg["tissue_match_column"]
    obs_roles = {"cell_type_id": "cell_type_ontology_term_id", "cell_type_label": "cell_type", **_tissue_roles(tissue_column), "dataset_id": "dataset_id", "donor_id": "donor_id"}
    filter_text = f"obs_value_filter: {result.obs_filter}" + (f"; var_value_filter: {result.var_filter}" if result.var_filter else "")
    return {
        "contract": "atlas-slice/1.0",
        "source": {"name": SOURCE_NAME, "release": result.release["census_version"], "schema_version": result.release["summary"].get("census_schema_version"), "retrieved": result.retrieved},
        "organism": query["organism"],
        "query": {
            "cell_types": _labelled(query["cell_types"], result.release["cell_types"], "cell type", warnings),
            "tissues": _labelled(query["tissues"], result.release["tissues"], "tissue", warnings),
            "genes": query["genes"],
            "filter": filter_text,
        },
        "file": {"path": SLICE_FILE, "format": "h5ad", "sha256": cio.sha256_of(slice_path), "bytes": slice_path.stat().st_size},
        "n_cells": int(adata.n_obs),
        "n_genes": int(adata.n_vars),
        "matrix": "raw_counts" if cfg["x_layer"] == "raw" else "normalized",
        "obs_columns": obs_roles,
        "var_columns": {"ensembl_gene_id": "feature_id", "gene_symbol": "feature_name"},
        "cell_counts": cq.cell_counts(adata, query),
        "producer": {"skill": SKILL_NAME, "version": VERSION},
    }


def _fmt_fraction(row: dict) -> str:
    if row["status"] != "measured":
        return f"not assessable ({row['reason'].replace('_', ' ')})"
    return f"{row['n_cells_nonzero']} of {row['n_cells_measured']} ({row['fraction_nonzero']:.1%})"


def render_report(summary: dict, data: dict) -> str:
    lines = ["# CELLxGENE Census slice", ""]
    rel = data.get("release") or {}
    lines += [
        f"- **Release:** {SOURCE_NAME} {rel.get('census_version', 'unknown')} (Census schema {rel.get('summary', {}).get('census_schema_version', 'unknown')}, "
        f"dataset schema {rel.get('summary', {}).get('dataset_schema_version', 'unknown')})",
        f"- **Source:** {summary['source_kind']}" + (" (recorded capture of the release, replayed offline)" if summary["source_kind"] == "recorded" else ""),
        f"- **Retrieved:** {summary.get('retrieved') or 'not retrieved'}",
        f"- **Status:** {summary['status']}" + ("" if summary.get("assessable", True) else " (not assessable)"),
    ]
    if summary.get("reason"):
        lines.append(f"- **Reason:** {summary['reason']}")
    query = data.get("query") or {}
    if query:
        lines += ["", "## Query", "", f"- Organism: {query.get('organism')}", f"- Primary cells only: {query.get('primary_only')}",
                  f"- Tissues: {', '.join(t['id'] for t in query.get('tissues', [])) or 'any'}",
                  f"- Genes: {', '.join(query['genes']) if query.get('genes') else 'every gene'}"]
    if data.get("filter"):
        lines += ["", f"Filter sent: `{data['filter']}`"]
    est = summary.get("estimate")
    if est:
        bound = "at most " if est["cells_is_upper_bound"] else ""
        lines += ["", "## Size", "", f"Estimated from the release's own cell counts before the fetch: {bound}{est['cells']:,} cells x {est['genes']:,} genes, "
                  f"about {est['bytes'] / 1e6:,.2f} MB in memory (limit {est['limit_cells']:,} cells)."
                  + (" **Above the limit: a fetch needs --allow-large.**" if est.get("exceeds_limit") else "")]
    counts = data.get("cell_counts")
    if counts:
        lines += ["", "## Cells per requested cell type", "", "| Cell type | Label | Cells in slice | Release, all cells | Release, primary cells |", "|---|---|---:|---:|---:|"]
        for row in counts:
            lines.append(f"| {row['cell_type_id']} | {row['label']} | {row['n_cells']:,} | {row['release_total']:,} | {row['release_unique']:,} |")
        if summary.get("release_disagreements"):
            lines += ["", "**The slice disagrees with the release's counts:**", ""] + [f"- {p}" for p in summary["release_disagreements"]]
        elif summary["status"] in ("slice", "empty"):
            lines += ["", "The slice's cells per type agree with the release's own counts" + (" (at most those counts, with a tissue filter)." if query.get("tissues") else ".")]
    genes = data.get("gene_summary")
    if genes:
        symbols = data.get("gene_symbols", {})
        lines += ["", "## Cells with counts above zero, per cell type and gene", "",
                  "Counted among cells whose dataset measured the gene (Census feature presence matrix). Descriptive only: no enrichment, no call of expressed or not expressed.", "",
                  "| Cell type | Gene | Symbol | Cells with counts > 0 |", "|---|---|---|---|"]
        for row in genes:
            lines.append(f"| {row['cell_type_id']} | {row['ensembl_gene_id']} | {symbols.get(row['ensembl_gene_id'], '')} | {_fmt_fraction(row)} |")
    absent = data.get("genes_not_in_release")
    if absent:
        lines += ["", f"Genes not in the release: {', '.join(absent)}."]
    if summary.get("warnings"):
        lines += ["", "## Warnings", ""] + [f"- {w}" for w in summary["warnings"]]
    if data.get("datasets"):
        lines += ["", "## Source datasets", "", "| Dataset | Title | Collection DOI |", "|---|---|---|"]
        for d in data["datasets"]:
            lines.append(f"| {d['dataset_id']} | {d.get('dataset_title', '')} | {d.get('collection_doi', '')} |")
    lines += ["", "## Data licence", "", LICENCE_NOTE, "", "---", "", f"*{DISCLAIMER}*", ""]
    return "\n".join(lines)


def _reproducibility(output_dir: Path, args: list) -> None:
    write_portable_commands_sh(
        output_dir,
        ReproCommand(script_path=Path("skills") / SKILL_NAME / "cellxgene_census_fetch.py", args=args, comment=f"{SKILL_NAME} {VERSION}"),
        repo_root=SKILL_DIR.parents[1],
    )
    write_environment_yml(output_dir, f"clawbio-{SKILL_NAME}", ["anndata>=0.13", "jsonschema>=4.26.0", "cellxgene-census>=1.17.0,<1.18", "tiledbsoma>=1.15.3,<2.3"])
    files = sorted(p for p in output_dir.rglob("*") if p.is_file() and p.name != "checksums.sha256")
    write_checksums(files, output_dir, anchor=output_dir)


def _finish(output_dir: Path, summary: dict, data: dict, query_path: Path, record: list, datasets: list) -> None:
    (output_dir / "report.md").write_text(render_report(summary, data), encoding="utf-8")
    write_result_json(output_dir, SKILL_NAME, VERSION, summary, data, input_checksum=cio.sha256_of(query_path), datasets=datasets,
                      status=summary["status"], ok=summary["status"] != "failed")
    _reproducibility(output_dir, record)


def run(output_dir: Path, query_path: Path, cfg: dict, *, recorded: Path | None, allow_large: bool, estimate_only: bool, record: list) -> dict:
    query = read_query(query_path, cfg)
    output_dir = Path(output_dir)
    if output_dir.exists() and any(output_dir.iterdir()):
        raise UsageError(f"output folder {output_dir.name} is not empty; give a new folder")
    query_record = {"organism": query["organism"], "primary_only": query["primary_only"], "tissues": query["tissues"], "genes": query["genes"]}
    release_dataset = [Dataset(CENSUS_NAMESPACE, f"cell-census/{cfg['census_version']}/soma", cfg["census_version"])]
    try:
        if recorded is not None:
            result = sources.load_recorded(recorded, query, cfg, allow_large=allow_large, estimate_only=estimate_only)
        else:
            result = sources.fetch_live(query, cfg, retrieved=datetime.date.today().isoformat(), allow_large=allow_large, estimate_only=estimate_only)
    except sources.ReplayError as error:
        raise UsageError(str(error)) from error
    except sources.SizeError as error:
        raise UsageError(str(error)) from error
    except sources.FetchError as error:
        output_dir.mkdir(parents=True, exist_ok=True)
        summary = {"status": "failed", "assessable": False, "reason": str(error), "source_kind": "recorded" if recorded else "live", "retrieved": None,
                   "n_cells": None, "n_genes": None, "release_disagreements": [], "warnings": []}
        data = {"query": query_record, "release": {"census_version": cfg["census_version"]}, "gene_summary": [], "cell_counts": []}
        _finish(output_dir, summary, data, query_path, record, release_dataset)
        return summary

    output_dir.mkdir(parents=True, exist_ok=True)
    warnings = list(result.warnings)
    data = {"query": query_record, "release": result.release, "filter": f"obs_value_filter: {result.obs_filter}" + (f"; var_value_filter: {result.var_filter}" if result.var_filter else "")}
    if estimate_only:
        summary = {"status": "estimate", "assessable": False, "reason": "estimate only: no slice was fetched", "source_kind": result.source_kind, "retrieved": result.retrieved,
                   "estimate": result.estimate, "n_cells": None, "n_genes": None, "release_disagreements": [], "warnings": warnings}
        data.update({"gene_summary": [], "cell_counts": []})
        _finish(output_dir, summary, data, query_path, record, release_dataset)
        return summary

    slice_path = output_dir / SLICE_FILE
    write_slice(result.adata, result.presence, slice_path, cfg["census_version"])
    manifest = build_manifest(query, result, cfg, warnings, slice_path)
    (output_dir / MANIFEST_FILE).write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    problems = cio.check_atlas_slice(output_dir / MANIFEST_FILE, SCHEMA_DIR)
    if problems:
        raise RuntimeError(f"the manifest written breaks atlas-slice/1.0: {problems}")

    counts = manifest["cell_counts"]
    labels = {t["id"]: t["label"] for t in manifest["query"]["cell_types"]}
    disagreements = cq.release_disagreements(counts, query, result.release["cell_types"])
    gene_rows = []
    n_genes_for_summary = len(query["genes"]) if query["genes"] is not None else result.adata.n_vars
    if n_genes_for_summary <= cfg["max_summary_genes"]:
        gene_rows = cq.gene_summary(result.adata, query, result.presence)
    else:
        warnings.append(f"{n_genes_for_summary:,} genes: the per cell type and gene table is left out (max_summary_genes {cfg['max_summary_genes']})")
    genes_absent = sorted(g for g, f in result.release.get("genes", {}).items() if not f.get("in_release", True))
    status = "slice" if manifest["n_cells"] > 0 else "empty"
    reason = None
    if status == "empty":
        where = f" in tissues {', '.join(t['id'] for t in query['tissues'])}" if query["tissues"] else ""
        reason = (f"no cell of the requested cell types{where} in Census {cfg['census_version']} for {query['organism']}"
                  f"{' among primary cells' if query['primary_only'] else ''}: n_cells 0, which a reader treats as not assessable")
    if disagreements:
        warnings.append("the slice disagrees with the release's own cell counts; do not use it before the cause is found")
    rel_types = result.release["cell_types"]
    data.update({
        "cell_counts": [{**row, "label": labels[row["cell_type_id"]], "release_total": rel_types.get(row["cell_type_id"], {}).get("total_cell_count", 0),
                         "release_unique": rel_types.get(row["cell_type_id"], {}).get("unique_cell_count", 0)} for row in counts],
        "gene_summary": gene_rows,
        "gene_symbols": {g: str(s) for g, s in zip(result.adata.var["feature_id"], result.adata.var["feature_name"])},
        "genes_not_in_release": genes_absent,
        "datasets": result.datasets,
        "manifest": MANIFEST_FILE,
        "slice": SLICE_FILE,
        "licence": LICENCE_NOTE,
    })
    data["release"] = {k: v for k, v in result.release.items() if k not in ("cell_types", "tissues")}
    data["release"]["requested_terms"] = {t["id"]: rel_types[t["id"]] for t in query["cell_types"] if t["id"] in rel_types}
    summary = {
        "status": status,
        "assessable": status == "slice",
        "reason": reason,
        "source_kind": result.source_kind,
        "retrieved": result.retrieved,
        "census_version": cfg["census_version"],
        "n_cells": manifest["n_cells"],
        "n_genes": manifest["n_genes"],
        "estimate": result.estimate,
        "release_disagreements": disagreements,
        "warnings": warnings,
    }
    _finish(output_dir, summary, data, query_path, record, release_dataset)
    return summary


# ---------------------------------------------------------------------- CLI


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Fetch a single-cell expression slice from the CZ CELLxGENE Census at a pinned release (atlas-slice/1.0).")
    p.add_argument("--input", type=Path, help="query file (JSON): cell_types, tissues, genes, organism, primary_only")
    p.add_argument("--output", type=Path, help="output folder (new or empty)")
    p.add_argument("--demo", action="store_true", help="replay the demo query from the bundled recorded capture; no network")
    p.add_argument("--recorded", type=Path, default=None, help="replay from a recorded capture folder (capture.json, slice.h5ad) instead of the live Census")
    p.add_argument("--config", type=Path, default=None, help="JSON file of {name: value} overriding ccf_defaults.json")
    p.add_argument("--allow-large", action="store_true", help="fetch even when the estimate exceeds max_cells")
    p.add_argument("--estimate-only", action="store_true", help="read the release's metadata and report the size of the fetch; fetch no slice")
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if not args.output:
            raise UsageError("--output is required")
        cfg = load_defaults(args.config)
        if args.demo:
            query_path = SKILL_DIR / cfg["demo_query"]
            recorded = SKILL_DIR / cfg["recorded_dir"]
            record = ["--demo"]
        else:
            if not args.input:
                raise UsageError("give --input <query.json>, or --demo")
            query_path, recorded = args.input, args.recorded
            record = ["--input", ReproPath(Path(args.input).resolve())]
            if recorded is not None:
                record += ["--recorded", ReproPath(Path(recorded).resolve())]
        if args.config is not None:
            record += ["--config", ReproPath(Path(args.config).resolve())]
        if args.allow_large:
            record.append("--allow-large")
        if args.estimate_only:
            record.append("--estimate-only")
        record += ["--output", ReproPath(args.output, anchor="output_dir")]
        summary = run(args.output, query_path, cfg, recorded=recorded, allow_large=args.allow_large, estimate_only=args.estimate_only, record=record)
    except UsageError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    if summary["status"] == "failed":
        print(f"not assessable: {summary['reason']}", file=sys.stderr)
        return 1
    if summary["status"] == "estimate":
        e = summary["estimate"]
        print(f"estimate: {'at most ' if e['cells_is_upper_bound'] else ''}{e['cells']:,} cells x {e['genes']:,} genes, about {e['bytes'] / 1e6:,.2f} MB; in {args.output}")
        return 0
    print(f"wrote {summary['n_cells']:,} cells x {summary['n_genes']:,} genes ({summary['status']}) from Census {summary['census_version']} ({summary['source_kind']}) to {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
