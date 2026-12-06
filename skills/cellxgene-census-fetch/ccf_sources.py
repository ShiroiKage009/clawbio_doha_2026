"""Where a slice comes from: the CZ CELLxGENE Census itself (``fetch_live``), or a recorded
capture of it (``load_recorded``). Both return a ``SliceResult`` of the same shape, so the
writer does not know which one ran.

The live path needs the ``cellxgene-census-fetch`` extra and imports the Census package
only when it runs. The API calls are those of the Census documentation (commit 2d356b05 of
chanzuckerberg/cellxgene-census, read 2026-12-06): ``open_soma(census_version=...)``,
``get_anndata(census, organism, measurement_name, X_name, obs_value_filter,
var_value_filter, column_names)``, ``get_presence_matrix(census, organism,
measurement_name)``, ``get_census_version_description``; and the tables
``census_info/summary``, ``census_info/summary_cell_counts``, ``census_info/organisms``,
``census_info/datasets`` and ``census_data/<organism>/ms/RNA/var`` of Census schema 2.4.0.
"""

from __future__ import annotations

import importlib.util
import json
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import scipy.sparse as sp

SKILL_DIR = Path(__file__).resolve().parent


def _load_sibling(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


cq = _load_sibling("ccf_query")

DATASET_FIELDS = ("dataset_id", "dataset_version_id", "dataset_title", "collection_id", "collection_name", "collection_doi", "citation", "dataset_total_cell_count")
_KEY = re.compile(r"^[a-z][a-z_]*$")


class FetchError(RuntimeError):
    """The source could not answer: the slice is not assessable."""


class ReplayError(ValueError):
    """The recorded capture cannot answer this query or configuration."""


class SizeError(ValueError):
    """The fetch would exceed the configured size; carries the estimate."""

    def __init__(self, message: str, estimate: dict):
        super().__init__(message)
        self.estimate = estimate


@dataclass
class SliceResult:
    source_kind: str
    retrieved: str
    release: dict
    obs_filter: str
    var_filter: str | None
    estimate: dict
    adata: Any = None
    presence: pd.DataFrame | None = None
    datasets: list[dict] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)


def tissue_category(tissue_column: str) -> str:
    """The summary_cell_counts category that matches the tissue column the query filters on."""
    return "tissue_general" if tissue_column.startswith("tissue_general") else "tissue"


def size_check(query: dict, release: dict, cfg: dict, allow_large: bool, estimate_only: bool = False) -> dict:
    """The size of a fetch from the release's own counts: matrix (cells x genes x non-zero
    fraction x bytes per value) plus cell metadata (cells x bytes per cell). Raises SizeError
    above the limit unless allow_large; an estimate-only run never raises, it reports."""
    est = cq.estimate(query, release["cell_types"], release["n_var"], cfg["estimate_nonzero_fraction"], cfg["estimate_bytes_per_nonzero"])
    est["bytes_matrix"] = est["bytes"]
    est["bytes"] = est["bytes_matrix"] + est["cells"] * cfg["estimate_bytes_per_cell_obs"]
    limit = cfg["max_cells_all_genes"] if query["genes"] is None else cfg["max_cells"]
    est["limit_cells"] = limit
    est["exceeds_limit"] = est["cells"] > limit
    if est["exceeds_limit"] and not allow_large and not estimate_only:
        bound = "at most " if est["cells_is_upper_bound"] else ""
        raise SizeError(
            f"the query would fetch {bound}{est['cells']:,} cells x {est['genes']:,} genes (about {est['bytes'] / 1e6:,.1f} MB in memory by the estimate), "
            f"above the limit of {limit:,} cells; narrow the query or pass --allow-large",
            est,
        )
    return est


def _plain(df: pd.DataFrame) -> pd.DataFrame:
    """Categorical and object columns as plain strings, so the file holds no category list of
    the whole release and its bytes do not depend on how the library typed them."""
    out = df.copy()
    for column in out.columns:
        series = out[column]
        if isinstance(series.dtype, pd.CategoricalDtype) or series.dtype == object or pd.api.types.is_string_dtype(series):
            out[column] = series.astype(str).astype(object)
    return out


def standardise(adata, obs_columns: list[str], var_columns: list[str]):
    """The slice as this skill writes it: obs indexed by soma_joinid (as text) in that order,
    var indexed by feature_id in feature_id order, X a float32 CSR matrix."""
    import anndata as ad

    obs = adata.obs.copy()
    if "soma_joinid" in obs.columns:
        obs.index = obs["soma_joinid"].astype("int64").astype(str)
    obs = _plain(obs[[c for c in obs_columns if c in obs.columns]])
    var = adata.var.copy()
    var.index = var["feature_id"].astype(str)
    var = _plain(var[[c for c in var_columns if c in var.columns]])
    X = adata.X
    X = sp.csr_matrix(X, dtype=np.float32) if not sp.issparse(X) else X.tocsr().astype(np.float32)
    X.sort_indices()
    obs.index.name = None
    var.index.name = None
    out = ad.AnnData(X=X, obs=obs, var=var)
    cell_order = cq._sort_key(out.obs_names)
    gene_order = np.argsort(np.asarray(out.var_names, dtype=str), kind="stable")
    return out[cell_order][:, gene_order].copy()


# ---------------------------------------------------------------------- live


def fetch_live(query: dict, cfg: dict, *, retrieved: str, allow_large: bool = False, estimate_only: bool = False) -> SliceResult:
    try:
        import cellxgene_census
    except ImportError as error:
        raise FetchError(
            "the live Census needs the optional packages of this skill: uv sync --extra cellxgene-census-fetch "
            f"(cellxgene-census 1.17.x, Python below 3.13); import failed: {error}"
        ) from error

    version = cfg["census_version"]
    key = cq.organism_key(query["organism"])
    if not _KEY.match(key):
        raise FetchError(f"organism {query['organism']!r} does not give a Census organism key")
    tissue_column = cfg["tissue_match_column"]
    try:
        description = cellxgene_census.get_census_version_description(version)
        census = cellxgene_census.open_soma(census_version=version)
    except Exception as error:  # noqa: BLE001 - any failure to open the release is a failed fetch
        raise FetchError(f"the Census release {version} could not be opened: {error}") from error
    try:
        with census:
            summary = {r["label"]: str(r["value"]) for r in census["census_info"]["summary"].read().concat().to_pylist()}
            if summary.get("census_build_date") != version:
                raise FetchError(f"the release opened reports build date {summary.get('census_build_date')}, not {version}")
            if summary.get("census_schema_version") != cfg["census_schema_version"]:
                raise FetchError(f"release {version} has Census schema {summary.get('census_schema_version')}, the configuration expects {cfg['census_schema_version']}")
            organisms = census["census_info"]["organisms"].read().concat().to_pandas()
            match = organisms[organisms["organism_label"] == query["organism"]]
            if match.empty or match["organism"].iloc[0] != key:
                raise FetchError(f"organism {query['organism']!r} is not in release {version} (organisms: {', '.join(organisms['organism_label'])})")
            category = tissue_category(tissue_column)
            counts = census["census_info"]["summary_cell_counts"].read(
                value_filter=f"organism == '{key}' and category in ['all', 'cell_type', '{category}']"
            ).concat().to_pandas()
            release = {
                "census_version": version,
                "summary": summary,
                "soma_uri": description.get("soma", {}).get("uri"),
                "organism": query["organism"],
                "organism_all": _all_row(counts),
                "cell_types": _summary_terms(counts, "cell_type"),
                "tissues": _summary_terms(counts, category),
                "tissue_category": category,
            }
            var = census["census_data"][key].ms["RNA"].var.read(column_names=["soma_joinid", "feature_id", "feature_name", "nnz", "n_measured_obs"]).concat().to_pandas()
            release["n_var"] = int(len(var))
            release["genes"] = _gene_facts(var, query["genes"])
            est = size_check(query, release, cfg, allow_large, estimate_only)
            result = SliceResult("live", retrieved, release, cq.obs_filter(query, tissue_column), cq.var_filter(query), est)
            if estimate_only:
                return result
            obs_cols = list(dict.fromkeys(["soma_joinid", *cfg["obs_columns"]]))
            var_cols = list(dict.fromkeys(["soma_joinid", *cfg["var_columns"]]))
            # obs_column_names / var_column_names: the quick start's column_names is deprecated in
            # cellxgene-census 1.17.0 (FutureWarning seen when recording the capture, 2026-12-06).
            kwargs = {"obs_value_filter": result.obs_filter, "obs_column_names": obs_cols, "var_column_names": var_cols}
            if result.var_filter is not None:
                kwargs["var_value_filter"] = result.var_filter
            adata = cellxgene_census.get_anndata(census, organism=query["organism"], measurement_name="RNA", X_name=cfg["x_layer"], **kwargs)
            var_joinids = dict(zip(adata.var["feature_id"].astype(str), adata.var["soma_joinid"].astype("int64")))
            datasets_table = census["census_info"]["datasets"].read().concat().to_pandas()
            slice_datasets = sorted(set(adata.obs["dataset_id"].astype(str))) if adata.n_obs else []
            presence = None
            if slice_datasets:
                matrix = cellxgene_census.get_presence_matrix(census, query["organism"], measurement_name="RNA")
                matrix = sp.csr_matrix(matrix)
                rows = datasets_table.set_index("dataset_id").loc[slice_datasets, "soma_joinid"].astype("int64").to_numpy()
                genes = sorted(var_joinids)
                cols = np.asarray([var_joinids[g] for g in genes], dtype=np.int64)
                block = matrix[rows][:, cols].toarray().astype(bool) if len(cols) else np.zeros((len(rows), 0), dtype=bool)
                presence = pd.DataFrame(block, index=slice_datasets, columns=genes)
            result.adata = standardise(adata, cfg["obs_columns"], cfg["var_columns"])
            result.presence = presence
            result.datasets = _datasets(datasets_table, slice_datasets)
            return result
    except (FetchError, SizeError):
        raise
    except Exception as error:  # noqa: BLE001 - a read that fails mid-way is a failed fetch
        raise FetchError(f"reading release {version} failed: {type(error).__name__}: {error}") from error


def _all_row(counts: pd.DataFrame) -> dict:
    row = counts[counts["category"].astype(str) == "all"]
    if row.empty:
        return {}
    return {"total_cell_count": int(row["total_cell_count"].iloc[0]), "unique_cell_count": int(row["unique_cell_count"].iloc[0])}


def _summary_terms(counts: pd.DataFrame, category: str) -> dict:
    rows = counts[counts["category"].astype(str) == category].sort_values("ontology_term_id")
    return {
        str(r["ontology_term_id"]): {"label": str(r["label"]), "total_cell_count": int(r["total_cell_count"]), "unique_cell_count": int(r["unique_cell_count"])}
        for _, r in rows.iterrows()
    }


def _gene_facts(var: pd.DataFrame, genes: list[str] | None) -> dict:
    if genes is None:
        return {}
    table = var.set_index(var["feature_id"].astype(str))
    out = {}
    for g in genes:
        if g in table.index:
            r = table.loc[g]
            out[g] = {"in_release": True, "feature_name": str(r["feature_name"]), "nnz": int(r["nnz"]), "n_measured_obs": int(r["n_measured_obs"])}
        else:
            out[g] = {"in_release": False}
    return out


def _datasets(table: pd.DataFrame, ids: list[str]) -> list[dict]:
    if not ids:
        return []
    sub = table[table["dataset_id"].astype(str).isin(ids)].sort_values("dataset_id")
    out = []
    for _, r in sub.iterrows():
        out.append({k: (int(r[k]) if k == "dataset_total_cell_count" else str(r[k])) for k in DATASET_FIELDS if k in r.index})
    return out


# ---------------------------------------------------------------------- recorded


def load_recorded(recorded_dir: Path, query: dict, cfg: dict, *, allow_large: bool = False, estimate_only: bool = False) -> SliceResult:
    import anndata as ad

    recorded_dir = Path(recorded_dir)
    capture_path, slice_path = recorded_dir / "capture.json", recorded_dir / "slice.h5ad"
    if not capture_path.is_file() or not slice_path.is_file():
        raise ReplayError(f"{recorded_dir.name}: a recorded capture needs capture.json and slice.h5ad")
    capture = json.loads(capture_path.read_text(encoding="utf-8"))
    release = capture["release"]
    if release["census_version"] != cfg["census_version"]:
        raise ReplayError(f"the recorded capture is of Census release {release['census_version']}; the configuration pins {cfg['census_version']}")
    if release["organism"] != query["organism"]:
        raise ReplayError(f"the recorded capture holds {release['organism']}, not {query['organism']}")
    tissue_column = cfg["tissue_match_column"]
    if query["tissues"] and tissue_category(tissue_column) != release["tissue_category"]:
        raise ReplayError(f"the recorded capture has release counts for {release['tissue_category']}, not for {tissue_column}")
    covered_types = set(capture["covered"]["cell_types"])
    missing = [t["id"] for t in query["cell_types"] if t["id"] not in covered_types and t["id"] in release["cell_types"]]
    if missing:
        raise ReplayError(f"the recorded capture does not cover cell types {', '.join(missing)}, which release {release['census_version']} has cells of; fetch them live")
    if query["genes"] is None:
        raise ReplayError("the recorded capture does not cover every gene (genes null); fetch live")
    covered_genes = set(capture["covered"]["genes"])
    known_absent = {g for g, facts in release["genes"].items() if not facts.get("in_release", True)}
    missing = [g for g in query["genes"] if g not in covered_genes and g not in known_absent]
    if missing:
        raise ReplayError(f"the recorded capture does not cover genes {', '.join(missing)}; fetch them live")
    sub_release = dict(release)
    sub_release["genes"] = {g: release["genes"][g] for g in query["genes"] if g in release["genes"]}
    est = size_check(query, release, cfg, allow_large, estimate_only)
    result = SliceResult("recorded", capture["captured"], sub_release, cq.obs_filter(query, tissue_column), cq.var_filter(query), est)
    if estimate_only:
        return result
    full = ad.read_h5ad(slice_path)
    if tissue_column not in full.obs.columns:
        raise ReplayError(f"the recorded slice has no column {tissue_column}")
    sliced = cq.select(full, query, tissue_column)
    result.adata = standardise(sliced, cfg["obs_columns"], cfg["var_columns"])
    slice_datasets = sorted(set(result.adata.obs["dataset_id"].astype(str))) if result.adata.n_obs else []
    presence = full.uns.get("feature_presence")
    if presence is not None and slice_datasets:
        presence = pd.DataFrame(presence).loc[slice_datasets, [g for g in sorted(result.adata.var_names)]].astype(bool)
    else:
        presence = None
    result.presence = presence
    result.datasets = [d for d in capture.get("datasets", []) if d["dataset_id"] in slice_datasets]
    return result
