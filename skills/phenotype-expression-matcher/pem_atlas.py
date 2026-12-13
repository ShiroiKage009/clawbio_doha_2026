"""Read one atlas slice (atlas-slice/1.0) and count, per cell type and gene, the cells with
a count above zero among the cells whose dataset measured the gene.

A slice holds raw counts and no total count per cell, so counts cannot be scaled between
cells or datasets here; the share of cells with a count is the measure this skill uses.
The columns are found through the manifest (``obs_columns``, ``var_columns``); the per
dataset presence matrix is ``uns['feature_presence']``, as cellxgene-census-fetch writes
it. A slice without that matrix cannot tell "not measured" from "no count": a cell type
without any count for a gene is then left out instead of being read as zero.
"""

from __future__ import annotations

import warnings
from pathlib import Path


class AtlasError(Exception):
    """A slice the skill refuses; the message says why."""


def _column(matrix, index: int):
    import numpy as np

    column = matrix[:, [index]]
    column = column.toarray() if hasattr(column, "toarray") else np.asarray(column)
    return np.asarray(column, dtype=float).ravel()


def measure(manifest_path: Path, manifest: dict, genes: list[dict], min_cells: int) -> dict:
    """``genes``: dicts with ``key``, ``ensembl`` (or None) and ``symbol``. Returns, per gene
    key, ``status`` (``measured``, ``not_in_slice`` or ``ambiguous_symbol``), ``units``
    (cell type to cells measured, cells with a count and their ratio) and ``skipped`` (cell
    type to the reason it is no unit for this gene)."""
    import anndata as ad
    import numpy as np

    manifest_path = Path(manifest_path)
    name = manifest_path.name
    labels = {term["id"]: term["label"] for term in manifest["query"]["cell_types"]}
    result = {"labels": labels, "presence_known": False, "genes": {}, "n_cells": manifest["n_cells"]}
    if manifest["n_cells"] == 0:
        result["genes"] = {gene["key"]: {"status": "not_in_slice", "var_id": None, "units": {}, "skipped": {}} for gene in genes}
        return result
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            data = ad.read_h5ad(manifest_path.parent / manifest["file"]["path"])
        except Exception as error:  # anndata raises several kinds for a file it cannot read
            raise AtlasError(f"{name}: cannot read {manifest['file']['path']}: {error}") from error
    if data.n_obs != manifest["n_cells"] or data.n_vars != manifest["n_genes"]:
        raise AtlasError(f"{name}: the slice holds {data.n_obs} cells and {data.n_vars} genes, the manifest says {manifest['n_cells']} and {manifest['n_genes']}")
    obs_names, var_names = manifest["obs_columns"], manifest["var_columns"]
    for column in (obs_names["cell_type_id"], obs_names["cell_type_label"]):
        if column not in data.obs.columns:
            raise AtlasError(f"{name}: the slice has no cell column {column}, which the manifest names")
    if var_names["ensembl_gene_id"] not in data.var.columns:
        raise AtlasError(f"{name}: the slice has no gene column {var_names['ensembl_gene_id']}, which the manifest names")
    cell_types = data.obs[obs_names["cell_type_id"]].astype(str).to_numpy()
    for cell_type, label in zip(cell_types, data.obs[obs_names["cell_type_label"]].astype(str).to_numpy()):
        labels.setdefault(cell_type, label)
    ensembl = data.var[var_names["ensembl_gene_id"]].astype(str).tolist()
    symbol_column = var_names.get("gene_symbol")
    symbols = data.var[symbol_column].astype(str).tolist() if symbol_column and symbol_column in data.var.columns else []
    dataset_column = obs_names.get("dataset_id")
    datasets = data.obs[dataset_column].astype(str).to_numpy() if dataset_column and dataset_column in data.obs.columns else None
    presence = data.uns.get("feature_presence") if datasets is not None else None
    if presence is not None and not (hasattr(presence, "columns") and hasattr(presence, "index")):
        presence = None
    result["presence_known"] = presence is not None
    types = sorted(set(cell_types))
    masks = {cell_type: cell_types == cell_type for cell_type in types}
    for gene in genes:
        entry = {"status": "measured", "var_id": None, "units": {}, "skipped": {}}
        result["genes"][gene["key"]] = entry
        if gene.get("ensembl"):
            found = [n for n, identifier in enumerate(ensembl) if identifier == gene["ensembl"]]
        else:
            found = [n for n, symbol in enumerate(symbols) if symbol == gene["symbol"]]
            if len(found) > 1:
                entry["status"] = "ambiguous_symbol"
                continue
        if len(found) != 1:
            entry["status"] = "not_in_slice"
            continue
        entry["var_id"] = ensembl[found[0]]
        values = _column(data.X, found[0])
        finite = np.isfinite(values)
        known = presence is not None and entry["var_id"] in presence.columns
        if known:
            measured_by = {str(dataset): bool(flag) for dataset, flag in presence[entry["var_id"]].items()}
            measured = np.array([measured_by.get(dataset, False) for dataset in datasets], dtype=bool) & finite
        else:
            measured = finite
        detected = measured & (np.where(finite, values, 0) > 0)
        for cell_type in types:
            n_all = int(masks[cell_type].sum())
            n_measured = int((masks[cell_type] & measured).sum())
            n_detected = int((masks[cell_type] & detected).sum())
            if n_all < min_cells:
                entry["skipped"][cell_type] = f"fewer than {min_cells} cells in the slice ({n_all})"
            elif n_measured < min_cells:
                entry["skipped"][cell_type] = (f"the gene was measured in {n_measured} of {n_all} cells, fewer than {min_cells}" if n_measured
                                               else "no dataset of these cells measured the gene")
            elif not known and n_detected == 0:
                entry["skipped"][cell_type] = "no count, and the slice has no presence matrix to tell 'not measured' from zero"
            else:
                entry["units"][cell_type] = {"n_cells": n_measured, "n_detected": n_detected, "fraction": n_detected / n_measured}
    return result
