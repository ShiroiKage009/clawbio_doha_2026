"""Query handling of cellxgene-census-fetch, with no dependency on the Census packages.

- ``normalise_query``: a query file as a canonical dict (sorted, deduplicated, checked).
- ``obs_filter``, ``var_filter``, ``parse_filter``: the value filters sent to the Census
  (the ``in [...]`` form of its quick start) and their inverse.
- ``select``: the same query applied to a slice already in memory (the recorded capture).
- ``cell_counts``, ``gene_summary``: what a slice holds per requested cell type and gene.
- ``estimate``, ``release_disagreements``: the size of a fetch from the release's own
  cell counts before it runs, and the slice compared with those counts after.

Nothing here says that a gene is not expressed. A cell type with no cells, or a gene no
cell's dataset measured, is ``not_assessable`` with a reason (contracts/README.md,
atlas-slice: n_cells 0 is not assessable).
"""

from __future__ import annotations

import math
import re
from typing import Any

import numpy as np

TERM = re.compile(r"^[A-Za-z][A-Za-z0-9_]*:[A-Za-z0-9_]+$")
ENSG = re.compile(r"^(ENSG[0-9]{11})(?:\.[0-9]+)?$")
QUERY_KEYS = {"organism", "cell_types", "tissues", "genes", "primary_only"}
CELL_TYPE_COLUMN = "cell_type_ontology_term_id"
GENE_COLUMN = "feature_id"
_IN_CLAUSE = re.compile(r"^([a-z_]+) in \[(.*)\]$")
_EQ_CLAUSE = re.compile(r"^([a-z_]+) == (True|False)$")


class QueryError(ValueError):
    """A query that cannot be sent."""


def _terms(raw: Any, what: str) -> list[dict]:
    if raw is None:
        raw = []
    if not isinstance(raw, list):
        raise QueryError(f"{what} must be a list of terms")
    labels: dict[str, str | None] = {}
    for item in raw:
        if isinstance(item, str):
            term_id, label = item, None
        elif isinstance(item, dict) and set(item) <= {"id", "label"} and "id" in item:
            term_id, label = item["id"], item.get("label")
        else:
            raise QueryError(f"{what}: {item!r} is not an ontology term ({{'id': ..., 'label': ...}} or an identifier)")
        if not isinstance(term_id, str) or not TERM.match(term_id):
            raise QueryError(f"{what}: {term_id!r} is not an ontology term identifier (PREFIX:LOCAL)")
        if label is not None and (not isinstance(label, str) or not label.strip()):
            raise QueryError(f"{what}: {term_id} has an empty label")
        if term_id in labels and label is not None and labels[term_id] is not None and labels[term_id] != label:
            raise QueryError(f"{what}: {term_id} is given with two labels, {labels[term_id]!r} and {label!r}")
        if labels.get(term_id) is None:
            labels[term_id] = label
    return [{"id": term_id, "label": labels[term_id]} for term_id in sorted(labels)]


def normalise_query(raw: dict, defaults: dict) -> dict:
    """The canonical form of a query: terms sorted by identifier and deduplicated, genes as
    unversioned Ensembl identifiers sorted, organism and primary_only filled from defaults.
    Output does not depend on the order of the input lists."""
    if not isinstance(raw, dict):
        raise QueryError("the query must be a JSON object")
    unknown = sorted(set(raw) - QUERY_KEYS)
    if unknown:
        raise QueryError(f"unknown query keys: {', '.join(unknown)} (allowed: {', '.join(sorted(QUERY_KEYS))})")
    cell_types = _terms(raw.get("cell_types"), "cell_types")
    if not cell_types:
        raise QueryError("the query needs at least one cell type (cell_types)")
    tissues = _terms(raw.get("tissues"), "tissues")
    genes_raw = raw.get("genes")
    genes: list[str] | None
    if genes_raw is None:
        genes = None
    else:
        if not isinstance(genes_raw, list):
            raise QueryError("genes must be a list of Ensembl gene identifiers, or null for every gene")
        if not genes_raw:
            raise QueryError("genes is empty: give Ensembl gene identifiers, or null for every gene")
        found = set()
        for g in genes_raw:
            m = ENSG.match(g) if isinstance(g, str) else None
            if not m:
                raise QueryError(f"genes: {g!r} is not an Ensembl gene identifier (ENSG followed by 11 digits); symbols are not unique in Census schema 2.4.0")
            found.add(m.group(1))
        genes = sorted(found)
    organism = raw.get("organism", defaults.get("organism"))
    if not isinstance(organism, str) or not organism.strip():
        raise QueryError("organism must be a non-empty label such as 'Homo sapiens'")
    primary = raw.get("primary_only", defaults.get("primary_only", True))
    if not isinstance(primary, bool):
        raise QueryError("primary_only must be true or false")
    return {"organism": organism.strip(), "cell_types": cell_types, "tissues": tissues, "genes": genes, "primary_only": primary}


def organism_key(label: str) -> str:
    """The Census key of an organism: its label lower-cased, runs of spaces to one underscore
    (docs/cellxgene_census_schema.md 2.4.0, 'Census table of organisms')."""
    return re.sub(r" +", "_", label.strip().lower())


def _in(column: str, values: list[str]) -> str:
    return f"{column} in [{', '.join(repr(v) for v in values)}]"


def obs_filter(query: dict, tissue_column: str) -> str:
    """The obs value filter for a normalised query. Identifiers are checked by TERM, so they
    hold no quote and need no escaping."""
    parts = [_in(CELL_TYPE_COLUMN, [t["id"] for t in query["cell_types"]])]
    if query["tissues"]:
        parts.append(_in(tissue_column, [t["id"] for t in query["tissues"]]))
    if query["primary_only"]:
        parts.append("is_primary_data == True")
    return " and ".join(parts)


def var_filter(query: dict) -> str | None:
    return None if query["genes"] is None else _in(GENE_COLUMN, query["genes"])


def parse_filter(text: str) -> dict:
    """Inverse of obs_filter and var_filter: {column: [values]} or {column: bool}."""
    out: dict[str, Any] = {}
    for clause in text.split(" and "):
        m = _IN_CLAUSE.match(clause)
        if m:
            inner = m.group(2)
            out[m.group(1)] = [v.strip()[1:-1] for v in inner.split(",")] if inner.strip() else []
            continue
        m = _EQ_CLAUSE.match(clause)
        if not m:
            raise QueryError(f"cannot parse filter clause {clause!r}")
        out[m.group(1)] = m.group(2) == "True"
    return out


def _sort_key(index) -> list:
    """Cells in soma_joinid order when the index is numeric (the Census order), else by name."""
    names = [str(x) for x in index]
    if all(n.isdigit() for n in names):
        return sorted(range(len(names)), key=lambda i: int(names[i]))
    return sorted(range(len(names)), key=lambda i: names[i])


def select(adata, query: dict, tissue_column: str):
    """The cells and genes of a slice in memory that a normalised query asks for, cells in
    soma_joinid order and genes in feature_id order, whatever the order of the slice."""
    obs = adata.obs
    mask = np.array(obs[CELL_TYPE_COLUMN].astype(str).isin({t["id"] for t in query["cell_types"]}), dtype=bool)
    if query["tissues"]:
        mask &= np.array(obs[tissue_column].astype(str).isin({t["id"] for t in query["tissues"]}), dtype=bool)
    if query["primary_only"]:
        mask &= np.array(obs["is_primary_data"].astype(bool), dtype=bool)
    cells = np.flatnonzero(mask)
    order = _sort_key(adata.obs_names[cells])
    cells = cells[order] if len(cells) else cells
    var_ids = adata.var[GENE_COLUMN].astype(str).to_numpy() if GENE_COLUMN in adata.var else np.asarray(adata.var_names, dtype=str)
    if query["genes"] is None:
        genes = np.arange(adata.n_vars)
    else:
        genes = np.flatnonzero(np.isin(var_ids, query["genes"]))
    genes = genes[np.argsort(var_ids[genes], kind="stable")] if len(genes) else genes
    return adata[cells][:, genes].copy()


def cell_counts(adata, query: dict) -> list[dict]:
    """Cells per requested cell type, in query order, zero included (atlas-slice cell_counts)."""
    values = adata.obs[CELL_TYPE_COLUMN].astype(str).value_counts().to_dict() if adata.n_obs else {}
    return [{"cell_type_id": t["id"], "n_cells": int(values.get(t["id"], 0))} for t in query["cell_types"]]


def _column(X, j: int) -> np.ndarray:
    col = X[:, j]
    if hasattr(col, "toarray"):
        col = col.toarray()
    return np.asarray(col, dtype=np.float64).ravel()


def gene_summary(adata, query: dict, presence) -> list[dict]:
    """Per requested cell type and gene: cells, cells whose dataset measured the gene
    (``presence``: datasets x genes booleans, the Census feature presence matrix; None
    means unknown, and every cell counts as measured), cells with a finite count above 0.
    ``fraction_nonzero`` is given only when at least one cell measured the gene; otherwise
    the row is not_assessable with a reason. A NaN or infinite value is not a measurement."""
    genes = query["genes"] if query["genes"] is not None else list(adata.var[GENE_COLUMN].astype(str))
    var_ids = list(adata.var[GENE_COLUMN].astype(str)) if adata.n_vars else []
    cts = adata.obs[CELL_TYPE_COLUMN].astype(str).to_numpy() if adata.n_obs else np.asarray([], dtype=str)
    datasets = adata.obs["dataset_id"].astype(str).to_numpy() if adata.n_obs else np.asarray([], dtype=str)
    rows = []
    for t in query["cell_types"]:
        in_type = cts == t["id"]
        n_cells = int(in_type.sum())
        for gene in genes:
            row = {"cell_type_id": t["id"], "ensembl_gene_id": gene, "n_cells": n_cells, "n_cells_measured": 0, "n_cells_nonzero": 0,
                   "fraction_nonzero": None, "presence_known": presence is not None, "status": "not_assessable", "reason": None}
            if gene not in var_ids:
                row["reason"] = "gene_not_in_slice"
                rows.append(row)
                continue
            if n_cells == 0:
                row["reason"] = "no_cells"
                rows.append(row)
                continue
            values = _column(adata.X, var_ids.index(gene))[in_type]
            if presence is not None:
                present = presence[gene] if gene in presence.columns else None
                measured = np.asarray([bool(present.get(d, False)) if present is not None else False for d in datasets[in_type]], dtype=bool)
            else:
                measured = np.ones(n_cells, dtype=bool)
            finite = np.isfinite(values)
            measured &= finite
            n_measured = int(measured.sum())
            row["n_cells_measured"] = n_measured
            row["n_cells_nonzero"] = int((values[measured] > 0).sum())
            if n_measured == 0:
                row["reason"] = "gene_not_measured_in_these_datasets" if finite.any() or presence is not None else "no_finite_values"
            else:
                row["status"] = "measured"
                row["fraction_nonzero"] = row["n_cells_nonzero"] / n_measured
            rows.append(row)
    return rows


def _release_cells(query: dict, release_cell_types: dict, term_id: str) -> int:
    rel = release_cell_types.get(term_id)
    if rel is None:
        return 0
    return int(rel["unique_cell_count"] if query["primary_only"] else rel["total_cell_count"])


def estimate(query: dict, release_cell_types: dict, n_var_release: int, nonzero_fraction: float, bytes_per_nonzero: float) -> dict:
    """Cells and bytes a fetch would return, from the release's per-cell-type counts
    (summary_cell_counts): exact without a tissue filter, an upper bound with one."""
    cells = sum(_release_cells(query, release_cell_types, t["id"]) for t in query["cell_types"])
    genes = n_var_release if query["genes"] is None else len(query["genes"])
    return {"cells": cells, "cells_is_upper_bound": bool(query["tissues"]), "genes": genes,
            "bytes": math.ceil(cells * genes * nonzero_fraction * bytes_per_nonzero)}


def release_disagreements(counts: list[dict], query: dict, release_cell_types: dict) -> list[str]:
    """Where the slice's cells per type disagree with the release's own counts: equal with no
    tissue filter, at most the release count with one. A type the release does not list
    must have no cells."""
    problems = []
    for row in counts:
        expected = _release_cells(query, release_cell_types, row["cell_type_id"])
        if query["tissues"]:
            if row["n_cells"] > expected:
                problems.append(f"{row['cell_type_id']}: {row['n_cells']} cells in the slice, more than the release's {expected}")
        elif row["n_cells"] != expected:
            problems.append(f"{row['cell_type_id']}: {row['n_cells']} cells in the slice, the release counts {expected}")
    return problems
