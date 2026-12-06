"""Unit and property tests of ccf_query: query normalisation, the Census filter strings,
selection on a recorded slice, cell counts, the per-gene summary and the size estimate."""

from __future__ import annotations

import importlib.util
import math
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
from hypothesis import given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parents[1]


def _load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


q = _load("ccf_query")

TISSUE_COL = "tissue_general_ontology_term_id"
DEFAULTS = {"organism": "Homo sapiens", "primary_only": True}

# ---------------------------------------------------------------- strategies

cl_ids = st.integers(min_value=0, max_value=60).map(lambda n: f"CL:{n:07d}")
uberon_ids = st.integers(min_value=0, max_value=20).map(lambda n: f"UBERON:{n:07d}")
gene_ids = st.integers(min_value=0, max_value=30).map(lambda n: f"ENSG{n:011d}")


def _term(i):
    return {"id": i, "label": f"label of {i}"}


queries = st.fixed_dictionaries(
    {
        "cell_types": st.lists(cl_ids, min_size=1, max_size=5).map(lambda xs: [_term(x) for x in xs]),
        "tissues": st.lists(uberon_ids, max_size=3).map(lambda xs: [_term(x) for x in xs]),
        "genes": st.one_of(st.none(), st.lists(gene_ids, min_size=1, max_size=6)),
        "primary_only": st.booleans(),
    }
)


def _slice(n_cells: int, cell_types, tissues, genes, primary, data, dataset_ids=("d1", "d2")) -> ad.AnnData:
    obs = pd.DataFrame(
        {
            "cell_type_ontology_term_id": [cell_types[i % len(cell_types)] for i in range(n_cells)],
            "cell_type": [f"label of {cell_types[i % len(cell_types)]}" for i in range(n_cells)],
            TISSUE_COL: [tissues[i % len(tissues)] for i in range(n_cells)],
            "tissue_general": ["t"] * n_cells,
            "dataset_id": [dataset_ids[i % len(dataset_ids)] for i in range(n_cells)],
            "donor_id": ["x"] * n_cells,
            "is_primary_data": [primary[i % len(primary)] for i in range(n_cells)],
        },
        index=[str(i) for i in range(n_cells)],
    )
    var = pd.DataFrame({"feature_id": list(genes), "feature_name": [f"G{i}" for i in range(len(genes))]}, index=list(genes))
    X = sp.csr_matrix(np.asarray(data, dtype=np.float32).reshape(n_cells, len(genes))) if n_cells else sp.csr_matrix((0, len(genes)), dtype=np.float32)
    return ad.AnnData(X=X, obs=obs, var=var)


# ---------------------------------------------------------------- normalise_query


def test_normalise_sorts_dedupes_and_fills_defaults():
    raw = {"cell_types": [{"id": "CL:0000002", "label": "b"}, {"id": "CL:0000001", "label": "a"}, {"id": "CL:0000002", "label": "b"}], "genes": ["ENSG00000000002", "ENSG00000000001.7"]}
    n = q.normalise_query(raw, DEFAULTS)
    assert [t["id"] for t in n["cell_types"]] == ["CL:0000001", "CL:0000002"]
    assert n["genes"] == ["ENSG00000000001", "ENSG00000000002"]
    assert n["tissues"] == []
    assert n["organism"] == "Homo sapiens"
    assert n["primary_only"] is True


@pytest.mark.parametrize(
    "raw, fragment",
    [
        ({"cell_types": []}, "at least one cell type"),
        ({}, "at least one cell type"),
        ({"cell_types": [{"id": "CL 0000001", "label": "x"}]}, "not an ontology term"),
        ({"cell_types": [{"id": "CL:0000001'] or True or ['", "label": "x"}]}, "not an ontology term"),
        ({"cell_types": [{"id": "CL:0000001", "label": "a"}, {"id": "CL:0000001", "label": "b"}]}, "two labels"),
        ({"cell_types": [_term("CL:0000001")], "genes": ["TP53"]}, "Ensembl gene"),
        ({"cell_types": [_term("CL:0000001")], "genes": []}, "null for every gene"),
        ({"cell_types": [_term("CL:0000001")], "organism": ""}, "organism"),
        ({"cell_types": [_term("CL:0000001")], "primary_only": "yes"}, "primary_only"),
        ({"cell_types": [_term("CL:0000001")], "unknown_key": 1}, "unknown_key"),
    ],
)
def test_normalise_refuses_bad_queries(raw, fragment):
    with pytest.raises(q.QueryError, match=fragment):
        q.normalise_query(raw, DEFAULTS)


def test_a_bare_identifier_is_accepted_with_no_label():
    n = q.normalise_query({"cell_types": ["CL:0000001"]}, DEFAULTS)
    assert n["cell_types"] == [{"id": "CL:0000001", "label": None}]


@given(queries, st.randoms())
def test_property_normalised_query_does_not_depend_on_input_order(raw, rnd):
    shuffled = {k: (list(v) if isinstance(v, list) else v) for k, v in raw.items()}
    for key in ("cell_types", "tissues", "genes"):
        if isinstance(shuffled[key], list):
            rnd.shuffle(shuffled[key])
    assert q.normalise_query(raw, DEFAULTS) == q.normalise_query(shuffled, DEFAULTS)


@given(queries)
def test_property_normalise_is_idempotent(raw):
    once = q.normalise_query(raw, DEFAULTS)
    assert q.normalise_query(once, DEFAULTS) == once


# ---------------------------------------------------------------- organism key


@given(st.lists(st.sampled_from(["Homo", "sapiens", "Mus", "musculus", "Macaca"]), min_size=1, max_size=3), st.lists(st.integers(1, 3), min_size=3, max_size=3))
def test_property_organism_key_follows_the_census_rule(words, gaps):
    """docs/cellxgene_census_schema.md 2.4.0, 'Census table of organisms': the key is the
    label lower-cased, 'Replacing one or more consecutive spaces ... with a single underscore'."""
    label = "".join(w + " " * gaps[i % 3] for i, w in enumerate(words)).strip()
    key = q.organism_key(label)
    assert key == "_".join(w.lower() for w in words)
    assert " " not in key and "__" not in key


def test_organism_key_known_answers():
    """Rows of census_info/organisms in docs/cellxgene_census_schema.md 2.4.0."""
    assert q.organism_key("Homo sapiens") == "homo_sapiens"
    assert q.organism_key("Callithrix jacchus") == "callithrix_jacchus"


# ---------------------------------------------------------------- filters


@given(queries)
def test_property_filter_round_trips(raw):
    n = q.normalise_query(raw, DEFAULTS)
    obs = q.obs_filter(n, TISSUE_COL)
    parsed = q.parse_filter(obs)
    assert parsed["cell_type_ontology_term_id"] == [t["id"] for t in n["cell_types"]]
    assert parsed.get(TISSUE_COL, []) == [t["id"] for t in n["tissues"]]
    assert parsed.get("is_primary_data") == (True if n["primary_only"] else None)
    var = q.var_filter(n)
    if n["genes"] is None:
        assert var is None
    else:
        assert q.parse_filter(var)["feature_id"] == n["genes"]


def test_filter_known_form():
    """The form of the quick start's filters (docs/cellxgene_census_docsite_quick_start.md):
    `cell_type in ['microglial cell', 'neuron']`, `feature_id in ['ENSG00000161798', ...]`."""
    n = q.normalise_query({"cell_types": ["CL:0000002", "CL:0000001"], "tissues": ["UBERON:0000001"], "genes": ["ENSG00000000001"]}, DEFAULTS)
    assert q.obs_filter(n, TISSUE_COL) == (
        "cell_type_ontology_term_id in ['CL:0000001', 'CL:0000002'] and tissue_general_ontology_term_id in ['UBERON:0000001'] and is_primary_data == True"
    )
    assert q.var_filter(n) == "feature_id in ['ENSG00000000001']"


# ---------------------------------------------------------------- selection and counts


@settings(deadline=None, max_examples=60)
@given(
    queries,
    st.integers(0, 12),
    st.lists(cl_ids, min_size=1, max_size=4),
    st.lists(uberon_ids, min_size=1, max_size=3),
    st.lists(st.booleans(), min_size=1, max_size=3),
    st.randoms(),
)
def test_property_selection_and_counts_do_not_depend_on_order(raw, n_cells, cts, tis, prim, rnd):
    genes = sorted({f"ENSG{n:011d}" for n in range(0, 31, 3)})
    data = [float((i * 7) % 3) for i in range(n_cells * len(genes))]
    adata = _slice(n_cells, cts, tis, genes, prim, data)
    n = q.normalise_query(raw, DEFAULTS)
    perm = list(range(n_cells))
    rnd.shuffle(perm)
    shuffled = adata[perm].copy()
    a, b = q.select(adata, n, TISSUE_COL), q.select(shuffled, n, TISSUE_COL)
    assert q.cell_counts(a, n) == q.cell_counts(b, n)
    assert sorted(a.obs_names) == sorted(b.obs_names)
    assert list(a.var_names) == list(b.var_names)
    counts = q.cell_counts(a, n)
    assert [c["cell_type_id"] for c in counts] == [t["id"] for t in n["cell_types"]]
    assert sum(c["n_cells"] for c in counts) == a.n_obs
    wanted = {t["id"] for t in n["cell_types"]}
    assert set(a.obs["cell_type_ontology_term_id"]) <= wanted
    if n["primary_only"]:
        assert all(a.obs["is_primary_data"])
    if n["genes"] is not None:
        assert set(a.var_names) <= set(n["genes"])


def test_cell_counts_list_every_requested_type_including_zero():
    adata = _slice(3, ["CL:0000001"], ["UBERON:0000001"], ["ENSG00000000001"], [True], [1, 0, 2])
    n = q.normalise_query({"cell_types": ["CL:0000001", "CL:0000009"]}, DEFAULTS)
    assert q.cell_counts(q.select(adata, n, TISSUE_COL), n) == [{"cell_type_id": "CL:0000001", "n_cells": 3}, {"cell_type_id": "CL:0000009", "n_cells": 0}]


# ---------------------------------------------------------------- gene summary


def test_gene_summary_known_answer():
    """Hand-counted: 4 cells of one type, gene A nonzero in cells 0 and 2 (2 of 4); gene B
    measured only in dataset d1 (cells 0 and 2), nonzero in none of them."""
    adata = _slice(4, ["CL:0000001"], ["UBERON:0000001"], ["ENSG00000000001", "ENSG00000000002"], [True], [5, 0, 0, 0, 3, 0, 0, 0])
    presence = pd.DataFrame({"ENSG00000000001": [True, True], "ENSG00000000002": [True, False]}, index=["d1", "d2"])
    n = q.normalise_query({"cell_types": ["CL:0000001"], "genes": ["ENSG00000000001", "ENSG00000000002"]}, DEFAULTS)
    rows = q.gene_summary(adata, n, presence)
    a, b = rows
    assert (a["n_cells"], a["n_cells_measured"], a["n_cells_nonzero"], a["fraction_nonzero"], a["status"]) == (4, 4, 2, 0.5, "measured")
    assert (b["n_cells"], b["n_cells_measured"], b["n_cells_nonzero"], b["fraction_nonzero"], b["status"]) == (4, 2, 0, 0.0, "measured")


def test_gene_summary_not_assessable_cases():
    adata = _slice(2, ["CL:0000001"], ["UBERON:0000001"], ["ENSG00000000001"], [True], [1, 1])
    presence = pd.DataFrame({"ENSG00000000001": [False, False]}, index=["d1", "d2"])
    n = q.normalise_query({"cell_types": ["CL:0000001", "CL:0000009"], "genes": ["ENSG00000000001", "ENSG00000000003"]}, DEFAULTS)
    rows = {(r["cell_type_id"], r["ensembl_gene_id"]): r for r in q.gene_summary(adata, n, presence)}
    assert rows[("CL:0000001", "ENSG00000000001")]["status"] == "not_assessable"
    assert rows[("CL:0000001", "ENSG00000000001")]["reason"] == "gene_not_measured_in_these_datasets"
    assert rows[("CL:0000009", "ENSG00000000001")]["reason"] == "no_cells"
    assert rows[("CL:0000001", "ENSG00000000003")]["reason"] == "gene_not_in_slice"
    for r in rows.values():
        assert r["fraction_nonzero"] is None


@settings(deadline=None, max_examples=80)
@given(
    st.integers(0, 10),
    st.lists(st.booleans(), min_size=4, max_size=4),
    st.lists(st.sampled_from([0.0, 1.0, 2.0, float("nan"), float("inf")]), min_size=40, max_size=40),
    st.booleans(),
)
def test_property_empty_or_unmeasured_never_reads_as_not_expressed(n_cells, present, values, with_presence):
    """No cells, or no cell whose dataset measured the gene, gives not_assessable with a
    reason and no fraction; never a fraction of 0 (which a reader would take as 'not
    expressed'). A NaN or infinite count is not a measurement either."""
    genes = ["ENSG00000000001", "ENSG00000000002"]
    adata = _slice(n_cells, ["CL:0000001"], ["UBERON:0000001"], genes, [True], values[: n_cells * 2])
    presence = pd.DataFrame({genes[0]: present[:2], genes[1]: present[2:]}, index=["d1", "d2"]) if with_presence else None
    n = q.normalise_query({"cell_types": ["CL:0000001"], "genes": genes}, DEFAULTS)
    for row in q.gene_summary(adata, n, presence):
        if row["status"] == "not_assessable":
            assert row["reason"]
            assert row["fraction_nonzero"] is None
        else:
            assert row["n_cells_measured"] > 0
            assert row["fraction_nonzero"] is not None and math.isfinite(row["fraction_nonzero"])
            assert 0.0 <= row["fraction_nonzero"] <= 1.0
        if row["n_cells_measured"] == 0:
            assert row["status"] == "not_assessable"


def test_gene_summary_without_presence_counts_every_cell_and_says_so():
    adata = _slice(2, ["CL:0000001"], ["UBERON:0000001"], ["ENSG00000000001"], [True], [0, 3])
    n = q.normalise_query({"cell_types": ["CL:0000001"], "genes": ["ENSG00000000001"]}, DEFAULTS)
    (row,) = q.gene_summary(adata, n, None)
    assert row["n_cells_measured"] == 2 and row["presence_known"] is False


# ---------------------------------------------------------------- estimate and release check


def test_estimate_uses_release_counts_and_flags_upper_bound():
    n = q.normalise_query({"cell_types": ["CL:0000001", "CL:0000002"], "tissues": ["UBERON:0000001"], "genes": ["ENSG00000000001"]}, DEFAULTS)
    release = {"CL:0000001": {"label": "a", "total_cell_count": 100, "unique_cell_count": 60}}
    est = q.estimate(n, release, n_var_release=61497, nonzero_fraction=0.1, bytes_per_nonzero=12)
    assert est["cells"] == 60 and est["cells_is_upper_bound"] is True and est["genes"] == 1
    assert est["bytes"] == math.ceil(60 * 1 * 0.1 * 12)
    n2 = q.normalise_query({"cell_types": ["CL:0000001"], "primary_only": False}, DEFAULTS)
    est2 = q.estimate(n2, release, n_var_release=61497, nonzero_fraction=0.1, bytes_per_nonzero=12)
    assert est2["cells"] == 100 and est2["cells_is_upper_bound"] is False and est2["genes"] == 61497


@given(st.integers(0, 10**6), st.integers(0, 10**6), st.booleans(), st.booleans())
def test_property_release_check(n_slice, n_release, has_tissues, primary):
    n = q.normalise_query({"cell_types": ["CL:0000001"], "tissues": ["UBERON:0000001"] if has_tissues else [], "primary_only": primary}, DEFAULTS)
    release = {"CL:0000001": {"label": "a", "total_cell_count": n_release, "unique_cell_count": n_release}}
    problems = q.release_disagreements([{"cell_type_id": "CL:0000001", "n_cells": n_slice}], n, release)
    if has_tissues:
        assert bool(problems) == (n_slice > n_release)
    else:
        assert bool(problems) == (n_slice != n_release)


def test_release_check_absent_type_expects_zero():
    n = q.normalise_query({"cell_types": ["CL:0000009"]}, DEFAULTS)
    assert q.release_disagreements([{"cell_type_id": "CL:0000009", "n_cells": 0}], n, {}) == []
    assert q.release_disagreements([{"cell_type_id": "CL:0000009", "n_cells": 1}], n, {})
