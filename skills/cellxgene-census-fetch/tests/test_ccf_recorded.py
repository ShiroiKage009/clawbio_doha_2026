"""Known-answer tests on the recorded capture (recorded/census-2025-11-08/).

The capture holds a trimmed real slice of Census LTS 2025-11-08 and, beside it, rows of
the release's own metadata tables read at capture time (census_info/summary,
census_info/summary_cell_counts, the var table). The expected values below come from that
metadata and from the Census documentation, never from this skill's output.
"""

from __future__ import annotations

import json
from pathlib import Path

import anndata as ad
import numpy as np
import pytest

SKILL_DIR = Path(__file__).resolve().parents[1]
RECORDED = SKILL_DIR / "recorded" / "census-2025-11-08"


@pytest.fixture(scope="module")
def capture() -> dict:
    return json.loads((RECORDED / "capture.json").read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def recorded_slice() -> ad.AnnData:
    return ad.read_h5ad(RECORDED / "slice.h5ad")


def test_capture_records_its_source_release_date_and_licence(capture):
    assert capture["release"]["census_version"] == "2025-11-08"
    assert capture["captured"]
    assert capture["query"]["primary_only"] is False and capture["query"]["tissues"] == []
    assert capture["source_urls"], "the capture names where it was read"
    assert capture["licence"]["status"]
    assert capture["licence"]["pages_read"]
    assert (RECORDED / "slice.h5ad").stat().st_size < 1_000_000


def test_capture_licence_is_cc_by_4_with_first_hand_sources(capture):
    """Census data are CC BY 4.0: AWS Open Data registry entry biohub-cellxgene-census.yaml
    ('License: CC-BY 4.0'), the cellxgene-census README ('Data in the Census are available
    for re-use under the CC-BY license.'), and the Discover Data Submission Policy; all read
    2026-12-06. The pages read before, which named no licence, stay listed."""
    lic = capture["licence"]
    assert lic["licence"] == "CC-BY-4.0"
    assert lic["url"] == "https://creativecommons.org/licenses/by/4.0/"
    urls = {p["url"] for p in lic["pages_read"]}
    assert "https://raw.githubusercontent.com/awslabs/open-data-registry/main/datasets/biohub-cellxgene-census.yaml" in urls
    assert "https://cellxgene.cziscience.com/docs/032__Contribute%20and%20Publish%20Data" in urls
    assert "https://cellxgene.cziscience.com/tos" in urls
    assert len(lic["pages_read"]) >= 12


def test_notice_credits_every_source_dataset():
    """recorded/census-2025-11-08/NOTICE.md gives the licence, credits the release, names
    every dataset_version_id of capture.json with its citation string and collection DOI,
    and says the fixture is a modified subset."""
    capture = json.loads((RECORDED / "capture.json").read_text(encoding="utf-8"))
    notice = (RECORDED / "NOTICE.md").read_text(encoding="utf-8")
    assert "CC BY 4.0" in notice and "https://creativecommons.org/licenses/by/4.0/" in notice
    assert "2025-11-08" in notice and "CZ CELLxGENE Discover" in notice
    assert capture["datasets"], "the capture lists its source datasets"
    for d in capture["datasets"]:
        assert d["dataset_version_id"] in notice, d["dataset_id"]
        assert d["citation"] in notice, d["dataset_id"]
        assert d["collection_doi"] in notice, d["dataset_id"]
    assert "modified subset" in notice and "100 cells" in notice and "6 genes" in notice
    for page in ("biohub-cellxgene-census.yaml", "032__Contribute%20and%20Publish%20Data", "Data in the Census are available for re-use under the CC-BY license."):
        assert page in notice


def test_release_totals_match_the_documentation(capture):
    """docs/cellxgene_census_docsite_data_release_info.md (commit 2d356b05, read 2026-12-06),
    LTS 2025-11-08, 'Cell counts': Homo sapiens 162,025,130 total cells, 99,633,637 unique;
    'Version information': Census schema 2.4.0, dataset schema 7.0.0; 'Cell metadata':
    898 human cell types."""
    rel = capture["release"]
    assert rel["organism_all"]["total_cell_count"] == 162_025_130
    assert rel["organism_all"]["unique_cell_count"] == 99_633_637
    assert rel["summary"]["census_schema_version"] == "2.4.0"
    assert rel["summary"]["dataset_schema_version"] == "7.0.0"
    assert rel["summary"]["census_build_date"] == "2025-11-08"
    # summary_cell_counts lists 903 human cell types, five more than the 898 the docs page
    # counts after splitting multi-valued labels; the page's number is the lower bound here.
    assert len(rel["cell_types"]) >= 898


def test_recorded_slice_cell_counts_equal_the_release_summary(capture, recorded_slice):
    """The capture fetched every cell of its cell types, in every tissue, primary or not;
    per cell type that is the release's total_cell_count, and the primary cells its
    unique_cell_count (census_info/summary_cell_counts, category cell_type)."""
    obs = recorded_slice.obs
    for ct in capture["covered"]["cell_types"]:
        rel = capture["release"]["cell_types"][ct]
        mask = obs["cell_type_ontology_term_id"] == ct
        assert int(mask.sum()) == rel["total_cell_count"], ct
        assert int((mask & obs["is_primary_data"].astype(bool)).sum()) == rel["unique_cell_count"], ct


def test_recorded_slice_genes_agree_with_the_release_var_table(capture, recorded_slice):
    """Every covered gene is in the release's var table under the recorded name, and its
    non-zero count in the slice is at most the release-wide nnz of that gene (var.nnz)."""
    X = recorded_slice.X
    for gene in capture["covered"]["genes"]:
        rel = capture["release"]["genes"][gene]
        assert rel["in_release"] is True
        j = list(recorded_slice.var_names).index(gene)
        assert recorded_slice.var["feature_name"].iloc[j] == rel["feature_name"]
        column = X[:, j]
        nnz = int(column.count_nonzero() if hasattr(column, "count_nonzero") else np.count_nonzero(column))
        assert nnz <= rel["nnz"]
    assert recorded_slice.n_vars == len(capture["covered"]["genes"])
    assert capture["release"]["n_var"] > recorded_slice.n_vars


def test_recorded_slice_is_raw_float32_counts(recorded_slice):
    """docs/cellxgene_census_schema.md 2.4.0: raw counts 'MUST be encoded as float32 ...
    with a fill value of zero (0), and no explicitly stored zero values'."""
    X = recorded_slice.X
    assert X.dtype == np.float32
    data = X.data if hasattr(X, "data") else np.asarray(X).ravel()
    assert np.all(data >= 0)
    assert np.allclose(data, np.round(data)), "raw counts are whole numbers in the assays kept here"


def test_absent_demo_type_is_absent_from_the_human_summary(capture):
    """brown adipocyte, CL:0000449, is not a row of the human cell_type summary of this
    release (it is a row of the Mus musculus summary, label 'brown adipocyte')."""
    assert "CL:0000449" not in capture["release"]["cell_types"]
    assert capture["release"]["other_organism_terms"]["CL:0000449"] == {"organism": "mus_musculus", "label": "brown adipocyte"}
