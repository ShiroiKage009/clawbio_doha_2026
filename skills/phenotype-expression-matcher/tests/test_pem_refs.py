"""The readers of the reference bundle: the HPO-to-cell-type table, the cell-type name map,
the two ontologies, the tissue table and its tissue list. Fixtures are the synthetic files
of demo/refs and small files written by the tests."""

from __future__ import annotations

import gzip
import importlib.util
import json
import math
import shutil
import sys
from pathlib import Path

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parent.parent
REFS = SKILL_DIR / "demo" / "refs"


def _load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


refs = _load("pem_refs")
DEFAULTS = {name: entry["value"] for name, entry in json.loads((SKILL_DIR / "pem_defaults.json").read_text(encoding="utf-8")).items() if not name.startswith("_")}

# Column line of phenomix_results.tsv.gz, release v0.1.10 of neurogenomics/MSTExplorer
# (https://github.com/neurogenomics/MSTExplorer/releases/download/v0.1.10/phenomix_results.tsv.gz,
# sha256 f9c0deaf2c82c8a6ffdbf5993908606daec9b8e1effb07aedb7f11fb0c038a13, read 2026-12-06).
REAL_LINK_HEADER = "ctd,model_id,hpo_id,CellType,term,estimate,std.error,statistic,p,model_p,model_q,model_estimate,model_statistic,q,annotLevel,fold_change"


def links(path=REFS / "phenomix_results.csv", q_max=0.05, estimate_above=0):
    return refs.read_links(path, DEFAULTS["link_columns"], DEFAULTS["link_q_column"], q_max, DEFAULTS["link_estimate_column"], estimate_above)


# ----------------------------------------------------------------- bundle


def test_bundle_loads_and_names_every_file():
    bundle = refs.load_bundle(REFS, DEFAULTS["refs_manifest"])
    assert bundle["synthetic"] is True
    assert set(bundle["files"]) == {"phenotype_celltype", "celltype_map", "hpo", "anatomy", "tissue_expression", "tissue_map"}
    assert all(entry["abs"].is_file() for entry in bundle["files"].values())


def test_bundle_refuses_a_file_that_changed(tmp_path):
    shutil.copytree(REFS, tmp_path / "refs")
    with (tmp_path / "refs" / "celltype_maps.tsv").open("a", encoding="utf-8") as handle:
        handle.write("SyntheticAtlasOne\tExtra\tCL:9999995\tsynthetic cell type E\n")
    with pytest.raises(refs.RefsError, match="sha256"):
        refs.load_bundle(tmp_path / "refs", DEFAULTS["refs_manifest"])


def test_bundle_refuses_a_missing_folder_and_a_missing_entry(tmp_path):
    with pytest.raises(refs.RefsError, match="pem_prepare_refs"):
        refs.load_bundle(tmp_path / "nowhere", DEFAULTS["refs_manifest"])
    shutil.copytree(REFS, tmp_path / "refs")
    manifest = json.loads((tmp_path / "refs" / "pem_refs.json").read_text())
    del manifest["files"]["tissue_map"]
    (tmp_path / "refs" / "pem_refs.json").write_text(json.dumps(manifest))
    with pytest.raises(refs.RefsError, match="tissue_map"):
        refs.load_bundle(tmp_path / "refs", DEFAULTS["refs_manifest"])


# ------------------------------------------------------- the links table


def test_known_answer_the_defaults_name_the_real_column_line():
    """The table is comma-separated although its name ends in .tsv.gz; the column line is
    that of the real file (see REAL_LINK_HEADER above for the file and the date)."""
    assert ",".join(DEFAULTS["link_columns"]) == REAL_LINK_HEADER
    assert DEFAULTS["link_q_column"] == "q" and DEFAULTS["link_q_column"] in DEFAULTS["link_columns"]
    assert (REFS / "phenomix_results.csv").read_text(encoding="utf-8").split("\n")[0] == REAL_LINK_HEADER


def test_links_keep_significant_rows_and_remember_every_tested_phenotype():
    table = links()
    assert sorted(table["tested"]) == ["HP:0000252", "HP:0001159", "HP:0001250", "HP:0001363"]
    assert sorted(table["links"]) == ["HP:0000252", "HP:0001159", "HP:0001250"]  # HP:0001363 was tested and has none
    syndactyly = table["links"]["HP:0001159"]
    assert [(row["ctd"], row["celltype"], row["q"]) for row in syndactyly] == [("SyntheticAtlasOne", "Synthetic_cells_A", 0.0004), ("SyntheticAtlasTwo", "Adult_Synthetic_cell_A", 0.012)]
    assert all(row["line"] in (REFS / "phenomix_results.csv").read_text().split("\n") for row in syndactyly)
    assert table["n_rows"] == 9
    # q alone (what the paper counts) against what the skill takes for a link: the demo's ninth
    # row, craniosynostosis with cell type B, has q 0.004 and a negative coefficient
    assert (table["n_significant"], table["n_significant_phenotypes"], table["n_significant_celltypes"]) == (6, 4, 5)
    assert (table["n_links"], table["n_not_positive"], table["n_not_positive_phenotypes"], table["n_unusable_estimate"]) == (5, 1, 1, 0)
    assert all(row["estimate"] > 0 for found in table["links"].values() for row in found)


def test_known_answer_a_negative_association_is_not_a_link(tmp_path):
    """The expected answers come from MSTExplorer's own target filter, worked by hand, not
    from this skill's code. R/add_logfc.R at commit a2560ebab468364f07be518c75eb23a62df84f4d
    (the head of neurogenomics/MSTExplorer, package version 1.0.11; fetched 2026-12-13):

        results$logFC <- results[[effect_var]]+abs(min(results[[effect_var]]))
        results$logFC <- log2(results$logFC/mean(results$logFC))

    with effect_var="estimate", and R/prioritise_targets.R of the same commit keeps
    'results[q<=q_threshold,]' (q_threshold = 0.05) and then
    'results[get(effect_var)>=effect_threshold,]' (effect_var="logFC", effect_threshold = 1).

    Four rows, all with q below 0.05, estimates -0.06, 0.02, 0.10 and 0.30. Shifted by
    abs(min) = 0.06 they are 0, 0.08, 0.16 and 0.36, mean 0.15; logFC = log2(0 / 0.15) = -Inf,
    log2(0.08 / 0.15) = -0.91, log2(0.16 / 0.15) = 0.09 and log2(0.36 / 0.15) = 1.26. The
    source keeps the last row alone: the row with the negative coefficient is no link, the
    strongest positive one is. On the published table (release v0.1.10) the same filter keeps
    12,099 rows, none with a negative estimate (counted 2026-12-13, VALIDATION.md).

    The two weak positive rows are where this skill is deliberately looser than that filter,
    which was made to rank therapy targets: it takes the sign only (pem_defaults.json,
    link_estimate_above)."""
    estimates = {"Cells_A": "-0.06", "Cells_B": "0.02", "Cells_C": "0.10", "Cells_D": "0.30"}
    lines = [REAL_LINK_HEADER] + [f"AtlasOne,{n},HP:0001159,{cell},x,{estimate},0.01,1.5,0.0001,0.0001,0.001,0.1,1.5,0.001,2,1.1" for n, (cell, estimate) in enumerate(estimates.items())]
    path = tmp_path / "four.csv"
    path.write_text("\n".join(lines) + "\n")
    table = links(path)
    linked = {row["celltype"] for row in table["links"]["HP:0001159"]}
    assert "Cells_A" not in linked          # the source drops it: logFC is -Inf
    assert "Cells_D" in linked              # the source keeps it: logFC 1.26 >= 1
    assert linked == {"Cells_B", "Cells_C", "Cells_D"}   # this skill's rule: every positive coefficient
    assert (table["n_significant"], table["n_links"], table["n_not_positive"]) == (4, 3, 1)
    assert table["tested"] == {"HP:0001159"}


def test_a_phenotype_with_negative_rows_only_was_tested_and_has_no_link(tmp_path):
    path = tmp_path / "one.csv"
    path.write_text(REAL_LINK_HEADER + "\nAtlasOne,1,HP:0001159,Cells_A,x,-0.2,0.01,-9.5,0.0001,0.0001,0.001,-0.2,-9.5,0.001,2,0.1\n")
    table = links(path)
    assert table["links"] == {} and table["tested"] == {"HP:0001159"}
    assert (table["n_significant"], table["n_links"], table["n_not_positive"], table["n_not_positive_phenotypes"]) == (1, 0, 1, 1)


@pytest.mark.parametrize("estimate", ["NA", "", "nan", "inf", "-inf", "0", "-0.0", "-1e-300"])
def test_an_estimate_that_is_not_a_positive_number_is_never_a_link(tmp_path, estimate):
    """Zero is no direction, and a coefficient that cannot be read says nothing: neither is a
    link, and neither is silently dropped from the counts."""
    path = tmp_path / "one.csv"
    path.write_text(REAL_LINK_HEADER + f"\nAtlasOne,1,HP:0001159,Cells_A,x,{estimate},0.01,1.5,0.0001,0.0001,0.001,0.1,1.5,0.001,2,1.1\n")
    table = links(path)
    assert table["links"] == {} and table["n_significant"] == 1 and table["n_links"] == 0
    assert table["n_not_positive"] + table["n_unusable_estimate"] == 1
    assert table["n_unusable_estimate"] == (1 if estimate in ("NA", "", "nan", "inf", "-inf") else 0)


def test_the_cut_of_a_bundle_is_checked_against_the_threshold():
    """A bundle's table cut to q below 0.05 cannot serve a threshold of 0.1 (rows would be
    missing without a word); it serves 0.05 and anything stricter."""
    refs.check_cut({"kept_q_below": 0.05}, 0.05)
    refs.check_cut({"kept_q_below": 0.05}, 0.01)
    refs.check_cut({}, 0.9)                     # a full table serves any threshold
    with pytest.raises(refs.RefsError, match="link_q_max"):
        refs.check_cut({"kept_q_below": 0.05}, 0.1)


def test_links_threshold_is_strict_and_a_gzip_file_reads_the_same(tmp_path):
    """Schilder 2026 (doi 10.1186/s13073-026-01692-0), Results: 'significant-only results at
    FDR < 0.05': a row at exactly the cut-off is not significant."""
    assert sum(len(v) for v in links(q_max=0.012)["links"].values()) == 4
    assert links(q_max=0.012)["n_significant"] == 5   # with the negative row at q 0.004
    packed = tmp_path / "phenomix_results.tsv.gz"
    packed.write_bytes(gzip.compress((REFS / "phenomix_results.csv").read_bytes()))
    assert links(packed) == links()


def test_links_refuse_another_layout(tmp_path):
    text = (REFS / "phenomix_results.csv").read_text()
    tabbed = tmp_path / "tabbed.csv"
    tabbed.write_text(text.replace(",", "\t"))
    with pytest.raises(refs.RefsError, match="column line"):
        links(tabbed)
    ragged = tmp_path / "ragged.csv"
    ragged.write_text(text + "SyntheticAtlasOne,9,HP:0000252\n")
    with pytest.raises(refs.RefsError, match="16"):
        links(ragged)


@pytest.mark.parametrize("q", ["NA", "", "nan", "inf", "-inf", "-0.01"])
def test_a_q_value_that_is_not_a_probability_is_never_a_link(tmp_path, q):
    text = REAL_LINK_HEADER + f"\nSyntheticAtlasOne,1,HP:0001159,Synthetic_cells_A,x,0.1,0.01,1.5,0.001,0.001,0.01,0.1,1.5,{q},2,1.1\n"
    path = tmp_path / "one.csv"
    path.write_text(text)
    table = links(path)
    assert table["links"] == {} and table["tested"] == {"HP:0001159"} and table["n_unusable_q"] == 1
    assert table["n_significant"] == 0 and table["n_not_positive"] == 0


@given(st.lists(st.tuples(st.sampled_from(["HP:0000001", "HP:0000002", "HP:0000003"]), st.sampled_from(["Cells_A", "Adult_Cells_B", "Cells_C"]),
                          st.one_of(st.floats(min_value=0, max_value=1, allow_nan=False), st.just(float("nan"))),
                          st.one_of(st.floats(min_value=-1, max_value=1, allow_nan=False), st.just(0.0), st.just(float("nan")), st.just(float("inf")), st.just(float("-inf")))),
                max_size=12),
       st.randoms(use_true_random=False))
@settings(deadline=None, max_examples=80)
def test_property_links_round_trip_and_do_not_depend_on_row_order(tmp_path_factory, rows, rng):
    """Every row written comes back: as a link exactly when its q is below the cut-off and
    its estimate is a finite number above zero, whatever the other rows are (no row borrows
    another row's sign); the counts add up; and the result is the same for any row order."""
    folder = tmp_path_factory.mktemp("links")

    def write(order, name):
        lines = [REAL_LINK_HEADER] + [f"AtlasOne,{n},{hpo},{cell},x,{estimate!r},0.01,1.5,0.001,0.001,0.01,0.1,1.5,{q!r},2,1.1" for n, (hpo, cell, q, estimate) in order]
        (folder / name).write_text("\n".join(lines) + "\n")
        return links(folder / name)

    numbered = list(enumerate(rows))
    table = write(numbered, "a.csv")
    shuffled = list(numbered)
    rng.shuffle(shuffled)
    again = write(shuffled, "b.csv")
    assert table["tested"] == {hpo for hpo, _, _, _ in rows} == again["tested"]
    expected = sorted((hpo, cell, q, estimate) for hpo, cell, q, estimate in rows if q < 0.05 and math.isfinite(estimate) and estimate > 0)
    assert sorted((hpo, row["celltype"], row["q"], row["estimate"]) for hpo, found in table["links"].items() for row in found) == expected
    assert {hpo: sorted(row["line"] for row in found) for hpo, found in table["links"].items()} == {hpo: sorted(row["line"] for row in found) for hpo, found in again["links"].items()}
    significant = [row for row in rows if row[2] < 0.05]
    assert table["n_significant"] == len(significant) == table["n_links"] + table["n_not_positive"] + table["n_unusable_estimate"]
    assert table["n_links"] == len(expected)
    assert {key: value for key, value in table.items() if key.startswith("n_")} == {key: value for key, value in again.items() if key.startswith("n_")}


def test_celltype_map_reads_the_four_columns():
    table = refs.read_celltype_map(REFS / "celltype_maps.tsv")
    assert table[("SyntheticAtlasTwo", "Synthetic_cell_A")]["cl_id"] == "CL:9999999"
    assert table[("SyntheticAtlasOne", "Synthetic_cells_D")] == {"cl_id": "CL:9999996", "cl_name": "synthetic cell type D", "line": "SyntheticAtlasOne\tSynthetic_cells_D\tCL:9999996\tsynthetic cell type D"}
    assert len(table) == 6


def test_celltype_map_refuses_one_name_with_two_cell_types(tmp_path):
    path = tmp_path / "maps.tsv"
    path.write_text("ctd\tauthor_celltype\tcl_id\tcl_name\nA\tx\tCL:9999999\ta\nA\tx\tCL:9999998\tb\n")
    with pytest.raises(refs.RefsError, match="twice"):
        refs.read_celltype_map(path)


# ------------------------------------------------------------- ontologies


def test_obo_reader_keeps_parents_alternative_ids_and_anatomy_links():
    hpo = refs.read_obo(REFS / "hp-base.obo")
    assert hpo["data_version"] == "hp/releases/2026-09-01/hp-base.owl"
    terms = hpo["terms"]
    assert terms["HP:0000486"]["name"] == "Strabismus" and terms["HP:0000486"]["is_a"] == ["HP:0000478"] and terms["HP:0000486"]["alt_id"] == ["HP:0000487"]
    assert terms["HP:0001363"]["anatomy"] == [("RO:0002314", "UBERON:9999999"), ("RO:0002503", "UBERON:9999994")]
    assert terms["HP:0000487"]["obsolete"] is True
    assert "intersection_of: RO:0002314 UBERON:9999999" in terms["HP:0001363"]["lines"]
    assert "has_part" not in terms  # a [Typedef] stanza is not a term


def test_below_follows_is_a_and_part_of():
    uberon = refs.read_obo(REFS / "uberon-basic.obo")["terms"]
    below = refs.Below(uberon, ["part_of"])
    assert below.get("UBERON:9999999") == {"UBERON:9999999", "UBERON:9999991", "UBERON:9999992"}
    assert below.get("UBERON:9999991") == {"UBERON:9999991"}
    assert len(below.get("UBERON:9999990")) == 9
    assert refs.Below(uberon, []).get("UBERON:9999999") == {"UBERON:9999999", "UBERON:9999991"}
    assert below.get("UBERON:0000000") == {"UBERON:0000000"}


def test_primary_ids_resolve_alternative_ids():
    terms = refs.read_obo(REFS / "hp-base.obo")["terms"]
    assert refs.primary_id("HP:0000487", terms) == "HP:0000486"
    assert refs.primary_id("HP:0000486", terms) == "HP:0000486"
    assert refs.primary_id("HP:9999999", terms) is None


# ---------------------------------------------------------- tissue tables


def test_known_answer_gct_layout_of_the_gtex_median_table():
    """GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz (listed by
    https://gtexportal.org/api/v2/dataset/openAccessFilesMetadata?project_id=adult-gtex, read
    2026-12-06) begins '#1.2', then '59033<TAB>68', then a column line that starts
    'Name<TAB>Description<TAB>Adipose_Subcutaneous'; its rows are named by versioned Ensembl
    identifiers such as 'ENSG00000223972.5' and, on chromosome Y's pseudo-autosomal copies,
    by names such as 'ENSG00000228572.7_PAR_Y'. The synthetic table has the same three first
    lines in form, and the reader keys rows by the identifier without its version."""
    gct = refs.read_gct(REFS / "gene_median_tpm.gct")
    assert gct["columns"][0] == "Synthetic_Tissue_A" and len(gct["columns"]) == 9
    assert gct["header"].startswith("Name\tDescription\t")
    assert sorted(gct["by_ensembl"]) == ["ENSG99999999901", "ENSG99999999902", "ENSG99999999903", "ENSG99999999905", "ENSG99999999906", "ENSG99999999908"]
    row = gct["by_ensembl"]["ENSG99999999903"]
    assert len(row) == 1 and row[0]["name"] == "ENSG99999999903.2" and row[0]["values"]["Whole_Blood"] == 8.1
    assert row[0]["line"].split("\t")[:3] == ["ENSG99999999903.2", "FAKE3", "40.2"]
    assert len(gct["by_symbol"]["FAKE3"]) == 2  # the _PAR_Y row shares the symbol, not the identifier


def test_gct_refuses_counts_that_do_not_match_the_file(tmp_path):
    text = (REFS / "gene_median_tpm.gct").read_text()
    path = tmp_path / "short.gct"
    path.write_text("\n".join(text.split("\n")[:-2]) + "\n")
    with pytest.raises(refs.RefsError, match="rows"):
        refs.read_gct(path)
    path.write_text(text.replace("#1.2", "#1.3", 1))
    with pytest.raises(refs.RefsError, match="#1.2"):
        refs.read_gct(path)


def test_a_value_that_is_not_a_number_is_missing_not_zero(tmp_path):
    text = (REFS / "gene_median_tpm.gct").read_text().replace("\t8.1\t", "\tNA\t")
    path = tmp_path / "na.gct"
    path.write_text(text)
    assert refs.read_gct(path)["by_ensembl"]["ENSG99999999903"][0]["values"]["Whole_Blood"] is None


def test_tissue_map_reads_the_api_layout():
    """Fields 'tissueSiteDetailId' and 'ontologyId' under 'data', as
    https://gtexportal.org/api/v2/dataset/tissueSiteDetail?datasetId=gtex_v10 returned them on
    2026-12-06; two of its 54 records carry an EFO identifier, which is no anatomy term."""
    tissues = refs.read_tissue_map(REFS / "tissueSiteDetail.json")
    assert tissues["Whole_Blood"] == {"ontology_id": "UBERON:9999997", "label": "Whole Blood"}
    assert tissues["Cells_Synthetic_line"]["ontology_id"] == "EFO:9999999"
    assert "Synthetic_Tissue_A_Subsite" not in tissues and len(tissues) == 8
