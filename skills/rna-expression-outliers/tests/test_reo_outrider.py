"""Tests of reo_outrider: an OUTRIDER results(all = TRUE) table to outliers.tsv rows (outliers/0.9)."""

from __future__ import annotations

import math
import random

import pytest
from hypothesis import example, given, settings
from hypothesis import strategies as st

from reo_test_helpers import SCHEMA_DIR, write_results

CUT = {"padj_cutoff": 0.05, "effect_cutoff": None, "effect_metric": "zScore"}
TOOL = ("OUTRIDER", "1.26.3")
ROLES = {"P1": "proband", "R1": "relative"}


def _line(gene, sample, padj, z=1.0, raw=10, norm=9.5, p=None):
    if p is None:
        p = padj / 10 if isinstance(padj, (int, float)) else "NA"
    return {"geneID": gene, "sampleID": sample, "pValue": p, "padjust": padj, "zScore": z, "l2fc": z / 2,
            "rawcounts": raw, "meanRawcounts": 11.0, "normcounts": norm, "meanCorrected": 10.0, "theta": 20.0, "aberrant": "FALSE",
            "AberrantBySample": 0, "AberrantByGene": 0, "padj_rank": 1, "foldChange": 1.0}


def _table(tmp_path, outrider, lines):
    return outrider.read_table(write_results(tmp_path / "res.tsv", lines))


# ------------------------------------------------------------------ the calling rule


def test_calling_rule_matches_outriders_aberrant_definition(outrider):
    """OUTRIDER 1.26.3 aberrant() (read from the package in the nf-core/drop 1.0.0 OUTRIDER image,
    2026-12-06): padj(object) <= padjCutoff, and abs(zScore(object)) >= zScoreCutoff. Both bounds
    are inclusive."""
    assert outrider.is_called(0.05, 0.0, 0.05, None) is True
    assert outrider.is_called(0.0500001, 9.0, 0.05, None) is False
    assert outrider.is_called(0.01, -2.0, 0.05, 2.0) is True
    assert outrider.is_called(0.01, 1.99, 0.05, 2.0) is False


def test_cut_offs_from_defaults_record_no_effect_cut_off_for_z_zero(outrider, defaults):
    """nf-core/drop 1.0.0 nextflow.config: ae_padj_cutoff = 0.05, ae_z_score_cutoff = 0. A zero
    z-score cut-off excludes nothing, and outliers/0.9 needs effect_cutoff null or above 0."""
    cut = outrider.call_cut(defaults)
    assert cut == {"padj_cutoff": 0.05, "effect_cutoff": None, "effect_metric": "zScore"}
    assert outrider.call_cut({**defaults, "z_score_cutoff": 2})["effect_cutoff"] == 2


_value = st.floats(0, 1) | st.just(float("nan")) | st.just(float("inf")) | st.none()


@given(padj=_value, effect=st.floats(-10, 10) | st.just(float("nan")) | st.none(), cutoff=st.floats(0.001, 0.999),
       effect_cutoff=st.none() | st.floats(0.01, 5))
@example(padj=float("nan"), effect=5.0, cutoff=0.05, effect_cutoff=None)
def test_missing_or_non_finite_values_never_call(outrider, padj, effect, cutoff, effect_cutoff):
    called = outrider.is_called(padj, effect, cutoff, effect_cutoff)
    if padj is None or not math.isfinite(padj):
        assert called is False
    if effect_cutoff is not None and (effect is None or not math.isfinite(effect)):
        assert called is False


@given(padj=st.floats(0, 1), effect=st.floats(-10, 10), cutoff=st.floats(0.001, 0.999), smaller=st.floats(0, 1), bigger=st.floats(0, 5))
def test_more_extreme_evidence_never_uncalls(outrider, padj, effect, cutoff, smaller, bigger):
    if outrider.is_called(padj, effect, cutoff, 1.0):
        assert outrider.is_called(padj * smaller, effect + math.copysign(bigger, effect), cutoff, 1.0)


@pytest.mark.parametrize("text,expected", [("ENSG00000215458.8_5", "ENSG00000215458"), ("ENSG00000012048.23_PAR_Y", "ENSG00000012048"),
                                           ("ENSG00000141510", "ENSG00000141510"), ("TP53", None), ("ENSG0000014151", None), ("", None)])
def test_ensembl_identifier_is_cut_at_the_version(outrider, text, expected):
    assert outrider.ensembl_id(text) == expected


# ------------------------------------------------------------------ rows


def test_every_tested_gene_of_the_case_is_written_called_or_not(outrider, cio, tmp_path):
    lines = [_line("ENSG90000000001.1", "P1", 0.001, z=-6.0), _line("ENSG90000000002.1", "P1", 0.9, z=0.2),
             _line("ENSG90000000001.1", "R1", 0.8), _line("ENSG90000000001.1", "C1", 0.0001, z=-7.0)]
    rows, skipped = outrider.expression_rows(_table(tmp_path, outrider, lines), ROLES, CUT, TOOL, "ensembl_versioned")
    assert skipped == {}
    out = outrider.contract_rows(rows, "CASE1", "GRCh38")
    assert [(r["sample_id"], r["gene_id"], r["is_outlier"]) for r in out] == [
        ("P1", "ENSG90000000001", True), ("P1", "ENSG90000000002", False), ("R1", "ENSG90000000001", False)]
    called = out[0]
    assert called["sample_role"] == "proband" and called["outlier_type"] == "expression" and called["padj_used"] == "padj"
    assert (called["padj_cutoff"], called["effect_cutoff"], called["effect_metric"], called["effect_size"]) == (0.05, None, "zScore", -6.0)
    assert (called["raw_counts"], called["norm_counts"], called["tool"], called["tool_version"]) == (10, 9.5, "OUTRIDER", "1.26.3")
    assert called["contig"] is None and called["variant_key"] is None and called["other_gene_names"] == []
    path = tmp_path / "outliers.tsv"
    schema = cio.load_schema("outliers", SCHEMA_DIR)
    cio.write_tsv(out, schema, path)
    assert cio.validate_file(path, schema) == []


def test_symbol_matrix_rows_are_unmapped_with_their_symbol(outrider, cio, tmp_path):
    rows, _ = outrider.expression_rows(_table(tmp_path, outrider, [_line("FAKE7", "P1", 0.2)]), ROLES, CUT, TOOL, "symbol")
    out = outrider.contract_rows(rows, None, "GRCh37")
    assert out[0]["gene_mapped"] is False and out[0]["gene_id"] is None and out[0]["gene_symbol"] == "FAKE7"
    schema = cio.load_schema("outliers", SCHEMA_DIR)
    assert cio.validate_rows(out, schema) == []


def test_gct_symbols_fill_gene_symbol(outrider, tmp_path):
    rows, _ = outrider.expression_rows(_table(tmp_path, outrider, [_line("ENSG90000000001.1", "P1", 0.2)]), ROLES, CUT, TOOL, "ensembl_versioned",
                                       symbols={"ENSG90000000001.1": "FAKEA"})
    assert rows[0]["gene_symbol"] == "FAKEA" and rows[0]["gene_id"] == "ENSG90000000001"


def test_a_version_collision_keeps_the_first_identifier_and_says_why(outrider, tmp_path):
    lines = [_line("ENSG90000000001.5_PAR_Y", "P1", 0.5), _line("ENSG90000000001.5", "P1", 0.01, z=-4)]
    rows, skipped = outrider.expression_rows(_table(tmp_path, outrider, lines), ROLES, CUT, TOOL, "ensembl_versioned")
    assert len(rows) == 1 and rows[0]["is_outlier"] is True, "ENSG...5 sorts before ENSG...5_PAR_Y, whatever the table order"
    assert skipped == {"identifier repeats another once the version is cut": 1}


def test_rows_without_padj_are_skipped_and_counted(outrider, tmp_path):
    rows, skipped = outrider.expression_rows(_table(tmp_path, outrider, [_line("ENSG90000000001.1", "P1", "NA")]), ROLES, CUT, TOOL, "ensembl_versioned")
    assert rows == [] and skipped == {"padj missing": 1}


def test_gene_list_restricts_the_rows_and_names_what_was_not_tested(outrider, tmp_path):
    lines = [_line("ENSG90000000001.1", "P1", 0.5), _line("ENSG90000000002.1", "P1", 0.5)]
    report = [{"ensembl": "ENSG90000000002", "symbol": None, "label": "ENSG90000000002"},
              {"ensembl": None, "symbol": "FAKEZ", "label": "FAKEZ"},
              {"ensembl": "ENSG90000000003", "symbol": None, "label": "ENSG90000000003"}]
    rows, _ = outrider.expression_rows(_table(tmp_path, outrider, lines), ROLES, CUT, TOOL, "ensembl_versioned", report=report)
    assert [r["gene_id"] for r in rows] == ["ENSG90000000002"]
    matrix_genes = ["ENSG90000000001.1", "ENSG90000000002.1", "ENSG90000000003.1"]
    tested = ["ENSG90000000001.1", "ENSG90000000002.1"]
    missing = outrider.untested(report, matrix_genes, tested, "ensembl_versioned", {})
    assert missing == [{"gene": "FAKEZ", "reason": "no Ensembl identifier to match the matrix's identifiers"},
                       {"gene": "ENSG90000000003", "reason": "did not pass the expression filter"}]


def test_a_list_gene_that_cannot_be_matched_says_so(outrider):
    """An Ensembl-only list against a symbol matrix (or the reverse) is not 'absent from the matrix'."""
    report = [{"ensembl": "ENSG90000000002", "symbol": None, "label": "ENSG90000000002"}]
    assert outrider.untested(report, ["FAKE1"], ["FAKE1"], "symbol", {}) == [
        {"gene": "ENSG90000000002", "reason": "no gene symbol to match the matrix's symbols"}]
    report = [{"ensembl": None, "symbol": "FAKEZ", "label": "FAKEZ"}]
    assert outrider.untested(report, ["ENSG90000000001.1"], ["ENSG90000000001.1"], "ensembl_versioned", {}) == [
        {"gene": "FAKEZ", "reason": "no Ensembl identifier to match the matrix's identifiers"}]


@settings(max_examples=50, deadline=None)
@given(seed=st.integers(0, 10**6))
def test_rows_do_not_depend_on_table_order(outrider, seed, tmp_path_factory):
    lines = [_line(f"ENSG9000000000{g}.1", s, (g + 1) / 20, z=g - 2) for g in range(5) for s in ("P1", "R1", "C1", "C2")]
    shuffled = lines[:]
    random.Random(seed).shuffle(shuffled)
    folder = tmp_path_factory.mktemp("order")
    a = outrider.contract_rows(outrider.expression_rows(outrider.read_table(write_results(folder / "a.tsv", lines)), ROLES, CUT, TOOL, "ensembl_versioned")[0], "C", "GRCh38")
    b = outrider.contract_rows(outrider.expression_rows(outrider.read_table(write_results(folder / "b.tsv", shuffled)), ROLES, CUT, TOOL, "ensembl_versioned")[0], "C", "GRCh38")
    assert a == b


# ------------------------------------------------------------------ known answer from a real OUTRIDER result


REAL_ROWS = [
    # geneID, sampleID, pValue, padjust, zScore, l2fc, rawcounts, normcounts, aberrant, foldChange
    ("ENSG00000142149.8_3", "HG00106", "0.217423666756886", "1", "1.11", "0.58", "30", "19.43", "TRUE", "1.49"),
    ("ENSG00000142192.20_5", "HG00106", "0.925351936389698", "1", "-0.05", "-0.06", "2765", "2503.09", "TRUE", "0.96"),
    ("ENSG00000215458.8_5", "HG00106", "0.689611613826721", "1", "0.48", "0.2", "30", "13.17", "TRUE", "1.15"),
]


def test_known_answer_real_outrider_rows(outrider, tmp_path):
    """Rows of a real OUTRIDER 1.26.3 result: DROP's OUTRIDER_results_all.Rds from the nf-core/drop
    1.0.0 test-profile run on this machine (/data/runs/smoke-drop/results/processed_results/
    aberrant_expression/v29/outrider/outrider/, exported with r/reo_export_outrider.R on
    2026-12-06; the file stays outside the repository). That run used ae_padj_cutoff 1 and
    ae_z_score_cutoff 0, and OUTRIDER flagged every row aberrant. The skill's rule must give the
    same flag at those cut-offs, and none of these rows at the default 0.05."""
    lines = [dict(zip(("geneID", "sampleID", "pValue", "padjust", "zScore", "l2fc", "rawcounts", "normcounts", "aberrant", "foldChange"), r))
             for r in REAL_ROWS]
    table = _table(tmp_path, outrider, lines)
    run_cut = {"padj_cutoff": 1.0, "effect_cutoff": None, "effect_metric": "zScore"}
    at_run, _ = outrider.expression_rows(table, {"HG00106": "proband"}, run_cut, TOOL, "ensembl_versioned")
    assert [r["is_outlier"] for r in at_run] == [line["aberrant"] == "TRUE" for line in lines]
    at_default, _ = outrider.expression_rows(table, {"HG00106": "proband"}, CUT, TOOL, "ensembl_versioned")
    assert [r["is_outlier"] for r in at_default] == [False, False, False]
    third = next(r for r in at_default if r["gene_id"] == "ENSG00000215458")
    assert (third["raw_counts"], third["norm_counts"], third["effect_size"], third["padj"]) == (30, 13.17, 0.48, 1.0)
    for line in lines:  # DROP results.R: foldChange := round(2^l2fc, 2)
        assert round(2 ** float(line["l2fc"]), 2) == float(line["foldChange"])
