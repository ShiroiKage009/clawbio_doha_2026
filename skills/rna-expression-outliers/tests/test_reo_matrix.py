"""Tests of reo_matrix: the count matrix, the sample metadata, the gene list and the cohort-size gate."""

from __future__ import annotations

import random

import pytest
from hypothesis import HealthCheck, given, settings
from hypothesis import strategies as st

from reo_test_helpers import cohort, write_gct, write_matrix, write_metadata

# ------------------------------------------------------------------ count matrix


@pytest.mark.parametrize("name,sep", [("counts.tsv", "\t"), ("counts.csv", ","), ("counts.tsv.gz", "\t"), ("counts.csv.gz", ",")])
def test_reads_tsv_csv_and_gzip(matrix, tmp_path, name, sep):
    genes, samples, values = cohort(3)
    m = matrix.read_counts(write_matrix(tmp_path / name, genes, samples, values, sep=sep))
    assert m.genes == tuple(genes)
    assert m.samples == tuple(samples)
    assert [list(r) for r in m.counts] == values
    assert m.symbols == {}


def test_reads_the_gtex_gct_layout_and_keeps_its_symbols(matrix, tmp_path):
    genes, samples, values = cohort(3, genes=2)
    m = matrix.read_counts(write_gct(tmp_path / "x.gct.gz", genes, ["FAKEA", "FAKEB"], samples, values))
    assert m.genes == tuple(genes) and m.samples == tuple(samples)
    assert m.symbols == {genes[0]: "FAKEA", genes[1]: "FAKEB"}
    assert m.layout == "gct"


def test_reads_the_featurecounts_layout_without_its_annotation_columns(matrix, tmp_path):
    """Layout of a featureCounts 2.0.6 run on this machine (quay.io/biocontainers/subread:2.0.6--he4a0461_2,
    2026-12-06): a '# Program:featureCounts' line, then Geneid, Chr, Start, End, Strand, Length and one
    column per alignment file. Rows here are synthetic."""
    path = tmp_path / "counts.txt"
    path.write_text('# Program:featureCounts v2.0.6; Command:"featureCounts" "-F" "SAF"\n'
                    "Geneid\tChr\tStart\tEnd\tStrand\tLength\ts1\ts2\n"
                    "G1\tchr1\t1\t100\t+\t100\t1\t1\nG2\tchr1;chr1\t200;250\t240;300\t+;+\t91\t0\t7\n", encoding="utf-8")
    m = matrix.read_counts(path)
    assert m.layout == "featurecounts" and m.samples == ("s1", "s2") and m.counts == ((1, 1), (0, 7))


def test_integral_decimals_are_counts_but_fractions_are_refused(matrix, tmp_path):
    genes, samples, _ = cohort(2, genes=1)
    m = matrix.read_counts(write_matrix(tmp_path / "a.tsv", genes, samples, [["3.0", "4"]]))
    assert m.counts == ((3, 4),)
    with pytest.raises(matrix.InputError, match="whole"):
        matrix.read_counts(write_matrix(tmp_path / "b.tsv", genes, samples, [["3.5", "4"]]))


@pytest.mark.parametrize("cell", ["-1", "NA", "", "abc", "inf", "nan"])
def test_negative_missing_or_text_counts_are_refused(matrix, tmp_path, cell):
    genes, samples, _ = cohort(2, genes=1)
    with pytest.raises(matrix.InputError):
        matrix.read_counts(write_matrix(tmp_path / "c.tsv", genes, samples, [[cell, "4"]]))


def test_duplicate_genes_and_samples_are_refused(matrix, tmp_path):
    with pytest.raises(matrix.InputError, match="twice"):
        matrix.read_counts(write_matrix(tmp_path / "g.tsv", ["G1", "G1"], ["A", "B"], [[1, 2], [3, 4]]))
    with pytest.raises(matrix.InputError, match="twice"):
        matrix.read_counts(write_matrix(tmp_path / "s.tsv", ["G1"], ["A", "A"], [[1, 2]]))


def test_ragged_rows_and_empty_files_are_refused(matrix, tmp_path):
    path = tmp_path / "r.tsv"
    path.write_text("gene\tA\tB\nG1\t1\n", encoding="utf-8")
    with pytest.raises(matrix.InputError, match="cells"):
        matrix.read_counts(path)
    empty = tmp_path / "e.tsv"
    empty.write_text("gene\tA\tB\n", encoding="utf-8")
    with pytest.raises(matrix.InputError, match="no gene"):
        matrix.read_counts(empty)


def test_sample_names_must_be_identifiers(matrix, tmp_path):
    with pytest.raises(matrix.InputError, match="sample"):
        matrix.read_counts(write_matrix(tmp_path / "n.tsv", ["G1"], ["A B", "C"], [[1, 2]]))


# ------------------------------------------------------------------ gene identifier type


def test_gene_identifier_type_is_recorded(matrix):
    assert matrix.gene_id_type(["ENSG00000141510.18", "ENSG00000012048.23_PAR_Y"]) == "ensembl_versioned"
    assert matrix.gene_id_type(["ENSG00000141510", "ENSG00000012048"]) == "ensembl"
    assert matrix.gene_id_type(["FAKE1", "FAKE2"]) == "symbol"
    with pytest.raises(matrix.InputError, match="mix"):
        matrix.gene_id_type(["ENSG00000141510", "FAKE2"])


# ------------------------------------------------------------------ metadata and cohort


def test_metadata_needs_sample_id_and_unique_rows(matrix, tmp_path):
    md = matrix.read_metadata(write_metadata(tmp_path / "m.tsv", ["A", "B"], {"sex": ["F", "M"], "batch": [1, 2]}))
    assert [r["sample_id"] for r in md] == ["A", "B"] and md[0]["sex"] == "F"
    csv = matrix.read_metadata(write_metadata(tmp_path / "m.csv", ["A", "B"], sep=","))
    assert [r["sample_id"] for r in csv] == ["A", "B"]
    bad = tmp_path / "bad.tsv"
    bad.write_text("id\tsex\nA\tF\n", encoding="utf-8")
    with pytest.raises(matrix.InputError, match="sample_id"):
        matrix.read_metadata(bad)
    with pytest.raises(matrix.InputError, match="twice"):
        matrix.read_metadata(write_metadata(tmp_path / "d.tsv", ["A", "A"]))


def test_matrix_and_metadata_must_hold_the_same_samples(matrix, tmp_path):
    genes, samples, values = cohort(3)
    m = matrix.read_counts(write_matrix(tmp_path / "c.tsv", genes, samples, values))
    matrix.check_samples(m, matrix.read_metadata(write_metadata(tmp_path / "ok.tsv", list(reversed(samples)))))
    with pytest.raises(matrix.InputError, match="S03"):
        matrix.check_samples(m, matrix.read_metadata(write_metadata(tmp_path / "less.tsv", samples[:2])))
    with pytest.raises(matrix.InputError, match="X9"):
        matrix.check_samples(m, matrix.read_metadata(write_metadata(tmp_path / "more.tsv", [*samples, "X9"])))


def test_cohort_gate_follows_the_drop_documentation(matrix, defaults):
    """DROP's documentation (https://gagneurlab-drop.readthedocs.io/en/latest/prepare.html, read
    2026-12-06): 'Aberrant expression groups must have at least `10` samples per group'; nf-core/drop
    1.0.0 nextflow_schema.json, ae_min_ids: 'We recommend at least 50.'"""
    assert matrix.cohort_gate(9, defaults)["status"] == "not_assessable"
    ten = matrix.cohort_gate(10, defaults)
    assert ten["status"] == "assessable" and ten["warning"] and "50" in ten["warning"]
    fifty = matrix.cohort_gate(50, defaults)
    assert fifty["status"] == "assessable" and fifty["warning"] is None
    assert (ten["minimum"], ten["recommended"]) == (10, 50)


# ------------------------------------------------------------------ gene list


def test_gene_list_reads_one_per_line_or_a_candidates_table(matrix, tmp_path):
    plain = tmp_path / "genes.txt"
    plain.write_text("# genes\nFAKE1\nENSG00000141510.18\n\n", encoding="utf-8")
    assert matrix.read_genes(plain) == [{"ensembl": None, "symbol": "FAKE1", "label": "FAKE1"},
                                        {"ensembl": "ENSG00000141510", "symbol": None, "label": "ENSG00000141510"}]
    table = tmp_path / "candidates.tsv"
    table.write_text("#contract=candidates/x\ncase_id\tgene_id\tgene_symbol\tensembl_gene_id\nC1\tHGNC:1\tFAKE1\tENSG00000141510\nC1\tHGNC:1\tFAKE1\tENSG00000141510\n",
                     encoding="utf-8")
    assert matrix.read_genes(table) == [{"ensembl": "ENSG00000141510", "symbol": "FAKE1", "label": "FAKE1"}]


# ------------------------------------------------------------------ properties


_counts = st.lists(st.lists(st.integers(0, 10**7), min_size=2, max_size=6), min_size=1, max_size=6)


@settings(max_examples=60, deadline=None, suppress_health_check=[HealthCheck.function_scoped_fixture])
@given(table=_counts, gz=st.booleans(), sep=st.sampled_from(["\t", ","]))
def test_parser_round_trips_any_count_matrix(matrix, tmp_path, table, gz, sep):
    width = len(table[0])
    table = [row[:width] + [0] * (width - len(row)) for row in table]
    genes = [f"G{i}" for i in range(len(table))]
    samples = [f"S{j}" for j in range(width)]
    path = write_matrix(tmp_path / ("p.csv.gz" if gz else "p.csv"), genes, samples, table, sep=sep)
    m = matrix.read_counts(path)
    assert m.genes == tuple(genes) and m.samples == tuple(samples)
    assert [list(r) for r in m.counts] == table
    out = tmp_path / "w.tsv"
    matrix.write_counts(m, out)
    again = matrix.read_counts(out)
    assert (again.genes, again.samples, again.counts) == (m.genes, m.samples, m.counts)


@settings(max_examples=60, deadline=None, suppress_health_check=[HealthCheck.function_scoped_fixture])
@given(seed=st.integers(0, 10**6), n=st.integers(2, 8), g=st.integers(1, 8))
def test_canonical_matrix_does_not_depend_on_row_or_column_order(matrix, tmp_path, seed, n, g):
    genes, samples, values = cohort(n, genes=g)
    rng = random.Random(seed)
    gi, si = list(range(g)), list(range(n))
    rng.shuffle(gi)
    rng.shuffle(si)
    a = matrix.read_counts(write_matrix(tmp_path / "a.tsv", genes, samples, values))
    b = matrix.read_counts(write_matrix(tmp_path / "b.tsv", [genes[i] for i in gi], [samples[j] for j in si],
                                        [[values[i][j] for j in si] for i in gi]))
    ca, cb = matrix.canonical(a), matrix.canonical(b)
    assert (ca.genes, ca.samples, ca.counts) == (cb.genes, cb.samples, cb.counts)
    assert matrix.matrix_digest(ca) == matrix.matrix_digest(cb)
