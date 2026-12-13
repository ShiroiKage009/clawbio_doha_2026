"""Tests for wic_checks: build and contig names, samples against the pedigree, read groups, and the
annotation fields present."""

from __future__ import annotations

import pytest
from hypothesis import given
from hypothesis import strategies as st

from wic_test_helpers import DEMO_PED

GRCH38 = None


@pytest.fixture()
def grch38(defaults):
    return list(defaults["grch38_primary_contig_lengths"].items())


def _statuses(found):
    return {(c["check"], c["subject"]): c["status"] for c in found}


def test_grch38_headers_pass(checks, defaults, grch38):
    found = checks.contig_checks({"a.vcf.gz": grch38, "b.bam": grch38}, defaults, cut_reference=False)
    assert {c["status"] for c in found} == {"pass"}


def test_a_length_that_differs_between_files_fails(checks, defaults, grch38):
    other = [(n, ln + 1 if n == "chr2" else ln) for n, ln in grch38]
    found = checks.contig_checks({"a.vcf.gz": grch38, "b.bam": other}, defaults, cut_reference=False)
    bad = [c for c in found if c["status"] == "fail"]
    assert bad and any("chr2" in c["detail"] for c in bad)


def test_a_cut_reference_fails_unless_declared(checks, defaults):
    """The step 0.5 test data use a reference cut from GRCh38 (chr1 34001 bp; contracts/README.md)."""
    cut = [("chr1", 34001), ("chrX", 35001), ("chrM", 16569)]
    strict = checks.contig_checks({"a.vcf.gz": cut, "b.bam": cut}, defaults, cut_reference=False)
    assert any(c["check"] == "genome build" and c["status"] == "fail" for c in strict)
    lenient = checks.contig_checks({"a.vcf.gz": cut, "b.bam": cut}, defaults, cut_reference=True)
    assert [c["status"] for c in lenient if c["check"] == "genome build"] == ["warn"]
    assert all(c["status"] in ("pass", "warn") for c in lenient)


def test_contigs_without_the_chr_prefix_fail(checks, defaults, grch38):
    plain = [(n.replace("chr", "") if n != "chrM" else "MT", ln) for n, ln in grch38]
    found = checks.contig_checks({"a.vcf.gz": plain}, defaults, cut_reference=False)
    assert any(c["check"] == "contig names" and c["status"] == "fail" for c in found)


def test_a_vcf_without_contig_lines_fails(checks, defaults, grch38):
    found = checks.contig_checks({"a.vcf.gz": [], "b.bam": grch38}, defaults, cut_reference=False)
    assert _statuses(found)[("contig names", "a.vcf.gz")] == "fail"


@given(st.permutations(["a.vcf.gz", "b.vcf.gz", "c.bam"]))
def test_contig_checks_do_not_depend_on_file_order(checks, defaults, order):
    lengths = {"chr1": 248956422, "chr2": 242193529}
    headers = {"a.vcf.gz": list(lengths.items()), "b.vcf.gz": [("chr1", 248956422), ("chr2", 5)], "c.bam": list(lengths.items())}
    one = checks.contig_checks({k: headers[k] for k in order}, defaults, cut_reference=False)
    two = checks.contig_checks(headers, defaults, cut_reference=False)
    assert sorted(map(str, one)) == sorted(map(str, two))


def _vcf_info(name, cls, samples):
    return {"name": name, "variant_class": cls, "samples": samples}


def test_samples_against_the_pedigree(checks):
    trio = ["PROBAND", "MOTHER", "FATHER"]
    good = checks.sample_checks([_vcf_info("snv.vcf.gz", "snv_indel", trio), _vcf_info("sv.vcf.gz", "sv_cnv", trio)], DEMO_PED)
    assert {c["status"] for c in good} == {"pass"}
    missing = checks.sample_checks([_vcf_info("snv.vcf.gz", "snv_indel", ["PROBAND", "MOTHER"])], DEMO_PED)
    assert any(c["status"] == "fail" and "FATHER" in c["detail"] for c in missing)
    stranger = checks.sample_checks([_vcf_info("snv.vcf.gz", "snv_indel", trio + ["UNCLE"])], DEMO_PED)
    assert any(c["status"] == "fail" and "UNCLE" in c["detail"] for c in stranger)


def test_read_groups_against_the_pedigree(checks):
    headers = {"P.bam": ["PROBAND"], "M.bam": ["MOTHER"], "F.cram": ["FATHER"]}
    found = checks.alignment_checks({k: {"read_group_samples": v, "index": True} for k, v in headers.items()}, DEMO_PED)
    assert {c["status"] for c in found} == {"pass"}
    swapped = {"P.bam": ["MOTHER"], "M.bam": ["MOTHER"], "F.cram": ["FATHER"]}
    found = checks.alignment_checks({k: {"read_group_samples": v, "index": True} for k, v in swapped.items()}, DEMO_PED)
    assert any(c["status"] == "fail" for c in found)
    assert any(c["status"] == "not_assessed" and c["subject"] == "PROBAND" for c in found)
    two = checks.alignment_checks({"P.bam": {"read_group_samples": ["PROBAND", "MOTHER"], "index": True}}, DEMO_PED)
    assert any(c["status"] == "fail" and "one sample" in c["detail"] for c in two)
    no_index = checks.alignment_checks({"P.bam": {"read_group_samples": ["PROBAND"], "index": False}}, DEMO_PED)
    assert any(c["check"] == "alignment index" and c["status"] == "warn" for c in no_index)


def test_annotation_fields(checks, defaults):
    snv = {"name": "snv.vcf.gz", "variant_class": "snv_indel", "info_ids": ["CSQ", "FOUND_IN"], "format_ids": ["GT", "AD"]}
    found = checks.field_checks([snv], defaults)
    warn = [c for c in found if c["status"] == "warn"]
    assert any("RankScore" in c["detail"] for c in warn)
    assert not any(c["status"] == "fail" for c in found)
    no_gt = dict(snv, format_ids=["AD"])
    assert any(c["status"] == "fail" and "GT" in c["detail"] for c in checks.field_checks([no_gt], defaults))
    stranger = {"name": "s.vcf.gz", "variant_class": "repeat_expansion", "info_ids": ["END"], "format_ids": ["GT"]}
    assert any(c["status"] == "fail" and "REPID" in c["detail"] for c in checks.field_checks([stranger], defaults))
