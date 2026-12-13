"""Tests for wic_alignment: BAM and CRAM headers read without htslib."""

from __future__ import annotations

import gzip
import struct
import subprocess

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from wic_test_helpers import SAMTOOLS, SMOKE_RESULTS

needs_samtools = pytest.mark.skipif(SAMTOOLS is None, reason="needs samtools on PATH as the outside answer")


def _encode_bam_header(text: str, refs: list[tuple[str, int]]) -> bytes:
    """The BAM header as the SAM specification lays it out: magic, l_text, text, n_ref, then
    l_name, name with its NUL, l_ref for each reference."""
    raw = b"BAM\x01" + struct.pack("<i", len(text.encode())) + text.encode() + struct.pack("<i", len(refs))
    for name, length in refs:
        encoded = name.encode() + b"\x00"
        raw += struct.pack("<i", len(encoded)) + encoded + struct.pack("<i", length)
    return raw


names = st.text(alphabet="chrUn_0123456789XYMv", min_size=1, max_size=12)
samples = st.text(alphabet="ABCDEFGHIJ0123456789_-", min_size=1, max_size=10)


@settings(deadline=None)
@given(st.lists(st.tuples(names, st.integers(min_value=1, max_value=2**31 - 1)), min_size=1, max_size=6, unique_by=lambda r: r[0]),
       st.lists(samples, min_size=1, max_size=3))
def test_bam_header_round_trip(alignment, tmp_path_factory, refs, sms):
    text = "@HD\tVN:1.6\tSO:coordinate\n" + "".join(f"@SQ\tSN:{n}\tLN:{ln}\n" for n, ln in refs)
    text += "".join(f"@RG\tID:rg{i}\tSM:{s}\n" for i, s in enumerate(sms))
    path = tmp_path_factory.mktemp("b") / "x.bam"
    with gzip.open(path, "wb") as handle:
        handle.write(_encode_bam_header(text, refs))
    header = alignment.read_header(path)
    assert header["format"] == "BAM"
    assert header["contigs"] == refs
    assert header["read_group_samples"] == sorted(set(sms))


def test_not_an_alignment_file_is_an_error(alignment, tmp_path):
    path = tmp_path / "x.bam"
    path.write_bytes(b"not a bam at all")
    with pytest.raises(alignment.AlignmentError):
        alignment.read_header(path)
    with pytest.raises(alignment.AlignmentError, match="BAM or CRAM"):
        alignment.read_header(tmp_path / "x.sam")


@given(st.integers(min_value=0, max_value=2**32 - 1))
def test_itf8_round_trip(alignment, value):
    """CRAM's ITF8 integers: the count of leading 1 bits of the first byte gives the extra bytes."""
    assert alignment.read_itf8(alignment.encode_itf8(value), 0) == (value, len(alignment.encode_itf8(value)))


def _samtools_header(path):
    text = subprocess.run([SAMTOOLS, "view", "--no-PG", "-H", str(path)], capture_output=True, text=True, check=True).stdout
    contigs, sms = [], set()
    for line in text.splitlines():
        fields = dict(f.split(":", 1) for f in line.split("\t")[1:] if ":" in f)
        if line.startswith("@SQ"):
            contigs.append((fields["SN"], int(fields["LN"])))
        if line.startswith("@RG"):
            sms.add(fields["SM"])
    return contigs, sorted(sms)


@needs_samtools
@pytest.mark.parametrize("name", ["PROBAND_sorted_md.bam", "FATHER_sorted_md.cram"])
def test_demo_headers_match_samtools(alignment, demo_dir, name):
    """Outside answer: samtools view -H on the same file (BAM and CRAM written by samtools 1.19.2)."""
    path = demo_dir / "alignment" / name
    header = alignment.read_header(path, use_samtools=False)
    contigs, sms = _samtools_header(path)
    assert header["contigs"] == contigs
    assert header["read_group_samples"] == sms
    assert header["reader"] == "python"


def test_index_is_found_next_to_the_file(alignment, demo_dir):
    assert alignment.index_of(demo_dir / "alignment" / "PROBAND_sorted_md.bam").name == "PROBAND_sorted_md.bam.bai"
    assert alignment.index_of(demo_dir / "alignment" / "FATHER_sorted_md.cram").name == "FATHER_sorted_md.cram.crai"


def test_missing_index_is_none(alignment, demo_dir, tmp_path):
    import shutil
    copy = tmp_path / "PROBAND_sorted_md.bam"
    shutil.copy(demo_dir / "alignment" / "PROBAND_sorted_md.bam", copy)
    assert alignment.index_of(copy) is None


@pytest.mark.integration
@pytest.mark.skipif(not SMOKE_RESULTS.is_dir(), reason="needs the step 0.5 smoke run outside the repository")
def test_known_answer_smoke_bam_header(alignment):
    """Known answer: samtools 1.19.2 view -H
    /data/runs/smoke-raredisease/results/alignment/ACC13778A1_sorted_md.bam (2026-12-06) printed
    @SQ chr1 34001, chr7 14001, chr12 45001, chr16 13001, chr20 36502, chr21 30001, chrX 35001,
    chrM 16569 and @RG lines with SM:ACC13778A1."""
    header = alignment.read_header(SMOKE_RESULTS / "alignment" / "ACC13778A1_sorted_md.bam", use_samtools=False)
    assert header["contigs"] == [("chr1", 34001), ("chr7", 14001), ("chr12", 45001), ("chr16", 13001), ("chr20", 36502),
                                 ("chr21", 30001), ("chrX", 35001), ("chrM", 16569)]
    assert header["read_group_samples"] == ["ACC13778A1"]
