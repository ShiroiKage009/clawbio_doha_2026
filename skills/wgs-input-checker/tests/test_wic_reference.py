"""Tests for wic_reference: which reference FASTA the case names, from what the user states or
what the files' headers say, and whether the stated sequences agree (SAM @SQ M5)."""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest
from hypothesis import given
from hypothesis import strategies as st

from wic_test_helpers import load

TRIO_CRAM = Path("/data/inputs/1kg-ceu-trio/NA12878.final.cram")
BROAD_DICT = Path("/data/refs/grch38_broad/Homo_sapiens_assembly38.dict")
M5_A, M5_B, M5_C = "0" * 31 + "a", "0" * 31 + "b", "0" * 31 + "c"


@pytest.fixture(scope="module")
def ref():
    return load("wic_reference")


def _sq(ur: str | None, **m5) -> dict:
    return {contig: {k: v for k, v in (("M5", value), ("UR", ur)) if v} for contig, value in m5.items()}


@pytest.mark.parametrize("value, name", [
    ("file:///seq/references/1000GenomesPilot-NCBI36.fasta", "1000GenomesPilot-NCBI36.fasta"),
    ("/gpfs/x/Resources/GRCh38/synthetic_full_analysis_set.fa", "synthetic_full_analysis_set.fa"),
    ("ftp://example.org/pub/ref.fa.gz", "ref.fa.gz"),
    ("http://example.org/ref.fa", "ref.fa"),
    ("ref.fasta", "ref.fasta"),
    ("1000GenomesPilot-NCBI36", "1000GenomesPilot-NCBI36"),
])
def test_basename_of_uri(ref, value, name):
    """SAM spec (SAMv1.tex, @SQ UR): 'URI of the sequence ... may start with one of the standard
    protocols, e.g. http: or ftp:. If it does not start with one of these protocols, it is assumed
    to be a file-system path.' VCF 4.3 example: ##reference=file:///seq/references/1000GenomesPilot-NCBI36.fasta;
    another example in the same text has ##reference=1000GenomesPilot-NCBI36 (VCFv4.3.tex lines 48 and 889)."""
    assert ref.basename_of_uri(value) == name


@given(st.text(alphabet="abc/:._-", max_size=30))
def test_property_basename_is_never_a_path_and_never_empty(ref, value):
    """The manifest's reference.name is a file name: no folder in it (and no absolute path in an output)."""
    name = ref.basename_of_uri(value)
    assert name is None or (name and "/" not in name)


def test_read_dict_in_the_picard_layout(ref, tmp_path):
    """Layout of /data/refs/grch38_broad/Homo_sapiens_assembly38.dict (read 2026-12-14): @HD, then
    one @SQ per contig with SN, LN, M5, AS, UR and SP. Values here are synthetic."""
    path = tmp_path / "synthetic.dict"
    path.write_text("@HD\tVN:1.5\tSO:unsorted\n"
                    f"@SQ\tSN:chr1\tLN:248956422\tM5:{M5_A}\tAS:38\tUR:/refs/synthetic.fasta\tSP:Homo sapiens\n"
                    f"@SQ\tSN:chr2\tLN:242193529\tM5:{M5_B}\tAS:38\tUR:/refs/synthetic.fasta\tSP:Homo sapiens\n")
    assert ref.read_dict(path) == {"chr1": {"LN": "248956422", "M5": M5_A, "UR": "/refs/synthetic.fasta"},
                                   "chr2": {"LN": "242193529", "M5": M5_B, "UR": "/refs/synthetic.fasta"}}


def test_dict_is_found_next_to_the_fasta(ref, tmp_path):
    fasta = tmp_path / "synthetic.fasta"
    fasta.write_text(">chr1\nACGT\n")
    assert ref.dict_for(fasta) is None
    (tmp_path / "synthetic.dict").write_text("@HD\tVN:1.5\n")
    assert ref.dict_for(fasta) == tmp_path / "synthetic.dict"


def _resolve(ref, **kw):
    base = dict(fasta=None, name=None, params_fasta=None, vcf_reference=None, alignment_sq={}, vcf_md5={}, vcf_name="calls.vcf.gz")
    base.update(kw)
    return ref.resolve(**base)


def test_nothing_stated_says_so_and_warns(ref):
    got = _resolve(ref)
    assert got["reference"] == {"name": "not stated in the inputs", "sha256": None}
    assert got["source"] is None
    assert [i["status"] for i in got["items"]] == ["warn"]


def test_the_alignment_ur_is_used_and_called_what_it_is(ref):
    sq = {"A.cram": _sq("/gpfs/x/synthetic_full.fa", chr1=M5_A), "B.cram": _sq("/gpfs/x/synthetic_full.fa", chr1=M5_A)}
    got = _resolve(ref, alignment_sq=sq)
    assert got["reference"] == {"name": "synthetic_full.fa", "sha256": None}
    assert got["source"] == "BAM/CRAM @SQ UR"
    row = next(i for i in got["items"] if i["check"] == "reference")
    assert row["status"] == "warn" and "aligned" in row["detail"]
    seq = next(i for i in got["items"] if i["check"] == "reference sequences")
    assert seq["status"] == "pass"


def test_several_urs_name_no_reference(ref):
    sq = {"A.cram": _sq("/x/one.fa", chr1=M5_A), "B.cram": _sq("/x/two.fa", chr1=M5_A)}
    got = _resolve(ref, alignment_sq=sq)
    assert got["reference"]["name"] == "not stated in the inputs"
    assert any(i["status"] == "warn" and "one.fa" in i["detail"] and "two.fa" in i["detail"] for i in got["items"])


def test_user_statement_wins_and_a_differing_name_is_reported(ref):
    sq = {"A.cram": _sq("/gpfs/x/synthetic_full.fa", chr1=M5_A)}
    got = _resolve(ref, name="stated.fasta", alignment_sq=sq, params_fasta="/p/pipeline.fasta")
    assert got["reference"] == {"name": "stated.fasta", "sha256": None}
    assert got["source"] == "--reference-name"
    assert [s["source"] for s in got["statements"]] == ["--reference-name", "pipeline params (fasta)", "BAM/CRAM @SQ UR"]
    differ = [i for i in got["items"] if i["check"] == "reference" and i["status"] == "warn"]
    assert differ and "pipeline.fasta" in differ[0]["detail"] and "synthetic_full.fa" in differ[0]["detail"]


def test_vcf_reference_line_comes_before_the_alignment(ref):
    sq = {"A.cram": _sq("/gpfs/x/synthetic_full.fa", chr1=M5_A)}
    got = _resolve(ref, vcf_reference="file:///refs/calls_reference.fa", alignment_sq=sq)
    assert got["reference"]["name"] == "calls_reference.fa" and got["source"] == "VCF ##reference"
    assert next(i for i in got["items"] if i["check"] == "reference")["status"] == "pass"


def test_fasta_gives_name_and_sha256(ref, tmp_path):
    """Outside answer: GNU coreutils sha256sum on the same file, run by the test."""
    fasta = tmp_path / "synthetic.fasta"
    fasta.write_bytes(b">chr1\nACGT\n")
    expected = subprocess.run(["sha256sum", str(fasta)], capture_output=True, text=True, check=True).stdout.split()[0]
    got = _resolve(ref, fasta=fasta)
    assert got["reference"] == {"name": "synthetic.fasta", "sha256": expected}
    assert got["source"] == "--reference-fasta"
    # A FASTA without a .dict next to it: its sequences cannot be compared by M5.
    assert any(i["check"] == "reference sequences" and i["status"] == "not_assessed" for i in got["items"])


def test_dict_m5_compared_with_the_alignments(ref, tmp_path):
    fasta = tmp_path / "synthetic.fasta"
    fasta.write_bytes(b">chr1\nACGT\n")
    (tmp_path / "synthetic.dict").write_text(f"@HD\tVN:1.5\n@SQ\tSN:chr1\tLN:4\tM5:{M5_A}\n@SQ\tSN:chr2\tLN:4\tM5:{M5_B}\n")
    same = _resolve(ref, fasta=fasta, alignment_sq={"A.cram": _sq("/x/other_name.fa", chr1=M5_A, chr2=M5_B)})
    row = next(i for i in same["items"] if i["check"] == "reference sequences")
    assert row["status"] == "pass" and "2 contigs" in row["detail"]
    other = _resolve(ref, fasta=fasta, alignment_sq={"A.cram": _sq("/x/other_name.fa", chr1=M5_A, chr2=M5_C)})
    row = next(i for i in other["items"] if i["check"] == "reference sequences")
    assert row["status"] == "fail" and "chr2" in row["detail"]


def test_alignments_on_different_sequences_fail(ref):
    sq = {"A.cram": _sq(None, chrM=M5_A), "B.bam": _sq(None, chrM=M5_B)}
    row = next(i for i in _resolve(ref, alignment_sq=sq)["items"] if i["check"] == "reference sequences")
    assert row["status"] == "fail" and "chrM" in row["detail"] and "A.cram" in row["detail"]


def test_vcf_contig_md5_is_compared_too(ref):
    sq = {"A.cram": _sq(None, chr1=M5_A)}
    row = next(i for i in _resolve(ref, alignment_sq=sq, vcf_md5={"chr1": M5_B})["items"] if i["check"] == "reference sequences")
    assert row["status"] == "fail" and "calls.vcf.gz" in row["detail"]


def test_one_source_of_m5_compares_nothing(ref):
    got = _resolve(ref, alignment_sq={"A.cram": _sq(None, chr1=M5_A)})
    assert not any(i["check"] == "reference sequences" for i in got["items"])


@given(st.permutations(["A.cram", "B.cram", "C.bam"]))
def test_property_order_of_the_alignment_files_does_not_matter(ref, order):
    sq_all = {"A.cram": _sq("/x/r.fa", chr1=M5_A, chr2=M5_B), "B.cram": _sq("/x/r.fa", chr1=M5_A, chr2=M5_C), "C.bam": _sq("/x/r.fa", chr1=M5_A)}
    first = _resolve(ref, alignment_sq=sq_all)
    again = _resolve(ref, alignment_sq={k: sq_all[k] for k in order})
    assert first == again


@pytest.mark.integration
@pytest.mark.skipif(not TRIO_CRAM.is_file(), reason="needs the 1000 Genomes CEU trio CRAM outside the repository")
def test_known_answer_trio_cram_header_names_its_reference():
    """Known answer: samtools 1.19.2 view -H /data/inputs/1kg-ceu-trio/NA12878.final.cram
    (2026-12-14) printed '@SQ SN:chr1 LN:248956422 M5:6aef897c3d6ff0c78aff06ac189178dd
    UR:/gpfs/internal/sweng/production/Resources/GRCh38_1000genomes/GRCh38_full_analysis_set_plus_decoy_hla.fa'."""
    alignment = load("wic_alignment")
    header = alignment.read_header(TRIO_CRAM, use_samtools=False)
    assert header["sq"]["chr1"]["M5"] == "6aef897c3d6ff0c78aff06ac189178dd"
    assert load("wic_reference").basename_of_uri(header["sq"]["chr1"]["UR"]) == "GRCh38_full_analysis_set_plus_decoy_hla.fa"


@pytest.mark.integration
@pytest.mark.skipif(not BROAD_DICT.is_file(), reason="needs the Broad GRCh38 .dict outside the repository")
def test_known_answer_broad_dict_m5():
    """Known answer: head -3 /data/refs/grch38_broad/Homo_sapiens_assembly38.dict (2026-12-14):
    '@SQ SN:chr1 LN:248956422 M5:6aef897c3d6ff0c78aff06ac189178dd AS:38 UR:/seq/references/...'."""
    got = load("wic_reference").read_dict(BROAD_DICT)
    assert got["chr1"]["M5"] == "6aef897c3d6ff0c78aff06ac189178dd" and got["chr1"]["LN"] == "248956422"
