"""Tests of scb_reference: reading a FASTA through its .fai index, and checking that a
variant's REF matches the genome and that the variant is left-aligned and parsimonious.

The FASTA files here are synthetic sequences written by the tests, with a .fai index in
the layout samtools faidx writes (name, length, offset, bases per line, bytes per line).
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest
from hypothesis import example, given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parents[1]


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


ref = _load("scb_reference")


def write_fasta(path: Path, contigs: dict[str, str], width: int = 60) -> Path:
    """A FASTA and its .fai, as samtools faidx would index it."""
    fai, offset, chunks = [], 0, []
    for name, seq in contigs.items():
        header = f">{name}\n"
        offset += len(header)
        lines = [seq[i:i + width] for i in range(0, len(seq), width)]
        body = "".join(line + "\n" for line in lines)
        fai.append(f"{name}\t{len(seq)}\t{offset}\t{width}\t{width + 1}\n")
        chunks.append(header + body)
        offset += len(body)
    path.write_text("".join(chunks), encoding="ascii")
    Path(str(path) + ".fai").write_text("".join(fai), encoding="ascii")
    return path


# --------------------------------------------------------------------- fetch


@settings(deadline=None, max_examples=60)
@given(
    seq=st.text(alphabet="ACGT", min_size=1, max_size=300),
    width=st.integers(1, 80),
    data=st.data(),
)
def test_fetch_returns_the_bases_between_two_positions_whatever_the_line_width(tmp_path_factory, seq, width, data):
    path = write_fasta(tmp_path_factory.mktemp("fa") / "g.fa", {"chr1": seq, "chr2": seq[::-1]}, width)
    start = data.draw(st.integers(1, len(seq)))
    end = data.draw(st.integers(start, len(seq)))
    fasta = ref.Fasta(path)
    assert fasta.fetch("chr1", start, end) == seq[start - 1:end]
    assert fasta.fetch("chr2", start, end) == seq[::-1][start - 1:end]
    assert fasta.length("chr1") == len(seq)


def test_fetch_upper_cases_soft_masked_bases_and_refuses_positions_off_the_contig(tmp_path):
    fasta = ref.Fasta(write_fasta(tmp_path / "g.fa", {"chr1": "acgtACGT"}, 3))
    assert fasta.fetch("chr1", 1, 8) == "ACGTACGT"
    with pytest.raises(ref.ReferenceError):
        fasta.fetch("chr1", 0, 2)
    with pytest.raises(ref.ReferenceError):
        fasta.fetch("chr1", 7, 9)
    with pytest.raises(ref.ReferenceError):
        fasta.fetch("chr9", 1, 1)


def test_a_fasta_without_its_index_is_refused(tmp_path):
    path = tmp_path / "g.fa"
    path.write_text(">chr1\nACGT\n", encoding="ascii")
    with pytest.raises(ref.ReferenceError, match="fai"):
        ref.Fasta(path)


# ----------------------------------------------------------------- normalise


def test_normalise_moves_a_deletion_in_a_repeat_to_its_leftmost_position():
    """Tan, Abecasis and Kang 2015 (Bioinformatics 31:2202), Figure 1: deleting one CA
    from a CA repeat has one left-aligned, parsimonious form, anchored on the base
    before the repeat."""
    seq = "GGCACACAT"  # positions 1..9; the repeat CACACA is 3..8
    fetch = lambda s, e: seq[s - 1:e]
    # the same deletion written at the right end of the repeat (anchor 6, deleting 7-8)
    assert ref.normalise(6, "ACA", "A", fetch) == (2, "GCA", "G")
    # already left-aligned and parsimonious: unchanged
    assert ref.normalise(2, "GCA", "G", fetch) == (2, "GCA", "G")
    # an SNV with padding on both sides is trimmed
    assert ref.normalise(4, "ACA", "AGA", fetch) == (5, "C", "G")


@settings(deadline=None, max_examples=200)
@given(
    left=st.text(alphabet="ACGT", min_size=2, max_size=8),
    unit=st.text(alphabet="ACGT", min_size=1, max_size=3),
    copies=st.integers(2, 5),
    right=st.text(alphabet="ACGT", min_size=1, max_size=8),
    data=st.data(),
)
@example(left="GG", unit="CA", copies=3, right="T", data=None)
def test_every_placement_of_one_repeat_unit_deletion_normalises_to_one_form(left, unit, copies, right, data):
    """Property: deleting one copy of a repeat unit at any offset inside the repeat is one
    variant; normalise gives every placement the same key, and that key is a fixed point
    whose REF matches the sequence."""
    seq = "N" + left + unit * copies + right  # N stops a left shift before position 1
    fetch = lambda s, e: seq[s - 1:e]
    start = len(left) + 2  # first base of the repeat
    shift = 0 if data is None else data.draw(st.integers(0, len(unit) * (copies - 1)))
    # deletion of len(unit) bases starting at start+shift, written with its left anchor base
    pos = start + shift - 1
    deleted = seq[pos - 1:pos + len(unit)]
    forms = {ref.normalise(pos, deleted, deleted[0], fetch)}
    pos0 = start - 1
    forms.add(ref.normalise(pos0, seq[pos0 - 1:pos0 + len(unit)], seq[pos0 - 1], fetch))
    assert len(forms) == 1
    (npos, nref, nalt), = forms
    assert seq[npos - 1:npos - 1 + len(nref)] == nref
    assert ref.normalise(npos, nref, nalt, fetch) == (npos, nref, nalt)


@settings(deadline=None, max_examples=100)
@given(seq=st.text(alphabet="ACGT", min_size=4, max_size=40), data=st.data())
def test_normalise_never_changes_a_substitution_of_one_base(seq, data):
    pos = data.draw(st.integers(1, len(seq)))
    alt = data.draw(st.sampled_from([b for b in "ACGT" if b != seq[pos - 1]]))
    assert ref.normalise(pos, seq[pos - 1], alt, lambda s, e: seq[s - 1:e]) == (pos, seq[pos - 1], alt)


# --------------------------------------------------------------- key checks


def test_key_problems_name_a_wrong_ref_and_a_key_that_is_not_left_aligned(tmp_path):
    fasta = ref.Fasta(write_fasta(tmp_path / "g.fa", {"chr1": "GGCACACATTTTACGT", "chrX": "ACGTACGTAC"}, 5))
    assert ref.key_problems("1-2-GCA-G", fasta) == []
    assert ref.key_problems("1-3-C-T", fasta) == []
    wrong = ref.key_problems("1-3-G-T", fasta)
    assert len(wrong) == 1 and "REF" in wrong[0] and "C" in wrong[0]
    shifted = ref.key_problems("1-6-ACA-A", fasta)
    assert len(shifted) == 1 and "left-aligned" in shifted[0] and "1-2-GCA-G" in shifted[0]
    assert "past the end" in ref.key_problems("1-17-A-G", fasta)[0]
    assert ref.key_problems("X-1-A-G", fasta) == []
    assert "no contig" in ref.key_problems("7-1-A-G", fasta)[0]
