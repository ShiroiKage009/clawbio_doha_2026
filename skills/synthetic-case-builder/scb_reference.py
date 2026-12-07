"""Reference-sequence checks for synthetic-case-builder.

``Fasta`` reads bases from a FASTA through its ``.fai`` index (the five columns samtools
faidx writes: name, length, offset of the first base, bases per line, bytes per line),
without loading the genome. ``normalise`` gives a variant its left-aligned, parsimonious
form by the algorithm of Tan, Abecasis and Kang 2015, "Unified representation of genetic
variants" (Bioinformatics 31:2202-2204): trim a shared last base, extend left by one
reference base whenever an allele empties, repeat; then trim shared first bases.
``key_problems`` says why a variant key does not match the genome: REF differs, the key
runs past the contig, or it is not in its normalised form.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Callable

_KEY = re.compile(r"^(?P<contig>[1-9]|1[0-9]|2[0-2]|X|Y|MT)-(?P<pos>[1-9][0-9]*)-(?P<ref>[ACGTN]+)-(?P<alt>[ACGTN]+)$")


class ReferenceError(ValueError):
    """The reference cannot answer: no index, no such contig, or a position off the contig."""


class Fasta:
    """Random access to a FASTA through its .fai index."""

    def __init__(self, path: Path):
        self.path = Path(path)
        index = Path(str(self.path) + ".fai")
        if not self.path.is_file():
            raise ReferenceError(f"reference FASTA {self.path.name} not found")
        if not index.is_file():
            raise ReferenceError(f"reference FASTA {self.path.name} has no .fai index next to it (samtools faidx writes one)")
        self.index: dict[str, tuple[int, int, int, int]] = {}
        for number, line in enumerate(index.read_text(encoding="ascii").splitlines(), 1):
            if not line.strip():
                continue
            cells = line.split("\t")
            try:
                name, length, offset, bases, width = cells[0], *(int(c) for c in cells[1:5])
            except (ValueError, IndexError) as error:
                raise ReferenceError(f"{index.name} line {number} is not a .fai row") from error
            self.index[name] = (length, offset, bases, width)

    def __contains__(self, contig: str) -> bool:
        return contig in self.index

    def length(self, contig: str) -> int:
        if contig not in self.index:
            raise ReferenceError(f"reference {self.path.name} has no contig {contig}")
        return self.index[contig][0]

    def fetch(self, contig: str, start: int, end: int) -> str:
        """Bases ``start`` to ``end`` (1-based, both included), upper case."""
        length = self.length(contig)
        if not 1 <= start <= end <= length:
            raise ReferenceError(f"{contig}:{start}-{end} is off the contig (length {length}) in {self.path.name}")
        _, offset, bases, width = self.index[contig]
        first = offset + (start - 1) // bases * width + (start - 1) % bases
        last = offset + (end - 1) // bases * width + (end - 1) % bases
        with open(self.path, "rb") as handle:
            handle.seek(first)
            raw = handle.read(last - first + 1)
        return raw.replace(b"\n", b"").replace(b"\r", b"").decode("ascii").upper()


def normalise(pos: int, ref: str, alt: str, fetch: Callable[[int, int], str]) -> tuple[int, str, str]:
    """The left-aligned, parsimonious form of a variant on one contig; ``fetch(start, end)``
    returns the reference bases of that contig (1-based, both included)."""
    if ref == alt:
        raise ReferenceError(f"REF equals ALT ({ref})")
    while True:
        changed = False
        if ref and alt and ref[-1] == alt[-1]:
            ref, alt = ref[:-1], alt[:-1]
            changed = True
        if not ref or not alt:
            if pos <= 1:
                raise ReferenceError("the variant cannot be left-aligned: it reaches the first base of the contig")
            pos -= 1
            base = fetch(pos, pos)
            ref, alt = base + ref, base + alt
            changed = True
        if not changed:
            break
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt = ref[1:], alt[1:]
        pos += 1
    return pos, ref, alt


def vcf_contig(contig: str) -> str:
    return "chrM" if contig == "MT" else f"chr{contig}"


def key_problems(key: str, fasta: Fasta) -> list[str]:
    """Why ``key`` (CONTIG-POS-REF-ALT on GRCh38) does not match ``fasta``; empty when it does."""
    match = _KEY.match(key)
    if not match:
        return [f"{key}: not a sequence variant key CONTIG-POS-REF-ALT"]
    chrom = vcf_contig(match["contig"])
    if chrom not in fasta:
        return [f"{key}: the reference {fasta.path.name} has no contig {chrom}"]
    pos, ref, alt = int(match["pos"]), match["ref"], match["alt"]
    length = fasta.length(chrom)
    if pos + len(ref) - 1 > length:
        return [f"{key}: REF runs past the end of {chrom} ({length}) in {fasta.path.name}"]
    genome = fasta.fetch(chrom, pos, pos + len(ref) - 1)
    if genome != ref:
        return [f"{key}: REF {ref} differs from the reference {fasta.path.name}, which has {genome} at {chrom}:{pos}"]
    try:
        npos, nref, nalt = normalise(pos, ref, alt, lambda s, e: fasta.fetch(chrom, s, e))
    except ReferenceError as error:
        return [f"{key}: {error}"]
    if (npos, nref, nalt) != (pos, ref, alt):
        return [f"{key}: not left-aligned and parsimonious on {fasta.path.name}; its normalised form is {match['contig']}-{npos}-{nref}-{nalt}"]
    return []
