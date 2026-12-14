"""BAM and CRAM headers, read with the Python standard library.

BAM (SAM specification, section 4.2): a BGZF file, which the gzip module reads as concatenated
gzip members; it starts with 'BAM\\1', the header text's length and text, then the reference
count and each reference's name and length. The binary reference list is what readers index by,
so contigs come from it; read groups come from the text's @RG lines.

CRAM: the file definition (26 bytes: 'CRAM', major and minor version, a 20-byte file id), then a
container that holds the SAM header in its first block. Block data compressed with raw, gzip,
bzip2 or lzma is read here; any other codec, or a layout this reader does not follow, falls back
to ``samtools view -H`` when samtools is on PATH. Both readers are tested against samtools.
"""

from __future__ import annotations

import bz2
import gzip
import lzma
import shutil
import struct
import subprocess
import zlib
from pathlib import Path


class AlignmentError(ValueError):
    pass


def encode_itf8(value: int) -> bytes:
    """CRAM ITF8: up to 32 bits in one to five bytes; the count of leading 1 bits of the first
    byte is the count of bytes that follow."""
    if value < 0x80:
        return bytes([value])
    if value < 0x4000:
        return bytes([0x80 | (value >> 8), value & 0xFF])
    if value < 0x200000:
        return bytes([0xC0 | (value >> 16), (value >> 8) & 0xFF, value & 0xFF])
    if value < 0x10000000:
        return bytes([0xE0 | (value >> 24), (value >> 16) & 0xFF, (value >> 8) & 0xFF, value & 0xFF])
    return bytes([0xF0 | ((value >> 28) & 0x0F), (value >> 20) & 0xFF, (value >> 12) & 0xFF, (value >> 4) & 0xFF, value & 0x0F])


def read_itf8(data: bytes, offset: int) -> tuple[int, int]:
    """(value, bytes used) of the ITF8 integer at ``offset``."""
    first = data[offset]
    if first < 0x80:
        return first, 1
    if first < 0xC0:
        return ((first & 0x3F) << 8) | data[offset + 1], 2
    if first < 0xE0:
        return ((first & 0x1F) << 16) | (data[offset + 1] << 8) | data[offset + 2], 3
    if first < 0xF0:
        return ((first & 0x0F) << 24) | (data[offset + 1] << 16) | (data[offset + 2] << 8) | data[offset + 3], 4
    return (((first & 0x0F) << 28) | (data[offset + 1] << 20) | (data[offset + 2] << 12) | (data[offset + 3] << 4)
            | (data[offset + 4] & 0x0F)), 5


def read_ltf8(data: bytes, offset: int) -> tuple[int, int]:
    """(value, bytes used) of a CRAM LTF8 integer: like ITF8, up to 64 bits in nine bytes."""
    first = data[offset]
    extra = 0
    while extra < 8 and first & (0x80 >> extra):
        extra += 1
    if extra == 8:
        return int.from_bytes(data[offset + 1: offset + 9], "big"), 9
    value = first & (0xFF >> (extra + 1)) if extra < 7 else 0
    for i in range(extra):
        value = (value << 8) | data[offset + 1 + i]
    return value, extra + 1


SQ_TAGS = ("M5", "UR")


def _parse_text(text: str) -> tuple[list[tuple[str, int]], list[str], dict]:
    """(contigs, read-group samples, {contig: {M5, UR}}) from the SAM header text. M5 is the MD5
    of the sequence and UR its URI (SAM specification, @SQ); each is kept only where present."""
    contigs, samples, sq = [], set(), {}
    for line in text.splitlines():
        fields = dict(f.split(":", 1) for f in line.split("\t")[1:] if ":" in f)
        if line.startswith("@SQ") and "SN" in fields:
            if fields.get("LN", "").isdigit():
                contigs.append((fields["SN"], int(fields["LN"])))
            sq[fields["SN"]] = {t: fields[t] for t in SQ_TAGS if fields.get(t)}
        elif line.startswith("@RG") and fields.get("SM"):
            samples.add(fields["SM"])
    return contigs, sorted(samples), sq


def _read_bam(path: Path) -> dict:
    try:
        with gzip.open(path, "rb") as handle:
            if handle.read(4) != b"BAM\x01":
                raise AlignmentError(f"{path.name}: not a BAM file (no BAM magic)")
            (l_text,) = struct.unpack("<i", handle.read(4))
            text = handle.read(l_text).split(b"\x00", 1)[0].decode("utf-8", "replace")
            (n_ref,) = struct.unpack("<i", handle.read(4))
            refs = []
            for _ in range(n_ref):
                (l_name,) = struct.unpack("<i", handle.read(4))
                name = handle.read(l_name).rstrip(b"\x00").decode("utf-8", "replace")
                (l_ref,) = struct.unpack("<i", handle.read(4))
                refs.append((name, l_ref))
    except (OSError, EOFError, struct.error, zlib.error) as error:
        raise AlignmentError(f"{path.name}: unreadable BAM header ({error})") from error
    _, samples, sq = _parse_text(text)
    return {"format": "BAM", "contigs": refs, "read_group_samples": samples, "sq": sq, "reader": "python"}


_CODECS = {0: lambda b: b, 1: gzip.decompress, 2: bz2.decompress, 3: lzma.decompress}


def _read_cram(path: Path) -> dict:
    with open(path, "rb") as handle:  # the head only: a whole-genome CRAM is many gigabytes
        data = handle.read(1 << 22)
    if data[:4] != b"CRAM":
        raise AlignmentError(f"{path.name}: not a CRAM file (no CRAM magic)")
    major = data[4]
    pos = 26
    try:
        pos += 4  # container length (int32)
        for _ in range(4):  # reference id, start, span, number of records
            _, used = read_itf8(data, pos)
            pos += used
        if major >= 3:
            for _ in range(2):  # record counter, bases (LTF8)
                _, used = read_ltf8(data, pos)
                pos += used
        else:
            _, used = read_itf8(data, pos)  # record counter
            pos += used
            _, used = read_ltf8(data, pos)  # bases
            pos += used
        n_blocks, used = read_itf8(data, pos)
        pos += used
        n_landmarks, used = read_itf8(data, pos)
        pos += used
        for _ in range(n_landmarks):
            _, used = read_itf8(data, pos)
            pos += used
        if major >= 3:
            pos += 4  # container CRC32
        method = data[pos]
        pos += 2  # method, content type
        for _ in range(1):  # content id
            _, used = read_itf8(data, pos)
            pos += used
        size, used = read_itf8(data, pos)
        pos += used
        _, used = read_itf8(data, pos)  # raw size
        pos += used
        if method not in _CODECS:
            raise AlignmentError(f"{path.name}: CRAM header block codec {method} is not read by this skill")
        block = _CODECS[method](data[pos: pos + size])
        (l_text,) = struct.unpack("<i", block[:4])
        text = block[4: 4 + l_text].split(b"\x00", 1)[0].decode("utf-8", "replace")
    except (IndexError, struct.error, OSError, EOFError, zlib.error, lzma.LZMAError, ValueError) as error:
        if isinstance(error, AlignmentError):
            raise
        raise AlignmentError(f"{path.name}: unreadable CRAM header ({error})") from error
    if not text.startswith("@"):
        raise AlignmentError(f"{path.name}: the CRAM header block holds no SAM header")
    contigs, samples, sq = _parse_text(text)
    return {"format": "CRAM", "contigs": contigs, "read_group_samples": samples, "sq": sq, "reader": "python"}


def _samtools(path: Path, kind: str) -> dict:
    exe = shutil.which("samtools")
    if exe is None:
        raise AlignmentError(f"{path.name}: the header could not be read here and samtools is not on PATH")
    proc = subprocess.run([exe, "view", "--no-PG", "-H", str(path)], capture_output=True, text=True)
    if proc.returncode != 0:
        raise AlignmentError(f"{path.name}: samtools view -H failed: {proc.stderr.strip()[-300:]}")
    contigs, samples, sq = _parse_text(proc.stdout)
    return {"format": kind, "contigs": contigs, "read_group_samples": samples, "sq": sq, "reader": "samtools"}


def read_header(path: Path, *, use_samtools: bool = True) -> dict:
    """{format, contigs [(name, length)], read_group_samples (sorted, unique), sq {contig: {M5,
    UR}}, reader}. A CRAM
    whose header this module cannot read is handed to samtools when ``use_samtools``."""
    path = Path(path)
    suffix = path.suffix.lower()
    if suffix == ".bam":
        return _read_bam(path)
    if suffix == ".cram":
        try:
            return _read_cram(path)
        except AlignmentError:
            if use_samtools:
                return _samtools(path, "CRAM")
            raise
    raise AlignmentError(f"{path.name}: give a BAM or CRAM file (.bam or .cram)")


def index_of(path: Path) -> Path | None:
    """The index next to a BAM (.bam.bai, .bai, .bam.csi) or CRAM (.cram.crai, .crai), or None."""
    path = Path(path)
    stem = path.with_suffix("")
    if path.suffix.lower() == ".bam":
        candidates = [Path(str(path) + ".bai"), stem.with_suffix(".bai"), Path(str(path) + ".csi")]
    else:
        candidates = [Path(str(path) + ".crai"), stem.with_suffix(".crai")]
    return next((c for c in candidates if c.is_file()), None)
