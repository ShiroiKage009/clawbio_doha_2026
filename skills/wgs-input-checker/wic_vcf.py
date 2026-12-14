"""Small readers for the VCF and text outputs of nf-core/raredisease 4.0.0.

No dependency beyond the standard library: the files are read as text (plain or gzip). The
formats are taken from the step 0.5 smoke run (/data/runs/smoke-raredisease/results):
ExpansionHunter 5.0.0 writes REPCN '12/95' and REPCI '12-12/80-110', one entry per allele;
the mitochondrial deletion screen writes one line of three labelled numbers.
"""

from __future__ import annotations

import gzip
import math
import re
from pathlib import Path

_PRIMARY = {f"chr{n}": str(n) for n in range(1, 23)} | {"chrX": "X", "chrY": "Y", "chrM": "MT"}
_TO_CHR = {v: k for k, v in _PRIMARY.items()}


def strip_chr(contig: str) -> str | None:
    """chr1..chr22, chrX, chrY, chrM as written in a variant key (1..22, X, Y, MT); None for any
    other name (contracts/README.md, Contigs)."""
    return _PRIMARY.get(contig)


def add_chr(contig: str) -> str:
    """The inverse of strip_chr for a key-style primary contig."""
    if contig not in _TO_CHR:
        raise ValueError(f"not a primary contig in key style: {contig!r}")
    return _TO_CHR[contig]


def parse_info(text: str) -> dict:
    """INFO column as {key: value}, a flag as True; '.' is empty."""
    if text in (".", ""):
        return {}
    info: dict = {}
    for part in text.split(";"):
        if not part:
            continue
        key, sep, value = part.partition("=")
        info[key] = value if sep else True
    return info


def _open(path: Path):
    path = Path(path)
    if path.name.endswith((".gz", ".bgz")):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, encoding="utf-8")


def _record(cols: list[str], samples: list[str]) -> dict:
    fmt = cols[8].split(":") if len(cols) > 8 else []
    per_sample = {}
    for name, cell in zip(samples, cols[9:]):
        values = cell.split(":")
        per_sample[name] = {key: (values[i] if i < len(values) else ".") for i, key in enumerate(fmt)}
    return {
        "chrom": cols[0], "pos": int(cols[1]), "id": cols[2], "ref": cols[3],
        "alt": [] if cols[4] == "." else cols[4].split(","), "qual": cols[5],
        "filter": [] if cols[6] == "." else cols[6].split(";"),
        "info": parse_info(cols[7]), "format": fmt, "samples": per_sample,
    }


def iter_vcf(path: Path):
    """Yield ('meta', [lines]) once with the header, then one record dict per data line. Records
    are read one at a time, so a whole-genome VCF never sits in memory."""
    meta: list[str] = []
    samples: list[str] = []
    header_done = False
    with _open(path) as handle:
        for line in handle:
            line = line.rstrip("\n").rstrip("\r")
            if line.startswith("##"):
                meta.append(line)
                continue
            if line.startswith("#CHROM"):
                samples = line.split("\t")[9:]
                header_done = True
                yield "meta", (meta, samples)
                continue
            if not line:
                continue
            if not header_done:
                header_done = True
                yield "meta", (meta, samples)
            yield "record", _record(line.split("\t"), samples)
    if not header_done:
        yield "meta", (meta, samples)


def read_vcf(path: Path) -> tuple[list[str], list[str], list[dict]]:
    """(meta lines, sample names, records). Each record: chrom, pos, id, ref, alt (list), qual,
    filter (list; '.' gives []), info (dict), format (list), samples {name: {key: value}}."""
    meta: list[str] = []
    samples: list[str] = []
    records: list[dict] = []
    for kind, item in iter_vcf(path):
        if kind == "meta":
            meta, samples = item
        else:
            records.append(item)
    return meta, samples, records


def contig_lines(meta: list[str]) -> list[tuple[str, int | None]]:
    """(ID, length) of each ##contig line; length None when the line has none."""
    out = []
    for line in meta:
        if line.startswith("##contig=<"):
            name = re.search(r"[<,]ID=([^,>]+)", line)
            length = re.search(r"[<,]length=(\d+)", line)
            if name:
                out.append((name[1], int(length[1]) if length else None))
    return out


_SEQUENCE = re.compile(r"^[ACGTNacgtn]+$")


def needs_realign(ref: str, alt: str) -> bool:
    """True when ``bcftools norm -f`` would realign or trim this biallelic record: its alleles end
    in the same base (it can move left, or its right end can be trimmed), or both are longer than
    one base and start with the same one (its left end can be trimmed). Decided from the alleles
    alone, on the condition that REF matches the reference, which is not checked here. Known answer
    and an independent brute-force property in tests/test_wic_vcf.py. SNVs, symbolic alleles,
    breakends, '*' and '.' are never flagged; case is ignored (VCF 4.3: bases are case insensitive)."""
    if not (_SEQUENCE.match(ref or "") and _SEQUENCE.match(alt or "")):
        return False
    ref, alt = ref.upper(), alt.upper()
    if ref == alt:
        return False
    if ref[-1] == alt[-1]:
        return True
    return len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]


def reference_line(meta: list[str]) -> str | None:
    """The value of the header's ##reference line (VCF 4.3 example: ##reference=file:///...), or None."""
    for line in meta:
        if line.startswith("##reference="):
            value = line.split("=", 1)[1].strip()
            return value or None
    return None


def contig_md5(meta: list[str]) -> dict[str, str]:
    """{contig: md5} from the ##contig lines that carry the reserved md5 attribute (VCF 4.3: the
    MD5 of the sequence as SAM's @SQ M5)."""
    out = {}
    for line in meta:
        if line.startswith("##contig=<"):
            name = re.search(r"[<,]ID=([^,>]+)", line)
            md5 = re.search(r"[<,]md5=([0-9A-Fa-f]{32})[,>]", line)
            if name and md5:
                out[name[1]] = md5[1].lower()
    return out


def scan_vcf(path: Path, *, caller_field: str | None = None, fields: list[str] | tuple = (), on_record=None) -> dict:
    """One streaming pass over a VCF: its header facts, the number of records, of records with more
    than one ALT, of biallelic records that bcftools norm would realign or trim (needs_realign), the
    values of ``caller_field``, how many records carry each INFO field of ``fields``;
    ``on_record`` is called with each record."""
    meta: list[str] = []
    samples: list[str] = []
    records = multi = realign = 0
    callers: set = set()
    carried = {f: 0 for f in fields}
    for kind, item in iter_vcf(path):
        if kind == "meta":
            meta, samples = item
            if not meta or not meta[0].startswith("##fileformat="):
                raise ValueError(f"{Path(path).name}: the first line is not ##fileformat=VCFv4.x")
            continue
        records += 1
        if len(item["alt"]) > 1:
            multi += 1
        elif item["alt"] and needs_realign(item["ref"], item["alt"][0]):
            realign += 1
        if caller_field and isinstance(item["info"].get(caller_field), str):
            callers.add(item["info"][caller_field])
        for f in carried:
            if f in item["info"]:
                carried[f] += 1
        if on_record is not None:
            on_record(item)
    return {"fileformat": meta[0].split("=", 1)[1], "samples": samples, "contigs": contig_lines(meta),
            "info_ids": header_ids(meta, "INFO"), "format_ids": header_ids(meta, "FORMAT"), "meta": meta,
            "records": records, "multi_alt_records": multi, "realign_records": realign, "caller_values": sorted(callers), "records_with_field": carried}


def gt_dosage(gt: str) -> int | None:
    """ALT dosage of a biallelic genotype: '0/0' 0, '0/1' 1, '1/1' 2; a haploid '0' or '1' counts
    as homozygous (0 or 2). A partial call ('./1'), another ALT ('1/2'), a polyploid call or no
    call gives None."""
    alleles = gt.replace("|", "/").split("/") if gt else []
    if len(alleles) == 1:
        return {"0": 0, "1": 2}.get(alleles[0])
    if len(alleles) != 2 or any(a not in ("0", "1") for a in alleles):
        return None
    return alleles.count("1")


def cyvcf2_gt_type(gt: str) -> int:
    """cyvcf2's gt_types class with gts012 (0 hom-ref, 1 het, 2 hom-alt, 3 unknown), as peddy's
    sex check counts them. Read from cyvcf2 0.31.0 (see the test's known answer): a partial call
    with one known allele is classed by that allele and the missing one ignored ('./1' het, '0/.'
    hom-ref); two different ALTs ('1/2') are het."""
    alleles = [a for a in (gt.replace("|", "/").split("/") if gt else []) if a not in (".", "")]
    if not alleles:
        return 3
    if len(alleles) == 1:
        if gt.replace("|", "/").count("/") == 0:
            return 0 if alleles[0] == "0" else 2
        return 0 if alleles[0] == "0" else 1
    if len(set(alleles)) > 1:
        return 1
    return 0 if alleles[0] == "0" else 2


def header_ids(meta: list[str], kind: str) -> list[str]:
    """IDs of the ##INFO or ##FORMAT lines, in order."""
    out = []
    for line in meta:
        if line.startswith(f"##{kind}=<"):
            match = re.search(r"<ID=([^,>]+)", line)
            if match:
                out.append(match[1])
    return out


def _finite(text: str) -> float:
    value = float(text)
    if not math.isfinite(value):
        raise ValueError(f"not a finite number: {text!r}")
    return value


def parse_repcn(text: str) -> list[float] | None:
    """REPCN '12/95' -> [12.0, 95.0]; any missing allele makes the field missing (None)."""
    if text in ("", "."):
        return None
    try:
        return [_finite(part) for part in text.split("/")]
    except ValueError:
        return None


def parse_repci(text: str) -> list[list[float]] | None:
    """REPCI '12-12/80-110' -> [[12.0, 12.0], [80.0, 110.0]]; anything missing gives None."""
    if text in ("", "."):
        return None
    out = []
    for part in text.split("/"):
        low, sep, high = part.partition("-")
        if not sep:
            return None
        try:
            out.append([_finite(low), _finite(high)])
        except ValueError:
            return None
    return out


def _num(value: float) -> str:
    return str(int(value)) if float(value).is_integer() else repr(float(value))


def format_repcn(values: list[float]) -> str:
    return "/".join(_num(v) for v in values)


def format_repci(intervals: list[list[float]]) -> str:
    return "/".join(f"{_num(a)}-{_num(b)}" for a, b in intervals)


_MT_LINE = re.compile(r"^intermediate discordant\s+(\S+)\s+normal\s+(\S+)\s+ratio ppk\s+(\S+)\s*$")


def parse_mt_deletions(line: str) -> dict[str, float]:
    """'intermediate discordant  0 normal  8139 ratio ppk 0' -> the three labelled numbers."""
    match = _MT_LINE.match(line.strip("\n"))
    if not match:
        raise ValueError(f"not a mitochondrial deletion screen line: {line!r}")
    values = [_finite(group) for group in match.groups()]
    return dict(zip(("intermediate discordant", "normal", "ratio ppk"), values))


def format_mt_deletions(values: dict[str, float]) -> str:
    return (f"intermediate discordant  {_num(values['intermediate discordant'])} normal  {_num(values['normal'])} "
            f"ratio ppk {_num(values['ratio ppk'])}\n")
