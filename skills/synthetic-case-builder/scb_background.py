"""A trio template made from a single-sample VCF, for synthetic-case-builder.

Public trio benchmarks exist for few people, and a genome-wide benchmark VCF is often
published for the child alone (GIAB HG002 GRCh38 v5.0q has chromosomes 1 to 22, X and Y
for HG002 only). ``make_background`` turns such a VCF into a template trio:

- the proband's genotypes are the source sample's own calls, unphased;
- the parents' genotypes at those sites are simulated by Mendelian transmission: on an
  autosome (and in the PAR intervals of chrX) one proband allele comes from each parent,
  which one from a generator seeded with sha256(seed|CHROM|POS|REF|ALT); the parent's
  other allele is REF. A male proband's non-PAR chrX allele comes from his mother; the
  father carries REF there. A female proband's non-PAR chrX alleles come one from each
  parent, the father hemizygous for his;
- kept: chr1 to chr22 and chrX, FILTER '.' or PASS, every allele called, at least one ALT
  in the proband, sequence alleles only, and a ploidy that fits the contig and the sex.
  Every other record is counted under the reason it was dropped.

So the background trio has no de novo calls and no parent-only variants, and its parents
are never homozygous ALT where the proband is heterozygous. That is what "simulated
parents" means in every report; it is not a real family.

The sex of the source sample is read from its own non-PAR chrX calls: haploid calls in
at least ``male_haploid_x_share`` of them make it male, none make it female, anything
between is refused.
"""

from __future__ import annotations

import gzip
import hashlib
import importlib.util
import json
import random
import re
import sys
from collections import Counter
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
BACKGROUND_VCF = "background_trio.vcf.gz"
BACKGROUND_PED = "background_trio.ped"
BACKGROUND_JSON = "background.json"
KEPT_CONTIGS = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
_ALLELE = re.compile(r"^[ACGTN]+$")
_GT = re.compile(r"^(?:[0-9]+|\.)(?:[/|](?:[0-9]+|\.))*$")


def _sibling(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


class BackgroundError(ValueError):
    """The single-sample VCF cannot be made into a background trio; the message says why."""


def site_seed(seed: int, chrom: str, pos: int, ref: str, alt: str) -> int:
    """Seed of one site: from the run seed and the site alone, so a site's simulated parents
    do not depend on any other record."""
    return int.from_bytes(hashlib.sha256(f"{seed}|{chrom}|{pos}|{ref}|{alt}".encode("utf-8")).digest()[:8], "big")


def _male(allele: int, style: str) -> str:
    return f"{allele}/{allele}" if style == "diploid" else str(allele)


def _pair(a: int, b: int) -> str:
    return "/".join(str(x) for x in sorted((a, b)))


def parental_genotypes(alleles: list[int], *, site_seed: int, region: str, proband_sex: str, male_x_style: str) -> dict[str, str]:
    """Genotypes of proband, father and mother at one site, from the proband's called alleles.

    ``region`` is "autosome" (also the PAR intervals of chrX) or "x_nonpar". A male
    proband's non-PAR X call is one allele.
    """
    rng = random.Random(site_seed)
    if region == "x_nonpar" and proband_sex == "1":
        (allele,) = set(alleles)
        return {"proband": _male(allele, male_x_style), "father": _male(0, male_x_style), "mother": _pair(0, allele)}
    first, second = sorted(alleles)
    paternal, maternal = (first, second) if rng.random() < 0.5 else (second, first)
    father = _male(paternal, male_x_style) if region == "x_nonpar" else _pair(0, paternal)
    return {"proband": _pair(first, second), "father": father, "mother": _pair(0, maternal)}


def _open(path: Path):
    return gzip.open(path, "rt", encoding="utf-8") if str(path).endswith((".gz", ".bgz")) else open(path, encoding="utf-8")


def _in_par(pos: int, par: list) -> bool:
    return any(start < pos <= end for start, end in par)


def _alleles(gt: str) -> list[int] | None:
    if not _GT.match(gt):
        return None
    parts = gt.replace("|", "/").split("/")
    if "." in parts:
        return None
    return [int(p) for p in parts]


def _scan(vcf: Path, par: list) -> dict:
    """First pass: header, sample, sort order, and the sex evidence of non-PAR chrX."""
    header, contig_order, contig_lines, sample = [], [], {}, None
    haploid = diploid = 0
    previous = (-1, 0)
    with _open(vcf) as handle:
        for number, line in enumerate(handle):
            line = line.rstrip("\n")
            if number == 0 and not line.startswith("##fileformat="):
                raise BackgroundError(f"{Path(vcf).name}: the first line is not ##fileformat=")
            if line.startswith("##"):
                header.append(line)
                if line.startswith("##contig=<"):
                    name = re.search(r"[<,]ID=([^,>]+)", line)
                    if name:
                        contig_order.append(name[1])
                        contig_lines[name[1]] = line
                continue
            if line.startswith("#CHROM"):
                samples = line.split("\t")[9:]
                if len(samples) != 1:
                    raise BackgroundError(f"{Path(vcf).name} has {len(samples)} samples; a background is made from a VCF with one sample")
                sample = samples[0]
                continue
            if not line:
                continue
            if sample is None:
                raise BackgroundError(f"{Path(vcf).name}: a record comes before the #CHROM line")
            cells = line.split("\t", 10)
            chrom, pos = cells[0], int(cells[1])
            if chrom not in contig_lines:
                raise BackgroundError(f"{Path(vcf).name}: record on {chrom}, a contig its header does not declare")
            key = (contig_order.index(chrom), pos)
            if key < previous:
                raise BackgroundError(f"{Path(vcf).name} is not sorted by its contig order and position (at {chrom}:{pos})")
            previous = key
            if chrom == "chrX" and not _in_par(pos, par) and cells[6] in (".", "PASS"):
                alleles = _alleles(cells[9].split(":", 1)[0])
                if alleles is not None:
                    if len(alleles) == 1:
                        haploid += 1
                    else:
                        diploid += 1
    if sample is None:
        raise BackgroundError(f"{Path(vcf).name} has no #CHROM line")
    return {"header": header, "contig_lines": contig_lines, "sample": sample, "haploid": haploid, "diploid": diploid}


def infer_sex(haploid: int, diploid: int, male_haploid_x_share: float) -> str:
    """PED sex code of the source sample from its passing non-PAR chrX calls."""
    total = haploid + diploid
    if total and haploid / total >= male_haploid_x_share:
        return "1"
    if total and haploid == 0:
        return "2"
    raise BackgroundError(
        f"the source sample's sex is not clear from its non-PAR chrX calls: {haploid} haploid, {diploid} diploid "
        f"(male needs a haploid share of at least {male_haploid_x_share}, female none)"
    )


def make_background(vcf: Path, out_dir: Path, *, seed: int, par: list, male_x_style: str, male_haploid_x_share: float, producer: str = "synthetic-case-builder") -> dict:
    """Write ``background_trio.vcf.gz``, ``background_trio.ped`` and ``background.json`` under ``out_dir``."""
    cio = _sibling("scb_contract_io")
    vcf, out_dir = Path(vcf), Path(out_dir)
    if not vcf.is_file():
        raise BackgroundError(f"single-sample VCF {vcf.name} not found")
    if (out_dir / BACKGROUND_VCF).exists():
        raise BackgroundError(f"{out_dir.name}/{BACKGROUND_VCF} exists already; choose an empty output folder")
    scan = _scan(vcf, par)
    sample = scan["sample"]
    sex = infer_sex(scan["haploid"], scan["diploid"], male_haploid_x_share)
    father, mother = f"{sample}_sim_father", f"{sample}_sim_mother"
    source_sha = cio.sha256_of(vcf)
    kept_contigs = [c for c in KEPT_CONTIGS if c in scan["contig_lines"]]

    header = []
    for line in scan["header"]:
        if line.startswith("##FORMAT=<"):
            continue
        if line.startswith("##contig=<"):
            continue
        header.append(line)
    header.append('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    header += [scan["contig_lines"][c] for c in kept_contigs]
    header.append(
        f'##scb_background=<Source="{vcf.name}",SourceSha256="{source_sha}",Proband="{sample}",ProbandSex="{sex}",'
        f'Father="{father}",Mother="{mother}",Parents="simulated",Seed={seed},'
        'Description="Proband calls from the source sample, unphased; parents simulated by Mendelian transmission, '
        'their other allele REF; no de novo or parent-only variants; made by synthetic-case-builder">'
    )
    header.append("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", sample, father, mother]))

    dropped: Counter = Counter()
    read = kept = 0
    out_dir.mkdir(parents=True, exist_ok=True)
    target = out_dir / BACKGROUND_VCF
    with open(target, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, filename="", compresslevel=6) as gz, _open(vcf) as handle:
        gz.write(("\n".join(header) + "\n").encode("utf-8"))
        buffer = []
        for line in handle:
            if line.startswith("#"):
                continue
            line = line.rstrip("\n")
            if not line:
                continue
            read += 1
            cells = line.split("\t")
            chrom, pos, ref, alts, filt = cells[0], int(cells[1]), cells[3], cells[4].split(","), cells[6]
            if chrom not in kept_contigs:
                dropped["contig"] += 1
                continue
            if filt not in (".", "PASS"):
                dropped["filter"] += 1
                continue
            alleles = _alleles(cells[9].split(":", 1)[0])
            if alleles is None:
                dropped["no_call"] += 1
                continue
            if not _ALLELE.match(ref) or not all(_ALLELE.match(a) for a in alts) or max(alleles) > len(alts):
                dropped["allele"] += 1
                continue
            if not any(alleles):
                dropped["no_alt"] += 1
                continue
            region = "x_nonpar" if chrom == "chrX" and not _in_par(pos, par) else "autosome"
            if region == "x_nonpar" and sex == "1":
                fits = len(set(alleles)) == 1
            else:
                fits = len(alleles) == 2
            if not fits:
                dropped["ploidy"] += 1
                continue
            gts = parental_genotypes(alleles, site_seed=site_seed(seed, chrom, pos, ref, cells[4]), region=region, proband_sex=sex, male_x_style=male_x_style)
            buffer.append("\t".join(cells[:8] + ["GT", gts["proband"], gts["father"], gts["mother"]]))
            kept += 1
            if len(buffer) >= 50000:
                gz.write(("\n".join(buffer) + "\n").encode("utf-8"))
                buffer = []
        if buffer:
            gz.write(("\n".join(buffer) + "\n").encode("utf-8"))

    ped_rows = [
        {"family_id": "BACKGROUND", "individual_id": sample, "paternal_id": father, "maternal_id": mother, "sex": sex, "phenotype": "2"},
        {"family_id": "BACKGROUND", "individual_id": father, "paternal_id": "0", "maternal_id": "0", "sex": "1", "phenotype": "1"},
        {"family_id": "BACKGROUND", "individual_id": mother, "paternal_id": "0", "maternal_id": "0", "sex": "2", "phenotype": "1"},
    ]
    cio.write_tsv(ped_rows, cio.load_schema("pedigree"), out_dir / BACKGROUND_PED)
    summary = {
        "source": vcf.name,
        "source_sha256": source_sha,
        "proband": sample,
        "father": father,
        "mother": mother,
        "proband_sex": sex,
        "sex_evidence": {"x_nonpar_haploid": scan["haploid"], "x_nonpar_diploid": scan["diploid"]},
        "parents": "simulated by Mendelian transmission; the untransmitted allele is REF",
        "seed": seed,
        "male_x_style": male_x_style,
        "contigs_kept": kept_contigs,
        "records_read": read,
        "records_kept": kept,
        "dropped": dict(sorted(dropped.items())),
        "output": BACKGROUND_VCF,
        "output_sha256": cio.sha256_of(target),
        "pedigree": BACKGROUND_PED,
        "pedigree_sha256": cio.sha256_of(out_dir / BACKGROUND_PED),
        "producer": producer,
    }
    (out_dir / BACKGROUND_JSON).write_bytes((json.dumps(summary, indent=2) + "\n").encode("utf-8"))
    return summary


def read_background_header(meta: list[str]) -> dict | None:
    """The ``##scb_background`` line of a template's header as a dict, or None."""
    for line in meta:
        if line.startswith("##scb_background=<"):
            body = line[len("##scb_background=<"):-1]
            fields = {m[1]: m[2] if m[2] is not None else m[3] for m in re.finditer(r'(\w+)=(?:"([^"]*)"|([^,>"]*))', body)}
            fields["proband_sex"] = fields.get("ProbandSex")
            return fields
    return None
