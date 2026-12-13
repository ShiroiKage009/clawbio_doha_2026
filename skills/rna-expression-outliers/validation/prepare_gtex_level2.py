#!/usr/bin/env python3
"""Level-2 input of rna-expression-outliers (PLAN.md 9.2 row 8, 9.3): a GTEx v10 Whole Blood cohort
with expression outliers planted the way OUTRIDER's injectOutliers plants them.

Reads the GTEx files downloaded to /data/inputs/gtex-v10-whole-blood/ (see PROVENANCE.md there) and
writes, under --out (outside the repository):
  counts.gct.gz   the chosen samples, all genes, GCT 1.2, with planted counts
  metadata.tsv    sample_id, SUBJID, SEX, AGE, SMTSD, SMRIN, SMNABTCHT
  truth.json      every planted count: sample, gene, injected z, count before and after

Choice of samples and genes is seeded (--seed) and made from the data, never from a typed name:
  * --n samples drawn from the matrix's columns; the first drawn is the proband;
  * candidate genes: protein-coding in the GTF, no zero count in the chosen samples, median count
    between 100 and 5000 (a project prior, so that a plant is neither trivial nor hopeless);
  * the proband gets one plant (--z, low); --panel other samples each get one plant on a different
    gene, with injected |z| from 2 to 6, low and high, to show how recovery depends on the effect.

Injection follows OUTRIDER 1.26.3 injectOutliers (read from the package in the nf-core/drop 1.0.0
image, 2026-12-06): size factors from estimateSizeFactorsForMatrix on the counts; for gene g and
sample j, fc = z * sd(log2(1 + normcounts_g)); new count = round(sf_j * 2^(sign * fc + log2(1 + norm_gj))).
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import random
import re
import statistics
from pathlib import Path

SRC = Path("/data/inputs/gtex-v10-whole-blood")
_ATTR = re.compile(r'(\S+) "([^"]*)"')


def read_gct(path: Path):
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        assert handle.readline().strip() == "#1.2"
        handle.readline()
        header = handle.readline().rstrip("\n").split("\t")
        rows = [line.rstrip("\n").split("\t") for line in handle]
    return header, rows


def protein_coding(gtf: Path) -> set[str]:
    out = set()
    with open(gtf, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            cells = line.split("\t", 9)
            if cells[2] != "gene":
                continue
            attrs = dict(_ATTR.findall(cells[8]))
            if attrs.get("gene_type") == "protein_coding":
                out.add(attrs["gene_id"])
    return out


def size_factors(counts: list[list[int]]) -> list[float]:
    """DESeq2-style estimateSizeFactorsForMatrix: median ratio to the geometric mean over genes with no zero."""
    usable = [row for row in counts if all(c > 0 for c in row)]
    logs = [[math.log(c) for c in row] for row in usable]
    geo = [statistics.fmean(r) for r in logs]
    n = len(counts[0])
    return [math.exp(statistics.median(r[j] - g for r, g in zip(logs, geo))) for j in range(n)]


def inject(row: list[int], j: int, z: float, sign: int, sf: list[float]) -> int:
    norm = [c / s for c, s in zip(row, sf)]
    sd = statistics.stdev(math.log2(1 + v) for v in norm)
    fc = z * sd
    return round(sf[j] * 2 ** (sign * fc + math.log2(1 + norm[j])))


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--n", type=int, default=120)
    p.add_argument("--seed", type=int, default=20261206)
    p.add_argument("--z", type=float, default=4.0)
    p.add_argument("--panel", type=int, default=10)
    args = p.parse_args()
    rng = random.Random(args.seed)
    header, rows = read_gct(SRC / "gene_reads_v10_whole_blood.gct.gz")
    all_samples = header[2:]
    chosen = rng.sample(sorted(all_samples), args.n)
    proband = chosen[0]
    panel_samples = chosen[1:1 + args.panel]
    idx = [header.index(s) for s in sorted(chosen)]
    samples = sorted(chosen)
    genes = [r[0] for r in rows]
    symbols = [r[1] for r in rows]
    counts = [[int(r[i]) for i in idx] for r in rows]
    coding = protein_coding(SRC / "gencode.v39.GRCh38.genes.gtf")
    candidates = sorted(g for g, row in zip(genes, counts) if g in coding and min(row) > 0 and 100 <= statistics.median(row) <= 5000)
    picked = rng.sample(candidates, 1 + len(panel_samples))
    sf = size_factors(counts)
    gindex = {g: i for i, g in enumerate(genes)}
    zs = [(2, -1), (3, -1), (4, -1), (5, -1), (6, -1), (2, 1), (3, 1), (4, 1), (5, 1), (6, 1)]
    plan = [(proband, picked[0], args.z, -1, "proband")] + [(s, g, zs[k % len(zs)][0], zs[k % len(zs)][1], "panel")
                                                         for k, (s, g) in enumerate(zip(panel_samples, picked[1:]))]
    truth = []
    for sample, gene, z, sign, role in plan:
        i, j = gindex[gene], samples.index(sample)
        before = counts[i][j]
        after = inject(counts[i], j, z, sign, sf)
        counts[i][j] = after
        truth.append({"sample_id": sample, "role": role, "gene": gene, "gene_symbol": symbols[i], "injected_z": z,
                      "direction": "low" if sign < 0 else "high", "count_before": before, "count_after": after, "size_factor": sf[j]})
    args.out.mkdir(parents=True, exist_ok=True)
    with gzip.open(args.out / "counts.gct.gz", "wt", encoding="utf-8") as handle:
        handle.write(f"#1.2\n{len(genes)}\t{len(samples)}\n" + "\t".join(["Name", "Description", *samples]) + "\n")
        for g, s, row in zip(genes, symbols, counts):
            handle.write("\t".join([g, s, *map(str, row)]) + "\n")
    attrs = {}
    with open(SRC / "GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt", encoding="utf-8") as handle:
        cols = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            cells = dict(zip(cols, line.rstrip("\n").split("\t")))
            attrs[cells["SAMPID"]] = cells
    subj = {}
    with open(SRC / "GTEx_Analysis_v10_Annotations_SubjectPhenotypesDS.txt", encoding="utf-8") as handle:
        cols = handle.readline().rstrip("\n").split("\t")
        for line in handle:
            cells = dict(zip(cols, line.rstrip("\n").split("\t")))
            subj[cells["SUBJID"]] = cells
    lines = ["sample_id\tSUBJID\tSEX\tAGE\tSMTSD\tSMRIN\tSMNABTCHT"]
    for s in samples:
        sid = "-".join(s.split("-")[:2])
        a, b = attrs.get(s, {}), subj.get(sid, {})
        lines.append("\t".join([s, sid, b.get("SEX", ""), b.get("AGE", ""), a.get("SMTSD", ""), a.get("SMRIN", ""), a.get("SMNABTCHT", "")]))
    (args.out / "metadata.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    meta = {"source": str(SRC), "n_samples": len(samples), "n_matrix_samples": len(all_samples), "seed": args.seed, "proband": proband,
            "panel": panel_samples, "n_candidate_genes": len(candidates), "plants": truth}
    (args.out / "truth.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"proband": proband, "n": len(samples), "plants": len(truth)}))


if __name__ == "__main__":
    main()
