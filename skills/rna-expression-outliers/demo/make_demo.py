#!/usr/bin/env python3
"""Make the synthetic demo of rna-expression-outliers. Nothing here is real data or OUTRIDER output.

Writes, next to this file:
  counts.tsv                12 samples (SYN01 to SYN12) x 120 genes (FAKE001 to FAKE120), raw integer counts
  metadata.tsv              sample_id, sex, batch
  genes.txt                 the genes the demo reports (one is absent, one fails the filter)
  outrider_results_all.tsv  a synthetic table in the layout r/reo_export_outrider.R writes from OUTRIDER
                            results(all = TRUE), made with a simple leave-one-out z-score, not OUTRIDER

Counts are gamma-Poisson-like draws around a per-gene mean with per-sample size factors. FAKE007 is
planted in SYN01 at 5 % of its expected count (a planted expression outlier, the way OUTRIDER's own
injectOutliers scales one count). FAKE120 has no read in any sample, so OUTRIDER's minimum-count
filter removes it. Run: uv run python skills/rna-expression-outliers/demo/make_demo.py
"""

from __future__ import annotations

import math
import random
import statistics
from pathlib import Path

HERE = Path(__file__).resolve().parent
SEED = 20261206
SAMPLES = [f"SYN{i:02d}" for i in range(1, 13)]
GENES = [f"FAKE{g:03d}" for g in range(1, 121)]
PLANTED = ("FAKE007", "SYN01", 0.05)
SILENT = "FAKE120"
COLUMNS = ("geneID", "sampleID", "pValue", "padjust", "zScore", "l2fc", "rawcounts", "meanRawcounts", "normcounts", "meanCorrected", "theta",
           "aberrant", "AberrantBySample", "AberrantByGene", "padj_rank", "foldChange")
PADJ_CUTOFF = 0.05


def make_counts(rng: random.Random) -> dict[str, list[int]]:
    size = {s: rng.uniform(0.7, 1.4) for s in SAMPLES}
    counts = {}
    for gene in GENES:
        if gene == SILENT:
            counts[gene] = [0] * len(SAMPLES)
            continue
        mu = math.exp(rng.uniform(math.log(20), math.log(2000)))
        row = []
        for s in SAMPLES:
            lam = mu * size[s] * rng.gammavariate(10, 0.1)
            if (gene, s) == PLANTED[:2]:
                lam *= PLANTED[2]
            row.append(max(0, round(rng.gauss(lam, math.sqrt(lam)))))
        counts[gene] = row
    return counts


def by_adjust(pvalues: list[float]) -> list[float]:
    """Benjamini-Yekutieli adjustment (R's p.adjust(method = 'BY'), the method OUTRIDER's computePvalues uses by default)."""
    n = len(pvalues)
    c = sum(1 / k for k in range(1, n + 1))
    order = sorted(range(n), key=lambda i: pvalues[i], reverse=True)
    out, running = [0.0] * n, 1.0
    for rank, i in zip(range(n, 0, -1), order):
        running = min(running, c * n / rank * pvalues[i])
        out[i] = min(1.0, running)
    return out


def synthetic_results(counts: dict[str, list[int]]) -> list[dict]:
    kept = [g for g in GENES if sum(counts[g]) > 0 and sum(counts[g]) >= len(SAMPLES) / 100]
    logs = {g: [math.log(c) if c > 0 else float("-inf") for c in counts[g]] for g in kept}
    geo = {g: statistics.fmean(v) for g, v in logs.items() if all(math.isfinite(x) for x in v)}
    sf = [math.exp(statistics.median(logs[g][j] - geo[g] for g in geo if counts[g][j] > 0)) for j in range(len(SAMPLES))]
    norm = {g: [counts[g][j] / sf[j] for j in range(len(SAMPLES))] for g in kept}
    table = {}
    for g in kept:
        x = [math.log2(v + 1) for v in norm[g]]
        mean_norm = statistics.fmean(norm[g])
        for j, s in enumerate(SAMPLES):
            others = x[:j] + x[j + 1:]
            sd = statistics.stdev(others) or 1e-6
            z = (x[j] - statistics.fmean(others)) / sd
            p = math.erfc(abs(z) / math.sqrt(2))
            l2fc = math.log2((norm[g][j] + 1) / (mean_norm + 1))
            table[(g, s)] = {"geneID": g, "sampleID": s, "pValue": p, "zScore": round(z, 2), "l2fc": round(l2fc, 2), "rawcounts": counts[g][j],
                             "meanRawcounts": round(statistics.fmean(counts[g]), 2), "normcounts": round(norm[g][j], 2),
                             "meanCorrected": round(mean_norm, 2), "theta": 25.0, "foldChange": round(2 ** round(l2fc, 2), 2)}
    for s in SAMPLES:
        padj = by_adjust([table[(g, s)]["pValue"] for g in kept])
        ranks = sorted(range(len(kept)), key=lambda i: padj[i])
        for rank, i in enumerate(ranks, start=1):
            table[(kept[i], s)].update(padjust=padj[i], padj_rank=rank)
    for row in table.values():
        row["aberrant"] = "TRUE" if row["padjust"] <= PADJ_CUTOFF else "FALSE"
    by_sample = {s: sum(table[(g, s)]["aberrant"] == "TRUE" for g in kept) for s in SAMPLES}
    by_gene = {g: sum(table[(g, s)]["aberrant"] == "TRUE" for s in SAMPLES) for g in kept}
    for row in table.values():
        row["AberrantBySample"], row["AberrantByGene"] = by_sample[row["sampleID"]], by_gene[row["geneID"]]
    return [table[k] for k in sorted(table, key=lambda k: (k[1], k[0]))]


def _cell(value) -> str:
    return repr(value) if isinstance(value, float) else str(value)


def main() -> None:
    rng = random.Random(SEED)
    counts = make_counts(rng)
    lines = ["\t".join(["gene_id", *SAMPLES])] + ["\t".join([g, *map(str, counts[g])]) for g in GENES]
    (HERE / "counts.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    meta = ["sample_id\tsex\tbatch"] + [f"{s}\t{'F' if i % 2 == 0 else 'M'}\tB{1 + i // 6}" for i, s in enumerate(SAMPLES)]
    (HERE / "metadata.tsv").write_text("\n".join(meta) + "\n", encoding="utf-8")
    (HERE / "genes.txt").write_text("# genes to report in the demo (synthetic names)\nFAKE007\nFAKE012\nFAKE999\nFAKE120\n", encoding="utf-8")
    rows = synthetic_results(counts)
    out = ["\t".join(COLUMNS)] + ["\t".join(_cell(r[c]) for c in COLUMNS) for r in rows]
    (HERE / "outrider_results_all.tsv").write_text("\n".join(out) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
