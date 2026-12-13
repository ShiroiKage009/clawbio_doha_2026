# Validation: rna-expression-outliers

## Level 2 (PLAN.md 9.2)

Criterion, from PLAN.md section 9.2, row 8, and 9.3:

> A public whole-blood count matrix (9.3) with a planted expression outlier: recovered at default
> cut-offs or not, with the sample size used

### Data

GTEx Analysis v10, Whole Blood gene read counts, with the open-access sample attributes and subject
phenotypes and the GENCODE v39 genes GTF the release was quantified with. Downloaded 2026-12-06 to
`/data/inputs/gtex-v10-whole-blood/` (no sign-in; addresses from the GTEx Portal API
`/api/v2/dataset/openAccessFilesMetadata?project_id=adult-gtex`; every md5 matched the provider's
`x-goog-hash`; `PROVENANCE.md` and `SHA256SUMS` there). 59033 genes x 803 samples, 218 MB in all.
The licence or terms of use of the GTEx open-access files were not found in the provider metadata
and are **not verified** (PROVENANCE.md).

### Input (reduced route, stated)

`validation/prepare_gtex_level2.py --out /data/work/reo-level2/input --n 120` (seed 20261206):

- 120 of the 803 samples, drawn at random; the first drawn, GTEX-PX3G-0006-SM-5SI7E, plays the proband.
  120 is above DROP's recommendation of 50 and keeps one fit under an hour on this machine.
- Planted with OUTRIDER 1.26.3's own injection formula (`injectOutliers`, read from the package):
  new count = round(sf * 2^(sign * z * sd(log2(1 + norm)) + log2(1 + norm))).
- Proband: one plant, injected z = 4, low. Ten other samples (the "panel") get one plant each on a
  different gene, |z| 2 to 6, low and high, to show how recovery depends on effect size. Genes are
  drawn from protein-coding genes with no zero count and median count 100 to 5000 (a project prior
  of the validation script, not of the skill). The panel samples are passed as `--relatives` only so
  that their rows are written; they are not relatives.

### Run (code at c12f962f, 6 to 7 December 2026)

```bash
/data/runs/reo-level2/run.sh      # detached; state file /data/runs/reo-level2/state.json
uv run python skills/rna-expression-outliers/validation/score_level2.py \
  --truth /data/work/reo-level2/input/truth.json \
  --run /data/runs/reo-level2/output_gtf
```

Both fits use DROP's defaults (autoencoder, OHT q, padj 0.05, z cut-off 0, seed 42), 16 threads,
OUTRIDER 1.26.3 in the nf-core/drop 1.0.0 image.

### Result 1: with the GENCODE v39 GTF (FPKM filter, DROP's default path)

120 samples; 13374 of 59033 genes pass the FPKM filter; q = 30; 0 genes missing from the GTF.
From start to outliers.tsv 27 min; contract validation of the 147114 rows written for 11 samples took another 4 min.

**Proband: recovered.** The planted gene (CLIP1, ENSG00000130779; 5177 to 932 reads) is called with
padj 2.2e-08, z-score -8.14, rank 1 of the proband's 13374 rows, and is the proband's only call.

Panel, same fit (recovered 6 of 10):

| injected z | gene | count before -> after | called | padj | zScore | padj rank in sample |
|---|---|---|---|---|---|---|
| -2 | BMP8A | 67 -> 20 | no: not tested (removed by the FPKM filter; no row) | | | |
| -3 | TRIM68 | 180 -> 84 | no | 1 | -2.15 | 7527 |
| -4 | FBXW8 | 171 -> 29 | no | 1 | -4.32 | 8410 |
| -5 | GCSAM | 47 -> 1 | yes | 0.014 | -7.38 | 2 |
| -6 | AGAP2 | 1447 -> 123 | yes | 5.9e-14 | -9.6 | 1 |
| +2 | ZBED1 | 2294 -> 6437 | no | 0.149 | 4.08 | 5 |
| +3 | FBXL4 | 640 -> 2498 | yes | 0.0011 | 4.95 | 1 |
| +4 | PPIF | 2588 -> 19454 | yes | 0.047 | 4.22 | 1 |
| +5 | SEPHS1 | 689 -> 2668 | yes | 3.5e-07 | 6.33 | 1 |
| +6 | QRSL1 | 362 -> 2232 | yes | 0.00036 | 5.08 | 1 |

Reading: at 120 samples and default cut-offs every plant of injected |z| 5 or 6 and the proband's
z 4 plant on a well-expressed gene are recovered; weak (|z| 2 to 3) and low-count plants are missed.
FBXW8 shows that the reported z-score and the negative-binomial p-value can disagree for a gene
with few reads: z -4.32, padj 1. A gene removed by the filter has no row, which a reader must take
as "not tested", never as "not an outlier".

### Result 2: without a GTF (minimum-count filter)

Not finished. The fit started (47465 of 59033 genes pass OUTRIDER's minimum-count filter, against
13374 with the FPKM filter; OHT q = 12 against 30) and was stopped by the builder during its first
autoencoder iteration, because with about 3.5 times the genes it would have held the machine for
roughly 3 hours for a comparison the criterion does not need. To run it, remove
`/data/runs/reo-level2/output_nogtf` and `/data/work/reo-level2/work_nogtf`, run the second command of
`/data/runs/reo-level2/run.sh` detached, then the scoring command above with both `--run` folders.

## Level 1 evidence kept with the tests

- Known answer from a real OUTRIDER result: three rows of DROP's OUTRIDER_results_all.Rds from the
  nf-core/drop 1.0.0 test-profile run on this machine (`tests/test_reo_outrider.py`).
- The calling rule reproduces OUTRIDER 1.26.3 `aberrant()` (padj <= cut-off, |z| >= cut-off).
- A real fit of the 12-sample demo matrix (integration test): runs, 119 genes tested, the planted
  10-fold drop gets z -2.46 and nominal p 0.019 but padj 1 (not called).

## Not verified

- GTEx open-access terms of use (see Data).
- Recovery at the full 803 samples, or at 50: one cohort size was run.
- Any FRASER or MAE behaviour: out of scope for a count matrix.
