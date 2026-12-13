# Validation: wgs-input-checker

## Level 2 (PLAN.md 9.2)

Criterion, from PLAN.md section 9.2, row 2:

> The real step 0.5 raredisease outputs pass; a deliberately mislabelled pedigree and a sample
> swap are caught; a public aligned and annotated trio if one is available

Script: `validation/wic_level2.py`. It runs this skill's own script (and, for the last step, its
own estimate module). It imports no other skill. Inputs are read in place and never copied into
the repository. The run is light (under 10 seconds in all), so it was run directly.

### Run 1 (skill code at f4fea014, 6 December 2026)

The script itself was committed afterwards, unchanged, in aeeb10f2; no skill module changed in between.

```bash
uv run python skills/wgs-input-checker/validation/wic_level2.py \
  --work /data/work/wic-level2-f4fea014 --out /data/runs/wic-level2-f4fea014
```

Result: `/data/runs/wic-level2-f4fea014/level2.json`. The step 0.5 data is
`/data/runs/smoke-raredisease/results` (nf-core/raredisease 4.0.0 `test` profile: nine regions
of the GIAB Ashkenazi trio on a reference cut from GRCh38; case `amusingmarmoset`, child
ACC13778A1, mother ACC13778A2, father ACC13778A3).

| Step | What ran | Result | Pass |
|---|---|---|---|
| smoke_cut | `--input <results> --cut-reference` | Exit 0; input checks `warn` (cut reference; the empty clinical SNV and SV files declare no RankScore); 9 VCFs in the manifest, 33 must-review rows, 0 contract errors. QC `fail`: peddy's own ped_check says child and father are not parent and child, and child and mother are a duplicate | yes (accepted, contract files valid) |
| smoke_nocut | the same without `--cut-reference` | Exit 1: genome build `fail` (chr1 34001 vs 248956422, ...); no contract file | yes |
| mislabel_peddy | results folder with a wrong PED (ACC13778A3 as child of A1 and A2) | QC `fail`; peddy's `predicted_parents` judged against the given PED: A1/A2 predicted parent and child but not in the PED, A2/A3 in the PED but not predicted; the detail says peddy ran with another PED | yes |
| mislabel_vcf | wrong PED, explicit files, no peddy output | QC `fail` from the VCF estimates: A1/A2 IBS0/n 0.0 but not parents in the PED; A2/A3 IBS0/n 0.0789 but parents in the PED; Mendelian error rate 0.234 (79 of 337) | yes |
| swap_smoke | correct PED; the small-variant VCF with the A1 (child) and A3 (father) columns swapped | QC `fail`: A2/A3 predicted parent and child, A1/A2 not; Mendelian error rate 0.234 | yes |
| swap_demo_sex | synthetic demo with the MOTHER and FATHER columns swapped | QC `fail`: FATHER predicted female (het_ratio 1.29), MOTHER predicted male (het_ratio 0, 12 chrY calls) | yes |
| hg002_sex | the VCF sex estimate on chrX and chrY of the GIAB HG002 v5.0q small-variant benchmark (one male) | Predicted male: 0 het and 10000 hom-alt over 10000 counted sites, 37534 non-reference chrY calls | recorded |

### Findings

- **The real step 0.5 outputs are accepted, but their QC is `fail`, and that is peddy's verdict.**
  On the nine small regions, peddy's ped_check calls the real child and father not parent and
  child and the child and mother a duplicate. The VCF estimate (IBS0/n 0.0032 for child and
  father) and bcftools 1.19 `+mendelian2` (4 errors in 337 autosomal SNV sites, the same as the
  skill's count) agree with the PED. The skill copies tool verdicts as written, so it does not
  overrule peddy.
- **The qc/0.9 pass rule cannot be met from the step 0.5 outputs.** Besides peddy's verdicts:
  the results folder has no contamination table (contamination is `not_assessed`), and its chrX
  lies inside peddy's PAR coordinates, so no sex estimate can be made (`not_assessed`). The
  stopped qc-test run (`/data/runs/raredisease-qc-test`) wrote GATK contamination tables for
  A1 and A3 only. On the synthetic demo, which has GRCh38 headers, chrX sites and a GATK table
  per sample, the rule is met (`pass`). Whether real whole-genome inputs meet it depends on a
  contamination output coming with them.
- **A sample swap is caught only through the genotypes.** Swapping VCF columns leaves every
  header check passing (the BAM read groups still name the right people, and the skill does not
  genotype the BAMs). The swap shows as relatedness and Mendelian failures, or as sex failures
  when the swapped people differ in sex and chrX sites exist.
- **HG002**: a benchmark truth set has no hom-ref records and no FORMAT DP, so every sample counts
  at each site; the male call is right, but this is not a caller's output and is recorded, not
  scored.

### Public aligned and annotated trio

None is on disk (checked 6 December 2026): `/data/inputs/giab_aj_trio` holds the Ashkenazi trio
as FASTQ only (433 GB), and `/data/refs/giab/benchmark` holds single-sample HG002 benchmark VCFs
(NIST v4.2.1, chr1 to chr22; v5.0q small variants), neither annotated nor a trio. Nothing was
downloaded for this validation.
