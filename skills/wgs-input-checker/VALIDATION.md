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

### Run 2: real data on merged code (0.1.0 at 6672bba2, 14 December 2026)

The `qc/0.9` validation input (user, 13 December 2026): the public 1000 Genomes CEU trio
(NA12878 proband, NA12891 father, NA12892 mother; family 1463), 30x CRAMs in
`/data/inputs/1kg-ceu-trio`, with three tools run on each CRAM and nothing else, and a trio VCF
cut with `bcftools view -s NA12878,NA12891,NA12892 -c1 -v snps,indels` from the 1000 Genomes
high-coverage phased panel (`1kGP_high_coverage_Illumina.<chr>.filtered.SNV_INDEL_SV_phased_panel`,
chr1 to chr22 and chrX). Everything is kept in `/data/runs/trio-qc` (read-only); the command is
`scripts/run_wic.sh`. `state.json` records the checkout at fc2efd72; `git diff 6672bba2 fc2efd72 --
skills/wgs-input-checker` is empty, so the skill code is that of 6672bba2. Tool versions, from
`versions/tool_versions.tsv`: ngs-bits SampleGender 2025_12, VerifyBamID2 2.0.1 (its bundled
`1000g.phase3.100k.b38` resource), mosdepth 0.3.10, each from a pinned image digest; reference
`Homo_sapiens_assembly38.fasta` (sha256 93157a16...5564), whose `.dict` M5s equal every CRAM `@SQ` M5.

Result (`wic-out/`), values quoted from its files:

| What | Value |
|---|---|
| Run time | `real 8m40.684s` (`logs/wic.log`); `clawbio run wgs-check` timed out at 300 s first (`state.json`) |
| Input checks | `warn`: only `annotation fields` (the panel VCF is not annotated: no CSQ, RankScore, FOUND_IN, AD, DP, GQ) |
| VCF | `1463_trio.snv_indel.vcf.gz`, 6013535 records, 0 with more than one ALT |
| CRAM headers | 3366 contigs each, read by the built-in reader; `@RG SM` NA12878, NA12891, NA12892 |
| QC `overall_status` | `pass` |
| Sex (ngs-bits `gender`) | NA12878 female, NA12891 male, NA12892 female: each matches the PED |
| Contamination (VerifyBamID2 `FREEMIX`) | 1.72616e-06, 1.02378e-06, 1.56567e-09 |
| Coverage (mosdepth `mean`, `total`) | 31.46, 33.66, 33.48 |
| Relatedness (VCF estimate, IBS0/n) | NA12878-NA12891 8e-05, NA12878-NA12892 0.000181, NA12891-NA12892 0.081515 |
| Mendelian error rate (VCF estimate) | 0.000294 |
| Must-review | 12 rows, all `not_assessed` (no ExpansionHunter, SMN or mitochondrial input) |
| Gaps | every QC `tool_version` `unknown`; `reference.name` "not stated in the inputs"; `callers` and `info_fields` empty; `normalised` true from the multi-ALT count alone |

The relatedness and Mendelian checks come from the skill's own estimate on the same VCF, so they are
partly circular: they show the panel's genotypes are a consistent trio, not that the CRAMs are.

### Run 3: 0.1.1 on the same trio (14 December 2026)

Branch `skill/wgs-input-checker-011` at 2a33eb6d (unmerged), the inputs of run 2 plus
`--versions /data/runs/trio-qc/versions/tool_versions.tsv`, run through `clawbio run wgs-check`
(`scripts/run_wic_011.sh`, log `logs/wic_011.log`). No `--reference-name` or `--reference-fasta`:
the trio VCF is cut from the 1000 Genomes panel, whose reference is not stated in it, and the
Broad FASTA used for the QC tools is not the file the calls were made on. Output:
`/data/runs/trio-qc/wic-out-011/` (its VCF hard-linked to `vcf/`; `sha256sum -c` of its
reproducibility checksums passes).

| What | 0.1.0 (run 2) | 0.1.1 (run 3) |
|---|---|---|
| Run time | 8 min 41 s directly; `clawbio run` timed out at 300 s | 318.6 s through `clawbio run`, exit 0 |
| QC `tool_version` | `unknown` for every tool | ngs-bits SampleGender `2025_12`, VerifyBamID2 `2.0.1`, mosdepth `0.3.10`; the table's rows `VerifyBamID2 resource`, `bcftools`, `htslib (host bcftools, tabix)` and `reference` listed as not used |
| `reference` | `{"name": "not stated in the inputs", "sha256": null}` | `{"name": "GRCh38_full_analysis_set_plus_decoy_hla.fa", "sha256": null}`, source `BAM/CRAM @SQ UR`, input check `warn` (the alignment reference, not stated for the calls) |
| Reference sequences | not checked | `pass`: 3366 contigs with the same `@SQ M5` in the three CRAMs |
| `normalised` | true (multi-ALT count only) | true: 6013535 records, 0 with more than one ALT, 0 that bcftools norm would realign or trim (the main session's `bcftools norm` on this VCF also realigned 0, BUILD_STATUS.md 2026-12-14) |
| QC values and `overall_status` | as in run 2 | unchanged: `pass`, every value equal to run 2 |
| Must-review | 12 rows, `not_assessed` | the same 12 rows; their tools (ExpansionHunter, MitoSAlt, SMNCopyNumberCaller, mt_deletion_script) keep `unknown`, as nothing was run |
| Still empty | `callers`, `info_fields` | unchanged: the panel VCF has no `FOUND_IN` and no annotation |

The time fell from 521 s to 319 s mainly because 0.1.0 read each 15 to 17 GB CRAM whole to take
its first 4 MiB (`Path.read_bytes()[: 1 << 22]`); 0.1.1 reads the head only. Times are from one run
each on this machine, with other jobs running, so the split is not measured.

`--reference-fasta` on the same headers (`wic_reference.resolve` called directly with the three
CRAM headers and `/data/refs/grch38_broad/Homo_sapiens_assembly38.fasta`, 7.0 s): name
`Homo_sapiens_assembly38.fasta`, sha256 `93157a161863464c9435062fd67c173fdaf99cb8b32f1455018361387ffa5564`
(the value `versions/tool_versions.tsv` recorded independently); `reference sequences` `pass`,
3366 contigs with the same MD5 in `Homo_sapiens_assembly38.dict` and the three CRAMs; a `warn`
that the CRAMs' UR names another file.

### Public aligned and annotated trio

An aligned public trio is used in runs 2 and 3 (the CEU trio); it is not annotated, so the
annotation-field checks and `callers` are not exercised on real whole-genome input.

None was on disk on 6 December 2026: `/data/inputs/giab_aj_trio` holds the Ashkenazi trio
as FASTQ only (433 GB), and `/data/refs/giab/benchmark` holds single-sample HG002 benchmark VCFs
(NIST v4.2.1, chr1 to chr22; v5.0q small variants), neither annotated nor a trio. Nothing was
downloaded for this validation.
