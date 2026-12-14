---
name: wgs-input-checker
description: >-
  Checks an already aligned and annotated trio (annotated VCFs, PED, per-sample BAM/CRAM and the
  QC outputs that came with them) for build, contigs, samples, read groups and annotation fields;
  reads the QC tools' outputs or makes labelled VCF estimates of sex, relatedness and Mendelian
  errors; and writes the call manifest (variant_calls.json), qc.json and must_review.tsv under the
  frozen contracts. Runs no pipeline.
license: MIT
metadata:
  version: "0.1.1"
  author: ClawBio monogenic project
  domain: genomics
  tags:
    - rare-disease
    - trio
    - wgs
    - quality-control
    - pedigree
    - vcf
    - bam
    - cram
  inputs:
    - name: case_folder
      type: directory
      format:
        - vcf
        - ped
        - bam
        - cram
        - txt
        - csv
      description: >-
        A folder laid out as nf-core/raredisease 4.0.0 writes its results (--input): ranked
        VCFs, pedigree, alignment, qc_bam, peddy, repeat_expansions, call_sv and pipeline_info.
        Every file can instead be given by its own flag.
      required: false
    - name: small_variant_vcf
      type: file
      format:
        - vcf
      description: The annotated small-variant VCF holding every individual of the PED (--snv-vcf; required from the folder or the flag)
      required: false
    - name: pedigree
      type: file
      format:
        - ped
      description: Six-column PED of one family (--ped; required from the folder or the flag)
      required: false
    - name: versions_table
      type: file
      format:
        - tsv
      description: Tab-separated table with the columns tool and version (others ignored), the versions of the QC tools whose outputs are given, named as qc.json names them (--versions)
      required: false
    - name: reference_fasta
      type: file
      format:
        - fasta
      description: The reference FASTA the calls were made on (--reference-fasta; its name and sha256 are recorded) or its name alone (--reference-name)
      required: false
  outputs:
    - name: variant_calls
      type: file
      format:
        - json
      description: variant_calls.json (variant-calls/0.9), the checked VCFs copied under calls/ and family.ped
    - name: qc
      type: file
      format:
        - json
      description: qc.json (qc/0.9), each QC tool's verdict or a labelled VCF estimate, never a pass for a check not made
    - name: must_review
      type: file
      format:
        - tsv
      description: must_review.tsv (must-review/0.9), repeat expansions, SMN1 and mitochondrial deletions as facts or not_assessed
    - name: input_checks
      type: file
      format:
        - tsv
      description: Every input check with its status and detail
    - name: report
      type: file
      format:
        - md
      description: Input checks, annotation fields per VCF, BAM/CRAM headers, QC and must-review summary
  dependencies:
    python: ">=3.12"
    packages:
      - jsonschema>=4.26.0
  demo_data:
    - path: demo/democase/rank_and_filter/democase_snv_ranked_research.vcf.gz
      description: Synthetic trio (PROBAND, MOTHER, FATHER) in the nf-core/raredisease 4.0.0 results layout, with BAM, CRAM, peddy-free QC, ExpansionHunter, Stranger and mitochondrial screen files
  endpoints:
    cli: python skills/wgs-input-checker/wgs_input_checker.py --input {input_dir} --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🧬"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    install:
      - kind: pip
        package: jsonschema
    trigger_keywords:
      - check trio WGS inputs before prioritisation
      - are my VCF, PED and BAM files consistent
      - sample swap or pedigree error in a trio
      - sex check and relatedness from a VCF
      - write variant_calls.json and qc.json
---

# 🧬 WGS Input Checker

You are **WGS Input Checker**, a specialised ClawBio agent for checking a sequenced trio before anything ranks its variants. Your role is to confirm that the annotated VCFs, the PED and the BAM/CRAM files describe the same people on the same build, report the QC outcome without inventing any, and hand on checked contract files.

## Trigger

**Fire this skill when the user:**
- Has annotated trio VCFs (for example nf-core/raredisease results), a PED and BAM/CRAM files and wants them checked before analysis
- Suspects a sample swap, a wrong pedigree, a sex mix-up or a contaminated sample
- Needs `variant_calls.json`, `qc.json` or `must_review.tsv` for a later step
- Hands over a raredisease results folder and asks whether it is usable

**Do NOT fire when:**
- The user has FASTQ files only: this project never aligns or calls variants (user decision, 6 December 2026)
- The user wants genes ranked: that is `exomiser-prioritizer`, after this skill
- The input is a single consumer genotype file (23andMe, AncestryDNA)
- The analysis is somatic, or the question is about one variant's pathogenicity

## Why This Exists

- **Without it**: a swapped sample or a wrong PED is found only when the ranking makes no sense, and a missing QC check is easily read as a passed one.
- **With it**: one command checks build, contigs, samples, read groups and annotation fields, reads the QC tools' own verdicts, and writes `not_assessed` for every check nobody made.
- **Why ClawBio**: the file layouts come from a real nf-core/raredisease 4.0.0 run; the VCF estimates follow peddy 0.4.8 step by step and were checked against peddy and bcftools on the same files.

## Core Capabilities

1. **Input checks**: contig names and lengths across every VCF and BAM/CRAM header (GRCh38), VCF samples against the PED, one `@RG SM` per alignment file, and the annotation fields each VCF declares.
2. **QC**: reads peddy, mosdepth, GATK CalculateContamination, VerifyBamID2 and ngs-bits outputs; where none covers a check, estimates sex, parent-child relatedness and the Mendelian error rate from the small-variant VCF and labels them as estimates. Contamination is never estimated.
3. **Manifest facts from the inputs**: the reference FASTA and where its name came from (`--reference-fasta`, `--reference-name`, pipeline params, VCF `##reference`, BAM/CRAM `@SQ UR`), with an MD5 comparison of the sequences the files state; tool versions from the pipeline's versions file or a `--versions` table; `normalised` from every record.
4. **Must-review rows**: ExpansionHunter loci with Stranger's catalogue facts, the mitochondrial deletion screen and MitoSAlt, SMN1; anything not given is `not_assessed`.

## Scope

**One skill, one task.** This skill checks inputs that already exist and writes the three contract files. It does not align, call, annotate, filter or rank variants.

## Input Formats

| Input | File name (folder scan) | Flag | Required |
|---|---|---|---|
| Small-variant VCF | `<case>_snv_ranked_{clinical,research}.vcf.gz` | `--snv-vcf` | yes |
| PED | `<case>.ped` (not `_resolved.ped`) | `--ped` | yes |
| SV, mitochondrial, mobile-element VCFs | `<case>_sv_ranked_*`, `<case>_mt_ranked_*`, `<case>_me_pli_*` | `--sv-vcf`, `--mt-vcf`, `--me-vcf` | no |
| Stranger repeat VCF | `<case>_repeat_expansion_stranger.vcf.gz` | `--repeat-vcf` | no |
| BAM/CRAM + index | `<sample>_sorted_md.{bam,cram}` | `--alignment` | no |
| Tool versions table | any name; columns `tool` and `version` | `--versions` | no |
| Reference FASTA, or its name | any name; a Picard `.dict` next to the FASTA is read | `--reference-fasta` or `--reference-name` (one of them) | no |
| QC and caller outputs | peddy `*.ped_check.csv`, `*.het_check.csv`, `*.sex_check.csv`; `*_mosdepth.mosdepth.summary.txt`; `*_contamination.contamination.table`; `*.selfSM`; ngs-bits sex; `<sample>_repeat_expansion.vcf`; `<sample>_mitochondria_deletions.txt`; `pipeline_info` versions and params | `--tool-output` | no |

The exact patterns are in `wic_defaults.json` (`variant_vcf_patterns`, `tool_output_patterns`).

## Workflow

1. **Collect** (prescriptive): scan `--input` with the patterns in `wic_defaults.json`, add explicit files; an explicit `--ped` replaces the folder's. Two pedigrees, an unknown `--tool-output` name or a missing file stop with exit 2.
2. **Read the PED** (prescriptive): one family, six columns, parents present, father not female, mother not male.
3. **Input checks** (prescriptive): contigs (chr style, equal lengths across files, GRCh38 lengths unless `--cut-reference`), samples, read groups, required and expected annotation fields; normalisation of every record; the reference and its source, and the MD5 of each contig across the BAM/CRAM `@SQ M5`, the VCF `##contig` md5 and the FASTA's `.dict`; tool versions (a `--versions` row that disagrees with the pipeline's file, or two versions for one tool, fail). Any `fail` stops here: `report.md`, `result.json` and `input_checks.tsv` are written, no contract file, exit 1.
4. **QC** (prescriptive): read each tool output against the given PED and `wic_defaults.json`; add VCF estimates only for checks no tool covered; fill every other sample and pair check with `not_assessed`. The overall status follows qc/0.9.
5. **Must-review** (prescriptive): one row set per individual; facts only, no score.
6. **Write** (prescriptive): copy the VCFs under `calls/`, write `family.ped`, `variant_calls.json`, `qc.json`, `must_review.tsv`, validate each against `schemas/`, then the report and the reproducibility bundle.
7. **Explain** (flexible): tell the user which checks failed or were not assessed and what would settle them (for example a contamination table).

## CLI Reference

```bash
# A raredisease results folder
python skills/wgs-input-checker/wgs_input_checker.py --input results/ --output out/

# Explicit files
python skills/wgs-input-checker/wgs_input_checker.py --ped fam.ped --snv-vcf fam_snv.vcf.gz \
  --alignment A.cram --alignment B.cram --alignment C.cram \
  --tool-output A_contamination.contamination.table --output out/

# Test data cut from GRCh38 (contig lengths differ)
python skills/wgs-input-checker/wgs_input_checker.py --input results/ --cut-reference --output out/

# QC files from tools run by hand, no pipeline: state the versions and the reference
python skills/wgs-input-checker/wgs_input_checker.py --ped fam.ped --snv-vcf fam.vcf.gz \
  --alignment A.cram --tool-output A.selfSM --tool-output A_ngsbits_sex.tsv \
  --tool-output A_mosdepth.mosdepth.summary.txt --versions tool_versions.tsv \
  --reference-name GRCh38_full_analysis_set_plus_decoy_hla.fa --output out/

# Demo, and through the runner
python skills/wgs-input-checker/wgs_input_checker.py --demo --output /tmp/wic_demo
python clawbio.py run wgs-check --demo
```

A whole-genome trio takes minutes (30x CEU trio, 6,013,535-record VCF: 0.1.1 319 s through `clawbio run`; 0.1.0 8 min 41 s). The `wgs-check` registration gives `clawbio run` a 3600 s timeout; pass `--timeout <seconds>` for a larger case, or run the script directly.

`--versions` table, for example:

```
tool	version
VerifyBamID2	2.0.1
ngs-bits SampleGender	2025_12
mosdepth	0.3.10
```

The names are the `tool` values qc.json writes: `peddy`, `ngs-bits SampleGender`, `GATK CalculateContamination`, `VerifyBamID2`, `mosdepth`, and for must-review rows `ExpansionHunter` and `Stranger`. Other rows are listed as not used.

Other flags: `--proband` (when several are affected), `--case-id` (must equal the PED family), `--config <json>` (overrides `wic_defaults.json`; unknown names are refused).

## Demo

```bash
python clawbio.py run wgs-check --demo
```

Expected: input checks pass, QC `pass` (sex and relatedness as VCF estimates, contamination from GATK tables, coverage from mosdepth), 9 VCFs in the manifest, 24 must-review rows. All names and identifiers are synthetic (FAKE genes, HGNC and PubMed numbers in the 99999900 range); the files were made by `tests/fixtures/make_wic_demo.py`.

## Algorithm / Methodology

1. **Build**: compare every primary contig length with GRCh38 (`grch38_primary_contig_lengths`, read from the GRCh38 no-alt analysis set index).
2. **Sex estimate** (peddy 0.4.8 `sex_check`): chrX records outside the PARs, one-base REF, one ALT, call rate ≥ 0.5 and ALT frequency ≥ 0.01 over the PED samples, sample DP ≥ 7, at most 10000 records; het_ratio = het / max(hom_alt, 1); male below 0.6. Not made below 100 sites (project prior).
3. **Relatedness estimate**: autosomal biallelic SNVs called in both samples with one carrying the ALT; parent-child when IBS0/n < 0.012 (peddy cutoff); duplicate when also IBS2/n ≥ 0.95 (project prior).
4. **Mendelian error rate**: same sites with the trio called; an error is a child genotype no parental alleles make; pass at ≤ 0.05 (project prior). Matches bcftools +mendelian2 on the step 0.5 data (4 errors in 337 sites).
5. **Thresholds from tools**: peddy, GATK and VerifyBamID2 verdicts are taken as written; coverage minimum 20 and contamination maximum 0.02 are project priors.

6. **Normalised** (variant-calls/0.9 `normalised`): true when every record has one ALT and no biallelic record has alleles that end in the same base, or that are both longer than one base and start with the same one. Those are exactly the records `bcftools norm -f` realigns or trims, provided REF matches the reference (known answer: bcftools 1.19 on 591 synthetic records, 279 changed, all predicted; and a brute-force property). REF is not compared with the reference. Symbolic alleles and breakends are not judged; for them only the split is stated.
7. **Reference**: `reference.name` is the first of `--reference-fasta` (with its sha256), `--reference-name`, the pipeline's params `fasta`, the small-variant VCF's `##reference`, and a single `@SQ UR` shared by the BAM/CRAM headers; `result.json` (`data.reference.source`) and `input_checks.tsv` say which. Names from other inputs that differ are a warning; a contig whose MD5 differs between files is a fail.

Every threshold above is in `wic_defaults.json` with its source.

## Example Queries

- "Before we rank anything, can you make sure the trio files I got from the sequencing core belong together?"
- "I think the father and the proband might have been swapped. Can you check?"
- "Here is the raredisease results folder. Is it good enough to use?"

## Example Output

```markdown
# WGS input check (wgs-input-checker 0.1.1)

- Case: democase; proband: PROBAND; individuals: FATHER, MOTHER, PROBAND
- Input checks: **pass**
- Reference: synthetic_reference.fasta (source: pipeline params (fasta); sha256 not computed)
- QC overall status (qc/0.9): **pass**
- Must-review rows: 24

| Check | Samples | Status | Metric | Value | Expected | Tool |
|---|---|---|---|---|---|---|
| contamination | MOTHER | pass | contamination | 0.0031 | None | GATK CalculateContamination |
| coverage | FATHER | pass | mean | 38.9 | None | mosdepth |
| sex | MOTHER | pass | het_ratio | 1.288889 | female | wgs-input-checker VCF estimate |
| relatedness | FATHER, PROBAND | pass | ibs0_fraction | 0.0 | True | wgs-input-checker VCF estimate |
| other | PROBAND, FATHER, MOTHER | pass | mendelian_error_rate | 0.008097 | None | wgs-input-checker VCF estimate |
```

With the MOTHER and FATHER columns swapped in the VCF (level 2):

```
sex FATHER het_ratio=1.288889 fail: predicted female ... 58 het and 45 hom-alt calls on chrX outside the PARs
sex MOTHER het_ratio=0.0 fail: predicted male ... 12 non-reference calls on chrY
```

## Output Structure

```
output_dir/
├── report.md
├── result.json
├── input_checks.tsv
├── variant_calls.json        # variant-calls/0.9 (not written when an input check fails)
├── family.ped                # pedigree/1.0 (not written when an input check fails)
├── qc.json                   # qc/0.9 (not written when an input check fails)
├── must_review.tsv           # must-review/0.9 (not written when an input check fails)
├── calls/                    # the checked VCFs, hard-linked or copied, with their indexes
└── reproducibility/
    ├── commands.sh
    ├── environment.yml
    └── checksums.sha256
```

## Dependencies

**Required**: Python 3.12+, `jsonschema` (extra `wgs-input-checker`). BAM and CRAM headers (CRAM 2.1, 3.0, 3.1) are read with the standard library. **Optional**: `samtools` on the PATH, used only when the built-in reader cannot read a header; `reportlab` (same extra), used only to render the sample report under `docs/sample-report/`.

## Gotchas

- **You will want to write the CRAM's `@SQ UR` as the reference the calls were made on. Say what it is.** On the 1000 Genomes CEU trio the CRAMs name `GRCh38_full_analysis_set_plus_decoy_hla.fa` and the VCF names no reference. That is the alignment reference; the skill uses it only when nothing else states one, and the `reference` input check is a warning that says so. Give `--reference-name` or `--reference-fasta` when you know the calls' reference.
- **You will want to fill `tool_version` from your own knowledge of the tools. Never.** VerifyBamID2's `.selfSM`, ngs-bits' sex TSV and mosdepth's summary carry no version; on the trio every `tool_version` came out `unknown` (0.1.0). Only a pipeline versions file or a `--versions` table fills them, and a table row counts only when its `tool` is spelled as qc.json writes it (`ngs-bits SampleGender`, not `ngs-bits`).
- **You will want to read `normalised: true` as "checked against the genome". It is not.** It says no record has more than one ALT and none would be moved or trimmed by `bcftools norm`, judged from the alleles. A REF that disagrees with the reference is not found here; `bcftools norm -c` on the reference does that.
- **You will want to run a whole genome through `clawbio run` with its default timeout. It was too short.** 0.1.0 timed out at 300 s on the 30x trio while the script needed 8 min 41 s; it also read each 15 GB CRAM whole to take its header (fixed in 0.1.1). The registration now allows 3600 s.
- **You will want to call the step 0.5 test results "another build". Do not.** nf-core/raredisease's test reference is cut from GRCh38 (chr1 is 34001 bases), so the genome build check fails. Give `--cut-reference` for such data; it turns that check into a warning and nothing else.
- **You will want to read peddy's verdicts as truth on small test data. Do not.** On the step 0.5 data (nine small regions) peddy calls the real child and father not parent and child, and the child and mother a duplicate, while the VCF estimate (IBS0/n 0.0032) and bcftools +mendelian2 (4 errors in 337 sites) agree with the PED. The skill reports peddy's verdicts as written, so that case is QC `fail`; that is peddy on too few sites, not a sample swap.
- **You will want an estimate of sex on any VCF. It is not always possible.** The step 0.5 chrX lies inside peddy's PAR coordinates, so no site counts and the sex check is `not_assessed`. peddy itself would call such a sample male (no sites gives het_ratio 0); the skill refuses below `estimate_min_sites`.
- **You will want to judge peddy's `predicted_parents` against peddy's own PED. Do not.** peddy ran with the pipeline's PED; when the user gives another (`--ped`), the verdict is judged against the given one, and the detail notes the difference. This is how a mislabelled pedigree is caught on the step 0.5 data.
- **You will want to treat an annotation warning on a clinical file as a defect. Usually it is not.** The step 0.5 run's clinical small-variant and SV files hold no record and declare no RankScore. A missing field is a fail only when a consumer contract needs it (`consumer_required_*_fields`).
- **You will want to write a contamination value from the VCF. Do not.** Without a GATK, VerifyBamID2 or similar output it is `not_assessed`, so qc.json says `incomplete` rather than `pass`. The step 0.5 results folder has no contamination table.
- **You will want to count partial genotypes (`./1`) as heterozygous for relatedness. Do not.** They are left out; this is why the mislabelled trio gives 79 errors here and 81 in bcftools.

## Safety

- **Local-first**: every file stays on the machine; nothing is uploaded.
- **Disclaimer**: every report carries the ClawBio disclaimer: *ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
- **No invented values**: tools' verdicts are copied; estimates say they are estimates; a check not made is `not_assessed`.

## Agent Boundary

The agent dispatches and explains; the skill executes. The agent picks the inputs, runs the skill and explains the failed and not-assessed checks. It never edits qc.json, never turns `not_assessed` into a pass, never overrides a threshold, and never decides from the BAM or VCF itself who is who.

## Chaining Partners

Files only; no skill imports or calls another (PLAN.md 5.1, 6.4).

| File | Contract | Comes from / goes to |
|---|---|---|
| Annotated VCFs, PED, BAM/CRAM, QC outputs (in) | none (nf-core/raredisease 4.0.0 layout) | from the sequencing provider or the user |
| Tool versions table, reference FASTA and its `.dict` (in) | none (columns `tool`, `version`; Picard `.dict`) | from the user, beside QC files made without a pipeline |
| `variant_calls.json` + `calls/` (out) | variant-calls/0.9 | to `exomiser-prioritizer` |
| `family.ped` (out) | pedigree/1.0 | to `exomiser-prioritizer` |
| `qc.json` (out) | qc/0.9 | to `exomiser-prioritizer` (it stops a case whose QC failed; PLAN.md 8) |
| `must_review.tsv` (out) | must-review/0.9 | to `monogenic-evidence-integrator` |

## Integration with Bio Orchestrator

**Trigger conditions**: a folder of annotated trio VCFs with a PED, BAM/CRAM files, or a question about sample identity, sex or relatedness in a sequenced family.

**Chaining partners**: see `## Chaining Partners`.

## Maintenance

- **Review cadence**: at each nf-core/raredisease release and each contract revision.
- **Staleness signals**: a QC tool whose name in qc.json changes (the `--versions` table is matched on it, `wic_versions.STATED_TOOLS`); a renamed results file; a new INFO field in the ranked VCFs; a first real Somalier, SMNCopyNumberCaller or MitoSAlt event output (their layouts are not read yet); contracts/index.json still naming `nfcore-raredisease-wrapper` as writer.
- **Deprecation**: archive to `skills/_deprecated/` if inputs arrive already checked by another tool with contract output.
- **Sample report** (every release; PLAN.md 11.3 gate 2 item 10): `docs/sample-report/` holds the masked `--demo` output (`demo_output/`) and its PDF, `sample-report-v<version>.pdf`. After a version bump or any change that moves a demo output, regenerate both, delete the old version's PDF and commit (`result.json` needs `git add -f`, the repository ignores it):

  ```bash
  uv run --extra wgs-input-checker python skills/wgs-input-checker/docs/sample-report/make_sample_report.py \
      --output skills/wgs-input-checker/docs/sample-report
  ```

  `tests/test_make_sample_report.py` fails until this is done.

## Citations

- nf-core/raredisease 4.0.0, the step 0.5 test run (`/data/runs/smoke-raredisease/results`, 6 December 2026): every file layout and expected field
- peddy 0.4.8 source in container `community.wave.seqera.io/library/peddy_numpy:a2456db0b53651ad`: sex_check PARs, cutoffs and genotype classes; ped_check parent and duplicate rules
- bcftools 1.19 `+mendelian2`: the Mendelian known answer; bcftools 1.19 `norm -f`: the normalisation known answer (synthetic reference, 14 December 2026)
- SAM format specification (`SAMv1.tex`, hts-specs commit b5341fbb, 2025-08-12): `@SQ` `M5` and `UR`, reference MD5 calculation
- VCF 4.3 specification (`VCFv4.3.tex`): `##reference`, the `##contig` `md5` attribute, case-insensitive bases
- GRCh38 no-alt analysis set index (`GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.fai`): primary contig lengths
- `contracts/README.md` and the schemas under `schemas/`: variant-calls/0.9, pedigree/1.0, qc/0.9, must-review/0.9
