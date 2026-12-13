---
name: rna-expression-outliers
description: >-
  Calls aberrant gene expression in a proband's RNA-seq against a cohort with OUTRIDER 1.26.3 at
  DROP's default settings, from a raw gene count matrix and its sample metadata, and writes every
  tested gene of the proband, called or not, as expression rows of outliers.tsv; splicing and
  mono-allelic expression are reported not assessable.
license: MIT
metadata:
  version: "0.1.0"
  author: ClawBio monogenic project
  domain: transcriptomics
  tags:
    - rare-disease
    - rna-seq
    - outrider
    - expression-outliers
    - drop
    - count-matrix
  inputs:
    - name: count_matrix
      type: file
      format:
        - tsv
        - csv
        - gct
      description: >-
        Gene count matrix (--input): genes as rows, samples as columns, raw integer read counts;
        tab or comma separated, or the GTEx GCT 1.2 layout (Name, Description); gzip allowed.
        Gene identifiers are Ensembl (with or without version) or symbols, one type per matrix.
      required: true
    - name: sample_metadata
      type: file
      format:
        - tsv
        - csv
      description: One row per sample with a sample_id column holding exactly the matrix's sample columns; other columns (sex, batch, annotation, strandedness) are recorded
      required: true
    - name: genes_to_report
      type: file
      format:
        - tsv
        - txt
      description: Optional (--genes) candidates.tsv or one gene per line; only those genes get rows, and the ones with no row are listed with the reason
      required: false
    - name: gtf
      type: file
      format:
        - gtf
      description: Optional (--gtf) GTF of the annotation the counts were made with; turns on DROP's FPKM filter
      required: false
  outputs:
    - name: outliers
      type: file
      format:
        - tsv
      description: outliers.tsv (outliers/0.9), expression rows of the proband and named relatives, every tested gene with the call, cut-offs, raw and normalised counts
    - name: report
      type: file
      format:
        - md
      description: Cohort size and gate, filter, encoding dimension, called genes, what is not assessable and why
    - name: result
      type: file
      format:
        - json
      description: Status, cohort gate, gene identifier type, fit facts, genes not tested, contract fields this input cannot fill
  dependencies:
    python: ">=3.12"
    packages:
      - jsonschema>=4.26.0
  demo_data:
    - path: demo/counts.tsv
      description: Synthetic count matrix, 12 samples (SYN01 to SYN12) x 120 genes (FAKE001 to FAKE120); FAKE007 planted low in SYN01
    - path: demo/metadata.tsv
      description: Synthetic sample metadata (sample_id, sex, batch)
    - path: demo/outrider_results_all.tsv
      description: Synthetic results table in OUTRIDER's results(all = TRUE) layout, made by demo/make_demo.py (not OUTRIDER output)
  endpoints:
    cli: python skills/rna-expression-outliers/rna_expression_outliers.py --input {count_matrix} --metadata {sample_metadata} --proband {sample_id} --genome-build GRCh38 --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
        - docker
    always: false
    emoji: "📉"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - linux
    install:
      - kind: pip
        package: jsonschema
    trigger_keywords:
      - expression outliers from a count matrix
      - OUTRIDER on RNA-seq gene counts
      - aberrant expression in a rare disease proband
      - which genes are under-expressed in the patient's blood RNA
      - outliers.tsv from a DESeq2-style count matrix
---

# 📉 RNA Expression Outliers

You are **RNA Expression Outliers**, a specialised ClawBio agent for aberrant gene expression in rare disease. Your role is to fit OUTRIDER on a gene count matrix exactly as DROP would, and hand on every tested gene of the proband, called or not, as checked contract rows.

## Trigger

**Fire this skill when the user:**
- Has a combined gene count matrix (DESeq2-style, featureCounts, GTEx GCT) plus a sample table and wants the proband's expression outliers
- Asks to run OUTRIDER, or for "aberrant expression", "expression outliers", "under-expressed genes" in one sample against a cohort
- Needs `outliers.tsv` for `rna-evidence-linker`
- Asks whether a candidate gene's RNA level is abnormal in the patient's blood

**Do NOT fire when:**
- The input is FASTQ or BAM: this skill takes counts only; splicing and allele-specific tests need alignments
- The user wants differential expression between two groups (DESeq2, edgeR): that is a group test, not a one-sample outlier
- The matrix holds TPM, FPKM or expected counts: OUTRIDER needs raw integer counts
- The user wants a splicing or mono-allelic expression call: not assessable from counts
- Single-cell data: use a single-cell skill

## Why This Exists

- **Without it**: users run OUTRIDER with unrecorded settings, call on 6 samples, report only called genes (so "not tested" and "tested, normal" look the same), or read a missing splicing result as "no splicing defect".
- **With it**: one command fits OUTRIDER with DROP's defaults in the pinned container, refuses cohorts below DROP's minimum, and writes the full tested set with the cut-offs on every row.
- **Why ClawBio**: every number comes from OUTRIDER's own functions; each setting names its source in `reo_defaults.json`.

## Core Capabilities

1. **Input checks**: whole non-negative counts, unique genes and samples, same sample set in matrix and metadata, one gene identifier type (recorded), metadata columns summarised.
2. **Cohort gate**: below 10 samples nothing is fitted and every kind is not assessable; 10 to 49 runs with a warning.
3. **OUTRIDER fit as DROP runs it**: filter, size factors, OHT encoding dimension, autoencoder, p-values (BY per sample), z-scores, results(all = TRUE).
4. **Contract rows**: every tested gene of the proband (and named relatives), called or not, under `outliers/0.9`.

## Scope

**One skill, one task.** This skill calls expression outliers from a count matrix and nothing else. It does not align, count, test splicing or allele-specific expression, or link outliers to variants (that is `rna-evidence-linker`).

## Input Formats

| Format | Extension | Required Fields | Example |
|--------|-----------|-----------------|---------|
| Count matrix | `.tsv`, `.csv`, `.gct`, `.txt`, `.gz` | first column gene identifier, one column per sample; GCT 1.2 (Name, Description) and featureCounts (Geneid, Chr, Start, End, Strand, Length) are recognised | `demo/counts.tsv` |
| Sample metadata | `.tsv`, `.csv` | `sample_id` | `demo/metadata.tsv` |
| Genes to report | `.tsv`, `.txt` | `gene_id`, `ensembl_gene_id` or `gene_symbol`; or one per line | `demo/genes.txt` |
| Annotation | `.gtf` | gene_id matching the matrix rows exactly | GENCODE GTF of the counts |

## Workflow

1. **Validate** (prescriptive): run `--check` first. It reads the matrix and metadata, refuses fractional, negative or missing counts, duplicate genes or samples, mixed identifier types and sample sets that differ, and prints the cohort gate and whether the engine is ready.
2. **Gate** (prescriptive): fewer than `min_cohort` (10) samples gives status `not_assessable`, a header-only `outliers.tsv` and no fit. Never lower the minimum to get a call.
3. **Fit** (prescriptive): the skill sorts genes and samples, writes the matrix, and runs `r/reo_fit_outrider.R` then `r/reo_export_outrider.R` in the OUTRIDER 1.26.3 image (`--engine docker`, default) or a local Rscript.
4. **Rows** (prescriptive): each proband and relative row is called with `padj <= padj_cutoff` (and `|zScore| >= z_score_cutoff` when that is above 0), never from OUTRIDER's `aberrant` column.
5. **Report** (flexible): explain the called genes, the cohort size, the filter that ran and the kinds not assessable. Do not describe uncalled genes as "normal expression proven"; they were tested and not called at this cut-off.

## CLI Reference

```bash
# Check inputs, cohort size and engine
python skills/rna-expression-outliers/rna_expression_outliers.py --input counts.tsv.gz --metadata samples.tsv \
  --proband P01 --genome-build GRCh38 --check

# Fit and write outliers.tsv (Docker image of nf-core/drop 1.0.0)
python skills/rna-expression-outliers/rna_expression_outliers.py --input counts.tsv.gz --metadata samples.tsv \
  --proband P01 --relatives M01,F01 --case-id CASE1 --genome-build GRCh38 \
  --gtf gencode.genes.gtf --genes candidates.tsv --output out/

# Demo (synthetic, no container)
python skills/rna-expression-outliers/rna_expression_outliers.py --demo --output /tmp/reo_demo

# Via ClawBio runner
python clawbio.py run rna-outliers --demo
```

## Demo

```bash
python clawbio.py run rna-outliers --demo
```

Expected output: 12 synthetic samples pass the gate with a warning (fewer than 50); the bundled synthetic results table is read in place of a fit; 4 rows are written for SYN01 and SYN02 (genes FAKE007 and FAKE012); FAKE007 is called in SYN01; FAKE999 (absent) and FAKE120 (filtered) are listed as not tested; splicing and allelic are not assessable. All names are synthetic.

## Algorithm / Methodology

1. **Filter**: with `--gtf`, OUTRIDER `filterExpression` keeps genes whose FPKM at the 95th percentile is above `fpkm_cutoff` (DROP `filterCounts.R`); gene lengths come from the GTF's reduced exons. Without a GTF, `filterExpression(minCounts = TRUE)` drops genes with no read, or fewer than one read per 100 samples.
2. **Size factors**: `estimateSizeFactors`.
3. **Encoding dimension**: `estimateBestQ(useOHT = TRUE)` and `getBestQ` (DROP default: no grid search).
4. **Confounders**: `controlForConfounders(q, implementation = "autoencoder")`; `fit` only for pca or peer.
5. **Tests**: `computePvalues` (OUTRIDER defaults: `alternative = "two.sided"`, Benjamini-Yekutieli per sample, `method = "BY"`), `computeZscores`.
6. **Results**: `results(all = TRUE, round = 2)`, `foldChange = round(2^l2fc, 2)` (DROP `results.R`).
7. **Call**: `padj <= 0.05`; z cut-off 0 excludes nothing and is recorded as no effect cut-off.

**Key thresholds / parameters** (all in `reo_defaults.json` with sources):
- padj cut-off 0.05; z-score cut-off 0; FPKM cut-off 1 (nf-core/drop 1.0.0 `nextflow.config`)
- percentile 0.95 (OUTRIDER 1.26.3 `filterExpression` default)
- minimum cohort 10 (DROP documentation, prepare.html, read 2026-12-06); recommended 50 (nf-core/drop 1.0.0 schema)
- seed 42 (DROP's value when `random_seed` is on; always on here, a project prior)

## Example Queries

- "Here is our blood RNA count table and sample sheet; is any gene switched off in patient P07?"
- "Run OUTRIDER on this featureCounts matrix with sample P01 as the proband."
- "Do the candidate genes from Exomiser show abnormal RNA levels in the proband?"

## Example Output

```markdown
# RNA expression outliers (OUTRIDER)

- Mode: demo (bundled synthetic matrix and a synthetic results table; no OUTRIDER fit)
- Count matrix: counts.tsv (120 genes, 12 samples, gene identifiers: symbol)
- Proband: SYN01; relatives: SYN02

## Cohort
- 12 samples in the cohort; DROP's minimum is 10 and its recommendation 50.
- Warning: 12 samples, fewer than 50: DROP recommends at least 50, and power to call outliers is lower in a smaller cohort.

## Proband
- 2 gene rows written for SYN01 (genes of --genes only); 1 called.

| Gene | Ensembl | zScore | padj | raw | normalised |
|---|---|---|---|---|---|
| FAKE007 |  | -4.79 | 0.00108 | 16 | 15.1 |

## Not assessable from this input
- **splicing**: not assessable: a gene count matrix holds no split-read or junction counts; ...
- **allelic**: not assessable: a gene count matrix holds no allele-specific counts; ...
```

## Output Structure

```
output_directory/
├── outliers.tsv            # outliers/0.9, expression rows of the proband and relatives
├── report.md               # Primary markdown report
├── result.json             # Machine-readable results
├── logs/
│   └── outrider_fit.log    # R output of the fit and export (optional: not in demo or not-assessable runs)
└── reproducibility/
    ├── commands.sh         # Exact command to reproduce
    ├── environment.yml     # pip and conda dependencies
    └── checksums.sha256    # Output checksums, relative to output_directory
```

## Dependencies

**Required**:
- `jsonschema` >= 4.26.0; validates outliers.tsv against its contract
- Docker with the nf-core/drop 1.0.0 OUTRIDER image (named in `reo_defaults.json`), or `--engine rscript` with R and OUTRIDER 1.26.3, data.table and txdbmaker installed

**Optional**:
- `reportlab` >= 5.1.0, < 6 (extra `rna-expression-outliers`); only for the release sample report in `docs/sample-report/`, never for a run

**Licence**: OUTRIDER is CC BY-NC 4.0, for academic and non-commercial use only (LICENSE file in the container, read 2026-12-06). nf-core/drop is MIT.

## Gotchas

- **You will want to round TPM or expected counts to integers so the matrix passes.** Do not. OUTRIDER models raw read counts with a negative binomial; rounded expected counts or TPM give wrong dispersions and false calls. The parser refuses fractional values on purpose ("not a whole count"); ask for the raw counts.
- **You will want to lower `min_cohort` to get a result from a cohort of 6 or 8.** Do not. Below DROP's documented minimum of 10 the skill writes status `not_assessable` and a header-only `outliers.tsv`, which downstream reads as "not tested". A call from 8 samples would be read as evidence.
- **You will want to read "splicing: not assessable" as "no splicing outlier".** Do not. A count matrix has no junction counts. `rna-evidence-linker` must treat absent rows as not tested; no evidence against a splice variant can come from this skill.
- **You will want to skip `--gtf` because the run works without it.** Without gene lengths DROP's FPKM filter cannot run, so the minimum-count filter keeps many weakly expressed genes, the BY correction spans more tests, and calls change. In GTEx v10 whole blood (120 samples) the FPKM filter with GENCODE v39 kept 13374 of 59033 genes; the minimum-count filter keeps 47465, and the fit then takes several times as long. Give the GTF of the same annotation; genes absent from it get a length of 1 bp in OUTRIDER and always pass the filter (the skill counts and reports them).
- **You will want to treat `--genes` as a smaller test.** It only restricts which rows are written; padj is still corrected over every gene that passed the filter (DROP's genes_to_test FDR subsets are not used). A candidate's padj therefore depends on the whole matrix.
- **GENCODE matrices carry `_PAR_Y` copies.** `ENSG...5` and `ENSG...5_PAR_Y` become one gene_id once the version is cut; the skill keeps the first in sorted order and counts the other under `skipped`. GTEx v10 whole blood has 45 such rows; in the level-2 run they had no reads and the filter removed them, so the collision rule is so far shown on synthetic rows only.
- **You will want to rank or call by the z-score column.** Do not. The call is on padj, from OUTRIDER's negative-binomial test. In the GTEx level-2 run a planted low outlier with few reads (171 to 29) had z = -4.32 but padj 1, rank 8410. Report the z-score as the effect, never as the evidence.
- **You will want to write rows for the whole cohort to see everything.** Rows are written for the proband and `--relatives` only, and every one is validated against the contract: 147114 rows (11 samples x 13374 genes) took 4 minutes to validate. Pass `--genes` for a case; keep relatives to the family.
- **You will want to take the demo's FAKE007 call as what OUTRIDER does on 12 samples.** It is not. The demo reads a synthetic table. A real fit of the same 12-sample matrix (integration test, 2026-12-06) gave the planted 10-fold drop z = -2.46 and nominal p = 0.019 but padj 1 (fitted theta 2.87), so it was not called. Treat any cohort under 50 as low power, and "not called" there as weak information.
- **featureCounts tables name samples by their alignment file.** The skill reads the featureCounts layout (it drops Chr, Start, End, Strand and Length), but a column such as `/data/bam/S1.bam` is refused as a sample identifier. Rename the columns to the metadata's sample_id values first; do not edit the metadata to hold paths.
- **You will want to add sex, batch or age from the metadata as covariates.** DROP's autoencoder learns confounders from the counts; the skill records metadata columns but does not use them. A metadata column such as annotation or strandedness with two values raises a warning: OUTRIDER needs every sample counted the same way.

## Safety

- **Local-first**: the matrix stays on the machine; the container runs with no network need and only the work folder mounted
- **Disclaimer**: every report includes the ClawBio medical disclaimer
- **Audit trail**: `reproducibility/commands.sh` replays the run; `logs/outrider_fit.log` holds the R output
- **No hallucinated science**: every cut-off traces to nf-core/drop 1.0.0, OUTRIDER 1.26.3 or DROP's documentation (see `reo_defaults.json`)

## Agent Boundary

The agent (LLM) dispatches and explains. The skill (Python and R) executes. The agent must NOT override cut-offs, re-call rows from OUTRIDER's `aberrant` column, compute outliers by hand when the fit fails, or describe a not-assessable kind as negative.

## Chaining Partners

- `exomiser-prioritizer` writes `candidates.tsv`; pass it as `--genes` to restrict the rows to the candidate genes (read by column name only; no code is shared).
- `rna-evidence-linker` reads `outliers.tsv` (outliers/0.9): the expression rows with `is_outlier`, cut-offs, raw and normalised counts. Absent splicing and allelic rows mean "not tested".
- No import from and no call to another skill at run time.

## Integration with Bio Orchestrator

**Trigger conditions**: the orchestrator routes here when:
- a count matrix (`*counts*.tsv`, `*.gct`, featureCounts table) arrives with a sample table and a named proband
- the request mentions OUTRIDER, aberrant expression or expression outliers

**Chaining partners**: see `## Chaining Partners`.

## Maintenance

- **Review cadence**: at each nf-core/drop or OUTRIDER release, and when `outliers` leaves 0.9
- **Sample report at each release** (user, 7 December 2026; PLAN.md 11.3 gate 2, item 10): `docs/sample-report/` holds the masked output of `--demo` (`demo-output/`: outliers.tsv, report.md, result.json) and `sample-report-v<version>.pdf`, rendered from those files alone. Before a release, regenerate both with `uv run --extra rna-expression-outliers python skills/rna-expression-outliers/docs/sample-report/make_sample_report.py --output skills/rna-expression-outliers/docs/sample-report`. `tests/test_make_sample_report.py` fails while the current version has no PDF, while `demo-output/` differs from a fresh demo, or (with reportlab 5.1.0) while the PDF is not the rendering of `demo-output/`.
- **Staleness signals**: a new nf-core/drop release changes the image or a default; OUTRIDER changes `results()` columns; DROP's documented minimum changes
- **Deprecation**: archive to `skills/_deprecated/` if the project returns to BAM input through DROP

## Citations

- [OUTRIDER (Bioconductor)](https://bioconductor.org/packages/OUTRIDER/); the method and the R package run here
- [DROP documentation](https://gagneurlab-drop.readthedocs.io/en/latest/prepare.html); cohort minimum and the external-count rule
- [nf-core/drop 1.0.0](https://nf-co.re/drop/1.0.0); default cut-offs and the container image
