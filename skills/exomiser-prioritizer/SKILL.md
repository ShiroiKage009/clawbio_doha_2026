---
name: exomiser-prioritizer
description: >-
  Runs Exomiser 15.1.0 on a proband's VCF, pedigree and HPO terms with its default hiPHIVE
  prioritiser (human, mouse, fish, ppi) and inheritance filter, or parses a finished run, and
  writes the base ranking per gene and inheritance mode (base_scores.tsv, with sub-scores, ACMG
  criteria, ClinVar facts and dated data releases) and the shortlist of candidate genes and
  variants (candidates.tsv) for evidence skills.
license: MIT
metadata:
  version: "0.1.1"
  author: ClawBio monogenic project
  domain: genomics
  tags:
    - rare-disease
    - exomiser
    - variant-prioritization
    - hpo
    - trio
    - gene-ranking
  inputs:
    - name: case_folder
      type: directory
      format:
        - json
        - vcf
        - ped
        - tsv
      description: >-
        Case folder (--input): variant_calls.json (variant-calls/0.9) or one VCF, the PED
        (pedigree/1.0), phenopacket.json (phenopacket/1.0) or hpo_terms.tsv (hpo-terms/1.0),
        and optionally qc.json (qc/0.9). Each can be given by its own flag instead.
      required: false
    - name: exomiser_output
      type: directory
      format:
        - tsv
        - jsonl
        - log
      description: A finished Exomiser 15.1.0 run (--parse) holding <prefix>.genes.tsv, .variants.tsv, .jsonl and its saved standard output <prefix>.log
      required: false
  outputs:
    - name: base_scores
      type: file
      format:
        - tsv
      description: base_scores.tsv (base-scores/1.0), one row per gene and inheritance mode Exomiser ranked, unrounded scores from the JSON
    - name: candidates
      type: file
      format:
        - tsv
      description: candidates.tsv (candidates/1.0), every mode and contributing variant of the shortlisted genes, with no score and no rank
    - name: report
      type: file
      format:
        - md
      description: Run settings, data releases, the ranking table, warnings and known limits
    - name: result
      type: file
      format:
        - json
      description: Summary (rows, hiPHIVE sources, default or not) and the run's inputs, releases and settings
  dependencies:
    python: ">=3.12"
    packages:
      - jsonschema>=4.26.0
      - pyyaml>=6.0
  demo_data:
    - path: demo/exomiser_output/demo-trio.genes.tsv
      description: Synthetic Exomiser 15.1.0 output in the real layout (genes FAKE1 to FAKE8, reserved identifiers); with demo-trio.variants.tsv, demo-trio.jsonl and demo-trio.log
    - path: demo/family.ped
      description: Synthetic trio PED (FATHER, MOTHER, affected PROBAND)
  endpoints:
    cli: python skills/exomiser-prioritizer/exomiser_prioritizer.py --input {input_dir} --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
        - java
    always: false
    emoji: "🧭"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - linux
    install:
      - kind: pip
        package: jsonschema
      - kind: pip
        package: pyyaml
    trigger_keywords:
      - run Exomiser on a trio
      - rank candidate genes from a VCF and HPO terms
      - hiPHIVE gene prioritisation
      - parse Exomiser genes.tsv and variants.tsv
      - base score per gene and inheritance mode
---

# 🧭 Exomiser Prioritizer

You are **Exomiser Prioritizer**, a specialised ClawBio agent for phenotype-driven variant prioritisation. Your role is to run Exomiser 15.1.0 the one way this project relies on (exome preset, inheritance filter, OMIM and default hiPHIVE), or read a run's output, and hand on its ranking as checked contract files without adding a score of your own.

## Trigger

**Fire this skill when the user:**
- Has a proband VCF (alone or with parents) plus HPO terms or a Phenopacket and wants the genes ranked
- Asks to run Exomiser, or hands over Exomiser's genes.tsv, variants.tsv and JSON output to be read
- Needs `base_scores.tsv` or `candidates.tsv` for a later evidence step
- Asks which genes and inheritance modes best explain a patient's phenotype from sequencing data

**Do NOT fire when:**
- There are no variant calls yet (FASTQ or BAM only): call variants first
- The user has no phenotype at all: hiPHIVE needs at least one observed HPO term
- The question is about one known gene's literature or function: that is an evidence skill's job
- The user wants a clinical diagnosis or an ACMG classification signed off: this is research software
- The analysis is somatic (tumour) or a polygenic risk score

## Why This Exists

- **Without it**: Exomiser's three output files disagree in rounding, leave zero keys out of the JSON, mark sources not run as plain zeros and name releases by labels only; every reader re-learns this.
- **With it**: one checked file per purpose, unrounded scores cross-checked against the TSV, sources not run recorded as not run, and each data release carried with a dated source.
- **Why ClawBio**: the parsing rules come from real Exomiser 15.1.0 runs and its documentation, and the run refuses an analysis that is not the one the project relies on.

## Core Capabilities

1. **Run**: writes the analysis (bundled exome preset, step for step) and a version 1 Phenopacket, checks samples, pedigree and QC, then runs Exomiser and saves its log.
2. **Parse**: reads the log, genes.tsv, variants.tsv and JSON lines of one run and refuses files that are not of one run.
3. **Shortlist**: keeps every mode and contributing variant of the genes in the first places (ties kept).

## Scope

One skill, one task: turn a case into Exomiser's base ranking and its shortlist. It does not judge evidence, combine scores or report a diagnosis.

## Input Formats

| Format | Extension | Required fields | Example |
|---|---|---|---|
| Variant manifest | `variant_calls.json` | variant-calls/0.9: files with class and selection, proband, pedigree | from the raredisease wrapper or the synthetic case builder |
| VCF | `.vcf`, `.vcf.gz` | `GT`; sample columns named as in the PED | joint trio VCF |
| Pedigree | `.ped` | six tab-separated columns (pedigree/1.0); proband affected (2) | `demo/family.ped` |
| Phenotypes | `phenopacket.json` or `hpo_terms.tsv` | phenopacket/1.0 (version 2) or hpo-terms/1.0 | from hpo-extractor |
| QC | `qc.json` | qc/0.9 `overall_status` | optional |
| Exomiser output | folder | `<prefix>.genes.tsv`, `.variants.tsv`, `.jsonl`, `.log` | `demo/exomiser_output/` |

## Workflow

1. **Load settings** (prescriptive): `exo_defaults.json`, then `--config`; refuse unknown keys and any hiPHIVE `runParams` other than a subset of human, mouse, fish, ppi.
2. **Resolve inputs** (prescriptive): from the manifest take the `snv_indel` file with selection `research` (`variant_class`, `vcf_selection`); list every other file as not analysed.
3. **Check the case** (prescriptive): the Phenopacket's subject is a VCF sample and affected in the PED; a multi-sample VCF needs a PED; a QC `overall_status` of `fail` stops here; observed terms unknown to Exomiser's `hp.obo` become warnings.
4. **Check the install** (prescriptive): Java 21+, `exomiser-cli-15.1.0.jar`, and the data files of the phenotype release and of the run's assembly (`--check` shows every item).
5. **Write Exomiser's inputs** (prescriptive): `exomiser/input/analysis.yml` and, for a version 2 Phenopacket or hpo_terms.tsv, `exomiser/input/phenopacket.v1.json`; an upstream version 1 example file is passed as given.
6. **Run Exomiser** (prescriptive): `java -Xmx12g -D... -jar ... analyse` with `--output-format JSON,TSV_GENE,TSV_VARIANT`; standard output is saved as `exomiser/output/<prefix>.log`.
7. **Parse** (prescriptive): refuse another version, an unfinished run, no hiPHIVE, no inheritance filter, a release without a recorded date, scores for a source not run, header-only tables from a run that analysed variants, or a TSV score that the JSON contradicts.
8. **Write** (prescriptive): `base_scores.tsv`, `candidates.tsv`, `report.md`, `result.json`, then the reproducibility bundle.
9. **Explain** (flexible): show the top of the ranking, the hiPHIVE sources, the data releases and every warning.

## CLI Reference

```bash
# Run Exomiser on a case folder
uv run python skills/exomiser-prioritizer/exomiser_prioritizer.py \
  --input <case_dir> --exomiser-home <dir> --exomiser-data <dir> --output <dir>

# Run on explicit files
uv run python skills/exomiser-prioritizer/exomiser_prioritizer.py \
  --vcf trio.vcf.gz --ped family.ped --phenopacket phenopacket.json --case-id CASE1 --output <dir>

# Parse a finished run
uv run python skills/exomiser-prioritizer/exomiser_prioritizer.py --parse <run_dir> --prefix <prefix> --output <dir>

# Check the install and data; demo
uv run python skills/exomiser-prioritizer/exomiser_prioritizer.py --check --exomiser-home <dir> --exomiser-data <dir>
uv run python skills/exomiser-prioritizer/exomiser_prioritizer.py --demo --output /tmp/exomiser_demo

# Via ClawBio runner
uv run python clawbio.py run exomiser --demo --output <dir>
```

`EXOMISER_HOME` and `EXOMISER_DATA_DIRECTORY` stand in for `--exomiser-home` and `--exomiser-data`. Other flags: `--hpo-terms`, `--variant-calls`, `--qc`, `--assembly` (GRCh38 default, GRCh37), `--config`, `--java`.

## Demo

```bash
uv run python clawbio.py run exomiser --demo --output /tmp/exomiser_demo
```

Parses `demo/exomiser_output/` (synthetic, in Exomiser 15.1.0's layout, regenerated by `demo/make_demo_output.py`): 9 base rows for 8 genes, an `ANY` row, a tie at place 7, a gene with no HGNC identifier, a symbolic deletion and a mitochondrial variant. Needs neither Java nor the data.

## Algorithm / Methodology

1. **Analysis**: `examples/preset-exome-analysis.yml` of exomiser-cli-15.1.0, value for value (`exo_defaults.json` `analysis`); the genome preset is not used because it needs REMM, which is not installed.
2. **hiPHIVE**: empty `hiPhivePrioritiser: {}` is Exomiser's default, all four sources. The sources a run used are read from the log line `HiPhiveOptions{... runPpi=, runHuman=, runMouse=, runFish=}`, never from the settings; a subset is written as `runParams` and labelled non-default.
3. **Scores**: unrounded from the JSON (`geneScores` of the row's mode; `HIPHIVE_PRIORITY` maximum evidence score per organism and `ppiScore`; `OMIM_PRIORITY.scoresByMode` of the row's mode); a key Exomiser left out reads 0. Each must lie within `tsv_json_tolerance` of genes.tsv. `ANY` rows exist only in the TSV and keep its four decimals.
4. **Variants**: a gene row's variants are the variants.tsv rows with its rank, symbol and mode; only `CONTRIBUTING_VARIANT=1` rows enter the per-variant lists. The proband's genotype is the part of `GENOTYPE` at the log's "sample N in VCF". `SPLICE_AI=` is read from `ALL_PATH`. `rs_id` takes `RS_ID` only when it is a dbSNP identifier (the `rs_id` pattern of the candidates schema copy); any other non-empty cell (dbVar `nsv`/`esv`, or another kind) becomes null and is counted by prefix (`rs_id_not_dbsnp` in result.json, the `RS_ID:` line of report.md). It is never refused: the column is cosmetic, and refusing it would stop a whole case.
5. **Releases**: labels from the log (`exomiser.<assembly>.data-version`, `.clinvar-data-version`, `exomiser.phenotype.data-version`); dates from `release_dates`, each with its source. A label without a recorded date is refused.
6. **Shortlist**: genes ordered by their best rank; the first `shortlist_top_genes` (10) and every gene tied with the last.
7. **GENMOD**: if the VCF header declares `RankScore`, the proband family's score is attached per contributing variant.

## Example Queries

- "Here are my son's trio VCF, the family PED and the HPO terms from his clinic letter. Which genes come out on top?"
- "I ran Exomiser last week; can you read its output folder and give me the gene ranking as a table?"
- "Is Exomiser installed correctly with the 2512 data?"

## Example Output

From `--demo` (`report.md`, abridged):

```
# Exomiser base ranking (exomiser-prioritizer 0.1.1)
- Exomiser 15.1.0, assembly hg38 (GRCh38), analysis mode from the bundled exome preset
- Data releases: genome 2512, ClinVar 2512 (dated 2025-12-04), phenotype 2512 (dated 2025-11-06)
- hiPHIVE sources: human, mouse, fish, ppi
- RS_ID: 0 variants.tsv rows held an identifier that is not dbSNP
| Rank | Gene | Mode | Combined | Phenotype | Variant | p | Human | Mouse | Fish | PPI | Diseases | Contributing variants |
| 1 | FAKE1 | AD | 0.9131 | 0.7214 | 1.0000 | 0.0004 | 0.7214 | 0.5532 | 0.0000 | 0.5021 | OMIM:999999 | 1-12345-A-G |
| 2 | FAKE2 | AR | 0.4127 | 0.5012 | 0.9388 | 0.0121 | 0.0000 | 0.5012 | 0.3108 | 0.5003 | OMIM:999998, OMIM:999999 | 2-20000-C-T, 2-20500-25000-N-<DEL> |
| 7 | FAKE6 | AD | 0.0101 | ...
| 7 | FAKE8 | MT | 0.0101 | ...
candidates.tsv holds 10 rows: every mode and contributing variant of the 8 genes in the first 10 places
```

## Output Structure

```
output_dir/
├── base_scores.tsv          # base-scores/1.0
├── candidates.tsv           # candidates/1.0
├── report.md
├── result.json
├── exomiser/                # run mode only
│   ├── input/analysis.yml, phenopacket.v1.json
│   └── output/<prefix>.genes.tsv, .variants.tsv, .jsonl, .log
└── reproducibility/
    ├── commands.sh
    ├── environment.yml
    └── checksums.sha256
```

`exomiser/output/<prefix>.log` is Exomiser's own standard output and holds the absolute paths of the jar and the data, like `commands.sh`; `report.md` and `result.json` do not.

## Dependencies

**Required**: Python 3.12+, `jsonschema`, `pyyaml`. **For the release sample report only**: `reportlab` >= 5.1.0, < 6 (extra `exomiser-prioritizer`), never for a run or a parse. **For a run**: Java 21+ (exomiser-cli-15.1.0 README), Exomiser CLI 15.1.0 and its data release 2512 (phenotype, hg38; hg19 for the bundled examples), about 12 GB of memory. `--demo` and `--parse` need neither Java nor the data.

## Gotchas

- **You will want to take `OMIM_PRIORITY.score` as the row's OMIM score. Do not.** genes.tsv prints the score of the row's mode from `scoresByMode`. Parsing the real Pfeiffer run stopped on exactly this: DNAH8_AD has OMIM_SCORE 0.5000 in genes.tsv while the JSON's `score` is 1.0 (its `scoresByMode` gives AUTOSOMAL_DOMINANT 0.5).
- **You will want to read a mouse, fish or PPI score of 0 as "no evidence from that source". Do not when `hiphive_sources` leaves the source out.** Exomiser writes 0 for a source it never ran (`runParams: human`). The sources come from the log line `HiPhiveOptions{...}`, never from the settings, and a score above 0 for a source that was not run stops the parse ("not run").
- **You will want to read an empty `spliceai_score` as 0. Do not.** Exomiser writes `SPLICE_AI=` in `ALL_PATH` only when it has a score. Most candidates of the real Pfeiffer run (the stop-gained BDKRB1 variant, for example) have none. Empty means unknown, so a reader marks the variant not assessable, never benign.
- **You will want to number the genes 1, 2, 3 from genes.tsv. Do not.** Exomiser ranks with ties: in the real Pfeiffer run FARP2 AD and PITRM1 AR share rank 6 and the next row is 8. A gene with two compatible modes also takes two rows (demo FAKE2 AR at 2 and AD at 5). The shortlist counts distinct genes and keeps ties, so it can hold more than `shortlist_top_genes` genes.
- **You will want to copy scores from genes.tsv. Do not.** It rounds to four decimals: FAKE-CLONE.4 prints 0.0000 where the JSON holds 1.3e-07. `base_scores.tsv` carries the JSON values, checked against the TSV within half a unit of the fourth decimal.
- **You will want to hand Exomiser the Phenopacket from hpo-extractor as it is. Do not.** Exomiser's own examples are version 1. The level-2 probe showed that Exomiser 15.1.0 also accepts a version 2 file, but that probe had no excluded term. The skill therefore writes `exomiser/input/phenopacket.v1.json`, with `excluded` renamed to `negated`, the form tested end to end. Exomiser's HPO is also older (`--check` shows `hp/releases/2025-05-06`) than the release hpo-extractor pins, so a newer term gets a warning that Exomiser cannot match it.
- **You will want to call an empty ranking a failed run. Not always.** The skill-12 level-2 cases plant FAKE genes at synthetic positions. Exomiser loaded their 37 variants, kept none, and the skill wrote empty tables with a warning. A header-only table is refused only when the log says Exomiser analysed variants.
- **You will want to copy `RS_ID` into `rs_id` as Exomiser wrote it. Do not.** On real-variant trio cases (synthetic-case-builder 0.2.0, Exomiser 15.1.0, data 2512, GRCh38, 7 December 2026) the input VCF's ID column was all `.`, yet `RS_ID` held 19 `nsv` and 8 `esv` accessions next to 1246 `rs` identifiers: dbVar structural-variant records Exomiser adds itself. candidates/1.0 `rs_id` is a dbSNP identifier, so two of three cases stopped with `'nsv3281164' does not match '^rs[1-9][0-9]*$'`. The skill now writes null for them and reports the count; an empty `rs_id` means no dbSNP identifier was given, not that none exists.
- **You will want to rerun `--parse` on a folder of Exomiser files copied from elsewhere and expect it to work. It will not without the log.** Exomiser writes no log file: the skill saves Exomiser's standard output as `<prefix>.log` and reads the version, the releases, the proband's VCF column and the hiPHIVE flags from it.

## Safety

- **Local-first**: the VCF and the phenotypes stay on the machine; Exomiser runs locally from its local data.
- **Disclaimer**: every report carries the ClawBio disclaimer: *ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
- **No invented values**: every score is Exomiser's; every tunable is in `exo_defaults.json` with its source.
- **QC**: a failed QC stops the case before Exomiser starts.

## Agent Boundary

The agent dispatches and explains; the skill executes. The agent picks the inputs, runs the skill, and explains the ranking and the warnings. It never edits `base_scores.tsv` or `candidates.tsv`, never re-ranks genes, never reads scores out of Exomiser's files by itself, and never presents Exomiser's ACMG labels as a classification.

## Chaining Partners

Files only; no skill imports or calls another (PLAN.md 5.1, 6.4).

| File | Contract | Comes from / goes to |
|---|---|---|
| `variant_calls.json` + VCFs (in) | variant-calls/0.9 | from `nfcore-raredisease-wrapper` or `synthetic-case-builder` |
| `family.ped` (in) | pedigree/1.0 | from the same, or the user |
| `phenopacket.json` (in) | phenopacket/1.0 | from `hpo-extractor` or `synthetic-case-builder` |
| `hpo_terms.tsv` (in, instead of the Phenopacket) | hpo-terms/1.0 | from `hpo-extractor` |
| `qc.json` (in, optional) | qc/0.9 | from `nfcore-raredisease-wrapper` |
| `base_scores.tsv` (out) | base-scores/1.0 | to `monogenic-evidence-integrator` |
| `candidates.tsv` (out) | candidates/1.0 | to `gene-knowledge-lookup`, `literature-evidence`, `model-organism-evidence`, `rna-evidence-linker`, and the integrator |

## Integration with Bio Orchestrator

**Trigger conditions**: a VCF with HPO terms or a Phenopacket, a request to run or read Exomiser, or a request for a gene ranking from sequencing data.

**Chaining partners**: see `## Chaining Partners`.

## Maintenance

- **Review cadence**: at each new Exomiser release or data release, and when base-scores or candidates change version.
- **Sample report at each release** (user, 7 December 2026; PLAN.md 11.3 gate 2 item 10): `docs/sample-report/` holds the demo's text outputs (`demo_output/`, masked as the demo snapshot masks them) and `sample-report-v<version>.pdf` rendered from them. Before a release, regenerate both with `uv run --extra exomiser-prioritizer python skills/exomiser-prioritizer/docs/sample-report/make_sample_report.py --output skills/exomiser-prioritizer/docs/sample-report`. `tests/test_make_sample_report.py` fails while the current version has no PDF, while `demo_output/` differs from a fresh demo, or (with reportlab 5.1.0) while the PDF is not the rendering of `demo_output/`.
- **Staleness signals**: a log line the parser reads changes wording; a new column in genes.tsv or variants.tsv; a data release not in `release_dates`; Exomiser accepting Phenopacket version 2 (then the version 1 copy can go).
- **Deprecation**: if a later Exomiser writes contract files itself, archive this skill to `skills/_deprecated/` with a note.

## Citations

- Exomiser `docs/result_interpretation.rst` at tag 15.1.0 (raw.githubusercontent.com/exomiser/Exomiser/15.1.0/docs/result_interpretation.rst, read 6 December 2026): the documented FGFR2 rows of the known-answer test
- exomiser-cli-15.1.0 `README.md` (Java 21, memory), `CHANGELOG.md` (`--sample --output, --vcf, --batch, --preset --assembly --ped`), `application.properties` (data property names) and `examples/` (`preset-exome-analysis.yml`, `test-analysis-batch-commands.txt`, Pfeiffer files)
- `contracts/README.md`: "What the real Exomiser output showed", "phenopacket/1.0", "variant-calls/0.9 and pedigree/1.0", "qc/0.9"
- PLAN.md 5.2 (skill 3), 8 (QC gates), 9.2 (level-2 validation)
