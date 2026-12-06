---
name: rna-evidence-linker
description: >-
  Links a proband's blood RNA outlier calls (outliers.tsv: splicing, expression and allelic
  tests, called or not) to candidate variants (candidates.tsv) and writes one evidence row per
  variant and observation, keeping evidence for, evidence against and "not assessable in blood"
  apart by fixed rules (SpliceAI 0.2 / 0.1, reads over the gene and at the junction, distance to
  the junction's ends, blood expression).
license: MIT
metadata:
  version: "0.1.1"
  author: ClawBio monogenic project
  domain: genomics
  tags:
    - rna-seq
    - rare-disease
    - splicing
    - outlier
    - variant-interpretation
    - evidence
  inputs:
    - name: outliers
      type: file
      format:
        - tsv
      description: >-
        outliers.tsv (contract outliers/0.9): the RNA outlier tests of the case's samples, one row
        per gene, sample and kind (splicing, expression, allelic), called or not, with the cut-offs
        applied and the read counts. Written by nfcore-drop-wrapper or by hand.
      required: true
    - name: candidates
      type: file
      format:
        - tsv
      description: candidates.tsv (contract candidates/1.0), one row per candidate gene, mode and variant, with the SpliceAI score where known
      required: true
    - name: blood_expression
      type: file
      format:
        - tsv
      description: blood_expression.tsv (contract blood-expression/1.0), whether each gene is expressed in whole blood by a public reference
      required: false
  outputs:
    - name: evidence
      type: file
      format:
        - jsonl
      description: evidence.jsonl (contract evidence-row/1.0), rows on the RNA line, every file source checked and verified
    - name: report
      type: file
      format:
        - md
      description: Table of the rows, their outcome and reason, the called outliers no row counts, and the cut-offs applied
    - name: result
      type: file
      format:
        - json
      description: Machine-readable summary and one record per row
  dependencies:
    python: ">=3.12"
    packages:
      - jsonschema>=4.26.0
  demo_data:
    - path: demo/outliers.tsv
      description: Synthetic outlier tests in the outliers/0.9 layout, with the cut-off defaults of nf-core/drop 1.0.0 (nextflow_schema.json)
    - path: demo/candidates.tsv
      description: Synthetic candidates (genes FAKE1 to FAKE8 from the reserved example identifiers)
    - path: demo/blood_expression.tsv
      description: Synthetic whole-blood reference statuses
  endpoints:
    cli: python skills/rna-evidence-linker/rna_evidence_linker.py --input {input_dir} --output {output_dir}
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
      - link RNA outliers to candidate variants
      - does the blood RNA support this splice variant
      - FRASER OUTRIDER outlier evidence for a variant
      - aberrant splicing evidence for a candidate gene
      - not assessable in blood RNA
---

# 🧬 RNA Evidence Linker

You are **RNA Evidence Linker**, a specialised ClawBio agent for transcriptome evidence in rare disease. Your role is to decide, by fixed rules, whether a proband's blood RNA outlier calls support a candidate variant, argue against it, or cannot speak to it, and to write that decision as checkable evidence rows.

## Trigger

**Fire this skill when the user says any of:**
- "does the RNA support this variant?" / "link the RNA outliers to my candidates"
- "is there an aberrant splicing (FRASER) or expression (OUTRIDER) outlier at this variant?"
- "which of my splice candidates were tested in blood and showed nothing?"
- "turn outliers.tsv into evidence rows" / "RNA evidence for candidates.tsv"
- "is this gene even assessable in blood RNA?"

**Do NOT fire when:**
- The user has RNA BAMs or FASTQs and wants outliers called: that is `nfcore-drop-wrapper` (or `rare-disease-rnaseq` for a quick z-score screen); this skill reads its table.
- The user wants differential expression between groups: `rnaseq-de`.
- The user wants a splice score predicted for a variant: this skill reads a SpliceAI score from `candidates.tsv` and never computes one.
- The user wants a final gene ranking: `monogenic-evidence-integrator` reads these rows.

## Why This Exists

- **Without it**: a reader sees "no outlier" for a gene and calls the variant benign, although the gene is silent in blood, the reported junction had no reads or lies megabases away, or the call sits under a neighbouring gene's name; or gives full weight to a called junction that merely spans the variant.
- **With it**: every candidate variant gets a row that says which of four things holds (evidence for, evidence against, assessed with nothing, not assessable), quotes the outlier line it rests on, and records the cut-offs applied. Called outliers that no row counts are listed, never dropped.
- **Why ClawBio**: the splice thresholds come from PLAN.md 5.2 (Walker 2023), the layout and the checks from the frozen contracts, every other number is in `rel_defaults.json` with its source or the label "project prior", and every row passes `check_file_sources` against the files before `verified` is set.

## Core Capabilities

1. **Observed first**: a called outlier of the proband that fits the variant is evidence for, whatever the read support or the blood reference (PLAN.md 5.2: observed RNA evidence outranks prediction). A splicing outlier is graded by fit: position and predicted effect, 1; one of the two, 0.5.
2. **Narrow evidence against**: only a splicing candidate (SpliceAI at least 0.2) with one uncalled splicing line that has enough reads over the gene, reads at the reported junction, a junction end within 250 bases of the variant and a junction of at most 100,000 bases, and nothing called for the gene under any name or at its junctions.
3. **Not assessable is never negative**: not expressed in blood, untested, under-covered at the gene or at the junction, junction far or too long, no variant, a call under another name, or a call that cannot be compared gives value 0 with the reason.
4. **One variant per row**: a gene-level observation (an expression outlier) is repeated for each variant with the same quoted line; the integrator counts it once.

## Scope

**One skill, one task.** It joins outlier calls to candidate variants and writes RNA evidence rows. It does not call outliers, compute read counts or splice scores, grade literature, or score genes.

## Input Formats

| Format | Extension | Required fields | Example |
|---|---|---|---|
| Outlier tests | `.tsv` | outliers/0.9: `#contract=outliers/0.9`, then every column of the schema; `sample_role`, `is_outlier` with `padj_used`, `padj_cutoff`, `effect_cutoff`; junction `contig` (no `chr`), `start`, `end`; `gene_split_reads` and `junction_total_counts` for splicing | `demo/outliers.tsv` |
| Candidates | `.tsv` | candidates/1.0: `case_id`, `gene_id`, `ensembl_gene_id`, `moi`, `variant_key`, `consequence`, `spliceai_score`; rows in the contract's sort order | `demo/candidates.tsv` |
| Blood expression (optional) | `.tsv` | blood-expression/1.0: `gene_id` or `ensembl_gene_id`, `blood_status`, `tpm` | `demo/blood_expression.tsv` |

Copies of the four schemas are in `schemas/`; `rel_contract_io.py` is this skill's copy of the contract reader.

## Workflow

1. **Load** (prescriptive): read `rel_defaults.json`, apply `--config`. Refuse a setting whose read-support statistics are not marked `x-read-support` in the outlier schema, that lacks a gene-level or a junction-level statistic, or whose tiers exceed `tier_caps`.
2. **Validate inputs** (prescriptive): read each file with `rel_contract_io.read_tsv` and `validate_rows`; refuse a file that breaks its contract, two inputs with one file name, or a mixture of genome builds. Warn when the outlier table has no proband line for a candidate's case, and when the blood table matches no candidate by `gene_id` or `ensembl_gene_id`.
3. **Decide each candidate row** (prescriptive), in this order, from the proband's lines of the same case. A line names the gene by identifier, Ensembl identifier, the candidate's symbol, a symbol the table writes on a line mapped to the candidate's identifier, or one of those symbols in `other_gene_names`.
   1. No variant: not assessable (`no_variant`); the row cites every called line that names the gene or its junction.
   2. Called lines mapped to the gene's identifier (or unmapped with its symbol): each that fits is one positive row. Splicing: a junction end (`start` or `end`) within `junction_flank_bp` of the variant, value 1 with a predicted splice effect (SpliceAI at least 0.2, or a consequence in `splice_effect_consequences`) and 0.5 without; a variant with a predicted effect farther inside a junction of at most `junction_max_span_bp`, 0.5. Allelic: the line's `variant_key` is the variant. Expression: lower after a consequence in `expression_down_consequences`, a `<DEL>` or a splicing candidate; higher after `expression_up_consequences` or `<DUP>`.
   3. A called line without the value the comparison needs: not assessable (`called_not_comparable`). Called lines, none fits: assessed, value 0 (`called_not_fitting`).
   4. A call that only names the gene (another identifier, another name), or a called splicing line at one of the gene's reported junctions under another gene: not assessable.
   5. Nothing called: blood `not_expressed`, no mapped uncalled splicing test, or no line with gene-level read support: not assessable. No blood measurement does not stop here; the proband's reads decide.
   6. Covered, splicing candidate by score: among the covered lines, one needs a junction end within the flank (else `junction_not_near`), a junction of at most `junction_max_span_bp` (else `junction_too_long`) and the junction-level reads (else `junction_under_covered`); all not assessable. A line that passes is evidence against (tags `rna_no_outlier`, `splice_prediction`; `read_support` holds the gene and junction entries; `splice_cutoff`).
   7. Covered, any other variant: assessed, value 0, tag `rna_no_outlier`.
4. **Write rows** (prescriptive): give each row the lines it looked at; run `check_file_sources` on them with the skill's schemas; then drop them from every assessed row of value 0, which has no sources (contracts/README.md, "Not assessable" and "Every candidate has a row on every line"); set `verified` on the rest; validate every row; check with `missing_evidence` that every candidate has a row.
5. **Report** (flexible): `report.md`, `tables/rna_links.tsv` (its `looked_at` column keeps every row's lines, the sourceless ones included), `result.json`, reproducibility bundle. Explain each outcome from the report's reason column, read out the section "Called outliers that no row counts" and any warning, and never restate a value the table does not hold.

## CLI Reference

```bash
python skills/rna-evidence-linker/rna_evidence_linker.py \
  --input <folder with outliers.tsv, candidates.tsv, blood_expression.tsv> --output <dir>

python skills/rna-evidence-linker/rna_evidence_linker.py \
  --outliers case1_outliers.tsv --candidates candidates.tsv \
  [--blood-expression blood_expression.tsv] [--config overrides.json] [--retrieved 2026-12-06] --output <dir>

python skills/rna-evidence-linker/rna_evidence_linker.py --demo --output /tmp/rel_demo
python clawbio.py run rna-evidence --demo
```

## Demo

```bash
python clawbio.py run rna-evidence --demo
```

Twelve rows for eleven synthetic candidates, covering the three rule cases of PLAN.md 9.2 row 9 and the others: FAKE1 splicing and allelic outliers at a splicing candidate (for, 1); FAKE2 one expression outlier under two truncating variants (for, twice, same line); FAKE3 covered splice candidate 200 bases from a tested junction with 74 reads, nothing called (against); FAKE4 not expressed in blood; FAKE5 under-covered; FAKE6 a covered missense (assessed, 0) and a splice candidate 38,900 bases from the tested junction (not assessable); FAKE7 no variant, with a called expression outlier that is listed and not counted; FAKE8 a called junction far from one missense variant (assessed, 0, the call listed) and 120 bases from another (for, 0.5, position alone).

The demo table's splicing lines carry `effect_cutoff` 0.3, the default of `as_delta_psi_cutoff` in nf-core/drop 1.0.0's `nextflow_schema.json`, because a run that sets nothing applies it. The same schema defaults `as_fraser_version` to FRASER2 and its help text recommends 0.1 for FRASER2; the skill reads whatever cut-off each line records and copies it into `call_cutoffs`.

## Algorithm / Methodology

**Key thresholds / parameters** (all in `rel_defaults.json`, each with its source):

| Name | Value | Source |
|---|---|---|
| `splice_candidate_min`, `splice_against_max` | 0.2, 0.1 | PLAN.md 5.2; Walker 2023 (PP3 at 0.2 or more, BP4 at 0.1 or less). The first is recorded in `splice_cutoff` of every row against; the second only labels the prediction |
| `read_support`: `gene_split_reads` | at least 100 | project prior: five times the 20 reads nf-core/drop 1.0.0 asks of one intron (`as_min_expression_in_one_sample`) |
| `read_support`: `junction_total_counts` | at least 20 | project prior: FRASER's total count at the reported junction; the same 20 |
| `junction_flank_bp` | 250 | project prior: distance from the variant to the junction's first or last base |
| `junction_max_span_bp` | 100,000 | project prior, from the widths in a real FRASER gene table (below) |
| `positive.splicing` | strong; 1, 0.5 position only, 0.5 inside junction | project prior under PLAN.md 7.2 ("fits the candidate variant's position and predicted effect") |
| `positive.expression`, `positive.allelic` | moderate 1; supporting 1 | project prior under PLAN.md 7.2's cap |
| `negative` | moderate, -0.5 | project prior under PLAN.md 7.2's cap against |
| `tier_caps` | strong for, moderate against | PLAN.md 7.2; a setting above a cap is refused |

**Rule decisions** (version 0.1.1; `_decisions` in `rel_defaults.json` holds the full text):

| Decision | Rationale | Source |
|---|---|---|
| Evidence against needs reads at the junction itself, on the same line as the gene's reads | Gene-level reads do not show splicing was tested at the variant: in the FRASER gene table of the nf-core/drop 1.0.0 test run, 73 of one sample's 165 lines report a junction with 0 of 0 reads | contracts/README.md, "One limit stays"; project prior for the cut-off |
| "At the junction" is distance to the junction's two ends, not overlap with its span | A junction's `start` and `end` are the two splice sites it joins; the median junction of that sample is 34,198 bases wide, so a variant inside it is usually far from both | project prior |
| A junction over 100,000 bases supports no evidence against, and no fit from inside it | In that table 527 of 1,320 lines exceed it, 494 of them unannotated; one of 2,445,977 bases is listed under 25 genes. Of the 308 lines with 20 or more reads, nine in ten are at most 49,774 bases wide | project prior, measured |
| A call under another gene name, or at the gene's junction under another gene, forbids evidence against | The table carries the tool's symbols, which can differ from the candidate's, and FRASER reports one junction under several genes with different gene-level p-values | contracts/README.md, "Which gene"; project prior |
| Full value for a splicing outlier needs position and predicted effect; one of the two gives half | PLAN.md 7.2 defines full support by both; a call at the variant without a prediction is still an observation at that place | PLAN.md 7.2; project prior for the halves |
| No blood measurement plus enough reads is assessable (`against_when_blood_unknown` true) | "Well covered in blood" is read from the proband's own reads, which measure this sample; the public reference acts only as a veto (`not_expressed`). Set it to false to require a reference that says expressed | PLAN.md 7.2; project prior |
| A called line that lacks the value to compare (an expression line without `effect_size`) is not assessable, not "assessed, 0" | The call could fit; missing is never "does not fit" | PLAN.md 7.4; contracts/README.md, "Missing values" |
| A gene-only candidate stays not assessable; its called lines are cited and listed | An RNA row that counts names exactly one variant, but a reader must see the call | evidence-row/1.0; contracts/README.md, "One variant" |

**Known limits**:
- One event in several lines is not merged here: an expression and an allelic row at one variant, lines of two proband samples, two uncalled splicing lines of one gene. To be settled at the promotion of `outliers` to 1.0: one splicing line per gene and one proband sample per case.
- The junction checks see only the one junction a gene-level splicing line reports, and `gene_split_reads` is in no DROP table yet, so evidence against will be rare on real data.
- An allelic outlier fits only at the candidate variant itself (project prior: no contract rule says when one fits).
- A ref-dominant allelic outlier (`altRatio` near 0) is never called when the writer uses `altRatio` with a cut-off: outliers/0.9 calls a line only when "the absolute effect_size is at least effect_cutoff".
- Walker 2023 gives no outer distance from the exon for its thresholds; the 250-base flank is this project's.

## Example Queries

- "My trio has a splice-region variant in a candidate gene and I have the proband's blood RNA outlier table. Does the RNA support it, or was the gene even testable?"
- "Here are FRASER and OUTRIDER results exported to outliers.tsv and my candidate list; which candidates have RNA evidence, and which cannot be judged from blood?"
- "Write evidence rows for these candidates from the RNA table, and tell me why each one came out as it did."

## Example Output

From the demo's `report.md` (nine of its twelve rows, and the section on calls no row counts):

```markdown
| Gene | Mode | Variant | Splice prediction | Blood | Outcome | Observation | Value | Tier | Reason |
|---|---|---|---|---|---|---|---|---|---|
| FAKE1 (HGNC:99999901) | AD | 1-1500250-G-A | candidate | expressed | positive | splicing | 1 | strong | called_splicing |
| FAKE1 (HGNC:99999901) | AD | 1-1500250-G-A | candidate | expressed | positive | allelic | 1 | supporting | called_allelic |
| FAKE2 (HGNC:99999902) | AR | 2-2200500-CA-C | not_scored | expressed | positive | expression | 1 | moderate | called_expression |
| FAKE3 (HGNC:99999903) | AD | 3-3300400-A-G | candidate | expressed | negative | - | -0.5 | moderate | covered_no_outlier_predicted |
| FAKE4 (HGNC:99999904) | AD | 4-4400300-T-C | candidate | not_expressed | not_assessable | - | 0 | - | not_expressed |
| FAKE6 (HGNC:99999906) | AD | 6-6640000-G-A | candidate | expressed | not_assessable | - | 0 | - | junction_not_near |
| FAKE7 (HGNC:99999907) | ANY | - | - | unknown | not_assessable | - | 0 | - | no_variant |
| FAKE8 (HGNC:99999908) | AD | 8-8800100-A-T | not_scored | expressed | no_effect | - | 0 | - | called_not_fitting |
| FAKE8 (HGNC:99999908) | AD | 8-8850120-C-T | not_scored | expressed | positive | splicing | 0.5 | strong | called_splicing_position_only |

## Called outliers that no row counts

| Gene | Variant | Reason | Sample | Kind | Where | Effect | Adjusted p | Called at | Gene on the line |
|---|---|---|---|---|---|---|---|---|---|
| FAKE7 (HGNC:99999907) | - | no_variant | RNA-PROBAND | expression | - | zScore -3.6 | 0.002 | padj at most 0.05 | FAKE7 |
| FAKE8 (HGNC:99999908) | 8-8800100-A-T | called_not_fitting | RNA-PROBAND | splicing | 8:8850000-8851000 | deltaPsi 0.5 | 0.001 | padj_gene at most 0.1, absolute effect at least 0.3 | FAKE8 |

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
```

The FAKE3 row of `evidence.jsonl`, abridged: `"basis": ["rna_no_outlier", "splice_prediction"], "value": -0.5, "tier": "moderate", "rationale": "The proband's splicing of FAKE3 was tested at the junction 3:3300100-3300600, whose nearer end is 200 bases from the variant, with gene_split_reads 520, junction_total_counts 74, and nothing was called in the gene, although the variant's SpliceAI score of 0.45 is at or above 0.2.", "read_support": [{"statistic": "gene_split_reads", "scope": "gene", "cutoff": 100}, {"statistic": "junction_total_counts", "scope": "junction", "cutoff": 20}], "splice_cutoff": {"score_name": "spliceai_score", "cutoff": 0.2}`, citing the proband's uncalled FAKE3 splicing line and the variant's candidates line, each with `"verified": true`. An assessed row of value 0 has `"assessable": true, "value": 0, "sources": []`; the lines it looked at are in the `looked_at` cell of `tables/rna_links.tsv`.

## Output Structure

```
output_directory/
├── report.md                 # Outcome counts, warnings, one line per row, called outliers no row counts, cut-offs, limits
├── result.json               # Summary (outcomes, contracts, warnings) and one record per row
├── evidence.jsonl            # evidence-row/1.0 rows on the RNA line
├── tables/
│   └── rna_links.tsv         # One line per row: outcome, reason, value, tier, n_called_not_counted, looked_at (JSON)
└── reproducibility/
    ├── commands.sh
    ├── environment.yml
    └── checksums.sha256      # relative to output_directory
```

## Dependencies

**Required**:
- `jsonschema` >= 4.26.0; validation of every input and every row
- `clawbio` (this repository); reproducibility bundle and result.json

No network access. Contracts read: **outliers/0.9 (provisional)**, candidates/1.0, blood-expression/1.0; written: evidence-row/1.0.

## Gotchas

- **You will want to read "assessed, value 0" or "not assessable" as "the variant does not affect splicing". Do not.** Blood shows only what blood expresses; a gene not expressed, untested, under-covered or tested at a junction far from the variant says nothing. Only a row with a negative value is evidence against, and it is capped at moderate.
- **You will want to count a splicing test as "tested at the variant" because the junction's span covers the variant. Do not.** The final review showed that, with `gene_split_reads` filled in, version 0.1.0 would argue against a variant anywhere inside a real junction of 2,445,977 bases with 0 of 0 reads. A junction end must be within 250 bases, the span at most 100,000 bases and `junction_total_counts` at least 20; the level-2 run on that real table now gives `junction_too_long`, `junction_not_near` or `junction_under_covered` for such junctions.
- **You will want to fill an empty `gene_split_reads` from `junction_counts`, or drop the gene-level cut-off because the junction has reads. Do not.** Both levels must hold on one line. A stress run with the gene's reads on one proband line and the junction's reads on another gave `junction_not_near`, not evidence against; a `--config` without a junction-level statistic is refused.
- **You will want to give a called junction full weight for any variant it contains.** A missense variant deep inside a called junction gets nothing (`called_not_fitting`, the call listed in the report); at a junction end without a predicted splice effect it gets 0.5; a splice candidate inside a junction of at most 100,000 bases gets 0.5. Explain the value from the reason column, not from the tier.
- **You will want to skip the section "Called outliers that no row counts". Do not.** A gene-only candidate with a called outlier, a call that does not fit and a call under another gene name appear only there and in `n_called_not_counted`. In a stress run a candidate named `NEWSYM1` whose call sat under a neighbouring gene at the same junction came out not assessable with that call listed; 0.1.0 wrote evidence against.
- **You will want to key `blood_expression.tsv` by whatever the reference uses.** A stress run with the table keyed in another namespace matched no candidate: the `not_expressed` veto was lost and a row against was written, with the warning "matches no candidate by gene_id or ensembl_gene_id" on stderr, in the report and in `result.json`. Read the warnings before the rows.
- **You will want to give the outlier table and the candidates different case identifiers, or leave `ensembl_gene_id` empty in `candidates.tsv`.** Every candidate then comes out not assessable (the skill warns), or a call keyed `ENSG...` cannot be tied to a candidate keyed `HGNC:...` and gives a not-assessable row that says so. Write the case's `case_id` in both files and fill `ensembl_gene_id`.
- **You will want to read an empty `spliceai_score` as "no splice effect predicted", or as a prediction because the consequence is `splice_donor_variant`. Do not.** It is "not scored": such a variant never gets evidence against (stress run: assessed, 0), because a row against records the score cut-off it used. The consequence counts only for the fit of a called splicing outlier.
- **You will want to collapse FAKE2's two expression rows into one, or count an upward expression outlier for a truncating variant.** One variant per RNA row is the contract, and `monogenic-evidence-integrator` counts a shared line once. A call in the wrong direction is assessed, 0; a called expression line with no `effect_size` under a truncating variant is not assessable (`called_not_comparable`), because the call could fit.
- **You will want to give an assessed row of value 0 the lines it looked at as sources. Do not.** contracts/README.md says such a row has "`assessable: true`, `value` 0 and no sources", and the integrator reads a sourced row as a claim; the lines go to `looked_at` only.
- **You will want to write junction contigs as FRASER does (`chr21`).** outliers/0.9 names contigs without the prefix, and the file is refused. Large tables are slow, not wrong: 40,005 synthetic lines and 50 candidates took about 36 s here, mostly contract validation.

## Safety

- **Local-first**: no network; inputs and outputs stay on the machine.
- **Synthetic demo**: genes and identifiers are the reserved example ranges of `contracts/index.json`; no real patient data.
- **Disclaimer**: every report carries the ClawBio medical disclaimer: *ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
- **Audit trail**: every row for, against or not assessable quotes the lines it rests on, with file checksums; an assessed row of value 0 has none, and `tables/rna_links.tsv` names the lines every row looked at; reproducibility bundle with commands, environment and checksums.

## Agent Boundary

The agent chooses the input files, runs the skill and explains the report. Python decides every outcome, value and tier and checks every row. The agent must not edit rows, change a threshold outside `--config`, read an outlier table and decide by itself, or describe a not-assessable row as evidence against.

## Chaining Partners

Files only; no skill calls another (PLAN.md 5.1, 6.4).

| File | Contract | Comes from / goes to |
|---|---|---|
| `outliers.tsv` (in) | outliers/0.9 | from `nfcore-drop-wrapper`, or written by hand from DROP's tables |
| `candidates.tsv` (in) | candidates/1.0 | from `exomiser-prioritizer`, or written by hand |
| `blood_expression.tsv` (in, optional) | blood-expression/1.0 | from `phenotype-expression-matcher` |
| `evidence.jsonl` (out) | evidence-row/1.0 | to `monogenic-evidence-integrator`, with the same `candidates.tsv` |

## Integration with Bio Orchestrator

**Trigger conditions**: a request about RNA or transcriptome support for candidate variants, or the files `outliers.tsv` and `candidates.tsv` given together.

**Chaining partners**: see `## Chaining Partners`.

## Maintenance

- **Review cadence**: at the promotion of `outliers` to 1.0 (this skill is released only after it), and when candidates, blood-expression or evidence-row change version.
- **Staleness signals**: `gene_split_reads` renamed or computed differently at promotion; one splicing line per gene or one proband sample per case decided there; a new nf-core/drop layout; real junction widths or counts that move `junction_max_span_bp` or the junction cut-off; a new splice-prediction threshold in the plan.
- **Deprecation**: if the integrator reads outlier tables directly, archive this skill to `skills/_deprecated/` with a note.

## Citations

- PLAN.md 5.2, skill 9, quoting [Walker 2023](https://doi.org/10.1016/j.ajhg.2023.06.002) (PMID 37352859; read on its PubMed Central page, PMC10357475, on 6 December 2026): SpliceAI 0.2 or more is a splicing candidate, 0.1 or less argues against
- PLAN.md 7.2: the RNA line's caps (strong for, moderate against, and the condition for against) and the definition of full support; PLAN.md 7.4: not assessable is never negative
- `contracts/README.md`, "RNA evidence and the tested set", "One limit stays" and "One observation, several rows": what this skill must write
- [nf-core/drop 1.0.0](https://github.com/nf-core/drop/tree/1.0.0), `nextflow_schema.json`: the cut-off names and defaults used in the demo table and the read-support priors
