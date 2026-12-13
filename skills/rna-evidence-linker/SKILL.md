---
name: rna-evidence-linker
description: >-
  Links a proband's blood RNA expression outlier calls (the expression rows of outliers.tsv, as
  rna-expression-outliers writes them) to candidate variants (candidates.tsv) and writes one
  evidence row per variant and observation by fixed rules: evidence for, assessed with nothing, or
  "not assessable in blood", never evidence against. Splicing and allelic rows are not read, and
  the report says how many were set aside.
license: MIT
metadata:
  version: "0.1.2"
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
        outliers.tsv (contract outliers/0.9) as rna-expression-outliers writes it: the expression
        outlier tests of the case's samples, one row per gene and sample, called or not, with the
        cut-offs applied. Only expression rows are read; a splicing or allelic table written by
        hand is not an accepted input, and its rows are set aside and counted in the report.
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
      description: Table of the rows, their outcome and reason, the called outliers no row counts, the outlier rows not read, and the cut-offs applied
    - name: result
      type: file
      format:
        - json
      description: Machine-readable summary (with the count of outlier rows not read) and one record per row
  dependencies:
    python: ">=3.12"
    packages:
      - jsonschema>=4.26.0
  demo_data:
    - path: demo/outliers.tsv
      description: Synthetic expression outlier tests in the outliers/0.9 layout as rna-expression-outliers writes it (gene_id the Ensembl identifier, padj cut-off 0.05, no effect cut-off)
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
      - OUTRIDER expression outlier evidence for a variant
      - aberrant expression evidence for a candidate gene
      - not assessable in blood RNA
---

# 🧬 RNA Evidence Linker

You are **RNA Evidence Linker**, a specialised ClawBio agent for transcriptome evidence in rare disease. Your role is to decide, by fixed rules, whether a proband's blood RNA expression outlier calls support a candidate variant or cannot speak to it, and to write that decision as checkable evidence rows. In this project blood RNA supports a variant or is silent; it never argues against one.

## Trigger

**Fire this skill when the user says any of:**
- "does the RNA support this variant?" / "link the RNA outliers to my candidates"
- "is there an aberrant expression (OUTRIDER) outlier in this candidate gene?"
- "which of my candidates have an expression outlier in blood, and which cannot be judged?"
- "turn outliers.tsv into evidence rows" / "RNA evidence for candidates.tsv"
- "is this gene even assessable in blood RNA?"

**Do NOT fire when:**
- The user has a gene count matrix and wants expression outliers called: that is `rna-expression-outliers` (or `rare-disease-rnaseq` for a quick z-score screen); this skill reads its table.
- The user offers a splicing (FRASER) or allele-specific (MAE) table, or one written by hand from DROP's results, as evidence: it is not an accepted input (user decision, 13 December 2026). Run on it only to show that its rows are counted as not read; say that no evidence comes from them, for or against.
- The user wants RNA evidence against a variant ("the splicing was tested and is normal"): no skill of this project tests splicing, and this one writes no row against.
- The user wants differential expression between groups: `rnaseq-de`.
- The user wants a splice score predicted for a variant: this skill reads a SpliceAI score from `candidates.tsv` and never computes one.
- The user wants a final gene ranking: `monogenic-evidence-integrator` reads these rows.

## Why This Exists

- **Without it**: a reader sees "no outlier" for a gene and calls the variant benign, although the gene is silent in blood or splicing was never tested; or takes a hand-made splicing table as proof that a splice variant does nothing.
- **With it**: every candidate variant gets a row that says which of three things holds (evidence for, assessed with nothing, not assessable), quotes the outlier line it rests on, and records the cut-offs applied. Called outliers that no row counts are listed, never dropped, and outlier rows that were not read are counted, never used.
- **Why ClawBio**: the splice threshold comes from PLAN.md 5.2 (Walker 2023), the layout and the checks from the contracts, every other number is in `rel_defaults.json` with its source or the label "project prior", and every row passes `check_file_sources` against the files before `verified` is set.

## Core Capabilities

1. **Expression rows only**: every splicing and allelic row of the table is set aside when the file is read, whatever it holds, and counted in the report, `result.json` and a warning. No row cites one; a gene that has only such rows is not assessable.
2. **Observed first**: a called expression outlier of the proband that fits the variant is evidence for (value 1, moderate), whatever the blood reference says (PLAN.md 5.2: observed RNA evidence outranks prediction). Lower expression fits a consequence in `expression_down_consequences` (truncating and splice-site variants), a `<DEL>` or a splicing candidate (SpliceAI at least 0.2); higher expression fits a duplication.
3. **Never against**: evidence against needs a splicing test with reads at the variant, and splicing rows are not read. The rules and cut-offs for it are kept (`rel_rules.py`, `rel_defaults.json`), because outliers/0.9 still defines those rows; no file reaches them.
4. **Not assessable is never negative**: not expressed in blood, no expression outlier and no splicing test, no variant, a call under another identifier, or a call that cannot be compared gives value 0 with the reason.
5. **One variant per row**: a gene-level observation (an expression outlier) is repeated for each variant with the same quoted line; the integrator counts it once.

## Scope

**One skill, one task.** It joins expression outlier calls to candidate variants and writes RNA evidence rows. It does not call outliers, test splicing or allele-specific expression, compute splice scores, grade literature, or score genes.

## Input Formats

| Format | Extension | Required fields | Example |
|---|---|---|---|
| Outlier tests | `.tsv` | outliers/0.9: `#contract=outliers/0.9`, then every column of the schema; rows with `outlier_type` `expression`, `sample_role`, `is_outlier` with `padj_used`, `padj_cutoff`, `effect_metric`, `effect_size`; `gene_id` the Ensembl identifier, as `rna-expression-outliers` writes it. The whole file must pass the contract; rows of another `outlier_type` are then set aside | `demo/outliers.tsv` |
| Candidates | `.tsv` | candidates/1.0: `case_id`, `gene_id`, `ensembl_gene_id`, `moi`, `variant_key`, `consequence`, `spliceai_score`; rows in the contract's sort order | `demo/candidates.tsv` |
| Blood expression (optional) | `.tsv` | blood-expression/1.0: `gene_id` or `ensembl_gene_id`, `blood_status`, `tpm` | `demo/blood_expression.tsv` |

Copies of the four schemas are in `schemas/`; `rel_contract_io.py` is this skill's copy of the contract reader.

## Workflow

1. **Load** (prescriptive): read `rel_defaults.json`, apply `--config`. Refuse a setting whose read-support statistics are not marked `x-read-support` in the outlier schema, that lacks a gene-level or a junction-level statistic, or whose tiers exceed `tier_caps`.
2. **Validate inputs** (prescriptive): read each file with `rel_contract_io.read_tsv` and `validate_rows`; refuse a file that breaks its contract (in any row, read or not), two inputs with one file name, or a mixture of genome builds.
3. **Set aside what is not read** (prescriptive): keep the rows whose `outlier_type` is `expression`; count every other row by kind and by called or not, and list the candidate genes that such rows of the proband name. No setting, `--config` entry or flag changes this. Warn when rows were set aside, when the table has no proband expression line for a candidate's case, and when the blood table matches no candidate by `gene_id` or `ensembl_gene_id`.
4. **Decide each candidate row** (prescriptive), in this order, from the proband's expression lines of the same case. A line names the gene by identifier, Ensembl identifier, the candidate's symbol, a symbol the table writes on a line mapped to the candidate's identifier, or one of those symbols in `other_gene_names`.
   1. No variant: not assessable (`no_variant`); the row cites every called line that names the gene.
   2. Called lines mapped to the gene's identifier (or unmapped with its symbol): each that fits is one positive row (`called_expression`): lower expression after a consequence in `expression_down_consequences`, a `<DEL>` or a splicing candidate by score; higher after `expression_up_consequences` or `<DUP>`.
   3. A called line without a non-zero `effect_size`, where the variant's predicted effect has a direction: not assessable (`called_not_comparable`). Called lines, none fits: assessed, value 0 (`called_not_fitting`).
   4. A call that only names the gene (its symbol under an identifier the candidate does not list, `called_under_other_identifier`; another name, `called_under_other_name`): not assessable.
   5. Nothing called: blood `not_expressed` gives `not_expressed`; anything else gives `not_tested`, because no splicing test was read. Both are not assessable. An uncalled expression line is said in the rationale and is never evidence against.
5. **Write rows** (prescriptive): give each row the lines it looked at; refuse any row that would cite a line of a kind that is not read; run `check_file_sources` on the rows with the skill's schemas; then drop the lines from every assessed row of value 0, which has no sources (contracts/README.md, "Not assessable" and "Every candidate has a row on every line"); set `verified` on the rest; validate every row; check with `missing_evidence` that every candidate has a row.
6. **Report** (flexible): `report.md`, `tables/rna_links.tsv` (its `looked_at` column keeps every row's lines, the sourceless ones included), `result.json`, reproducibility bundle. Explain each outcome from the report's reason column, read out the sections "Called outliers that no row counts" and "Outlier rows not read" and any warning, and never restate a value the table does not hold.

The rules for splicing and allelic lines (junction distance, read support, evidence against, allelic fit) are in `rel_rules.py` unchanged from 0.1.1 and are tested below the gate of step 3; they describe no run of this skill.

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

Eleven rows for eleven synthetic candidates, from a table of eight expression rows as `rna-expression-outliers` writes them. The three rule cases of PLAN.md 9.2 row 9: FAKE1, a lower-expression outlier under a splicing candidate (for, 1, moderate); FAKE3, an expressed gene with a predicted splice variant and no outlier (not assessable, `not_tested`: its expression was tested and not called, and no splicing test exists, so nothing is against); FAKE4, not expressed in blood. The others: FAKE2 one expression outlier under two truncating variants (for, twice, same line); FAKE5 a higher-expression outlier under a missense variant (assessed, 0, the call listed); FAKE6 tested, nothing called, two variants (not assessable); FAKE7 no variant, with a called outlier that is listed and not counted; FAKE8 no row in the table (not assessable). FAKE3 is also called in the mother's sample, which is not the proband's.

The demo rows record `padj_cutoff` 0.05 and no `effect_cutoff`, as a table of `rna-expression-outliers` does (contracts/README.md, "After the scope change"); the skill reads whatever cut-off each line records and copies it into `call_cutoffs`. The demo tables of 0.1.1, which held splicing and allelic rows, are kept as `tests/fixtures/hand_table/` and show the note of the section "Outlier rows not read".

## Algorithm / Methodology

**Key thresholds / parameters** (all in `rel_defaults.json`, each with its source; none changed in 0.1.2). On a file only `splice_candidate_min` (with `splice_against_max`, which labels the prediction), `positive.expression`, `tier_caps` and the `expression_down_*` and `expression_up_*` lists act; the others belong to the rules for splicing and allelic rows, which no file reaches:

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

**Rule decisions** (`_decisions` in `rel_defaults.json` holds the full text; the first is of 0.1.2, the others of 0.1.1 and, where they concern splicing or allelic lines, kept for the retained rules):

| Decision | Rationale | Source |
|---|---|---|
| Expression rows only: every splicing and allelic row is set aside at the file boundary and counted; this is no setting | The only writer of the table writes expression rows, and a hand-written splicing or allelic table is not an accepted input. Ignoring makes the evidence a function of the expression rows alone, for rows of any values. Refusing the whole table would let one such row remove the expression evidence of every other gene, and deleting the rows by hand to get past a refusal leaves no record | user decision, 13 December 2026: contracts/README.md, "RNA evidence and the tested set" and "Provisional parts" (outliers criterion 5, open question 12) |
| Evidence against needs reads at the junction itself, on the same line as the gene's reads | Gene-level reads do not show splicing was tested at the variant: in the FRASER gene table of the nf-core/drop 1.0.0 test run, 73 of one sample's 165 lines report a junction with 0 of 0 reads | contracts/README.md, "One limit stays"; project prior for the cut-off |
| "At the junction" is distance to the junction's two ends, not overlap with its span | A junction's `start` and `end` are the two splice sites it joins; the median junction of that sample is 34,198 bases wide, so a variant inside it is usually far from both | project prior |
| A junction over 100,000 bases supports no evidence against, and no fit from inside it | In that table 527 of 1,320 lines exceed it, 494 of them unannotated; one of 2,445,977 bases is listed under 25 genes. Of the 308 lines with 20 or more reads, nine in ten are at most 49,774 bases wide | project prior, measured |
| A call under another gene name, or at the gene's junction under another gene, forbids evidence against | The table carries the tool's symbols, which can differ from the candidate's, and FRASER reports one junction under several genes with different gene-level p-values | contracts/README.md, "Which gene"; project prior |
| Full value for a splicing outlier needs position and predicted effect; one of the two gives half | PLAN.md 7.2 defines full support by both; a call at the variant without a prediction is still an observation at that place | PLAN.md 7.2; project prior for the halves |
| No blood measurement plus enough reads is assessable (`against_when_blood_unknown` true) | "Well covered in blood" is read from the proband's own reads, which measure this sample; the public reference acts only as a veto (`not_expressed`). Set it to false to require a reference that says expressed | PLAN.md 7.2; project prior |
| A called line that lacks the value to compare (an expression line without `effect_size`) is not assessable, not "assessed, 0" | The call could fit; missing is never "does not fit" | PLAN.md 7.4; contracts/README.md, "Missing values" |
| A gene-only candidate stays not assessable; its called lines are cited and listed | An RNA row that counts names exactly one variant, but a reader must see the call | evidence-row/1.0; contracts/README.md, "One variant" |

**Known limits**:
- Splicing and allele-specific expression are not tested. A splice variant without an expression outlier is not assessable, and the RNA line never lowers a gene.
- The skill cannot tell who wrote a table. Expression rows are read as they stand, also in a table that carries rows it does not read; the note in the report is the only sign that the table is not from `rna-expression-outliers`.
- A table with a row that breaks outliers/0.9 is refused whole, whatever the kind of that row: the gate works on tables the contract accepts.
- Lines of two proband samples are not merged: a gene called in both gets two rows for, on two lines (stress run). One proband sample per case is to be settled at the promotion of `outliers` to 1.0.
- An expression outlier is gene-level: under two variants of one gene it supports both rows, and nothing says which variant causes it.
- Walker 2023 gives no outer distance from the exon for its thresholds; the 250-base flank of the retained rules is this project's.

## Example Queries

- "My trio has a splice-region variant in a candidate gene and I have the proband's blood RNA outlier table. Does the RNA support it, or was the gene even testable?"
- "Here is the outlier table from the proband's blood RNA and my candidate list; which candidates have RNA evidence, and which cannot be judged from blood?"
- "Write evidence rows for these candidates from the RNA table, and tell me why each one came out as it did."

## Example Output

From the demo's `report.md` (seven of its eleven rows, and the two sections on what no row counts):

```markdown
| Gene | Mode | Variant | Splice prediction | Blood | Outcome | Observation | Value | Tier | Reason |
|---|---|---|---|---|---|---|---|---|---|
| FAKE1 (HGNC:99999901) | AD | 1-1500250-G-A | candidate | expressed | positive | expression | 1 | moderate | called_expression |
| FAKE2 (HGNC:99999902) | AR | 2-2200500-CA-C | not_scored | expressed | positive | expression | 1 | moderate | called_expression |
| FAKE3 (HGNC:99999903) | AD | 3-3300400-A-G | candidate | expressed | not_assessable | - | 0 | - | not_tested |
| FAKE4 (HGNC:99999904) | AD | 4-4400300-T-C | candidate | not_expressed | not_assessable | - | 0 | - | not_expressed |
| FAKE5 (HGNC:99999905) | AR | 5-5500200-G-A | argues_against | expressed | no_effect | - | 0 | - | called_not_fitting |
| FAKE7 (HGNC:99999907) | ANY | - | - | unknown | not_assessable | - | 0 | - | no_variant |
| FAKE8 (HGNC:99999908) | AD | 8-8800100-A-T | not_scored | expressed | not_assessable | - | 0 | - | not_tested |

## Called outliers that no row counts

| Gene | Variant | Reason | Sample | Kind | Where | Effect | Adjusted p | Called at | Gene on the line |
|---|---|---|---|---|---|---|---|---|---|
| FAKE5 (HGNC:99999905) | 5-5500200-G-A | called_not_fitting | RNA-PROBAND | expression | - | zScore 4.4 | 0.012 | padj at most 0.05 | FAKE5 |
| FAKE7 (HGNC:99999907) | - | no_variant | RNA-PROBAND | expression | - | zScore -3.6 | 0.002 | padj at most 0.05 | FAKE7 |

## Outlier rows not read

None: the table holds expression rows only.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
```

The same section for a table that also holds splicing and allelic rows (`tests/fixtures/hand_table/`, the demo tables of 0.1.1; 2 rows for, 0 against, 9 not assessable):

```markdown
The table also holds the rows below. A splicing or allelic table written by hand is not an accepted input: these rows were not read, whatever they hold. They are no evidence for or against any gene, and they do not show that a gene was tested.

| Kind | Rows | Called |
|---|---|---|
| splicing | 8 | 3 |
| allelic | 1 | 1 |

Candidate genes that such rows of the proband name:

| Gene | Rows not read | Called |
|---|---|---|
| FAKE1 (HGNC:99999901) | 2 | 2 |
| FAKE2 (HGNC:99999902) | 1 | 0 |
| FAKE3 (HGNC:99999903) | 1 | 0 |
| FAKE5 (HGNC:99999905) | 1 | 0 |
| FAKE6 (HGNC:99999906) | 1 | 0 |
| FAKE8 (HGNC:99999908) | 1 | 1 |
```

`result.json` carries the same counts: `"outlier_types_read": ["expression"], "outlier_rows_not_read": {"splicing": {"rows": 8, "called": 3}, "allelic": {"rows": 1, "called": 1}}`, and the warning is on stderr and in `summary.warnings`.

The FAKE1 row of the demo's `evidence.jsonl`, abridged: `"basis": ["rna_expression_outlier"], "value": 1.0, "tier": "moderate", "call_cutoffs": [{"tag": "rna_expression_outlier", "p_statistic": "padj", "p_at_most": 0.05, "effect_statistic": "zScore", "effect_at_least": null}]`, citing the proband's called FAKE1 expression line and the variant's candidates line, each with `"verified": true`. An assessed row of value 0 has `"assessable": true, "value": 0, "sources": []`; the lines it looked at are in the `looked_at` cell of `tables/rna_links.tsv`.

## Output Structure

```
output_directory/
├── report.md                 # Outcome counts, warnings, one line per row, called outliers no row counts, outlier rows not read, cut-offs, limits
├── result.json               # Summary (outcomes, contracts, warnings, outlier_types_read, outlier_rows_not_read) and one record per row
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

No network access. Contracts read: **outliers/0.9 (provisional; its expression rows only)**, candidates/1.0, blood-expression/1.0; written: evidence-row/1.0.

## Gotchas

- **You will want to make an `outliers.tsv` by hand from FRASER or MAE results, or to tell the user that their splicing table was used. Do not.** Such a table is not an accepted input (user decision, 13 December 2026). On the demo tables of 0.1.1 the run sets aside 8 splicing rows and 1 allelic row, 4 of them called, and FAKE1, which 0.1.1 gave two rows for, and FAKE3, which it gave a row against, both come out not assessable. Read the section "Outlier rows not read" aloud; never restate what those rows hold as a finding.
- **You will want to read `not_tested` or "assessed, value 0" as "the variant does not affect splicing", above all when the report says the gene's expression was tested and not called. Do not.** Splicing was not tested, an expression test says nothing about a splice site, and blood shows only what blood expresses. No row of this skill is negative; if you see one, the file is not from this version.
- **You will want to get past the note by deleting the splicing rows, or look for a flag that reads them.** There is none: the CLI has no such option, and a `--config` that names one is refused as an unknown setting (exit 2, tested). Deleting the rows gives the same evidence without the record that the table was not from `rna-expression-outliers`; keep the table as it came.
- **You will want to key `candidates.tsv` by HGNC identifier alone.** A table of `rna-expression-outliers` carries the Ensembl identifier as `gene_id`. In a stress run a candidate with an empty `ensembl_gene_id` got a not-assessable row (`called_under_other_identifier`) for a call in its own gene: "carries the symbol FAKE1 under the identifier ENSG99999999901, which the candidate does not list". With `ensembl_gene_id` filled the same call counted, also when the candidate's symbol differed from the table's.
- **You will want to count an expression outlier whatever its direction, or whatever the variant.** Stress runs: higher expression under a stop-gained variant is assessed, 0 (`called_not_fitting`); lower expression under a missense variant with SpliceAI 0.19 likewise, and with 0.9 it counts, because the score makes the variant a splicing candidate; a called line with no `effect_size` under a truncating variant is not assessable (`called_not_comparable`), because the call could fit.
- **You will want to read an empty `spliceai_score` as "no splice effect predicted". Do not.** It is "not scored". A splice-donor variant without a score still got evidence for from a lower-expression outlier in a stress run: `splice_donor_variant` is in `expression_down_consequences`.
- **You will want to collapse FAKE2's two expression rows into one.** One variant per RNA row is the contract, and `monogenic-evidence-integrator` counts a shared line once. Two proband samples are different lines: a gene called in both got two rows for in a stress run, which the integrator cannot see as one event. Give one proband sample per case.
- **You will want to skip the section "Called outliers that no row counts". Do not.** A gene-only candidate with a called outlier and a call that does not fit appear only there and in `n_called_not_counted`.
- **You will want to key `blood_expression.tsv` by whatever the reference uses.** An identifier outside `HGNC:` and `ENSG` is refused by blood-expression/1.0 (stress run); a valid one that matches no candidate loses the `not_expressed` reason, and the row says `not_tested`, with the warning "matches no candidate by gene_id or ensembl_gene_id" on stderr, in the report and in `result.json`. Read the warnings before the rows.
- **You will want to give the outlier table and the candidates different case identifiers.** Every candidate then comes out not assessable, and the skill warns that the table holds no proband expression line for the case. A call in a relative's sample is not the proband's either.
- **You will want to pass a table in which only the rows you care about are valid.** The whole file is validated before any row is set aside: a splicing row that breaks outliers/0.9, a mixture of genome builds, or an Ensembl identifier with a version suffix (`ENSG....7`) refuses the file (stress runs). Large tables are slow, not wrong: the 147,114 rows of a table that `rna-expression-outliers` wrote from a real fit took about two minutes here, mostly contract validation.
- **You will want to give an assessed row of value 0 the lines it looked at as sources. Do not.** contracts/README.md says such a row has "`assessable: true`, `value` 0 and no sources", and the integrator reads a sourced row as a claim; the lines go to `looked_at` only.

## Safety

- **Local-first**: no network; inputs and outputs stay on the machine.
- **Synthetic demo**: genes and identifiers are the reserved example ranges of `contracts/index.json`; no real patient data.
- **Disclaimer**: every report carries the ClawBio medical disclaimer: *ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
- **Audit trail**: every row for, against or not assessable quotes the lines it rests on, with file checksums; an assessed row of value 0 has none, and `tables/rna_links.tsv` names the lines every row looked at; reproducibility bundle with commands, environment and checksums.

## Agent Boundary

The agent chooses the input files, runs the skill and explains the report. Python decides every outcome, value and tier and checks every row. The agent must not edit rows, change a threshold outside `--config`, read an outlier table and decide by itself (above all the splicing and allelic rows the skill set aside), write or convert an outlier table by hand, or describe a not-assessable row as evidence against.

## Chaining Partners

Files only; no skill calls another (PLAN.md 5.1, 6.4).

| File | Contract | Comes from / goes to |
|---|---|---|
| `outliers.tsv` (in) | outliers/0.9 | from `rna-expression-outliers` (expression rows; `gene_id` is the Ensembl identifier). A table written by hand from DROP's results is not accepted: its splicing and allelic rows are not read |
| `candidates.tsv` (in) | candidates/1.0 | from `exomiser-prioritizer`, or written by hand; `ensembl_gene_id` filled, since the outlier table is keyed by it |
| `blood_expression.tsv` (in, optional) | blood-expression/1.0 | from `phenotype-expression-matcher` |
| `evidence.jsonl` (out) | evidence-row/1.0 | to `monogenic-evidence-integrator`, with the same `candidates.tsv` |

## Integration with Bio Orchestrator

**Trigger conditions**: a request about RNA or transcriptome support for candidate variants, or the files `outliers.tsv` (from `rna-expression-outliers`) and `candidates.tsv` given together.

**Chaining partners**: see `## Chaining Partners`.

## Maintenance

- **Review cadence**: at the promotion of `outliers` to 1.0 (this skill is released only after it), and when candidates, blood-expression or evidence-row change version.
- **Staleness signals**: a skill of the project starts to write splicing or allelic rows, or the promotion review decides that the contract refuses them (then `ACCEPTED_OUTLIER_TYPES` and the retained rules are looked at again, with the points closed as out of scope on 13 December 2026); `rna-expression-outliers` changes its `gene_id`, its cut-offs or `effect_metric`; one proband sample per case decided at promotion; a new splice-prediction threshold in the plan.
- **Deprecation**: if the integrator reads outlier tables directly, archive this skill to `skills/_deprecated/` with a note.

## Citations

- PLAN.md 5.2, skill 9, quoting [Walker 2023](https://doi.org/10.1016/j.ajhg.2023.06.002) (PMID 37352859; read on its PubMed Central page, PMC10357475, on 6 December 2026): SpliceAI 0.2 or more is a splicing candidate, 0.1 or less argues against
- PLAN.md 7.2: the RNA line's caps (strong for, moderate against, and the condition for against) and the definition of full support; PLAN.md 7.4: not assessable is never negative
- `contracts/README.md`, "RNA evidence and the tested set" (with "After the scope change of 6 December 2026"), "One limit stays" and "One observation, several rows": what this skill must write; "Provisional parts", outliers/0.9 criterion 5 and open question 12, and `contracts/CHANGELOG.md`, 13 December 2026: the user's decision that hand-written splicing and allelic tables are out of scope
- [nf-core/drop 1.0.0](https://github.com/nf-core/drop/tree/1.0.0), `nextflow_schema.json`: the cut-off names and defaults behind the read-support priors of the retained rules
