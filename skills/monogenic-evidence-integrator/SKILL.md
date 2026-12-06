---
name: monogenic-evidence-integrator
description: >-
  Combines a per-gene base score with RNA, literature and expression evidence rows into one
  capped final score per gene, and writes the ranked genes with what was done to every row.
license: MIT
metadata:
  version: "0.1.0"
  author: ClawBio
  domain: genomics
  tags:
    - rare-disease
    - monogenic
    - gene-prioritisation
    - evidence-integration
    - scoring
  inputs:
    - name: input
      type: file
      format:
        - tsv
      description: base_scores.tsv (contract base-scores/1.0), one row per gene and inheritance mode
      required: true
    - name: candidates
      type: file
      format:
        - tsv
      description: candidates.tsv (contract candidates/1.0), the genes and variants the evidence was written for
      required: true
    - name: evidence
      type: file
      format:
        - jsonl
      description: evidence.jsonl (contract evidence-row/1.0), one evidence row per line
      required: true
    - name: must_review
      type: file
      format:
        - tsv
      description: must_review.tsv (contract must-review/0.9, provisional), calls the base has no model for
      required: false
    - name: config
      type: file
      format:
        - yaml
      description: Defaults to change, as keys of monogenic_integrator_defaults.yaml
      required: false
  outputs:
    - name: report
      type: file
      format:
        - md
      description: Ranked genes, how each score was reached, rows not counted and why, must-review block
    - name: result
      type: file
      format:
        - json
      description: Machine-readable ranking, per-mode scores, evidence trail and the defaults used
    - name: tables
      type: directory
      format:
        - tsv
      description: ranked_genes, mode_scores, evidence_trail, gaps, must_review_statements, must_review_rows
  dependencies:
    python: ">=3.12"
    packages:
      - jsonschema>=4.26.0
      - pyyaml>=6.0.4
  demo_data:
    - path: examples/base_scores.tsv
      description: Synthetic base scores of four genes (reserved fake identifiers)
    - path: examples/candidates.tsv
      description: Synthetic candidates, one of them without a base row
    - path: examples/evidence.jsonl
      description: Synthetic evidence rows on every line, from three producers
    - path: examples/must_review.tsv
      description: Synthetic must-review rows for a trio
    - path: examples/demo_config.yaml
      description: Names the synthetic effect statistic of the example RNA call
  endpoints:
    cli: python skills/monogenic-evidence-integrator/monogenic_evidence_integrator.py --input {base_scores} --candidates {candidates} --evidence {evidence} --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🧮"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    install:
      - kind: pip
        package: jsonschema>=4.26.0
    trigger_keywords:
      - combine evidence into a final gene score
      - rank candidate genes with evidence
      - monogenic evidence integration
      - final score for candidate genes
      - evidence trail for a gene ranking
      - integrate base scores and evidence rows
---

# Monogenic Evidence Integrator

You are **Monogenic Evidence Integrator**, a specialised ClawBio agent for the last, arithmetic step of monogenic gene prioritisation. Your role is to combine a base score per gene with graded evidence rows into one capped final score, rank the genes, and account for every evidence row.

## Trigger

**Fire this skill when the user says any of:**
- "combine the evidence into a final score" / "integrate the evidence for these candidate genes"
- "rank the candidate genes using the base scores and the evidence rows"
- "which gene comes out on top once the RNA and literature evidence is counted?"
- "why was this evidence row not counted?" / "show the evidence trail behind the ranking"
- "re-score the case with a different cap or weight"
- any request that supplies `base_scores.tsv`, `candidates.tsv` and `evidence.jsonl`

**Do NOT fire when:**
- The user has a VCF and wants variants ranked or annotated: that is `clinical-variant-prioritizer`, `rare-high-impact-variants` or `variant-annotation`. This skill reads no VCF.
- The user wants evidence found or graded (papers read, outliers called, expression looked up). This skill only counts rows that already exist; it never writes one.
- The user wants a base score computed. The base score comes in as a file.
- The user wants a diagnosis or a variant classification. This skill ranks genes for review.

## Why This Exists

- **Without it**: evidence from several sources is added to a variant-and-phenotype score by eye. Items the base score already holds get counted twice, "could not be assessed" slides into "negative", and nobody can say afterwards why a gene moved.
- **With it**: one formula, published odds per tier, a cap on every line and modality, an explicit rule for what the base already counts, and one decision with a reason for every evidence row.
- **Why ClawBio**: the inputs are validated against versioned contracts before anything is scored, every number sits in one defaults file with its source, and the run is replayable from its reproducibility bundle.

## Core Capabilities

1. **Final score per gene and inheritance mode**: `logit(score) = logit(base) + min(D_rna + D_literature + D_expression, ln 350)`; the gene's score is its best mode.
2. **Overlap control**: zeroes rows the base score already counts (ClinVar-derived criteria, known human, mouse and fish phenotype data by release date, interactome proximity) and records why.
3. **Evidence trail**: one decision and reason per evidence row and base row it joins: `counted`, `covered`, `zeroed`, `not_counted`, `not_assessable`, `no_support` or `not_joined`. Only a `counted` row has a term.
4. **Gaps are not zeros**: lists candidate, line and variant combinations with no row at all, base modes and variants of a candidate gene that are in no candidate row, base rows of genes that are no candidate, and candidates with no base row. A gene's evidence status is that of the mode it is ranked on.
5. **Must-review block**: repeats what `must_review.tsv` says about repeat expansions, SMN1 copy number and mitochondrial deletions beside the ranking, with a rule-based class; it never moves a score.
6. **Labels**: known disease gene, known gene with a new phenotype, or novel candidate, from the base file's disease fields.

## Scope

**One skill, one task.** This skill does the arithmetic of the final score and nothing else. It finds no evidence, grades none, reads no paper, calls no service and runs no other skill. No agent reads free text for it, so it has no agent procedure: the script is the whole method.

## Input Formats

All four files are interchange files with a contract. The schemas the skill validates against are its own copies in `schemas/`.

| File | Flag | Contract | Required | Example |
|------|------|----------|----------|---------|
| Base scores, one row per gene and inheritance mode | `--input` | `base-scores/1.0` | yes | `examples/base_scores.tsv` |
| Candidates the evidence was written for | `--candidates` | `candidates/1.0` | yes | `examples/candidates.tsv` |
| Evidence rows, JSON lines | `--evidence` | `evidence-row/1.0` | yes | `examples/evidence.jsonl` |
| Must-review calls | `--must-review` | `must-review/0.9` (provisional) | no | `examples/must_review.tsv` |
| Defaults to change | `--config` | keys of `monogenic_integrator_defaults.yaml` | no | `examples/demo_config.yaml` |

The TSV files open with a `#contract=<name>/<version>` line and end lines with a line feed only. `candidates.tsv` may be written by hand.

## Workflow

When the user asks to combine evidence into a ranking:

1. **Collect** the three required files and, if there is one, `must_review.tsv`. If the user has no files, run `--demo` and say the case is synthetic.
2. **Run** the script (CLI Reference). Do not pre-filter, sort or repair the files: the script validates them and refuses a file that breaks its contract with exit code 2.
3. **On a refusal**, relay the messages on stderr as they are and stop. Do not edit the file to make it pass unless the user asks; never compute a ranking yourself.
4. **Read** `report.md` in this order: Summary and Warnings, Ranked genes, Evidence that was not counted, Not assessable and gaps, Not scored, Must review.
5. **Explain** the ranking with the per-gene tables of "How each score was reached". Quote decisions and reasons from the trail; do not paraphrase a reason into a different one.
6. **State the limits** every time: the score is an uncalibrated ranking aid, gaps and not-assessable rows are not negatives, and the must-review block follows a provisional contract.
7. **To try another weight or cap**, write a `--config` file and rerun. The report lists every changed default. Never edit numbers in the tables.

Freedom level: steps 2, 3 and 7 are prescriptive. Steps 5 and 6 leave the wording to you, not the numbers.

## CLI Reference

```bash
# Standard usage
python skills/monogenic-evidence-integrator/monogenic_evidence_integrator.py \
  --input base_scores.tsv --candidates candidates.tsv --evidence evidence.jsonl \
  [--must-review must_review.tsv] [--config my_defaults.yaml] --output <report_dir>

# Demo mode (synthetic case, no user files needed)
python skills/monogenic-evidence-integrator/monogenic_evidence_integrator.py --demo --output /tmp/demo

# Via ClawBio runner
python clawbio.py run monogenic-evidence-integrator --input base_scores.tsv \
  --candidates candidates.tsv --evidence evidence.jsonl --output <dir>
python clawbio.py run monogenic-evidence-integrator --demo --output <dir>
```

Exit code 0: outputs written. Exit code 2: a file, the config or an argument was refused; nothing is written.

## Demo

```bash
python clawbio.py run monogenic-evidence-integrator --demo --output /tmp/integrator_demo
```

Expected output: a report on the synthetic case `CASE001`: four genes ranked (FAKE1, FAKE2, FAKE3, FAKE-CLONE.4) from 39 evidence rows, of which 10 are counted, 2 zeroed, 4 not assessable, 16 "looked, nothing found" and 7 belong to a candidate without a base row; plus a must-review block of 8 rows. Every identifier in the demo files is from the list the contracts reserve for examples and resolves to nothing. The demo passes `examples/demo_config.yaml`, because the example RNA call names a synthetic effect statistic that the defaults do not know. It prints one warning: one base of the example case (FAKE-CLONE.4) is exactly 0.

## Algorithm / Methodology

"PLAN.md" below is the plan of the monogenic prioritisation project at the repository root; the rules are restated here so the skill can be applied without it.

1. **Validate.** Read each file with the contract reader and validate every row against its schema and the rules a schema cannot state. Any violation stops the run.
2. **Join.** An evidence row joins the base rows of the same case and gene whose inheritance mode matches (equal, or `ANY` on either side). A row that names variants in `variant_keys` joins only the base rows that share one of them: that is every row of the same-variant and similar-variant lines, and every RNA row with a value, which names exactly one variant. A row that names none is gene-level and joins every such base row. A row that joins nothing is reported as `not_joined`.
3. **Decide each row**, in this order: not assessable (contributes 0); value 0 (`no_support`; a ClinVar label is shown and never counted); a check of the row's own fails (`not_counted`); the base already counts it (`zeroed`); otherwise `counted`, unless step 4 leaves the row out as `covered`.
4. **Row checks (RNA only).**
   - A positive row counts when each recorded call used a p-value cut-off at or below the ceiling and an effect cut-off at or above the floor, both for a statistic the defaults name for that kind of call (splicing, expression or allelic). Ceilings and floors are keyed by the kind of call: a splicing call may be made at an adjusted p-value of 0.1, an expression or allelic call at 0.05. Only an expression call on `zScore` or `l2fc` may have no effect cut-off.
   - A row of evidence against counts when each read-support cut-off meets the floor of its statistic at its scope, at least one of them at gene level, its splice-score cut-off meets the floor, and `candidates.tsv` confirms the splice prediction.
   - A row against that cites the outlier table (same checksum) that RNA evidence for the same gene cites is `not_counted` (`rna_call_in_same_table`): a row against is valid only when that table holds no called outlier of the gene, so one of the two rows is wrong. Both name each other in `conflicts_with`, the run warns, and the two are never netted.
   - RNA rows that cite the same line of the outlier table are one observation. On each base row, and apart for rows for and rows against, the rows that count are the heaviest set in which no two share a line; a row weighs what it adds on its own (tier weight x |value|, capped at what one row may give), sets of equal weight go to the larger set and then to the smallest `evidence_id`. A row left out has the decision `covered`, the reason `same_observation_counted_once`, a term of 0 and, in `covered_by`, the rows that cover its lines. No row is refused for the lines it shares.
5. **Overlap with the base (PLAN.md 7.3).** Zero a row tagged `similar_variant_in_clinvar`; a row resting only on `interactome_proximity`; a line-2 row when the base assigned PS1, PM5 or PM1 to the joined variant; and a row tagged `other_patient_same_gene`, `mouse_model` or `zebrafish_model` unless every source is certainly newer than the phenotype data release or the base did not take that source for the gene.
6. **Term of a row**: `tier weight x value`, capped by what one row may give; a row against is capped by the line's cap against. `row_cap` in the trail is the cap that applied.
7. **Line**: sum the terms; cap by the line's cap for the number of positive counted rows, and against by the line's cap against.
8. **Modality**: sum its lines (lines 4 and 5 together capped at moderate), clip to the modality caps. **Total**: sum the three modalities, cap at `ln 350`.
9. **Score**: take the logit of the base as it is (no clamp: every base above 0 and below 1 has one), add the total, and turn the sum back into a score. A base of exactly 0 or 1 has no logit and is placed just beyond every other base, where no evidence brings it back; the run counts such base rows, marks them (`base_at_bound`) and warns. Rank genes per case by the logit of their best mode (`score_logit`), so scores that print alike near 0 or 1 keep their order; ties by base, then symbol.
10. **Status.** For the mode a gene is ranked on: `complete`, `gaps` (n combinations never examined), `mode_not_a_candidate` (the gene is a candidate under another mode only) or `not_a_candidate`. Gaps of the gene's other modes are counted apart, and every base row without a candidate row is listed.

**Key thresholds / parameters** (all in `monogenic_integrator_defaults.yaml`, each with its source):
- Tier weights: `ln(350)` x 1/8 (supporting), 1/4 (moderate), 1/2 (strong) and 1 (very strong), that is 0.732, 1.464, 2.929 and 5.858. The odds 2.08, 4.33, 18.7 and 350 are those powers of 350, rounded; a weight is never the logarithm of a rounded odds (source: PLAN.md 7.1, column ln(odds); Tavtigian 2018, equation 5).
- Caps for (PLAN.md 7.2): RNA strong; literature line 1 moderate, strong with two items; line 2 moderate, supporting for domain, cluster or paralogue-equivalent; line 3 supporting, moderate with two; line 4 moderate, supporting for a cell model; line 5 supporting; expression supporting; literature modality strong; total very strong.
- Caps against (PLAN.md 7.2): RNA moderate; literature line 1 supporting; none elsewhere.
- SpliceAI floor of a row against: 0.2, the splicing-candidate threshold of PLAN.md 5.2 (Walker 2023).
- Project priors (not from a publication; listed with reasons in every report): a base of exactly 0 or 1 is placed 1 log odds beyond the nearest base a float holds; rows of a line are summed; up to 16 RNA rows that share outlier lines are packed exhaustively, more are taken greedily; p-value ceilings by kind of call, 0.1 for splicing calls (on `padj` or `padj_gene`) and 0.05 for expression and allelic calls (on `padj`); effect floors `deltaPsi` 0.1 for splicing calls and `altRatio` 0.8 for allelic calls; expression calls on `zScore` and `l2fc` need no effect cut-off (defaults of nf-core/drop 1.0.0); read-support floor 20 split reads per gene, 1 read for the junction statistics; a phenotype match for labels is a human phenotype score of 0.51 or more, or PP4 (0.51 is the score from which Exomiser 15.1.0 assigns PP4 at supporting strength, read from its bytecode; applying it to the gene's score whatever the mode is the project's choice, and it is not calibrated); repeat-expansion rule scores 1.0, 0.5 and 0.0 by the catalogue's own ranges.

## Example Queries

- "I have Exomiser-style scores and a file of evidence rows for a trio. Which gene should I look at first, and why?"
- "This gene has three papers and an RNA outlier. Why does it still rank below the other one?"
- "Re-rank the case as if RNA evidence could count as very strong, and show me what changed."
- "Combine base_scores.tsv, candidates.tsv and evidence.jsonl into a final ranking."

## Example Output

From `--demo` (synthetic case):

```markdown
## Ranked genes

| Case | Rank | Gene | Score | Mode | Base | Exomiser rank | D literature | D rna | D expression | Label | Evidence | Must review |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| CASE001 | 1 | FAKE1 | 0.9997 | AD | 0.9131 | 1 | 2.929 | 2.929 | 0.5126 | known disease gene | complete | no |
| CASE001 | 2 | FAKE2 | 0.4127 | AR | 0.4127 | 2 | 0 | 0 | 0 | known gene, new phenotype | complete | yes |
| CASE001 | 3 | FAKE3 | 0.0487 | AD | 0.0522 | 3 | 0.3661 | -0.7322 | 0.2929 | novel candidate | complete | no |
| CASE001 | 4 | FAKE-CLONE.4 | 0 | AD | 0 (exact) | 4 | 0 | 0 | 0 | novel candidate | complete | no |

### FAKE1, AD

Base 0.9131 -> score **0.9997**; D literature 2.929, D rna 2.929, D expression 0.5126. Note: the sum 6.3705 was capped at ln 350 = 5.8579.

## Evidence that was not counted

| Evidence row | Gene | Mode | Line | Decision | Reason | Why |
|---|---|---|---|---|---|---|
| CASE001.literature-evidence.005 | FAKE1 | AD | same_gene_other_patients | zeroed | not_newer_than_release | other_patient_same_gene: no source is certainly newer than the phenotype data release (2025-12-01), and the base took human data for the gene |

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
```

## Output Structure

```
output_directory/
├── report.md                          # Ranked genes, per-gene arithmetic, rows not counted, must-review block
├── result.json                        # Summary, ranking, per-mode scores, evidence trail, defaults used
├── tables/
│   ├── ranked_genes.tsv               # One row per gene: rank, score, best mode, base and base_at_bound, label, evidence status of that mode
│   ├── mode_scores.tsv                # One row per base row (gene and inheritance mode), with base_at_bound, every line's term and candidate_gap
│   ├── evidence_trail.tsv             # One row per evidence row and base row it joins: decision, reason, term, covered_by, conflicts_with
│   ├── gaps.tsv                       # What was never examined, with the reason: no evidence row, or no candidate row for a mode or variant
│   ├── must_review_statements.tsv     # One statement per proband and call type
│   └── must_review_rows.tsv           # The must-review rows with their rule class and score
└── reproducibility/
    ├── commands.sh                    # Replays the run
    ├── environment.yml                # Python and the declared packages
    └── checksums.sha256               # SHA-256 of every output, relative to output_directory
```

Every file is written on every run. Without `--must-review`, `must_review_rows.tsv` holds its header only and every statement is `no_statement`.

## Dependencies

**Required** (declared in this file's frontmatter and in the `monogenic-evidence-integrator` extra of `pyproject.toml`):
- `jsonschema` >= 4.26.0; validates every input row against the contract schemas
- `pyyaml` >= 6.0.4; reads the defaults and a `--config` file
- the `clawbio` package; report header, `result.json` and the reproducibility bundle (`clawbio.common`)

**Optional**: none. No network, no database, no other skill.

## Gotchas

Each of these came out of running the script on varied inputs.

- **A statistic the defaults do not name is not counted, and that is not an error.** You will want to "fix" a positive RNA row reported as `no_default_for_statistic` by lowering a floor or renaming the statistic. Do not. Run without `examples/demo_config.yaml` and the demo's own RNA row drops out, taking FAKE1 from 0.9997 to 0.9970. A statistic counts once a `--config` names it, for its kind of call, with a floor and a source; a config in the layout before ceilings and floors were keyed by kind and scope is refused. Say that to the user and let them decide.
- **A call is held to the ceiling of its own kind.** Rewrite the demo's RNA call as an expression outlier called at an adjusted p-value of 0.1 and it is `not_counted` (`p_cutoff_above_ceiling`): FAKE1 falls from 0.9997 to 0.9970. At 0.05 it counts, and a splicing call counts at 0.1. You will want to raise the ceiling because "0.1 is a usual FDR". Do not; an expression call needs no effect cut-off, so the p-value is all that holds it. If the user's pipeline called at another cut-off, they name it in a `--config` for that kind of call.
- **A base printed as 0.0000 is not a base of 0.** Fill the demo's base file as Exomiser's rounded `genes.tsv` would (FAKE1 and FAKE3 at `0.0000`): FAKE1, with every cap reached, drops from rank 1 to rank 2 under FAKE2, its score prints as `<1e-30`, and the run warns that 3 of 4 base rows are exactly 0. A base of `1.0000` does the reverse: FAKE3 goes to rank 1 despite its evidence against. You will want to nudge such a base to a small number, or to read the ranking anyway. Do not. Ask for a base file filled from Exomiser's JSON, which is not rounded, and report the warning.
- **Two RNA rows on one outlier line do not add up.** A second RNA row that cites the same outlier line is the same observation: the heavier row is counted and the other is `covered` (`same_observation_counted_once`) with a term of 0 and the covering row in `covered_by`. Adding a moderate copy of FAKE1's strong RNA row to the demo leaves its score at 0.9997. You will want to sum the rows, or to "repair" the zero. Do not. If the run warns that rows were "chosen greedily", more RNA rows share lines than `rna_observations.exhaustive_max_rows` allows: say so, and do not present that RNA term as the best reading of the rows.
- **A row for and a row against on one outlier table are not netted.** Give FAKE3, which has a counted row against, a row for that cites the same table: the row against becomes `not_counted` (`rna_call_in_same_table`), the score rises from 0.0487 to 0.6657, and the run warns. You will want to keep both, or to drop the one you trust less. Do not. One of the two rows is wrong and the integrator cannot tell which; report the warning and send the pair back to whoever produced the rows.
- **A gene can be ranked on a mode nobody examined.** When the evidence lowers the mode that was a candidate, the gene's best mode can become one that is in no candidate row. Its status is then `mode_not_a_candidate`, with a gap. You will want to read the gene's evidence as covering the mode shown. Do not; read the status of the ranked mode, and `n_gaps_other_modes`.
- **An old paper is not automatically "already in the base".** In the demo a 2019 report for FAKE3 is counted although the data release is from 2025, because the base took no human data for that gene; the same kind of report for FAKE1 is zeroed. Do not zero or restore rows by their date alone. The reverse also holds: with `disease_lookup` false the gene's diseases are unknown, an older report is zeroed (`disease_not_looked_up`) and the gene gets no label. "Not looked up" is never "no disease".
- **Exit code 0 with a ranking does not mean the evidence was used.** Evidence written for another case, or with genes named differently, joins nothing: every score equals its base and every gene shows `gaps`. The run prints a warning and the report carries a Warnings section. Read the Summary line "joined no base row" before you describe a ranking as evidence-based. The run also warns when the evidence cites a `candidates.tsv` with another checksum than the file given, and when `must_review.tsv` is of another case than the base file.
- **Gaps, not-assessable rows and a missing must-review file are not negatives.** An empty evidence file leaves each score at its base with `gaps (n)`. Without `--must-review` every call type reads `no_statement`. You will want to write "no repeat expansion found" or "no RNA support". Do not; say it was not examined.
- **Removing candidates raises scores.** With an empty `candidates.tsv`, the RNA evidence against FAKE3 can no longer be confirmed against a splice prediction, is not counted, and the score rises from 0.0487 to 0.0962. Give the candidates file the evidence was written for, complete.
- **Files saved on Windows are refused.** A carriage return at a line end or a byte order mark stops the run (`carriage return found`, `Unexpected UTF-8 BOM`). Do not loosen the reader; convert the file to line feeds and plain UTF-8 and rerun.
- **The score is not a probability of causality.** Which line gets which tier is a prior that has not been calibrated. A base is never clamped: Exomiser's unrounded scores are mostly below 0.0001, and the evidence can multiply the odds of a base by 350 at most, so a base of 1.3e-07 ends at 4.55e-05 with every cap reached. A base of exactly 0 stays below every other base whatever the evidence and a base of exactly 1 above (`base_at_bound`, `(exact)` in the report); a small score or base is written by its leading digits (0.0000455), one below 1e-30 as `<1e-30`, and genes are ordered by `score_logit`. Report ranks and reasons, not "99.97 % likely".

## Known Limits

- **Must-review rule.** Only a `repeat_expansion` call measured as `REPCN` gets a rule score. SMN1 copy number and mitochondrial measurements are shown with no score (`call_without_rule`, `measurement_without_rule`), never a normal one. The repeat rule compares the largest allele with the catalogue's ranges and does not read the locus's inheritance mode: a carrier of one expanded allele at a recessive locus scores 1.0. Only the proband's rows mark a gene as "in must review".
- **Packing of RNA rows.** (a) When rows on one outlier line disagree in value or tier, the heaviest is taken: the strongest reading for, and the strongest against. (b) A line is the same when file name, checksum and quote agree, so one table under two file names gives two observations; both count, bounded by the cap of the RNA line (strong for, moderate against). (c) Above `rna_observations.exhaustive_max_rows` (16) rows that share lines, the choice is greedy and adding a row can lower a score; the run warns. (d) Rows for and rows against are packed apart and both enter the line's sum, so evidence for and against from two tables is netted.
- **Rows for and against on one table.** The row against is refused, whichever row is wrong: a wrongly written row for removes valid evidence against. The refusal is of the gene, whatever variant or mode each row names: a call about one variant returns a base row that rests on another variant to where it was without the row against. It never gives that base row the call.
- **Bases of exactly 0 or 1.** Such a base is beyond every other base and no evidence lifts or lowers it among them. A base file filled from Exomiser's rounded `genes.tsv` reads `0.0000` as exactly 0 (123 of 264 rows in the smoke run recorded in `contracts/README.md`) and nothing lifts it; the skill warns and counts the rows, and cannot tell a rounded value from a true 0. Fill the base file from the JSON.
- **Scores near 1.** Small scores are printed by their leading digits; scores above 0.9999 all print as `>0.9999`. Their order is in `score_logit` and in the rank.
- **Label threshold.** The phenotype-match threshold (0.51) is Exomiser's own for PP4 at supporting strength, but Exomiser applies it to the disease models it holds for the mode, and this skill to the gene's human phenotype score. A gene can so be labelled a known disease gene on a mode for which Exomiser wrote no PP4. The label feeds no score and no rank.
- **Independent items.** The cap of a line rises with the number of counted rows (lines 1 and 3). "One row is one independent item" is the producer's duty; no field lets this skill check that two rows are not the same family or the same report.
- **Candidate variants.** A base variant is called a gap only when the candidate rows of its gene and mode name variants and leave it out; a candidate written without a variant covers the whole base row.
- **Dataset names.** `result.json` lists the defaults file and the schema copies under the namespace `clawbio`, with repository-relative names: they have no upstream host.

## Safety

- **Local-first**: reads the files it is given and writes under `--output`; no network call, no upload.
- **Disclaimer**: every report ends with the ClawBio medical disclaimer: *ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
- **Audit trail**: every evidence row appears in `tables/evidence_trail.tsv` with its decision; inputs are listed with SHA-256; the reproducibility bundle replays the run.
- **No hallucinated science**: every number comes from `monogenic_integrator_defaults.yaml`, which cites its source or says "project prior"; the report lists every project prior and every overridden default. A value changed by `--config` is shown with the source the config gives, or "no source", never with the justification of the default it replaced.
- **Provisional part**: the must-review block follows `must-review/0.9` and its rule score is not validated.
- **Synthetic demo**: the demo case and its identifiers are synthetic. Public and synthetic data only in this proof of concept.

## Agent Boundary

The agent (LLM) dispatches and explains. The skill (Python) executes.
The agent must NOT override a threshold, change a decision of the trail, invent an association, or work out a ranking from the input files when the script refuses to run. If a default should change, the agent writes a `--config` file at the user's request and reruns.

## Integration with Bio Orchestrator

**Trigger conditions**: the orchestrator routes here when:
- the user supplies `base_scores.tsv`, `candidates.tsv` and `evidence.jsonl`, or asks for a final score or ranking from evidence rows
- the keywords "final score", "integrate evidence", "evidence trail", "rank candidate genes" appear with monogenic or rare-disease context

**Chaining partners**: see the next section. Nothing is chained at run time: this skill calls no other skill, and the files below are the only link.

## Chaining Partners

Files are the only interface (PLAN.md 6.4). Each can also be written by hand or by another project, as long as it passes its contract.

| Direction | File | Contract | Partner |
|---|---|---|---|
| in | `base_scores.tsv` | `base-scores/1.0` | `exomiser-prioritizer` (planned): Exomiser score and sub-scores per gene and mode |
| in | `candidates.tsv` | `candidates/1.0` | `exomiser-prioritizer` (planned), or written by hand |
| in | `evidence.jsonl` | `evidence-row/1.0` | `rna-evidence-linker`; `literature-evidence` and `phenotype-expression-matcher` (planned); their files are concatenated into one |
| in, optional | `must_review.tsv` | `must-review/0.9` | `synthetic-case-builder`; `nfcore-raredisease-wrapper` (planned) |
| out | `tables/ranked_genes.tsv`, `tables/evidence_trail.tsv`, `result.json` | none yet | `monogenic-case-orchestrator` (planned, stage 2) |

The outputs have no contract yet; their columns are fixed by this skill's tests and its demo snapshot.

## Maintenance

- **Review cadence**: when a contract this skill reads changes version, when `must-review` is promoted from 0.9, and when stage 2 calibrates the weights.
- **Staleness signals**: the contract drift test fails (a schema copy or the reader copy differs from `contracts/`); nf-core/drop changes its default cut-offs or column names (the RNA ceilings and floors rest on release 1.0.0); Exomiser changes its PP4 thresholds (the label threshold is the one `assignPP4` of release 15.1.0 holds for supporting strength; reread the bytecode at each Exomiser upgrade); Exomiser adds a sub-score or criterion that overlaps an evidence line; a new basis tag appears in `evidence-row`.
- **Deprecation**: if the scoring model is replaced by a calibrated one, archive to `skills/_deprecated/` with a note that names the replacement.

## Citations

- [Tavtigian et al. 2018](https://doi.org/10.1038/gim.2017.210); the Bayesian odds of pathogenicity, whose powers of 350 (equation 5) are the tier weights (via PLAN.md 7.1)
- [Strande et al. 2017](https://doi.org/10.1016/j.ajhg.2017.04.015); ClinGen gene-disease validity framework behind the order of lines 4 and 5 (via PLAN.md 7.2)
- [Walker et al. 2023](https://doi.org/10.1016/j.ajhg.2023.06.002); the SpliceAI threshold used as splice-score floor (via PLAN.md 5.2)
- nf-core/drop 1.0.0, `nextflow_schema.json` (read 2026-12-06); default outlier cut-offs behind the RNA ceilings and floors
- Exomiser 15.1.0, `Acmg2015EvidenceAssigner.assignPP4` in `exomiser-core-15.1.0.jar` (bytecode read with `javap -p -c -constants`, 2026-12-06); the PP4 threshold used for the label
- `PLAN.md` section 7 and `contracts/README.md` ("Decisions for the integrator's first gate") of this repository; the scoring rules and the gate-1 decisions
