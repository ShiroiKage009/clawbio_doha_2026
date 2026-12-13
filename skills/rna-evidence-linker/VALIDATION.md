# Validation: rna-evidence-linker

## Level 2 (PLAN.md 9.2)

Criterion, from PLAN.md section 9.2, row 9:

> The three rule cases: outlier with a fitting variant; expressed gene, predicted splice
> variant, no outlier; gene not expressed in blood.

This record is of version 0.1.2. The user decided on 13 December 2026 that a splicing or
allelic outlier table written by hand is out of scope: "not an accepted input, and RNA
evidence against a gene cannot come from one" (contracts/README.md, "RNA evidence and the
tested set" and "Provisional parts", outliers/0.9 criterion 5; contracts/CHANGELOG.md, 13
December 2026, answer 4). The project's only writer of `outliers.tsv`,
`rna-expression-outliers`, writes expression rows. Version 0.1.2 enforces the decision:
it reads the expression rows of a table and no other, counts the rest in its report, and
writes no row against.

What that does to the criterion. The first and third rule cases stand. The second,
"expressed gene, predicted splice variant, no outlier", was evidence against in 0.1.1,
from an uncalled splicing line with reads at the variant. No file of this project holds
such a line, so the case now comes out **not assessable** (`not_tested`), never negative:
"In this project RNA therefore supports a gene or is silent" (contracts/README.md).
Whether row 9 of PLAN.md 9.2 should say so is the main session's to decide; the plan is
not edited from here.

The skill is not released before `outliers` reaches 1.0 (contracts/README.md,
"Provisional contracts and releases"); gate 2 runs this again on the merged code. The
records of 0.1.0 (72 cases) and 0.1.1 (168 cases, 24 rows against, one row against on the
real DROP layout with a synthetic gene count; `/data/runs/rel-level2-r3/`) are in this
file's history.

### The decision: ignore, not refuse

The task left two ways to enforce the exclusion: refuse a table that carries splicing or
allelic rows, or ignore such rows with a visible note. Version 0.1.2 ignores them, at the
file boundary, by `outlier_type` alone.

- **It makes the claim testable for rows of any values.** The evidence is a function of
  the expression rows only. A property test adds contract-valid splicing and allelic rows
  of any content to a table and requires the same evidence rows; the level-2 run requires
  it of 672 such lines.
- **A refusal cannot do that.** A refusal that spares "harmless" rows must read their
  values to sort them, which is what the decision rules out. A refusal of the whole table
  lets one such row for one gene remove the expression evidence of every other gene, and
  a score moves. The way past a refusal is to delete the rows by hand, which gives what
  ignoring gives and leaves no record that the table was not from the project's writer.
- **Not assessable is never negative.** A gene with only such rows gets `not_tested`,
  value 0.

Three places enforce it: `read_lines` in `rna_evidence_linker.py` sets the rows aside
before any rule runs; `build_rows` refuses any evidence row that would cite a line of a
kind that is not read; and the kinds read are a constant (`ACCEPTED_OUTLIER_TYPES`), in no
defaults entry, `--config` setting or flag. The rules and thresholds for splicing and
allelic lines are unchanged in `rel_rules.py` and `rel_defaults.json`, because
outliers/0.9 still defines those rows; the tests run them below the gate.

### Inputs

`validation/rel_level2.py` builds two synthetic sets from seed 20261206 and can read two
real outputs where they are. Genes of the synthetic sets are the reserved example
identifiers. The expected splice threshold (0.2) is written in the script and compared
with the defaults, so a changed default cannot move the expected outcomes with it; the
kinds read and not read are written in the script too, not taken from the skill.

1. **Accepted set** (the criterion): 132 cases, twelve of each scenario, expression rows
   only, in the layout `rna-expression-outliers` writes (`gene_id` the Ensembl identifier,
   `padj_used` `padj`, `padj_cutoff` 0.05, no `effect_cutoff`, `effect_metric` `zScore`).
   Every case also holds two distractor lines: a called outlier of the proband in another
   gene, and a called outlier of the proband's mother in the candidate's gene.

   | Scenario | Built as | Expected row |
   |---|---|---|
   | `fit_expression` | A called lower-expression outlier (z from -2 to -12) under a truncating variant; blood status drawn from expressed, unknown, not expressed, no line | positive, `called_expression`, 1, moderate |
   | `fit_expression_splice_candidate` | The same outlier under a splicing candidate (SpliceAI exactly 0.2 or drawn from 0.2 to 1; splice-region, intron or synonymous consequence); any blood status | positive, `called_expression`, 1, moderate |
   | `predicted_no_outlier` | Expressed in blood; the gene's expression tested and not called; a splicing candidate | not assessable, `not_tested` |
   | `not_expressed` | As above, blood status not expressed | not assessable, `not_expressed` |
   | `control_no_reference` | As `predicted_no_outlier`, blood status unknown or no blood line | not assessable, `not_tested` |
   | `control_wrong_direction` | A called higher-expression outlier under a truncating variant | assessed, 0, `called_not_fitting` |
   | `control_missense_call` | A called outlier, either direction, under a missense variant with SpliceAI empty, 0, 0.1 or 0.19 | assessed, 0, `called_not_fitting` |
   | `control_no_effect_size` | A called line without `effect_size` under a truncating variant | not assessable, `called_not_comparable` |
   | `control_not_in_table` | No line of the proband for the gene; a splicing candidate | not assessable, `not_tested` |
   | `control_relative_only` | The proband's line uncalled, the mother's called; a truncating variant | not assessable, `not_tested` |
   | `control_other_identifier` | A called line keyed by the Ensembl identifier; the candidate has no `ensembl_gene_id` | not assessable, `called_under_other_identifier` |

2. **Hand-written set**: the 168 cases that validated 0.1.1, built by the same draws
   (the three input files have the checksums of the 0.1.1 record). Fourteen scenarios on
   splicing lines: 672 splicing lines, 396 of them called, and 48 expression lines. It
   stands for the excluded input. The skill is run on the table and on the same table
   without its splicing lines. Expected, from the decision: the two runs write the same
   rows (the checksum of the outlier file apart); `fit_expression` keeps its row for; every
   other case is not assessable, `not_expressed` where the blood status says so and
   `not_tested` otherwise; no row is against; no splicing line is cited or looked at; the
   report counts 672 rows not read, 396 called.

3. **Real DROP layout** (`--drop-results`): the tables of sample HG00106 from the
   nf-core/drop 1.0.0 `test` profile run on this machine
   (`/data/runs/smoke-drop/results/processed_results`, hg19, read where they are and not
   copied), converted to outliers/0.9 with the pipeline's default cut-offs read from its
   `nextflow_schema.json` at tag 1.0.0. The conversion is the script's, so the table is a
   hand conversion of DROP's results: the excluded kind of input, in a real layout.
   Candidates have REF written `N` because no hg19 reference was read; blood statuses are
   synthetic. Two runs: the tables as they are, and with a synthetic `gene_split_reads` of
   500 on every splicing line and splicing candidates 10 bases into the junctions with the
   most reads, among them the junction that gave 0.1.1 its one row against. Expected in
   both: every candidate not assessable, no row against, all 165 splicing and 25 allelic
   lines counted as not read.

4. **A table of `rna-expression-outliers`** (`--skill8-outliers`):
   `/data/runs/reo-level2/output_gtf/outliers.tsv`, which skill 8 (0.1.0) wrote from a real
   OUTRIDER fit in its own level-2 run, read where it is. Candidates are synthetic, keyed
   by the Ensembl identifier the table carries, with a placeholder variant under a
   stop-gained consequence: each gene called in the proband; one gene called in another
   sample only; and a reserved example identifier the table cannot hold. Expected, from
   the lines: evidence for where the proband's call is lower expression, and not assessable
   for the other two.

### Command

Run from the repository root, into an empty folder outside the repository:

```bash
uv run python skills/rna-evidence-linker/validation/rel_level2.py --output /data/work/rel-level2-r4 \
  --drop-results /data/runs/smoke-drop/results/processed_results --drop-sample HG00106 \
  --drop-schema /data/containers/nextflow/assets/.repos/nf-core/drop/clones/20388350d242746f8e799b28c3ae80421627b077/nextflow_schema.json \
  --skill8-outliers /data/runs/reo-level2/output_gtf/outliers.tsv
```

`--drop-schema` is the `nextflow_schema.json` of the pipeline revision Nextflow pulled:
`$NXF_ASSETS/.repos/nf-core/drop/clones/<commit>/nextflow_schema.json`, where `<commit>`
is the commit that tag `1.0.0` names in `$NXF_ASSETS/.repos/nf-core/drop/bare/packed-refs`
(here `20388350d242746f8e799b28c3ae80421627b077`, with `NXF_ASSETS`
`/data/containers/nextflow/assets`).

Without the `--drop-*` and `--skill8-outliers` options it runs the two synthetic sets
only, in about ten seconds. With them it took about two and a half minutes here, nearly
all of it contract validation of the 147,114 lines of the skill-8 table; 3.8 MB of output.
The script runs the skill's CLI, compares every row's outcome, reason, value and tier with
the expected ones, checks that two runs on the accepted set are byte-identical, that no
row is against, that no not-assessable row has a value or a tier, that every counted row
carries the tag `rna_expression_outlier` and no other, that no line of a kind that is not
read is cited or looked at, and that the counts of rows not read equal the lines built;
it runs `check_file_sources` again on the rows with the skill's own schemas. It exits 0 on
PASS.

### Result (13 December 2026, version 0.1.2)

Run on branch `skill/rna-evidence-linker-012` at commit `ef8435ec`. Python 3.12.16 and
jsonschema 4.26.0 from `uv.lock`. Output and `level2_summary.json` (sha256 11ca769a…) in
`/data/runs/rel-level2-r4/`, written under `/data/work` and copied in one pass.

**Accepted set.** 132 rows for 132 cases, no mismatch: 24 for, 0 against, 24 assessed
with nothing, 84 not assessable. The two runs wrote identical `evidence.jsonl`. No row
not read, and no warning about any.

| Scenario | Cases | As expected |
|---|---|---|
| `fit_expression` | 12 | 12 |
| `fit_expression_splice_candidate` | 12 | 12 |
| `predicted_no_outlier` | 12 | 12 |
| `not_expressed` | 12 | 12 |
| `control_no_reference` | 12 | 12 |
| `control_wrong_direction` | 12 | 12 |
| `control_missense_call` | 12 | 12 |
| `control_no_effect_size` | 12 | 12 |
| `control_not_in_table` | 12 | 12 |
| `control_relative_only` | 12 | 12 |
| `control_other_identifier` | 12 | 12 |

**Hand-written set.** 168 rows for 168 cases, all fourteen scenarios 12 of 12 as the
decision gives them: 12 for (`fit_expression`), 0 against, 156 not assessable. The run on
the full table and the run on its 48 expression lines wrote the same rows. The report,
`result.json` and stderr count 672 splicing rows not read, 396 of them called. The only
kind of line cited or looked at is expression. In 0.1.1 this set gave 24 rows against and
36 rows for from splicing lines; none of them is written now. Input checksums as in the
0.1.1 record (`outliers.tsv` de13ed17…, `candidates.tsv` 3d3a2632…,
`blood_expression.tsv` 67fed13f…).

**Real DROP layout.** The conversion gave 345 lines for HG00106 (165 splicing, 155
expression, 25 allelic), all mapped to an identifier, all valid under outliers/0.9, none
called at the default cut-offs. In both runs the 165 splicing and 25 allelic lines were
counted as not read and no row is against.

| Run | Candidate (junction, reads `counts` of `totalCounts`) | Row |
|---|---|---|
| As the tables are | U2AF1, SpliceAI 0.6 | not assessable, `not_tested` |
| As the tables are | U2AF1L5, SpliceAI 0.05 | not assessable, `not_tested` |
| As the tables are | AP000317.2, SpliceAI 0.6, blood not expressed | not assessable, `not_expressed` |
| `gene_split_reads` 500 | U2AF1, 21:44521543-44524424, 197 of 585 | not assessable, `not_tested` |
| `gene_split_reads` 500 | U2AF1L5, the same junction | not assessable, `not_tested` |
| `gene_split_reads` 500 | AP000317.2, 21:35446046-35475133, 10 of 206 | not assessable, `not_tested` |

The U2AF1 junction of 2,882 bases with 197 of 585 reads is the one on which 0.1.1 wrote
its row against (-0.5) once the gene count was filled in. It is silent now.

**A table of `rna-expression-outliers`.** 147,114 expression lines of 11 samples (sha256
f1b5194b…), no splicing or allelic line; read without a contract error. One gene is called
in the proband and 17 calls are in other samples.

| Candidate | Why chosen | Row |
|---|---|---|
| CLIP1 (ENSG00000130779) | the proband's one called gene, lower expression | positive, `called_expression`, 1, moderate; cites the proband's line; `call_cutoffs` padj at most 0.05, zScore, no effect cut-off |
| PARP3 (ENSG00000041880) | called in another sample only | not assessable, `not_tested` |
| FAKE1 (ENSG99999999901) | not in the table | not assessable, `not_tested` |

`check_file_sources`, run again on these rows against the real file, returned no error.

**Result: PASS.**

### Known answers and the property

In `tests/test_rna_evidence_linker.py`; the expected values of the first three come from
the decision text and the contract, not from the code.

- `test_known_answer_the_contract_examples_give_no_evidence_from_splicing_or_allelic_rows`:
  the contract's example tables hold splicing and allelic lines for FAKE1, FAKE3 and
  FAKE-CLONE.4. The decision says no evidence comes from such rows, so each of the three
  must get value 0, no tier, no tag and not assessable; no row may be negative and no
  quoted line may be of another kind than expression.
- `test_known_answer_the_hand_written_table_of_0_1_1_supports_only_through_its_expression_rows`:
  on the demo tables of 0.1.1 (`tests/fixtures/hand_table/`) only FAKE2's two rows, which
  rest on an expression line, count.
- `test_known_answer_a_table_as_skill_8_writes_it_gives_evidence_for_through_the_ensembl_identifier`:
  a row in the layout contracts/README.md states for skill 8 gives evidence for with the
  `call_cutoffs` that layout implies (padj at most 0.05, zScore, no effect cut-off).
- `test_property_no_splicing_or_allelic_row_changes_the_evidence_rows` (Hypothesis): for
  any accepted table and any contract-valid splicing and allelic rows added to it, of any
  values, role, case, gene naming and call, the evidence rows and their link records are
  the same, the checksum of the outlier file apart, and the note counts exactly the rows
  added. `test_property_a_mixed_table_reads_as_its_expression_rows` states the same from
  the other side.
- Mutation check: with `ACCEPTED_OUTLIER_TYPES` widened to the three kinds, ten tests of
  that file failed, the first two known answers and both properties among them; restored,
  all pass. The third known answer holds on either side, since its table has expression
  rows only.
- `test_contract_example_tables_give_the_rows_the_contract_states` still pins the retained
  rules against `contracts/examples/evidence.jsonl`, below the gate.

### Limits

- **The contract's example evidence shows rows this version does not write.** Lines 29
  (FAKE1, 1.0 strong, splicing), 32 (FAKE3, -0.5) and 33 (FAKE-CLONE.4, citing a splicing
  line) of `contracts/examples/evidence.jsonl` rest on splicing lines. The examples are
  regenerated at the `outliers` promotion (criterion 5); nothing in `contracts/` was
  changed here.
- **The skill cannot tell who wrote a table.** It sets aside the kinds no project skill
  writes; it reads the expression rows of any table as they stand, including a table that
  also carries splicing rows, and one written by hand in skill 8's layout. The note in the
  report is the only sign. No rule of the contract can tell either (contracts/README.md,
  open question 12).
- **A row that breaks the contract still refuses the whole file**, whatever its kind: the
  file is validated before any row is set aside. The property therefore holds for rows
  the contract accepts; a broken splicing row, or splicing rows of another genome build,
  give no evidence at all (stress run), not different evidence.
- **The real skill-8 table is seen, not counted as the promotion run.** It was written by
  skill 8's level-2 run on its branch before the merge at 0.1.0, not by the merged code,
  and the candidates here carry the Ensembl identifier as `gene_id` because no HGNC table
  is on this machine and none was typed from memory. Criterion 2 of the `outliers`
  promotion (skill 9 on a table skill 8 wrote from merged code, with real candidates) is
  not run here.
- The hand-written synthetic set holds no allelic line. Allelic rows are covered by the
  25 real-layout lines of part 3, by the fixture `tests/fixtures/hand_table/` (one called
  allelic line at FAKE1's variant) and by the property.
- The synthetic sets are built by this skill's author from the same rules; they show the
  code does what SKILL.md says, not that the rules are right. The splice threshold is
  PLAN.md 5.2's (Walker 2023); the value and tier of an expression outlier are project
  priors (`rel_defaults.json`). No threshold changed in 0.1.2.
- Lines of two proband samples are not merged: a gene called in both gets two rows for
  (stress run). One proband sample per case is to be settled at the `outliers` promotion.
- The rules for splicing and allelic lines are retained and tested below the gate only.
  Four points on them were closed as out of scope on 13 December 2026 (contracts/README.md,
  outliers/0.9 criterion 5) and are not corrected here.
- Assessed rows of value 0 (`called_not_fitting`) cite no sources, as contracts/README.md
  requires; the lines they looked at are in the `looked_at` column of
  `tables/rna_links.tsv`, checked against the files before they are dropped from the row.
- The real-layout converter in `validation/rel_level2.py` is a validation helper, not a
  writer of `outliers.tsv`.

ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.
