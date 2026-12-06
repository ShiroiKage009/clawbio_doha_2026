# Validation: rna-evidence-linker

## Level 2 (PLAN.md 9.2)

Criterion, from PLAN.md section 9.2, row 9:

> The three rule cases: outlier with a fitting variant; expressed gene, predicted splice
> variant, no outlier; gene not expressed in blood.

The skill is not released before `outliers` reaches 1.0 (contracts/README.md,
"Provisional contracts and releases"). This record is of version 0.1.1, which changed the
rules after the final review of 6 December 2026 (junction-level reads and distance to the
junction's ends for evidence against, a wider guard on calls under other names, graded
splicing support); gate 2 runs it again on the merged code. The record of version 0.1.0
(72 cases, `/data/runs/rel-level2/` and `/data/runs/rel-level2-r2/`) is in this file's
history.

### Inputs

1. **Synthetic set** (the criterion). `validation/rel_level2.py` builds, from seed
   20261206, 168 cases in the outliers/0.9, candidates/1.0 and blood-expression/1.0
   layouts, twelve of each scenario. "Near" means that the nearer end of the junction is
   0, 1, 249 or 250 bases from the variant (drawn), with the junction before the variant,
   after it or around it and 2, 500, 5,000 or 100,000 bases wide, so the 250-base flank
   and the span limit decide the near cases. "Covered" means `gene_split_reads` and
   `junction_total_counts` at or above their cut-offs (100 and 20), half the draws exactly
   at them.

   | Scenario | Built as | Expected row |
   |---|---|---|
   | `fit_splicing` | A called splicing outlier near the variant; a predicted splice effect (SpliceAI 0.2, 0.3 or 0.9, or a donor or acceptor consequence with no score or 0.05); gene and junction reads drawn from empty or 0 upward; blood status drawn from expressed, unknown, not expressed | positive, `called_splicing`, 1, strong |
   | `fit_expression` | A called lower-expression outlier under a truncating variant; any blood status | positive, `called_expression`, 1, moderate |
   | `covered_predicted` | Expressed in blood; uncalled splicing test, near and covered; SpliceAI exactly 0.2 or drawn from 0.2 to 1 | negative, `covered_no_outlier_predicted`, -0.5, moderate |
   | `not_expressed` | As above, blood status not expressed | not assessable, `not_expressed` |
   | `control_position_only` | A called splicing outlier near a variant with no predicted splice effect (SpliceAI empty to 0.19; missense, synonymous or splice-region consequence) | positive, `called_splicing_position_only`, 0.5, strong |
   | `control_inside_junction` | A called junction that contains a splicing candidate, each end 251 to 49,999 bases away | positive, `called_splicing_inside_junction`, 0.5, strong |
   | `control_no_reference` | As `covered_predicted`, blood status unknown or no blood line for the gene | negative, `covered_no_outlier_predicted`, -0.5, moderate |
   | `control_not_candidate` | Near and covered, nothing called, SpliceAI empty, 0, 0.1 or 0.19 | assessed, 0, `covered_no_outlier` |
   | `control_under_covered` | `gene_split_reads` empty, 0 or 99; junction reads present; SpliceAI 0.8 | not assessable, `under_covered` |
   | `control_far_junction` | Covered; the nearer junction end 251 bases away, farther, or the variant deep inside the junction; SpliceAI 0.8 | not assessable, `junction_not_near` |
   | `control_junction_no_reads` | Near; `gene_split_reads` 5,000; `junction_counts` 0 and `junction_total_counts` 0 or 19; SpliceAI 0.8 | not assessable, `junction_under_covered` |
   | `control_long_junction` | An end 0, 1 or 250 bases from the variant; the junction 100,001 or 2,445,977 bases wide with 585 reads; SpliceAI 0.8 | not assessable, `junction_too_long` |
   | `control_long_called_missense` | A called junction whose ends are 100,000 to 1,200,000 bases from a missense variant with SpliceAI empty or 0 | assessed, 0, `called_not_fitting` |
   | `control_same_junction_other_gene` | The candidate's symbol differs from the tool's; its own line is near and covered; the call for the same junction sits on another gene's line, which names the tool's symbol in `other_gene_names` (even cases) or does not (odd cases) | not assessable, `called_under_other_name` or `called_same_junction_other_gene` |

   Every case also holds three distractor lines: a called splicing outlier of the
   proband's mother in the same gene at the same junction, a called outlier of the proband
   in another gene, and an unmapped, covered line at the variant that carries the
   tool's symbol for the candidate gene, not called. Genes are the reserved example identifiers. The expected
   splice threshold (0.2) is written in the script and compared with the defaults, so a
   changed default cannot move the expected outcomes with it.

2. **Real layout** (supplementary, no expected positive). The tables of sample HG00106
   from the nf-core/drop 1.0.0 `test` profile run on this machine
   (`/data/runs/smoke-drop/results/processed_results`, hg19, read where they are and
   not copied): FRASER `results_gene_all.tsv`, `OUTRIDER_results.tsv` and
   `MAE_results_all_v29.tsv.gz`, converted to outliers/0.9 with the pipeline's default
   cut-offs read from its `nextflow_schema.json` at tag 1.0.0 (`as_padj_cutoff` 0.1,
   `as_delta_psi_cutoff` 0.3, `ae_padj_cutoff` 0.05, `ae_z_score_cutoff` 0 so no effect
   cut-off, `mae_padj_cutoff` 0.05, `mae_allelic_ratio_cutoff` 0.8). The run itself used
   the test profile's cut-offs; the conversion calls each line again at the defaults.
   Candidates have REF written `N` because no hg19 reference was read; blood statuses are
   synthetic. Two runs:

   - **As the tables are.** Three candidates 10 bases into the reported junctions of the
     three genes with the most junction reads. `gene_split_reads` is empty in every line,
     because no DROP table holds it. Expected: all not assessable.
   - **`gene_split_reads` filled.** The same lines with a synthetic `gene_split_reads` of
     500 on every splicing line, which is the final review's scenario "skill 8 fills
     `gene_split_reads`" on real junction positions and counts. Splice candidates
     (SpliceAI 0.6) are placed 10 bases into junctions chosen by their counts and widths:
     the one with the most reads within the span limit, one with 0 of 0 reads, one with
     fewer reads than the cut-off, the widest (also at its middle), and one over the span
     limit that has reads.

### Command

Run from the repository root, into an empty folder outside the repository:

```bash
uv run python skills/rna-evidence-linker/validation/rel_level2.py --output /data/runs/rel-level2-r3 \
  --drop-results /data/runs/smoke-drop/results/processed_results --drop-sample HG00106 \
  --drop-schema /data/containers/nextflow/assets/.repos/nf-core/drop/clones/20388350d242746f8e799b28c3ae80421627b077/nextflow_schema.json
```

`--drop-schema` is the `nextflow_schema.json` of the pipeline revision Nextflow pulled:
`$NXF_ASSETS/.repos/nf-core/drop/clones/<commit>/nextflow_schema.json`, where `<commit>`
is the commit that tag `1.0.0` names in `$NXF_ASSETS/.repos/nf-core/drop/bare/packed-refs`
(here `20388350d242746f8e799b28c3ae80421627b077`, with `NXF_ASSETS`
`/data/containers/nextflow/assets`).

Without the three `--drop-*` options it runs the synthetic set only. The script runs the
skill's CLI twice on the synthetic inputs, compares every row's outcome, reason, value and
tier with the expected ones, checks that the two `evidence.jsonl` files are byte-identical,
that every row against records a gene-level and a junction-level read-support entry and
that no not-assessable row has a value or a tier, and runs `check_file_sources` again on
the rows with the skill's own schemas. With the `--drop-*` options the real-layout rows
must also come out as expected. It exits 0 on PASS. Light: about ten seconds here.

### Result (6 December 2026, version 0.1.1)

Run on branch `skill/rna-evidence-linker-r3` with the rules and defaults of commit
`8d22c091` (`rel_rules.py`, `rna_evidence_linker.py`, `rel_defaults.json`). Python 3.12.16
and jsonschema 4.26.0 from `uv.lock`. Output and `level2_summary.json` in
`/data/runs/rel-level2-r3/`.

| Scenario | Cases | As expected |
|---|---|---|
| `fit_splicing` | 12 | 12 |
| `fit_expression` | 12 | 12 |
| `covered_predicted` | 12 | 12 |
| `not_expressed` | 12 | 12 |
| `control_position_only` | 12 | 12 |
| `control_inside_junction` | 12 | 12 |
| `control_no_reference` | 12 | 12 |
| `control_not_candidate` | 12 | 12 |
| `control_under_covered` | 12 | 12 |
| `control_far_junction` | 12 | 12 |
| `control_junction_no_reads` | 12 | 12 |
| `control_long_junction` | 12 | 12 |
| `control_long_called_missense` | 12 | 12 |
| `control_same_junction_other_gene` | 12 | 12 |

168 rows for 168 cases, no mismatch; the two runs wrote identical `evidence.jsonl`; 24
rows against, each with a gene-level and a junction-level read-support entry; no
not-assessable row with a value; `check_file_sources` returned no error. Input checksums
are in `level2_summary.json` (`outliers.tsv` de13ed17…, `candidates.tsv` 3d3a2632…,
`blood_expression.tsv` 67fed13f…).

Real layout: the conversion gave 345 lines for HG00106 (165 splicing, 155 expression, 25
allelic; the counts contracts/README.md reports for its own check), all mapped to an
identifier, and all passed outliers/0.9. **None is called at the default cut-offs.** Of
the 165 splicing lines, 73 report a junction with 0 of 0 reads, 39 have a total count of
20 or more, and 69 report a junction over 100,000 bases; the widest is 2,445,977 bases.

- As the tables are: the three candidates came out not assessable, two `under_covered`
  (U2AF1 at SpliceAI 0.6 and U2AF1L5 at 0.05) and one `not_expressed`. No row negative.
- `gene_split_reads` filled with the synthetic 500:

  | Junction chosen | Width (bases) | Reads (`counts` of `totalCounts`) | Row |
  |---|---|---|---|
  | Most reads, within the span limit | 2,882 | 197 of 585 | negative, `covered_no_outlier_predicted`, -0.5 |
  | 0 of 0 reads | 2,212 | 0 of 0 | not assessable, `junction_under_covered` |
  | Fewer reads than the cut-off | 296 | 1 of 7 | not assessable, `junction_under_covered` |
  | The widest, variant 10 bases from its end | 2,445,977 | 0 of 0 | not assessable, `junction_too_long` |
  | The widest, variant at its middle | 2,445,977 | 0 of 0 | not assessable, `junction_not_near` |
  | Over the span limit, with reads | 219,935 | 1 of 203 | not assessable, `junction_too_long` |

  One row against of six, at the junction that has reads and whose end is at the variant.
  All six as expected.

**Result: PASS.**

### Known answer against the contract's examples

`tests/test_rna_evidence_linker.py::test_contract_example_tables_give_the_rows_the_contract_states`
runs the skill on the contract's example tables and pins every row (value, tier, tags,
assessability) against the six RNA rows of `contracts/examples/evidence.jsonl` (lines 29
to 34), copied unchanged into `tests/fixtures/contract_examples/`;
`tests/test_catalog_consistency.py` holds the copies equal to the contract's files. Five
rows agree. For FAKE1 the skill differs, by its own rules:

- **An extra allelic row.** The example table holds a called allelic line at FAKE1's
  variant, and the skill writes one row per observation, so it writes an allelic row
  (1.0, supporting) beside the splicing row. The contract's example shows one row, the
  splicing one. The extra row follows from this skill's rules, not from the example.
- **The splicing row is 0.5, strong; the example shows 1.0, strong.** The example's
  variant is a missense variant with no splice score, 45 bases from the junction's first
  base: a fit on position alone, which is half support since 0.1.1 (PLAN.md 7.2: full
  support fits "position and predicted effect"). The example is an illustration of the
  layout; whether it should change is a question for the `outliers` promotion.
- FAKE3's row against records the read support the example records (`gene_split_reads`
  100 and `junction_total_counts` 20) and the plan's SpliceAI cut-off of 0.2, where the
  example writes 0.5 ("these are illustrations", contracts/README.md).

### Limits

- The criterion is met on synthetic tables only. The real test-profile tables have no
  called outlier at default cut-offs and no `gene_split_reads`, so on real data neither
  evidence for nor a real row against has been seen; the one row against of the filled run
  rests on a synthetic gene count. Both wait for skill 8's run at default cut-offs on the
  blood cohort with a planted splice outlier (PLAN.md 9.2 row 8, 9.3) and for `outliers`
  1.0.
- The synthetic set is built by this skill's author from the same rules; it shows the
  code does what SKILL.md says, not that the rules are right. The splice thresholds are
  PLAN.md 5.2's (Walker 2023); the read-support cut-offs, the junction flank, the span
  limit, the half values and the tiers are project priors (`rel_defaults.json`).
- The real smoke run had `as_skip_filter` true, so its junction widths and zero-count
  share may differ from a run at default filtering; `junction_max_span_bp` and the
  junction cut-off are to be looked at again on skill 8's run.
- One event in several lines is not merged: an expression and an allelic row at one
  variant, lines of two proband samples, two uncalled splicing lines of one gene. To be
  settled at the `outliers` promotion: one splicing line per gene and one proband sample
  per case.
- The contract's own check on evidence against (`_outliers_support` in `contract_io`)
  knows the candidate's symbol only: it passes a row against although a called line names
  the gene by the tool's symbol or reports the same junction under another gene. This
  skill's guard covers both; a hand-written row is not caught. Carried to the `outliers`
  promotion list.
- Allelic outliers fit only at the candidate variant itself (project prior: no contract
  rule says when one fits); PLAN.md 9.3 notes that DNA and RNA come from different people
  in the proof of concept, so this rule cannot be tested on real data yet.
- A ref-dominant allelic outlier is never called when the writer uses `altRatio` with a
  cut-off, because outliers/0.9 calls a line only when "the absolute effect_size is at
  least effect_cutoff". In the real HG00106 MAE table APP is such a line (altRatio 0 at
  padj 6e-5); the coordinator carries this to the `outliers` promotion list.
- Assessed rows of value 0 (`covered_no_outlier`, `called_not_fitting`) cite no sources,
  as contracts/README.md requires; the lines they looked at are in the `looked_at` column
  of `tables/rna_links.tsv`, checked against the files with `check_file_sources` before
  they are dropped from the row.
- The real-layout converter in `validation/rel_level2.py` is a validation helper, not
  skill 8: it takes FRASER's gene-level table as the splicing tested set and leaves
  `gene_split_reads` empty.

ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.
