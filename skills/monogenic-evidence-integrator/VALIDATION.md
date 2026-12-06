# Validation of monogenic-evidence-integrator

Version 0.1.0, 6 December 2026.

## Level 2 (PLAN.md 9.2)

PLAN.md 9.2 sets no level-2 validation for this skill: "None beyond level 1: the hand-worked
examples of 7.1 and the property tests of 7.4. Weights are calibrated in stage 2." There is
no heavy run to hand over and no upstream tool whose output could be compared.

## What level 1 covers

Run from the repository root:

```bash
uv run pytest skills/monogenic-evidence-integrator/tests/ -q -p no:cacheprovider
uv run python scripts/standalone_check.py monogenic-evidence-integrator
```

Result on 6 December 2026, after the second round of fixes, on the skill branch at commit
`7733377a` (Python 3.12.16, plain `uv sync`; hypothesis 6.170.17, pytest 9.2.0,
jsonschema 4.26.0, pyyaml 6.0.4, pinned by `uv.lock` at that commit): `376 passed`;
standalone check `RESULT PASS` with `368 passed` in the copy (it leaves out
`test_catalog_consistency.py`). A later merge of `monogenic` into the branch changed no file of
the skill, and the suite gave `376 passed` again on it. Varied runs through the command line gave the gotchas of
SKILL.md: twenty-one in the first round (empty and mismatched files, other cases, Windows line
ends, a tiny base, changed defaults) and eleven in the second (bases at 0.0000 and 1.0000, a
base of 0 beside one of 1.3e-07, expression, splicing and allelic calls at 0.05 and 0.1, a
config in the old layout, human phenotype scores on both sides of 0.51).

### One long run of the properties

The ordinary suite draws 40 examples per property, which the re-check of this skill found
thin: a property passed although its strategies could draw a failing case. One long run is
therefore recorded. Command, from the repository root, on commit `7733377a`:

```bash
MONOGENIC_INTEGRATOR_EXAMPLES=3000 uv run pytest skills/monogenic-evidence-integrator/tests \
  -q -p no:cacheprovider -n 8 --hypothesis-seed=20261206
```

Result: `376 passed in 977.50s (0:16:17)`.

- The 17 properties of `test_monogenic_integrator_scoring.py` that follow the variable
  (monotonicity, order independence, variant isolation, caps, the trail, not assessable, the
  order of bases) and the display property of `test_monogenic_evidence_integrator.py` ran with
  `max_examples` 3000. Bases were drawn at 0, 1, 1.3e-07, inside (0, 1e-4) and inside
  (0.9999, 1), and the monotonicity properties compared `score_logit`.
- Six other Hypothesis tests (the packing of RNA rows against every subset, the refusal of
  values that are no numbers, and the two on the logit of a base) keep their own settings,
  Hypothesis's default of 100 examples.
- The slowest property took 703 s.
- An earlier run at 600 examples found one fault, in a test and not in the skill: the helper
  of the "evidence about one variant" property took a row for, marked by a row against, as
  voided. It was corrected before this run.

### Run on merged code

Run by the main session after the merge into `monogenic`, for gate 2. Output in
`/data/runs/l1-integrator-3a32bf25/` (outside the repository).

| | |
|---|---|
| Merge commit | `3a32bf25` on `monogenic` |
| Date | 6 December 2026 |
| Python, hypothesis, pytest, jsonschema, pyyaml | 3.12.16, 6.170.17, 9.2.0, 4.26.0, 6.0.4 |
| `uv run pytest skills/monogenic-evidence-integrator/tests/ -q -p no:cacheprovider` | `376 passed` |
| `uv run python scripts/standalone_check.py monogenic-evidence-integrator` | `RESULT PASS` (`368 passed` in the copy) |

The long 3000-example run above was not repeated on the merge commit: the merge changed no
file of the skill.

### What the tests pin

| What | Where the expected value comes from | Test file |
|---|---|---|
| A base of 0.50 becomes 0.81 with one moderate line and 0.95 with one strong line; 0.20 becomes 0.82 with one strong line | PLAN.md 7.1, "For scale" | `test_monogenic_integrator_scoring.py` |
| Tier weights 0.732, 1.464, 2.929, 5.858, that is ln(350) x 1/8, 1/4, 1/2, 1; odds rounding to 2.08, 4.33, 18.7, 350 | PLAN.md 7.1, table; Tavtigian 2018, equation 5 (https://doi.org/10.1038/gim.2017.210) | same |
| At a prior of 0.10, one strong and one moderate item give combined odds 81 and 0.900; two strong give 350 and 0.975 | Tavtigian 2018, Table 1, 'Likely Path (ii)' and 'Path (ii)' (PMC6336098, read 2026-12-06) | same |
| The example case worked by hand, row by row | `contracts/examples/` with the caps of PLAN.md 7.2 | same |
| Line-3 rows .016 counted and .005 zeroed | `contracts/README.md`, walk-through of the date rule | same |
| Monotonicity with no generated case set aside, order independence, not assessable never negative, missing input never confident | PLAN.md 7.4, "Required tests" | same (Hypothesis) |
| RNA rows that share an outlier line: the heaviest set of rows that share no line, for and against apart; checked against every subset; a row for never lowers and a row against never raises a score, whatever lines it cites | the rule set at the review of this skill (6 December 2026) | same (Hypothesis) |
| A row against on the outlier table that RNA evidence for the gene cites is not counted, both rows are marked and the run warns; more evidence one way still never moves a score the other way | `contracts/README.md`, "What skill 9 writes": a row against needs a table with no called outlier of the gene | same (examples and Hypothesis) |
| A base of 0.50 with one moderate row against becomes 0.188; the gene is then ranked on a mode with no candidate row and is `mode_not_a_candidate`, with a gap | PLAN.md 7.1 by hand (odds 350^(-1/4)); final review of this skill, item 2 | same |
| Floors by kind of call and by scope: a splicing call on `zScore` without a cut-off and a junction count recorded as gene-level support are not counted | `contracts/README.md`, table of `outliers.tsv` (`effect_metric`) and "Well covered"; `x-read-support` of the outliers schema | same |
| The trail filtered on `decision` and summed on `term` gives each line's count and sum; `row_cap` of a row against is the cap against | final review of this skill, item 5; PLAN.md 7.2 | same (Hypothesis) |
| A base of 1.3e-07 gives 2.43e-06 with one strong line and 4.55e-05 with every cap reached | PLAN.md 7.1 worked by hand on the smallest base of the smoke run (`contracts/README.md`, "The combined score as base") | same |
| Evidence about one variant, with the one exception: a call about variant A voids the rows against of its gene on the same outlier table, and a base row that does not hold A returns to where it was without them and never receives the call. Known answer: AD at base 0.5 falls to 0.325 under half of a moderate row against and returns to 0.5 | `contracts/README.md`, "Evidence about one variant"; scenario of the re-check of this skill (6 December 2026, finding 1), pinned as an example; odds 350^(-1/8) by hand | same (examples and Hypothesis, with a strategy built for the case) |
| p-value ceilings by kind of call: splicing 0.1, expression 0.05, allelic 0.05; `padj_gene` for splicing calls only | nf-core/drop 1.0.0, `nextflow_schema.json` (`as_padj_cutoff`, `ae_padj_cutoff`, `mae_padj_cutoff`; read 2026-12-06) | same |
| Label threshold 0.51 with `>=`: 0.5119 and 0.5141 match, 0.51 matches, 0.5099 does not | Exomiser 15.1.0, bytecode of `Acmg2015EvidenceAssigner.assignPP4` (`javap -p -c -constants`, read 2026-12-06); rows SYNE1, AD and COL4A1, AD of Exomiser's Pfeiffer example as run on this machine | same |
| Base rows at exactly 0 or 1 are counted and warned about; `base_at_bound` is a column of both score tables; two printed scores never read in the wrong order | re-check of this skill, findings 3 and 6; `contracts/README.md`, "A base of 0 or 1" | both test files (examples and Hypothesis) |
| Variant isolation, caps never exceeded, a base inside 0 and 1 never moved and the order of bases strict in score and in rank (also below 0.0001 and above 0.9999), null `effect_statistic`, disease lookup off | `contracts/README.md`, "Decisions for the integrator's first gate"; `BUILD_STATUS.md`, skill 10 | same |
| Files refused, outputs promised in SKILL.md, report wording, bundle | AGENTS.md; this skill's SKILL.md | `test_monogenic_evidence_integrator.py` |
| Catalog, CLI registry, demo snapshot | the repository | `test_catalog_consistency.py` |

## What is not validated

- **Monotonicity above the bound and under other caps.** The properties run with the default
  caps and below `rna_observations.exhaustive_max_rows`. Above the bound the rows are chosen
  greedily, which need not be the heaviest set and can lower a score when a row is added; the
  run warns. A `--config` that makes the cap of the RNA line depend on the number of rows
  (`cap_for_by_count` with more than one entry) can also break monotonicity, because a
  heavier set may hold fewer rows; the defaults give that line one cap.
- **A row's weight is its capped term.** The review asked for tier weight x |value|. A row
  above the cap of one row (very strong at full value) would then displace two rows that
  together give more, and lower a score; `test_a_row_over_its_cap_does_not_displace_rows_that_give_more`
  pins the case. Below the cap the two weights are the same number.
- **Packing of RNA rows, known limits.** (a) When rows on one outlier line disagree in value
  or tier, the heaviest is taken, in each direction. (b) A line is the same when file name,
  checksum and quote agree, so the same table under two file names counts as two
  observations, bounded by the cap of the RNA line. (c) The greedy route above 16 rows is not
  monotone. (d) The signs are packed apart and summed, so rows for and against from two
  tables are netted.
- **Rows for and against on one outlier table.** The skill refuses the row against and
  cannot tell which of the two rows is wrong: a wrongly written row for removes valid evidence
  against. The refusal is of the gene, so a call about one variant removes a row against
  another variant of the gene (`contracts/README.md`, "Evidence about one variant", names the
  exception). The outlier table itself is never read here.
- **Bases of exactly 0 or 1.** The skill cannot tell a base that Exomiser's rounded
  `genes.tsv` wrote as `0.0000` from a true 0. It warns and counts such rows; nothing lifts
  them. Whether Exomiser's JSON ever holds a combined score of exactly 1 was not checked (the
  top score of the Pfeiffer smoke run is 0.9652).
- **Independent items.** "One row is one independent item" is the producer's duty
  (`contracts/README.md`, known limits); the caps by number of items of lines 1 and 3 trust it.
  No field lets this skill check that two rows are not the same family.
- **The must-review rule.** Only `repeat_expansion` measured as `REPCN` is scored. SMN1 copy
  number and mitochondrial measurements get no score. The repeat rule does not read the
  locus's inheritance mode, so a carrier at a recessive locus scores 1.0.
- **The phenotype-match threshold of the labels (0.51).** The value is the one Exomiser
  15.1.0 holds for PP4 at supporting strength, read from bytecode because its documentation
  and configuration name none. Two things rest on reading and not on a run: that the constant
  compared is the float 0.51 (the bytecode holds 0.5099999904632568), and what list of disease
  models `assignPP4` is given (its caller was not traced). The rows of the Pfeiffer example
  bracket the threshold (0.5141 with PP4, 0.4585 without) and do not pin it. Applying it to
  the gene's score whatever the mode is a project prior, and the label is not calibrated.
- **Candidate variants.** A base variant missing from the candidate rows is a gap only when
  those rows name variants; a candidate without a variant covers the whole base row.

- **The weights.** Which line gets which tier, and every value labelled "project prior" in
  `monogenic_integrator_defaults.yaml`, is a prior. PLAN.md 7.1 and 9.4 leave calibration to
  stage 2, which needs end-to-end runs. The score is a ranking aid, not a calibrated probability.
- **The must-review block.** It follows `must-review/0.9`, a provisional contract. Its layout
  has not been confirmed against real caller output and its rule-based score has been run on
  synthetic rows only. It stays unvalidated until the contract is promoted (PLAN.md 11.3).
- **Real upstream files.** No test reads a file written by Exomiser, by an evidence skill or
  by nf-core/drop: the inputs of every test are synthetic rows in the contract layouts, and
  the skill must stand alone. By hand, once (6 December 2026): the twelve rows that the demo of
  `rna-evidence-linker` 0.1.1 writes were read by this skill's reader and scored on base rows
  built for its case. All were accepted; the allelic call (padj 0.05, altRatio 0.8), the two
  splicing calls (padj_gene 0.1, deltaPsi 0.3) and the expression call (padj 0.05, zScore, no
  effect cut-off) were counted under the ceilings by kind of call, the second expression row
  was `covered`, and the row against was counted. Those rows are synthetic too. No file of
  Exomiser has been scored.
- **The RNA ceilings and floors against real calls.** They are taken from the parameter schema
  of nf-core/drop 1.0.0 (read on 6 December 2026); no outlier table of a real run has been scored.
- **Python 3.13 and 3.14.** The tests were run on Python 3.12 only.

*ClawBio is a research and educational tool. It is not a medical device and does not provide
clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
