# Validation: hpo-extractor

## Level 2 (PLAN.md 9.2)

Criterion, from PLAN.md section 9.2, row 1:

> Precision and recall, observed and excluded terms apart, on reports written from known
> terms (skill 12; a small hand-written set until it is merged); then on an independent
> annotated corpus (section 13).

This file covers the first part. The independent corpus is still to be chosen
(PLAN.md 13: "Choose an independent annotated corpus for testing HPO extraction").

### Reduced route: a hand-written set, not skill 12

Skill 12 (`synthetic-case-builder`) is merged, but it writes Phenopackets and truth files,
not report text, so "reports written from known terms (skill 12)" cannot be met by skill 12
alone. The set below is hand-written from known terms instead. This is a reduced route,
recorded here; PLAN.md and the board should record it too (not changed from this branch,
which touches only the skill). No skill 12 file is read.

### Set

`examples/level2/`, eight short synthetic reports (`reports/L2-01.txt` to `L2-08.txt`),
each written from a list of known terms (`truth/<case>.json`): 18 observed and 10
excluded proband terms and 4 relatives' terms in total. Identifiers and labels were read
from the pinned release, HPO v2025-05-06 `hp.obo`, not typed. The reports carry negations
("there is no", "never had", "was not seen", "was not observed", "Hearing was normal"),
relatives in a Family history section, a finding named twice for proband and relative, a
finding only "to rule out", "no family history of", and ancestor terms.

Two proposal sets are scored:

- **A. Injected errors** (`examples/level2/adversarial_proposals/`, hand-written): every
  truth term proposed once, plus one to three errors per report: a redundant ancestor, a
  negated finding proposed observed (four of them: L2-01 microcephaly, L2-02 cleft palate,
  L2-03 seizures, L2-06 nystagmus), a relative's finding proposed for the proband, an
  obsolete identifier, a wrong label, an ambiguous quote, a paraphrased quote, a finding
  only to be ruled out, family history with no named relative. This measures the validator
  alone, and only for the kinds of error injected. **Set A injects no wrong-term-for-quote
  error** (a real identifier and label with a quote that names another finding); the
  validator does not check that a quote means its term, so such an error would pass.
- **B. Blind agent** (`examples/level2/agent_proposals/`): written on 2026-12-06 by the
  `phenotype-extractor` subagent (recorded as model `claude-opus-5-5`, effort high), which
  was given the eight reports in a folder of their own, the SKILL.md agent procedure, the
  proposals schema and read access to the pinned `hp.obo`. It was told not to open the
  truth files, the injected-error set, the skill's code or tests, and not to run the
  validator: one pass of proposals, validated afterwards. The proposals are a recorded
  file; later runs validate the same file.

Scores are exact identifier matches, micro-averaged over the eight reports. "Raw" scores
the proposals at face value; "validated" scores `hpo_terms.tsv` after the validator.
A class with no prediction gets no precision, never 1. `hpo_level2.py` exits 1 when the
validator fails on a case (those cases are listed as `failed_cases` in `level2.json`).

### Command

Run from the repository root; `OUT` is any empty folder outside the repository. The
pinned release is fetched into the references root on first use (here `/data/refs`).

```bash
L=skills/hpo-extractor/examples/level2
uv run python skills/hpo-extractor/hpo_level2.py --set $L --proposals-dir $L/adversarial_proposals --refs-dir /data/refs --output $OUT/adversarial
uv run python skills/hpo-extractor/hpo_level2.py --set $L --proposals-dir $L/agent_proposals --refs-dir /data/refs --output $OUT/agent
```

Each writes `level2.json`, `level2.md` and one validator output folder per report under
`runs/`. Set A also runs in the test suite on the bundled slice
(`test_the_adversarial_set_is_scored_before_and_after_validation`), with the same numbers.

### Runs

All with HPO v2025-05-06 `hp.obo` (sha256
`ba2c34c78978a4df2d0d4e7af9ec28eade3c8f38a7c1f4d75d90d6ae87964d84`, cached at
`/data/refs/hpo/v2025-05-06/hp.obo`). Outputs are outside the repository.

| Run | Version | Commit | Date | Outputs |
|---|---|---|---|---|
| r1, before merge | 0.1.0 | not recorded (branch `skill/hpo-extractor` between 118e3e74 and 5364ff49) | 2026-12-06 | `/data/runs/hpo-level2-prerun/` |
| r1 on the merge | 0.1.0 | 1ae634de (merge into `monogenic`) | 2026-12-06 | `/data/runs/hpo-level2-1ae634de/` (run by the coordinator; numbers read from its `level2.md`, identical to the pre-merge run) |
| r2 | 0.1.1 | aba0079c (`skill/hpo-extractor`) | 2026-12-06 | `/data/runs/hpo-level2-r2/` |
| r3, first pass | 0.1.2 | 382d611e (`skill/hpo-extractor`) | 2026-12-06 | `/data/runs/hpo-level2-r3/382d611e/` (superseded: the v1 run found one regression, fixed in 44db99fd) |
| r3 | 0.1.2 | 44db99fd (`skill/hpo-extractor`; later commits change only documentation) | 2026-12-06 | `/data/runs/hpo-level2-r3/44db99fd/` (`adversarial`, `agent`, `v1-development`) |
| r4 | 0.2.0 | 935bc5d7 (`skill/hpo-extractor`; later commits change only documentation) | 2026-12-06 | `/data/runs/hpo-level2-r4/935bc5d7/` (`adversarial`, `agent`, `v2-development`; log of the v2 run in `/data/runs/hpo-level2-r4/935bc5d7-v2.log`) |

### Result, 0.2.0 (r4)

Policy of 2026-12-06 (round 4): a term is rejected only when it disagrees with what a rule
detects; a term a rule cannot assess is accepted with a flag. Since 0.2.0 `hpo_level2.py`
labels the exact-identifier table "agreement with one annotator" and adds a
descendant-tolerant table, rejections by reason against the truth, and flagged terms
against the truth.

**Sets A and B: no number moved from r3.** Set A validated: observed 17 / 0 / 1, excluded
5 / 0 / 5, relatives 0 / 0 / 4; set B 1.000 everywhere. Set A had no rejection the new
policy turns into a flag (no `no_negation_cue`, `no_family_context`, `relative_not_named`
or `redundant_descendant` row), and no flag is raised on either set. Set A's truth has no
quotes, so its tolerant table equals the exact one. Set A rejections against the truth
(17; in truth means the rejected proposal's subject, relative, status and identifier are a
truth term, counted by term, not by quote):

| Reason | In truth | Not in truth |
|---|---|---|
| ambiguous_quote | 1 | 0 |
| label_mismatch | 1 | 0 |
| obsolete | 0 | 2 |
| quote_not_found | 1 | 0 |
| redundant_ancestor | 0 | 3 |
| status_disagrees_with_context | 0 | 4 |
| subject_disagrees_with_context | 2 | 2 |
| uncertain_negation | 0 | 1 |

The two `subject_disagrees_with_context` rows "in truth" are L2-02 short stature and L2-06
ataxia: the truth gives each to both the proband and the relative, and the rejected
proposal quotes the relative's sentence.

### Result, 0.1.2 (r3)

**A. Injected errors**

| Proposals | Class | TP | FP | FN | Precision | Recall |
|---|---|---|---|---|---|---|
| raw | observed | 17 | 11 | 1 | 0.607 | 0.944 |
| raw | excluded | 6 | 1 | 4 | 0.857 | 0.600 |
| raw | relatives | 1 | 0 | 3 | 1.000 | 0.250 |
| validated | observed | 17 | 0 | 1 | 1.000 | 0.944 |
| validated | excluded | 5 | 0 | 5 | 1.000 | 0.500 |
| validated | relatives | 0 | 0 | 4 | n/a | 0.000 |

**B. Blind agent**: identical to r2, 1.000 everywhere (18 / 10 / 4 found, none false, none
missed, raw and validated). The 32 proposals are all accepted, none changed.

**Change from 0.1.1.** One row moved: set A, validated relatives, 3 / 0 / 1 to **0 / 0 / 4**.
The three terms lost are the relatives' findings proposed for the proband (L2-01 father,
intellectual disability; L2-02 mother, short stature; L2-06 maternal aunt, ataxia). 0.1.1
moved them to the relative (`moved_to_relative`); 0.1.2 rejects them
`subject_disagrees_with_context` with the relative as the suggestion, by the decision of
2026-12-06 (round 3, item 6) that the subject, like the status, is sent back and never
rewritten. The fourth, the L2-04 brother's ventricular septal defect, is lost to
`ambiguous_quote` as before. No other number in sets A and B moved: the new rules (short
post-cues, the finding span, relative names, side headings, double negatives, onsets) do not
change a decision on these sixteen reports.

### Result, 0.1.1 (r2)

**A. Injected errors**

| Proposals | Class | TP | FP | FN | Precision | Recall |
|---|---|---|---|---|---|---|
| raw | observed | 17 | 11 | 1 | 0.607 | 0.944 |
| raw | excluded | 6 | 1 | 4 | 0.857 | 0.600 |
| raw | relatives | 1 | 0 | 3 | 1.000 | 0.250 |
| validated | observed | 17 | 0 | 1 | 1.000 | 0.944 |
| validated | excluded | 5 | 0 | 5 | 1.000 | 0.500 |
| validated | relatives | 3 | 0 | 1 | 1.000 | 0.750 |

**B. Blind agent**

| Proposals | Class | TP | FP | FN | Precision | Recall |
|---|---|---|---|---|---|---|
| raw | observed | 18 | 0 | 0 | 1.000 | 1.000 |
| raw | excluded | 10 | 0 | 0 | 1.000 | 1.000 |
| raw | relatives | 4 | 0 | 0 | 1.000 | 1.000 |
| validated | observed | 18 | 0 | 0 | 1.000 | 1.000 |
| validated | excluded | 10 | 0 | 0 | 1.000 | 1.000 |
| validated | relatives | 4 | 0 | 0 | 1.000 | 1.000 |

The agent proposed 32 terms; the validator accepted all 32 and changed none. It did not
code "to rule out hydrocephalus" or "no family history of seizures", as the procedure says.

### Change from 0.1.0

0.1.0 (r1) gave the same tables except **set A, validated excluded: 9 / 0 / 1
(precision 1.000, recall 0.900)**. 0.1.1 gives 5 / 0 / 5 (recall 0.500). The four terms lost
are exactly the four negated findings proposed observed (L2-01, L2-02, L2-03, L2-06):
0.1.0 rewrote them to excluded (`marked_excluded`); 0.1.1 rejects them
(`status_disagrees_with_context`), by the decision of 2026-12-06 that a status the context
rules contradict is sent back to the proposer, never flipped. In 0.1.0 those four were
counted as recovered by the validator; the same rewrite also flipped correct observed
terms in sentences the set did not hold (review finding 2). The fifth missed excluded
term is unchanged: cleft palate in L2-08, quoted with words the report does not hold.

The trigger lists changed from the NegEx and ConText copies to the project's own (user
decision, 2026-12-06). On both sets no number moved because of the lists: every other row
is identical to r1. Set B, written by an agent that never saw the lists, is unchanged.

The 0.1.0 text of this file said three negated findings became excluded; the committed
proposals and the r1 outputs show four.

Level 2, first part: **done on the reduced route**, with the limits below. On set A the
validator let no false positive through for the kinds injected; on set B it rejected no
correct proposal.

### Development set v1 (formerly held out)

**v1 is a development set, not a held-out set.** It was written by an independent agent and
scored blind by the coordinator at 2183dfac (0.1.1). For round 3 the builder was allowed to
read its reports and truth and to turn its sentences into tests, so the numbers below are
fitted to it and do not estimate accuracy on unseen text. A fresh held-out set, v2, exists
elsewhere for the release number; the builder has not looked for it or read it.

- Set: `/data/scratch/hpo-heldout/v1/` (16 reports, H01 to H16; blind proposals in
  `agent_proposals/`), scored through a copy in the level-2 layout (`truth/<case>.json` with
  `reports/`) in the session scratch folder `heldout/set`, the copy the 2183dfac score used:
  75 observed and 49 excluded proband terms and 38 relatives' terms, the v1 truth's 16
  `uncertain` proband terms left out (counted from both on 2026-12-06). The script that made
  the copy was not found in the scratch folder.
- Command (run from the repository root):
  `uv run python skills/hpo-extractor/hpo_level2.py --set <scratch>/heldout/set --proposals-dir /data/scratch/hpo-heldout/v1/agent_proposals --refs-dir /data/refs --output /data/runs/hpo-level2-r3/44db99fd/v1-development`

| Proposals | Class | TP | FP | FN | Precision | Recall |
|---|---|---|---|---|---|---|
| raw | observed | 55 | 27 | 20 | 0.671 | 0.733 |
| raw | excluded | 48 | 5 | 1 | 0.906 | 0.980 |
| raw | relatives | 32 | 5 | 6 | 0.865 | 0.842 |
| validated, 0.1.1 (2183dfac, coordinator) | observed | 53 | 26 | 22 | 0.671 | 0.707 |
| validated, 0.1.1 (2183dfac, coordinator) | excluded | 41 | 1 | 8 | 0.976 | 0.837 |
| validated, 0.1.1 (2183dfac, coordinator) | relatives | 29 | 3 | 9 | 0.906 | 0.763 |
| validated, 0.1.2 (44db99fd) | observed | 54 | 27 | 21 | 0.667 | 0.720 |
| validated, 0.1.2 (44db99fd) | excluded | 48 | 3 | 1 | 0.941 | 0.980 |
| validated, 0.1.2 (44db99fd) | relatives | 34 | 3 | 4 | 0.919 | 0.895 |

The raw rows are the same proposals, so they do not change. The validator rejected 19 blind
proposals at 2183dfac, 14 of them matching the truth; at 44db99fd it rejects 3, 1 matching
the truth. Every validated row that changed, read from the two runs' `hpo_terms.tsv` and
`term_decisions.tsv`:

- **Gained, matching the truth (13).** Excluded: H02 hypokalaemia ("Investigations to
  exclude hypokalaemia were normal"), H04 striae ("Skin: striae absent"), H10 hearing
  impairment ("Hearing normal on audiometry"), H10 cognitive impairment ("Cognition
  normal"), H13 global developmental delay ("Developmental milestones: normal"), H15
  scoliosis ("No scoliosis yet"), H16 intellectual disability ("IQ testing at 12 was within
  the normal range"). Observed: H10 Absent Achilles reflex ("Reflexes are absent at the
  ankles"). Relatives: H02 mother's palpitations ("Mother: palpitations, no syncope"), H03
  maternal cousin ("cousin (maternal side)"), H06 older brother ("older brother (4 years)"),
  H10 older sister ("an older sister has scoliosis"), H16 younger sister ("his younger
  sister"). These are the fix list's items 1 to 5.
- **Gained, not in the truth (3).** H01 Delayed ability to walk (HP:0031936) observed from
  "he did not walk until 26 months": the context is now read right (a late onset), but the
  truth codes the sentence as Motor delay (HP:0001270), so exact matching counts a false
  positive (and Motor delay stays missed). H05 "Creatinine normal" for Elevated circulating
  creatinine concentration excluded and H10 "brainstem normal" for Abnormal brainstem
  morphology excluded: "normal" is now an absence cue, and the v1 README leaves both out of
  the truth ("implies but does not state", "no specific term"). The validator does not judge
  whether a quote means its term; these three are that limit, not context errors.
- **Lost (0).** The first r3 pass (382d611e) lost H16 Renal cyst excluded ("no cysts, normal
  size"): the new short post-cue "normal" ended the scope of "no". 44db99fd fixes it (a short
  post-cue no longer ends a pre-negation's scope), with that sentence as a test.
- **Still rejected (3).** H02 "normal left ventricular size and function" proposed as two
  excluded terms (`no_negation_cue`: "normal" before the finding is not a cue; neither term
  is in the truth). H03 Restricted or repetitive behaviors or interests (`redundant_ancestor`
  of HP:0100023, which is also proposed): the truth lists both, the true-path rule keeps the
  specific one, by design.

Relatives validated (34) exceed relatives raw (32) because the scorer compares the raw
proposal's relative name as written: "cousin (maternal side)" (H03) and "older brother (4
years)" (H06) do not equal the truth's "maternal cousin" and "older brother", while the
validator writes the name the report gives.

The 16 `uncertain` proband terms of the v1 truth are left out of the scored copy, so the
tables cannot show whether one was accepted. Checked apart against the v1 truth files: no
accepted proband row at 2183dfac or at 44db99fd carries the identifier of an uncertain
term.

### Held-out v2, blind, 0.1.2 at 7a25fe22 (not released)

Scored blind by the coordinator: 20 synthetic reports (V01 to V20) written by an
independent agent, with blind proposals from a separate agent
(`/data/scratch/hpo-heldout/v2/agent_proposals`), validated by 0.1.2 at 7a25fe22. Table
copied from the recorded log `/data/runs/hpo-heldout-v2-7a25fe22.log` (outputs in
`/data/runs/hpo-heldout-v2-7a25fe22/`). Exact identifier match, agreement with one
annotator; truth: 133 observed and 55 excluded proband terms, 31 relatives' terms, the 19
`uncertain` terms left out.

| Proposals | Class | TP | FP | FN | Precision | Recall |
|---|---|---|---|---|---|---|
| raw | observed | 113 | 45 | 20 | 0.715 | 0.850 |
| raw | excluded | 54 | 10 | 1 | 0.844 | 0.982 |
| raw | relatives | 29 | 11 | 2 | 0.725 | 0.935 |
| validated | observed | 108 | 41 | 25 | 0.725 | 0.812 |
| validated | excluded | 42 | 3 | 13 | 0.933 | 0.764 |
| validated | relatives | 25 | 8 | 6 | 0.758 | 0.806 |

This is the only blind figure for the 0.1.x line. 0.1.2 was not released.

### Development set v2, re-scored after a policy change chosen with knowledge of its results; same proposals; not an estimate for unseen reports

The round-4 policy was chosen after reading the v2 result above, so v2 is now a development
set. The same proposals were validated again by 0.2.0 at 935bc5d7, with the full release:

```bash
uv run python skills/hpo-extractor/hpo_level2.py --set <scratch>/hpo1/v2q/set --proposals-dir /data/scratch/hpo-heldout/v2/agent_proposals --refs-dir /data/refs --output /data/runs/hpo-level2-r4/935bc5d7/v2-development
```

The set copy `v2q/set` (session scratch folder) is the v2 truth in the level-2 layout,
with each truth term's quote kept for the tolerant count; it was checked to hold the same
terms, case by case, as the copy the 7a25fe22 score used. No v2 sentence was used in a
test or in SKILL.md: the round-4 tests use invented sentences.

Exact identifier match (primary), agreement with one annotator, validated rows:

| Validator | Class | TP | FP | FN | Precision | Recall |
|---|---|---|---|---|---|---|
| 0.1.2 (7a25fe22, recorded above) | observed | 108 | 41 | 25 | 0.725 | 0.812 |
| 0.1.2 (7a25fe22, recorded above) | excluded | 42 | 3 | 13 | 0.933 | 0.764 |
| 0.1.2 (7a25fe22, recorded above) | relatives | 25 | 8 | 6 | 0.758 | 0.806 |
| + group A (policy: A1 to A4) | observed | 108 | 41 | 25 | 0.725 | 0.812 |
| + group A (policy: A1 to A4) | excluded | 54 | 9 | 1 | 0.857 | 0.982 |
| + group A (policy: A1 to A4) | relatives | 26 | 8 | 5 | 0.765 | 0.839 |
| + group B (bugs: B1, B2) = 0.2.0 (935bc5d7) | observed | 109 | 41 | 24 | 0.727 | 0.820 |
| + group B (bugs: B1, B2) = 0.2.0 (935bc5d7) | excluded | 54 | 9 | 1 | 0.857 | 0.982 |
| + group B (bugs: B1, B2) = 0.2.0 (935bc5d7) | relatives | 29 | 9 | 2 | 0.763 | 0.935 |

The raw rows are unchanged (same proposals). The last three rows are the 0.2.0 run. The
"+ group A" rows are not a separate run: they are the 0.1.2 rows plus the decisions that
changed because of group A, found by comparing the two runs' `term_decisions.tsv`
proposal by proposal and attributing each change by its 0.1.2 reason. Of 26 proposals
whose decision changed:

- **Group A, 19 terms gained.** A1: 16 exclusions with no detected cue, now accepted with
  `negation_unverified` (10 truth terms, 6 not in the truth). A2: 1 relative's term outside
  detected family context, now `family_context_unverified` (a truth term). A4: 2 excluded
  descendants no longer pruned (both truth terms). A3 acts once, in V10: a relative's exclusion
  with no detected cue (rejected `no_negation_cue` by 0.1.2) is now flagged, conflicts with
  the same relative's observed term, and is rejected alone, so the observed term (gained
  by B2 below) stays. That exclusion is rejected before and after, so only its reason
  changes. The one proband conflict (V05) faces an exclusion with a detected cue and
  rejects both sides, as in 0.1.2.
- **Group B, 5 terms gained.** B1: 1 proband term whose HPO label holds a relative word
  (Relative macrocephaly), no longer rejected `subject_disagrees_with_context` (a truth
  term). B2: 4 relatives' terms with a status the rules read otherwise, now
  `status_unverified` (3 truth terms, 1 not). One more change is a reason only: a
  relative's row moved from `status_disagrees_with_context` to `relative_mismatch`
  (rejected before and after).

Every gain shows in the tables: excluded +12 TP (10 + 2) and +6 FP; relatives +4 TP (1 +
3) and +1 FP; observed +1 TP.

Descendant-tolerant match, 0.2.0 (a more specific accepted term on an overlapping truth
quote covers the truth term):

| Proposals | Class | TP | FP | FN | Precision | Recall |
|---|---|---|---|---|---|---|
| raw | observed | 130 | 23 | 3 | 0.850 | 0.977 |
| raw | excluded | 54 | 10 | 1 | 0.844 | 0.982 |
| raw | relatives | 30 | 10 | 1 | 0.750 | 0.968 |
| validated | observed | 125 | 21 | 8 | 0.856 | 0.940 |
| validated | excluded | 54 | 9 | 1 | 0.857 | 0.982 |
| validated | relatives | 30 | 8 | 1 | 0.789 | 0.968 |

Rejections by reason and flags against the truth, 0.2.0 on v2:

| Reason or flag | In truth | Not in truth |
|---|---|---|
| conflicting_status (rejected) | 1 | 2 |
| redundant_ancestor (rejected) | 2 | 3 |
| relative_mismatch (rejected) | 1 | 0 |
| status_disagrees_with_context (rejected) | 1 | 1 |
| negation_unverified (accepted) | 10 | 6 |
| status_unverified (accepted) | 3 | 1 |
| family_context_unverified (accepted) | 1 | 0 |

`redundant_ancestor` "in truth" 2: the truth lists both a term and its descendant, and
the true-path rule keeps only the descendant, by design. No accepted proband row carries
the identifier of an uncertain v2 truth term, at 7a25fe22 or at 935bc5d7 (checked against
the v2 truth files).

**No held-out figure exists for this version yet; v3 pending.**

### Limits of this validation

- **The set is small and easy.** Eight reports of two to four sentences, written by the
  builder from the terms, each term named in plain words. Set B's perfect score says the
  agent and validator agree on clear text; it does not estimate accuracy on real clinical
  notes. The reports and the agent's proposals come from the same model family.
- **Set A shows only the errors that were injected.** It was written knowing the rules, so
  it cannot find a rule's blind spot, and it holds no affirmed truth term next to a
  negation cue, so it could not show the false flips of 0.1.0. The blind spots found by
  running other sentences are in SKILL.md's Gotchas.
- **No wrong-term-for-quote error is tested.** See set A above.
- **Exact identifier match.** A sibling or parent term counts as wrong; no partial credit.
- **No independent corpus yet** (PLAN.md 13): no annotated public corpus has been checked
  for availability or licence.
- **v1 and v2 are fitted.** v1's sentences are tests; the round-4 policy was chosen after
  reading v2's result. Their scores above are development scores. The release number for
  0.2.0 comes from v3, scored blind by the coordinator.
- **Flagged terms are accepted unchecked.** On v2, 6 of 16 `negation_unverified`
  exclusions are not in the truth; the flags are in `term_decisions.tsv` and `report.md`
  for a human read.
- **Extract path not measured.** No live model call was made through `clawbio.providers`;
  the extract entry point is tested with a stub provider only.
