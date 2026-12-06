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

The development sets (below) are scored with the same script, which since 0.3.0 reads
their own truth files (`{"case", "terms": [{"id", "label", "status", "who", "quote"}]}`,
reports at `reports/<case>.txt`), so no converted copy is needed:

```bash
H=/data/scratch/hpo-heldout
uv run python skills/hpo-extractor/hpo_level2.py --set $H/v2 --proposals-dir $H/v2/agent_proposals --refs-dir /data/refs --output $OUT/v2-development
uv run python skills/hpo-extractor/hpo_level2.py --set $H/v1 --proposals-dir $H/v1/agent_proposals --refs-dir /data/refs --output $OUT/v1-development
```

Terms the truth marks `uncertain` are in no expected set. Since a8fa20bd a proposal or an
accepted term that names one (same person and identifier, any status) is neither a true
positive nor a false positive: it is left out of every table (raw and validated, exact and
tolerant, rejections and flags) and counted only in the section "Uncertain truth terms".
Before a8fa20bd an accepted one also counted as a false positive; no number in this file
depends on the difference, because no proposal on v1 or v2 names an uncertain term and
sets A and B mark none.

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
| r4 | 0.2.0 | 935bc5d7 (`skill/hpo-extractor`), not the merge: 0.2.0 went into `monogenic` as 8445b28f, which was not itself run. The skill folder at 8445b28f is that of the branch head 0717e219, which differs from 935bc5d7 only in `SKILL.md` and `VALIDATION.md` (`git diff --stat`, checked 2026-12-06) | 2026-12-06 | `/data/runs/hpo-level2-r4/935bc5d7/` (`adversarial`, `agent`, `v2-development`; log of the v2 run in `/data/runs/hpo-level2-r4/935bc5d7-v2.log`) |
| r4, repeated | 0.2.0 | 0717e219 (`skill/hpo-extractor`, the commit merged as 8445b28f) | 2026-12-06 | `/data/runs/hpo-level2-r5/0717e219/`: the three `level2.md` tables are identical to r4's |
| r5 | 0.3.0 | 3375268d (`skill/hpo-extractor-r5`; the two commits after it change only this file) | 2026-12-06 | `/data/runs/hpo-level2-r5/3375268d/` (`adversarial`, `agent`, `v2-development`, `v1-development`, each with its `.log`) |
| r5, repeated | 0.3.0 | 6118032b (`skill/hpo-extractor-r5`; the commit after it adds only this row) | 2026-12-06 | `/data/runs/hpo-level2-r5/6118032b/`: the four `level2.md` files and every `term_decisions.tsv` and `hpo_terms.tsv` are identical to r5's |
| r6 | 0.3.0, with the three changes made before the v3 scoring | 2cf818b3 (`skill/hpo-extractor-r5`; the later commits on the branch change only this file) | 2026-12-06 | `/data/runs/hpo-level2-r5/2cf818b3/` (`adversarial`, `agent`, `v2-development`, `v1-development`, each with its `.log`): every table, and every `term_decisions.tsv` and `hpo_terms.tsv`, identical to r5's. The same at a8fa20bd, the commit before it, which lacks only the plural in-law words (`/data/runs/hpo-level2-r5/a8fa20bd/`) |

### Result, 0.3.0 after the three changes made before the v3 scoring (r6)

Decisions of the main session of 2026-12-06, taken after r5 and before any run on v3; the
version stays 0.3.0, which was never merged or released as built at r5.

1. "despite" and "after" join "with" in `negation_post_short_stops`.
2. `experiencer_relatives` gains the grand-, step- and in-law words, the plural half-
   forms, and "husband", "wife", "partner" and "spouse" (a partner's finding is kept as a
   relative's row); "half" and "step" are relative modifiers; names compare ignoring
   hyphens and spaces; "child" and "children" are accepted in a proposed relative's name
   (`relative_name_only_words`) without being family triggers.
3. `hpo_level2.py` leaves a term that names an uncertain truth term out of every table.

**No number moved and no decision changed, on sets A and B and on the development sets v2
and v1**: the four runs at 2cf818b3 were compared with r5's proposal by proposal (decision,
reason, flags and relative), and their `term_decisions.tsv` and `hpo_terms.tsv` are
byte-identical. So the tables under "Result, 0.3.0 (r5)" are also the tables at 2cf818b3:
v2 validated observed 110 / 41 / 23, excluded 54 / 9 / 1, relatives 30 / 9 / 1; set A
17 / 0 / 1, 5 / 0 / 5, 0 / 0 / 4; set B 1.000 everywhere. Change 3 moves nothing because
no proposal on v1 or v2 names an uncertain truth term (19 and 16 such terms; 0 proposals,
0 accepted, 0 rejected). The four sets therefore say nothing for or against changes 1 and
2: no decision in them depends on those changes. What supports them is the tests
(invented sentences) and this stress run:

**Stress run over the full release** (not a test; 2026-12-06, at the code of a8fa20bd): the r5 stress run repeated on all 18,507 terms with two more shapes, "<term> persists despite a normal EEG." and "She had <term> after a normal pregnancy." (observed accepted), 15 shapes in all. The exceptions are the same four terms as at r5 (two names ending in a full stop, two starting with "Maternal"); none is in the "with", "despite" or "after" shapes. A stop word inside the term's own name does not stop a bare cue after it: for the 377 names that hold "with" and the 15 that hold "after" (none holds "despite"), "<term> absent." and "<term>: normal." accept the exclusion without a flag and reject the observed proposal (run at 2cf818b3).

What changes 1 and 2 cost, found by running invented sentences (SKILL.md Gotchas): a bare
"normal" or "absent" that does describe the finding before "with", "despite" or "after" is
no longer read, so the exclusion is only flagged and the same quote proposed observed
passes; a proband sentence that names a partner ("She lives with her husband and has
seizures") still rejects the proband's term, as it did when the partner words were in
`experiencer_others`.

### Result, 0.3.0 (r5)

0.3.0 follows the release re-check of 0.2.0 (2026-12-06). The principle is unchanged: the
validator rejects only what disagrees with what its rules detect. What changed:

1. A status conflict never rejects an observed term: the exclusion is rejected alone,
   whether or not the rules found a cue for it.
2. A bare "normal" or "absent" no longer reaches back over "with".
3. Where the rules read the finding as present (a double negative, a late onset, a cue that
   is the term's own name) a proband exclusion is rejected `status_disagrees_with_context`,
   as in 0.1.2; a relative's is flagged `status_unverified`. Only the last pre-negation
   before "until" makes an onset, and a cue outside the quote is never taken for a word of
   the term's name.
4. A relative's name must hold a kinship word of the trigger list where the rules find no
   relative, and "twin" before a relative word is part of the name.
5. Flags stay on rejected rows in `term_decisions.tsv`; a duplicate the rules could check is
   kept over a flagged one.

**Sets A and B: no number moved from r4, and no decision changed** (the two runs'
`term_decisions.tsv` compared proposal by proposal). Set A validated: observed 17 / 0 / 1,
excluded 5 / 0 / 5, relatives 0 / 0 / 4, with the same 17 rejections by reason as under
r4 below; set B 1.000 everywhere, no rejection and no flag. Neither set marks a term
uncertain.

**Development set v2** (same proposals as before; a development set, see its section
below): three decisions changed, all towards the truth.

| Validator | Class | TP | FP | FN | Precision | Recall |
|---|---|---|---|---|---|---|
| 0.2.0 (935bc5d7, and again at 0717e219) | observed | 109 | 41 | 24 | 0.727 | 0.820 |
| 0.2.0 (935bc5d7, and again at 0717e219) | excluded | 54 | 9 | 1 | 0.857 | 0.982 |
| 0.2.0 (935bc5d7, and again at 0717e219) | relatives | 29 | 9 | 2 | 0.763 | 0.935 |
| 0.3.0 (3375268d) | observed | 110 | 41 | 23 | 0.728 | 0.827 |
| 0.3.0 (3375268d) | excluded | 54 | 9 | 1 | 0.857 | 0.982 |
| 0.3.0 (3375268d) | relatives | 30 | 9 | 1 | 0.769 | 0.968 |

- V05 Microcephaly, observed (a truth term): rejected `conflicting_status` by 0.2.0
  against an excluded Abnormal brain morphology that has a detected cue; accepted by 0.3.0
  (change 1). The exclusion, not in the truth, is still rejected.
- V09 Nyctalopia for the twin sister (a truth term): rejected `relative_mismatch` by 0.2.0;
  accepted by 0.3.0 as "twin sister" (change 4), with flag `status_unverified` because its
  quote holds a "not" that belongs to a bracketed remark, not to the finding.
- V10 Microscopic hematuria for the mother (a truth term): accepted by both; 0.2.0 flagged
  it `status_unverified` on a "normal" that describes a later noun, 0.3.0 raises no flag
  (change 2).

Changes 3 and 5 alter no decision on v2. The flag totals happen to be unchanged
(`status_unverified` loses V10 and gains V09). Descendant-tolerant, 0.3.0 validated:
observed 126 / 21 / 7, excluded 54 / 9 / 1, relatives 31 / 8 / 0 (0.2.0: 125 / 21 / 8,
54 / 9 / 1, 30 / 8 / 1). Rejections and flags against the truth, 0.3.0 on v2:

| Reason or flag | In truth | Not in truth |
|---|---|---|
| conflicting_status (rejected) | 0 | 2 |
| redundant_ancestor (rejected) | 2 | 3 |
| status_disagrees_with_context (rejected) | 1 | 1 |
| negation_unverified (accepted) | 10 | 6 |
| status_unverified (accepted) | 3 | 1 |
| family_context_unverified (accepted) | 1 | 0 |

The rejected `status_disagrees_with_context` row "not in truth" is V03 Bilateral
cryptorchidism: the truth has the parent term on those words, so exact matching does not
count it, but it is a true observed finding (see the limits). Uncertain truth terms: 19;
no raw proposal and no accepted term names one (now counted by `hpo_level2.py`).

**Development set v1** at 0.3.0: observed 54 / 27 / 21, excluded 48 / 5 / 1, relatives
34 / 3 / 4. Against the recorded 0.1.2 run (44db99fd) two decisions differ, both from the
0.2.0 policy and not from 0.3.0: the two H02 exclusions 0.1.2 rejected `no_negation_cue`
are accepted with `negation_unverified` (neither is in the truth, so excluded goes from
48 / 3 / 1 to 48 / 5 / 1). One rejection is left (`redundant_ancestor`, H03). Uncertain
truth terms: 16; no proposal and no accepted term names one. v1 was not scored at 0.2.0.

**The held-out figure for 0.3.0 is v3**, scored once at `7ea9f690`: see "Held-out v3" at the
end of this file.

**Stress run over the full release** (not a test; 2026-12-06, at the code of 3375268d): every
non-obsolete term under HP:0000118 in `hp.obo` v2025-05-06 (18,507 terms), quoted by its own
name in 13 invented sentence shapes: five with no cue (an exclusion must be accepted with
`negation_unverified`), three the rules read as present (excluded rejected, observed
accepted), three negated (never accepted observed), two with "with a normal ..." or "with
absent ..." after the term (observed accepted). Exceptions: 4 terms. Two names end in a full
stop (HP:0011393, HP:0025123), which ends the sentence before a cue placed after the name;
two names start with "Maternal" (HP:0025719, HP:0100610), which the family rules read as a
side heading when the name is followed by a colon. The first pass of this run found a real
fault, fixed before 3375268d with a test: "There is no <term whose name holds 'no'>" was
accepted as observed (for example HP:0011889, HP:0032287), because the check for "the cue
is part of the term's name" looked for the cue's word in the quote instead of the cue's
place.

### Result, 0.2.0 (r4)

Policy of 2026-12-06 (round 4): a term is rejected only when it disagrees with what a rule
detects; a term a rule cannot assess is accepted with a flag. Since 0.2.0 `hpo_level2.py`
labels the exact-identifier table "agreement with one annotator" and adds a
descendant-tolerant table, rejections by reason against the truth, and flagged terms
against the truth.

**Sets A and B (0.2.0): no number moved from r3.** Set A validated: observed 17 / 0 / 1, excluded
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

### Change from 0.1.0 to 0.1.1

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

**Status as written for 0.1.1 (r2)**, kept for the record: level 2, first part, done on the
reduced route, with the limits below. On set A the validator let no false positive through
for the kinds injected; on set B it rejected no correct proposal. Both statements still
hold for sets A and B at 0.3.0 (r5). They say nothing about unseen reports: see the
development sets and the limits.

### Development set v1 (formerly held out)

**v1 is a development set, not a held-out set.** It was written by an independent agent and
scored blind by the coordinator at 2183dfac (0.1.1). For round 3 the builder was allowed to
read its reports and truth and to turn its sentences into tests, so the numbers below are
fitted to it and do not estimate accuracy on unseen text. The set that followed it, v2, was
scored blind once at 0.1.2 and is a development set too (next sections).

- Set: `/data/scratch/hpo-heldout/v1/` (16 reports, H01 to H16; blind proposals in
  `agent_proposals/`): 75 observed and 49 excluded proband terms and 38 relatives' terms,
  the v1 truth's 16 `uncertain` proband terms left out.
- At 0.1.1 and 0.1.2 it was scored through a converted copy in the level-2 layout, kept in
  a session scratch folder (`heldout/set`). **That copy is not durable** (a reboot or a
  cleanup clears the folder; it was still there on 2026-12-06) **and the script that made
  it is gone** (already missing at 0.1.2). Neither is needed any more: since 0.3.0
  `hpo_level2.py` reads `/data/scratch/hpo-heldout/v1` itself (command under "Command"
  above). Read that way the set gives the same expected terms (75 / 49 / 38, 16 uncertain)
  and the same raw rows as the recorded 0.1.2 run, and the 0.3.0 result is under
  "Result, 0.3.0 (r5)".
- Command of the recorded 0.1.2 run (repeatable only while that scratch copy exists):
  `uv run python skills/hpo-extractor/hpo_level2.py --set <session scratch>/heldout/set --proposals-dir /data/scratch/hpo-heldout/v1/agent_proposals --refs-dir /data/refs --output /data/runs/hpo-level2-r3/44db99fd/v1-development`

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

### v2, scored blind once: 0.1.2 at 7a25fe22 (not released)

v2 was held out for this one score only. The policy of 0.2.0 was chosen after reading its
result, so every later v2 number in this file is a development score.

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

This is the only blind figure in this file, and it belongs to 0.1.2, which was not
released. It is not an estimate for 0.2.0 or 0.3.0.

**What this blind score did not show.** It holds no figure for errors caught: the reviewer
of this run (`/data/scratch/contracts-review/skill1-v2-policy-review.md`) read the 26
context rejections and found no status or subject error by the proposer among them, so the
blind proposals gave the validator nothing of that kind to catch. The drop in false
positives from raw to validated is not a catch rate.

### Development set v2, re-scored after a policy change chosen with knowledge of its results; same proposals; not an estimate for unseen reports

The round-4 policy was chosen after reading the v2 result above, so v2 is now a development
set. The same proposals were validated again by 0.2.0 at 935bc5d7, with the full release:

```bash
uv run python skills/hpo-extractor/hpo_level2.py --set <session scratch>/hpo1/v2q/set --proposals-dir /data/scratch/hpo-heldout/v2/agent_proposals --refs-dir /data/refs --output /data/runs/hpo-level2-r4/935bc5d7/v2-development
```

The set copy `v2q/set` was the v2 truth in the level-2 layout, with each truth term's
quote kept for the tolerant count; it was checked to hold the same terms, case by case, as
the copy the 7a25fe22 score used. It sits in a session scratch folder, which a reboot or a
cleanup clears, so the command above can be repeated only while that folder lasts. Since
0.3.0 the set is read where it lives (`--set /data/scratch/hpo-heldout/v2`, under
"Command"). On 2026-12-06 the direct read was compared with that copy case by case: the
same terms and quotes, 133 observed and 55 excluded proband terms, 31 relatives' terms and
19 uncertain terms left out, which are the counts of the v2 README; and 0.2.0 run again at
0717e219, read directly, gives r4's tables. No v2 sentence was used in a test or in SKILL.md: the round-4 and
round-5 tests use invented sentences. The 0.3.0 rows for v2 are under "Result, 0.3.0 (r5)".

Exact identifier match (primary), agreement with one annotator, validated rows:

| Validator | Class | TP | FP | FN | Precision | Recall |
|---|---|---|---|---|---|---|
| 0.1.2 (7a25fe22, recorded above) | observed | 108 | 41 | 25 | 0.725 | 0.812 |
| 0.1.2 (7a25fe22, recorded above) | excluded | 42 | 3 | 13 | 0.933 | 0.764 |
| 0.1.2 (7a25fe22, recorded above) | relatives | 25 | 8 | 6 | 0.758 | 0.806 |
| + group A (policy: A1 to A4), attributed, never run | observed | 108 | 41 | 25 | 0.725 | 0.812 |
| + group A (policy: A1 to A4), attributed, never run | excluded | 54 | 9 | 1 | 0.857 | 0.982 |
| + group A (policy: A1 to A4), attributed, never run | relatives | 26 | 8 | 5 | 0.765 | 0.839 |
| + group B (bugs: B1, B2) = 0.2.0 (935bc5d7) | observed | 109 | 41 | 24 | 0.727 | 0.820 |
| + group B (bugs: B1, B2) = 0.2.0 (935bc5d7) | excluded | 54 | 9 | 1 | 0.857 | 0.982 |
| + group B (bugs: B1, B2) = 0.2.0 (935bc5d7) | relatives | 29 | 9 | 2 | 0.763 | 0.935 |

The raw rows are unchanged (same proposals). The last three rows are the 0.2.0 run. The
"+ group A" rows are **an attribution, not an ablation**: no validator with group A alone
was ever built or run. They are the 0.1.2 rows plus the decisions that changed because of
group A, found by comparing the two runs' `term_decisions.tsv` proposal by proposal and
attributing each change by its 0.1.2 reason. A build with group A alone need not give
these rows: the release re-check traced that it would also accept V10's relative
exclusion (relatives 26 / 9 / 5, the re-check's trace, not run here). Of 26 proposals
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

**No held-out figure exists for 0.2.0**, and none will: 0.2.0 was superseded by 0.3.0
before v3 was scored.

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
  reading v2's result, and the 0.3.0 decisions after a re-check that read the 0.2.0 run on
  v2. Their scores above are development scores. The only release numbers for 0.3.0 come
  from v3, scored once by the main session by the plan below ("Held-out v3").
- **True observed proband findings are still removed.** The policy review named four that
  0.1.2 removed on v2 (Microcephaly, Relative macrocephaly, Loss of speech, Bilateral
  cryptorchidism). 0.2.0 restored one and still removed three (V03, V05, V15). 0.3.0
  restores Microcephaly (V05) and still removes two, both `status_disagrees_with_context`:
  V03 Bilateral cryptorchidism and V15 Loss of speech, each quoted with a negation word
  ("not", "no") that is part of how the report words the finding itself. The observed
  proband set is the one scored
  downstream, so these are the costly errors. Known shapes that still remove a true
  observed term are in SKILL.md's Gotchas (a whole sentence quoted with a "no" in it; a
  proband sentence that names a partner or a relative). "despite a normal ..." and "after
  a normal ...", listed here at r5, no longer do (r6).
- **No blind catch figure exists.** No blind set has yet shown the validator catching a
  status or subject error that a proposer made: the reviewer found none among the 26 v2
  context rejections of 0.1.2, and 14 of the 19 v1 rejections of 0.1.1 matched the truth.
  Set A's injected status and subject errors are rejected (4
  `status_disagrees_with_context` and 4 `subject_disagrees_with_context` rows), but set A
  was written by the builder, knowing the rules. On v3 the validator rejected five blind
  proposals, all true, and no proposer error; the 39 accepted rows not in the truth were not
  read for status or subject errors, so "no error" is 0 of an unknown number. It rejected 15
  of 40 injected errors ("Held-out v3").
- **A conflict now always keeps the observed side.** Since 0.3.0 a wrong observed term
  survives a true exclusion of its parent; the conflict is listed and the run's status is
  `warning`, nothing more. No set here measures how often that happens.
- **Flagged terms are accepted unchecked.** On v2, 6 of 16 `negation_unverified`
  exclusions are not in the truth; the flags are in `term_decisions.tsv` and `report.md`
  for a human read. `hpo_terms.tsv` and the Phenopacket carry no flag, so a downstream
  skill must not score an excluded term against a gene (SKILL.md, Chaining Partners).
- **Extract path not measured.** No live model call was made through `clawbio.providers`;
  the extract entry point is tested with a stub provider only.

### Held-out v3: scoring plan, fixed before scoring

**Result: run once, at merge commit `7ea9f690` on `monogenic` (0.3.0), 2026-12-06.** Output: `/data/runs/hpo-v3-7ea9f690/` (run log, `v3-blind/level2.md`, `setA/`, `setB/`, `v3-injected/injected_outcomes.json`).

Label: held-out v3, 20 synthetic reports written blind, scored once at `7ea9f690`; agreement with one annotator; injected errors from a seeded script that did not read the validator.

Input note. A first attempt at the same commit was refused at input, before any term was validated: every v3 proposals file broke `hpo_proposals.schema.json`, because the blind proposer wrote `unmapped` items as objects (`{"text", "reason"}`) instead of strings. No result existed to read (every case exit code 2; kept at `/data/runs/hpo-v3-7ea9f690-attempt1-refused-at-input/`). The items were converted to strings `"text — reason"` in copies (`/data/scratch/hpo-heldout/v3-tools/score/unmapped_to_strings.py`; 55 items; terms and every other field unchanged, checked by the script), and the run was repeated once on the copies (`agent_proposals_strings/`, `injected_strings/`). The plan said "one run" and did not provide for an input refusal, so this second run on converted copies is a departure from it; `unmapped` reaches no acceptance decision, so the numbers below do not depend on it.

**1. Blind proposals, exact identifier match (TP / FP / FN, precision, recall)**

| Rows | Observed | Excluded | Relatives |
|---|---|---|---|
| raw | 114 / 25 / 24 (0.820, 0.826) | 44 / 6 / 14 (0.880, 0.759) | 25 / 8 / 11 (0.758, 0.694) |
| validated | 109 / 25 / 29 (0.813, 0.790) | 44 / 6 / 14 (0.880, 0.759) | 25 / 8 / 11 (0.758, 0.694) |

Descendant-tolerant, validated: observed 120 / 15 / 18 (0.889, 0.870); excluded 44 / 6 / 14; relatives 28 / 5 / 8.

**2. Cost of the checks on correct proposals.** The validator rejected 5 blind proposals, all `status_disagrees_with_context`, and all 5 name truth terms: five true observed proband findings removed, no error removed. Flags on accepted blind terms: `negation_unverified` 12 (9 in truth), `family_context_unverified` 3 (3 in truth). No proposal named an uncertain truth term.

**3. Injected errors (40)**

| Kind | Injected | Caught (rejected) | Flagged | Missed |
|---|---|---|---|---|
| status observed→excluded | 12 | 0 | 12 | 0 |
| status excluded→observed | 12 | 8 | 0 | 4 |
| proband→relative | 8 | 0 | 8 | 0 |
| relative→proband | 8 | 7 | 0 | 1 |
| all | 40 | **15** | 20 | 5 |

Headline: 15 of 40 injected errors caught; caught or flagged 35 of 40. Every caught error was rejected `status_disagrees_with_context` or `subject_disagrees_with_context`. Errors that turn a finding into an exclusion, or move a proband finding to a relative, are flagged by design (the rules detect no cue or no family context); none of these 20 was rejected in this run. Four of the five missed errors put an absent finding into the observed proband set with no flag (status excluded→observed), the set that is scored downstream.

**4. Sets A and B at the same commit:** unchanged from the r6 tables above (set A validated observed 17 / 0 / 1, excluded 5 / 0 / 5, relatives 0 / 0 / 4; set B 1.000 everywhere).

**Reading.** On unseen blind proposals, the checks removed five correct observed findings and no wrong one. Their value shows only against injected errors: about three in eight are rejected, and the two error kinds the policy chose to flag rather than reject were all flagged here. A flag is not a detection: on the blind proposals 12 of the 15 flagged terms are truth terms. Three of the five rejected true terms are findings that are themselves an absence (Absent thumb "born without a right thumb", Absent eyebrow "no eyebrows", Inability to walk "He has never walked"); see SKILL.md Gotchas.

The release tag `hpo-extractor-v0.3.0` is on a later commit that differs from `7ea9f690` in documentation only (this file, SKILL.md Gotchas, PLAN.md, BUILD_STATUS.md); the code scored is the code tagged. Per the plan, no rule change follows within this release; v3 is now a development set for the next version.

The plan below is a copy of `/data/scratch/hpo-heldout/v3-scoring-plan.md` (sha256
`27242a4847d22df770e14f3da424733581f61190a50177b80cbf562f3fe2b396`), written by the main session
on 2026-12-06 and copied here on the same day with its headings demoted and nothing else
changed. The builder of 0.3.0 did not open `/data/scratch/hpo-heldout/v3/`.

#### Plan file: hpo-extractor: held-out v3 scoring plan, fixed before scoring

Written 2026-12-06 by the main session, before any run of the validator on v3. Nobody who wrote the validator's rules has read v3's reports or truth.

#### What is scored, and when

- One run, at the commit that is tagged as the release, on the merged code in `monogenic`. The result is recorded whatever it is. No rule change follows from it within this release; any change found necessary goes into the next version, and v3 then becomes a development set.
- The same commit is also run on sets A and B (the bundled level-2 sets), so the three are reported side by side.

#### Inputs (durable paths)

- Set: `/data/scratch/hpo-heldout/v3/` (`reports/`, `truth/`, `README.md`), written blind; self-check `v3-tools/check.py`: 20 cases, 248 terms, 0 failures.
- Blind proposals: `/data/scratch/hpo-heldout/v3/agent_proposals/` (222 terms; phenotype-extractor, Opus 5.5, high; validator not run by the proposer).
- Injected copy: `/data/scratch/hpo-heldout/v3/injected/` with `key.json` (40 injections, seed 20261206; script `v3-tools/inject/inject.py`).
- Scoring code: `skills/hpo-extractor/hpo_level2.py` at the release commit for the blind proposals; `/data/scratch/hpo-heldout/v3-tools/score/score_injected.py` for the injected copy.
- Truth conversion: `hpo_level2.py` reads the v3 truth files directly. Uncertain truth terms are left out of the expected set. An accepted term that matches an uncertain truth term is reported in its own line.

#### Primary results

1. Blind proposals, exact identifier match against one annotator, validated rows. Precision and recall, in three tables: observed proband, excluded proband, relatives. The raw (unvalidated) rows are shown beside them.
2. The validator's effect on correct terms: the number of proposals that match truth and are rejected, by reason. This is the cost of the checks.
3. Injected errors (40). Outcome per injected row: **caught** = rejected; **flagged** = accepted with a flag; **missed** = accepted with no flag. Reported by kind (status observed→excluded, excluded→observed, proband→relative, relative→proband). The headline is caught / 40. Caught + flagged / 40 is shown on a second line.

#### Secondary results

- Descendant-tolerant counts (an accepted descendant of a truth term on the same quote counts as covered).
- Flagged terms against truth, by flag.
- Accepted terms that match an uncertain truth term.

#### Labelling

"Held-out v3: 20 synthetic reports written blind, scored once at <commit>; agreement with one annotator; injected errors from a seeded script that did not read the validator."

#### Builder's notes on the plan (not part of it)

- "`hpo_level2.py` reads the v3 truth files directly" holds for the layout of the v1 and v2
  truth files (their READMEs, "Layout" and "Truth file format"), which 0.3.0 reads and
  tests with an invented set. The builder did not open v3. The main session checked the v3
  truth files by their keys only and reported the v2 layout
  (`{case, terms[{id, label, quote, status, who}]}`).
- An accepted term that matches an uncertain truth term is listed in the section
  "Uncertain truth terms" of `level2.md` (`uncertain` in `level2.json`) and, since a8fa20bd,
  is in no table: neither a true nor a false positive, as the plan says. The same holds
  for a raw proposal and for a rejected one that names such a term (the section counts
  both), so the raw and validated rows are compared on the same footing.
- Flags are kept on rejected rows since 0.3.0. `score_injected.py` reads the decision
  first (caught when it is not `accepted`), so a flag on a rejected row does not change its
  count; only that reading of the script was checked, and it was not run.
