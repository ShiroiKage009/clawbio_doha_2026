# literature-evidence: validation

Level 2 of PLAN.md 9.2 for this skill, as restated on 6 December 2026: "For about 20
published cases with a recorded source paper: the paper is found and quoted with no cutoff,
and absent when the cutoff predates it. For shuffled gene-phenotype pairs whose two patients
share no observed HPO term, the literature support S of every shuffled pair is below one
supporting line (ln 2.08 = 0.732, a project prior) and below S of the same gene's true pair;
the number of shuffled pairs with any positive row is reported beside it [...]. Every quote
is found in the fetched text".

## Status on 2026-12-13, version 0.2.0

**The figure of record does not exist yet.** It is one run on the merged code over 20
held-out cases (retrieval) and 16 held-out reads. The cases are drawn; nothing else of it
has run. The reads wait for the user's decision on the spend.

What has run is development data. The retrieval rules, the grading rules and the agent
procedure were changed on these 20 cases, so no figure below is a result of record.

| Criterion | Development set (20 cases) | Held-out set |
|---|---|---|
| Source paper found (among the fetched documents), no cutoff | 17 of 20 (version 0.1.0: 14 of 20) | not run |
| Source paper absent under a cutoff at its own date | 20 of 20 | not run |
| Source paper quoted on the same-variant line | not read on 0.2.0. The fetched text allows it in 4 of 20 (see "What the fetched text allows") | not run |
| S of shuffled pairs | not read on 0.2.0 (pilot on 0.1.0: one clean shuffle, S 0.073) | not run |
| Every quote in the fetched text | not read on 0.2.0 (pilot on 0.1.0: 115 of 115) | not run |

**Expect "found and quoted" to fail as the plan words it.** By code alone, the fetched text
of the source paper holds a passage that spells the coding change and names the gene in 4
of the 20 development cases. In the other 13 fetched papers no reader can write a
same-variant claim that passes: 9 texts do not name the variant at all (8 of them
abstracts). This bounds the held-out result before a token is spent; see "Open
questions".

## Level 1

- `uv run pytest skills/literature-evidence/tests` (recorded and synthetic responses, no network).
- `uv run python scripts/standalone_check.py literature-evidence`.
- Live layout check: `RUN_LIVE_TESTS=1 uv run pytest skills/literature-evidence/tests/test_litev_live.py`
  (five requests to the four services; 5 passed on 2026-12-13).

## Data

- Monarch phenopacket-store, <https://github.com/monarch-initiative/phenopacket-store>
  (BSD-3-Clause). Nothing of it, and no output of a run, is in the repository.
- Rule for a set: every k-th gene folder under `notebooks/` from an offset, and in each the
  first of its first three phenopackets that has one causative sequence variant with a VCF
  record on hg38 and a coding HGVS name, one PMID and at least two observed HPO terms.
- A case is one `candidates.tsv` row (gene, variant, `moi` ANY, `hgvs_c` and, where the
  phenopacket gives one, `hgvs_p`; no rsID) and a `phenopacket.json`. The patient is the
  published individual.

| Set | Store | Rule | Cases | Run folder |
|---|---|---|---|---|
| Development | branch `main` as served on 2026-12-06; **no commit was recorded** | every 30th of 767 folders from offset 0; 24 folders tried | 20 | `/data/runs/lit-level2-dev/` (`work.tar.gz` holds the work folder) |
| Held-out | commit `d59eca70a26abebb8a8027c3ec2c3a414800d4e2` | every 31st of 789 folders from offset 15, without the genes of the development set; 22 folders tried | 20 | `/data/work/lit-level2-heldout/`, state in `/data/runs/lit-level2-heldout/state.json` |

The development set cannot be drawn again by its rule: the store had 789 folders a week
later. Its `cases.json` and phenopackets are kept in the run folder.

## Commands

Every figure in this file is printed by `report` or `survey`, except where a line says otherwise.

```bash
L2="uv run python skills/literature-evidence/validation/litev_level2.py"

# Development set, as run on 2026-12-13 (retrieval only; no model)
$L2 retrieve --run /data/work/lit-level2-dev --arms v010,protein,clinvar_names,default --cutoff-arms default
$L2 report   --run /data/work/lit-level2-dev
$L2 survey   --run /data/runs/lit-level2-prerun      # publication types and tag names in the cached Europe PMC answers

# Held-out set
RUN=/data/work/lit-level2-heldout
$L2 cases    --run $RUN --n 20 --offset 15 --ref d59eca70a26abebb8a8027c3ec2c3a414800d4e2 --not-in /data/runs/lit-level2-dev   # done 2026-12-13
$L2 retrieve --run $RUN      # live, no model, resumable, detached; an estimate of one to one and a half hours (the development runs took 1.4 to 4 minutes per case)
$L2 report   --run $RUN
# only after the user's decision on the spend:
$L2 shuffle  --run $RUN      # picks 8 cases by rule, retrieves their shuffled pairs, writes 16 folders under $RUN/reads/
# one reading agent per folder of $RUN/reads/, following SKILL.md "Agent procedure", writing claims.json in its folder
$L2 grade    --run $RUN
$L2 report   --run $RUN
```

- `retrieve` runs the skill per case with no cutoff and, for the arms of `--cutoff-arms`,
  again with the cutoff at the source paper's own first publication date.
- `shuffle` takes the cases by `pairs_to_read` (of the cases whose source paper was fetched:
  three with full text, two found by the fewest kinds of search, then alphabetical), gives
  each the observed terms of the first case from half the list away that has another gene
  and shares no observed term, and copies both pairs to folders whose names say neither the
  case nor the kind. The key is `$RUN/reads_key.json`; no reader is shown it.
- `grade` computes S per pair: the sum over rows with value above 0 of value times
  ln(odds of the row's tier), capped at ln 18.7 (PLAN.md 7.1; one supporting line is ln 2.08).

## Development retrieval, four arms

Run on 2026-12-13, 12:08 to 13:05, at commit 32bdf6f6 (the retrieval code has not changed
since). Arm `v010` was answered from the cache of 2026-12-06; the other arms asked the
services for what that cache lacked. No service failed in any arm (0 of 20 cases each).

| Arm | What it adds | Source paper among the leads | Among the fetched documents | Full text, abstract | LitVar2 answered | Exact ClinVar record |
|---|---|---|---|---|---|---|
| `v010` | version 0.1.0: the coding name only, leads ordered by number of searches | 17 | 14 | 3, 11 | 0 | 19 |
| `protein` | the protein name of the phenopacket, as a variant annotator would give it | 18 | 16 | 3, 13 | 13 | 19 |
| `clinvar_names` | protein name, dbSNP number and aliases of the exact ClinVar record as search names | 18 | 16 | 3, 13 | 18 | 19 |
| `default` | the lead ranking (`lead_ranking_keys`): version 0.2.0 as shipped | 18 | 17 | 4, 13 | 18 | 19 |

Default arm, further figures:

- Found by decade of the source paper: 2000s 3 of 5, 2010s 9 of 9, 2020s 5 of 6.
- Under a cutoff at the paper's own date: absent in 20 of 20; every publication of the
  bundle certainly older in 20 of 20; the cutoff bundles held 9 to 30 publications.
- Reading files: 149 to 1173 kB, median 569 kB (computed from the run folder, not printed
  by `report`). The ranking did not make them smaller.

What moved, case by case:

| Case | Source paper | 0.1.0 | 0.2.0 |
|---|---|---|---|
| L2-GALE | PMID 30247636 | a lead at place 31 of 104 in the fetch order, not fetched | found by the protein name; place 3, abstract |
| L2-STK11 | PMID 15200509 | found by no search | found by the protein name; place 1, abstract |
| L2-NHS | PMID 30642278 | a lead at place 118 of 148, not fetched | place 3 by the ranking, full text |
| L2-IRAK2 | PMID 39299377 | a lead at place 85 of 126, not fetched | place 35 of 126, **not fetched** (30 are) |
| L2-SMAD4 | PMID 15031030 | found by no search | **found by no search** (176 leads, 9 names searched) |
| L2-TGFB3 | PMID 15639475 | found by no search | **found by no search** (84 leads, 4 names searched) |

The names from ClinVar raised the number of LitVar2 answers from 13 to 18 and found no
further source paper on this set. The three misses that stay are a 2024 paper found only
by the gene-function search and two papers of 2004 and 2005 on much-studied genes.

### What the fetched text allows on the same-variant line

`report` applies the grader's rule to the fetched text of each source paper (default arm):

| The source paper's fetched text | Cases | Which |
|---|---|---|
| holds a passage that spells the coding change and names the gene: a quote can pass | 4 | L2-COQ7, L2-SEC61A1 (full text); L2-EIPR1, L2-KLHL20 (abstract) |
| spells the coding change only in a passage that does not name the gene | 1 | L2-LZTR1: a table row of the full text holds `c.2462T>C p.I821T`; the table does not hold "LZTR1" |
| names the variant only another way | 3 | L2-GALE (the abstract writes "p.R51W (c.C151T, NM_001127621)"), L2-MPV17, L2-STK11 |
| does not name the variant | 9 | eight abstracts, and the full text of L2-NHS, in which neither position number of the variant stands |
| was not fetched | 3 | L2-IRAK2, L2-SMAD4, L2-TGFB3 |

So the limit on "quoted" is mostly access: 13 of the 17 source papers came as an abstract,
and eight of those abstracts name no variant. The spelling rule and the gene tie cost 4
further cases here. The wordings quoted for L2-LZTR1 and L2-GALE and the remark on L2-NHS
come from a look into the bundles; `report` prints the counts and the case names only.

## Pilot of 2026-12-06 (version 0.1.0; development data)

Six reads by `evidence-judge` (`claude-fable-5-2`, effort `high`) on three cases, before
the final review. Kept here because the rules were changed on it; none of its figures
describes version 0.2.0.

- True pairs (ATP6V1A, CAPN1, CHD8): 11, 16 and 16 positive rows; the source paper was
  quoted in all three, on some line.
- Shuffled pairs: 3, 4 and 1 positive rows, all supporting. Two of the three partners
  shared observed terms with the case, so only one shuffle was clean. S as the final
  review computed it: 0.952, 0.659 and, for the clean one, 0.073.
- Quotes: 115 of 115 source quotes of 55 claims were exact substrings of one passage.
- Cost: 1.27 million tokens for six reads (162 to 256 thousand each, helpers of one reader
  not counted), 37 agent-minutes.

What changed after it, each with a test: one family, model or experiment is one row by the
reader's `item`, not by a shared document; a row needs a stated `share`; a same-variant
quote must spell the coding change with the gene in its passage; a patient or model cited
from a review needs the date of the restated report; the case's own patient is marked and
scores zero; excluded terms are shown to no reader; a missing phenotype or an unasked
search is not "nothing found"; shuffled partners share no observed term.

## The held-out reads: protocol

1. Run on the merged code, once. A failure is reported, not redrawn.
2. `retrieve`, then `report`. A case whose source paper is not fetched is a failure of
   "found" on record and is not read.
3. `shuffle` fixes the eight cases by rule and writes 16 read folders.
4. One reader per folder: `evidence-judge` at the model and effort the project sets, given
   its folder (`reading/`, `retrieval_bundle.json`, `candidates.tsv`, `reader_note.txt`) and
   the agent procedure of `SKILL.md`. Readers do not run the grader and do not test quotes
   with code. Both kinds of pair carry the same note.
5. `grade`, then `report`. "Quoted" is counted on the same-variant line, out of 20, with a
   case that was not read not counted as quoted.
6. A second reader checks every counted same-variant row, every counted patient row that
   cites the case's own paper (`counted_patient_rows_citing_source_paper` in
   `pair_results.json`) and every positive row of a shuffled pair: does the quote say what
   the claim says, and is the patient another patient.
7. Spend, to be told to the user before launch: the final review estimated 3.4 million
   tokens for 16 reads at 212 thousand per read, helpers not counted. The retrieval costs
   no tokens.

## Open questions

1. **"Found and quoted" against the access.** With 13 of 17 source papers as abstracts,
   the same-variant line cannot quote most of them under any spelling rule. Options, none
   applied: report "quoted" over the cases where `report` says a quote is possible, beside
   the count out of 20; fetch full text from further sources; restate the criterion. The
   plan gives no pass mark below "found".
2. **The gene tie in tables.** A table row that spells the coding change in a paper about
   one gene fails the tie when the table does not print the symbol (L2-LZTR1). Accepting
   the document's title as the tie would be a change of a scoring rule; it was not made.
3. **Three source papers are still not fetched.** Not applied: ClinVar's own citations as
   leads (the final review's 3.2, item 5; the link name was not read in the E-utilities
   documentation); a larger cap (readers already cannot hold a median file of 569 kB).
4. **The own paper is most of the literature for a new gene.** The case's patient is the
   published individual, so the reader marks that report and it scores zero. Where little
   else is published, S of the true pair can be small; `report` prints the comparison with
   the shuffled pair both ways.

## Known limits

- Whether a published patient is unrelated to this patient, which claims are one item,
  which features a text reports and the date a review restates are the reader's statements.
- That documents were read is the reader's statement (`reviewed`).
- ClinVar is read on the day of the run: the record of the allele when the bundle is made,
  the status of a similar variant when the claims are graded, also under a literature cutoff.
- A paper that names the variant only by its protein change, an rsID or an older numbering
  gives no same-variant row, also when it is the report of this very variant.
- At most 30 publications are fetched per candidate; "nothing found" speaks for those only.
- Level 2 tests one candidate per case, a causal one. It says nothing about how the rows
  of a wrong candidate of the same patient compare; that is the integrator's validation.
- Tier weights and the combination of rows are the integrator's. S is an upper bound on
  what PLAN.md 7.2 lets these rows add, not a score.

## Not verified

- Nothing of version 0.2.0 was read by a model: no claims file exists for it outside the
  demo's recorded one. `shuffle`, `grade` and the pair part of `report` were run end to end
  on one development case with two claims files that hold no claim.
- The held-out retrieval was not started; its 20 cases were only drawn.
- The development set is not pinned to a commit of the store.
- Arm `v010` rests on answers of 2026-12-06 and the other arms partly on answers of
  2026-12-13; a paper indexed in between could move a place in the fetch order.
- Why the full text of L2-NHS does not hold the variant's position was not looked into.
- Whether a counted row means what its quote says has not been checked by a second reader
  on any version.
