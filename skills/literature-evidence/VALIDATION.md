# literature-evidence: validation

Level 2 of PLAN.md 9.2 for this skill, as restated on 6 December 2026 (shuffled pairs) and on
14 December 2026 ("quoted"). For about 20 published cases with a recorded source paper: the
paper is found with no cutoff, and absent when the cutoff predates it; "quoted" is the ratio
quoted / quotable registered below. "For shuffled gene-phenotype pairs whose two patients
share no observed HPO term, the literature support S of every shuffled pair is below one
supporting line (ln 2.08 = 0.732, a project prior) and below S of the same gene's true pair;
the number of shuffled pairs with any positive row is reported beside it [...]. Every quote
is found in the fetched text".

## The criterion "quoted", registered 14 December 2026

Until version 0.2.0 the plan asked that the paper be "found and quoted", and "quoted" was
counted out of all cases, a case that was not read counting as not quoted. The user decided
on 14 December 2026: "Use abstracts but make sure that this is clearly denoted as a ratio of
quotable vs unquotable evidence."

The registered text is the header of `validation/litev_level2.py`, committed as 52c04d0f
before the held-out retrieval was started and before any held-out case was read. Item 4
was completed the same day, in the commit that brought this section, as the text itself
says. `report` prints the text with the figures:

```text
Criterion "quoted", registered 14 December 2026
Registered before any held-out case was retrieved or read: the 20 held-out cases had been
drawn on 13 December 2026 and nothing else of them existed. Item 4 was completed the same
day, while the held-out retrieval ran and before any of its results was read: a pair
prepared for reading and not graded leaves the criterion not assessable.

PLAN.md 9.2, skill 4, asks: "the paper is found and quoted with no cutoff". The user decided
on 14 December 2026: "Use abstracts but make sure that this is clearly denoted as a ratio of
quotable vs unquotable evidence." From that day "quoted" is measured and judged as follows.

1. Quotable. A case is quotable when the text fetched for its source paper (default arm, no
   cutoff; full text or abstract, whichever was fetched) holds a passage that spells the
   coding change of the case's variant and names the gene: line_1_possible gives 'possible'.
   Code decides this from the retrieval bundle alone; no reader takes part. Every other
   case is unquotable, with its reason: the coding change stands in no passage that names
   the gene, the variant is named only another way, the variant is not named, or the source
   paper was not fetched.
2. Quoted. A case is quoted when its true pair was read and a same-variant row cites the
   source paper with a quote that stands in the fetched text and spells the coding change,
   in a passage that spells it and names the gene (line_1_quoted): the grader's rule for
   that line, asked of the passage as well as of the quote, whatever the row scored. A read
   whose claims file the grader refused is a read without a quote.
3. Figure. "Quoted" is the ratio quoted / quotable over the quotable cases that were read.
   It is printed with the split quotable : unquotable over all cases (by reason, full text
   and abstract apart), the same split of the cases read, the quotable cases that were not
   read (not assessed: neither quoted nor failed) and the plain count of quoted cases out
   of all cases. The ratio is not a rate over all cases and is not printed without them.
4. Pass mark. Every quotable case that was read is quoted: the ratio is 1, over at least
   one case. With no quotable case read, with a case not yet retrieved, with a pair that
   was prepared for reading and is not graded, or with a quote counted in a case that code
   calls unquotable, the criterion is not assessable: neither passed nor failed.

Where this differs from the plan's wording: the plan asks "quoted" of every case, about 20;
here an unquotable case and a case that was not read do not fail it, and are counted beside
the ratio. The mark itself is the plan's: all, with no allowance. "Quoted" is tied to the
same-variant line and to the grader's rule; the plan names no line. "Found" is not changed:
it stays the count of source papers among the fetched documents out of all cases, and a
case whose paper was not fetched is a failure of "found" on record. Which cases are read is
the rule of pairs_to_read, fixed on 6 December 2026 without regard to which are quotable;
it is not changed here.
```

`report` never prints the ratio alone. Three figures stand together:

- **quotable : unquotable**, over all cases: what code finds in the fetched text of the
  source paper. An abstract counts like a full text.
- **quoted / quotable**, over the quotable cases that were read: the criterion. A quotable
  case that was not read is not assessed. An unquotable case cannot fail it and cannot pass it.
- **quoted, plain count out of all cases**: printed so that nobody takes the ratio for a
  rate over all cases.

"Quoted" is narrower than the count of 0.2.0, which took any verified quote of the source
paper on a same-variant claim. `grade` writes both (`source_paper_quoted_by_the_line_1_rule`,
`source_paper_quoted_on_line_1`) and `report` prints the old count beside the new one. On
the demo bundle the two differ: the verified quotes of claim c01 name only p.Ser252Trp
(`test_grade_and_report_tell_a_quote_that_passes_the_rule_from_any_quote_on_the_demo_bundle`).

## Status on 2026-12-14, version 0.2.2

**The figure of record does not exist yet.** It is one run on the merged code over 20
held-out cases (retrieval) and 16 held-out reads. The held-out retrieval was started on
2026-12-14 ("Held-out retrieval" below); nothing of it is reported in this file. The reads
are not to start: the user has not allowed the spend.

What is reported is development data. The retrieval rules, the grading rules and the agent
procedure were changed on these 20 cases, so no figure below is a result of record. Version
0.2.1 changed the validation script, this file and the wording; the skill's own code was
that of 0.2.0. Version 0.2.2 changes the grader's same-variant rule and the function behind
"quoted" ("The same-variant rule from 0.2.2" below); the retrieval is that of 0.2.0, and the
registered text is unchanged. The development figures below are the same under 0.2.2:
`report` of 0.2.2 on the development run prints what `report-v0.2.1.txt` holds, byte for byte.

| Criterion | Development set (20 cases) | Held-out set |
|---|---|---|
| Source paper found (among the fetched documents), no cutoff | 17 of 20 (version 0.1.0: 14 of 20) | retrieval started; not reported |
| Source paper absent under a cutoff at its own date | 20 of 20 | retrieval started; not reported |
| Quotable : unquotable, by code from the fetched text | 4 : 16 of 20 cases | retrieval started; not reported |
| Quoted / quotable, over the quotable cases that were read | no case was read on 0.2.0, 0.2.1 or 0.2.2: not assessable | not read |
| Quoted, plain count out of all cases | no case was read | not read |
| S of shuffled pairs | not read on 0.2.0, 0.2.1 or 0.2.2 (pilot on 0.1.0: one clean shuffle, S 0.073) | not read |
| Every quote in the fetched text | not read on 0.2.0, 0.2.1 or 0.2.2 (pilot on 0.1.0: 115 of 115) | not read |

### The development figures under the registered wording

Printed by `report` of version 0.2.1 for the development run (default arm; the unpacked
`work.tar.gz`), and kept as `/data/runs/lit-level2-dev/report-v0.2.1.txt`. `report` of
version 0.2.2 was run on the same folder on 2026-12-14 and `diff` found no difference. The
lines of the registered text are left out here:

```text
  cases: 20
  quotable : unquotable = 4 : 16 (of 20 cases; decided by code from the fetched text of the source paper, full text or abstract)
    quotable: 4 (L2-COQ7, L2-EIPR1, L2-KLHL20, L2-SEC61A1); full text 2, abstract 2
    unquotable: 16
      source paper fetched, no same-variant quote possible: 13 (coding_change_without_gene 1; other_name_only 3; variant_not_named 9)
        coding_change_without_gene: L2-LZTR1
        other_name_only: L2-GALE, L2-MPV17, L2-STK11
        variant_not_named: L2-ATP6V1A, L2-CAPN1, L2-CHD8, L2-FBXO11, L2-GUK1, L2-NHS, L2-PLS3, L2-PSMD12, L2-RGS9
      source paper not fetched: 3 (L2-IRAK2, L2-SMAD4, L2-TGFB3)
  by the rule of pairs_to_read, shuffle would prepare 8 cases for reading (L2-ATP6V1A, L2-CAPN1, L2-CHD8, L2-COQ7, L2-GALE, L2-LZTR1, L2-NHS, L2-STK11); quotable among them: 1 (L2-COQ7)
  true pairs read: 0 of 20 cases; quotable cases not read: 4 (L2-COQ7, L2-EIPR1, L2-KLHL20, L2-SEC61A1) (not assessed: neither quoted nor failed)
  quoted / quotable, over the quotable cases that were read: no case was read
  quoted, plain count out of all cases: no case was read
  pass mark: every quotable case that was read is quoted; result: NOT ASSESSABLE
```

In words: of the 20 development cases, 4 are quotable (2 by full text, 2 by abstract)
and 16 are unquotable. Of the unquotable, 13 have a fetched source paper in which no
same-variant quote is possible (1 spells the coding change only where the gene is not
named, 3 name the variant only another way, 9 do not name it) and 3 have a source
paper that was not fetched. No pair was read on 0.2.0, 0.2.1 or 0.2.2, so there is no ratio,
no plain count and no verdict. The three reads of the pilot (0.1.0, below) are not restated:
they were graded by other rules, and their three cases are among the unquotable ones here.

By the rule that fixes which pairs are read, the reads would cover 1 of the 4 quotable
development cases (L2-COQ7); see "Open questions", item 1.

## The same-variant rule from 0.2.2

Until 0.2.1 the grader looked for the coding change in the quote alone, and `line_1_quoted`
in the passage as well. From 0.2.2 both ask one function, `same_variant_quote` in
`litev_grading.py`: a quote shows the allele when, in a passage of the cited document that
holds the quote, the coding change stands whole inside the quote and that passage names
the gene. "Whole" is decided by `coding_change_spans` in `litev_clients.py`, from the HGVS
Nomenclature (<https://hgvs-nomenclature.org/stable/>, version 21.1 current, read
2026-12-14; pages in `SKILL.md`, Citations): the number is not part of a longer position
(no digit, `+`, `-`, `*` or `_` before it), the edit is not part of a longer allele (no
letter or digit after it, no repeat count after an inserted sequence), and the name is not
on another reference sequence type. No threshold, tier or contract changed.

What was reproduced, and how:

- **A quote cut inside a longer number: synthetic bundle only.** Passage "The proband
  carried the heterozygous c.2100A>G variant in FAKE1 and had syndactyly and
  craniosynostosis.", claim for `c.100A>G` with the quote "100A>G variant in FAKE1 and had
  syndactyly". Version 0.2.1: counted, value 1.0, at the proposed tier. Version 0.2.2:
  value 0, reason "a quote holds the characters of the coding change of the candidate's
  allele (c.100A>G) only inside a longer name of the passage it stands in (c.2100A>G) ...".
  Test: `test_a_quote_cut_out_of_a_longer_position_scores_zero_with_the_reason`; the
  property `test_property_no_quote_taken_from_a_longer_variant_name_counts_for_the_shorter_variant`
  draws the quote anywhere in such a passage. No reader has made such a claim.
- **A longer position quoted whole: real fetched text, synthetic claim.** The 0.2.1 matcher
  also took `c.-100A>G`, `c.*100A>G`, `c.88+100A>G`, `c.88-100A>G` and the end of a range for
  `c.100A>G`, in a whole passage and without any cut. On the 100 bundles of the development
  run (five per case; 101,522 passages) it found a candidate's coding change in 333
  passages and the matcher of 0.2.2 in 328. The five are one table of PMID 30369941 in the
  five bundles of L2-COQ7 (`c.3G>T`): it lists "SLC25A46 (Nguyen et al.,) c.283+3G>T,
  p.(Ser32Thrfs*4)" and names COQ7 in another row. Two synthetic claims on that bundle (the
  row quoted whole; "3G>T, p.(Ser32Thrfs*4) ..." cut out of it), graded on 2026-12-14 with
  the code of 0.2.1 (`git archive` of commit 65bd6051): both counted, moderate, value 1.0.
  With 0.2.2: both zero, naming `c.283+3G>T`. The source paper of the case (PMID 36454683)
  holds the change whole in 14 of its 96 passages under both versions, so L2-COQ7 stays
  quotable. No reader made these claims: nothing of 0.2.0 or later was read.
- **A gene symbol cut out of a longer one: synthetic bundle only.** "A c.100A>G variant of
  FAKE1" out of a passage about FAKE12 was counted by 0.2.1, because the symbol was looked
  for in the quote. It is now looked for in the passage
  (`test_a_gene_symbol_cut_out_of_a_longer_symbol_does_not_tie_the_quote_to_the_gene`).

These figures are not printed by `report` or `survey`. The count over the development
bundles came from a script outside the repository that applied `mentions_coding` of commit
65bd6051 and of this version to every passage of every `retrieval_bundle.json` under the
unpacked `work.tar.gz`; the two claims were written by hand for that bundle. Neither the
script nor the bundle is in the repository.

What changes for the criterion "quoted": its registered text is unchanged. Item 2 calls
"quoted" "the grader's rule for that line, asked of the passage as well as of the quote";
that is now the grader's rule itself. `line_1_quoted` is narrower than in 0.2.1 in one case:
a quote cut inside a longer name, in a passage that spells the case's variant elsewhere and
names the gene, was "quoted" and is not. "Quotable" (`line_1_possible`) uses the same
matcher and is narrower where a passage holds the change only inside a longer position;
on the development set no case moved (4 : 16 as before). On the held-out set neither
figure has been printed by any version.

One thing moves the other way, and is meant: a quote that stands in several passages of
its document is tested in each, and counts when one of them bears the rule. Version 0.2.1
looked for the gene in the quote and in the first passage that holds it, so a quote without
the symbol whose first passage does not name the gene, and whose second does, was a zero and
now counts. No such quote has been seen. A quote cut after the `c.` of the variant's own
name counts, as it did.

## Which claim gives an item its row, from 0.2.2

Found at gate 1 of this version on 2026-12-14, by the property "more evidence never lowers a
row" (`test_property_more_evidence_never_lowers_a_row`), on synthetic claims only. Two
claims under one item, the same quote: one proposed `supporting` with share 1.0, one
`moderate` with share 0.25. Alone they give a supporting row at 1.0 and a moderate row at
0.25. Together they are one row, and until 0.2.1 the row took the claim of the higher tier:
moderate at 0.25. By the plan's measure (PLAN.md 7.1: ln of the tier's odds times the value)
the row fell from 0.732 to 0.366 when the second claim came. Version 0.2.1 gives the same
answer on the same two claims (run on an export of `monogenic`), so the fault is older than
the same-variant rule above and was not caused by it; the property had not drawn this pair
before.

The rule now: of the counted claims of one item, the one whose row would add most, ln(tier
odds) x value, gives the row its tier and value, and of two that add the same the one of the
higher tier. The odds are the four of PLAN.md 7.1 (`tier_odds` in `litev_defaults.json`);
they are read only to put the claims of one item in order. No cap, tier name or threshold
changed, and the `evidence-row` contract is as it was. Tests: the pair above pinned on the
property in both orders, four cases worked by hand from the plan's table, and a property
that the row of an item adds what its best claim adds alone, in any order.

What moved: the demo's rows are the same (no item of the demo holds claims of two tiers);
one sentence was added to the grading paragraph of `report.md`. `report` on the development
run is unchanged byte for byte (no claims file exists for it).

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

# Development set under the wording of 14 December 2026 (run on 2026-12-14; no network, no model)
mkdir -p /data/scratch/litev-021 && tar xzf /data/runs/lit-level2-dev/work.tar.gz -C /data/scratch/litev-021
$L2 report   --run /data/scratch/litev-021/lit-level2-dev > /data/runs/lit-level2-dev/report-v0.2.1.txt
# the same with version 0.2.2 (2026-12-14): no difference
mkdir -p /data/scratch/litev-022 && tar xzf /data/runs/lit-level2-dev/work.tar.gz -C /data/scratch/litev-022
$L2 report   --run /data/scratch/litev-022/lit-level2-dev | diff /data/runs/lit-level2-dev/report-v0.2.1.txt -

# Held-out set
RUN=/data/work/lit-level2-heldout
$L2 cases    --run $RUN --n 20 --offset 15 --ref d59eca70a26abebb8a8027c3ec2c3a414800d4e2 --not-in /data/runs/lit-level2-dev   # done 2026-12-13
$L2 retrieve --run $RUN      # live, no model, resumable, detached; started 2026-12-14 (see "Held-out retrieval" for the time it takes)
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

## Held-out retrieval

Started on 2026-12-14 at 14:18, after the criterion was committed, detached with
`setsid nohup`:

```bash
cd /data/work/lit-level2-heldout-code-ee7f74a4
setsid nohup .venv/bin/python skills/literature-evidence/validation/litev_level2.py retrieve \
    --run /data/work/lit-level2-heldout > /data/work/lit-level2-heldout/retrieve.log 2>&1 < /dev/null &
```

- The code is a `git archive` of commit ee7f74a4 (branch `skill/literature-evidence-021`,
  version 0.2.1) with its own environment (`uv sync --frozen --extra literature-evidence`),
  so that the job does not depend on a worktree. It is not the merged code yet; the skill's
  own code in it is the code merged as 0.2.0.
- State: `/data/runs/lit-level2-heldout/state.json` (stage, command, PID, log, start time).
  Progress: `/data/work/lit-level2-heldout/state.json`, which the script writes before each
  case and ends with `retrieve done`.
- To resume, run the same command again from any checkout of the branch: finished cases are
  skipped and the services' answers come from the cache in the work folder.
- Time: estimated at launch as one to one and a half hours, from the development runs (1.4
  to 4 minutes per case, with a cache that was partly filled). The first held-out case took
  7 minutes (14:18:28 to 14:25:21 in the job's state file) with an empty cache; at that
  pace the run takes two to three hours.
- When this file was written the job was running. Only its progress had been looked at (the
  case it was at and how many were done), none of its results. Its figures come from `report`
  and are not in this file.
- The archive is version 0.2.1. Its retrieval is that of 0.2.2 (0.2.2 changes no request, no
  ranking and no bundle field), so the bundles it writes are the bundles of 0.2.2. `report`,
  `shuffle` and `grade` on the held-out folder are to be run from the merged 0.2.2 code, not
  from the archive: "quotable" and "quoted" use the matcher that 0.2.2 changed.

## Development retrieval, four arms

Run on 2026-12-13, 12:08 to 13:05, at commit 32bdf6f6 (the retrieval code has not changed
since). Arm `v010` was answered from the cache of 2026-12-06; the other arms asked the
services for what that cache lacked. No service failed in any arm (0 of 20 cases each).

| Arm | What it adds | Source paper among the leads | Among the fetched documents | Full text, abstract | LitVar2 answered | Exact ClinVar record |
|---|---|---|---|---|---|---|
| `v010` | version 0.1.0: the coding name only, leads ordered by number of searches | 17 | 14 | 3, 11 | 0 | 19 |
| `protein` | the protein name of the phenopacket, as a variant annotator would give it | 18 | 16 | 3, 13 | 13 | 19 |
| `clinvar_names` | protein name, dbSNP number and aliases of the exact ClinVar record as search names | 18 | 16 | 3, 13 | 18 | 19 |
| `default` | the lead ranking (`lead_ranking_keys`): versions 0.2.0 and 0.2.1 as shipped | 18 | 17 | 4, 13 | 18 | 19 |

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

`report` applies the grader's rule to the fetched text of each source paper (default arm).
The first row is the quotable cases of the registered criterion; the other rows are the
unquotable ones, by reason:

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
describes version 0.2.0 or 0.2.1.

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
5. `grade`, then `report`. "Quoted" is reported as the registered criterion words it: the
   ratio over the quotable cases that were read, with the split of all 20 cases and the
   plain count out of 20 beside it.
6. A second reader checks every counted same-variant row, every same-variant row behind a
   case that `report` counts as quoted (such a row scores zero when the reader marked the
   case's own patient, so it is not among the counted rows), every counted patient row that
   cites the case's own paper (`counted_patient_rows_citing_source_paper` in
   `pair_results.json`) and every positive row of a shuffled pair: does the quote say what
   the claim says, and is the patient another patient.
7. Spend, to be told to the user before launch: the final review estimated 3.4 million
   tokens for 16 reads at 212 thousand per read, helpers not counted. The retrieval costs
   no tokens.

## Open questions

1. **The reads may cover few quotable cases.** `pairs_to_read` was fixed on 6 December
   2026, before "quotable" existed: three full texts, two found by the fewest kinds of
   search, then alphabetical. On the development set as 0.2.0 retrieved it, it picks 8
   cases of which 1 is quotable (L2-COQ7); the other quotable cases would not be read,
   and the ratio would rest on 1 case. Not applied: reading the quotable cases first. That
   is a change of a registered rule. If it is made, it should be made before `report` is run
   on the held-out retrieval, so that the rule is chosen without knowing which held-out
   cases are quotable.
2. **Access.** The criterion now counts what the access allows; the access itself is
   unchanged: 13 of the 17 fetched development papers came as an abstract. Fetching full
   text from further sources would move cases from unquotable to quotable; it was not tried.
3. **The gene tie in tables.** A table row that spells the coding change in a paper about
   one gene fails the tie when the table does not print the symbol (L2-LZTR1). Accepting
   the document's title as the tie would be a change of a scoring rule; it was not made.
   The tie is also loose the other way: the fetched full text gives a whole table as one
   passage (the table of PMID 30369941 above is 7,130 characters; its row for SLC25A46 and
   its row for COQ7 are one passage), so a row about another gene passes the tie when any
   row names the candidate's gene. With the same
   coding change in that other gene the row would count. Seen as a possibility on that
   table, not as a claim; not changed.
4. **Three source papers are still not fetched.** Not applied: ClinVar's own citations as
   leads (the final review's 3.2, item 5; the link name was not read in the E-utilities
   documentation); a larger cap (readers already cannot hold a median file of 569 kB).
5. **A quote cut inside a longer number. Closed in 0.2.2.** The grader tested the coding
   change on the quote, not on its passage, so a quote that starts inside another allele's
   position (`100A>G` cut out of `c.2100A>G`) read as this allele's. Now the change must
   stand whole where the quote stands in its passage, and the grader and `line_1_quoted`
   ask one function ("The same-variant rule from 0.2.2"). The cut quote was reproduced on a
   synthetic bundle only; the wider fault found with it, a longer position read as the
   shorter one without any cut, on real fetched text with a synthetic claim. Left open:
   the same test for the name of a similar variant on line 2 (`mentions` is asked of the
   quote alone there), and the limits of the matcher listed under "Known limits".
6. **The own paper is most of the literature for a new gene.** The case's patient is the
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
- The matcher of the coding change reads characters, not HGVS: a second allele inside a
  bracket on another reference type (`g.[200C>T;100A>G]`) reads as a bare name; a name with
  the deleted or duplicated bases written out (`c.100delA` for `c.100del`), with a reference
  number printed against it, with a space inside it or with an arrow in place of `>` is not
  found; a bare name directly after a dash is taken for part of a position and not found.
  The gene symbol is found inside a hyphenated symbol (`FAKE1` in `FAKE1-AS1`).
- "Quotable" says what the fetched text and the spelling rule allow, not what the paper
  reports: a paper that gives the variant by its protein name, or in a table that does not
  print the gene symbol, is unquotable. "Quoted" says that a quote passes the same rule,
  not that the passage reports the case's variant in a patient; the second reader checks that.
- One item whose claims are joined only through a claim with two kinds is one row: on the
  model line, a claim tagged `cell_model` and one tagged `rescue_experiment` under one item
  are two rows (moderate and supporting), and a third claim tagged with both makes the
  three one row (moderate). The best row of the line does not fall; the number of rows
  does. Seen on synthetic claims on 2026-12-14 and left as it is: how the rows of one line
  combine is the integrator's. A same-variant claim cannot do this (it has exactly one tag).
- The ratio can rest on one case. `report` prints the denominator and the cases with it.
- Tier weights and the combination of rows are the integrator's. S is an upper bound on
  what PLAN.md 7.2 lets these rows add, not a score.

## Not verified

- Nothing of version 0.2.0, 0.2.1 or 0.2.2 was read by a model: no claims file exists for them
  outside the demo's recorded one. On 0.2.0, `shuffle`, `grade` and the pair part of `report`
  were run end to end on one development case with two claims files that hold no claim. On
  0.2.1, `grade` and `report` were run end to end only on the demo bundle with two
  same-variant claims (a test); `line_1_quoted` has met no claims file a reader wrote for a
  level-2 case. On 0.2.2 the same test passes, and the new rule has met real text only in
  the development bundles, with the two synthetic claims named above.
- Whether "quotable" of any held-out case differs between the matcher of 0.2.1 and that of
  0.2.2 was not looked at: the held-out folder was not opened for this version.
- The HGVS pages were read through a fetch tool that returns excerpts; the grammar file of
  the nomenclature itself was not read. The dash and minus-sign rule is not from HGVS, and
  no such character stood before a candidate's coding change in the development bundles.
- The held-out retrieval had not finished when this file was written, and none of its
  results was read.
- The development set is not pinned to a commit of the store.
- Arm `v010` rests on answers of 2026-12-06 and the other arms partly on answers of
  2026-12-13; a paper indexed in between could move a place in the fetch order.
- Why the full text of L2-NHS does not hold the variant's position was not looked into.
- Whether a counted row means what its quote says has not been checked by a second reader
  on any version.
