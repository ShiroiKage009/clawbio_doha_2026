# Monogenic variant prioritisation: 5-minute pitch for funders

Drafted 6 December 2026. Every number here comes from a demo run that day (commands in
`run_demos.sh`) or from the project files named next to it. The demos use synthetic data only:
FAKE1, FAKE2, FAKE3 and FAKE-CLONE.4 are reserved placeholder genes, not real genes or real patients.

Timing: about 650 spoken words. Five slides, one minute each.

The slide deck built from this outline is a private Claude artifact. It started as 7 slides (the
cover, then the five below with the ask split onto its own slide, speaker text as notes). On the
same day it grew to 15: eight slides on the pipeline's goal, its steps, the evidence, the score,
its rules, the twelve skills and the testing plan, drawn from PLAN.md sections 1 to 9. After the
build session's progress update it has 18: a slide on the two release gates, and demo slides for
the phenotype extractor and the RNA evidence linker. It was then cut to a 10-minute version
of 13 slides, with a citation line wherever a slide names an external dataset or tool:

| # | Slide | Time |
|---|---|---|
| 1 | Cover | 0:15 |
| 2 | The problem | 0:45 |
| 3 | Pipeline overview (absorbs the goal slide) | 1:00 |
| 4 | Phenotype, genome, base score | 0:50 |
| 5 | Three kinds of added evidence | 0:50 |
| 6 | How the score works | 0:45 |
| 7 | Rules that keep the score honest | 0:40 |
| 8 | Demo: test-case builder | 0:45 |
| 9 | Phenotype extractor: tested on unseen reports | 1:00 |
| 10 | Demo: RNA evidence linker | 0:45 |
| 11 | Demo: evidence integrator | 1:00 |
| 12 | Status (absorbs the gates and benchmark slides) | 0:30 |
| 13 | Status by skill: the twelve-skill grid, restored on request | 0:30 |
| 14 | The ask | 0:15 |

About 9 minutes 50 seconds, leaving room for transitions. The skills grid was restored after the
cut, with each skill's state on 6 December 2026: statuses from the board on `monogenic` and the
build session's updates, which the `skill/literature-evidence` and
`skill/cellxgene-census-fetch` branches bear out; the board still lists those two as not started.
To stay near 10 minutes, the status slide drops to 30 seconds and leaves the per-skill detail to
the grid.

Second progress update from the build session (6 December 2026), folded in after the cut:
slide 9 became the phenotype extractor's held-out evaluation (20 unseen synthetic reports;
scores from `/data/runs/hpo-heldout-v2-7a25fe22.log`, demo rerun at 0.1.2 into
`/data/scratch/showcase/hpo-v012/`); slide 10 shows the RNA linker 0.1.1 demo
(`/data/scratch/showcase/rna-v011/`, validation 168 synthetic cases from its VALIDATION.md on
`monogenic`); slide 11's integrator rerun on `105287b3` (`/data/scratch/showcase/integrator-v3/`)
gives the same ranking; the status counts follow the build session's update; the HPO
acknowledgement the HPO licence asks for is on slides 4 and 9.

Third update (6 December 2026): the evidence integrator is released as 0.1.0 (tag
`monogenic-evidence-integrator-v0.1.0`; its demo from `monogenic` into
`/data/scratch/showcase/integrator-v010/` gives the same ranking). Slide 9 now calls v2
"development set v2" and gives the lesson that a held-out set allows one honest look; the decision
that 0.2.0 flags instead of rejects, and that v3 gives the release figure, is now recorded in
`BUILD_STATUS.md` (decisions, 2026-12-06), with the review in
`/data/scratch/contracts-review/skill1-v2-policy-review.md`. On that review, the rows the checks
removed held no clear error (the reviewer's reading, not the truth author's). On the proband's
observed findings the checks removed 4 true findings, and their error catching is shown only on
injected errors (4 of 4). So slide 9's notes treat the precision gain as not shown.

VC version (6 December 2026). The audience is now investors as well as technical listeners. The
deck is 13 main slides plus a 4-slide technical appendix, about 7 minutes 25 seconds presented
(the user removed the market and model slide in the page):

| # | Slide | Time |
|---|---|---|
| 1 | Cover, with a one-line pitch | 0:15 |
| 2 | The problem: market-sized figures, cited | 0:50 |
| 3 | Why this, why now (new) | 0:45 |
| 4 | Pipeline overview | 0:45 |
| 5 | Three kinds of added evidence | 0:40 |
| 6 | How the score works | 0:35 |
| 7 | Rules that keep the score honest | 0:30 |
| 8 | Status by skill (moved here from 11 at the user's request) | 0:25 |
| 9 | Demo: test-case builder | 0:30 |
| 10 | Demo: evidence integrator | 0:45 |
| 11 | Status | 0:25 |
| 12 | Team: names from the user, roles reworded at their request | 0:30 |
| 13 | End card: a work in progress, five next steps as the user wrote them | 0:30 |
| A | Appendix: phenotype, genome, base score; phenotype extractor evaluation; RNA linker | not presented |

Technical slides carry one "Why it matters" line for investors. The problem slide's figures are
from PubMed abstracts read on 6 December 2026: 263 to 446 million people and 71.9% genetic
(Nguengang Wakap et al. 2020, doi:10.1038/s41431-019-0508-0); 25% of probands diagnosed, and
14% of diagnoses needing research plus automated approaches, in the 100,000 Genomes pilot
(Smedley et al. 2021, doi:10.1056/NEJMoa2035790). The team slide is as the user gave it.
The end card's five steps are the user's own (the funding amount was dropped in the page);
"gold cohorts" are the team's families with published variants, used only after privacy controls.
The stand-alone-and-integrated point is on the why, pipeline and skills slides and the end card. No competitor survey was done: do not say "first" or "only".

Palette (6 December 2026): deep teal and coral, chosen by the user. The secondary teal is
#1F7A70, a shade deeper than the #2A9D8F first shown, so pill text on light slides stays legible.

PDF export: `showcase/monogenic-prioritisation-pitch-2026-12-06.pdf`, all 17 slides of deck version 76 (skills matrix at slide 8),
printed with headless Microsoft Edge from the deck sources (`showcase/deck/build_print_html.py`
builds the printable page; speaker notes are left out). The page's own download may differ slightly
in table styling and the pipeline arrows.

Note on sharing: the code is in a public GitHub repository, by the user's decision of
6 December 2026. The deck is a claude.ai artifact that opens only for its owner until it is shared
from the page's Share menu; its source files are in `showcase/deck/project/`. Cut from the
18-slide version: the goal, nine steps, testing plan and release gates slides (the skills grid was
later restored); their sources are in the local history of the `showcase/2026-12-06` branch
(commit afbad03e), not in the public export.

---

## Slide 1. The problem (0:00 to 0:50)

**On the slide**
- A family, a genome, and no answer
- Thousands of variants per trio; evidence spread across papers, RNA and databases
- Tools rank *known* disease genes well; new genes are hard to argue for

**Say**
> When a child has a suspected genetic disease, we can sequence the whole family. The hard part
> comes next: thousands of variants, and the evidence for any one of them is scattered across the
> literature, RNA data and gene databases. Today's ranking tools are good at known disease genes.
> When the cause is a gene nobody has linked to disease yet, a team has to build the case by hand.
> We are building something that does that work, shows it, and lets a scientist check it.

---

## Slide 2. What we are building (0:50 to 1:45)

**On the slide**: one pipeline diagram

```
Medical report ──► phenotype terms (HPO) ─┐
Trio genome ─────► variant calls ─────────┼─► Exomiser base score ─► shortlist
                                          │                             │
             literature · RNA from blood · cell-type expression ◄───────┘
                                          │
                         one score per gene + an evidence trail
```

- 12 ClawBio skills; each runs on its own, and they exchange plain files with fixed formats
- Built on established open tools: Exomiser, nf-core/raredisease, nf-core/drop
- Novel genes are in scope: evidence does not have to be the same published variant

**Say**
> The pipeline takes three inputs: the family's genomes, RNA from the patient's blood and the
> medical report. Exomiser, an established tool, gives each gene a base score. We then add the
> evidence Exomiser does not use: published patients and models, abnormal RNA in the patient's own
> blood, and whether the gene is active in the tissues that match the symptoms. The result is one
> ranked list, and every score comes with the evidence behind it. It is built as twelve separate
> skills, so a lab can take any one of them and use it alone.

---

## Slide 3. Demo 1: test cases with a known answer (1:45 to 2:45). RELEASED

**On the slide**: the demo's case table (`/data/scratch/showcase/synthetic-cases/report.md`)

| Case | Inheritance | Gene | Proband / father / mother |
|---|---|---|---|
| DEMO-DENOVO | new in the child (de novo) | FAKE1 | 0/1 / 0/0 / 0/0 |
| DEMO-COMPHET | recessive, two different variants | FAKE2 | one from each parent |
| DEMO-XR | X-linked recessive | FAKE3 | 1/1 / 0/0 / 0/1 |

- Validation: 20 cases built twice gave identical files, on a synthetic trio and on the public
  nf-core/raredisease test trio (`skills/synthetic-case-builder/VALIDATION.md`)

**Say**
> You can't trust a ranking until you have tested it on cases where you already know the answer.
> We have no solved real cases in scope, so the first skill we released builds synthetic ones. It
> takes a real family's variant file, plants a variant in a chosen gene and gives each family
> member genotypes that fit the inheritance pattern: new in the child, recessive or X-linked. The
> answer goes into a separate key that the tool under test never sees. We built twenty cases
> twice, on two different families, and got identical files both times.

---

## Slide 4. Demo 2: one score, and how it was reached (2:45 to 4:00). RELEASED 0.1.0

**On the slide**: the demo's ranked list (`/data/scratch/showcase/integrator/report.md`)

| Rank | Gene | Exomiser base | Final score | What moved it |
|---|---|---|---|---|
| 1 | FAKE1 | 0.9131 | 0.9997 | literature, RNA outlier, expression; total capped |
| 2 | FAKE2 | 0.4127 | 0.4127 | not expressed in blood: not assessable, so not lowered |
| 3 | FAKE3 | 0.0522 | 0.0487 | RNA evidence against outweighs the support |
| 4 | FAKE-CLONE.4 | 0 | 0 | nothing found (a base of exactly 0 stays 0) |

Rerun on the branch under review (`0a7e40ab`, 6 December 2026, `/data/scratch/showcase/integrator-v2/`);
only FAKE-CLONE.4 changed, from 0.0001, after review removed the base clamp.

- 39 evidence rows → 10 counted, 2 set to zero because Exomiser already counts them,
  4 not assessable, 16 checked with nothing found, 7 matched no scored gene
- Every counted row names its source; a claim without a source and a matching quote scores zero
- Formula: Exomiser base plus evidence, weighted on the published ACMG odds scale
  (Tavtigian 2018), with a cap on the total

**Say**
> This is the integrator, the skill that adds the evidence to the base score. It is released,
> after two independent review rounds.
> Here it ranks four placeholder genes. The top gene gains support from three directions, and the
> total is capped so that no pile of evidence can run away with the score. The second gene shows
> a rule we care about: its RNA could not be measured in blood, and "could not measure" never
> counts against a gene. The third gene's RNA argues against it, so its score goes down. Two of
> the 39 rows were dropped because Exomiser had already counted that evidence, so nothing is
> counted twice. And every number on this slide can be traced, row by row, in the report.

---

## Slide 5. Where we are, and what is next (4:00 to 5:00)

**On the slide**
- Released (2): test-case builder 0.1.0; evidence integrator 0.1.0 (376 tests pass on the
  merged code)
- Built (3): RNA evidence linker 0.1.1 merged (release waits for the `outliers` format to reach
  1.0); phenotype extractor 0.2.0 merged (released with 0.3.0, after v3 is scored once); gene
  knowledge lookup 0.1.1 merged
- In progress (2): literature evidence, cell atlas fetch
- To build: 4 more skills, then the orchestrator that runs a case end to end
- The heavy tools already run here on public test data: Exomiser, nf-core/raredisease
  and nf-core/drop (`BUILD_STATUS.md`, step 0.5)
- Public and synthetic data only. A research tool, not a medical device
- **Our ask:** *[fill in: amount, period, what it buys]*

**Say**
> Where we stand: two skills released, three built, two in progress, four to build, then the
> orchestrator that runs a whole case. Our independent reviews are already catching real
> problems before release. The large tools underneath already run on this machine on
> public test data. Two things we say up front. The evidence weights are informed starting values;
> we calibrate them on the synthetic benchmark once the pipeline runs end to end. And everything
> so far uses public or synthetic data. Real patient data comes only after privacy controls are in
> place. *[Ask.]* Thank you.

*ClawBio is a research and educational tool. It is not a medical device and does not provide
clinical diagnoses. Consult a healthcare professional before making any medical decisions.*

---

## Do not say

- **"99.97 % likely."** The score ranks genes; it is not a calibrated probability
  (integrator `SKILL.md`, Gotchas). Say "ranked first, and here is why".
- **That FAKE1 to FAKE3 are real genes or patients.** They are reserved placeholders.
- **That the phenotype extractor is released.** 0.2.0 is merged, not released; its re-check asked
  for three rule fixes, which 0.3.0 makes. The release figure comes from v3, scored once under
  `/data/scratch/hpo-heldout/v3-scoring-plan.md`, written before any run.
- **That v2 is a held-out set.** Call it development set v2: it has been studied to change the rules.
- **That the checks raised precision on v2.** On review, the rows they removed were not clear
  errors; error catching is shown only on injected errors (4 of 4).
- **A ceiling for genes Exomiser scores near zero.** The earlier "about 0.034" came from a clamp
  that review found and removed; the corrected limit is not settled yet.
- **That it is ready for clinical use, or has found a diagnosis.** No real case has run yet.

## Likely questions

**How do you know it works?**
So far each piece is tested on its own; the end-to-end benchmark on synthetic cases with known
answers comes once the pipeline is assembled (PLAN.md 9.4). That benchmark is also where the
weights get calibrated.

**Why not just use Exomiser?**
We do, as the base. We add what it does not use: RNA from the patient's own blood, and
literature and model evidence that is newer than Exomiser's data or of a kind it has no score for.
We check every evidence row against what Exomiser already counted, so nothing is counted twice.

**Can new evidence rescue a gene Exomiser scored near zero?**
Only so far: evidence can multiply a gene's odds by at most 350, so a very low base stays low.
The exact limit is being settled in the integrator's final review; do not quote a number yet.

**Does the medical report leave the machine?**
In the phenotype extractor's extract mode, yes: the whole report goes to the model provider you
name. Its validate mode and its demo send nothing. The proof of concept uses synthetic reports only.

**What about patient privacy?**
ClawBio runs locally. The proof of concept uses public and synthetic data only. A cloud model
reads the medical report in this proof of concept, behind a fixed file format, so a local model
can replace it later (PLAN.md 2 and 5.2).

**Why are the test cases not "blind"?**
Planted variants can be told apart by reading the raw file (empty INFO column). Tools like
Exomiser score genotypes and annotation, so this does not affect them; it matters only for tests
where a person or an agent reads the raw file (synthetic-case-builder `SKILL.md`, Gotchas).
