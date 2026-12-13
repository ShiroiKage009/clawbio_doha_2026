# Contract changelog

Each contract has its own version. The versioning rule is in `README.md`.

## Current versions

| Contract | Status | Patch |
|---|---|---|
| `case/1.0` | frozen | 0 |
| `phenopacket/1.0` | frozen | 0 |
| `hpo-terms/1.0` | frozen | 0 |
| `variant-calls/0.9` | provisional | 1 (0.9.1) |
| `pedigree/1.0` | frozen | 1 (1.0.1) |
| `qc/0.9` | provisional | 1 (0.9.1) |
| `must-review/0.9` | provisional | 1 (0.9.1) |
| `base-scores/1.0` | frozen | 0 |
| `candidates/1.0` | frozen | 0 |
| `gene-facts/1.0` | frozen | 0 |
| `atlas-slice/1.0` | frozen | 0 |
| `blood-expression/1.0` | frozen | 0 |
| `outliers/0.9` | provisional | 1 (0.9.1) |
| `evidence-row/1.0` | frozen | 0 |
| `truth/1.0` | frozen | 0 |

## 13 December 2026: skills 2 and 8 registered under their new names (patch 1 of five contracts); promotion criteria restated; review and the user's answers

The user rescoped skill 2 to `wgs-input-checker` and skill 8 to `rna-expression-outliers` on 6 December 2026 (`PLAN.md` 5.2): no pipeline is run, WGS arrives annotated and RNA as a gene count matrix. `index.json` and the schemas still named `nfcore-raredisease-wrapper` and `nfcore-drop-wrapper`, which were parked unfinished and never merged, so the drift and chain tests could not find the two new skills. Designed on branch `contracts/producer-rename`, reviewed by the final reviewer the same day (accept with changes), and put to the user. No contract was promoted and no version string changed.

**Agreed by the user, 13 December 2026.**

- The rename is patch 1 of the five contracts below, among them frozen `pedigree/1.0` and the four 0.9 contracts that released skills 10 and 12 carry.
- `schema_fingerprint` is redefined to leave out the lists of writers and readers, which restates the fingerprint of all fifteen contracts in `index.json`.
- Released skill 6 (`cellxgene-census-fetch`) takes the current module copy as 0.1.1, merged and not released on its own.
- The restated promotion criteria, as amended by the answers under "The user's answers" below. The tightened wording of the criteria was written after the answers, to carry them.

**Patch 1 of `variant-calls/0.9`, `pedigree/1.0`, `qc/0.9`, `must-review/0.9` and `outliers/0.9`** (0.9.1 and 1.0.1; the version string in files stays 0.9 and 1.0).

- `x-written-by`, and `written_by` in `index.json`, name `wgs-input-checker` in place of `nfcore-raredisease-wrapper` (four contracts) and `rna-expression-outliers` in place of `nfcore-drop-wrapper` (`outliers`). `x-read-by` and `read_by` are unchanged.
- The provisional notes (`x-provisional`) of the four 0.9 schemas keep their text of the freeze, with every item they listed as unseen. "The wrapper" became "the writer" in two of them, and each gained the name of the skill that is the writer now and a pointer to "Provisional parts" of the README. They say nothing of how skill 2 or skill 8 behaves, since neither is merged. The note of `outliers` also records the user's answer on hand-written tables (below).
- Between the files before and after the patch only two top-level keys differ: `x-written-by` (five files) and `x-provisional` (four files). No constraint, column, `description`, `x-source`, rule or example changed. A file valid before is valid now, and the reverse. `pedigree/1.0` is frozen; its one change is the writer's name.

**Why a patch and not a version bump.** The README defines a patch as a change that alters neither what is valid nor what a field means, with an unmoved `schema_fingerprint` and no drift failure. Which skill writes a file is neither. A bump would have changed the version string of five contracts, the first line of their files and every fixture, and reopened skills 3, 9, 10 and 12, with gates 1 and 2 again for released skills 10 and 12, for a rename.

**Tooling, which is no part of a contract.** `_NOT_NORMATIVE` gains `x-written-by` and `x-read-by`, so `schema_fingerprint` leaves the two lists out. Before, they were inside the fingerprint, and the rename would have failed the drift test of every skill that carries one of the five schemas, against the README's own definition. `index.json` is the authority for who writes and reads; a schema repeats it; no rule reads it. A skill's copy of the module that holds the earlier `_NOT_NORMATIVE` is not drift: the drift test computes fingerprints with the canonical module, and no skill calls the fingerprint functions.

**The rule covers a rename only** (review, M3). A rename is the same skill under a new name with the same files to write or read. Adding or dropping a writer or a reader moves no fingerprint either, and is still a change that edits `index.json`, both schema lists and, for a 0.9 contract, the hand-kept "Carried by" table, and that every skill already carrying the contract checks. README, "Who writes and who reads".

**Evidence that the patch changed nothing a schema accepts** (review, M1). The five files as they stood before the patch were taken with `git show 6d0e7b3e:contracts/schemas/<name>.schema.json`. Their sha256 is the `schema_sha256` that `index.json` pinned at that commit. The corrected function gives the pre-patch bytes and the patched file the same fingerprint:

| Contract | sha256 of the file before | after | fingerprint of the bytes before, corrected function | of the patched file | top-level keys that differ |
|---|---|---|---|---|---|
| `variant-calls` | `f193ae023519` | `f619d3b82724` | `9acd22c56634` | `9acd22c56634` | `x-provisional`, `x-written-by` |
| `pedigree` | `38d6e1277a92` | `babca80f531a` | `ae9808931313` | `ae9808931313` | `x-written-by` |
| `qc` | `f2ccc434e897` | `8073fc70edb5` | `609e59e07559` | `609e59e07559` | `x-provisional`, `x-written-by` |
| `must-review` | `381cf515c318` | `e8266bba572f` | `e5ff59d45880` | `e5ff59d45880` | `x-provisional`, `x-written-by` |
| `outliers` | `4c6a08cd516d` | `88b4303dfa51` | `fce8f33c4b1f` | `fce8f33c4b1f` | `x-provisional`, `x-written-by` |

`tests/test_contracts.py` pins the three values of the files before the patch (`BEFORE_PATCH_1`) and fails if a patched file's fingerprint is another. The second piece of evidence is the drift script run on this branch before any skill's copy was touched, so over the copies the skills took before the patch (`uv run python scripts/contract_drift.py`, exit 0):

```
PASS cellxgene-census-fetch
PASS exomiser-prioritizer
  WARN exomiser-prioritizer: schemas/pedigree.schema.json differs from contracts/schemas/pedigree.schema.json only in text that says nothing about validity (same schema_fingerprint, a patch); copy the current file
  WARN exomiser-prioritizer: schemas/qc.schema.json differs from contracts/schemas/qc.schema.json only in text that says nothing about validity (same schema_fingerprint, a patch); copy the current file
  WARN exomiser-prioritizer: schemas/variant-calls.schema.json differs from contracts/schemas/variant-calls.schema.json only in text that says nothing about validity (same schema_fingerprint, a patch); copy the current file
PASS gene-knowledge-lookup
PASS hpo-extractor
PASS monogenic-evidence-integrator
  WARN monogenic-evidence-integrator: schemas/must-review.schema.json differs from contracts/schemas/must-review.schema.json only in text that says nothing about validity (same schema_fingerprint, a patch); copy the current file
PASS rna-evidence-linker
  WARN rna-evidence-linker: schemas/outliers.schema.json differs from contracts/schemas/outliers.schema.json only in text that says nothing about validity (same schema_fingerprint, a patch); copy the current file
PASS synthetic-case-builder
  WARN synthetic-case-builder: schemas/must-review.schema.json differs from contracts/schemas/must-review.schema.json only in text that says nothing about validity (same schema_fingerprint, a patch); copy the current file
  WARN synthetic-case-builder: schemas/pedigree.schema.json differs from contracts/schemas/pedigree.schema.json only in text that says nothing about validity (same schema_fingerprint, a patch); copy the current file
  WARN synthetic-case-builder: schemas/qc.schema.json differs from contracts/schemas/qc.schema.json only in text that says nothing about validity (same schema_fingerprint, a patch); copy the current file
  WARN synthetic-case-builder: schemas/variant-calls.schema.json differs from contracts/schemas/variant-calls.schema.json only in text that says nothing about validity (same schema_fingerprint, a patch); copy the current file
7 skills checked, 0 with drift
```

Every warning is a pre-patch copy that the canonical function fingerprints as `index.json` pins it. This run cannot be repeated once the skills have taken the current files, which is why the values are also pinned in the test.

**`index.json` restated.** Because the function changed, `schema_fingerprint` is restated for all fifteen contracts. The table below is that restatement and shows nothing about the patch: the left column is the earlier function, the right one the corrected function. `schema_sha256` changed for the five patched files only. Every `rules_sha256` and `shared_rules_sha256` is unchanged.

| Contract | `schema_fingerprint` pinned before (earlier function) | pinned now (corrected function) |
|---|---|---|
| `case` | `ab0c4d9d7e55` | `7d8743f0aaa5` |
| `phenopacket` | `dc1133f59c08` | `7c890b0bdf69` |
| `hpo-terms` | `1826a5d93761` | `0d55a6dada3b` |
| `variant-calls` | `f88495604f84` | `9acd22c56634` |
| `pedigree` | `46300ac767c0` | `ae9808931313` |
| `qc` | `b4a831c51300` | `609e59e07559` |
| `must-review` | `b77af3aa56b1` | `e5ff59d45880` |
| `base-scores` | `7e9b3c9d6cfb` | `616982c52289` |
| `candidates` | `fc41f88e2419` | `78e8adb92558` |
| `gene-facts` | `3bd7f3487006` | `d4e3efa2e380` |
| `atlas-slice` | `783dc7a584bf` | `1e0626b6be0d` |
| `blood-expression` | `3914edf3d83b` | `ee6f7a0b33b1` |
| `outliers` | `931aecdb9e57` | `fce8f33c4b1f` |
| `evidence-row` | `c77053b6b356` | `285595c26855` |
| `truth` | `b0e2df797d92` | `9c826f3291c5` |

**What the skills need** (checked on a scratch copy of the tree; no skill folder is changed on this branch).

- Skills 3 (`exomiser-prioritizer`), 6 (`cellxgene-census-fetch`) and 9 (`rna-evidence-linker`) each have a test of their own, in `tests/test_catalog_consistency.py`, that asks for byte-identical copies. It fails with this branch alone. The copies are therefore replaced in the same merge, by the main session: skill 3 takes the three schema files and the module, skill 9 the `outliers` schema and the module, skill 6 the module. Skill 6 carries none of the five contracts; its copy changes in the tooling lines only, and it becomes 0.1.1, merged and not released on its own (user, 13 December 2026).
- Released skills 10 and 12 have no such test and pass the drift test with the warnings above. They are not reopened: they take the current schema files at their next release.
- The unmerged skills 2 and 8 take the current copies on their branches before gate 1.
- The branches of skills 4 (`literature-evidence`) and 7 (`phenotype-expression-matcher`), still being built, carry none of the five contracts; each has the same test on its module copy and takes the current module when it next takes the working branch.

**Promotion criteria restated ("Provisional parts").** The criteria of the freeze waited for runs of nf-core/raredisease and nf-core/drop by the two wrappers, which will not happen. Restated: a contract is confirmed by the file its writer produces from real input on merged code, and by its reader reading that very file. "Real output" therefore now means a file the writer wrote and validated with its own schema copy, which shows that the writer conforms; it no longer means a pipeline's results folder made here. A part that no obtainable input shows may be frozen unseen only after a recorded search for a public example, and is then flagged. Per contract:

- `outliers`: skill 8's expression rows from an OUTRIDER fit on a public whole-blood matrix of at least 50 samples; skill 9 reading them and writing a row that `check_file_sources` accepts; every row's call compared with OUTRIDER's own `aberrant` flag, a check that can fail. Splicing and allelic rows and `gene_split_reads` have no writer in the project; the call criteria of FRASER and MAE cannot be checked by any run of the project.
- `must-review`: skill 2's file from the step 0.5 results folder; skill 10 reading it; for SMN1, an expanded or filtered repeat, a Stranger status other than `normal` and a MitoSAlt event, a recorded search for a public positive example.
- `qc`: skill 2's file from real input with a sex check and a contamination estimate for every sample; skill 3 reading it; what a check holds when the writer estimates it itself. The sex check may be skill 2's own estimate from a caller's VCF, for which there is no upstream layout to compare.
- `variant-calls`: skill 2's manifest from the step 0.5 results folder; skill 3 running Exomiser from it; what a reader may rely on in `callers` and `normalised`; a whole-genome manifest if a public aligned and annotated trio is available.

**What the criteria mean for releases, said plainly.**

- `qc`: criterion 1 has no input on disk. The step 0.5 results folder holds no sex check and no contamination table, and no aligned whole-genome trio is on the machine. By release rule 1, skills 2 and 3 cannot be released until `qc` is 1.0. The user decided on 13 December 2026 how the input is made (answer 2 below); until it exists and criterion 1 is met on it, skills 2 and 3 stay unreleased.
- `must-review` and `outliers` can reach 1.0 only with unseen parts flagged, unless a search finds public examples. For `must-review` those are SMN1 copy number, whose columns have no source, and every positive finding (an expanded repeat, a filtered record, a MitoSAlt event). For `outliers` they are the splicing and allelic rows, `gene_split_reads` and the call criteria of FRASER and MAE.

**The user's answers, 13 December 2026** (README, open questions 6, 10 and 12, and the criteria).

1. The patch, the fingerprint definition and skill 6 as 0.1.1: agreed, as listed at the top.
2. `qc` (review H1; questions 6 and 10). For validation only, a public aligned whole-genome trio is obtained and a contamination tool and a sex-check tool are run on it, and nothing else, to make the input skill 2 reads. This is not a pipeline in any skill. The requirement of a contamination estimate for `pass` is unchanged. Criterion 1 of `qc` names this input, which is not obtained yet; the data set and the tools are chosen from the provider's metadata and the tools' documentation, and none is chosen. Left open as question 14: skill 2 also needs a small-variant VCF of the trio and a coverage output, and the answer names two tools only.
3. Unseen parts (review H2 and H3). A contract may be frozen with unseen parts listed, and only after a recorded search for a public positive example. Criterion 3 of `must-review` and criteria 3 to 5 of `outliers` are tightened: for each unseen part the record says where the search looked and what it found, a part without a record blocks the promotion, and an unseen part is flagged in the schema notes, the README and the report of every skill that reads the contract. Criterion 3 of `outliers` is now a check that can fail for expression calls (the comparison with OUTRIDER's own flag). For splicing and allelic calls it cannot be made, because the project runs neither FRASER nor MAE; the README says so, and the reading of their sources at the pinned versions is part of the recorded search (question 13, still open).
4. Hand-written tables (review M4). A splicing or allelic table written by hand from DROP's results is out of scope: not an accepted input, and RNA evidence against a gene cannot come from one. The README and the note of `outliers.schema.json` say so. `user` is not added to `written_by` of `outliers`. Four points that skill 9's review had left for the promotion arose on that path alone and are closed as out of scope (criterion 5 of `outliers`). Not changed by this: no rule can tell who wrote a file, so such rows still validate; whether a rule or skill 9 refuses them is looked at in the promotion review.

**Review of 13 December 2026, and what was done.**

- H1 to H3 and M4: put to the user; the answers are above. README lines that still rested on a DROP run (`gene_split_reads`; the closed shape of `call_cutoffs` under "Known limits") now say what the scope change left and point to open questions 12 and 13.
- H4: the copies of skills 3, 6 and 9 go into the same merge (above).
- M1: the pins of the pre-patch bytes and the quoted drift run (above). The earlier test rebuilt "the file before" from the current file and is replaced.
- M2: the four notes cut back (above). `outliers.schema.json` still describes a file filled from a DROP run, in its `description` and several `x-source` notes; rewording them is not a patch, so they wait for the promotion (README, open question 11).
- M3: the rule narrowed to a rename (above).
- L1, L2, L4: the test that pins the skill names says that it pins a list and does not read the plan; two stale messages in tests corrected; this entry no longer says that no note changed.
- Not acted on, for the main session or the promotion: M5 (the confirming run of `variant-calls` on a cut reference with the QC gate set aside must be recorded as a contract check, never as a ranking), L5 (numbers quoted from unmerged branches, labelled as not counted), L6 (whether a planted outlier is allowed in criterion 1 of `outliers`) and L8 (stale text in `PLAN.md`, the board, skill folders and two scripts).

**README.** "The files", "Rules and fingerprints" (who writes and who reads; what a patch is), the notes on `variant-calls` and on RNA evidence, "Provisional parts", open questions 3, 6 and 9 to 14, "Known limits" (one item), "Versioning" and rule 4 of "Provisional contracts and releases".

**Tests.** The lists of writers and readers are outside the fingerprint, and a column of the same name is not; each patched schema has the fingerprint of its pre-patch bytes; `index.json` names only the twelve skill names pinned in the test; patch numbers are pinned; the provisional notes name the current writers, keep their unseen items and state no skill's behaviour.

Nothing is promoted: both writers are unmerged, so no criterion is met on merged code, no reader has read a file its writer wrote from real input, the validation input of `qc` does not exist yet, and no search is recorded.

## 6 December 2026: skill 10's gate rules after its final review

README text only. No schema, rule or fingerprint changed, and no version moved; `index.json` is unchanged.

**README.** "A base of 0 or 1": a base inside 0 and 1 is used unchanged, and only an exact 0 or 1 gets a logit by skill 10's named margin; genes are ranked on the logit of the score. The floors and ceilings skill 10 applies are keyed by kind of call and by scope, and the exemption for an entry with no effect cut-off holds for expression calls on `zScore` and `l2fc` only. "Evidence about one variant" names its one exception: an RNA row for a gene voids every RNA row against that gene citing the same outlier table. "A gap" names the two gap kinds skill 10 adds. The earlier text, written before skill 10 was built, moved every base into an interval and keyed floors by statistic name alone, which the final review showed reorders real bases and leaves two loopholes.

## 6 December 2026: wording of skill 10's rule for RNA rows that share an outlier line

README text only. No schema, rule or fingerprint changed, and no version moved; `index.json` is unchanged.

**README.** "One observation, several rows" and the accepted limit on one variant per RNA row now state the rule skill 10 applies: per base row and per sign, the heaviest group of joined rows in which no two cite the same outlier line is counted, and the other rows are reported as covered. The earlier text, recorded in the entry after the fifth review, refused a set of rows that disagreed in lines, `value` or `tier`. That let one more row lower a score, so skill 10's final review replaced it before skill 10 was merged. What skill 9 must write is unchanged.

## 6 December 2026: revision after the fifth review

Still before any skill carries a schema, so the 1.0 contracts named below were corrected in place. No contract was promoted. The patch numbers stay 0.

**`evidence-row/1.0`.**

- `check_file_sources` asks for the schema of a contract only when a row cites a file of it, and calls a contract's support rule only for the rows that cite it. Before, it returned an error for every contract with a support rule whose schema the reader did not hold, so skill 9, which carries no `atlas-slice` schema, and skill 7, which carries no `outliers` schema, could not check their own rows with their own schemas. A cited contract without a schema is still an error. `cited` is never empty when a rule is called.
- The gene tie of a `public_table` source also accepts a cell that is an Ensembl identifier of the gene followed by a dot and a version number. A symbol or an HGNC identifier with a suffix is not accepted.
- A `public_table` source that names a file which states a contract is refused; such a file is cited as a `file` source.

**`base-scores/1.0`.**

- `base_took_human_data` is true when the row's human phenotype score is above 0, whatever `hiphive_sources` holds; and when the row lists a disease and the run used the human source. An empty `hiphive_sources` is Exomiser's default, all four sources, and no longer reads as "no human source". Before, an empty list made the helper false for every gene, so every human report older than the release would have counted on top of the base.
- `_check_base_scores` refuses a row whose `hiphive_sources` names sources and which has a sub-score above 0 for a source that is not among them. Three runs of Exomiser 15.1.0 on its Pfeiffer example, alike except `runParams`, show that a source that was not run leaves its column of `genes.tsv` at 0 on every row.
- The description of `hiphive_sources` says what an empty list means.

**Tooling, which is no part of a contract.** New `unlisted_definitions(module_path)`: the top-level names a copy of the module defines outside `RULES`, `SHARED_RULES` and `TOOLING`. The drift test of step 0.6 refuses a copy for which it is not empty, because `check_file_sources` finds a support rule by its name.

**README.** A skill checks its own rows with its own schemas. Under-coverage makes a row not assessable only where nothing was called; a called outlier is evidence for whatever the read support. For the integrator's first gate: counted RNA rows that share a cited outlier line cite the same set of outlier lines and carry the same value and tier, such a set counts once per base row, and a set that disagrees is reported and not counted (the property now reads "never changes"); an entry of `call_cutoffs` without an effect statistic. Known limits: the closed shape of a `call_cutoffs` entry is accepted, with the bump a third criterion would cost, and is checked at the promotion of `outliers`; no GTEx table has been read. The `inheritanceFilter` paragraph is corrected from four analyses of one VCF: Exomiser 15.1.0 writes header-only tables when an analysis runs neither `inheritanceFilter` nor `omimPrioritiser`, and either step brings the rows back; the earlier text named the inheritance filter alone and said the files on disk did not isolate the cause. The module docstring says "must" where the README does.

## 6 December 2026: revision after the fourth review, and the Exomiser run on a structural and a mitochondrial variant

Still before any skill carries a schema, so the 1.0 contracts named below were corrected in place. No contract was promoted. The patch numbers stay 0.

**`evidence-row/1.0`.**

- An RNA row names at most one variant, and a counted one exactly one. A row that named two could pass the splice check through one and join the base through the other. A candidate with two variants has one RNA row for each; the FAKE2 example is now two rows.
- New field `call_cutoffs`, required on an RNA row with a positive value and absent elsewhere: one entry per called-outlier tag with `tag`, `p_statistic`, `p_at_most`, `effect_statistic` and `effect_at_least`, copied from the cited line of the outlier table. The integrator holds its own ceiling and floor for them. The entries have names of their own because this contract names no column of `outliers/0.9`.
- New source type `public_table`: one whole line of a public tab-separated table, pinned by `database`, `release`, the file's name and its `sha256`, with the optional new field `header`. A counted `anatomy_expression` row cites the atlas slice manifest or such a line; a counted `celltype_expression` row still cites the manifest. The example row cites a synthetic table under the header of the Human Protein Atlas file `rna_tissue_consensus.tsv`.
- `check_file_sources` returns an error where it used to skip: no schema for the cited contract, a line that cannot be read, a support rule that cannot run. A JSON document cited by pointer is held to the row's case and genome build, as a cited line is.
- `check_file_sources` no longer names or calls any rule of another contract directly. It finds each contract's support rule by its name, `_<contract>_support`, and calls it as `rule(row, cited, context)`. That call is frozen with this contract; a support rule can change its body, its helpers and their arguments without changing the fingerprint of `evidence-row`.
- The wording of `rna_no_outlier`, `splice_prediction` and `anatomy_expression` in `x-basis-tags` is the README's.
- Examples: the FAKE-CLONE.4 RNA row is not assessable (9 split reads over the gene, below the example cut-off; its variant is not scored for splicing, which is not "no effect predicted"); one `anatomy_expression` row; `call_cutoffs` on the positive row.

**`candidates/1.0`.**

- `check_splice_prediction` requires the score at or above the cut-off for every variant the row names, and refuses a tagged row that names none.
- New rule `_candidates_support`, the contract's support rule. `split_exomiser_genotype` is no longer a rule of this contract.

**`outliers/0.9`.**

- `_outliers_support` validates each cited line before it uses it and reads a call only from `true` or `false`; a cell such as `TRUE` or `False` supports nothing. It checks that a positive row's `call_cutoffs` are those of the cited line. A table with a line that cannot be read, or with a proband line that does not say whether it is an outlier, supports no evidence against.
- New promotion criteria: a statistic whose computation changes gets a new name; a rule over several rows goes into the contract's own `check_...` function; the examples of `evidence-row` that cite the table are regenerated as a patch of `evidence-row`.

**`atlas-slice/1.0`.** `_atlas_slice_support` has the frozen signature of a support rule. Its rule is unchanged: a counted expression row that cites the manifest cites its `/file`.

**`base-scores/1.0`.** `base_took_human_data` is false when the run lists its hiPHIVE sources without `human`. `genmod_rank_score` is no longer a rule of this contract.

**Shared definitions.** Unchanged. A run of Exomiser 15.1.0 confirmed both forms of the variant key and the `MT` contig: `10-123300000-123310000-N-<DEL>_AD` and `MT-3460-G-A_MT` in the `ID` column of `variants.tsv`. Symbolic alleles other than `<DEL>`, and breakends, are still unseen.

**Tooling, which is no part of a contract.**

- `genmod_rank_score`, `split_exomiser_genotype` and the new `split_exomiser_variant_id` are parsers of upstream formats that only skill 3 calls. They are in `TOOLING`; a correction to one changes no fingerprint.
- `rule_fingerprint` and `fingerprints` take the path of a copy of the module, so the drift test fingerprints each skill's copy with the canonical tooling.

**README.** A skill that carries a contract with rules must carry the module copy. Frozen rule text, docstrings included, is edited only with a version bump. The frozen support-rule signature. Decisions for the integrator's first gate: a ceiling and a floor for the call cut-offs of a positive RNA row; a statistic without a default is reported and not counted; evidence about one variant never moves a base row that rests on another; one observation written for two variants counts once. Accepted limit: the closed lists of read-support scopes and outlier kinds, with the bump they would cost. For skill 3: keep Exomiser's `inheritanceFilter` step.

**Tests.** The test that asserted sentences of the README is replaced by tests of behaviour, and one comparison of the README's table of rules with `RULES`.

## 6 December 2026: revision after the third review, and comparison with the nf-core/raredisease output

No skill carries a schema yet and none has been released, so the 1.0 contracts named below were corrected in place a last time. `outliers`, `qc`, `variant-calls` and `must-review` stay at 0.9: no contract was promoted in this revision, and a promotion is a reviewed step of its own.

**The rules of `contract_io.py` are part of the contracts.**

- `RULES` in the module names, per contract, the functions and constants that are part of it; `SHARED_RULES` what every contract rests on; `TOOLING` what judges nothing. A test keeps every definition of the module in exactly one of the three.
- A rule that reads two contracts belongs to the one that is read against. The checks on a row of RNA evidence moved under `outliers`, the check of a splice score under `candidates`, the check that an expression row pins its slice under `atlas-slice`. `evidence-row/1.0` says only that a file source is checked by the rules of the contract it cites.
- `index.json` pins, per contract, the schema file's checksum, a fingerprint of what the schema accepts, the names of its rules and a checksum of their source text, and once the checksum of the shared rules. The drift test of step 0.6 compares, per skill, the fingerprints of the contracts that skill carries.
- A change that alters neither validity nor meaning is a patch (1.0.1): `patch` in `index.json`, no new version string, no drift failure. Anything else bumps.

**`evidence-row/1.0`.**

- `read_support` is a list of entries with `statistic`, `scope` (`gene` or `junction`) and `cutoff`. Evidence against needs at least one gene-level entry, and the cited line has to meet every entry. Reads on the one junction a FRASER row reports never suffice.
- New field `splice_cutoff` (`score_name`, `cutoff` above zero), required with the tag `splice_prediction` and absent without it. The cited line of `candidates.tsv` must carry that score at or above the cut-off; a score of 0 or below the cut-off refuses the row. `check_splice_prediction` is public, so that the integrator can repeat the check on the whole file.
- `published` is defined: the earliest date the item was publicly available. A source that restates an earlier report takes that report's date, and the earliest source of an item decides.
- A `published_patient_same_variant` row is never negative.
- `anatomy_expression` follows the same citation rule as `celltype_expression`, and a counted expression row cites the manifest's `/file` entry, which pins the slice by checksum.
- A positive RNA row with two called-outlier tags cites a called line for each.
- A `database` source whose name holds "clinvar" anywhere, in any capitals, is refused.
- A line of a reference table made outside a case (`blood_expression.tsv` with an empty `case_id`) may be cited by a row of any case.
- The example's gene-level rows name no variant. The example cut-offs are illustrations, not defaults.

**`outliers/0.9`.**

- New column `gene_split_reads`: the sample's split reads over the gene, computed by skill 8 from the FRASER dataset the run saves. It is not a DROP column and is marked provisional. The junction columns are marked as junction-level read support (`x-read-support`).
- New column `other_gene_names`: MAE's `other_names`, and the other genes FRASER reports the same junction under. A called outlier under one of these names blocks evidence against.
- `padj_cutoff` is below 1 and `effect_cutoff` above 0. The cut-offs of the DROP test profile, 1 and 0, are refused.

**`base-scores/1.0`.**

- The mark `x-provisional-source` is gone; parts no real output has confirmed are listed in the README's known limits.
- `genmod_rank_score` is confirmed on real ranked VCFs: GENMOD writes `RankScore` as `family_id:rank_score`, and `genmod_rank_score` in the module reads the family's number. The column itself is unchanged.
- `base_took_human_data` is new: an older human report is zeroed as already in the base only when the base took human data for the gene. The rule is a decision for skill 10's first gate, with two worked examples.

**`candidates/1.0`.** `spliceai_score` is marked as a splice score (`x-splice-score`), which is what `splice_cutoff` may name.

**`blood-expression/1.0`.** Marked as a reference table (`x-reference-table`).

**`truth/1.0`.** `gene_first_disease_report` null is stated to mean "unknown", never "no report".

**`must-review/0.9`, revised against real output.** Compared with the ExpansionHunter, Stranger and structural VCFs and the mitochondrial screen files of the nf-core/raredisease 4.0.0 test profile.

- The row key gains `measure`. New columns: `value_intervals`, `locus_coverage`, `filters`, `catalogue_normal_max`, `catalogue_pathologic_min`. `tool_call` became the list `tool_calls`, `moi` became `inheritance_mode` (the catalogue's own text), `disease_ids` became `disease_label`.
- A locus that fails its filter is `not_assessed` and never a call. A `nothing_reported` row names, in `reference_source`, the catalogue of the loci it speaks for.
- New status `measurement` for a number the pipeline writes for every sample. The three numbers of the mitochondrial screen are measurements and are refused under any other status.

**`qc/0.9`, revised against real output.** Compared with peddy's, mosdepth's and Picard's files of the same run.

- New fields `region` and `source_file`. `value` and `expected` may be true or false, as peddy's verdict columns are, and `expected` may be a number.
- A passed or failed check has a value; a check that could not run says why; a sex, contamination or coverage check names one sample; a check is stated once.
- The run has no sex check and no contamination estimate, so its case cannot be `pass`.

**`variant-calls/0.9`, revised against real output.** `check_variant_calls` accepted a manifest written over nine VCFs and the PED file of the same run.

- New field `selection` (`clinical`, `research` or null) on each file; a class and a selection are listed once.

**Not changed.** `case/1.0`, `phenopacket/1.0`, `hpo-terms/1.0`, `pedigree/1.0`, `gene-facts/1.0` and `atlas-slice/1.0` keep their schemas; `pedigree/1.0` was checked against the PED file the pipeline writes.

## 6 December 2026: revision after the second review

No skill carries a schema yet and none has been released, so the 1.0 contracts named below were corrected in place once more. The freeze of the eleven 1.0 contracts starts when this revision is accepted; from then on any change follows the versioning rule. `outliers`, `qc`, `variant-calls` and `must-review` stay at 0.9. `README.md` now says which skills may be released while a contract is 0.9, and which skills a move to 1.0 reopens.

**`outliers/0.9`, revised against real output.** The `test` profile of nf-core/drop 1.0.0 ran on this machine, and the layout was compared with the tables it wrote. Every column's `x-source` names a column DROP wrote, and a test checks the names against the real headers.

- `is_outlier` is set by skill 8 from its own cut-offs and never copied from DROP's flags. The row records them in `padj_used`, `padj_cutoff` and `effect_cutoff`, and a reader refuses a row whose `is_outlier` is not what they give. In the test-profile run every expression row is flagged aberrant with an adjusted p-value of 1.
- `gene_mapped` is new and `gene_id` is required when it is true: the Ensembl identifier without version or suffix, or the HGNC identifier. A row whose gene name could not be mapped says so and has a symbol only.
- FRASER's two levels are separate columns: `p_value` and `padj` for the junction, `p_value_gene` and `padj_gene` for the gene.
- `expression_level` and `expression_unit` are removed. DROP reports no TPM. The read counts are carried under the tool's own meaning: `junction_counts`, `junction_total_counts`, `raw_counts`, `norm_counts`, `ref_count`, `alt_count`.
- Added `genome_build`, `strand`, `effect_metric` and `tool`.
- The statement that the text tables hold significant results only was wrong and is removed. FRASER's `results_gene_all.tsv` and the allelic `MAE_results_all_<annotation>.tsv.gz` hold every test. Only the expression table needs an export, from `OUTRIDER_results_all.Rds`.

**`evidence-row/1.0`.**

- Evidence against on the RNA line is narrowed to what `PLAN.md` 7.2 allows. The row must cite a splicing test of the proband, in its own case and build, on a line mapped to the gene's identifier, that was not called. It records in the new field `read_support` which read-support column it compared and the cut-off it applied, and the cited line must meet it. An expression or allelic test that was not called supports nothing. The cut-off's value is skill 9's and is in no contract.
- A row tagged `splice_prediction` names the variant and cites its line of `candidates.tsv`, which must carry a splice score.
- An RNA row with a non-zero value names a variant.
- A zero row on `same_variant` or `similar_variants` lists the variants that were searched. A candidate without a variant is not assessable on these lines. `x-variant-level-lines` names the two lines.
- A `functional_assay_same_variant` row with a non-zero value cites a publication or a record of an assay database. A source of type `database` may not name ClinVar.
- `mouse_model` and `zebrafish_model` are each the only tag of their row.
- A `celltype_expression` row with a non-zero value cites the atlas slice manifest. A file source may cite a JSON contract file by `pointer` (a JSON pointer) and a canonical quote of the value there.
- The schema no longer names the version or a column of the outlier table. A move of `outliers` to 1.0 does not change this contract.
- A reduced `published` date stands for every day it could be, not for its first day.

**`base-scores/1.0`.** Added `phenotype_data_date_for_release` and `phenotype_data_date_source`: the date that decides lines 3 and 4 says which release it belongs to, and a reader refuses a row where that is not the row's `phenotype_data_release`. `x-constant` names the columns that have one value per case.

**`candidates/1.0`.** Rows have a fixed order (`x-sorted-by`: case, gene identifier, mode, variant key), which a reader checks; the order of a file can no longer carry the base's ranking. `consequence` is an open pattern for a Sequence Ontology term name; Jannovar's 69 strings are listed as `x-jannovar-terms` and a test keeps them valid. The integrator is added to the readers.

**`must-review/0.9`.** `assessed` is replaced by `status`: `call`, `nothing_reported` or `not_assessed`. "The caller ran and reported nothing" is now a row, and differs from "no statement".

**`qc/0.9`.** A relatedness check names exactly two samples, and `overall_status` `pass` needs a passed one for every pair of samples.

**`index.json`.** The reserved example identifiers gain a cell type, a tissue and a DOI prefix, each checked on 6 December 2026 not to resolve.

**Unchanged:** `case/1.0`, `phenopacket/1.0`, `hpo-terms/1.0`, `variant-calls/0.9`, `pedigree/1.0`, `gene-facts/1.0`, `atlas-slice/1.0`, `blood-expression/1.0`, `truth/1.0`.

**`contract_io.py`.** Added `date_floor`, `date_ceiling`, `certainly_before`, `sorted_rows`, `canonical_json` and `variant_facts`. `check_file_sources` compares a cited line's case and build with the row's, follows JSON pointers, and applies the RNA and splice-prediction rules above. `missing_evidence` takes the candidate rows and reports a gap per variant on the variant-level lines. `validate_rows` checks `x-sorted-by` and `x-constant`.

**Decided for the integrator's first gate, in `README.md`.** What monotonicity is stated over; that combining rows within a line and moving a base of 0 or 1 off the ends are named defaults of skill 10, because `PLAN.md` 7 does not define them; that line 2 is zeroed when the base holds PS1, PM5 or PM1 for the variant; that the integrator reads `candidates.tsv`, `base_scores.tsv`, `evidence.jsonl` and, when there is one, `must_review.tsv`.

## 6 December 2026: revision after the first review

No skill had been built against the first draft, so the contracts that stay at 1.0 were revised in place. (The second review, above, reopened three of them before the freeze.)

**Versioning.** The single version for the set is gone. A change to one contract no longer reopens every skill.

**Provisional contracts.** `variant-calls`, `qc` and `outliers` go from 1.0 to 0.9, and `must-review/0.9` is new. Their layout depends on output of nf-core/raredisease and nf-core/drop that had not been read when this entry was written. Each becomes 1.0 after step 0.5.

**Shared definitions.**

- `gene_id` is the HGNC identifier without leading zeros, or the Ensembl gene identifier for a gene HGNC does not list. Before, such a gene had no key and could receive no evidence.
- PubMed, PMC, NCBI Gene, ClinVar and dbSNP identifiers have no leading zeros, so that one record has one spelling.
- `case_id` empty and missing are the same case.
- A TSV list can hold a missing element, written `.`.
- One genome build per file.

**`evidence-row/1.0`.**

- A `clinvar_assertion` row has `value` 0 and cites ClinVar only. `PLAN.md` 7.3: line 1 counts "published patients and data, not the ClinVar label". The first draft let the label count when Exomiser had not assigned PP5 or BP6.
- A `published_patient_same_variant` row with a non-zero value cites a publication.
- `mouse_model` and `zebrafish_model` do not share a row with the other model tags, so the integrator can zero the part the base may hold without losing the part it cannot.
- A row is negative only on `same_variant` and `observed_outlier`, the two lines with a cap against in `PLAN.md` 7.2.
- An RNA row with a non-zero value cites a line of `outliers.tsv` as a file source. A positive row has a called-outlier tag. `rna_no_outlier` is never positive. A negative row has `rna_no_outlier` and `splice_prediction`. A prediction alone is therefore always 0.
- A file source carries `sha256` and `contract`, and its `id` is a file name without a folder.
- Producers write a row for every candidate and line they are responsible for.

**`base-scores/1.0`.** Added: `disease_lookup`, `disease_ids` and `disease_types` (for the gene labels of `PLAN.md` 7.4); `clinvar_variation_id`, `clinvar_interpretation` and `clinvar_star_rating` per variant (for the report, never scored); `genmod_rank_score` per variant (a cross-check, never summed; its source in the VCF is provisional).

**`candidates/1.0`.** `rank` removed: the evidence skills must not see the base or its order. `consequence` is one of the Sequence Ontology strings Jannovar 0.41 writes. `proband_genotype` accepts what Exomiser writes for one sample.

**`outliers/0.9`.** The file holds the tested set: every gene tested in a sample has a row, with `is_outlier` true or false. Added `sample_role`, `expression_level` and `expression_unit` (the last two were removed in the next revision). The first draft held called outliers only, so "tested, nothing called" could not be told from "not tested", and a negative RNA row had nothing to cite.

**`blood-expression/1.0`.** `basis` and `sample_id` removed. The file is a public reference; the patient's own expression travels in `outliers.tsv`.

**`must-review/0.9`.** New. One row per call and sample for repeat expansions, SMN1 copy number and large mitochondrial deletions: facts and the tool's own class, no score.

**`hpo-terms/1.0`.** Added `relative`, required on a relative's row and part of the row key. Offsets are defined: code points of the report's bytes decoded as UTF-8, no line-ending translation.

**`qc/0.9`.** Each check names samples of the file. `overall_status` `pass` needs a passed check of each kind for every sample.

**`phenopacket/1.0`.** At least one phenotypic feature.

**`truth/1.0`.** Added the source paper and the gene's first disease report, each with its date, and for each planted variant whether ClinVar holds it and when that was checked.

**`atlas-slice/1.0`.** The schema is unchanged. The example now comes with a small synthetic `.h5ad` file that its size and checksum describe.

**Otherwise unchanged:** `case/1.0`, `pedigree/1.0` and `gene-facts/1.0`, apart from the shared definitions above. Every schema now states its status in `x-status`.

**`contract_io.py`.** `CONTRACT_VERSION` removed. Added `contract_of`, `case_key`, `parse_tsv_line`, `write_jsonl`, `check_hpo_quotes`, `check_qc`, `check_atlas_slice`, `check_file_sources`, `join_evidence_to_base`, `missing_evidence` and `split_exomiser_genotype`. Files are read as bytes, with no line-ending translation. A key given twice is refused in JSON, JSON lines and YAML. JSON lines end at a line feed only.

**Examples.** Every identifier comes from the reserved list in `index.json`, checked on 6 December 2026 not to resolve. Release labels and versions in the examples are visibly made up (`synthetic-1`, `0.0.0`).

## 6 December 2026: first draft

Written in step 0.4 before any skill was built, as one set with the version 1.0.

Decisions that still hold:

- **Variant key.** Exomiser's own identifier without its inheritance suffix: `CONTIG-POS-REF-ALT`, and `CONTIG-POS-END-REF-<ALT>` for symbolic alleles. Contig without `chr`, mitochondrion `MT`; 1-based; one ALT; left-aligned and parsimonious.
- **Contigs.** VCF files keep the reference's `chr` names; keys and tables drop the prefix.
- **Inheritance codes.** Exomiser's: `AD`, `AR`, `XD`, `XR`, `MT`, `ANY`.
- **Phenopacket.** GA4GH schema version 2.0, as a profile. Exomiser 15.1.0 reads version 1 as far as its source shows, so skill 3 writes a version 1 copy for it until a version 2 file has been tried.
- **Evidence rows.** One row per independent item of evidence. Added to the sketch in `PLAN.md` 6.2: `evidence_id`, optional `genome_build`, `not_assessable_reason`, and per source `verified`, `database`, `release`, `url`. The `basis` list has 27 tags.
- **`base_scores.tsv`.** ACMG criteria and the whitelist flag are per variant, aligned with `variant_keys`. Three release labels and two dates, because Exomiser's result files name no release and a release is a label, not a date. `hiphive_sources` added.
- **`candidates.tsv`.** One row per variant, so it can be written by hand.
- **`blood_expression.tsv`.** `unknown` is its own status and never has a measurement.
- **TSV layout.** A `#contract=` line, a fixed header, empty cell for missing, `;` and `,` for lists, backslash escapes in text.
