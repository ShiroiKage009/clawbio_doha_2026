# Validation: phenotype-expression-matcher

## Level 2 (PLAN.md 9.2)

Criterion, from PLAN.md section 9.2, row 7:

> Gene-phenotype pairs from the top of the HPO-to-cell-type table score above shuffled
> pairs; the anatomy fallback answers for a phenotype the table lacks; the blood flag agrees
> with GTEx whole blood on a sample of genes.

**Result for 0.2.0: PASS.** All eight parts pass in the held-out run of 14 December 2026 at
commit `6201714b`: parts A to D, which are the plan's criterion, and the three arms of part
E, on cases the design was not developed on. With 5 to 20 phenotypes a gene annotated to
none of them scores above 0 in 5.3% of its assessable rows through the tissues and in 2.0%
and 1.3% through the cell types; with the same cases cut to one phenotype that is 7.3%,
4.4% and 2.3%. The disease gene scores above 0 in 19.3%, 11.9% and 8.2%. The cell-type
arms cover only the cases whose focus the slice holds, about two thirds of them. Read the
Limits before using a number.

**What 0.2.0 changes, and why.** The level-2 run of 0.1.1 failed part E: in a case of 5 to
20 phenotypes a gene was scored in every tissue or cell type linked to any of them (a
median of 18 of the 52 tissues), and a gene annotated to none of the phenotypes scored
above 0 in 20.5% of rows through the tissues and in 8.0% to 10.5% through the cell types
(8.6% and 2.5% with one phenotype). The first criterion of that part was also badly built.
The user decided on 14 December 2026 to redesign the scoring first, and to judge it by a
new first criterion, registered and dated, on new cases under another seed. 0.2.0 scores a
gene only in the focus of the case (SKILL.md, Algorithm). The redesign was developed on one
half of the genes and judged once on the other half.

`validation/pem_level2.py` has eight parts. Each is PASS or FAIL by a rule written in the
script's header before the scoring run it judges: parts A to D on 2026-12-13 (unchanged),
part E for 0.2.0 on 2026-12-14 at commit `6201714b`, after the development run and before
the held-out pool was touched. Every score comes from the skill's own code path
(`match_files`, `blood_rows`) on case files the script writes.

| Part | What is checked | Rule |
|---|---|---|
| A `table` | The bundle's table is the published one, and the skill's links are its positive rows | Five counts equal those printed in Schilder 2026 (on `q` alone, as the paper counts); 936 significant rows in 220 phenotypes are not positive and 45,578 are links; every link has an estimate above the cut; the review's example row is not a link; every cell-type name of a significant row has a Cell Ontology term |
| B1 `pairs`, anatomy | True pairs against shuffled pairs through the anatomy fallback (no slice) | Among pairs where both rows are assessable, more true rows score higher than shuffled rows; the same by phenotype, with a one-sided exact sign test below 0.05 |
| B2 `pairs`, cell types | The same through the cell-type route on a real atlas slice | The same rule, read on the cell-type route alone |
| C `fallback` | The anatomy fallback answers for phenotypes the table lacks | Every drawn pair gets an assessable row through the anatomy route, none cites a slice, at least one row is above 0 |
| D `blood` | The blood flag against GTEx whole blood asked a second way | Every sampled gene is returned by the GTEx Portal API, the flag is the same for every gene, the medians differ by less than 0.001 TPM or 0.1% |
| E1 `multi`, anatomy | Cases of 5 to 20 phenotypes: the disease gene and five shuffled genes, through the anatomy fallback | (i) the disease gene scores above ONE shuffled gene (the first of the case's sorted list) in more cases than below it, among cases where both rows are assessable, one-sided exact sign test below 0.05; (ii) a value above 0 is at least as much likelier for a disease gene than for a shuffled gene as the rows claim: 2.08 to the power of the mean value of the disease-gene rows above 0 (PLAN.md 7.1); (iii) the share of assessable shuffled rows above 0 is at most 1.5 times that share for the same cases cut to one phenotype |
| E2 `multi`, cell types | The same through the cell-type route on the whole slice of the pool | The same three, read on the cell-type route alone |
| E3 `multi`, own query | The same on what the slice holds of each case's own `atlas_query.json` (reduced route) | The same three |

Parts B and C: one case per pair, with one gene and one observed phenotype. A true pair is
a gene with a phenotype the HPO annotates it to. Its shuffled pair is the same gene with a
drawn phenotype of another cell type (B) or of other tissues (C) that the gene is annotated
to neither directly nor through the hierarchy. Phenotypes are taken per cell type by
ascending q (5 per cell type), with 3 to 300 annotated genes in the tissue table; 3 genes
are drawn per phenotype. Pairs of one phenotype share its link and are not independent, so
the test counts phenotypes. Seed 20261213, as in 0.1.0 and 0.1.1: the same pairs, scored
again by the new code.

Part E: one case per disease gene. A disease of `genes_to_phenotype.txt` with at least 5
current terms under "Phenotypic abnormality" (HP:0000118) is drawn for the gene, then 5 to
20 of its terms. The case's other candidates are 5 genes annotated to none of the case's
terms, nor to a term above or below one of them.

- **Two pools.** Every gene symbol belongs to one pool by the symbol alone: the parity of
  the first byte of SHA-256 of `pem-level2-0.2.0:` and the symbol. A case of a pool has its
  disease gene and its shuffled genes in that pool. The 300 disease genes of the 0.1.1 cases
  of E1 are in neither pool, and the 237 genes of the B2 slice (the genes of E2 and E3 in
  0.1.1) are in neither pool's slice. Development: seed 20261214. Held-out: seed 20261215.
- **Why criterion (i) is fair now.** For a gene no better than a shuffled one, "higher"
  and "lower" are equally likely against one shuffled gene, so the criterion is met by
  chance in under 5% of runs and failed about as often for "lower" as for "higher"
  (property test in `tests/test_pem_level2.py`). The 0.1.1 criterion compared one gene with
  the mean of five.
- **The reference of criterion (iii).** Each arm is scored a second time with every case
  cut to one of its phenotypes (drawn by the pool's seed and the case alone); the genes
  stay. That is the one-phenotype level in the same design, on the same genes and units.
- **E1** draws 300 cases from the pool. **E2 and E3** draw 300 cases from the 300 genes of
  the pool's slice. E2 reads the whole slice. E3 reads, per case, what the slice holds of
  the case's own query (the cell types the most of its phenotypes are linked to, and the
  first cell types in identifier order that none is linked to); a case whose scored cell
  types the slice does not hold is left out and counted.

### Order of events for 0.2.0

All on 14 December 2026, local time (UTC+3), branch `skill/phenotype-expression-matcher-020`.

| When | Commit | What |
|---|---|---|
| 14:16 | `6b805693` | Two gene pools, seeds, and a first slice plan for the cell-type arms (the 19 cell types of the B2 slice), before any case of 0.2.0 was scored |
| 14:21 | `fe266189` | The focus rule in `pem_rules.py` with `max_focus_share` 0.3, tests first; no case scored yet |
| 14:17 to 14:27 | | First development slice fetched: 91,196 cells of 19 cell types, 300 development genes |
| 14:35 onwards | (uncommitted) | First development tries. E1 met the three criteria. On the first slice the cell-type route did not: that slice held a cell type of the focus for 31 of 300 cases, and the rule then scored the best-supported cell type among those measured. Changed: the focus is counted over every linked unit, measured or not; a slice without it is not assessable |
| 15:02 to 15:17 | `b6eee9bb` to `60c8ab1f` | The skill scores in the focus; where the cell-type route is assessable it answers every phenotype the table links; the slice of the cell-type arms is planned from the development cases' own queries; E3 keeps what the slice holds of the case's own query |
| 14:52 to 15:19 | | Second development slice fetched: 970,741 cells of 24 cell types, the same 300 genes |
| 15:19 to 15:43 | at `60c8ab1f` | **Development run**: every part, part E on the development pool; then the design comparison. Every arm met the three criteria |
| 15:47 | `6201714b` | **Registration**: the criteria of part E, dated, in the script's header; what changed during development and what did not |
| 15:47 | | Held-out slice planned (the same 24 cell types, 300 held-out genes) and its fetch started |
| 15:47 to 16:10 | | Held-out slice fetched: 970,741 cells of the same 24 cell types, 300 held-out genes |
| 16:10 to 16:30 | at `6201714b` | **Held-out run**, once: every part, part E on the held-out pool, skill folder clean. Every part PASS |
| after 16:30 | later commits | This file, SKILL.md, the sentence of the report's Limits that quotes the held-out rates, the module docstring of `pem_rules.py`, the demo snapshot and the sample report. No rule, cut-off or criterion changed, and the held-out pool was not scored again |

Not changed after a development score was read: `max_focus_share` (0.3), the three
criteria and the tolerance of 1.5. The history shows this for the share only (it is in the
tests of `fe266189`); the criteria and the tolerance were written before the first try and
first committed after it, at `b6eee9bb`.

### Commands

```bash
REFS=/data/work/pem-refs/bundle-2026-12-06
ANN=/data/work/pem-sources/hpo-annotations/genes_to_phenotype.txt
EST=/data/runs/pem-level2-aaabd808/estimate/result.json   # primary cells per cell type in the release (0.1.0 run)
B2=/data/runs/pem-level2-eaa6092e                         # slice and plan of part B2 (0.1.0 run, used again)
RUN=/data/work/pem-level2-020-heldout                     # copied to /data/runs/pem-level2-020-heldout when finished
L2="uv run python skills/phenotype-expression-matcher/validation/pem_level2.py --refs $REFS --annotations $ANN"

# 1. the slice query of the cell-type arms of part E for one pool
$L2 --plan-multi-slice $B2/plan/slice_plan.json --release-counts $EST --pool heldout --output $RUN/plan
# 2. the slice, live (another skill's CLI, as a separate step; above its guard of 200,000 cells)
uv run --extra cellxgene-census-fetch python skills/cellxgene-census-fetch/cellxgene_census_fetch.py \
    --input $RUN/plan/multi_slice_query.json --allow-large --output $RUN/multi_slice
# 3. every part, once
$L2 --full-table /data/work/pem-cache/phenomix_results.tsv.gz \
    --slice $B2/slice --slice-plan $B2/plan/slice_plan.json --release-counts $EST --blood-api \
    --pool heldout --multi-slice $RUN/multi_slice --workers 8 --output $RUN/out
# development only: the same three steps with --pool development, and then the design comparison
uv run python skills/phenotype-expression-matcher/validation/pem_design_dev.py --refs $REFS --annotations $ANN \
    --multi-slice /data/runs/pem-level2-020-dev/multi_slice2 --output <dir>
```

The queries and the slice of part B2 were made by the 0.1.0 run (`--plan-celltypes`, an
estimate without a fetch, `--plan-slice`, a fetch; commands in the script's docstring) and
are used unchanged. Step 2 runs another skill's CLI as a separate step of the validation;
the skill itself imports and calls no other skill. Steps 1 and 3 need no extra; step 3 with
`--blood-api` needs the network (`--blood-response <saved.json>` replays part D offline).
Without `--multi-slice` only E1 of part E runs. `--workers` spreads the parts of the slice
that E3 writes over processes and changes no result (test). The script exits 0 only when
every part passes. `level2_summary.json` holds the command, the commit, whether the skill
folder was clean, and the checksums of the code that ran (`provenance`).

### Data and versions

Reference bundle `pem-refs/1`, built by `pem_prepare_refs.py` on 2026-12-06 (not synthetic),
the bundle of the 0.1.0 and 0.1.1 runs. The addresses, sizes and checksums are those of
`reference_sources` in `pem_defaults.json`; the checksum column shows the first 16
characters of the source file's SHA-256.

| Source file | Address | Release | Published | SHA-256 | Retrieved |
|---|---|---|---|---|---|
| `phenomix_results.tsv.gz` (the table and the list of phenotypes tested) | https://github.com/neurogenomics/MSTExplorer/releases/download/v0.1.10/phenomix_results.tsv.gz | v0.1.10 | 2024-03-10 | `f9c0deaf2c82c8a6` | 2026-12-06 |
| `celltype_maps.rda` | https://raw.githubusercontent.com/neurogenomics/MSTExplorer/a2560ebab468364f07be518c75eb23a62df84f4d/data/celltype_maps.rda | a2560ebab468 | not stated | `06d12cdae746de61` | 2026-12-06 |
| `hp-base.obo` | https://github.com/obophenotype/human-phenotype-ontology/releases/download/v2025-05-06/hp-base.obo | v2025-05-06 | 2025-05-06 | `01e72fefe2a34aac` | 2026-12-06 |
| `uberon-basic.obo` | https://github.com/obophenotype/uberon/releases/download/v2026-11-05/uberon-basic.obo | v2026-11-05 | 2026-11-05 | `1f119822dc2dfd7a` | 2026-12-06 |
| `tissueSiteDetail_gtex_v10.json` | https://gtexportal.org/api/v2/dataset/tissueSiteDetail?datasetId=gtex_v10&itemsPerPage=250 | gtex_v10 | live response, no pinned checksum | `0e1ce03a415da564` | 2026-12-06 |
| `GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz` | https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz | v10 | not stated | `b951fd32aae5cad4` | 2026-12-06 |

- Gene-phenotype pairs and disease sets: `genes_to_phenotype.txt` of the HPO release
  v2025-05-06, the release of the bundle's HPO file
  (https://github.com/obophenotype/human-phenotype-ontology/releases/download/v2025-05-06/genes_to_phenotype.txt,
  retrieved 2026-12-06, 19,774,160 bytes, SHA-256 `88baec56152a104309e23df3d61fc590d36a207687dcfae488bac1a447b3730a`).
  57,757 genes of the tissue table are usable.
- The paper's counts and Methods: Schilder 2026 (doi 10.1186/s13073-026-01692-0), read in
  the Europe PMC full text of PMC13411100 on 2026-12-06 and again on 2026-12-13.
- The package's filtering code: neurogenomics/MSTExplorer at tag v0.1.10 (commit b29a01bd)
  and at commit a2560eba, read on 2026-12-13 (see "The link rule" below).
- Atlas slices: CZ CELLxGENE Discover Census 2025-11-08 (Census schema 2.4.0), fetched live
  with cellxgene-census 1.17.0 and tiledbsoma 2.2.0. Part B2: the slice of the 0.1.0 run
  (2026-12-13), `atlas_slice.h5ad` SHA-256
  `d7d61196de4ade6a5b762d8955f9ff0695a09d77483ed7e88454ea101fc953dd`. Part E, development
  (2026-12-14): `011cc22183079efeab13130e7103b8dc1bd60811f3450f9796647713437636e3`.
  Part E, held-out (2026-12-14): `aaa5c1abe36ec78a4a62fffe96b91e3b0dc6c9d4fc505f7fc0bf7dfe6aae880d`.
- GTEx Portal API v2, `expression/medianGeneExpression`, `datasetId=gtex_v10`,
  `tissueSiteDetailId=Whole_Blood`, asked live by the held-out run on 2026-12-14 for the 200
  genes of part D; the response is saved in the run folder (`out/blood/`).
- Python 3.12.16, anndata 0.13.4, numpy 2.5.5, pandas 3.1.1, jsonschema 4.26.0, h5py 3.16.0;
  WSL 2 Ubuntu.
- Code of the held-out run: commit `6201714b045bbb639786deae56cd188602586155`, the skill
  folder clean (`provenance` in `level2_summary.json`, with the checksum of every module).
  Two modules changed in text after it: the sentence of the report's Limits that quotes this
  run in `phenotype_expression_matcher.py`, and the docstring of `pem_rules.py`.

### The link rule (final review of 0.1.0, finding 1; unchanged in 0.2.0)

0.1.0 took every row with `q` below 0.05 for a link. 936 of those 46,514 rows, in 220
phenotypes, have a negative `estimate`. Since 0.1.1 a row is a link when `q` is below 0.05
and `estimate` is above 0. What the sources say:

- Schilder 2026, Methods, "Phenotype-cell type associations": for every phenotype and cell
  type, a generalised linear regression between the gene-phenotype association scores and
  the gene-cell type expression specificity scores. The paper's driver genes of an
  association are the genes with a phenotype evidence score above 0 within the top
  expression-specificity quantiles of the cell type: it reads an association as the
  phenotype's genes being specific to the cell type. It states no filter on the sign, and
  its count of 46,514 includes both signs.
- MSTExplorer at commit a2560eba (package version 1.0.11), `R/add_logfc.R` and
  `R/prioritise_targets.R`: the package's own target filter keeps `q` <= 0.05 and then a log
  fold change of the shifted estimate of at least 1. Applied to the table: 12,099 rows, none
  with a negative estimate.
- The release tag v0.1.10 points at commit b29a01bd of 2023-11-14, older than the table
  attached to that release (2024-03-10). Its filters read a `fold_change` column with
  thresholds of 1 and 2, which the attached table's `fold_change` (0 to 1.61) does not fit.
  The tag's code is therefore not the code that made or filters this table.

Decision: the sign, from the paper's reading and the package's current filter; not the
package's further cut at a log fold change of 1, which was set to rank therapy targets and
would leave 5,431 phenotypes with a link (project prior). Recorded in `pem_defaults.json`,
`link_estimate_above`. Known-answer test: the row HP:0001249 (intellectual disability) with
`Myeloid_cells` of `DescartesHuman`, `q` 0.0029, `estimate` -0.0585, is not a link (part A,
and `tests/test_pem_refs.py` on a synthetic row of the same signs).

### The design, compared on the development cases

`validation/pem_design_dev.py` scores the development cases by each way considered. It
uses the skill's fold rule and cut-offs and changes only the units a gene is scored in and
compared with. It reads the development pool only and judges nothing. Run at commit
`60c8ab1f` (the skill folder then held uncommitted edits of SKILL.md, no code);
`design/design_dev.json` in `/data/runs/pem-level2-020-dev/`. 300 cases per route; share of
the assessable rows above 0.

| Way to score a case of 5 to 20 phenotypes | Tissues: disease gene | Tissues: shuffled genes | Cell types: disease gene | Cell types: shuffled genes |
|---|---|---|---|---|
| Every linked unit, against the units linked to no phenotype (0.1.1) | 85 of 291 (29.2%) | 255 of 1,455 (17.5%) | 71 of 300 (23.7%) | 218 of 1,499 (14.5%) |
| Each phenotype on its own, against every other unit | 89 of 291 (30.6%) | 275 of 1,455 (18.9%) | 72 of 300 (24.0%) | 229 of 1,500 (15.3%) |
| Every linked unit, not assessable above a share of 0.3 (the cap alone) | 46 of 135 (34.1%) | 69 of 675 (10.2%) | 31 of 168 (18.5%) | 84 of 850 (9.9%) |
| Phenotypes linked to the fewest units first, within the share | 74 of 291 (25.4%) | 160 of 1,455 (11.0%) | 58 of 300 (19.3%) | 162 of 1,499 (10.8%) |
| One vote per phenotype, divided among its measured units | 42 of 286 (14.7%) | 66 of 1,430 (4.6%) | 22 of 300 (7.3%) | 42 of 1,499 (2.8%) |
| The same, counted over every linked unit, measured or not | 42 of 286 (14.7%) | 66 of 1,430 (4.6%) | 18 of 134 (13.4%) | 22 of 675 (3.3%) |
| The focus among the measured units only | 51 of 259 (19.7%) | 80 of 1,295 (6.2%) | 23 of 299 (7.7%) | 45 of 1,494 (3.0%) |
| The focus over every linked unit, without the cap | 54 of 291 (18.6%) | 105 of 1,455 (7.2%) | 18 of 198 (9.1%) | 29 of 991 (2.9%) |
| The focus, against every other unit | 49 of 283 (17.3%) | 88 of 1,415 (6.2%) | 16 of 198 (8.1%) | 23 of 991 (2.3%) |
| **The focus over every linked unit, with the cap (0.2.0)** | 51 of 259 (19.7%) | 80 of 1,295 (6.2%) | 18 of 198 (9.1%) | 29 of 991 (2.9%) |
| The same cases cut to one phenotype (0.2.0) | 32 of 198 (16.2%) | 62 of 990 (6.3%) | 24 of 237 (10.1%) | 63 of 1,184 (5.3%) |

- **Per-phenotype evaluation with its own background** raises chance instead of lowering
  it: every phenotype is one more try for any gene.
- **A correction for the number of phenotypes tried** was not built. The rule is a fixed
  fold from a cited definition, not a test with a null distribution to correct. Scoring a
  gene once per route removes the repeated tries themselves.
- **A background that has to grow with the linked set** (the cap alone) halves chance
  through the tissues and leaves most cases not assessable (135 of 291). It is kept as part
  of the rule taken.
- **Weighting by phenotype specificity** in two forms (fewest units first; votes divided
  among a phenotype's units) does not beat the plain count clearly, and the weighted focus
  assesses fewer cases through the cell types (134 against 198).
- **The focus among measured units only** looks the same on this slice, which was planned to
  hold the focus. On the first slice (19 cell types chosen for being small,
  `design_first_slice/`) it scored the disease gene in 19 of 289 rows (6.6%) and a shuffled
  gene in 75 of 1,446 (5.2%): where the cell types most phenotypes point to are missing, it
  reads a minority of the phenotypes as the case. Counted over every linked unit, the same
  slice assesses 31 cases: 5 of 31 against 5 of 154.
- The rule taken keeps chance at the one-phenotype level on both routes of this draw (6.2%
  against 6.3%; 2.9% against 5.3%) and the disease gene's share near it (19.7% against
  16.2%; 9.1% against 10.1%).

### Result

**PASS**, eight of eight parts, 2026-12-14, 20 minutes with 8 workers (16:10 to 16:30).
Outputs, the logs, the slice, the saved API response, checksums and `state.json` are in
`/data/runs/pem-level2-020-heldout/` (`out/level2_summary.json`); nothing of it is
committed. The held-out pool was scored once.

| Part | Result | Numbers |
|---|---|---|
| A `table` | PASS | 2,206,994 association tests, 46,514 significant rows, 9,575 of 11,028 phenotypes with a significant row, 201 cell-type names: equal to the paper, in the bundle and in the full table recounted line by line. By direction, in both: 936 significant rows in 220 phenotypes are not positive, 45,578 are links, 9,571 phenotypes have a link by the skill's rule. No row has an unusable `q` or `estimate`. The 201 names map to 99 Cell Ontology terms. Every number equals the 0.1.1 run's |
| B1 `pairs`, anatomy | PASS | 1,467 pairs over 495 phenotypes and 99 cell types. Both rows assessable in 537 pairs (546 in 0.1.1): true higher 140, shuffled higher 24, equal 373. By phenotype (279 with such a pair): 105 higher, 18 lower, 156 equal; sign test p = 2.0e-16. Above 0: 152 true rows, 36 shuffled rows |
| B2 `pairs`, cell types | PASS | 283 pairs over 95 phenotypes and 19 cell types. Both rows assessable by the cell-type route in 275 pairs: true higher 55, shuffled higher 2, equal 218. By phenotype: 38 higher, 1 lower, 56 equal; sign test p = 7.3e-11. Every number equals the 0.1.0 and 0.1.1 runs' |
| C `fallback` | PASS | 421 phenotypes the table lacks have 3 to 300 usable genes and an anatomy link; 40 drawn (39 tested without a link, 1 not in the table). 119 pairs: 119 assessable rows through the anatomy route, none citing a slice, 19 above 0 (6 enriched, 13 enhanced). Every number equals the 0.1.1 run's |
| D `blood` | PASS | 200 genes drawn from the tissue table: 40 expressed, 160 not expressed, none unknown. All 200 returned by the API, asked again on 2026-12-14; 0 flag disagreements, 0 median disagreements |
| E1 `multi`, anatomy | PASS | 300 cases of 5 to 20 phenotypes (median 10). Table below |
| E2 `multi`, cell types | PASS | 300 cases. Table below |
| E3 `multi`, own query | PASS | 204 cases; 96 of the 300 drawn have no scored cell type in the slice and are left out. Table below |

What moved in parts A to D against the 0.1.1 run: only B1. With one phenotype the focus is
every tissue the phenotype is linked to, as before, but the scored tissues may now be at
most 0.3 of the tissues compared: 18 rows became not assessable by that share, and 9 pairs
left the comparison (one true-higher pair and eight equal ones).

**Part E, the three criteria** (registered at `6201714b`; held-out pool, seed 20261215):

| Arm | Cases | (i) disease gene against one shuffled gene | (ii) above 0: disease gene, shuffled genes, ratio against the claim | (iii) shuffled above 0 against the one-phenotype reference | Result |
|---|---|---|---|---|---|
| E1 anatomy | 300 | 249 compared: 45 higher, 17 lower, 187 equal; p = 0.00025: holds | 48 of 249 (19.3%); 66 of 1,245 (5.3%); 3.64 against 1.29: holds | 5.3% against 72 of 980 (7.3%): 0.72 times, limit 1.5: holds | PASS |
| E2 whole slice | 300 | 197 compared: 23 higher, 7 lower, 167 equal; p = 0.003: holds | 24 of 201 (11.9%); 20 of 1,008 (2.0%); 6.02 against 1.56: holds | 2.0% against 53 of 1,210 (4.4%): 0.45 times, limit 1.5: holds | PASS |
| E3 own query | 204 | 190 compared: 15 higher, 5 lower, 170 equal; p = 0.021: holds | 16 of 195 (8.2%); 13 of 976 (1.3%); 6.16 against 1.62: holds | 1.3% against 25 of 1,105 (2.3%): 0.59 times, limit 1.5: holds | PASS |

"Compared" are the cases where the disease gene and the one shuffled gene are both
assessable on the judged route. The ratio of (ii) is an odds ratio; the claim is 2.08 (the
odds of supporting evidence) to the power of the mean value of the disease gene's rows
above 0. E2 and E3 are read on the cell-type route alone.

The reference of criterion (iii): the same cases, each cut to one phenotype.

| Arm | Compared, one phenotype each | Disease gene above 0 | Shuffled genes above 0 | Ratio |
|---|---|---|---|---|
| E1 anatomy | 196: 32 higher, 15 lower; p = 0.009 | 33 of 196 (16.8%) | 72 of 980 (7.3%) | 2.29 |
| E2 whole slice | 239: 29 higher, 14 lower; p = 0.016 | 30 of 242 (12.4%) | 53 of 1,210 (4.4%) | 2.83 |
| E3 own query | 217: 18 higher, 8 lower; p = 0.038 | 20 of 220 (9.1%) | 25 of 1,105 (2.3%) | 4.02 |

By number of phenotypes (reported, not judged):

| Arm | Phenotypes | Cases | Disease gene above 0 | Shuffled gene above 0 | Ratio |
|---|---|---|---|---|---|
| E1 anatomy | 5 to 9 | 139 | 24 of 115 (20.9%) | 33 of 575 (5.7%) | 3.64 |
|  | 10 to 14 | 86 | 9 of 69 (13.0%) | 18 of 345 (5.2%) | 2.50 |
|  | 15 to 20 | 75 | 15 of 65 (23.1%) | 15 of 325 (4.6%) | 5.00 |
| E2 whole slice | 5 to 9 | 152 | 15 of 93 (16.1%) | 10 of 461 (2.2%) | 7.44 |
|  | 10 to 14 | 78 | 3 of 55 (5.5%) | 2 of 277 (0.7%) | 7.55 |
|  | 15 to 20 | 70 | 6 of 53 (11.3%) | 8 of 270 (3.0%) | 3.82 |
| E3 own query | 5 to 9 | 94 | 10 of 90 (11.1%) | 6 of 444 (1.4%) | 8.22 |
|  | 10 to 14 | 56 | 2 of 53 (3.8%) | 2 of 267 (0.7%) | 5.04 |
|  | 15 to 20 | 54 | 4 of 52 (7.7%) | 5 of 265 (1.9%) | 4.08 |

By value of the row (reported, not judged): the odds ratio of a row of that value, with
the number of disease-gene rows and of shuffled rows it rests on. The claim is 2.08 to the
power of the value.

| Arm | 0.25 | 0.5 | 1 |
|---|---|---|---|
| Claim | 1.20 | 1.44 | 2.08 |
| E1 anatomy | 3.12 (30 and 48 rows) | 5.00 (18 and 18 rows) |  |
| E2 whole slice, cell-type route | | 5.01 (19 and 19 rows) | 25.07 (5 and 1 rows) |
| E2 whole slice, the row as written (both routes) | 1.93 (12 and 31 rows) | 3.88 (28 and 36 rows) | 24.95 (5 and 1 rows) |
| E3 own query, cell-type route | | 5.51 (11 and 10 rows) | 8.34 (5 and 3 rows) |
| E3 own query, the row as written (both routes) | 0.38 (1 and 13 rows) | 4.99 (14 and 14 rows) | 8.31 (5 and 3 rows) |

The row as written, which is what a reader of `evidence.jsonl` gets: in E2 288 cases
compared, 44 higher and 15 lower (p = 0.0001), above 0 in 45 of 290 disease-gene rows
(15.5%) and 68 of 1,447 shuffled rows (4.7%), ratio 3.30 against a claim of 1.43; in E3 201
compared, 19 and 8 (p = 0.026), 20 of 203 (9.9%) and 30 of 1,012 (3.0%), 3.32 against 1.57.

### Part E: what the numbers say

- **Chance stays at the one-phenotype level.** A gene annotated to none of the phenotypes
  scores above 0 less often in the case of 5 to 20 phenotypes than in the same case cut to
  one, in every arm (0.72, 0.45 and 0.59 times). In 0.1.1 it was 20.5% through the tissues
  and 8.0% to 10.5% through the cell types, on other cases.
- **The disease gene keeps about what one phenotype gives it**: 19.3% against 16.8% through
  the tissues, 11.9% against 12.4% and 8.2% against 9.1% through the cell types. The focus
  does not add up the phenotypes: more phenotypes buy a steadier choice of where to look,
  not more values. On the development cases, where both rules were run on the same cases,
  the 0.1.1 rule gave the disease gene 29.2% and a shuffled gene 17.5% through the tissues,
  and the focus 19.7% and 6.2% ("The design", above): about a third of the disease genes'
  values are given up, and about two thirds of the shuffled genes'.
- **Most rows say nothing.** Of the disease genes' assessable rows 80.7% (E1), 88.1% (E2)
  and 91.8% (E3) are 0. A 0 is not evidence against a gene.
- **What the focus was, held-out.** E1: 0 to 40 of the 52 tissues are linked to a phenotype
  of the case (median 18); the gene is scored in 1 to 15 of them (median 2), which a median
  of 4 phenotypes point to, against a median of 35 unlinked tissues; a median of 11 linked
  tissues are set aside. Disease-gene rows: 18 enriched, 30 enhanced, 168 not the fold, 33
  below 1 TPM in every scored tissue, 39 not assessable because the scored tissues are more
  than 0.3 of those compared, 12 without a linked tissue that was measured. E2: scored in 1
  to 4 cell types (median 1) that a median of 6 phenotypes point to, against a median of 16
  unlinked cell types; 5 enriched, 19 enhanced, 58 not the fold, 119 below the detection
  level, 99 not assessable because the slice does not hold the focus (epithelial cell
  CL:0000066 in 15 of them, neuron CL:0000540 in 11, glutamatergic neuron CL:0000679 in 5).
  E3: per case a part of the slice of 3 to 12 cell types (median 6) and 113,571 to 886,746
  cells (median 735,417), 99 different parts; a median of 5 unlinked cell types; 5
  enriched, 11 enhanced, 63 not the fold, 116 below the detection level, 9 not assessable
  (4 by the share, 2 with fewer than three unlinked cell types, 3 with no unit for the gene).
- **Where the slice lacks the focus, the fallback answers, and it works there.** Of the 99
  disease-gene rows of E2 that the cell-type route could not assess, the anatomy fallback
  assessed 89 and scored 19 (21.3%); of the 492 such shuffled rows it assessed 439 and
  scored 33 (7.5%).
- **Where the cell-type route assessed the gene, the fallback's second answer shows no
  signal.** In such a row the fallback reads only the phenotypes the table lacks. Held-out,
  on the rows of E3: it scored 2 of 195 disease-gene rows and 15 of 976 shuffled rows (the
  same counts in E2: 2 of 201 and 15 of 1,008); development, E2: 2 of 198 and 9 of 991. Few
  rows, counted after the run and not judged by a criterion. It is why the 0.25 rows of E3
  "as written" show 0.38 against a claim of 1.20. The rule was not changed for it after
  registration; see the note below.
- **By number of phenotypes** no class shows a shuffled gene ahead, but the classes are
  small: E2 with 10 to 14 phenotypes rests on 3 and 2 rows. On development, E2 with 15 to
  20 phenotypes gave 1 of 53 against 7 of 265 (ratio 0.71), held-out 6 of 53 against 8 of
  270 (3.82): one class of one arm cannot be read alone.
- **By value** every cell with more than six rows is above its claim, apart from the 0.25
  rows of E3 as written. The cells of value 1 rest on 5 and 1 rows (E2) and 5 and 3 (E3).

### Note for the integrator's design

Nothing in the integrator was changed. What these runs say about a `celltype_match` row
in a case of 5 to 20 phenotypes, for whoever sets its weight:

1. **No correction for the number of phenotypes is needed** between 5 and 20 under 0.2.0:
   a row above 0 is no more frequent by chance than with one phenotype. Under 0.1.1 it was
   two to four times as frequent.
2. **The stated values are not overclaimed on these cases**: the measured odds ratio of a
   row of value 0.25, 0.5 and 1 is at or above 2.08 to the power of the value wherever
   more than a handful of rows exist. That is no reason to raise the weight: the ratios
   were measured on genes whose annotations defined the table's links (point 4), against
   genes drawn at random from the pool, not against the other candidates of a real case,
   which passed a variant filter.
3. **A value of 0 and a not-assessable row are both no evidence.** About four in five
   disease genes get 0 through the tissues and nine in ten through the cell types.
4. **For a gene already annotated to the observed phenotypes the line is not independent
   of the base** (Exomiser's human phenotype score; PLAN.md 7.3). Every disease gene of
   this validation is such a gene. For a gene with no annotation nothing was measured.
5. **One row per gene and case.** The row's value is the better of the two routes; do not
   count the routes separately.
6. **A row that scores through the anatomy fallback although the cell-type route assessed
   the gene** (`basis` is `anatomy_expression`, and `celltype_state` in
   `tables/expression_matches.tsv` begins with `none`) rests
   on the few phenotypes the table lacks, and showed no signal on 2 against 15 held-out
   rows. Either read it at its value knowing that, or leave it out; a change of the skill's
   rule here would need its own registered run.
7. **A gene that explains a minority of the phenotypes gets nothing**, by design. A case
   with two diagnoses is outside what this line can see.

### The development run

Not a result of record: the design was chosen on these cases. At commit `60c8ab1f`, skill
folder clean, 21 minutes with 8 workers; `/data/runs/pem-level2-020-dev/`
(`out/level2_summary.json`). Parts A to D gave the numbers of the held-out run (the same
seed, the same pairs; part D replayed from the saved response of the 0.1.1 run).

| Arm | Cases | (i) disease gene against one shuffled gene | (ii) above 0: disease gene, shuffled genes, ratio against the claim | (iii) shuffled above 0 against the one-phenotype reference | Result |
|---|---|---|---|---|---|
| E1 anatomy | 300 | 259 compared: 48 higher, 10 lower, 201 equal; p = 2.3e-07: holds | 51 of 259 (19.7%); 80 of 1,295 (6.2%); 3.19 against 1.30: holds | 6.2% against 62 of 990 (6.3%): 0.99 times, limit 1.5: holds | PASS |
| E2 whole slice | 300 | 195 compared: 17 higher, 3 lower, 175 equal; p = 0.001: holds | 18 of 198 (9.1%); 29 of 991 (2.9%); 3.11 against 1.60: holds | 2.9% against 63 of 1,184 (5.3%): 0.55 times, limit 1.5: holds | PASS |
| E3 own query | 200 | 187 compared: 12 higher, 3 lower, 172 equal; p = 0.018: holds | 12 of 191 (6.3%); 10 of 954 (1.0%); 5.99 against 1.68: holds | 1.0% against 27 of 1,040 (2.6%): 0.40 times, limit 1.5: holds | PASS |

By number of phenotypes (reported, not judged):

| Arm | Phenotypes | Cases | Disease gene above 0 | Shuffled gene above 0 | Ratio |
|---|---|---|---|---|---|
| E1 anatomy | 5 to 9 | 158 | 29 of 135 (21.5%) | 49 of 675 (7.3%) | 2.96 |
|  | 10 to 14 | 88 | 15 of 75 (20.0%) | 20 of 375 (5.3%) | 3.75 |
|  | 15 to 20 | 54 | 7 of 49 (14.3%) | 11 of 245 (4.5%) | 3.18 |
| E2 whole slice | 5 to 9 | 163 | 15 of 103 (14.6%) | 18 of 518 (3.5%) | 4.19 |
|  | 10 to 14 | 66 | 2 of 42 (4.8%) | 4 of 208 (1.9%) | 2.48 |
|  | 15 to 20 | 71 | 1 of 53 (1.9%) | 7 of 265 (2.6%) | 0.71 |
| E3 own query | 5 to 9 | 105 | 9 of 98 (9.2%) | 8 of 493 (1.6%) | 5.66 |
|  | 10 to 14 | 42 | 2 of 41 (4.9%) | 1 of 202 (0.5%) | 9.85 |
|  | 15 to 20 | 53 | 1 of 52 (1.9%) | 1 of 259 (0.4%) | 4.98 |

### The slices

**Part B2** uses the slice of the 0.1.0 run unchanged: 91,196 primary cells of 19 cell
types and 237 genes, from 19 datasets; cell types of the table with between 500 and 10,000
primary cells in the release, chosen by cell count alone before the slice existed. Its
fetcher reported a disagreement with the release's summary counts for two cell types
(CL:0002488, CL:1000909); looked up in the release for the 0.1.0 run, the slice equals the
release's own cell table (`slice_check/` in `/data/runs/pem-level2-aaabd808/`). 51% of its
cells are microwell-seq and 26% sci-RNA-seq3; 77.5% belong to the two atlases the table was
fitted on.

**Part E** needs other cell types. A gene is scored in the cell types the most phenotypes
of a case are linked to, and those are large: over the 300 development cases the focus was
most often stromal cell (119 cases; 495,419 primary cells in the release), neuron (43;
3,858,453) and epithelial cell (40; 852,691). The B2 slice, chosen for being small, held a
focus cell type of 31 of the 300 cases. The slice of the cell-type arms is therefore
planned from the development cases' own queries, by a rule in the script's header and with
no score: (a) focus cell types in descending order of development cases per primary cell,
each one that still fits within 700,000 cells; (b) every cell type the query rule names as
background for at least half of the development cases. That gives 24 cell types (20 as
focus, 6 as background, two as both) and 987,424 primary cells by the release's counts. The
same 24 cell types serve both pools, so no held-out case was drawn to plan a slice. The
slice holds the whole focus of 108 of the 300 development cases and a part of it for 197;
293 have at least three of their query's background cell types in it
(`plan2/multi_slice_plan.json`).

| Slice | Genes | Cells | Size | Fetch |
|---|---|---|---|---|
| Development | 300 of the development pool | 970,741 | 313 MB | 27.5 minutes, 9.2 GB of resident memory at the reading taken |
| Held-out | 300 of the held-out pool, none of them a development gene | 970,741 | 305 MB | 22.4 minutes, about 12 GB of resident memory at the reading taken |

Both fetches report fewer cells than the release's summary table counts for five cell
types (mesothelial cell 152,401 against 152,833; chondrocyte 32,083 against 34,640; cell of
skeletal muscle 23,656 against 24,416; stromal cell 491,262 against 495,419; erythroid
lineage cell 17,306 against 26,083) and warn not to use the slice before the cause is
found. Looked up in the release on 2026-12-14 (`slice_check/census_probe.txt` in
`/data/runs/pem-level2-020-dev/`): its obs table holds exactly 152,401, 32,083, 23,656,
491,262 and 17,306 rows of these types with `is_primary_data` true. The difference is
between the release's `summary_cell_counts` table and its own obs table, as for the B2
slice; why the two differ was not found, and the slices were used with the warning
standing. Of the 716,708 primary rows of those five types, 716,685 have a distinct
`observation_joinid`: 23 rows share one with another row.

### The 0.1.1 run, for the record

**FAIL**, 2026-12-13, at commit `eaa6092e`; `/data/runs/pem-level2-eaa6092e/`. Parts A to D
passed. Part E failed its criterion (i), the disease gene above the mean of five shuffled
genes, in all three arms (80 cases against 129; 51 against 58; 56 against 72), and held its
criterion (ii). Above 0, disease gene against shuffled genes: 83 of 288 (28.8%) against 295
of 1,440 (20.5%) through the tissues; 51 of 228 (22.4%) against 92 of 1,144 (8.0%) on the
whole slice; 56 of 228 (24.6%) against 120 of 1,144 (10.5%) on the own-query part.
`validation/pem_level2_posthoc.py` counts, from that run's saved cases, the disease gene
against one shuffled gene (70 higher and 50 lower; 49 and 13; 50 and 17): the reading that
became criterion (i) of 0.2.0. The full account is in this file at the tag of 0.1.1.

### Limits

- **What passed is narrow.** Annotation cases of 5 to 20 phenotypes drawn from one disease
  each, a disease gene against genes drawn at random from the same pool, the tissues of
  GTEx v10, and 24 cell types of one Census release. Three criteria, of which (i) and (ii)
  ask only for a difference from a shuffled gene and (iii) for chance no more than 1.5
  times the one-phenotype level.
- **Most rows are 0** (80.7%, 88.1% and 91.8% of the disease genes' assessable rows), and
  17% (E1) and 33% (E2) of the disease genes' rows are not assessable on the judged route.
  Of the disease genes it can assess, the line says something about one in five through
  the tissues and one in eight to twelve through the cell types.
- **Small counts.** The cells by value rest on 1 to 48 rows each (value 1 on 5 disease-gene
  rows per arm), the classes by number of phenotypes on 2 to 33 rows above 0. None of them
  is judged.
- **The fallback's second answer** in a row the cell-type route assessed shows no signal
  (2 of 195 against 15 of 976 rows; "what the numbers say"). Counted after the run.
- **The design was chosen by the same person, on the same day, as the held-out run.** The
  pools share no gene, the held-out cases were not drawn before registration, and the
  registration is a commit. But the phenotype links, the tissues and the cell types are the
  same in both pools, and the diseases of the two pools share terms: the held-out run is a
  check against tuning on genes, not an independent replication.
- **A gene behind a minority of the phenotypes gets nothing**, by design. A second
  diagnosis or a phenotype unrelated to the causal gene is not what this line can see.
  Nothing here measures how often that costs a true gene of a real case.
- **The cell-type arms cover the cases whose focus the slice holds.** The slice has 24 of
  the 99 cell types of the table. Cases whose phenotypes point mostly to neurons,
  epithelial cells or other cell types with millions of cells are not assessable on it
  (99 of the 300 held-out disease-gene rows in E2; 96 of 300 cases left out of E3), and
  what the route is worth for them was not measured.
- **A slice from a case's own `atlas_query.json` was not fetched.** The query is smaller
  than in 0.1.1 (the focus and a background, not every linked cell type): for the 300
  held-out cases of E1 it names 7 to 50 cell types (median 7) and 324,277 to 21,246,023
  primary cells of the release (median 2,997,938; in 0.1.1 the median was 20,585,156). None
  is within the 200,000 cells `cellxgene-census-fetch` fetches without `--allow-large`. E3
  is the reduced route taken instead: what one slice holds of each case's query.
- **Overlap with the base for a known disease gene** (final review of 0.1.0, finding 3).
  The table's links were fitted on HPO's gene annotations weighted by GenCC evidence
  (Schilder 2026, Methods). Exomiser's human phenotype score also uses HPO gene annotations,
  and PLAN.md 7.3 lists "Known human gene-phenotype match" as already in the base. For a
  gene annotated to the observed phenotypes this line is therefore not independent of the
  base, and every true pair and disease gene of this validation is such a gene.
- **Not an independent replication of the table.** Schilder 2026 built the table from the
  gene annotations of the HPO and cell-type specificity in two atlases, Descartes Human and
  the Human Cell Landscape. The true pairs and disease genes here are HPO gene annotations,
  and 77.5% of the cells of the B2 slice belong to those two atlases as the Census hosts
  them. How many cells of the part E slices do was not counted. GTEx bulk tissue is
  independent of both atlases, but a phenotype enters the table because its annotated genes
  are specific to a cell type.
- **Annotation pairs, not patients.** No part measures how often the causal gene of a real
  patient scores; that needs cases, not annotations.
- **Cases and pairs are not independent**: phenotypes share genes and cell types, the
  diseases of part E share terms, and one gene can be a shuffled gene of several cases. The
  sign tests are the stated rules; their p-values are descriptions, not calibrated error
  rates.
- **63% of the pairs of part B1 were not compared.** Of 1,467 pairs, 930 had a row that was
  not assessable (571 true rows, 579 shuffled rows; in 1,093 of them the ontologies link no
  measured tissue to the phenotype, in 39 only a term too general, in 18 the linked tissues
  are more than 0.3 of those compared); the criterion rests on 537.
- **Part B2**, looked at after the 0.1.0 result, so descriptive only: in the six cell types
  with under half of their cells from the two atlases true rows were higher in 18 pairs and
  shuffled rows in none; in the other thirteen, 37 against 2.
- **Part D drew only genes whose symbol names exactly one line of the tissue table** (and
  whose Ensembl gene no other symbol shares). A candidate found by a symbol with several
  lines is `unknown` in the blood table; that path has one test on the synthetic demo and no
  check against the provider. Part D also asks the same provider twice: it checks the
  reading of the file, the column, the versioned identifiers and the threshold, and cannot
  find an error in GTEx.
- **Developmental stage is lost.** The prefixes `Adult_`, `Fetus_` and `HESC_` of the
  table's cell-type names are removed before mapping, as in the source's own map; a link
  found in fetal cells is matched against cells of whatever stage the slice holds.
- **Shares of cells depend on the assay.** A cell type measured by a sparser assay looks
  less expressed. The assays of the part E slices were not tabulated.
- **The slices carry their fetcher's cell-count warning** (above).
- **The tau known-answer test takes its formula from another skill of this repository**
  (`celltype-specificity-profiler`'s documentation), not from an outside source. Tau is
  descriptive and enters no value.
- **The values and cut-offs are project priors** (`pem_defaults.json`): fold 4, floors 0.1
  and 1 TPM, values 1.0 / 0.5 / 0.5 / 0.25, climb 4, the sign cut of the link rule, the
  share of 0.3 and the three units of background. Level 2 does not calibrate them; the
  tables by value above say where the rows claim more or less than was measured.
- **Not checked from the sources**: the formula behind the table's `fold_change` column was
  not reproduced, and which commit of MSTExplorer made the table attached to v0.1.10 is not
  stated in the release.
- **Bundle location.** The runs read the bundle in `/data/work/pem-refs/bundle-2026-12-06`;
  the default `refs_dir` of `pem_defaults.json` does not exist yet on this machine.
- **Licences.** The HPO file states its licence as https://hpo.jax.org/app/license. The
  MSTExplorer package is GPL-3; the licence of its result table and name map is not stated.
  The GTEx licence page was not read. No source file is committed; the demo bundle is
  synthetic.
- Run on Python 3.12 only.

## Level 1

`uv run pytest skills/phenotype-expression-matcher/tests/`: unit and Hypothesis property
tests of the fold rule and of the focus (a gene expressed in one unit scores in no more
placements than there are focus units; the focus does not depend on which linked units were
measured; one phenotype gives the rule of 0.1.1), the thresholds, the link lookup
(direction included), the anatomy climb and the readers; known-answer tests whose expected
values come from the cited sources; end-to-end tests on the synthetic demo bundle and slice
(demo, not-assessable inputs, a gene high where a minority of the phenotypes points, a
slice without the focus, order independence, reproducibility checksums); the demo snapshot;
a test that the bundle's cut and `link_q_max` cannot drift apart; tests of the level-2
script itself (exact sign test against worked values, the layout of a real annotations file
and of a real estimate result, every part offline on the demo bundle, the three criteria of
part E on hand-made cases, a property that a gene no better than a shuffled one wins and
loses alike, the pools, the slice plan, the workers), of the design comparison and of the
post hoc script; tests of the sample-report builder (three need reportlab and one test of
`pem_prepare_refs.py` needs rdata, both from the skill's extra; the cross-check of the sign
test against scipy runs where scipy is installed).

## Gate 2 on merged code

**0.1.0** (13 December 2026). Step 5 of that version replayed on `monogenic` at 8547585e,
with the slice and plan of run `pem-level2-aaabd808` copied in and part D replayed offline
from the saved GTEx Portal response. Every part of that version (A to D) PASS;
`level2_summary.json` equalled the branch run's apart from timestamps and commit.

**0.1.1**: merged at 8a7a698a with part E failing; not replayed on merged code.

**0.2.0**: not yet replayed on merged code. The replay scores the held-out cases again with
the same code, which is a check of the merge and not a second look at the criteria: its
numbers have to equal those above. The command, about 20 minutes with 8 workers:

```bash
RUN=/data/work/pem-gate2-<commit>; mkdir -p $RUN
KEPT=/data/runs/pem-level2-020-heldout
uv run python skills/phenotype-expression-matcher/validation/pem_level2.py \
    --refs /data/work/pem-refs/bundle-2026-12-06 \
    --annotations /data/work/pem-sources/hpo-annotations/genes_to_phenotype.txt \
    --full-table /data/work/pem-cache/phenomix_results.tsv.gz \
    --slice /data/runs/pem-level2-eaa6092e/slice --slice-plan /data/runs/pem-level2-eaa6092e/plan/slice_plan.json \
    --release-counts /data/runs/pem-level2-aaabd808/estimate/result.json \
    --blood-response $KEPT/out/blood/gtex_api_medianGeneExpression.json \
    --pool heldout --multi-slice $KEPT/multi_slice --workers 8 --output $RUN/out
```
