# Validation: phenotype-expression-matcher

## Level 2 (PLAN.md 9.2)

Criterion, from PLAN.md section 9.2, row 7:

> Gene-phenotype pairs from the top of the HPO-to-cell-type table score above shuffled
> pairs; the anatomy fallback answers for a phenotype the table lacks; the blood flag agrees
> with GTEx whole blood on a sample of genes.

**Result for 0.1.1: FAIL.** Parts A to D, which are the plan's criterion, pass. Part E, added
after the final review of 0.1.0 to measure cases of many phenotypes, fails the first of its
two criteria in all three arms. Whether 0.1.1 is released with part E as a known limit is
the project's decision, not this file's.

`validation/pem_level2.py` has eight parts. Each is PASS or FAIL by a rule written in the
script's header before its first scoring run: parts A to D on 2026-12-13 for 0.1.0, the
direction counts of part A and part E on 2026-12-13 for 0.1.1. No criterion was changed
after a score was seen. Every score comes from the skill's own code path (`match_files`,
`blood_rows`) on case files the script writes.

| Part | What is checked | Rule |
|---|---|---|
| A `table` | The bundle's table is the published one, and the skill's links are its positive rows | Five counts equal those printed in Schilder 2026 (on `q` alone, as the paper counts); 936 significant rows in 220 phenotypes are not positive and 45,578 are links; every link has an estimate above the cut; the review's example row is not a link; every cell-type name of a significant row has a Cell Ontology term |
| B1 `pairs`, anatomy | True pairs against shuffled pairs through the anatomy fallback (no slice) | Among pairs where both rows are assessable, more true rows score higher than shuffled rows; the same by phenotype, with a one-sided exact sign test below 0.05 |
| B2 `pairs`, cell types | The same through the cell-type route on a real atlas slice | The same rule, read on the cell-type route alone |
| C `fallback` | The anatomy fallback answers for phenotypes the table lacks | Every drawn pair gets an assessable row through the anatomy route, none cites a slice, at least one row is above 0 |
| D `blood` | The blood flag against GTEx whole blood asked a second way | Every sampled gene is returned by the GTEx Portal API, the flag is the same for every gene, the medians differ by less than 0.001 TPM or 0.1% |
| E1 `multi`, anatomy | Cases of 5 to 20 phenotypes: the disease gene against five shuffled genes, through the anatomy fallback | (i) the disease gene scores above the mean of its assessable shuffled genes in more cases than the reverse, one-sided exact sign test over cases below 0.05; (ii) a value above 0 is at least as much likelier for a disease gene than for a shuffled gene as the rows claim: 2.08 to the power of the mean value of the disease-gene rows above 0 (PLAN.md 7.1) |
| E2 `multi`, cell types | The same through the cell-type route on the whole slice of B2 | The same two, read on the cell-type route alone |
| E3 `multi`, own query rule | The same on a part of the slice made per case by the rule of `atlas_query.json` (reduced route) | The same two |

Parts B and C: one case per pair, with one gene and one observed phenotype. A true pair is
a gene with a phenotype the HPO annotates it to. Its shuffled pair is the same gene with a
drawn phenotype of another cell type (B) or of other tissues (C) that the gene is annotated
to neither directly nor through the hierarchy. Phenotypes are taken per cell type by
ascending q (5 per cell type), with 3 to 300 annotated genes in the tissue table; 3 genes
are drawn per phenotype. Pairs of one phenotype share its link and are not independent, so
the test counts phenotypes.

Part E: one case per disease gene. A disease of `genes_to_phenotype.txt` with at least 5
current terms under "Phenotypic abnormality" (HP:0000118) is drawn for the gene, then 5 to
20 of its terms. The case's other candidates are 5 genes annotated to none of the case's
terms, nor to a term above or below one of them. E1 draws 300 cases from every usable gene;
E2 and E3 draw from the 237 genes the slice holds, true and shuffled alike. What had been
looked at before the criteria of part E were written: sizes only (cells named by the own
query, linked tissues per case). The seed of every part is 20261213.

The slice is the one of the 0.1.0 run: the cell types of the table with between 500 and
10,000 primary cells in the atlas release, chosen by cell count alone, drawn by
`--plan-slice` before the slice existed. The plan made again under the 0.1.1 link rule is
identical (same query, 95 phenotypes, 283 pairs, 237 genes, 19 cell types), so the slice on
disk was used and nothing was fetched.

### Commands

```bash
REFS=/data/work/pem-refs/bundle-2026-12-06
ANN=/data/work/pem-sources/hpo-annotations/genes_to_phenotype.txt
OLD=/data/runs/pem-level2-aaabd808        # the 0.1.0 run: estimate and slice
RUN=/data/work/pem-level2-eaa6092e        # copied to /data/runs/pem-level2-eaa6092e when finished
L2="uv run python skills/phenotype-expression-matcher/validation/pem_level2.py --refs $REFS --annotations $ANN"

# 1. the cell types of the table, as a query for an atlas fetcher        (0.1.0 run, not repeated)
$L2 --plan-celltypes --output $OLD/plan
# 2. how many primary cells the release holds of each                    (0.1.0 run, not repeated)
uv run --extra cellxgene-census-fetch python skills/cellxgene-census-fetch/cellxgene_census_fetch.py \
    --input $OLD/plan/celltypes_query.json --estimate-only --output $OLD/estimate
# 3. the slice query and the pairs of part B2                            (made again: identical)
$L2 --plan-slice $OLD/estimate/result.json --output $RUN/plan
# 4. the slice, live                                                      (0.1.0 run; copied to $RUN/slice)
uv run --extra cellxgene-census-fetch python skills/cellxgene-census-fetch/cellxgene_census_fetch.py \
    --input $OLD/plan/slice_query.json --output $OLD/slice
# 5. every part
$L2 --full-table /data/work/pem-cache/phenomix_results.tsv.gz \
    --slice $RUN/slice --slice-plan $RUN/plan/slice_plan.json \
    --release-counts $OLD/estimate/result.json --blood-api --output $RUN/out
# 6. post hoc counts on the saved cases of part E (written after step 5 had been read)
uv run python skills/phenotype-expression-matcher/validation/pem_level2_posthoc.py --run $RUN/out
```

Steps 2 and 4 run another skill's CLI as a separate step of the validation; the skill
itself imports and calls no other skill. Steps 1, 3, 5 and 6 need no extra; step 5 with
`--blood-api` needs the network (`--blood-response <saved.json>` replays part D offline).
Without `--slice` parts B2, E2 and E3 are left out; without `--release-counts` the size of
the own queries is not reported. The script exits 0 only when every part passes: this run
exits 1. `level2_summary.json` holds the command, the commit, whether the skill folder was
clean, and the checksums of the code that ran (`provenance`).

### Data and versions

Reference bundle `pem-refs/1`, built by `pem_prepare_refs.py` on 2026-12-06 (not synthetic).
The addresses, sizes and checksums are those of `reference_sources` in `pem_defaults.json`;
the checksum column shows the first 16 characters of the source file's SHA-256. The bundle's
table holds every row with `q` below 0.05, of either sign, so the 0.1.0 bundle serves 0.1.1
unchanged.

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
- Atlas slice: CZ CELLxGENE Discover Census 2025-11-08 (Census schema 2.4.0), fetched live
  on 2026-12-13 for the 0.1.0 run with cellxgene-census 1.17.0 and tiledbsoma 2.2.0;
  `atlas_slice.h5ad` SHA-256 `d7d61196de4ade6a5b762d8955f9ff0695a09d77483ed7e88454ea101fc953dd`.
- GTEx Portal API v2, `expression/medianGeneExpression`, `datasetId=gtex_v10`,
  `tissueSiteDetailId=Whole_Blood`, asked on 2026-12-13; the response is saved with the run.
- Python 3.12.16, anndata 0.13.4, numpy 2.5.5, pandas 3.1.1, jsonschema 4.26.0, h5py 3.16.0;
  WSL 2 Ubuntu.
- Skill 0.1.1 at commit `eaa6092e` on `skill/phenotype-expression-matcher-011`, skill folder
  clean. Later commits on the branch change no rule, cut-off or reader: they add the post
  hoc script, one limit in the report's text, a note in the level-2 header, a restated source
  note in `pem_defaults.json`, one test and the documents. Gate 2 asks for the run on the
  merged code (last section).

### The link rule (final review of 0.1.0, finding 1)

0.1.0 took every row with `q` below 0.05 for a link. 936 of those 46,514 rows, in 220
phenotypes, have a negative `estimate`. 0.1.1 takes a row for a link when `q` is below 0.05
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

### Result

**FAIL**, five of eight parts pass, 2026-12-13, 32 minutes. Outputs, the log, the saved API
response, checksums and `state.json` are in `/data/runs/pem-level2-eaa6092e/`
(`out/level2_summary.json`, `out/level2_posthoc.json`); nothing of it is committed.

| Part | Result | Numbers |
|---|---|---|
| A `table` | PASS | 2,206,994 association tests, 46,514 significant rows, 9,575 of 11,028 phenotypes with a significant row, 201 cell-type names: equal to the paper, in the bundle and in the full table recounted line by line. By direction, in both: 936 significant rows in 220 phenotypes are not positive, 45,578 are links, 9,571 phenotypes have a link by the skill's rule. No row has an unusable `q` or `estimate`. The 201 names map to 99 Cell Ontology terms |
| B1 `pairs`, anatomy | PASS | 1,467 pairs over 495 phenotypes and 99 cell types. Both rows assessable in 546 pairs: true higher 141, shuffled higher 24, equal 381. By phenotype (282 with such a pair): 106 higher, 18 lower, 158 equal; sign test p = 1.2e-16. Every number equals the 0.1.0 run's |
| B2 `pairs`, cell types | PASS | 283 pairs over 95 phenotypes and 19 cell types. Both rows assessable by the cell-type route in 275 pairs: true higher 55, shuffled higher 2, equal 218. By phenotype: 38 higher, 1 lower, 56 equal; sign test p = 7.3e-11. Every number equals the 0.1.0 run's |
| C `fallback` | PASS | 421 phenotypes the table lacks have 3 to 300 usable genes and an anatomy link (420 in 0.1.0); 40 drawn (39 tested without a link, 1 not in the table). 119 pairs: 119 assessable rows through the anatomy route, none citing a slice, 19 above 0 (6 enriched, 13 enhanced) |
| D `blood` | PASS | 200 genes drawn from the tissue table: 40 expressed, 160 not expressed, none unknown. All 200 returned by the API; 0 flag disagreements, 0 median disagreements |
| E1 `multi`, anatomy | **FAIL** (i) | 300 cases of 5 to 20 phenotypes (median 10); 0 to 38 of the 52 tissues linked per case (median 18). 288 cases compared: disease gene higher 80, shuffled mean higher 129, equal 79; sign test p = 1.00. Above 0: 83 of 288 disease-gene rows (28.8%), 295 of 1,440 shuffled rows (20.5%); ratio 1.41 against a claim of 1.27: (ii) holds |
| E2 `multi`, cell types | **FAIL** (i) | 231 cases; 0 to 10 of the slice's 19 cell types linked per case (median 5). 228 compared: 51 higher, 58 lower, 119 equal; p = 0.78. Above 0: 51 of 228 (22.4%) against 92 of 1,144 (8.0%); ratio 2.78 against a claim of 1.81: (ii) holds |
| E3 `multi`, own query rule | **FAIL** (i) | 229 cases (2 of the 231 have no linked cell type in the slice); per case a part of the slice of 7 to 16 cell types (median 11) and 30,565 to 82,707 cells. 228 compared: 56 higher, 72 lower, 100 equal; p = 0.93. Above 0: 56 of 228 (24.6%) against 120 of 1,144 (10.5%); ratio 2.34 against a claim of 1.81: (ii) holds |

What moved against the 0.1.0 run in parts A to D: nothing in B1, B2 and D. Part A gained
the counts by direction. Part C drew other phenotypes, because its population grew by one:
four phenotypes have only negative significant rows (HP:0003674 Onset, HP:0012823 Clinical
modifier, HP:0031797 Clinical course, HP:0012719 Functional abnormality of the
gastrointestinal tract), and the last is a phenotypic abnormality with an anatomy link.

### Part E: what the numbers say

Reported by the run, not judged:

| Arm | Phenotypes | Disease gene above 0 | Shuffled gene above 0 | Ratio |
|---|---|---|---|---|
| E1 anatomy | 5 to 9 | 38 of 135 (28.1%) | 119 of 675 (17.6%) | 1.60 |
| | 10 to 14 | 24 of 87 (27.6%) | 84 of 435 (19.3%) | 1.43 |
| | 15 to 20 | 21 of 66 (31.8%) | 92 of 330 (27.9%) | 1.14 |
| E2 whole slice | 5 to 9 | 27 of 106 (25.5%) | 35 of 534 (6.6%) | 3.89 |
| | 10 to 14 | 8 of 64 (12.5%) | 19 of 320 (5.9%) | 2.11 |
| | 15 to 20 | 16 of 58 (27.6%) | 38 of 290 (13.1%) | 2.11 |
| E3 own query rule | 5 to 9 | 29 of 106 (27.4%) | 45 of 534 (8.4%) | 3.25 |
| | 10 to 14 | 9 of 64 (14.1%) | 29 of 320 (9.1%) | 1.55 |
| | 15 to 20 | 18 of 58 (31.0%) | 46 of 290 (15.9%) | 1.96 |

By value, ratio of the shares of rows at that value against the odds the value claims
(2.08 to its power):

| Arm | 0.25 | 0.5 | 1.0 |
|---|---|---|---|
| Claim | 1.20 | 1.44 | 2.08 |
| E1 anatomy | 1.40 | 1.42 | |
| E2, cell-type route alone | | 1.56 | 5.18 |
| E3, cell-type route alone | | 1.57 | 3.31 |
| E2, row with both routes | 1.67 | 1.22 | 5.16 |
| E3, row with both routes | 1.60 | 1.24 | 3.30 |

- **A shuffled gene scores far more often in a case of many phenotypes.** With one
  phenotype, 77 of 900 assessable shuffled rows were above 0 through the tissues (8.6%, part
  B1) and 7 of 279 through the cell types (2.5%, part B2). With 5 to 20 phenotypes: 20.5%,
  and 8.0% to 10.5%. The disease gene's share did not move (B1 248 of 902, 27.5%; B2 61 of
  278, 21.9%). The designs differ (parts B shuffle the phenotype of a gene, part E the gene
  of a case), so this is a description. The cause is in the rule: the linked units are the
  union over every observed phenotype (a median of 18 of 52 tissues), and any gene specific
  to one of them scores.
- **"The skill is conservative" was a statement about one phenotype per case.** It does
  not hold for the tissues with many phenotypes, where one unrelated gene in five gets a
  value, and with 15 to 20 phenotypes the tissues barely tell the disease gene from another
  (ratio 1.14).
- **The background of the own query costs specificity.** On the same cases, a full
  `enriched` (1.0) went to 31 shuffled rows against the whole slice's background and to 53
  with the six background cell types the query rule names (E2 against E3).
- **Criterion (ii) holds overall and not in every cell of the tables**: value 0.5 with both
  routes (1.22 and 1.24 against 1.44), value 0.5 through the tissues (1.42 against 1.44),
  the tissues with 15 to 20 phenotypes. The values are project priors.

**Criterion (i), read after the run** (`validation/pem_level2_posthoc.py`; post hoc,
descriptive, changes no result). The criterion compares one gene with the mean of five.
Most values are 0, and the mean of five genes is above 0 more often than one gene is, so a
disease gene no different from a shuffled gene is "lower" in most cases that are not ties.
Counted from the saved cases:

| Arm | Disease gene against the mean of five (the criterion) | Any gene of the case in its place | Disease gene against one shuffled gene (the first drawn) |
|---|---|---|---|
| E1 | 80 higher, 129 lower (38% of non-ties) | 360 higher, 898 lower (29%) | 70 higher, 50 lower, 168 equal; sign test p = 0.041 |
| E2 | 51 higher, 58 lower (47%) | 143 higher, 511 lower (22%) | 49 higher, 13 lower, 165 equal; p = 2.4e-06 |
| E3 | 56 higher, 72 lower (44%) | 176 higher, 592 lower (23%) | 50 higher, 17 lower, 160 equal; p = 3.4e-05 |

So the registered criterion could not have been met by a line this sparse, and the failure
of (i) does not show that the disease gene scores below a shuffled gene: against one
shuffled gene it scores above, clearly through the cell types and weakly through the
tissues. None of this turns the result: the criterion was fixed before the run, these
counts were chosen after it, and p = 0.041 is one of several readings that could have been
taken. A next run needs a new first criterion, registered and dated before new cases
(another seed) are scored.

**A slice from a case's own `atlas_query.json` was not fetched.** For the 300 cases of E1
the query names 8 to 67 cell types (median 35; 2 to 61 of them linked) and 3,872,598 to
31,821,925 primary cells of the release (median 20,585,156); none is within the 200,000
cells `cellxgene-census-fetch` fetches without `--allow-large`. One case (M0000, 14
phenotypes, 6 genes, 60 cell types) was run through the skill and its query given to the
fetcher with `--estimate-only`: 31,393,427 cells x 6 genes, about 12.8 GB by the fetcher's
estimate (43 s; `own_query_example/` in the run folder). Its fetch was left to the project:

```bash
uv run --extra cellxgene-census-fetch python skills/cellxgene-census-fetch/cellxgene_census_fetch.py \
    --input /data/runs/pem-level2-eaa6092e/own_query_example/skill_out/atlas_query.json \
    --allow-large --output /data/work/pem-ownquery-M0000/slice
```

Its time is not known: the one measurement on this machine is 92,311 cells x 237 genes in
10 minutes at 3.1 GB of memory. One case is an example, not an arm; an arm of such cases
costs that many fetches. E3 is the reduced route taken instead.

Other numbers of the run:

- Most assessable true pairs score 0: 60 of 275 are above 0 through the cell-type route
  (22%), 153 of 546 through the anatomy fallback (28%). A row of "assessed, nothing" is the
  usual answer for a true gene of a phenotype and must not be read against a candidate.
- Mean value of the both-assessable pairs: 0.165 true against 0.015 shuffled (B2), 0.100
  against 0.017 (B1).
- Part C against its shuffled pairs (not a criterion): 19 true rows higher, 4 lower; by
  phenotype 13 against 3, sign test p = 0.011 (0.1.0, on another draw of 40 phenotypes: 12
  against 4, 9 against 3, p = 0.073).
- Coverage of the anatomy link over the 18,506 phenotypic abnormalities of the HPO release:
  9,945 linked within the default climb of 4 levels (526 on the term itself), 128 too
  general, 8,433 without a link. Of the terms without a cell-type link in the table, 4,278
  have an anatomy link and 4,760 have neither route. With no limit on the climb a further
  4,009 terms would link and 4,424 never do (`anatomy_coverage_climb_50` of the summary; the
  default stays 4, a project prior). `pem_defaults.json` now gives these counts.

Cost. Stated before launch: 20 to 40 minutes, under 6 GB of memory, under 500 MB of disk.
Measured: 32 minutes (most of it the 229 per-case parts of the slice in E3), 0.8 GB of
resident memory at the one reading taken, a run folder of 45 MB. The 0.1.0 run measured the
slice fetch: 10 minutes, 3.1 GB, a 16 MB slice.

### The slice

91,196 primary cells of 19 cell types and 237 genes, from 19 datasets. The fetcher's own
release check reported a disagreement for two cell types (trophoblast giant cell
CL:0002488, 1,156 cells against 1,221; kidney loop of Henle epithelial cell CL:1000909,
8,749 against 9,799) and warned not to use the slice before the cause is found. Looked up
in the release directly for the 0.1.0 run (`slice_check/census_probe.txt` in
`/data/runs/pem-level2-aaabd808/`): the release's obs table holds 1,156 and 8,749 rows of
these types with `is_primary_data` true, all of which are in the slice, and all with
distinct `observation_joinid`. The difference is between the release's
`summary_cell_counts` table and its own obs table, for these two types; the slice equals
obs. Why the release's two tables differ was not found, and the slice was used with the
warning standing.

Cells per assay: microwell-seq 46,675, sci-RNA-seq3 24,017, 10x 3' v3 9,490, 10x 3' v2
5,997, 10x multiome 1,794, TruDrop 1,467, 10x gene expression flex 1,375, 10x 5' v1 358,
10x 5' v2 17, Smart-seq2 4, 10x 5' transcription profiling 2. All microwell-seq cells are
of one dataset (collection doi 10.1038/s41586-020-2157-4, "Construction of a human cell
landscape at single-cell level") and all sci-RNA-seq3 cells of one other (doi
10.1126/science.aba7721, "A human cell atlas of fetal gene expression"), by the release's
`census_info/datasets` table (`slice_check/slice_datasets.txt`).

### Limits

- **Part E failed, and its first criterion was badly built** (above). What part E does show
  is in its tables; what it does not show is that the line is safe to count at its stated
  weight in a case of many phenotypes.
- **Overlap with the base for a known disease gene** (final review, finding 3). The table's
  links were fitted on HPO's gene annotations weighted by GenCC evidence (Schilder 2026,
  Methods). Exomiser's human phenotype score also uses HPO gene annotations, and PLAN.md
  7.3 lists "Known human gene-phenotype match" as already in the base. For a gene annotated
  to the observed phenotypes this line is therefore not independent of the base, and every
  true pair and disease gene of this validation is such a gene. **Note for the
  integrator's design**: decide how `celltype_match` counts next to the base for such a
  gene, and what a value is worth in a case of many phenotypes; nothing in the integrator
  was changed here.
- **Part B2 is not an independent replication.** Schilder 2026 built the table from the
  gene annotations of the HPO and cell-type specificity in two atlases, Descartes Human and
  the Human Cell Landscape. The true pairs here are HPO gene annotations, and 70,692 of the
  slice's 91,196 cells (77.5%) belong to those two atlases as the Census hosts them. B2
  therefore shows mostly that the skill's fold rule on shares of cells recovers, in the same
  cells, the signal the table was fitted on. Looked at after the 0.1.0 result, so
  descriptive only: in the six cell types with under half of their cells from the two
  atlases true rows were higher in 18 pairs and shuffled rows in none; in the other
  thirteen, 37 against 2. Parts E2 and E3 use the same slice and share the limit.
- **Part B1 shares the annotations too**, and so does E1. GTEx bulk tissue is independent
  of both atlases, but a phenotype enters the table because its annotated genes are specific
  to a cell type. No part measures how often a causal gene of a real patient scores; that
  needs cases, not annotations.
- **63% of the pairs of part B1 were not compared.** Of 1,467 pairs, 921 had a row that was
  not assessable (565 true rows, 567 shuffled rows; in 1,093 of them the ontologies link no
  measured tissue to the phenotype, in 39 only a term too general); the criterion rests on
  546.
- **Part D drew only genes whose symbol names exactly one line of the tissue table** (and
  whose Ensembl gene no other symbol shares). A candidate found by a symbol with several
  lines is `unknown` in the blood table; that path has one test on the synthetic demo and no
  check against the provider. Part D also asks the same provider twice: it checks the
  reading of the file, the column, the versioned identifiers and the threshold, and cannot
  find an error in GTEx.
- **Developmental stage is lost.** The prefixes `Adult_`, `Fetus_` and `HESC_` of the
  table's cell-type names are removed before mapping, as in the source's own map; a link
  found in fetal cells is matched against cells of whatever stage the slice holds.
- **The tau known-answer test takes its formula from another skill of this repository**
  (`celltype-specificity-profiler`'s documentation), not from an outside source. Tau is
  descriptive and enters no value.
- **The slice carries its fetcher's cell-count warning** for two cell types (above).
- **The slice's cell types were chosen by cell count**, 500 to 10,000 primary cells, to fit
  the fetcher's size guard: 19 of the 95 cell types of the table that the release holds
  (99 in the table). The 73 with more than 10,000 primary cells, among them oligodendrocyte,
  neuron, fibroblast, astrocyte and macrophage, and the 3 with fewer than 500 were not
  tried. A reduced route, recorded in `slice_plan.json`. E2 and E3 inherit it: their cases
  are the 237 genes of the slice, and a case's linked cell types outside the slice are not
  measured.
- **E3 is a reduced route** of its own: the query's rule inside 19 cell types, not a slice
  of the 8 to 67 cell types a case's query names.
- **Shares of cells depend on the assay.** 51% of the slice is microwell-seq and 26%
  sci-RNA-seq3. A cell type measured by a sparser assay looks less expressed.
- **Cases and pairs are not independent**: phenotypes share genes and cell types, the
  diseases of part E share terms, and one gene can be a shuffled gene of several cases. The
  sign tests are the stated rules; their p-values are descriptions, not calibrated error
  rates.
- **The values and cut-offs are project priors** (`pem_defaults.json`): fold 4, floors 0.1
  and 1 TPM, values 1.0 / 0.5 / 0.5 / 0.25, climb 4, and the sign cut of the link rule.
  Level 2 does not calibrate them.
- **Not checked from the sources**: the formula behind the table's `fold_change` column was
  not reproduced, and which commit of MSTExplorer made the table attached to v0.1.10 is not
  stated in the release.
- **Bundle location.** The run read the bundle in `/data/work/pem-refs/bundle-2026-12-06`;
  the default `refs_dir` of `pem_defaults.json` does not exist yet on this machine.
- **Licences.** The HPO file states its licence as https://hpo.jax.org/app/license. The
  MSTExplorer package is GPL-3; the licence of its result table and name map is not stated.
  The GTEx licence page was not read. No source file is committed; the demo bundle is
  synthetic.
- Run on Python 3.12 only.

## Level 1

`uv run pytest skills/phenotype-expression-matcher/tests/`: unit and Hypothesis property
tests of the fold rule, the thresholds, the link lookup (direction included), the anatomy
climb and the readers; known-answer tests whose expected values come from the cited
sources; end-to-end tests on the synthetic demo bundle and slice (demo, not-assessable
inputs, order independence, reproducibility checksums); the demo snapshot; a test that the
bundle's cut and `link_q_max` cannot drift apart; tests of the level-2 script itself (exact
sign test against worked values, the layout of a real annotations file and of a real
estimate result, every part offline on the demo bundle, the criteria of part E on
hand-made cases) and of the post hoc script; tests of the sample-report builder (three need
reportlab and one test of `pem_prepare_refs.py` needs rdata, both from the skill's extra;
the cross-check of the sign test against scipy runs where scipy is installed).

## Gate 2 on merged code

**0.1.0** (13 December 2026). Step 5 replayed on `monogenic` at 8547585e, with the slice and plan of run `pem-level2-aaabd808` copied in and part D replayed offline from the saved GTEx Portal response. Every part of that version (A to D) PASS; `level2_summary.json` equalled the branch run's apart from timestamps and commit. Results in `/data/runs/pem-gate2-8547585e/`. 0.1.0 was not released: the final review followed.

**0.1.1**: not yet replayed on merged code. The command, about 32 minutes, exit code 1 expected while part E fails:

```bash
RUN=/data/work/pem-gate2-<commit>; mkdir -p $RUN
cp -r /data/runs/pem-level2-eaa6092e/slice /data/runs/pem-level2-eaa6092e/plan $RUN/
uv run python skills/phenotype-expression-matcher/validation/pem_level2.py \
    --refs /data/work/pem-refs/bundle-2026-12-06 \
    --annotations /data/work/pem-sources/hpo-annotations/genes_to_phenotype.txt \
    --full-table /data/work/pem-cache/phenomix_results.tsv.gz \
    --slice $RUN/slice --slice-plan $RUN/plan/slice_plan.json \
    --release-counts /data/runs/pem-level2-aaabd808/estimate/result.json \
    --blood-response /data/runs/pem-level2-eaa6092e/out/blood/gtex_api_medianGeneExpression.json \
    --output $RUN/out
uv run python skills/phenotype-expression-matcher/validation/pem_level2_posthoc.py --run $RUN/out
```
