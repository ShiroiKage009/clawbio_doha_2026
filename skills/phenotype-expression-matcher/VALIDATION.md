# Validation: phenotype-expression-matcher

## Level 2 (PLAN.md 9.2)

Criterion, from PLAN.md section 9.2, row 7:

> Gene-phenotype pairs from the top of the HPO-to-cell-type table score above shuffled
> pairs; the anatomy fallback answers for a phenotype the table lacks; the blood flag agrees
> with GTEx whole blood on a sample of genes.

`validation/pem_level2.py` turns it into five parts. Each is PASS or FAIL by a rule written
in the script's header on 2026-12-13, before the first scoring run; the script and its
criteria were not changed after a score was seen. Every score comes from the skill's own
code path (`match_files`, `blood_rows`) on case files the script writes: one case per pair,
with one gene and one observed phenotype.

| Part | What is checked | Rule |
|---|---|---|
| A `table` | The bundle's table is the published one | Five counts equal those printed in Schilder 2026; every cell-type name of a significant row has a Cell Ontology term in the name map |
| B1 `pairs`, anatomy | True pairs against shuffled pairs through the anatomy fallback (no slice) | Among pairs where both rows are assessable, more true rows score higher than shuffled rows; the same by phenotype, with a one-sided exact sign test below 0.05 |
| B2 `pairs`, cell types | The same through the cell-type route on a real atlas slice | The same rule, read on the cell-type route alone |
| C `fallback` | The anatomy fallback answers for phenotypes the table lacks | Every drawn pair gets an assessable row through the anatomy route, none cites a slice, at least one row is above 0 |
| D `blood` | The blood flag against GTEx whole blood asked a second way | Every sampled gene is returned by the GTEx Portal API, the flag is the same for every gene, the medians differ by less than 0.001 TPM or 0.1% |

A true pair is a gene with a phenotype the HPO annotates it to. Its shuffled pair is the
same gene with a drawn phenotype of another cell type (B) or of other tissues (C) that the
gene is annotated to neither directly nor through the hierarchy. Phenotypes are taken per
cell type by ascending q (5 per cell type), with 3 to 300 annotated genes in the tissue
table; 3 genes are drawn per phenotype. The seed is 20261213. Pairs of one phenotype share
its link and are not independent, so the test counts phenotypes: the sign of a phenotype
is the sign of its mean difference over its pairs.

The pairs of part B2 are drawn by `--plan-slice` before the slice exists. The slice holds
the cell types of the table with between 500 and 10,000 primary cells in the atlas release
(at most the 20 with the most cells), chosen by cell count alone; 20 x 10,000 cells is the
largest slice the fetcher's default size guard lets through.

### Commands

```bash
REFS=/data/work/pem-refs/bundle-2026-12-06
ANN=/data/work/pem-sources/hpo-annotations/genes_to_phenotype.txt
RUN=/data/work/pem-level2-aaabd808        # copied to /data/runs/pem-level2-aaabd808 when finished
L2="uv run python skills/phenotype-expression-matcher/validation/pem_level2.py --refs $REFS --annotations $ANN"

# 1. the cell types of the table, as a query for an atlas fetcher
$L2 --plan-celltypes --output $RUN/plan
# 2. how many primary cells the release holds of each (no expression is read)
uv run --extra cellxgene-census-fetch python skills/cellxgene-census-fetch/cellxgene_census_fetch.py \
    --input $RUN/plan/celltypes_query.json --estimate-only --output $RUN/estimate
# 3. the slice query and the pairs of part B2
$L2 --plan-slice $RUN/estimate/result.json --output $RUN/plan
# 4. the slice (live)
uv run --extra cellxgene-census-fetch python skills/cellxgene-census-fetch/cellxgene_census_fetch.py \
    --input $RUN/plan/slice_query.json --output $RUN/slice
# 5. every part
$L2 --full-table /data/work/pem-cache/phenomix_results.tsv.gz \
    --slice $RUN/slice --slice-plan $RUN/plan/slice_plan.json --blood-api --output $RUN/out
```

Steps 2 and 4 run another skill's CLI as a separate step of the validation; the skill
itself imports and calls no other skill. Steps 1, 3 and 5 need no extra; step 5 with
`--blood-api` needs the network. Without `--slice` part B2 is left out, and without
`--blood-api` or `--blood-response <saved.json>` part D is `NOT RUN` and the run ends
`INCOMPLETE` (exit 1). The script exits 0 only when every part passes.

### Data and versions

Reference bundle `pem-refs/1`, built by `pem_prepare_refs.py` on 2026-12-06 (not synthetic).
The addresses, sizes and checksums are those of its `SOURCES` table; the checksum column
shows the first 16 characters of the source file's SHA-256.

| Source file | Address | Release | Published | SHA-256 | Retrieved |
|---|---|---|---|---|---|
| `phenomix_results.tsv.gz` (the table and the list of phenotypes tested) | https://github.com/neurogenomics/MSTExplorer/releases/download/v0.1.10/phenomix_results.tsv.gz | v0.1.10 | 2024-03-10 | `f9c0deaf2c82c8a6` | 2026-12-06 |
| `celltype_maps.rda` | https://raw.githubusercontent.com/neurogenomics/MSTExplorer/a2560ebab468364f07be518c75eb23a62df84f4d/data/celltype_maps.rda | a2560ebab468 | not stated | `06d12cdae746de61` | 2026-12-06 |
| `hp-base.obo` | https://github.com/obophenotype/human-phenotype-ontology/releases/download/v2025-05-06/hp-base.obo | v2025-05-06 | 2025-05-06 | `01e72fefe2a34aac` | 2026-12-06 |
| `uberon-basic.obo` | https://github.com/obophenotype/uberon/releases/download/v2026-11-05/uberon-basic.obo | v2026-11-05 | 2026-11-05 | `1f119822dc2dfd7a` | 2026-12-06 |
| `tissueSiteDetail_gtex_v10.json` | https://gtexportal.org/api/v2/dataset/tissueSiteDetail?datasetId=gtex_v10&itemsPerPage=250 | gtex_v10 | live response, no pinned checksum | `0e1ce03a415da564` | 2026-12-06 |
| `GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz` | https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz | v10 | not stated | `b951fd32aae5cad4` | 2026-12-06 |

- Gene-phenotype pairs: `genes_to_phenotype.txt` of the HPO release v2025-05-06, the
  release of the bundle's HPO file
  (https://github.com/obophenotype/human-phenotype-ontology/releases/download/v2025-05-06/genes_to_phenotype.txt,
  retrieved 2026-12-06, 19,774,160 bytes, SHA-256 `88baec56152a104309e23df3d61fc590d36a207687dcfae488bac1a447b3730a`).
  10,235 terms carry an annotation; 57,757 genes of the tissue table are usable.
- The paper's counts: Schilder 2026 (doi 10.1186/s13073-026-01692-0), read in the Europe
  PMC full text of PMC13411100 on 2026-12-06.
- Atlas slice: CZ CELLxGENE Discover Census 2025-11-08 (Census schema 2.4.0), fetched live
  on 2026-12-13 with cellxgene-census 1.17.0 and tiledbsoma 2.2.0; `atlas_slice.h5ad`
  SHA-256 `d7d61196de4ade6a5b762d8955f9ff0695a09d77483ed7e88454ea101fc953dd`.
- GTEx Portal API v2, `expression/medianGeneExpression`, `datasetId=gtex_v10`,
  `tissueSiteDetailId=Whole_Blood`, asked on 2026-12-13; the response is saved with the run.
- Python 3.12.16, anndata 0.13.4, numpy 2.5.5, pandas 3.1.1, jsonschema 4.26.0, h5py 3.16.0;
  WSL 2 Ubuntu.
- Skill 0.1.0 at commit `51202683` (detached head on top of `skill/phenotype-expression-matcher`,
  before merge). The plan and the slice were made at `aaabd808`; the planning code and the
  criteria did not change between the two commits (the later commit adds reporting only).

### Result

**PASS**, five of five parts, 2026-12-13. Outputs, logs, the saved API response and
`state.json` are in `/data/runs/pem-level2-aaabd808/` (`out/level2_summary.json`); nothing
of it is committed.

| Part | Result | Numbers |
|---|---|---|
| A `table` | PASS | 2,206,994 association tests, 46,514 significant rows, 9,575 of 11,028 phenotypes with a link, 201 cell-type names: equal to the paper in the bundle and in the full table recounted line by line (its SHA-256 equals the bundle's `source_sha256`). The 201 names map to 99 Cell Ontology terms; no row has an unusable q |
| B1 `pairs`, anatomy | PASS | 1,467 pairs over 495 phenotypes and 99 cell types. Both rows assessable in 546 pairs: true higher 141, shuffled higher 24, equal 381. By phenotype (282 with such a pair): 106 higher, 18 lower, 158 equal; sign test p = 1.2e-16 |
| B2 `pairs`, cell types | PASS | 283 pairs over 95 phenotypes and 19 cell types. Both rows assessable by the cell-type route in 275 pairs: true higher 55, shuffled higher 2, equal 218. By phenotype: 38 higher, 1 lower, 56 equal; sign test p = 7.3e-11 |
| C `fallback` | PASS | 420 phenotypes the table lacks have 3 to 300 usable genes and an anatomy link; 40 drawn (39 tested without a link, 1 not in the table). 120 pairs: 120 assessable rows through the anatomy route, none citing a slice, 12 above 0 (4 enriched, 8 enhanced) |
| D `blood` | PASS | 200 genes drawn from the tissue table: 40 expressed, 160 not expressed, none unknown. All 200 returned by the API; 0 flag disagreements, 0 median disagreements |

What the numbers say beyond PASS:

- The skill is conservative. Most assessable true pairs score 0: 60 of 275 are above 0
  through the cell-type route (22%), 153 of 546 through the anatomy fallback (28%).
  Shuffled pairs above 0: 7 of 275 (2.5%) and 36 of 546 (6.6%). A row of "assessed, nothing"
  is the usual answer for a true gene of a phenotype, so it must not be read as evidence
  against a candidate.
- Mean value of the both-assessable pairs: 0.165 true against 0.015 shuffled (B2), 0.100
  against 0.017 (B1).
- Part C against its shuffled pairs (not a criterion): 12 true rows higher, 4 lower; by
  phenotype 9 against 3, sign test p = 0.073. The fallback answers for these phenotypes, but
  40 phenotypes do not show that it separates true from shuffled pairs there.
- Coverage of the anatomy link over the 18,506 phenotypic abnormalities of the HPO release:
  9,945 linked within the default climb of 4 levels (526 on the term itself), 128 too
  general, 8,433 without a link. Of the terms without a cell-type link in the table, 4,277
  have an anatomy link and 4,760 have neither route. With no limit on the climb a further
  4,009 terms would link and 4,424 never do (measured with the same code,
  `anatomy_max_climb` 50; the default stays 4, a project prior).

Cost. The estimate stated before the slice fetch was 92,311 cells x 237 genes, 5 to 30
minutes, under 2 GB of memory and under 300 MB of disk. Measured: 10 minutes, 3.1 GB of
resident memory at its highest reading (above the estimate), a 16 MB slice. The cell-count
estimate took 43 s, the scoring run 78 s; the run folder is 25 MB.

### The slice

91,196 primary cells of 19 cell types and 237 genes, from 19 datasets. The fetcher's own
release check reported a disagreement for two cell types (trophoblast giant cell
CL:0002488, 1,156 cells against 1,221; kidney loop of Henle epithelial cell CL:1000909,
8,749 against 9,799) and warned not to use the slice before the cause is found. Looked up
in the release directly (`slice_check/census_probe.txt` in the run folder): the release's
obs table holds 1,156 and 8,749 rows of these types with `is_primary_data` true, all of
which are in the slice, and all with distinct `observation_joinid`. The difference is
between the release's `summary_cell_counts` table and its own obs table, for these two
types; the slice equals obs. Why the release's two tables differ was not found.

Cells per assay: microwell-seq 46,675, sci-RNA-seq3 24,017, 10x 3' v3 9,490, 10x 3' v2
5,997, 10x multiome 1,794, TruDrop 1,467, 10x gene expression flex 1,375, 10x 5' v1 358,
10x 5' v2 17, Smart-seq2 4, 10x 5' transcription profiling 2. All microwell-seq cells are
of one dataset (collection doi 10.1038/s41586-020-2157-4, "Construction of a human cell
landscape at single-cell level") and all sci-RNA-seq3 cells of one other (doi
10.1126/science.aba7721, "A human cell atlas of fetal gene expression"), by the release's
`census_info/datasets` table (`slice_check/slice_datasets.txt`).

### Limits

- **Part B2 is not an independent replication.** Schilder 2026 built the table from the
  gene annotations of the HPO (with GenCC evidence) and cell-type specificity in two
  atlases, Descartes Human and the Human Cell Landscape. The true pairs here are HPO gene
  annotations, and 70,692 of the slice's 91,196 cells (77.5%) belong to those two atlases as
  the Census hosts them. B2 therefore shows mostly that the skill's fold rule on shares of
  cells recovers, in the same cells, the signal the table was fitted on. Looked at after the
  result, so descriptive only: in the six cell types with under half of their cells from the
  two atlases (mature neutrophil, mucous cell of stomach, tuft cell, epithelial cell of
  thymus, lens fiber cell, epicardial adipocyte) true rows were higher in 18 pairs and
  shuffled rows in none; in the other thirteen, 37 against 2.
- **Part B1 shares the annotations too.** GTEx bulk tissue is independent of both atlases,
  but a phenotype enters the table because its annotated genes are specific to a cell type,
  and the pairs are drawn from those same annotations. Neither part measures how often a
  causal gene of a real patient scores; that needs cases, not annotation pairs.
- **The slice's cell types were chosen by cell count**, 500 to 10,000 primary cells, to fit
  the fetcher's size guard: 19 of the 95 cell types of the table that the release holds
  (99 in the table). The 73 with more than 10,000 primary cells, among them oligodendrocyte,
  neuron, fibroblast, astrocyte and macrophage, and the 3 with fewer than 500 were not
  tried. This is a reduced route, taken on purpose and recorded in `slice_plan.json`.
- **Background of the fold rule.** In the slice the unlinked cell types of a row are the
  other 18 types of this slice. A slice asked by the skill's own `atlas_query.json` carries
  the linked types and 6 background types (`query_background_celltypes`), so the fold a real
  case sees is taken against a different background.
- **Shares of cells depend on the assay.** The rule compares the share of cells with a
  count across cell types without regard to assay; 51% of the slice is microwell-seq and
  26% sci-RNA-seq3. A cell type measured by a sparser assay looks less expressed.
- **Part D asks the same provider twice.** The API serves the GTEx v10 medians the bundle's
  file holds. The part checks the reading of the file, the tissue column, the versioned
  gene identifiers and the threshold; it cannot find an error in GTEx.
- **Part C** shows that the fallback answers; see above for how weakly it separates true
  from shuffled pairs on 40 phenotypes.
- **Pairs are not independent**, also across phenotypes that share genes or a cell type;
  the sign test by phenotype is the stated rule, and its p-value is a description, not a
  calibrated error rate.
- **The values and cut-offs are project priors** (`pem_defaults.json`): fold 4, floors 0.1
  and 1 TPM, values 1.0 / 0.5 / 0.5 / 0.25, climb 4. Level 2 does not calibrate them.
- **Run before merge**, on a detached head. Gate 2 asks for the run on the merged code:
  step 5 above with the slice and plan already in `/data/runs/pem-level2-aaabd808/`
  (`--blood-response out/blood/gtex_api_medianGeneExpression.json` replays part D offline).
- **Bundle location.** The run read the bundle in `/data/work/pem-refs/bundle-2026-12-06`;
  the default `refs_dir` of `pem_defaults.json`, `/data/refs/phenotype-expression-matcher`,
  does not exist yet on this machine.
- **Licences.** The HPO file states its licence as https://hpo.jax.org/app/license. The
  MSTExplorer package is GPL-3; the licence of its result table and name map is not stated.
  The GTEx licence page was not read. No source file is committed; the demo bundle is
  synthetic.
- Run on Python 3.12 only.

## Level 1

`uv run pytest skills/phenotype-expression-matcher/tests/`: unit and Hypothesis property
tests of the fold rule, the thresholds, the link lookup, the anatomy climb and the readers;
known-answer tests whose expected values come from the cited sources; end-to-end tests on
the synthetic demo bundle and slice (demo, not-assessable inputs, order independence,
reproducibility checksums); the demo snapshot; tests of the level-2 script itself (exact
sign test against worked values, the layout of a real annotations file and of a real
estimate result, every part offline on the demo bundle); tests of the sample-report builder
(three need reportlab and one test of `pem_prepare_refs.py` needs rdata, both from the
skill's extra; the cross-check of the sign test against scipy runs where scipy is installed).

## Gate 2 on merged code (13 December 2026)

Step 5 replayed on `monogenic` at 8547585e (skill 7 merged at its gate-1 merge, then contracts patch 1), with the slice and plan of run `pem-level2-aaabd808` copied in and part D replayed offline from the saved GTEx Portal response (`--blood-response`). Every part PASS; `level2_summary.json` equals the branch run's apart from timestamps and commit. 1 min 15 s. Results in `/data/runs/pem-gate2-8547585e/` (32 files, checksums verified after the copy).
