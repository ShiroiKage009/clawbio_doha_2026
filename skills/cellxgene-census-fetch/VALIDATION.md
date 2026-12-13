# Validation: cellxgene-census-fetch

## Level 2 (PLAN.md 9.2)

Criterion, from PLAN.md section 9.2, row 6:

> A small live slice from the pinned release; cell and gene counts agree with the
> release's own metadata.

### Command

```bash
uv sync --extra cellxgene-census-fetch        # Python below 3.13
uv run --extra cellxgene-census-fetch python skills/cellxgene-census-fetch/validation/ccf_level2.py \
    --out /data/runs/census-level2-prerun
```

`validation/ccf_level2.py` runs the skill's own CLI live, twice, and then reads the release's
metadata a second time by its own route (`cellxgene_census` directly, not through the
skill): `census_info/summary`, the `cell_type` rows of `census_info/summary_cell_counts`
for `homo_sapiens`, and the `feature_id` and `nnz` columns of the var table.

| Slice | Query | Checks |
|---|---|---|
| A | PP cell (CL:0000696) and eosinophil (CL:0000771), any tissue, every gene, primary and duplicate cells | cells per type = release `total_cell_count`; primary cells per type = `unique_cell_count`; manifest `cell_counts` the same; genes = var rows; for every cell, the non-zero entries of its row = its `nnz` in the release's obs table; for every gene, its non-zero entries in the slice at most its release-wide var `nnz` |
| B | the same two types, primary cells only, the six genes of the recorded capture | cells per type = `unique_cell_count`; the six genes present; the skill's own release check reports no disagreement |

The two cell types were chosen from the release's own `summary_cell_counts` (read when the
capture was recorded) as small human types with and without duplicate cells. The six genes
were resolved from the release's var table by symbol (INS, GCG, SST, CHGA, CD207, GAPDH).

### Data and versions

- CZ CELLxGENE Discover Census LTS 2025-11-08 (Census schema 2.4.0, dataset schema 7.0.0),
  opened by tag; S3 bucket `cellxgene-census-public-us-west-2`, unsigned.
- cellxgene-census 1.17.0, tiledbsoma 2.2.0 (libtiledbsoma 2.30.0), anndata 0.13.4,
  pandas 3.1.1, numpy 2.5.5, Python 3.12.16; WSL 2 Ubuntu 24.04.
- Skill commit: 4575d20c (branch `skill/cellxgene-census-fetch`, before merge).

### Result

**PASS**, 16 of 16 checks, 2026-12-06 13:34 to 13:47 (+03:00). Output, log and result in
`/data/runs/census-level2-prerun/` (`level2_result.json`, `level2.log`, `state.json`); not
committed.

| Check | Slice | Release metadata |
|---|---:|---:|
| A: PP cell (CL:0000696), cells | 761 | total_cell_count 761 |
| A: PP cell, primary cells | 761 | unique_cell_count 761 |
| A: eosinophil (CL:0000771), cells | 935 | total_cell_count 935 |
| A: eosinophil, primary cells | 502 | unique_cell_count 502 |
| A: genes (slice, manifest) | 61,497, 61,497 | var rows 61,497 |
| A: cells whose row nnz differs from obs `nnz` | 0 of 1,696 | (slice nnz 3,873,273) |
| A: genes whose slice nnz exceeds var `nnz` | 0 of 61,497 | |
| B: PP cell, primary cells | 761 | unique_cell_count 761 |
| B: eosinophil, primary cells | 502 | unique_cell_count 502 |
| B: genes | 6 | the six requested |
| B: the skill's own release check | no disagreement | |

Also passed: release build date 2025-11-08, manifest `cell_counts` of A equal to the
release, both slices exit 0. Cost: slice A 504 s and 71.6 MB on disk (`.h5ad`), slice B 198 s;
the run moved no more than the slices and the metadata tables.

### Run on merged code (gate 2)

Repeated 2026-12-06 15:28 to 15:39 (+03:00) from commit `57710a09` on `monogenic`, with the
command above (`--out /data/runs/ccf-level2-57710a09/out`; launcher, log and `state.json` in
`/data/runs/ccf-level2-57710a09/`). **PASS, 16 of 16 checks**, every value equal to the table
above (release 2025-11-08; PP cell 761 / 761; eosinophil 935 / 502; 61,497 genes; 0 of 1,696
cells with a differing `nnz`; total slice nnz 3,873,273; slice B six genes, no disagreement).
Cost: slice A 398 s and 71.6 MB, slice B 182 s.

### Limits

- After this run, the size estimate gained a cell-metadata term and `--estimate-only` stopped
  being refused above the limit (found on a live estimate of T cell); the fetch path the run
  exercised is unchanged.
- The run above was on the branch before merge; it was repeated on the merged code (below).
- The check of cells is exact only without a tissue filter: the release summary has no
  cross-tab of cell type by tissue, so with a tissue filter the skill can only check "at
  most". Slice A and B have no tissue filter.
- The per-cell `nnz` check holds only for a slice of every gene; slice B (six genes) is
  checked by counts alone.
- Labels of cell types and tissues come from the release's summary table; the skill does not
  read the Cell Ontology, so a term the release does not list is written with the query's
  label or its identifier, and counts zero.
- The presence-matrix block is checked against the matrix only through the live test, which
  compares the live demo query with its recorded replay (`tests/test_ccf_live.py`).
- Data licence: CC BY 4.0, attribution required. Stated by the AWS Open Data registry entry
  `biohub-cellxgene-census.yaml` (the older `czi-cellxgene-census` address returns 404 after a
  rename), the cellxgene-census README and the CZ CELLxGENE Discover Data Submission Policy, all
  read 2026-12-06; the pages read earlier, which name no licence, stay listed in
  `recorded/census-2025-11-08/capture.json`. The policy page shows no last-updated date.
  `recorded/census-2025-11-08/NOTICE.md` credits the three source datasets of the capture.

## Level 1

`uv run pytest skills/cellxgene-census-fetch/tests/`: unit and Hypothesis property tests of
the query, filters, selection, counts, per-gene summary and size estimate; end-to-end tests
on the recorded capture (demo, empty match, failed fetch, missing extra, size guard,
estimate only, coverage refusals, order independence, two runs identical, reproducibility
checksums); known-answer tests against the release metadata in the capture and the totals
printed on the Census data release page; one live test (`network`, skipped without the extra)
that fetches the demo query and compares it with its recorded replay; the demo snapshot.

## 0.1.1 (13 December 2026): module copy only

`ccf_contract_io.py` is replaced with the canonical `contracts/contract_io.py` after contracts patch 1 (producer rename; the schema fingerprint no longer covers `x-written-by` and `x-read-by`). The skill never calls the changed lines, it carries none of the five patched schemas, and no output other than the version string changes. Merged and not released on its own (user, 13 December 2026), as was done for hpo-extractor 0.1.2.
