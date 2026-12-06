---
name: cellxgene-census-fetch
description: >-
  Fetches a single-cell expression slice (cell types, tissues, genes) from the CZ CELLxGENE
  Census at the pinned LTS release 2025-11-08 and writes it as an AnnData file with an
  atlas-slice/1.0 manifest, its cell counts checked against the release's own metadata.
license: MIT
compatibility: "Needs network access to census.cellxgene.cziscience.com, cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com; live mode only, --demo and --recorded are offline"
metadata:
  version: "0.1.0"
  author: ClawBio monogenic project
  domain: transcriptomics
  tags:
    - single-cell
    - cellxgene
    - census
    - expression-atlas
    - cell-type
    - anndata
  data_license: >-
    CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/), attribution to the original data
    contributors required; stated by the AWS Open Data registry entry biohub-cellxgene-census, the
    cellxgene-census README and the CZ CELLxGENE Discover Data Submission Policy (read 2026-12-06).
    The CELLxGENE Terms of Use forbid attempts to re-identify individuals. The recorded capture in
    recorded/ is a modified subset under the same licence; its NOTICE.md credits every source dataset
  inputs:
    - name: query
      type: file
      format:
        - json
      description: >-
        Query file: cell_types (ontology terms, at least one), tissues (UBERON terms of
        tissue_general; empty means any), genes (unversioned Ensembl gene identifiers, or null
        for every gene), organism (default Homo sapiens), primary_only (default true)
      required: true
    - name: recorded
      type: directory
      format:
        - h5ad
        - json
      description: Optional recorded capture (capture.json, slice.h5ad) to replay instead of the live Census
      required: false
  outputs:
    - name: slice
      type: file
      format:
        - h5ad
      description: atlas_slice.h5ad, raw counts (float32 CSR) with Census cell and gene metadata and the feature presence block of its datasets
    - name: manifest
      type: file
      format:
        - json
      description: atlas_slice.json (contract atlas-slice/1.0) naming release, query, file checksum, counts and column roles
    - name: report
      type: file
      format:
        - md
      description: Release, query, filter sent, size estimate, cells per cell type against the release's counts, cells with counts per gene, source datasets
    - name: result
      type: file
      format:
        - json
      description: Machine-readable summary (status slice, empty, estimate or failed) and the same tables
  dependencies:
    python: ">=3.12"
    packages:
      - anndata>=0.13
      - jsonschema>=4.26.0
  demo_data:
    - path: demo/query.json
      description: Two small human cell types and one absent from the human release, six genes
    - path: recorded/census-2025-11-08/slice.h5ad
      description: Trimmed real slice of Census 2025-11-08 (every cell of three small cell types, six genes), with its query, capture date and licence (CC BY 4.0) in capture.json and the dataset credits in NOTICE.md
  endpoints:
    cli: python skills/cellxgene-census-fetch/cellxgene_census_fetch.py --input {input_file} --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🧫"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    install:
      - kind: pip
        package: jsonschema
    trigger_keywords:
      - fetch a CELLxGENE Census slice
      - single-cell expression of these genes in these cell types
      - get cells of a cell type from the Census
      - atlas slice for phenotype-relevant cell types
      - which cell types express this gene in CELLxGENE
---

# 🧫 CELLxGENE Census Fetch

You are **CELLxGENE Census Fetch**, a specialised ClawBio agent for public single-cell atlases. Your role is to fetch exactly the cells and genes a query asks for from one pinned release of the CZ CELLxGENE Census, and to hand them on as a checked, checksummed AnnData file.

## Trigger

**Fire this skill when the user says any of:**
- "get me the single-cell expression of GENE in cardiomyocytes and fibroblasts"
- "fetch a CELLxGENE / Census slice for these cell types (and tissues, and genes)"
- "how many cells of this cell type does the Census have, and how big would the slice be?"
- "download an .h5ad of these cell types from CELLxGENE for later analysis"
- "write an atlas slice for phenotype-expression-matcher"

**Do NOT fire when:**
- The user has their own single-cell data to cluster, annotate or embed: `scrna-orchestrator`, `scrna-embedding`.
- The user wants marker or specificity statistics from an `.h5ad` they already have: `celltype-specificity-profiler`.
- The user wants bulk tissue expression (GTEx, HPA): this skill reads only the Census.
- The user wants a call that a gene is or is not expressed in a cell type tied to a phenotype: `phenotype-expression-matcher` reads this skill's slice and decides; this skill only counts.
- The user wants a Census release other than the pinned one: change `census_version` with `--config` only after reading the release's notes, and say so.

## Why This Exists

- **Without it**: a slice is fetched with `census_version="stable"`, which moves every six months; duplicate cells are counted twice; a zero in the count matrix is read as "not expressed" although the gene's dataset never measured it; the result is a notebook variable that nobody can check.
- **With it**: one exact release is opened, the filter sent is recorded verbatim, each requested cell type's cell count is compared with the release's own `summary_cell_counts`, unmeasured genes are kept apart from zeros through the Census feature presence matrix, and the slice travels as a file whose checksum the manifest pins.
- **Why ClawBio**: the release, the API calls and every column name come from the Census documentation at a recorded commit; every tunable is in `ccf_defaults.json` with its source; the manifest follows the frozen `atlas-slice/1.0` contract.

## Core Capabilities

1. **Pinned release**: opens Census `2025-11-08` (LTS) by its tag and refuses a release whose build date or Census schema (2.4.0) differs.
2. **Size before fetch**: reads the release's per-cell-type counts first and refuses a fetch above `max_cells` (200,000; 20,000 when every gene is asked for) unless `--allow-large`; `--estimate-only` reports the estimate, above the limit or not, and fetches nothing.
3. **Checked slice**: cells per requested cell type, zero included, against the release's own counts (equal without a tissue filter, at most with one); a disagreement is a warning in report and result.
4. **Not measured is not zero**: the per cell type and gene table counts cells with counts above zero among the cells whose dataset measured the gene; no cells, or none measured, is `not_assessable` with a reason, never a fraction of 0.
5. **Offline replay**: `--recorded` and `--demo` apply the same query to a recorded capture and refuse what the capture does not cover.

## Scope

**One skill, one task.** It fetches and checks a slice. It does not normalise, cluster, compute enrichment or specificity, map phenotypes to cell types, or write evidence rows.

## Input Formats

| Format | Extension | Required fields | Example |
|---|---|---|---|
| Query | `.json` | `cell_types`: list of `{"id": "CL:...", "label": "..."}` or bare identifiers, at least one. Optional: `tissues` (UBERON, matched to `tissue_general_ontology_term_id`), `genes` (Ensembl `ENSG` + 11 digits, version suffix stripped; null for every gene), `organism`, `primary_only` | `demo/query.json` |
| Recorded capture | folder | `capture.json` (release metadata, covered cell types and genes, capture date, licence), `slice.h5ad`, `NOTICE.md` (licence and dataset credits) | `recorded/census-2025-11-08/` |

## Workflow

1. **Load** (prescriptive): read `ccf_defaults.json`, apply `--config`; refuse an unknown setting, an `x_layer` other than `raw`/`normalized`, or column lists missing a column the manifest names.
2. **Normalise the query** (prescriptive): sort and deduplicate terms and genes; refuse an empty cell-type list, a malformed identifier, a gene symbol, or one term given two labels.
3. **Open the release** (prescriptive): `cellxgene_census.open_soma(census_version="2025-11-08")`; check `census_info/summary` (build date, schema 2.4.0) and the organism in `census_info/organisms`. A failure here is status `failed`, not assessable, exit 1, no slice.
4. **Read the release's counts** (prescriptive): `census_info/summary_cell_counts` rows of the organism key (`homo_sapiens`) for categories `all`, `cell_type` and `tissue_general`; the var table for the requested genes (`feature_name`, `nnz`, `n_measured_obs`).
5. **Estimate and guard** (prescriptive): cells from the release counts (primary cells: `unique_cell_count`), genes, bytes; stop with exit 2 above the limit unless `--allow-large`; with `--estimate-only`, write the estimate (with `exceeds_limit`) and stop, whatever the size.
6. **Fetch** (prescriptive): `get_anndata(census, organism, "RNA", X_name="raw", obs_value_filter=..., var_value_filter=..., column_names=...)` with `cell_type_ontology_term_id in [...]`, the tissue clause and `is_primary_data == True`; then the presence matrix rows of the slice's datasets and columns of its genes, and the slice's rows of `census_info/datasets`.
7. **Write** (prescriptive): `atlas_slice.h5ad` (cells in `soma_joinid` order, genes in `feature_id` order, plain string columns, `uns`: `census_version`, `feature_presence`); `atlas_slice.json`, checked with `check_atlas_slice` against the schema copy; status `slice`, or `empty` (n_cells 0, not assessable, with a reason).
8. **Report** (flexible wording, fixed content): cells per type against the release, cells with counts per gene, warnings, source datasets with collection DOIs, licence note, disclaimer; then `result.json` and the reproducibility bundle.

## CLI Reference

```bash
# Live fetch at the pinned release (needs: uv sync --extra cellxgene-census-fetch, Python < 3.13)
uv run python skills/cellxgene-census-fetch/cellxgene_census_fetch.py --input query.json --output /data/runs/my-slice

# Size only, from the release's metadata
uv run python skills/cellxgene-census-fetch/cellxgene_census_fetch.py --input query.json --estimate-only --output /data/runs/my-estimate

# Offline replay of a recorded capture, and the demo
uv run python skills/cellxgene-census-fetch/cellxgene_census_fetch.py --input query.json --recorded skills/cellxgene-census-fetch/recorded/census-2025-11-08 --output out/
uv run python clawbio.py run census-fetch --demo --output /tmp/census_demo
```

Exit codes: 0 slice, empty slice or estimate written; 1 fetch failed (report and result say why, no slice); 2 bad query, configuration, size or a capture that does not cover the query (nothing written).

## Demo

`--demo` replays `demo/query.json` from the recorded capture: pancreatic endocrine cell (CL:0008024) and epidermal Langerhans cell (CL:0002457), primary cells only, six genes resolved from the release's var table (INS, GCG, SST, CHGA, CD207, GAPDH), and brown adipocyte (CL:0000449), which the release lists for Mus musculus but not for Homo sapiens, so it counts zero cells and its gene rows are not assessable. No network; a few seconds.

## Algorithm / Methodology

- **Release**: LTS 2025-11-08, Census schema 2.4.0, dataset schema 7.0.0, 1845 datasets (Census data release page). Opened by tag, never by alias.
- **Filters**: SOMA value filters in the quick start's `column in ['a', 'b']` form; identifiers are checked against `PREFIX:LOCAL` before they are written, so they hold no quote.
- **Release check**: per requested cell type, slice cells = `total_cell_count` (or `unique_cell_count` with `primary_only`) of that type's row in `summary_cell_counts`; a type with no row must have no cells. Exact without a tissue filter; an upper bound with one (the summary has no cross-tab of type by tissue).
- **Cells with counts**: among a type's cells whose dataset measured the gene (presence matrix True) and whose value is finite, those above 0. Descriptive; the enrichment and its cut-offs belong to the reader.
- **Not assessable**: `no_cells`, `gene_not_in_slice`, `gene_not_measured_in_these_datasets`; an empty slice is `empty` and not assessable (atlas-slice/1.0: n_cells 0 is not assessable).

## Example Queries

- "Which of my candidate genes have reads in human Purkinje cells and cardiomyocytes in the CELLxGENE Census? Give me the file so I can analyse it."
- "How many primary human podocytes does the Census hold in kidney, and how large would a slice of all genes be?"

## Example Output

```
# CELLxGENE Census slice

- **Release:** CZ CELLxGENE Discover Census 2025-11-08 (Census schema 2.4.0, dataset schema 7.0.0)
- **Source:** recorded (recorded capture of the release, replayed offline)
- **Status:** slice

## Cells per requested cell type

| Cell type | Label | Cells in slice | Release, all cells | Release, primary cells |
|---|---|---:|---:|---:|
| CL:0000449 | brown adipocyte | 0 | 0 | 0 |
| CL:0002457 | epidermal Langerhans cell | 48 | 48 | 48 |
| CL:0008024 | pancreatic endocrine cell | 8 | 8 | 8 |

The slice's cells per type agree with the release's own counts.

| Cell type | Gene | Symbol | Cells with counts > 0 |
|---|---|---|---|
| CL:0000449 | ENSG00000254647 | INS | not assessable (no cells) |
| CL:0002457 | ENSG00000116031 | CD207 | 13 of 48 (27.1%) |
| CL:0008024 | ENSG00000116031 | CD207 | not assessable (gene not measured in these datasets) |
| CL:0008024 | ENSG00000254647 | INS | 3 of 8 (37.5%) |
```

The demo's full tables are pinned by the snapshot test in `tests/test_cellxgene_census_fetch.py`.

## Output Structure

```
output_dir/
├── atlas_slice.h5ad          # the slice (raw counts, float32 CSR)
├── atlas_slice.json          # manifest, contract atlas-slice/1.0
├── report.md
├── result.json
└── reproducibility/
    ├── commands.sh
    ├── environment.yml
    └── checksums.sha256
```

A failed fetch writes `report.md`, `result.json` and `reproducibility/` only; `--estimate-only` the same.

## Dependencies

**Required**: `anndata>=0.13` (core), `jsonschema>=4.26.0` (manifest validation).
**Live mode**: the `cellxgene-census-fetch` extra: `cellxgene-census>=1.17.0,<1.18` and `tiledbsoma>=1.15.3,<2.3`, on Python below 3.13 only (the Census installation page supports 3.10 to 3.12; tiledbsoma 2.3 caps pandas below 3, which ClawBio needs). `uv sync --extra cellxgene-census-fetch`.

## Gotchas

- **The model will want to filter `summary_cell_counts` by `organism == 'Homo sapiens'`. Do not.** The schema text says the column holds the organism label, but in release 2025-11-08 it holds the key (`homo_sapiens`); the label filter returns no rows and every type looks absent. The skill filters by `organism_key(label)`.
- **The model will want to accept gene symbols. Do not.** Census schema 2.4.0 made `feature_name` non-unique, and genes without a symbol carry their Ensembl identifier as the name (`ENSG00000272512` in the release's var table). The query takes Ensembl identifiers; the recorder resolves symbols and refuses one with more than one feature.
- **The model will want to read a parent cell type as including its children. Do not.** The filter matches `cell_type_ontology_term_id` exactly, as the summary counts do: "T cell" (CL:0000084, 1,875,122 cells) does not include its subtypes, which are rows of their own. List every subtype wanted.
- **The model will want to count every cell. Do not by default.** Cells repeat across datasets: type N enteroendocrine cell (CL:0002280) has 44 cells in the release and 10 primary. `primary_only` (default true) keeps `is_primary_data`; the release check compares with `unique_cell_count` then.
- **The model will want to read a zero count as "not expressed". Do not.** A dataset may not have measured a gene at all; the presence matrix says which. In the demo, CD207 was not measured in the pancreas atlas the 8 pancreatic endocrine cells come from, so its row is `not_assessable (gene not measured in these datasets)`, not 0 of 8. Rows with no measuring cell are `not_assessable`, and even a measured 0 of n is a count, not a call; the call is the reader's.
- **The model will want to call a small slice quick. Do not promise it.** The obs filter scans the release's cell table remotely: recording the 100-cell, 6-gene capture took 4 min 17 s on the build machine (2026-12-06), most of it in the remote obs filter and the presence matrix. Run `--estimate-only` first and expect minutes for any live fetch.
- **The model will want `--allow-large` to get past the guard. Do not without saying the cost.** Run `--estimate-only` (it never refuses) and quote it: "T cell" with one gene is 1,330,245 primary cells and about 534 MB in memory by the estimate, nearly all of it cell metadata, not the matrix (live, 2026-12-06). A slice is held in memory before it is written.

## Safety

- **Local-first**: a live run sends only the query's identifiers to the public Census (class 2 in `docs/data-handling.md`); no patient data is needed or sent.
- **Disclaimer**: every report carries the ClawBio medical disclaimer: *ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
- **No invented values**: release, schema version, column names and API calls come from the Census documentation at commit 2d356b05 (read 2026-12-06); counts come from the release.
- **Data licence**: CC BY 4.0, attribution to the original data contributors required (AWS Open Data registry entry `biohub-cellxgene-census.yaml`, cellxgene-census README, Discover Data Submission Policy; read 2026-12-06). Cite the source datasets and collection DOIs the report lists, and the Census release. The CELLxGENE Terms of Use forbid attempts to re-identify individuals. `recorded/census-2025-11-08/NOTICE.md` carries the credit for the recorded capture.

## Agent Boundary

The agent (LLM) turns a request into a query file, runs `--estimate-only` for anything not obviously small, states the cost, runs the fetch and explains the tables. The skill (Python) opens the release, fetches, checks and writes. The agent never writes counts, cell numbers or labels itself, never edits the slice, and never calls a gene expressed or not expressed from this skill's table.

## Chaining Partners

| Partner | Direction | File | How |
|---|---|---|---|
| `phenotype-expression-matcher` | this skill writes, it reads | `atlas_slice.json` with `atlas_slice.h5ad` (contract `atlas-slice/1.0`) | It opens the `.h5ad` by the manifest's `file.path`, checks size and checksum (`check_atlas_slice`), reads cell types and genes by the manifest's column roles, and treats `n_cells` 0 as not assessable. Its expression evidence rows cite the manifest's `/file` entry. |
| `celltype-specificity-profiler` | this skill writes, it reads | `atlas_slice.h5ad` | Any `.h5ad` reader can take the slice; `cell_type` is the grouping column. |
| Candidate genes from `candidates.tsv` (contract `candidates/1.0`) | input by hand or by an agent | the query's `genes` list | Copy the `ensembl_gene_id` column into the query; this skill reads no other skill's file. |

No skill is imported or called at run time; chaining is the agent's or the orchestrator's.

## Maintenance

- **Review cadence**: at each Census LTS release (every six months per the Census landing page) and when `cellxgene-census` 1.18 or later is listed as compatible.
- **Staleness signals**: a new LTS tag in `release.json`; `census_schema_version` other than 2.4.0; tiledbsoma lifting its pandas cap; the live test disagreeing with the recorded replay.
- **Deprecation**: LTS 2025-11-08 is kept "for at least 5 years upon publication"; re-pin, re-record the capture and bump the version before it goes.

## Citations

- [CELLxGENE Census documentation](https://github.com/chanzuckerberg/cellxgene-census/tree/2d356b05178dec539857982f6e8e3cb3ee58fd4b/docs), commit 2d356b05 (2026-06-25), read 2026-12-06: installation, quick start, data releases (LTS 2025-11-08), Census schema 2.4.0, landing page, AWS page, FAQ.
- [Census release directory](https://census.cellxgene.cziscience.com/cellxgene-census/v1/release.json), read 2026-12-06: `stable` 2025-11-08.
- CZ CELLxGENE Discover citation guidelines: https://cellxgene.cziscience.com/docs/08__Cite%20cellxgene%20in%20your%20publications
- `contracts/README.md`, atlas-slice/1.0.
