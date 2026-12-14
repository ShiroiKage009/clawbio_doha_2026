---
name: phenotype-expression-matcher
description: >-
  Scores each candidate gene of a rare-disease case for expression in the cell types, or failing
  that the tissues, tied to the proband's observed HPO phenotypes (published HPO-to-cell-type
  table, with an HPO-to-anatomy fallback on a tissue expression table), writes one evidence row
  per gene and inheritance mode with a value of 0 or more, and flags whether each gene is
  expressed in whole blood.
license: MIT
metadata:
  version: "0.2.0"
  author: ClawBio monogenic project
  domain: genomics
  tags:
    - rare-disease
    - expression
    - cell-type
    - hpo
    - single-cell
    - evidence
  inputs:
    - name: candidates
      type: file
      format:
        - tsv
      description: candidates.tsv (contract candidates/1.0), one row per candidate gene, mode and variant
      required: true
    - name: hpo_terms
      type: file
      format:
        - tsv
        - json
      description: >-
        hpo_terms.tsv (contract hpo-terms/1.0) or phenopacket.json (contract phenopacket/1.0): the
        proband's observed and excluded HPO terms. Only observed terms of the proband are scored.
      required: true
    - name: atlas_slices
      type: file
      format:
        - json
        - h5ad
      description: >-
        Zero or more atlas slices (contract atlas-slice/1.0): atlas_slice.json with its .h5ad, as
        cellxgene-census-fetch writes them. Without one, only the anatomy fallback answers.
      required: false
    - name: reference_bundle
      type: directory
      format:
        - json
        - csv
        - obo
        - gct
      description: >-
        Folder with pem_refs.json and six checksummed reference files (HPO-to-cell-type table,
        cell-type name map, HPO and anatomy ontologies, tissue expression table, tissue list),
        built by pem_prepare_refs.py from pinned public releases.
      required: true
  outputs:
    - name: evidence
      type: file
      format:
        - jsonl
      description: evidence.jsonl (contract evidence-row/1.0), one row per gene and mode on the expression line, every source checked and verified
    - name: blood_expression
      type: file
      format:
        - tsv
      description: blood_expression.tsv (contract blood-expression/1.0), expressed, not expressed or unknown in whole blood by the reference tissue table
    - name: report
      type: file
      format:
        - md
      description: Rows with both routes' outcome, phenotype links, cut-offs applied, reference files and limits
    - name: result
      type: file
      format:
        - json
      description: Machine-readable summary, one record per row with the measurements, and the reference files used
  dependencies:
    python: ">=3.12"
    packages:
      - jsonschema>=4.26.0
      - anndata>=0.13.4
  demo_data:
    - path: demo/candidates.tsv
      description: Synthetic candidates (genes FAKE1 to FAKE6 from the reserved example identifiers)
    - path: demo/hpo_terms.tsv
      description: Synthetic phenotype table of one case (four observed terms, one excluded, one of a relative)
    - path: demo/atlas/atlas_slice.json
      description: Synthetic atlas slice (105 cells, five invented cell types, five genes) in the layout cellxgene-census-fetch writes
    - path: demo/refs/pem_refs.json
      description: Synthetic reference bundle in the layouts of the real files; no row of any real source
  endpoints:
    cli: python skills/phenotype-expression-matcher/phenotype_expression_matcher.py --input {input_dir} --output {output_dir}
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
      - kind: pip
        package: anndata
    trigger_keywords:
      - is this gene expressed in the cell types of the patient's phenotype
      - phenotype to cell type expression match
      - HPO cell type expression evidence for a candidate gene
      - tissue expression matching the phenotype
      - is the gene expressed in blood
      - blood expression reference for RNA-seq candidates
---

# 🧫 Phenotype Expression Matcher

You are **Phenotype Expression Matcher**, a specialised ClawBio agent for expression evidence in monogenic disease. Your role is to say, by fixed rules, whether a candidate gene is expressed and enriched where the proband's phenotypes point, and whether a blood sample could show the gene at all.

## Trigger

**Fire this skill when the user says any of:**
- "is GENE expressed in the cell types that matter for this patient's phenotype?"
- "which of my candidate genes fit the patient's HPO terms by expression?"
- "write the expression evidence rows for candidates.tsv"
- "which candidates are expressed in blood, so that blood RNA-seq can test them?"
- "make blood_expression.tsv for rna-evidence-linker"

**Do NOT fire when:**
- The user wants the cells themselves, or a count of cells in an atlas: `cellxgene-census-fetch`.
- The user wants a specificity index for one gene in their own atlas: `celltype-specificity-profiler`.
- The user has the patient's RNA-seq and asks about outliers or splicing: `rna-expression-outliers`, `rna-evidence-linker`.
- The user wants HPO terms extracted from a report: `hpo-extractor`.
- The user wants a final ranking: this skill writes one evidence line; it ranks nothing.

## Why This Exists

- **Without it**: "the gene is expressed in the relevant tissue" is argued by hand from a browser plot, with a phenotype-to-tissue link nobody wrote down, a cut-off nobody can name, and a missing gene read as "not expressed".
- **With it**: the phenotype-to-cell-type link is a quoted row of a published table, the fallback link is a quoted logical definition of the HPO, the expression value is a quoted line of a public table or a checksummed slice, and "could not be evaluated" is its own state that never counts against a gene.
- **Why ClawBio**: every row follows the frozen `evidence-row/1.0` contract and passes `check_file_sources` before `verified` is set; every cut-off is in `pem_defaults.json` with its source or the label "project prior".

## Core Capabilities

1. **Cell-type route**: phenotype to cell types through the rows of the HPO-to-cell-type table of Schilder 2026 that are significant (FDR below 0.05) and have a positive coefficient; expression as the share of cells with a count, per cell type of the given slices.
2. **Anatomy fallback**: for phenotypes the first route cannot answer, phenotype to anatomy through the HPO's own logical definitions, anatomy to tissues through an anatomy ontology, expression as median TPM per tissue.
3. **One fold rule, in the focus of the case**: the gene's best unit among the units the most observed phenotypes are linked to, against the units no phenotype is linked to; "enriched" and "enhanced" as the Human Protein Atlas defines four-fold. A gene is not scored in every unit that some phenotype is linked to.
4. **Three states**: value above 0 (supporting), assessed with nothing (0), not assessable (0, with the reason). Never negative.
5. **Blood flag**: `blood_expression.tsv` from the whole-blood column of the same tissue table.

## Scope

**One skill, one task.** It matches expression to phenotypes for given candidates and writes evidence rows and the blood reference table. It does not fetch atlas data, extract phenotypes, call outliers, read the patient's RNA or rank genes.

## Input Formats

| Format | Extension | Required fields | Example |
|---|---|---|---|
| Candidates (`candidates/1.0`) | `.tsv` | `case_id`, `gene_id`, `gene_symbol`, `ensembl_gene_id`, `moi`, `genome_build` | `demo/candidates.tsv` |
| Phenotypes (`hpo-terms/1.0`) | `.tsv` | `case_id`, `subject`, `hpo_id`, `hpo_label`, `status` | `demo/hpo_terms.tsv` |
| Phenotypes (`phenopacket/1.0`) | `.json` | `id` (the case), `phenotypicFeatures[].type.id`, `.excluded` | `--phenopacket` |
| Atlas slice (`atlas-slice/1.0`) | `.json` + `.h5ad` | manifest with `file`, `obs_columns`, `var_columns`, `cell_counts`; `uns['feature_presence']` in the `.h5ad` where the writer has it | `demo/atlas/` |
| Reference bundle (`pem-refs/1`) | folder | `pem_refs.json` naming six files with `sha256`, `database`, `release`, `retrieved` | `demo/refs/` |

### Reference bundle

`pem_prepare_refs.py` builds the bundle from pinned public files (addresses, sizes and checksums are in `pem_defaults.json`, `reference_sources`; `VALIDATION.md` lists them with capture dates):

| Role | Source file | Release | What the skill reads |
|---|---|---|---|
| `phenotype_celltype` | `phenomix_results.tsv.gz` of neurogenomics/MSTExplorer (comma-separated despite its name) | v0.1.10 | `hpo_id`, `CellType`, `ctd`, `q`, `estimate`; cut down to the rows with `q` below `link_q_max` (0.05), of either sign, with `tested_phenotypes` listing every phenotype of the full file |
| `celltype_map` | `data/celltype_maps.rda` of the same repository, written out as four tab-separated columns | commit a2560eba | `ctd`, `author_celltype`, `cl_id`, `cl_name` |
| `hpo` | `hp-base.obo` (the plain `hp.obo` has no anatomy links) | v2025-05-06 | `is_a`, `alt_id`, `intersection_of: RO:0000052 / RO:0002314 UBERON:...` |
| `anatomy` | `uberon-basic.obo` | v2026-11-05 | `is_a`, `relationship: part_of` |
| `tissue_expression` | `GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct`, unpacked | GTEx v10 | `Name`, `Description`, one median TPM column per tissue |
| `tissue_map` | GTEx Portal API `dataset/tissueSiteDetail?datasetId=gtex_v10`, saved | GTEx v10 | `tissueSiteDetailId`, `ontologyId` |

None of these files is in the repository: the table's data licence is not stated (PLAN.md 13) and the GTEx licence page could not be read by a script. The demo bundle is synthetic.

## Workflow

1. **Load** (prescriptive): read `pem_defaults.json`, apply `--config`; refuse an unknown setting, a tier other than `supporting`, a value outside 0 to 1, a fold of 1 or less.
2. **Validate inputs** (prescriptive): candidates and phenotypes against the skill's own schema copies; each slice with `check_atlas_slice` (size and checksum of the `.h5ad`) and its cell and gene counts against the manifest; every reference file against the checksum in `pem_refs.json`. Any failure: exit 2, nothing written.
3. **Select phenotypes** (prescriptive): per case, the proband's `observed` terms. Excluded terms and relatives' terms are counted in the report and never scored.
4. **Link** (prescriptive): per observed term, the table's state (`linked`, `tested_no_link`, `not_in_table`) and its cell types (rows with `q` below `link_q_max` and `estimate` above `link_estimate_above`); the anatomy link (own anatomy term, else that of a parent up to `anatomy_max_climb` levels; a term covering more than `anatomy_max_tissue_share` of the tissues is passed over).
5. **Measure** (prescriptive): per slice, gene and cell type, cells with a count above zero among the cells whose dataset measured the gene; per gene, the tissue table's line.
6. **Decide** (prescriptive): the cell-type route per slice, in the focus of the phenotypes the table links, best slice kept; where it is assessable, those phenotypes are set aside; the anatomy route for the rest, in their focus; the row takes the higher value (cell type on a tie). See Algorithm.
7. **Check and write** (prescriptive): `check_file_sources` on every row, each reference quote re-read from its file, then `verified: true`; validate every row and `missing_evidence`; write `evidence.jsonl`, `blood_expression.tsv`, the two tables and `atlas_query.json`.
8. **Report** (flexible wording, fixed content): outcome counts, rows with both routes, phenotype links, cut-offs, reference files, limits, disclaimer; then `result.json` and the reproducibility bundle.

## CLI Reference

```bash
# One case: a folder with candidates.tsv, hpo_terms.tsv (or phenopacket.json) and, optionally, slices in subfolders
uv run python skills/phenotype-expression-matcher/phenotype_expression_matcher.py --input <case_dir> --refs <bundle_dir> --output <out_dir>

# Explicit files; --atlas may be repeated; without --atlas only the anatomy fallback answers
uv run python skills/phenotype-expression-matcher/phenotype_expression_matcher.py \
  --candidates candidates.tsv --hpo-terms hpo_terms.tsv --atlas slice_dir --refs <bundle_dir> --output <out_dir>

# Build the reference bundle once (downloads about 200 MB; needs: uv sync --extra phenotype-expression-matcher).
# Give it the --config a run will get, if any: the table is cut at that file's link_q_max
uv run --extra phenotype-expression-matcher python skills/phenotype-expression-matcher/pem_prepare_refs.py --output <bundle_dir> --cache <download_dir>

# Demo
uv run python clawbio.py run expression-match --demo --output /tmp/expression_demo
```

Other flags: `--phenopacket`, `--config <json>`, `--retrieved <YYYY-MM-DD>`. Exit codes: 0 rows written; 2 an input, a setting or a reference file was refused (nothing written).

## Demo

`--demo` runs one synthetic case (syndactyly, craniosynostosis, strabismus and brachycephaly observed; seizure excluded, and observed in the mother) with six invented genes, a synthetic slice of five invented cell types and a synthetic reference bundle. It shows every state: enriched and enhanced through a cell type, enriched and enhanced through the anatomy fallback, assessed with nothing (a gene high only in the cell type of the excluded phenotype, and in the tissue only one of three phenotypes points to), and not assessable (a gene in neither source). No network; about two seconds.

## Algorithm / Methodology

**Units and measures.** A unit is a cell type of a slice (measure: share of the gene's measured cells with a count above zero; a slice holds raw counts without the cells' totals, so counts are not scaled) or a tissue of the table (measure: median TPM). A cell type is a unit for a gene with at least `min_cells_per_celltype` (20) cells whose dataset measured the gene. A missing, non-finite or negative measure is "not measured", never 0.

**Linked units.** Cell types: those the table links to an observed term, by Cell Ontology identifier, whether a slice holds them or not. Tissues: those under the anatomy terms of the observed terms left for the fallback.

**What a link is (decided 2026-12-13, version 0.1.1).** A row of the table is a link when `q` < `link_q_max` (0.05) and `estimate` is a finite number above `link_estimate_above` (0). The estimate is the coefficient of the phenotype's gene scores in a generalised linear model of the cell type's expression specificity (Schilder 2026, Methods; MSTExplorer `R/run_phenomix.R` at commit a2560eba): below zero, the phenotype's genes are less specific to the cell type than other genes, the opposite of what this line counts. The paper states no filter on direction, and its 46,514 significant associations are counted on `q` alone: 936 of them, in 220 phenotypes, have a negative estimate, which leaves 45,578 links and 9,571 phenotypes with one (9,575 by `q` alone). The package's own target filter (`R/add_logfc.R` and `R/prioritise_targets.R` at commit a2560eba) keeps `q` <= 0.05 and then a log fold change of the shifted estimate of at least 1: 12,099 rows, none negative. This skill takes the sign and not that stricter cut, which was made to rank therapy targets (project prior). 0.1.0 read `q` alone, so a gene specific to myeloid cells counted for intellectual disability. The full account is in `pem_defaults.json`, `link_estimate_above`.

**The focus** (since 0.2.0; `pem_rules.classify_focus`). A gene is not scored in every linked unit. On each route, a linked unit counts the observed phenotypes linked to it. The focus is the unit with the highest count and every unit that ties with it; the count runs over all linked units, measured or not. The gene is scored in the measured units of the focus. The other linked units are set aside: not scored, and not compared with. With one phenotype the focus is every unit it is linked to, as in 0.1.1; new for such a case is only the share of `max_focus_share` in the table below.

**The fold rule** (both routes; `pem_rules.classify`). Let *b* be the gene's highest measure over the scored units and *U* the measured units no observed phenotype is linked to. On the anatomy route, the tissues of the phenotypes the cell-type route answered are linked to an observed phenotype too: they are left out of *U*, and they are not scored on this route either (`anatomy_set_aside` in the table).

| Outcome | Condition |
|---|---|
| not assessable | no unit of the focus measured; fewer than `min_background` (3) units in *U*; or the scored units are more than `max_focus_share` (0.3) of the scored units and *U* together |
| none | *b* below the floor (`min_detection_fraction` 0.1 of cells; `tissue_expressed_min_tpm` 1 TPM) |
| enriched | *b* ≥ `enrichment_fold` (4) × the highest of *U* |
| enhanced | otherwise, *b* ≥ 4 × the average of *U* |
| none | otherwise |

**Value.** `values` of `pem_defaults.json`: cell type enriched 1.0, enhanced 0.5; anatomy enriched 0.5, enhanced 0.25; everything else 0. Tier `supporting` whenever the value is above 0 (PLAN.md 7.2). The row's value is the higher of the two routes; `basis` names the route (`celltype_expression` or `anatomy_expression`).

**Why these numbers.**
- Four-fold and the two levels are the Human Protein Atlas definitions of "enriched" (four-fold over any other tissue or cell type; for a group, over any outside it) and "enhanced" (four-fold over the average of the others), and 1 TPM is its detection level. Applying them to a group defined by phenotypes, to GTEx TPM and to shares of cells is this project's transfer.
- PLAN.md 7.2 defines full support of this line as "expressed and enriched in phenotype-linked cell types": that is the cell-type route's `enriched`, value 1.0. `enhanced` counts half. The fallback answers a coarser question (bulk tissue; a link by ontology, not a tested association) and counts half again. These four values, the 20 cells, the 0.1 share and the 3 units are project priors, not calibrated.
- The line can only add: its cap against is "None", and the table it rests on replicated at about 39% between its two atlases, so it has the smallest weight (at most ln 2.08 × 1.0 on the logit scale, PLAN.md 7.1).

**Why a focus, and what else was tried** (0.2.0; the user's decision of 14 December 2026). In 0.1.1 a gene was scored in every unit linked to any phenotype. With 5 to 20 phenotypes that was a median of 18 of the 52 tissues, and a gene annotated to none of the phenotypes scored above 0 in 20.5% of rows through the tissues (8.6% with one phenotype). A gene specific to one unit can score only when that unit is scored, and the focus with its cap keeps the scored units at `max_focus_share` of the units compared or fewer, whatever the number of phenotypes (property test in `tests/test_pem_rules.py`). Compared on the development cases of level 2 (`validation/pem_design_dev.py`, 300 cases per route; share of the assessable rows above 0 for the disease gene / for genes annotated to none of the phenotypes):

| Way to score a case of 5 to 20 phenotypes | Tissues | Cell types |
|---|---|---|
| Every linked unit (0.1.1) | 29.2% / 17.5% | 23.7% / 14.5% |
| Each phenotype on its own, against every other unit | 30.6% / 18.9% | 24.0% / 15.3% |
| Every linked unit, with a background that grows with them (the cap alone) | 34.1% / 10.2% | 18.5% / 9.9% |
| Phenotypes linked to the fewest units first | 25.4% / 11.0% | 19.3% / 10.8% |
| A focus weighted by how few units a phenotype is linked to | 14.7% / 4.6% | 13.4% / 3.3% |
| The focus among the measured units only | 19.7% / 6.2% | 7.7% / 3.0% |
| **The focus over every linked unit, with the cap (taken)** | 19.7% / 6.2% | 9.1% / 2.9% |
| The same cases cut to one phenotype | 16.2% / 6.3% | 10.1% / 5.3% |

A correction for the number of phenotypes tried was not taken: the rule is a fixed fold, not a test with a null distribution to correct, and scoring a gene once per route removes the repeated tries themselves. The reasons for each row, and why the focus is counted over units a slice may not hold, are in `pem_defaults.json` (`max_focus_share`). These are development figures; the held-out ones are in Limits.

**Which route answers which phenotype.** The cell-type route answers every phenotype the table links, once it is assessable for the gene in a slice: a cell type of their focus is a unit for the gene there, within the share and with enough background. Its focus was counted over all of them, so none goes to the fallback for a second reading. The fallback then answers the phenotypes the table does not link (not in the table, or tested without a link). Where the cell-type route is not assessable for the gene (no slice, the focus not in a slice, the gene not measured), every observed phenotype goes to the fallback. One row per gene and mode; two routes never add up.

**Blood flag.** `expressed` when the gene's value in the `Whole_Blood` column is at least `blood_expressed_min_tpm` (1), `not_expressed` below it, `unknown` when the table has no line or no number for the gene.

**Source of each cut-off**: `pem_defaults.json`, one entry per number, with the quoted sentence and the date it was read.

## Example Queries

- "My patient has syndactyly and craniosynostosis. Which of these twelve candidate genes are actually expressed where that would matter?"
- "Before we order blood RNA-seq for this family: which of the shortlisted genes can be seen in blood at all?"

## Example Output

```
# Phenotype expression matcher report

**Rows written**: 6 on the expression line (`evidence.jsonl`, evidence-row/1.0); 6 lines in `blood_expression.tsv` (blood-expression/1.0)

| Gene | Mode | Outcome | Value | Cell-type route | Anatomy route | Blood |
|---|---|---|---|---|---|---|
| FAKE-CLONE.4 (ENSG99999999904) | AD | not assessable | 0 | not_assessable: the gene is not in the slice | not_assessable: the gene is not in the tissue table | unknown |
| FAKE1 (HGNC:99999901) | AD | celltype enriched | 1 | enriched (synthetic cell type A, 80.0% of cells) | none: not the fold over the unlinked tissues (Synthetic_Tissue_A, 3.1 TPM) | expressed |
| FAKE2 (HGNC:99999902) | AR | celltype enhanced | 0.5 | enhanced (synthetic cell type A, 80.0% of cells) | none: below the detection level in every scored tissue (Synthetic_Tissue_A, 0.6 TPM) | not expressed |
| FAKE3 (HGNC:99999903) | AD | anatomy enriched | 0.5 | none: not the fold over the unlinked cell types (synthetic cell type A, 48.0% of cells) | enriched (Synthetic_Tissue_A, 40.2 TPM) | expressed |
| FAKE5 (HGNC:99999905) | AD | assessed nothing | 0 | none: below the detection level in every scored cell type (synthetic cell type A, 4.0% of cells) | none: not the fold over the unlinked tissues (Synthetic_Tissue_A, 3.3 TPM) | expressed |
| FAKE6 (HGNC:99999906) | AD | anatomy enhanced | 0.25 | not_assessable: the slice has no unit for the gene among the cell types the most phenotypes are linked to (CL:9999999: no dataset of these cells measured the gene) | enhanced (Synthetic_Tissue_A, 12.4 TPM) | not expressed |
```

The demo's full output is pinned by the snapshot test in `tests/test_phenotype_expression_matcher.py`.

## Output Structure

```
<output_dir>/
├── report.md                      # outcome counts, rows, phenotype links, cut-offs, reference files, limits
├── result.json                    # summary, one record per row, reference files, defaults applied
├── evidence.jsonl                 # evidence-row/1.0: one row per case, gene and mode on line celltype_match
├── blood_expression.tsv           # blood-expression/1.0: one line per case and gene
├── atlas_query.json               # query for cellxgene-census-fetch: the focus cell types and a background (only when a cell type is linked)
├── tables/
│   ├── expression_matches.tsv     # per row: both routes' state, the focus and how many phenotypes point to it, best unit, measure, comparison values, units set aside, tau
│   └── phenotype_links.tsv        # per case and observed phenotype: table state, cell types, anatomy link, tissues
└── reproducibility/
    ├── commands.sh
    ├── environment.yml
    └── checksums.sha256
```

## Dependencies

- Python 3.12+, `jsonschema` (contract validation), `anndata` with `numpy` and `pandas` (reading slices; in ClawBio's core list).
- `rdata`, only for `pem_prepare_refs.py`, to read the cell-type name map from its R data file (`uv sync --extra phenotype-expression-matcher`).
- `reportlab` >= 5.1.0, < 6 (the same extra), only to render the release sample report; never for a run.
- No network at run time. `pem_prepare_refs.py` downloads public files once.

## Gotchas

- **You will want to read a gene that is missing from the slice or the table as "not expressed". Do not.** FAKE-CLONE.4 in the demo is in neither source: the row is `assessable: false`, value 0, and its blood status is `unknown`. Missing is never a zero, and a zero is never evidence against (the line has no cap against).
- **You will want to fetch whatever linked cell types are small enough to fetch. Do not.** A gene is scored only in the cell types the most phenotypes are linked to, and a slice without them leaves the route not assessable; the row then names the cell types it wanted. A slice also needs cell types no phenotype is linked to: at least three, and enough to keep the scored ones within `max_focus_share` (seen with a two-cell-type slice: every gene fell back to the tissues). Fetch from `atlas_query.json`, which names the scored cell types first and then that background.
- **You will want to score an excluded phenotype "because the table links it". Do not.** Swapping the demo's excluded seizure and observed syndactyly moves full support from FAKE1 to FAKE5. Only the proband's observed terms count; a relative's term never does.
- **You will expect a further phenotype to only ever add support. It can take a value away, and it can give one to another gene.** Run the demo with its excluded seizure observed: seizure is linked to cell type B, which now ties with A, two cell types are left to compare with, and FAKE1 goes from 1 to 0 (cell-type route not assessable). In the same run FAKE6 rises from 0.25 to 0.5: the tissue seizure is linked to held its highest value outside the focus (4 TPM) and is no longer compared with. A further phenotype can move the focus, and it always takes its own units out of the background.
- **You will want a gene that explains one striking phenotype of the case to score. It does not.** In the demo FAKE5 has 30 TPM in the tissue of strabismus and about 3 elsewhere; two of the three phenotypes left for the fallback point to another tissue, so the row is `assessed, nothing`. That is the price of the focus: a gene behind a minority of the phenotypes (a second diagnosis, an incidental finding) gets nothing from this line. Run the phenotype alone if that is the question.
- **You will want to read "not assessable" as rare. With phenotypes that agree on nothing it is the answer.** The demo without brachycephaly leaves craniosynostosis (two tissues) and strabismus (one) on the fallback, with no tissue in common: the three tied tissues are more than `max_focus_share` (0.3) of the seven compared, and every gene is not assessable on that route. Not assessable is never a point against a gene.
- **You will want to discount a value because the case has many phenotypes, or to read it as the gene matching all of them. Neither.** Since 0.2.0 a gene is scored once per route, in the focus, so more phenotypes are not more tries: on held-out annotation cases of 5 to 20 phenotypes a gene annotated to none of them scored above 0 in 5.3% of rows through the tissues and 2.0% through the cell types, below the 7.3% and 4.4% of the same cases cut to one phenotype. But the value speaks for the focus only: `celltype_support` and `celltype_n_phenotypes` (`anatomy_` likewise) in `tables/expression_matches.tsv` say how many of the phenotypes pointed there. See Limits.
- **You will want to treat a zero in a slice without a presence matrix as measured. Do not.** A slice written without `uns['feature_presence']` cannot tell "no count" from "the dataset never measured the gene"; such a cell type is left out for that gene, and a gene seen in one cell type only becomes not assessable rather than enriched.
- **You will want to take every significant row of the table for a link. Do not.** 936 of its 46,514 rows with `q` below 0.05 have a negative coefficient: the phenotype's genes avoid that cell type. The demo holds one (craniosynostosis with cell type B, `q` 0.004): FAKE5, high in B only, gets nothing from it, and with the sign turned it would get full support (`tests/test_phenotype_expression_matcher.py`).
- **You will want to read `phenomix_results.tsv.gz` as tab-separated because of its name. It is comma-separated**, and it has no Cell Ontology column: the identifiers come from a separate name map after one leading `Adult_`, `Fetus_` or `HESC_` is removed. The reader refuses any other column line.
- **You will want to quote the value from `tables/expression_matches.tsv` as checked evidence. It is not a contract file.** A row's sources pin the slice by checksum and quote the phenotype link; the share of cells is this skill's own computation (contracts/README.md, open question 4).
- **You will want to read `assessed, nothing` as a point against a candidate. Do not.** It is the usual answer for a true gene of a phenotype: on real data only 60 of 275 annotated gene-phenotype pairs scored above 0 through the cell types and 152 of 537 through the tissues, and in cases of 5 to 20 phenotypes 24 of 201 and 48 of 249 disease genes (`VALIDATION.md`). The rule asks for a fourfold excess over the unlinked cell types or tissues (their highest, or their mean), which a broadly expressed disease gene does not show.
- **The plain `hp.obo` has no anatomy links.** The fallback needs `hp-base.obo` (or `hp-full.obo`) of the same release; with `hp.obo` every phenotype comes out `none` and every gene not assessable through the fallback.

## Limits


Measured by the level-2 run of 0.2.0 (`VALIDATION.md`; held-out run `pem-level2-020-heldout` of 2026-12-14, its criteria for part E registered at commit `6201714b` before it) or known from the sources. The result is **PASS**, all eight parts.

- **Many phenotypes: chance stays at the one-phenotype level, and most rows are 0.** Held-out annotation cases of 5 to 20 phenotypes, with five genes annotated to none of them as the comparison (part E). Above 0 through the tissues: 5.3% of the unrelated genes' assessable rows (7.3% with the same cases cut to one phenotype) and 19.3% of the disease genes' (16.8%). Through the cell types of the whole slice: 2.0% (4.4%) and 11.9% (12.4%); on the part of the slice the case's own query names: 1.3% (2.3%) and 8.2% (9.1%). The disease gene scored above one shuffled gene in 45 cases against 17, in 23 against 7 and in 15 against 5. Four in five disease genes get 0 through the tissues and nine in ten through the cell types.
- **A gene is scored only where the most phenotypes point.** A gene behind a minority of the phenotypes (a second diagnosis, a phenotype unrelated to the causal gene) gets nothing, by design. How often that costs the true gene of a real case was not measured: every case of part E is drawn from one disease.
- **Not assessable is frequent with many phenotypes.** Through the tissues 51 of 300 disease-gene rows (39 because the scored tissues were more than 0.3 of those compared). Through the cell types 99 of 300, because the validation slice of 24 cell types does not hold the focus (most often epithelial cells and neurons); the fallback then answers. What the cell-type route is worth for those cases was not measured.
- **A slice fetched from the skill's own `atlas_query.json` was never measured.** The query names the focus and a background: for the 300 held-out cases 7 to 50 cell types (median 7) and 0.3 to 21.2 million primary cells of the atlas release (median 3.0 million); `cellxgene-census-fetch` refuses more than 200,000 without `--allow-large`. Part E3 scores what one slice of 24 cell types holds of each case's query: a reduced route, which leaves out 96 of 300 cases. The validation slices (970,741 cells, 300 genes) took 22 and 28 minutes to fetch with `--allow-large`.
- **The fallback's second answer shows no signal.** In a row whose gene the cell-type route assessed, the fallback reads only the phenotypes the table lacks. It scored 2 of 195 disease-gene rows and 15 of 976 unrelated rows (held-out, E3; counted after the run, not judged). Such a row has `basis` `anatomy_expression` and a `celltype_state` beginning with `none`.
- **Small counts behind the values.** By value, the measured odds ratio was above the claim (2.08 to the power of the value) wherever more than a handful of rows exist: 3.12 at 0.25 and 5.00 at 0.5 through the tissues, 5.01 at 0.5 through the cell types. Value 1 rests on 5 disease-gene rows per arm. The values are project priors; nothing here calibrates them.
- **Development and held-out are two halves of the genes, on one day.** The design was chosen on the development half (seed 20261214) and judged once on the other (seed 20261215), which shares no gene with it. The phenotype links, the tissues and the cell types are the same in both: the held-out run guards against tuning on genes and is not an independent replication.
- **Not independent of a phenotype-based score for a known disease gene.** The table's links were fitted on HPO's gene annotations weighted by GenCC evidence (Schilder 2026, Methods). Exomiser's human phenotype score also uses HPO gene annotations (final review of 0.1.0; PLAN.md 7.3 lists "Known human gene-phenotype match" as already in the base). A gene already annotated to the observed phenotypes helped to define the cell types it is then found in, so the two lines count partly the same fact. See Chaining Partners.
- **Annotation pairs, not patients.** Every part scores HPO gene annotations against genes drawn at random; none measures how often the causal gene of a real case scores, nor how it stands among the other candidates of that case.
- **63% of the pairs of part B1 were not compared**: in 930 of 1,467 one of the two rows was not assessable (571 true rows, 579 shuffled rows). The criterion rests on the other 537.
- **Part D checked only genes whose symbol names exactly one line of the tissue table.** A candidate found by a symbol with several lines is `unknown` in `blood_expression.tsv`; that path has one test on the synthetic demo and no check against the provider.
- **Developmental stage is lost.** The stage prefix of the table's cell-type names (`Adult_`, `Fetus_`, `HESC_`) is removed before mapping, as in the source's own map: a link found in fetal cells is matched against cells of whatever stage the slice holds.
- **The tau known-answer test takes its formula from another skill of this repository** (`celltype-specificity-profiler`'s documentation), not from an outside source. Tau is descriptive here and enters no value.
- **The validation slices carry a warning of their fetcher**: for two cell types of the part B2 slice and five of the part E slices, the slice holds fewer cells than the release's summary table counts, and the fetcher says not to use it before the cause is found. Each slice equals the release's own cell table (`VALIDATION.md`, "The slices"); why the release's two tables differ was not found.

## Safety

- **Local-first**: candidates, phenotypes and slices are read from local files; nothing is uploaded. Only `pem_prepare_refs.py` uses the network, to download public reference files.
- **Disclaimer**: every report ends with the ClawBio medical disclaimer: *"ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."*
- **No invented associations**: a phenotype is linked to a cell type or a tissue only by a quoted line of a reference file whose checksum the bundle pins; a cut-off comes from `pem_defaults.json`.
- **Not assessable is never negative**: no value is below 0, and a row that could not be evaluated says why.

## Agent Boundary

The agent dispatches the script and explains its report. It does not add or remove phenotype links, change a value or a tier, read a missing gene as unexpressed, or restate a row's value without its route and its limits. If the script refuses an input, the agent reports the refusal and the command; it does not work the result out itself.

## Chaining Partners

| Partner | Direction | File exchanged |
|---|---|---|
| `exomiser-prioritizer`, or the user | reads from | `candidates.tsv` (`candidates/1.0`) |
| `hpo-extractor` | reads from | `hpo_terms.tsv` (`hpo-terms/1.0`) or `phenopacket.json` (`phenopacket/1.0`) |
| `cellxgene-census-fetch` | reads from | `atlas_slice.json` + `atlas_slice.h5ad` (`atlas-slice/1.0`); this skill writes `atlas_query.json` in the query layout that skill reads |
| `rna-evidence-linker` | writes for | `blood_expression.tsv` (`blood-expression/1.0`) |
| `monogenic-evidence-integrator` | writes for | `evidence.jsonl` (`evidence-row/1.0`), line `celltype_match` |

Every exchange is a file. The skill imports and calls no other skill, and runs with none of them installed.

**Note for the design of `monogenic-evidence-integrator`** (final review of 0.1.0, finding 3, and level 2 of 0.2.0; nothing in the integrator was changed). PLAN.md 7.3 folds "Known human gene-phenotype match" into the base (Exomiser's human phenotype score). This line is not listed there, and for a gene already annotated to the observed phenotypes it rests on the same HPO annotations (Limits). The integrator has to decide how `celltype_match` counts next to the base for such a gene: in full, discounted, or only for genes the base knows no human phenotype for. This skill cannot tell: it never sees the base. For a case of many phenotypes, `VALIDATION.md` ("Note for the integrator's design") says what the held-out run measured: under 0.2.0 a value needs no correction for the number of phenotypes between 5 and 20; the stated values were not overclaimed on annotation cases, which is no reason to raise the weight; a 0 and a not-assessable row are both no evidence; and a row that scores through the fallback although the cell-type route assessed the gene showed no signal.

## Integration with Bio Orchestrator

**Trigger conditions**: a request to relate candidate genes to a patient's phenotypes by expression, or for a blood-expression reference, with a `candidates.tsv` and HPO terms at hand.

**Chaining partners**: see the table above.

## Maintenance

- **Review cadence**: at each new release of the HPO-to-cell-type table, of GTEx, or of the HPO; re-run `validation/pem_level2.py` on a rebuilt bundle. Part E has two pools of genes, and both are used: before a next run that is to count as held-out, change `MULTI_POOL_SALT` or the seeds in the script's header, date the change, and commit it before a case is scored. A change of the scoring rule (for example what the fallback answers when the cell-type route assessed the gene) needs such a run.
- **Staleness signals**: `pem_prepare_refs.py` reports a checksum that differs from its pin; the table's column line changes (the reader refuses it); the counts in `VALIDATION.md` (46,514 significant rows, 936 of them with a negative estimate, 9,575 of 11,028 phenotypes) no longer reproduce; MSTExplorer publishes a release whose own filter reads the table differently.
- **Sample report at each release** (PLAN.md 11.3, gate 2 item 10): `docs/sample-report/` holds the demo's text outputs (`demo_output/`, masked as the demo snapshot masks them) and `sample-report-v<version>.pdf` rendered from them. Before a release, regenerate both with `uv run --extra phenotype-expression-matcher python skills/phenotype-expression-matcher/docs/sample-report/make_sample_report.py --output skills/phenotype-expression-matcher/docs/sample-report`. `tests/test_make_sample_report.py` fails while the current version has no PDF, while `demo_output/` differs from a fresh demo, or (with reportlab 5.1.0) while the PDF is not the rendering of `demo_output/`.
- **Deprecation**: retire the cell-type route if stage 2 calibration (PLAN.md 9.4) shows no gain over the fallback, or replace the share-of-cells measure once slices carry per-cell totals.

## Citations

- Schilder BM et al. 2026, "Cell type-specific contextualisation of the human phenome: towards the systematic treatment of all rare diseases", Genome Medicine. https://doi.org/10.1186/s13073-026-01692-0 (PMID 42363298). Table: github.com/neurogenomics/MSTExplorer, release v0.1.10.
- Human Protein Atlas version 24, "The human tissue specific proteome": https://v24.proteinatlas.org/humanproteome/tissue/tissue+specific (definitions of enriched, group enriched, enhanced and of detection; read 2026-12-06).
- Human Phenotype Ontology, release v2025-05-06: github.com/obophenotype/human-phenotype-ontology. Uberon, release v2026-11-05: github.com/obophenotype/uberon.
- GTEx Analysis v10, gene median TPM, and GTEx Portal API v2: https://gtexportal.org/api/v2/.
- Tavtigian SV et al. 2018 for the odds scale the tier maps to (PLAN.md 7.1): https://doi.org/10.1038/gim.2017.210.
