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
  version: "0.1.1"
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
      description: Synthetic phenotype table of one case (three observed terms, one excluded, one of a relative)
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
3. **One fold rule**: the best linked unit against the units no phenotype is linked to; "enriched" and "enhanced" as the Human Protein Atlas defines four-fold.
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
6. **Decide** (prescriptive): the cell-type route per slice, best slice kept; the phenotypes it answered are set aside; the anatomy route for the rest; the row takes the higher value (cell type on a tie). See Algorithm.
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

`--demo` runs one synthetic case (syndactyly, craniosynostosis and strabismus observed; seizure excluded, and observed in the mother) with six invented genes, a synthetic slice of five invented cell types and a synthetic reference bundle. It shows every state: enriched and enhanced through a cell type, enriched and enhanced through the anatomy fallback, assessed with nothing (a gene high only in the cell type of the excluded phenotype), and not assessable (a gene in neither source). No network; about two seconds.

## Algorithm / Methodology

**Units and measures.** A unit is a cell type of a slice (measure: share of the gene's measured cells with a count above zero; a slice holds raw counts without the cells' totals, so counts are not scaled) or a tissue of the table (measure: median TPM). A cell type is a unit for a gene with at least `min_cells_per_celltype` (20) cells whose dataset measured the gene. A missing, non-finite or negative measure is "not measured", never 0.

**Linked units.** Cell types: those the table links to any observed term, matched to the slice by identical Cell Ontology identifier. Tissues: those under the anatomy terms of the observed terms left for the fallback.

**What a link is (decided 2026-12-13, version 0.1.1).** A row of the table is a link when `q` < `link_q_max` (0.05) and `estimate` is a finite number above `link_estimate_above` (0). The estimate is the coefficient of the phenotype's gene scores in a generalised linear model of the cell type's expression specificity (Schilder 2026, Methods; MSTExplorer `R/run_phenomix.R` at commit a2560eba): below zero, the phenotype's genes are less specific to the cell type than other genes, the opposite of what this line counts. The paper states no filter on direction, and its 46,514 significant associations are counted on `q` alone: 936 of them, in 220 phenotypes, have a negative estimate, which leaves 45,578 links and 9,571 phenotypes with one (9,575 by `q` alone). The package's own target filter (`R/add_logfc.R` and `R/prioritise_targets.R` at commit a2560eba) keeps `q` <= 0.05 and then a log fold change of the shifted estimate of at least 1: 12,099 rows, none negative. This skill takes the sign and not that stricter cut, which was made to rank therapy targets (project prior). 0.1.0 read `q` alone, so a gene specific to myeloid cells counted for intellectual disability. The full account is in `pem_defaults.json`, `link_estimate_above`.

**The fold rule** (both routes; `pem_rules.classify`). Let *b* be the gene's highest measure over the linked units and *U* the measured units no observed phenotype is linked to. On the anatomy route, the tissues of the phenotypes the cell-type route answered are linked to an observed phenotype too: they are left out of *U*, and they are not linked units of this route either (`anatomy_set_aside` in the table).

| Outcome | Condition |
|---|---|
| not assessable | no linked unit measured, or fewer than `min_background` (3) units in *U* |
| none | *b* below the floor (`min_detection_fraction` 0.1 of cells; `tissue_expressed_min_tpm` 1 TPM) |
| enriched | *b* ≥ `enrichment_fold` (4) × the highest of *U* |
| enhanced | otherwise, *b* ≥ 4 × the average of *U* |
| none | otherwise |

**Value.** `values` of `pem_defaults.json`: cell type enriched 1.0, enhanced 0.5; anatomy enriched 0.5, enhanced 0.25; everything else 0. Tier `supporting` whenever the value is above 0 (PLAN.md 7.2). The row's value is the higher of the two routes; `basis` names the route (`celltype_expression` or `anatomy_expression`).

**Why these numbers.**
- Four-fold and the two levels are the Human Protein Atlas definitions of "enriched" (four-fold over any other tissue or cell type; for a group, over any outside it) and "enhanced" (four-fold over the average of the others), and 1 TPM is its detection level. Applying them to a group defined by phenotypes, to GTEx TPM and to shares of cells is this project's transfer.
- PLAN.md 7.2 defines full support of this line as "expressed and enriched in phenotype-linked cell types": that is the cell-type route's `enriched`, value 1.0. `enhanced` counts half. The fallback answers a coarser question (bulk tissue; a link by ontology, not a tested association) and counts half again. These four values, the 20 cells, the 0.1 share and the 3 units are project priors, not calibrated.
- The line can only add: its cap against is "None", and the table it rests on replicated at about 39% between its two atlases, so it has the smallest weight (at most ln 2.08 × 1.0 on the logit scale, PLAN.md 7.1).

**Which route answers which phenotype.** A phenotype is answered on the cell-type route when one of its linked cell types is a unit for the gene in a slice where the rule is assessable. Every other observed phenotype goes to the fallback: not in the table, tested there without a significant link, its cell types absent from the slices, or the gene not measured. One row per gene and mode; two routes never add up.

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
| FAKE1 (HGNC:99999901) | AD | celltype enriched | 1 | enriched (synthetic cell type A, 80.0% of cells) | none: not the fold over the unlinked tissues (Synthetic_Tissue_C, 4.8 TPM) | expressed |
| FAKE2 (HGNC:99999902) | AR | celltype enhanced | 0.5 | enhanced (synthetic cell type A, 80.0% of cells) | none: below the detection level in every linked tissue (Synthetic_Tissue_B, 0.9 TPM) | not expressed |
| FAKE3 (HGNC:99999903) | AD | anatomy enriched | 0.5 | none: not the fold over the unlinked cell types (synthetic cell type A, 48.0% of cells) | enriched (Synthetic_Tissue_A, 40.2 TPM) | expressed |
| FAKE5 (HGNC:99999905) | AD | assessed nothing | 0 | none: below the detection level in every linked cell type (synthetic cell type A, 4.0% of cells) | none: not the fold over the unlinked tissues (Synthetic_Tissue_C, 3.4 TPM) | expressed |
| FAKE6 (HGNC:99999906) | AD | anatomy enhanced | 0.25 | not_assessable: no linked cell type of the slice is a unit for the gene (no dataset of these cells measured the gene) | enhanced (Synthetic_Tissue_A, 12.4 TPM) | not expressed |
```

The demo's full output is pinned by the snapshot test in `tests/test_phenotype_expression_matcher.py`.

## Output Structure

```
<output_dir>/
├── report.md                      # outcome counts, rows, phenotype links, cut-offs, reference files, limits
├── result.json                    # summary, one record per row, reference files, defaults applied
├── evidence.jsonl                 # evidence-row/1.0: one row per case, gene and mode on line celltype_match
├── blood_expression.tsv           # blood-expression/1.0: one line per case and gene
├── atlas_query.json               # query for cellxgene-census-fetch (only when a cell type is linked)
├── tables/
│   ├── expression_matches.tsv     # per row: both routes' state, best unit, measure, comparison values, tissues set aside, tau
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
- **You will want to hand the skill a slice of only the linked cell types. Do not.** With fewer than three measured cell types that no phenotype is linked to, nothing can be called specific and the route is not assessable (seen with a two-cell-type slice: every gene fell back to the tissues). Fetch from `atlas_query.json`, which adds unlinked cell types, or add your own.
- **You will want to score an excluded phenotype "because the table links it". Do not.** Swapping the demo's excluded seizure and observed syndactyly moves full support from FAKE1 to FAKE5. Only the proband's observed terms count; a relative's term never does.
- **You will expect more phenotypes or more slices to only ever raise a value. They can lower it.** A further linked unit shrinks the group the gene is compared with: `enriched` survives that, `enhanced` may not (pinned in `tests/test_pem_rules.py`). And a slice that answers a phenotype takes it away from the fallback, which may have given 0.5 where the slice gives 0. The slice measures the linked cell type itself, so it is the better answer.
- **You will want to read a value above 0 the same way in a case of two phenotypes and in a case of twenty. Do not.** The linked units are the union over every observed term. On real annotations with 5 to 20 terms per case, a median of 18 of the 52 tissues were linked, and a gene annotated to none of the terms scored above 0 in 20% of rows through the tissues and in 8 to 10% through the cell types (about 9% and 2.5% with one term); the disease gene's own share stayed where it was (29%, and 22 to 25%). See Limits.
- **You will want to treat a zero in a slice without a presence matrix as measured. Do not.** A slice written without `uns['feature_presence']` cannot tell "no count" from "the dataset never measured the gene"; such a cell type is left out for that gene, and a gene seen in one cell type only becomes not assessable rather than enriched.
- **You will want to take every significant row of the table for a link. Do not.** 936 of its 46,514 rows with `q` below 0.05 have a negative coefficient: the phenotype's genes avoid that cell type. The demo holds one (craniosynostosis with cell type B, `q` 0.004): FAKE5, high in B only, gets nothing from it, and with the sign turned it would get full support (`tests/test_phenotype_expression_matcher.py`).
- **You will want to read `phenomix_results.tsv.gz` as tab-separated because of its name. It is comma-separated**, and it has no Cell Ontology column: the identifiers come from a separate name map after one leading `Adult_`, `Fetus_` or `HESC_` is removed. The reader refuses any other column line.
- **You will want to quote the value from `tables/expression_matches.tsv` as checked evidence. It is not a contract file.** A row's sources pin the slice by checksum and quote the phenotype link; the share of cells is this skill's own computation (contracts/README.md, open question 4).
- **You will want to read `assessed, nothing` as a point against a candidate. Do not.** It is the usual answer for a true gene of a phenotype: on real data only 60 of 275 annotated gene-phenotype pairs scored above 0 through the cell types, and 153 of 546 through the tissues (`VALIDATION.md`). The rule asks for a fourfold excess over the unlinked cell types or tissues (their highest, or their mean), which a broadly expressed disease gene does not show.
- **The plain `hp.obo` has no anatomy links.** The fallback needs `hp-base.obo` (or `hp-full.obo`) of the same release; with `hp.obo` every phenotype comes out `none` and every gene not assessable through the fallback.

## Limits

Measured by the level-2 run of 0.1.1 (`VALIDATION.md`; run `pem-level2-eaa6092e`) or known from the sources. The level-2 result of 0.1.1 is **FAIL**: parts A to D passed, part E (cases of many phenotypes) did not meet its first criterion.

- **"Conservative" holds for one phenotype per case, and only there.** With one gene and one phenotype, an unrelated pairing scored above 0 in 2.5% of rows through the cell types and in about 9% through the tissues (parts B2 and B1). With 5 to 20 phenotypes (part E; five genes annotated to none of them as the comparison) it was 8% on the whole slice, 10% on the part of it the case's own query rule names, and 20% through the tissues, while the disease gene scored above 0 about as often as with one phenotype (through the tissues 29% against 27%; through the cell types 22 to 25% against 22%). The two designs differ (parts B shuffle the phenotype of a gene, part E the gene of a case), so the comparison is a description. The share of unrelated genes above 0 rises with the number of phenotypes (through the tissues: 18%, 19% and 28% for 5 to 9, 10 to 14 and 15 to 20 phenotypes).
- **Part E failed its criterion (i) and held (ii).** (i) asked that the disease gene score above the mean of its five shuffled genes in more cases than the reverse: 80 against 129 (tissues), 51 against 58 and 56 against 72 (cell types). (ii) asked that a value above 0 be at least as much likelier for the disease gene as the rows claim: ratios 1.41, 2.78 and 2.34 against claims of 1.27, 1.81 and 1.81. Criterion (i) was badly built (a single gene is compared with a mean of five, and most values are 0); read after the run, the disease gene scored above one shuffled gene in 70 cases against 50, 49 against 13 and 50 against 17. That reading is post hoc and changes no result.
- **Where the evidence is thinner than the rows claim.** Reported, not judged: at value 0.5 with both routes on the slice, the ratio was 1.22 against a claim of 1.44; through the tissues with 15 to 20 phenotypes, 1.14, below that arm's claim of 1.27. The values are project priors; nothing here calibrates them.
- **A slice fetched from the skill's own `atlas_query.json` was never measured.** For 300 cases of 5 to 20 phenotypes the query names 8 to 67 cell types and 3.9 to 31.8 million primary cells of the atlas release (median 20.6 million); `cellxgene-census-fetch` refuses more than 200,000 without `--allow-large`. Part E3 applies the query's rule (linked cell types, then the first `query_background_celltypes` others in identifier order) inside a slice of 19 cell types: a reduced route. For such cases the cell-type route is in practice out of reach of the default fetch.
- **Not independent of a phenotype-based score for a known disease gene.** The table's links were fitted on HPO's gene annotations weighted by GenCC evidence (Schilder 2026, Methods). Exomiser's human phenotype score also uses HPO gene annotations (final review of 0.1.0; PLAN.md 7.3 lists "Known human gene-phenotype match" as already in the base). A gene already annotated to the observed phenotypes helped to define the cell types it is then found in, so the two lines count partly the same fact. See Chaining Partners.
- **Annotation pairs, not patients.** Every part scores HPO gene annotations; none measures how often the causal gene of a real case scores.
- **63% of the pairs of part B1 were not compared**: in 921 of 1,467 one of the two rows was not assessable (565 true rows, 567 shuffled rows). The criterion rests on the other 546.
- **Part D checked only genes whose symbol names exactly one line of the tissue table.** A candidate found by a symbol with several lines is `unknown` in `blood_expression.tsv`; that path has one test on the synthetic demo and no check against the provider.
- **Developmental stage is lost.** The stage prefix of the table's cell-type names (`Adult_`, `Fetus_`, `HESC_`) is removed before mapping, as in the source's own map: a link found in fetal cells is matched against cells of whatever stage the slice holds.
- **The tau known-answer test takes its formula from another skill of this repository** (`celltype-specificity-profiler`'s documentation), not from an outside source. Tau is descriptive here and enters no value.
- **The validation slice carries a warning of its fetcher**: for two cell types (CL:0002488, CL:1000909) the slice holds fewer cells than the release's summary table counts, and the fetcher says not to use it before the cause is found. The slice equals the release's own cell table (`VALIDATION.md`, "The slice"); why the release's two tables differ was not found.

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

**Note for the design of `monogenic-evidence-integrator`** (final review of 0.1.0, finding 3; nothing in the integrator was changed). PLAN.md 7.3 folds "Known human gene-phenotype match" into the base (Exomiser's human phenotype score). This line is not listed there, and for a gene already annotated to the observed phenotypes it rests on the same HPO annotations (Limits). The integrator has to decide how `celltype_match` counts next to the base for such a gene: in full, discounted, or only for genes the base knows no human phenotype for. It also has to decide what a value is worth in a case of many phenotypes (Limits, part E). This skill cannot tell: it never sees the base.

## Integration with Bio Orchestrator

**Trigger conditions**: a request to relate candidate genes to a patient's phenotypes by expression, or for a blood-expression reference, with a `candidates.tsv` and HPO terms at hand.

**Chaining partners**: see the table above.

## Maintenance

- **Review cadence**: at each new release of the HPO-to-cell-type table, of GTEx, or of the HPO; re-run `validation/pem_level2.py` on a rebuilt bundle. Before a next run of part E, register a new first criterion in the script's header, dated, and score new cases (another seed): the one of 2026-12-13 compares one gene with a mean of five (`validation/pem_level2_posthoc.py`).
- **Staleness signals**: `pem_prepare_refs.py` reports a checksum that differs from its pin; the table's column line changes (the reader refuses it); the counts in `VALIDATION.md` (46,514 significant rows, 936 of them with a negative estimate, 9,575 of 11,028 phenotypes) no longer reproduce; MSTExplorer publishes a release whose own filter reads the table differently.
- **Sample report at each release** (PLAN.md 11.3, gate 2 item 10): `docs/sample-report/` holds the demo's text outputs (`demo_output/`, masked as the demo snapshot masks them) and `sample-report-v<version>.pdf` rendered from them. Before a release, regenerate both with `uv run --extra phenotype-expression-matcher python skills/phenotype-expression-matcher/docs/sample-report/make_sample_report.py --output skills/phenotype-expression-matcher/docs/sample-report`. `tests/test_make_sample_report.py` fails while the current version has no PDF, while `demo_output/` differs from a fresh demo, or (with reportlab 5.1.0) while the PDF is not the rendering of `demo_output/`.
- **Deprecation**: retire the cell-type route if stage 2 calibration (PLAN.md 9.4) shows no gain over the fallback, or replace the share-of-cells measure once slices carry per-cell totals.

## Citations

- Schilder BM et al. 2026, "Cell type-specific contextualisation of the human phenome: towards the systematic treatment of all rare diseases", Genome Medicine. https://doi.org/10.1186/s13073-026-01692-0 (PMID 42363298). Table: github.com/neurogenomics/MSTExplorer, release v0.1.10.
- Human Protein Atlas version 24, "The human tissue specific proteome": https://v24.proteinatlas.org/humanproteome/tissue/tissue+specific (definitions of enriched, group enriched, enhanced and of detection; read 2026-12-06).
- Human Phenotype Ontology, release v2025-05-06: github.com/obophenotype/human-phenotype-ontology. Uberon, release v2026-11-05: github.com/obophenotype/uberon.
- GTEx Analysis v10, gene median TPM, and GTEx Portal API v2: https://gtexportal.org/api/v2/.
- Tavtigian SV et al. 2018 for the odds scale the tier maps to (PLAN.md 7.1): https://doi.org/10.1038/gim.2017.210.
