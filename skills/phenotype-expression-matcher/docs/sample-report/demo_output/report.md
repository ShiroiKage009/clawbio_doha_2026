# Phenotype expression matcher report

**Inputs**: `candidates.tsv` (candidates/1.0), `hpo_terms.tsv` (hpo-terms/1.0), atlas slice `atlas_slice.json` (b7367bcddab5, synthetic atlas in the layout of CZ CELLxGENE Census synthetic-release, 105 cells)  
**Reference bundle**: `refs` (synthetic)  
**Skill version**: 0.1.1  
**Rows written**: 6 on the expression line (`evidence.jsonl`, evidence-row/1.0); 6 lines in `blood_expression.tsv` (blood-expression/1.0)

| Outcome | Rows | Value | Meaning |
|---|---|---|---|
| cell type, enriched | 1 | 1 | Detected in a phenotype-linked cell type at 4-fold every cell type no phenotype is linked to |
| cell type, enhanced | 1 | 0.5 | The same against the average of those cell types |
| anatomy fallback, enriched | 1 | 0.5 | Expressed in a tissue linked by ontology, 4-fold every unlinked tissue |
| anatomy fallback, enhanced | 1 | 0.25 | The same against the average unlinked tissue |
| assessed, nothing | 1 | 0 | Measured, and not enriched where the phenotypes point |
| not assessable | 1 | 0 | Could not be evaluated; this is not evidence against the gene |

Every value above 0 has tier `supporting`; no value is negative. One gene and inheritance mode has one row: the better of the two routes, never both.

## Rows

| Gene | Mode | Outcome | Value | Cell-type route | Anatomy route | Blood |
|---|---|---|---|---|---|---|
| FAKE-CLONE.4 (ENSG99999999904) | AD | not assessable | 0 | not_assessable: the gene is not in the slice | not_assessable: the gene is not in the tissue table | unknown |
| FAKE1 (HGNC:99999901) | AD | celltype enriched | 1 | enriched (synthetic cell type A, 80.0% of cells) | none: not the fold over the unlinked tissues (Synthetic_Tissue_C, 4.8 TPM) | expressed |
| FAKE2 (HGNC:99999902) | AR | celltype enhanced | 0.5 | enhanced (synthetic cell type A, 80.0% of cells) | none: below the detection level in every linked tissue (Synthetic_Tissue_B, 0.9 TPM) | not expressed |
| FAKE3 (HGNC:99999903) | AD | anatomy enriched | 0.5 | none: not the fold over the unlinked cell types (synthetic cell type A, 48.0% of cells) | enriched (Synthetic_Tissue_A, 40.2 TPM) | expressed |
| FAKE5 (HGNC:99999905) | AD | assessed nothing | 0 | none: below the detection level in every linked cell type (synthetic cell type A, 4.0% of cells) | none: not the fold over the unlinked tissues (Synthetic_Tissue_C, 3.4 TPM) | expressed |
| FAKE6 (HGNC:99999906) | AD | anatomy enhanced | 0.25 | not_assessable: no linked cell type of the slice is a unit for the gene (no dataset of these cells measured the gene) | enhanced (Synthetic_Tissue_A, 12.4 TPM) | not expressed |

## Phenotypes and what they are linked to

| Case | Phenotype | In the cell-type table | Linked cell types (in a slice) | Anatomy link | Tissues |
|---|---|---|---|---|---|
| CASE001 | Strabismus (HP:0000486) | not in table | - | linked by a parent 1 level up (HP:0000478|UBERON:9999993) | Synthetic_Tissue_C |
| CASE001 | Syndactyly (HP:0001159) | linked | CL:9999999 * | too general | - |
| CASE001 | Craniosynostosis (HP:0001363) | tested no link | - | linked by its own anatomy term (HP:0001363|UBERON:9999999) | Synthetic_Tissue_A, Synthetic_Tissue_B |

A star marks a linked cell type that is a unit in a given slice. Excluded phenotypes and relatives' phenotypes are never scored: CASE001: 1 excluded, 1 of relatives left out.

## Blood expression

`blood_expression.tsv`: 3 genes expressed, 2 not expressed, 1 unknown, at 1 TPM in column `Whole_Blood` of `gene_median_tpm.gct`. This is a public reference, not the patient's RNA.

## Cut-offs applied

- A phenotype is linked to a cell type by a row of the table with `q` below 0.05 and `estimate` above 0 (Schilder 2026, FDR < 0.05; a coefficient that is not positive says the phenotype's genes are not more specific to the cell type, and is no link). 6 rows of the table have `q` below 0.05; 5 of them are links, 1 has a coefficient that is not positive.
- Enriched: the best linked unit is at least 4-fold the highest unlinked unit; enhanced: 4-fold their average (Human Protein Atlas definitions, applied to the phenotype-linked group; the transfer is a project prior).
- Cell-type route: share of cells with a count above zero, among cells whose dataset measured the gene; a cell type needs 20 such cells, the best linked one a share of at least 0.1, and at least 3 unlinked cell types must be measured (project priors).
- Anatomy route: median TPM per tissue; the best linked tissue needs at least 1 TPM (HPA detection level), and at least 3 unlinked tissues. A phenotype reaches tissues through its own anatomy term or that of a parent at most 4 levels up; an anatomy term covering more than 0.3 of the 7 tissues is passed over (project priors).
- Sources and the reasoning for every number: `pem_defaults.json` and SKILL.md of the skill.

## Reference files

| Role | File | Source | Release | Fetched | SHA-256 |
|---|---|---|---|---|---|
| phenotype celltype | `phenomix_results.csv` | synthetic HPO-to-cell-type table | synthetic-1 | 2026-12-06 | `6efcbcc26fb202e5` |
| celltype map | `celltype_maps.tsv` | synthetic cell-type name map | synthetic-1 | 2026-12-06 | `444ddbbec399ae9a` |
| hpo | `hp-base.obo` | synthetic HPO anatomy links | 2026-09-01 | 2026-12-06 | `9818c21eae981440` |
| anatomy | `uberon-basic.obo` | synthetic anatomy ontology | synthetic-1 | 2026-12-06 | `8e717300dd098cdd` |
| tissue expression | `gene_median_tpm.gct` | synthetic tissue expression table | synthetic-1 | 2026-12-06 | `cfda223378d586fe` |
| tissue map | `tissueSiteDetail.json` | synthetic tissue list | synthetic-1 | 2026-12-06 | `b6021acaef94216f` |

## Limits

- The cell-type table was built to find therapy targets, not to diagnose, and about 39% of its associations replicated between its two atlases (Schilder 2026): this line has the smallest weight of all.
- A source pins the slice and quotes the phenotype link and the tissue value; the share of cells with a count is in `tables/expression_matches.tsv`, which is not a contract file.
- For a gene already annotated to the observed phenotypes, this line is not independent of a phenotype-based score of the gene (for example Exomiser's human phenotype score): the table's links were fitted on HPO's gene annotations weighted by GenCC evidence (Schilder 2026, Methods), so such a gene helped to define the cell types it is then found in. An integrator has to decide how the two count together; this skill does not know the base.
- The linked tissues and cell types are the union over every observed phenotype, so the more phenotypes a case has, the more genes get a value above 0 with no tie to the disease. On cases of 5 to 20 phenotypes, a gene annotated to none of them got one in about 20% of rows on the anatomy route and in 8 to 10% on the cell-type route (with one phenotype: about 9% and 2.5%), and the criterion set for such cases was not met (VALIDATION.md of the skill, part E).
- Cell types are matched by identical Cell Ontology identifier: a slice of a narrower or broader cell type than the table's is not used.
- The table's cell-type names lose their stage prefix (Adult, Fetus, HESC) before they are mapped, as in the source's own map: a link found in fetal cells is matched against cells of whatever stage the slice holds.
- Shares of cells with a count ignore how much is expressed and differ between assays; tissue medians hide a cell type that is rare in the tissue.
- A not-assessable row and a row of value 0 say nothing against the gene.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
