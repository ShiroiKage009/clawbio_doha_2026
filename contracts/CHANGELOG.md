# Contract changelog

Each contract has its own version. The versioning rule is in `README.md`.

## Current versions

| Contract | Status |
|---|---|
| `case/1.0` | frozen |
| `phenopacket/1.0` | frozen |
| `hpo-terms/1.0` | frozen |
| `variant-calls/0.9` | provisional |
| `pedigree/1.0` | frozen |
| `qc/0.9` | provisional |
| `must-review/0.9` | provisional |
| `base-scores/1.0` | frozen |
| `candidates/1.0` | frozen |
| `gene-facts/1.0` | frozen |
| `atlas-slice/1.0` | frozen |
| `blood-expression/1.0` | frozen |
| `outliers/0.9` | provisional |
| `evidence-row/1.0` | frozen |
| `truth/1.0` | frozen |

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
