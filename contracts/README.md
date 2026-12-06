# Interchange contracts

These are the files that pass between the skills of the monogenic variant prioritization project (`PLAN.md` sections 5 to 7). They are the only links between skills: a skill reads and writes these files and never another skill's code or output folder (`PLAN.md` 5.1).

Each contract is a JSON Schema (draft 2020-12) in `schemas/`, with an example in `examples/`. `index.json` lists them with their versions. `contract_io.py` is the reference reader, writer and validator. `CHANGELOG.md` records every version.

Everything in `examples/` is synthetic. Genes are `FAKE1` to `FAKE5`; their identifiers, and every PubMed, ClinVar, NCBI Gene, OMIM and Ensembl identifier, come from a reserved list in `index.json`. None of them resolved on 6 December 2026 (see "Sources"); a test keeps the examples inside that list, cell type, tissue and DOI identifiers included. The HPO terms are real, because a fake term would not show the format: they were checked in `hp-base.obo` of HPO release v2026-09-01.

## The files

Each contract has its own version. Eleven are frozen at 1.0. Four are provisional at 0.9. Each of the four has been compared with the output of its pipeline's test profile on this machine, and each still has parts that no output has shown:

- `outliers/0.9`: compared with nf-core/drop 1.0.0. It waits for a run at default cut-offs and for the gene-level read statistic computed on real data.
- `qc/0.9`, `variant-calls/0.9` and `must-review/0.9`: compared with nf-core/raredisease 4.0.0. They wait for a sex check, a contamination estimate, SMN1 copy number and the wrapper that writes the files.

A promotion to 1.0 is a reviewed step of its own, after the freeze. "Provisional parts" lists what is confirmed and what is unseen for each contract; "Versioning" says which skills may be released before a promotion.

| Contract | File | Schema | Example | Written by | Read by | Holds |
|---|---|---|---|---|---|---|
| `case/1.0` | `case.yaml` | `case.schema.json` | `case.yaml` | the user | 11 | One case for the orchestrator: identifiers, pedigree, reads per sample, report, output folder. Stage 2 only |
| `phenopacket/1.0` | `phenopacket.json` | `phenopacket.schema.json` | `phenopacket.json` | 1, 12 | 3, 4, 5, 7 | The proband's observed and excluded HPO terms, as a GA4GH Phenopacket 2.0 |
| `hpo-terms/1.0` | `hpo_terms.tsv` | `hpo-terms.schema.json` | `hpo_terms.tsv`, with `report.txt` | 1, 12 | 3, 4, 5, 7 | The same terms as a table, with the quote and its position in the report; family history on its own rows |
| `variant-calls/0.9` | `variant_calls.json` | `variant-calls.schema.json` | `variant_calls.json`, with two VCFs | 2, 12 | 3 | Manifest of a case's annotated VCFs and its pedigree. Provisional: the wrapper that writes it, and which INFO fields it declares |
| `pedigree/1.0` | `family.ped` | `pedigree.schema.json` | `family.ped` | 2, 12, the user | 3 | The pedigree, in the six-column PED layout |
| `qc/0.9` | `qc.json` | `qc.schema.json` | `qc.json` | 2, 12 | 3 | Outcome of each sample and family check. Provisional: no sex check and no contamination estimate has been seen |
| `must-review/0.9` | `must_review.tsv` | `must-review.schema.json` | `must_review.tsv` | 2, 12 | 10 | Calls Exomiser has no model for: repeat expansions, SMN1 copy number, large mitochondrial deletions; a number the pipeline writes for every sample; or that the caller reported nothing, or could not run. Facts, no score. Provisional. Not in `PLAN.md` 6.4; added in review |
| `base-scores/1.0` | `base_scores.tsv` | `base-scores.schema.json` | `base_scores.tsv` | 3 | 10 | Exomiser's score per gene and inheritance mode, sub-scores, diseases tied to the gene, ACMG criteria and ClinVar record per variant, data releases |
| `candidates/1.0` | `candidates.tsv` | `candidates.schema.json` | `candidates.tsv` | 3, or by hand | 4, 5, 7, 9, 10 | One row per candidate variant: gene, mode, variant key, names, splice prediction where known. No score, no rank, and a fixed row order |
| `gene-facts/1.0` | `gene_facts.json` | `gene-facts.schema.json` | `gene_facts.json` | 5 | 4 (optional) | Structured facts per gene, each with record, release and retrieval date |
| `atlas-slice/1.0` | `atlas_slice.json` | `atlas-slice.schema.json` | `atlas_slice.json`, with `atlas_slice.h5ad` | 6 | 7 | Manifest of one single-cell atlas slice (an `.h5ad` file) |
| `blood-expression/1.0` | `blood_expression.tsv` | `blood-expression.schema.json` | `blood_expression.tsv` | 7 | 9 | Whether each gene is expressed in whole blood, from a public reference: expressed, not expressed or unknown |
| `outliers/0.9` | `outliers.tsv` | `outliers.schema.json` | `outliers.tsv` | 8 | 9 | The RNA outlier tests of the case's samples, called or not, per gene, with the cut-offs applied and the read counts. Provisional |
| `evidence-row/1.0` | `evidence.jsonl` | `evidence-row.schema.json` | `evidence.jsonl`, with `synthetic_rna_tissue_consensus.tsv` | 4, 7, 9 | 10 | Evidence rows (`PLAN.md` 6.2) |
| `truth/1.0` | `truth.json` | `truth.schema.json` | `truth.json` | 12 | tests, benchmark | What was planted in a synthetic case, and the dates the tests cut the literature by |

The numbers are the skill numbers of `PLAN.md` section 5. File names are the names a skill writes by default; a skill takes each file as an argument and does not look for it in another skill's folder.

## How a skill uses the contracts

- It copies each schema it reads or writes into its own `schemas/` folder. A repository test (step 0.6) keeps the copies identical to this folder.
- Every schema stands alone: it refers to no other file, and repeats the shared definitions it uses word for word. `tests/test_contracts.py` keeps the repeats identical.
- It validates what it is given and what it writes. A skill that reads or writes a contract with rules of its own (the table under "Rules and fingerprints") must carry a copy of `contract_io.py` under a module name of its own, next to its `schemas/` folder: without the copy the skill has the schema and not the rules, and the drift test has nothing to compare. A skill whose contracts all have no rule beyond the schema may carry it. The module imports nothing from ClawBio or from a skill, and needs `jsonschema` (and `PyYAML` for `case.yaml` only). `jsonschema` is in this repository's `dev` group; a skill that validates at run time declares it as its own dependency. The rules "a schema cannot say" live in that module and are part of the contracts. "Rules and fingerprints" says which rule belongs to which contract, and what the drift test of step 0.6 compares.
- The integrator (skill 10) reads four files: `candidates.tsv`, which says which candidates the evidence skills were given; `base_scores.tsv`; `evidence.jsonl`; and `must_review.tsv` when there is one. The first three are required. Without `candidates.tsv` a gap cannot be told from a zero, and the splice score behind a row of evidence against cannot be read again; the file can be written by hand. The integrator does not hold the other files that evidence rows cite and does not check those file sources again. The skill that writes a row runs `check_file_sources` before it sets `verified` to true, and its own tests cover that; the integrator relies on the flag. The one check it repeats is `check_splice_prediction`, because it holds the file that check reads. What it does with the cut-offs a row records is under "Decisions for the integrator's first gate".
- Thresholds, tiers, caps and weights are not in any contract. They live in each skill's defaults file. A schema bounds a number only by its definition (a probability is between 0 and 1; a cut-off that excludes nothing is not a cut-off). The cut-offs in the example files are illustrations, not defaults of any skill.
- The contracts describe what passes between skills. A skill's own validation may also feed a tool its upstream example files directly: skill 3's level-2 runs (`PLAN.md` 9.2) give Exomiser its bundled Pfeiffer and family examples as they are (hg19, contigs without `chr`, Phenopacket version 1). Those files are Exomiser's inputs, not this project's, and do not have to pass `phenopacket/1.0` or `variant-calls/0.9`. What skill 3 writes from such a run does pass `base-scores/1.0` and `candidates/1.0`, which accept `GRCh37` for that reason.

## Conventions shared by every contract

**Genes.** `gene_id` is the join key between files; `gene_symbol` is for people. `gene_id` is the HGNC identifier with its prefix and no leading zero (`HGNC:3689`). For a gene HGNC does not list, it is the Ensembl gene identifier (`ENSG00000073169`). Exomiser gave no HGNC identifier for 5 of 249 genes of the smoke run (SELO, LST3 and three clone names); each had an Ensembl identifier, so each keeps a key and can receive evidence. A file never spells one gene two ways: the evidence skills copy `gene_id` from `candidates.tsv`. `ensembl_gene_id` is carried where a file has it, without a version suffix. `outliers.tsv` is the one file whose `gene_id` may be an Ensembl identifier for a gene HGNC lists, because DROP does not write HGNC identifiers; see "Which gene" under "RNA evidence and the tested set".

**Identifiers have one spelling.** HGNC, PubMed, NCBI Gene and ClinVar identifiers have no leading zero; `HGNC:5`, `HGNC:05` and `HGNC:0005` would be three keys for one gene.

**Genome build.** GRCh38. `base_scores.tsv`, `candidates.tsv`, `outliers.tsv` and evidence rows also accept `GRCh37`, only for runs on the hg19 examples bundled with Exomiser and the hg19 `test` profile of nf-core/drop (`PLAN.md` 13). One file holds one build (`validate_rows` refuses a mixture), and `join_evidence_to_base` refuses evidence and base scores of different builds. An evidence row without `genome_build` is GRCh38.

**Contigs.** VCF files keep the names of the reference they were called on: `chr1` to `chr22`, `chrX`, `chrY`, `chrM`. Both GRCh38 FASTA files this project uses name them so (read from their `.fai` files). Variant keys, and the `contig` column of the tables, drop the prefix and write the mitochondrion as `MT`: `1` to `22`, `X`, `Y`, `MT`. This is how Exomiser 15.1.0 writes its `CONTIG` column: `10` and `X` in the smoke run, and `MT` for a record on `MT` in the run described under "Variant key". Its output for a VCF whose contigs carry the `chr` prefix was not seen: the GRCh38 runs tried here wrote header-only tables ("What the real Exomiser output showed").

**Variant key.** The key is Exomiser's own variant identifier without its inheritance suffix, so skill 3 can copy it:

- sequence alleles: `CONTIG-POS-REF-ALT`, for example `1-12345-A-G`;
- symbolic alleles: `CONTIG-POS-END-REF-<ALT>`, for example `2-20500-25000-N-<DEL>`.

`POS` and `END` are 1-based, as in VCF. One ALT per key; a multi-allelic site is split first. Indels are left-aligned and parsimonious, with the VCF anchor base kept (`7-76069617-TG-T`). Alleles are upper-case `ACGTN`. Breakend alleles have no key. `contract_io.variant_key_problems` checks the format, that REF differs from ALT, and parsimony. Left-alignment and agreement with the reference need the reference sequence and are not checked. Source: `VariantEvaluation.toGnomad()` and `TsvVariantResultsWriter` in Exomiser 15.1.0, and the `ID` column of the smoke run's `variants.tsv`.

Both forms were seen in real output on 6 December 2026. Exomiser 15.1.0 was run on its bundled `Pfeiffer.vcf` with two records appended, a deletion (`10 123300000 . N <DEL>` with `END=123310000`) and a mitochondrial substitution (`MT 3460 . G A`). The `ID` column of its `variants.tsv` holds `10-123300000-123310000-N-<DEL>_AD`, the same with `_AR`, and `MT-3460-G-A_MT`; the `CONTIG`, `START`, `END`, `REF` and `ALT` columns hold the same parts. A symbolic allele therefore has five parts, with the end, and keeps its angle brackets; a sequence allele has four; and the mitochondrion is `MT` both as contig and as mode. The definitions did not have to change. `split_exomiser_variant_id` splits an identifier into the key and the mode at its last underscore. Not seen in real output: any symbolic allele other than `<DEL>` (`<INS>`, `<DUP>`, `<INV>`, `<CNV>`; `<INS:ME:ALU>` is known from the Javadoc only) and breakends (`BND`), which have no key. See "Known limits".

**Inheritance mode.** `moi` uses Exomiser's codes as they appear in the `MOI` column: `AD`, `AR`, `XD`, `XR`, `MT`, and `ANY` when no mode was applied. The first five are the abbreviations of Jannovar 0.41's `ModeOfInheritance`; Exomiser's writers print `ANY` when there is none. The runs here showed `AD`, `AR`, `XR` and `MT`. Exomiser's JSON spells the modes out (`AUTOSOMAL_DOMINANT`); the contracts use the short codes only.

**Dates.** ISO 8601, `YYYY-MM-DD`. A source's `published` date, and the dates of the papers in `truth.json`, may be reduced to `YYYY-MM` or `YYYY`, because many records give no day. A reduced date stands for every day it could be, and a statement about order holds only if it holds for all of them. `date_floor` gives the first possible day, `date_ceiling` the last, and `certainly_before(a, b)` is true when the last day of `a` is before the first day of `b`.

| Question | Which end of the source's date | Call |
|---|---|---|
| Is the source newer than the data release, so the base cannot hold it (`PLAN.md` 7.3)? | Its first day, `date_floor` | `certainly_before(release_date, published)` |
| Is the source earlier than a cut-off of `truth.json` (`PLAN.md` 9.2, 9.4)? | Its last day, `date_ceiling` | `certainly_before(published, cutoff)` |

A source dated `2019` is therefore not earlier than a first report of `2019-06`, and not newer than a release of June 2019 either. A source with no date is neither.

**Missing values.** A missing value is an empty cell in a TSV file and `null` in JSON. `NA`, `NaN`, `None` and `null` are not missing-value tokens in a TSV cell. Missing never means zero or negative: an empty `spliceai_score` is "not scored", a `blood_status` of `unknown` is "no measurement", a lookup with status `not_queried` is not `not_found`, `disease_lookup` false is not "no disease", and a `must_review.tsv` row with `status` `not_assessed`, or no row at all, is not a normal result.

**Not assessable.** An evidence row with `assessable: false` has `value` 0, `tier` null and a `not_assessable_reason`. It contributes zero and is never negative. A row that was assessed and found nothing has `assessable: true`, `value` 0 and no sources. The two are different statements and both are written.

**Case and sample identifiers.** `case_id` and `sample_id` are letters, digits, underscore, dot and hyphen. A sample has the same identifier in the PED, the VCF header and every table. A file made outside a case has no `case_id`: an empty cell, or `null` in JSON. An empty string means the same; `contract_io.case_key` makes the two equal wherever rows are compared.

**Paths.** Manifests name files by a path relative to the manifest. A file source in an evidence row names a file without any folder. No contract file other than `case.yaml` may hold an absolute path (ClawBio's rule on paths in outputs).

**Numbers.** Finite decimal numbers only. `NaN` and infinities are refused in every file.

### TSV layout

1. Line 1 is `#contract=<name>/<version>`, for example `#contract=base-scores/1.0`.
2. Line 2 is the header: the column names of the schema's `x-columns`, in that order, nothing more.
3. One row per line, cells separated by one tab, lines ended by a line feed, UTF-8. A carriage return is refused. Cells are never quoted.
4. Every column is present in every row. An empty cell is a missing value.
5. Booleans are `true` and `false`. Numbers are plain decimals, with an optional exponent.
6. A list cell joins its elements with `;`. An empty cell is an empty list. A missing element is `.`. Lists that go together (`x-aligned`: the per-variant lists of `base_scores.tsv`, and its two disease lists) have the same number of elements in the same order. An element that is itself a list joins its parts with `,` and is `.` when empty.
7. In a text cell a backslash escapes: `\t`, `\n`, `\r`, `\\`. A verbatim quote can therefore hold a line break and still sit on one line.

The pedigree is the exception: a PED file has no contract line and no header, and lines starting with `#` are comments.

Three annotations of a schema say what holds for a file as a whole:

- `x-unique` names the columns that identify a row; two rows with the same values are an error.
- `x-sorted-by` names the columns the rows are sorted by, compared as plain strings (Unicode code points), a missing value as the empty string. `sorted_rows` puts rows in that order, and a reader refuses a file that is not in it. Only `candidates.tsv` has one.
- `x-constant` names columns that have one value for all rows of a case. Only `base_scores.tsv` has them: one Exomiser run, one set of releases and dates.

JSON lines (`evidence.jsonl`) hold one JSON object per line, ended by a line feed. Only the line feed ends a line; a string may hold U+2028. A key given twice is refused, in JSON, JSON lines and YAML.

### What a schema cannot say

`contract_io.py` adds these checks, and a skill that validates without it must make them itself.

In `validate`, `validate_rows` and `validate_file`:

- the TSV layout above, and that a number is finite;
- variant keys are parsimonious, wherever a field is called `variant_key` or `variant_keys`;
- `x-unique`, `x-aligned`, `x-sorted-by`, `x-constant`, and one genome build per file;
- `case.yaml`: the proband is one of the samples, and no sample is listed twice;
- `hpo_terms.tsv`: `quote_end` minus `quote_start` equals the length of the quote;
- `qc.json`: every check names samples of the file; a check is stated once; and `overall_status` `pass` needs a passed sex, contamination and coverage check for every sample and a passed relatedness check for every pair of samples;
- `variant_calls.json`: the proband is in at least one file; no path is listed twice, and no variant class and selection twice;
- `must_review.tsv`: `value_intervals` is empty or has one interval per value, each with its low end not above its high end;
- `outliers.tsv`: `is_outlier` is what the cut-offs recorded on the row give;
- `base_scores.tsv`: `phenotype_data_date_for_release` equals `phenotype_data_release`.

In functions that take a second file:

| Function | Compares |
|---|---|
| `check_variant_calls` | the manifest with the pedigree and the VCF headers |
| `check_qc` | the QC file's samples with the pedigree's individuals |
| `check_hpo_quotes` | each quote and its offsets with the report |
| `check_atlas_slice` | the manifest with the size and checksum of the `.h5ad` file |
| `check_file_sources` | each `file` and `public_table` source of an evidence row with the file it cites, and then what the cited contract asks of the row, through that contract's support rule: the outlier table for an RNA row, the candidates table for a splice prediction, the atlas slice manifest for an expression row. A source it cannot check is an error. It needs the schemas of the contracts the given rows cite, and no other |
| `check_splice_prediction` | a row tagged `splice_prediction` with rows of the candidates table: the splice score of each variant the row names against the cut-off the row records. The support rule of the candidates table calls it with the lines the row cites; the integrator can call it with the whole file |
| `join_evidence_to_base` | evidence rows with base score rows |
| `missing_evidence` | evidence rows with the candidates, to list what was never examined |

Reading and writing:

| Function | Does |
|---|---|
| `load_schema`, `contract_of` | A contract's schema from `SCHEMA_DIR` or a skill's own folder, and its name and version as files state it |
| `read_tsv`, `write_tsv`, `parse_tsv_line` | Typed rows of a TSV contract file; one data line as a typed row |
| `read_jsonl`, `write_jsonl` | Evidence rows |
| `read_document` | One JSON or YAML document |
| `read_vcf_header`, `sha256_of` | The parts of a VCF header the contract speaks about; a file's checksum |
| `parse_variant_key`, `variant_key_problems` | A variant key's parts; why a key is not a normalised one |

A file that cannot be read as its contract at all raises `ContractError`. A file that reads and breaks a rule gives a list of messages.

Helpers that only read one value: `case_key`, `date_floor`, `date_ceiling`, `certainly_before`, `sorted_rows`, `variant_facts` (what a base row holds about one of its variants, with the ACMG criteria stripped of their strength), `base_took_human_data` (whether a base row rests on human disease data for its gene) and `canonical_json` (the text a file source quotes from a JSON file).

Parsers of upstream formats, which skill 3 owns and which are no rule of a contract: `genmod_rank_score` (the family's number in GENMOD's `RankScore` value), `split_exomiser_genotype` (the `GENOTYPE` cell of Exomiser's `variants.tsv`, one genotype per sample) and `split_exomiser_variant_id` (its `ID` cell, as the variant key and the mode).

Fingerprints: `schema_fingerprint`, `rule_fingerprint` and `fingerprints`; see "Rules and fingerprints".

### Rules and fingerprints

The rules of `contract_io.py` are part of the contracts. Three lists in the module say what each of its definitions is, and a test keeps every top-level definition in exactly one of them:

- `RULES` maps a contract to the functions and constants that are part of it. Changing one of them is a change of that contract.
- `SHARED_RULES` is what every contract rests on: the TSV and JSON layout, variant keys, dates, the validation engine, and `SHARED_DEFS`. Changing one is a change of every contract, as a change to a shared definition of the schemas is.
- `TOOLING` judges no file: `SCHEMA_DIR`, where schemas are found, how fingerprints are computed, `unlisted_definitions` for the drift test, and the parsers of upstream formats, `genmod_rank_score`, `split_exomiser_genotype` and `split_exomiser_variant_id`. Only skill 3 calls the parsers, and skill 3 owns them: they say how to read Exomiser's and GENMOD's output, not which contract file is valid. A correction to one of them, found when skill 3 is built, changes no contract and no fingerprint.

| Contract | Its rules in `contract_io.py` |
|---|---|
| `case` | `_check_case` |
| `hpo-terms` | `_check_hpo_terms`, `check_hpo_quotes` |
| `variant-calls` | `_PRIMARY_CONTIG`, `_check_variant_calls`, `read_vcf_header`, `check_variant_calls` |
| `qc` | `_QC_KINDS_PER_SAMPLE`, `_check_qc`, `check_qc` |
| `must-review` | `_check_must_review` |
| `base-scores` | `_check_base_scores`, `variant_facts`, `base_took_human_data`, `_one_build`, `join_evidence_to_base` |
| `candidates` | `_candidate_gene_ids`, `check_splice_prediction`, `_candidates_support`, `missing_evidence` |
| `atlas-slice` | `check_atlas_slice`, `_atlas_slice_support` |
| `outliers` | `_check_outliers`, `_OUTLIER_TAG_KIND`, `_OUTLIER_CALL_FIELDS`, `_outlier_gene_ids`, `_outlier_table`, `_outliers_support` |
| `evidence-row` | `canonical_json`, `_resolve_pointer`, `check_file_sources` |

The other five contracts have no rule beyond their schema and the shared part.

**A rule that reads two contracts belongs to the one that is read against.** What an evidence row needs from a file it cites is a rule of the cited file's contract: the checks on a row of RNA evidence are rules of `outliers`, the check of a splice score is a rule of `candidates`, the check that an expression row pins its slice is a rule of `atlas-slice`. `evidence-row/1.0` says only that a file source is checked by the rules of the contract the file states. The join of evidence to the base belongs to `base-scores`, the list of gaps to `candidates`. A change to the checks on evidence against is therefore a change of `outliers`: it reopens skills 8 and 9, and not skills 4, 7, 10 and 12.

**Support rules have one frozen signature.** The rule a contract has for the evidence rows that cite its files is its support rule, the function named `_<contract>_support`, with underscores for hyphens: `_candidates_support`, `_outliers_support`, `_atlas_slice_support`. `check_file_sources` names none of them. It finds every function of that name in the module and calls a contract's rule for each row that cites a file of that contract, and for no other row, as `rule(row, cited, context)`, and collects the error messages it returns. This call is part of `evidence-row/1.0` and is frozen with it:

- `row` is the evidence row.
- `cited` is a list with one dict for each source of the row that cites a file of that contract and passed the general checks (file given, checksum, contract, quote, case and build); it is never empty. Its keys: `file`, the file's name; `line`, the quoted line as a typed row, or `None` for a pointer; `pointer` and `value`, the JSON pointer and the value there, or `None` for a line.
- `context` is a dict. Its keys: `schema`, the contract's schema; `schema_dir`; `files`, which maps the name of each file of the contract that the row cites to a dict with `lines` (every data line as text) and `document` (the parsed JSON, or `None`); `cited`, the lists just described for every contract, by contract name; and `memo`, a dict that lasts for one call of `check_file_sources`.

A support rule may change its body, its helpers and their arguments, and a contract may gain a support rule, without any change to `check_file_sources` or to the fingerprint of `evidence-row`; a test changes the body of `_outliers_support` and the signature of its helper in a copy and compares the fingerprints. A promotion that needs something `cited` and `context` do not hold is a change of `evidence-row`.

**A skill checks its own rows with its own schemas.** A skill carries the schemas of the contracts it reads or writes and no other: by `index.json`, skill 9 has no `atlas-slice` schema, skill 7 no `outliers` schema, skill 4 neither. `check_file_sources` asks for the schema of a contract only when a row cites a file of it, and runs a contract's support rule only on the rows that cite it. Skill 9 therefore checks its RNA rows, and skill 7 its expression rows, with the schema folder each carries; a test does both with the example rows and gets no error. A copy's rule for a contract its skill does not carry, which no fingerprint constrains for that skill, runs on none of that skill's rows. A row cannot escape a rule by not citing: the evidence-row schema makes an RNA row with a non-zero value cite the outlier table and a `splice_prediction` row the candidates table, and a test removes the source and gets the schema's error.

**Nothing that cannot be checked passes.** `check_file_sources` returns an error, and never skips, when a file was not given, when the reader has no schema for the contract a cited file states, and when a cited line cannot be read. A source that failed is not handed to a support rule; its error stands. An audit that holds only the evidence-row schema gets an error for every row with a file source, not an empty list.

**What `index.json` pins.** Per contract: `schema_sha256`, the checksum of the schema file; `schema_fingerprint`, a checksum of what the schema accepts, without titles, descriptions, examples and source notes (`schema_fingerprint`); `rules`, the names above; and `rules_sha256`, a checksum of the source text of those definitions (`rule_fingerprint`). Once for all: `shared_rules_sha256`. `fingerprints` computes them, `python contracts/contract_io.py` prints them, and a test fails when `index.json` and the folder disagree.

**What the drift test of step 0.6 compares.** For each skill, and each contract that skill reads or writes: `schema_fingerprint` of the skill's schema copy and `rule_fingerprint` of the skill's copy of the module, against `index.json`; and the shared fingerprint. The test computes them with the canonical module in this folder, which it gives the path of the copy: `rule_fingerprint(contract, module_path)`. It never asks a copy about itself, because the fingerprint functions are `TOOLING`, which no fingerprint covers, and a copy could answer with tooling of its own. Which names are rules is always the canonical `RULES` and `SHARED_RULES`; a copy that lacks one of them is refused. A copy that defines a top-level name outside the canonical `RULES`, `SHARED_RULES` and `TOOLING` is refused too: `unlisted_definitions(module_path)` lists such names, and the drift test fails a copy for which the list is not empty. The fingerprints cover listed names only, and `check_file_sources` finds a support rule by its name, so an extra `_x_support` in a copy would be a rule that nothing pins. A skill's copy may differ in the rules of a contract the skill does not carry, so a change of an `outliers` rule does not fail skills 10 and 12. Only definitions are fingerprinted (functions, classes, assignments). A test refuses any other top-level statement in the module than its docstring, its imports and the block that prints the fingerprints, and another keeps every definition in exactly one of the three lists.

**What a patch is.** A change that alters neither what is valid nor what a field means (a typo in a description, an added example, a reworded source note) is a patch. The contract's `patch` number in `index.json` goes up and the changelog names it 1.0.1; the version string in files stays 1.0; `schema_fingerprint` does not move, and the drift test does not fail. Anything else bumps the version. Rules have no patch level: the fingerprint of a rule is taken over its exact source text, comments and docstrings included, so any edit of a rule shows in the drift test of the skills that carry its contract. Once a contract is frozen, the text of its rules, and of the shared rules, is therefore edited only together with a version bump of that contract (of every contract, for a shared rule). A typo in a docstring of a frozen rule stays until the next bump.

## Notes on each contract

**`case/1.0`.** As `PLAN.md` 6.1. `proband_id` is added, because a PED file does not say which affected person is the proband. Paths are the user's own.

**`phenopacket/1.0`.** The contract pins GA4GH Phenopacket Schema 2.0 (`metaData.phenopacketSchemaVersion` is `"2.0"`), in the JSON form with camelCase names. The schema is a profile: it requires `id`, `subject.id`, at least one entry in `phenotypicFeatures` with HPO `type.id` and `type.label`, and a `metaData` that names the HPO release; every other GA4GH field passes. An excluded term has `excluded: true`. The file has no `contract` field, so that GA4GH tools still read it.

Why 2.0 and not the 1.0 that Exomiser documents: 2.0 is the current GA4GH release (tagged 2021; 1.0 dates from 2019), and the upstream docs say "this version of the schema is 2.0". The difference that matters here is one field name: version 1 marks an absent finding with `negated`, version 2 with `excluded`. The profile refuses `negated` and `htsFiles`, so a version 1 file cannot pass by accident.

Exomiser 15.1.0 reads version 1 only, as far as its source shows: `job.proto` and `PhenopacketSampleConverter` import `org.phenopackets.schema.v1`, and the bundled examples say `phenopacketSchemaVersion: 1.0`. Whether it accepts a version 2 file has not been tried. Until it has, skill 3 writes a version 1 copy for Exomiser from this file (rename `excluded` to `negated`, drop `files`). Exomiser also drops negated terms before scoring (`.filter(phenotypicFeature -> !phenotypicFeature.getNegated())`), so excluded terms do not move the base score.

**`hpo-terms/1.0`.** One row per accepted term. `subject` is `proband` or `relative`; a relative's row says which relative in `relative`, so two relatives can have the same term. Only proband rows are in the Phenopacket. `quote_start` and `quote_end` are offsets into the report, from 0, end excluded: the file's bytes are decoded as UTF-8 and counted in Unicode code points, with no line-ending translation and no normalisation, so a CR LF pair is two characters. Open the report in binary, or with `newline=""`. `report_sha256` is the checksum of those bytes. Terms that did not come from a report (skill 12) leave the four quote columns empty.

**`variant-calls/0.9` and `pedigree/1.0`.** VCF and PED are external formats. The manifest lists each VCF with its checksum, variant class, samples and the INFO and FORMAT fields a reader may rely on. `check_variant_calls` checks: the checksums; the `##fileformat` line; contig names; that the sample columns equal the manifest's and are in the pedigree; that the proband is in the pedigree and marked affected; that `GT` and the declared fields are in the header. Not checkable from a header: that records are normalised, what the annotation holds, which fields the records carry, that a file holds any record, that the calls are right. `selection` says which of the pipeline's two sets a file is: nf-core/raredisease writes each ranked VCF as a `research` file with every variant and a `clinical` file with the variants in the genes of a list it was given, and a manifest may name both. A class and a selection are listed once, so a reader can say which file it read. `check_variant_calls` accepted a manifest written over the real files of the test-profile run ("What the real raredisease output showed"); the contract stays 0.9 until the wrapper that writes the manifest exists. PED codes are the ones Exomiser's `PedFiles` reads: sex `1` male, `2` female, `0` unknown; phenotype `1` unaffected, `2` affected, `0` or `-9` unknown; parent `0` for none. The two INFO fields of the example structural-variant file, `END` and `SVTYPE`, are declared as the VCF 4.3 specification defines them (`VCFv4.3.tex`, lines 611 and 618).

**`qc/0.9`.** A list of checks. Each has the samples it covers; `metric`, the column the value was read from, under the tool's own name; `value`, a number, a text or, as in peddy's verdict columns, true or false; `expected`, what the pedigree says, where the tool compares with it; `region`, the row of the tool's table where it has one per contig and one for the whole (mosdepth: a contig or `total`); `source_file`, the pipeline output without its folder; and `pass`, `fail` or `not_assessed`. The writer decides pass or fail from its defaults file. A passed or failed check has a value. A check that could not run says why in `detail`. A sex, contamination or coverage check names one sample and a relatedness check exactly two. A check is stated once: no two entries have the same check, samples, tool, metric, region and source file.

`overall_status` cannot hide anything. `pass` needs every check passed; for every sample of the file a passed sex, contamination and coverage check; and, when the file has more than one sample, a passed relatedness check for every pair (in a trio: proband and mother, proband and father, mother and father). Any failed check forces `fail`. Otherwise it is `incomplete`. `check_qc` adds that the file's samples are the individuals of the pedigree, so a trio cannot pass with a member never checked. The kinds of check are generic and the tools are not named in the schema; what the pipeline's files hold for each kind is in "What the real raredisease output showed". The test-profile run has no sex check and no contamination estimate, so its QC is `incomplete` at best. peddy's heterozygosity check has no kind of its own and is recorded as `other`.

**`must-review/0.9`.** `PLAN.md` 7.4: calls Exomiser has no model for "always appear in a 'must review' block and receive a rule-based variant score". The file gives the integrator one row per sample, call and measure. There is no score and no threshold in the file; the rule and its numbers are the integrator's. Relatives have their own rows, so a rule can compare the proband with the parents.

| Columns | Hold | Filled from (nf-core/raredisease 4.0.0) |
|---|---|---|
| `call_type`, `status` | What kind of call, and which of the four statements below | The writer |
| `locus`, `contig`, `start`, `end`, `gene_id`, `gene_symbol` | Where | ExpansionHunter `REPID`, the VCF's position and `END`; Stranger `HGNCId` |
| `measure`, `values`, `value_intervals`, `locus_coverage` | What was measured, under the tool's own name; one value per allele for a repeat; the caller's interval for each; the coverage of the locus | ExpansionHunter `REPCN`, `REPCI`, `LC` |
| `filters` | The caller's filter column, verbatim | ExpansionHunter declares `PASS` and `LowDepth` |
| `tool_calls` | The annotator's own class of each allele record, verbatim | Stranger `STR_STATUS` |
| `catalogue_normal_max`, `catalogue_pathologic_min`, `reference_source`, `inheritance_mode`, `disease_label` | What the catalogue says of the locus: its normal and pathological ranges, its source, the disease and its inheritance mode, as the catalogue writes them | Stranger `STR_NORMAL_MAX`, `STR_PATHOLOGIC_MIN`, `SourceDisplay`, `Source`, `SourceId`, `InheritanceMode`, `Disease` |
| `tool`, `tool_version`, `source_file`, `detail` | Which tool and file; free text | The writer |

The two catalogue numbers are facts of the catalogue, carried for the report and for the integrator's rule. They are not thresholds of this project. `status` keeps four statements apart:

| `status` | Says | The row holds |
|---|---|---|
| `call` | One measure of one call that passed the caller's filters, whatever the annotator's class for it; a normal repeat length written out is a call | Values and what they measure; every entry of `filters` is `PASS` |
| `measurement` | A number the tool writes for every sample, whether or not anything is there. No call, and not "normal": what it means is the integrator's rule | One value and its name; no class and no filter |
| `nothing_reported` | The caller ran for this sample and call type and reported no call. The row speaks for every locus the caller looks at | No locus and no values; in `reference_source`, the catalogue or model that lists those loci |
| `not_assessed` | This kind of call, or this locus, could not be evaluated for the sample: the caller did not run, or the locus failed a filter | Why, in `detail`. Values the tool wrote may stay on the row and are never read as a call or as normal |

A locus that fails its filter is `not_assessed`, never a normal call: a row with any filter other than `PASS` cannot have the status `call`. A sample and call type with no row is "no statement" and is never read as normal. The pipeline's `test` profile, for one, skips the SMN caller (`PLAN.md` 13), which is a `not_assessed` row.

Mitochondrial deletions come from two places. The pipeline's screen writes three numbers for every sample (`<sample>_mitochondria_deletions.txt`): read pairs with an insert size from 1200 to 15000 as `intermediate discordant`, all other pairs as `normal`, and the first as a share of both, times 1000, as `ratio ppk`. These are `measurement` rows, one per number, and the three labels are refused under any other status. An event that MitoSAlt reports is a `call`; the run compared had none, which is a `nothing_reported` row.

**`base-scores/1.0`.** One row per gene and inheritance mode. Each column carries `x-source`, the Exomiser field that fills it; a test checks the column names against the headers Exomiser wrote here.

- `combined_score` is Exomiser's value unchanged, from 0 to 1, both ends possible. A base of exactly 0 or 1 has no logit; how an end value enters the formula of `PLAN.md` 7.1 is a number, and it lives in the integrator's defaults, not here. Skill 3 takes scores from the JSON, where they are not rounded. Exomiser's `JsonResultsWriter` sets `JsonInclude.Include.NON_DEFAULT`, so a score of 0 is left out of the JSON and a missing score is 0.
- `disease_lookup`, `disease_ids` and `disease_types` are what the gene labels of `PLAN.md` 7.4 need. See "Gene labels" below.
- The per-variant lists are aligned with `variant_keys`: ACMG classification and criteria, the whitelist flag, and the ClinVar record Exomiser's data holds (`clinvar_variation_id`, `clinvar_interpretation`, `clinvar_star_rating`). The ClinVar columns are for the report. Nothing is scored from them (`PLAN.md` 7.3).
- `phenotype_data_date` decides lines 3 and 4 (7.3), and Exomiser's output names a release by a label and gives no date. The date comes from skill 3's defaults file, which keeps each date under the release label it belongs to. The row carries that label as `phenotype_data_date_for_release` and where the date was read as `phenotype_data_date_source`. A reader refuses a row whose `phenotype_data_release`, which skill 3 takes from Exomiser's log, differs from it: a defaults file that kept an old date for a new release would let reports the base already holds count again. A reader also refuses a file whose releases or dates differ between the rows of a case. What it cannot check is that the date is the release's true date; nothing Exomiser writes states one. `clinvar_data_date` has no such pair, because no rule uses it yet (see "Known limits").
- `genmod_rank_score` is GENMOD's rank score per variant, a cross-check that is shown and never summed (`PLAN.md` 7.4). In the ranked VCFs of nf-core/raredisease 4.0.0 the INFO tag `RankScore` is a text, `family_id:rank_score` (`amusingmarmoset:-20.0` in the test-profile run), and the score can be negative. `genmod_rank_score` reads the number of the pedigree's family and gives nothing for another family's entry. The repeat VCF that Stranger writes has a tag of the same name with another meaning (`1:10`); it is never the source of this column. Skill 3 leaves the element missing when the VCF has no score for the variant.

**`candidates/1.0`.** One row per gene, mode and variant, so that a file can be written by hand. A gene-only candidate has an empty `variant_key`. The evidence skills, and the agent that grades the literature, must not see the base or its order (`PLAN.md` 7.3). The file therefore has no Exomiser score and no rank, and its rows are sorted by `case_id`, `gene_id`, `moi` and `variant_key` as plain strings, an order that says nothing about the base. A reader refuses a file in another order; `sorted_rows` makes the order. The integrator reads the file too, to know which candidates the evidence skills were given. `consequence` is a Sequence Ontology term name as the annotator writes it, capitals included (`5_prime_UTR_exon_variant`): letters, digits and underscores. Exomiser writes Jannovar's strings unchanged, and the schema lists the 69 that Jannovar 0.41 can write as `x-jannovar-terms`, for people; a hand-written file may use another annotator's term. One of the 69, `<custom>`, is not a term name and is accepted as it is. `proband_genotype` is one sample's genotype as Exomiser writes it: `0` reference, `1` this variant's ALT, `-` another ALT at the site (a VCF `1/2` becomes `-/1`), `.` no call, joined by `/` or, when phased, `|`. In a family run Exomiser joins every sample's genotype with `:` in VCF sample order and writes no names; `split_exomiser_genotype` takes that string apart and skill 3 keeps the proband's part. `spliceai_score` empty means not scored.

**`gene-facts/1.0`.** Facts are leads, not evidence. Each has the record's own words in `statement`, and `lookups` records every database asked, so "nothing found" is kept apart from "not looked up" and from a failed query.

**`atlas-slice/1.0`.** The slice is an AnnData `.h5ad` file, the format the existing `celltype-specificity-profiler` reads. The manifest names the release, the query, the file's size and checksum and, by role, the columns that hold cell type and gene identifiers. The example manifest describes the small synthetic `atlas_slice.h5ad` next to it (six cells, three genes), and a test opens that file and compares it with the manifest. The example uses the column names of the CELLxGENE Census schema document. `n_cells` 0 means the query matched nothing, which a reader treats as not assessable.

**`blood-expression/1.0`.** A public reference only. `expressed` and `not_expressed` need a measured `tpm`; `unknown` has none. The cut-off is the writer's. The patient's own expression is not in this file: skill 7, which writes it, has no RNA data. What the patient's RNA gives is in `outliers.tsv`.

**`outliers/0.9`.** See "RNA evidence and the tested set".

**`truth/1.0`.** `planted: false` is a negative case: no gene, no variants. For a planted case the file also records what the tests cut by: `source.source_paper` with its date (skill 4 must find the paper without a cutoff and not with a cutoff before it, `PLAN.md` 9.2), `source.gene_first_disease_report` with its date (the novel-gene benchmark keeps only earlier literature, 9.4), and for each planted variant whether ClinVar holds it and when that was checked (9.4 reports such cases apart). `not_checked` is kept apart from `absent`. A `gene_first_disease_report` of null means the first report is unknown. It never means that no report exists, and such a case is not used as a novel-gene case.

## Evidence rows

`evidence-row/1.0` is the central contract. The integrator must be able to apply `PLAN.md` 7.1 to 7.4 from these rows, `base_scores.tsv` and `candidates.tsv`.

**One row is one independent item of evidence**: one family, one experiment, one model, one database label, one observed outlier. Two papers on the same family are one row with two sources. A paper with three unrelated families is three rows citing the same source at different places. A report and a functional assay of the same variant are two rows. This is what lets the integrator zero one item without losing another, and count independent items where `PLAN.md` 7.2 asks for two.

**A row applies to one candidate**: `gene_id`, `moi` and `variant_keys`, as in `candidates.tsv`. `moi` `ANY` applies to every mode of the gene. `variant_keys` is empty for gene-level evidence.

**Every candidate has a row on every line.** A producer writes at least one row for each candidate (case, gene, mode) and each line it is responsible for: `value` 0 with no sources when it looked and found nothing, `assessable` false when it could not look. Absence is then never an answer. Skill 4 owns the five literature lines, skill 9 the RNA line, skill 7 the expression line.

On the two variant-level lines, `same_variant` and `similar_variants`, a row covers the variants in its `variant_keys` and nothing else. A row that found nothing still lists the variants that were searched, so "looked, nothing found" is never said of a variant nobody searched. A candidate without a variant cannot be searched on these lines; its row is `assessable` false.

`missing_evidence` lists what an evidence file does not cover of the candidates it was written for: per candidate and line, and per variant on the variant-level lines. The integrator, which reads `candidates.tsv`, can so tell a gap (never examined, or a truncated file) from a zero.

| Field | Meaning |
|---|---|
| `contract` | `evidence-row/1.0` |
| `evidence_id` | Unique in the file and stable between runs |
| `case_id` | Null, or `""`, outside a case |
| `gene_id`, `gene_symbol` | The gene; `gene_id` is required |
| `moi` | Inheritance mode of the candidate |
| `variant_keys` | The candidate's variants the row is about. Required on the two variant-level lines unless the row is not assessable, on any RNA row with a non-zero value, and with the tag `splice_prediction`. An RNA row names at most one variant, and exactly one when its value is not zero |
| `genome_build` | Optional; GRCh38 when left out |
| `modality`, `line` | `literature`: `same_variant`, `similar_variants`, `same_gene_other_patients`, `model_organism`, `gene_function` (lines 1 to 5 of `PLAN.md` 7.2). `rna`: `observed_outlier`. `expression`: `celltype_match` |
| `basis` | Tags from the list below. Every tag describes the whole row |
| `value` | -1 to +1: direction and share of full support. Negative only on the lines that have a cap against in `PLAN.md` 7.2: `same_variant` and `observed_outlier` |
| `tier` | `supporting`, `moderate`, `strong` or `very_strong`: the strength the producer gives this item alone. Null only when `value` is 0 |
| `assessable`, `not_assessable_reason` | See "Not assessable" above |
| `rationale` | One sentence |
| `read_support` | RNA line only, required for evidence against. A list; each entry has `statistic`, a read-support column of the cited outlier line, `scope`, `gene` or `junction` as the outlier table marks that column, and `cutoff`, the value the producer required, above zero. At least one entry is at gene level |
| `splice_cutoff` | With the tag `splice_prediction` only, and then required: `score_name`, the splice-score column of `candidates.tsv` that was compared, and `cutoff`, the value the producer required, above zero |
| `call_cutoffs` | On an RNA row with a positive value only, and then required. A list with one entry for each called-outlier tag of the row: `tag`; `p_statistic`, the adjusted p-value the call was made on, and `p_at_most`, the cut-off applied to it; `effect_statistic`, the name of the effect statistic, and `effect_at_least`, the cut-off applied to its absolute value, both null where the writer applied none. Copied from the cited line of the outlier table |
| `sources` | Each: `type`, `id`, `published`, `quote`, `locator`, `retrieved`, `verified`; optional `database`, `release`, `url`; for a file, `sha256`, `contract` and, for a JSON file, `pointer`; for a public table, `database`, `release`, `sha256` and, where the table has one, `header` |
| `producer` | `skill`, `version`, `model`, `effort`; the last two are null for rows written by code alone |

Fields added to the sketch in `PLAN.md` 6.2: `evidence_id`, `genome_build`, `not_assessable_reason`, `read_support`, `splice_cutoff`, `call_cutoffs`, and in each source `verified`, `database`, `release`, `url`, `sha256`, `contract`, `pointer` and `header`.

**Sources.** `type` is `pmid`, `pmcid`, `doi`, `clinvar` (a Variation ID), `database` (a record of the database named in `database`), `url`, `file` (a contract file), or `public_table` (one line of a public table that no contract describes). A `database` source is never ClinVar: a name that holds "clinvar" anywhere, in any capitals ("NCBI ClinVar", "the clinvar database"), is refused, so the label cannot come in under another type.

**`published`** is the earliest date on which the item the source is cited for was publicly available. For a primary report that is its online-first or preprint date, where that is earlier than the print date. A source that restates an earlier report, such as a review or a database entry curated from a paper, takes the date of the report it restates and not its own. Of several sources for one item the earliest decides whether the base can already hold it. Null when unknown.

**`quote` and `verified`.** The `quote` is text found verbatim in what was fetched: a passage, a record's field, one whole line of a TSV file or of a public table, or a value of a JSON file. `verified` is set by code, never by the agent that proposed the claim: true when the identifier resolved and the quote was found. A row with a non-zero `value` needs at least one source, and every one of its sources verified. A claim that failed the check is written with `value` 0, which is how "evidence without a resolvable source and a matching quote scores zero" is kept on record.

A `file` source cites a contract file. Its `id` is the file's name without any folder, its `sha256` the file's checksum, its `contract` the contract the file states. There are two ways to say where:

- a TSV file: `quote` is one whole data line;
- a JSON file: `pointer` is a JSON pointer (RFC 6901) and `quote` is the value there, written by `canonical_json` (keys sorted, no spaces).

`check_file_sources` reads the file and confirms all of it, and that a cited line, or a cited JSON document, belongs to the row's case and genome build where it states them. A reference table made outside a case is the exception: a line of `blood_expression.tsv` with an empty `case_id` may be cited by a row of any case. What a row needs from the file beyond the quote is decided by the support rule of the contract the file states ("Rules and fingerprints"). A source that cannot be checked is an error. The skill that writes the row runs the check; anyone who holds the files can run it again. The integrator does not hold them and relies on `verified`.

A `public_table` source cites one line of a public, tab-separated table that is not a contract file. It exists for the anatomy fallback of skill 7: `PLAN.md` 5 gives that skill "GTEx, HPA" and an ontology-based fallback from HPO to anatomy terms, and a tissue-level measurement is not made in an atlas slice. The source pins the table and the line:

- `database`, the name of the provider, and `release`, its release, both required; never ClinVar;
- `id`, the file's name without any folder, and `sha256`, the checksum of the plain-text table whose line is quoted (after unpacking, where the provider ships an archive);
- `quote`, one whole line, which holds the gene, the tissue and the value in the table's own layout;
- `header`, where the table has one: the whole line that names the columns, which stands above the quoted line. It tells a reader which cell is which. A matrix with one column per tissue names the tissue there and not in the quoted line.

`check_file_sources` confirms, for whoever holds the same public file: the checksum; that the quote, and the header above it, is a whole line of the file; and that one cell of the quoted line is the row's gene, by its symbol, by its `gene_id`, or by the Ensembl identifier on a line of `candidates.tsv` that the row also cites (as for the outlier table). A cell that is such an Ensembl identifier followed by a dot and a version number (the form `ENSG00000000000.12`) names the gene too, so that a table which names genes by versioned identifier can be cited without a change of this contract; a symbol or an HGNC identifier with a suffix does not. A file that states a contract is refused as a public table: it is cited as a `file` source and checked by the rules of its contract. That check goes by what the file states (a first line `#contract=`, or the `contract` field of a JSON document) and not by comparing its header with the columns of every contract schema, because a reader holds only the schemas of its own contracts. Beyond that, that a file is the public table the source names is the producer's statement. It does not judge the value: which tissue is linked to which phenotype, and how much expression counts, are skill 7's, with its own defaults. The name of the database is not a closed list; the plan names GTEx and HPA. The example row cites `synthetic_rna_tissue_consensus.tsv`, synthetic rows under the header of the Human Protein Atlas file `rna_tissue_consensus.tsv` (`Gene`, `Gene name`, `Tissue`, `nTPM`; read on 6 December 2026 from the archive at `https://v24.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip`). No GTEx file was read. That GTEx names genes by versioned Ensembl identifier is the reviewer's recollection and has not been checked; the version suffix is accepted so that the answer does not decide whether this contract changes. Skill 7 reads the layout at its gate.

The evidence-row schema names other contracts only by name (`outliers`, `candidates`, `atlas-slice`), never by version or column; this is why the entries of `call_cutoffs` have names of their own and not those of the outlier table's columns. A change to one of them, or its move from 0.9 to 1.0, does not change `evidence-row/1.0`; the rows a producer writes then cite the new version, which is data.

**Tiers.** The names are those of `PLAN.md` 7.1, which gives their odds (after Tavtigian 2018): supporting 2.08, moderate 4.33, strong 18.7, very strong 350. The integrator's defaults file holds the operative numbers; no contract does. The tier on a row is the producer's grade of that item. Combining items within a line, the caps per line and per modality, and the overlap rules are the integrator's.

### The `basis` list

| Tag | Line | The row rests on | Already in the base? |
|---|---|---|---|
| `clinvar_assertion` | 1 | ClinVar's classification of the same variant | Never counted. Where Exomiser used it: PP5 or BP6 on that variant, or the ClinVar whitelist |
| `published_patient_same_variant` | 1 | The same variant in an unrelated patient with an overlapping phenotype | No |
| `functional_assay_same_variant` | 1 | A functional assay of the same variant, from a publication or an assay database | No: Exomiser does not assign PS3 or BS3 |
| `same_amino_acid_change` | 2 | Same amino-acid change, different nucleotide change | PS1, when the similar variant is in ClinVar |
| `same_residue_variant` | 2 | A different change at the same residue | PM5, when the similar variant is in ClinVar |
| `same_splice_site_variant` | 2 | A causal variant at the same splice site | PS1 for splice variants, when in ClinVar |
| `variant_cluster` | 2 | A cluster or hot spot around the position | PM1, which Exomiser derives from ClinVar |
| `same_domain_variant` | 2 | Causal variants in the same domain | No |
| `paralogue_equivalent_variant` | 2 | A causal variant at the equivalent position of a paralogue | No |
| `similar_variant_in_clinvar` | 2 | Status: ClinVar has the similar variant as pathogenic or likely pathogenic | Yes, through PS1, PM5 or PM1 |
| `similar_variant_not_in_clinvar` | 2 | Status: the producer looked and ClinVar has no such record | No |
| `other_patient_same_gene` | 3 | Another family with a different variant in the gene | Human phenotype score and PP4, for reports the data release holds |
| `mouse_model` | 4 | A mouse model that matches the phenotype | Mouse sub-score, for models the release holds |
| `zebrafish_model` | 4 | A zebrafish model that matches the phenotype | Fish sub-score, for models the release holds |
| `other_model_organism` | 4 | A model in any other species | No |
| `cell_model` | 4 | A cell-level model | No |
| `rescue_experiment` | 4 | A rescue experiment, in any system | No |
| `direct_function` | 5 | Direct experimental evidence of function tied to the phenotype's biology | No |
| `direct_interaction` | 5 | An experimentally shown interaction with a partner tied to the phenotype | No |
| `interactome_proximity` | 5 | Network proximity to phenotype-matched genes | Yes: the protein-interaction sub-score |
| `rna_splicing_outlier` | RNA | A called splicing outlier in the proband | No |
| `rna_expression_outlier` | RNA | A called expression outlier in the proband | No |
| `rna_allelic_outlier` | RNA | Called allelic imbalance in the proband | No |
| `rna_no_outlier` | RNA | The gene's splicing was tested in the proband's RNA sample, with read support over the gene at the cut-offs the row records, and nothing was called | No |
| `splice_prediction` | RNA | A splice score of the row's one variant at or above the cut-off the row records, cited from that variant's line of `candidates.tsv`. An empty score is "not scored" and supports nothing | Yes: variant score, PP3 or BP4. Never counted |
| `celltype_expression` | Expression | Enriched in phenotype-linked cell types, in the atlas slice the row cites | No |
| `anatomy_expression` | Expression | The same through the anatomy fallback: expression in tissues linked to the phenotype by ontology, measured in an atlas slice or in a public tissue table the row cites | No |

The schema carries the same table as `x-basis-tags`. Every rule below is in the schema and has a test that feeds it a row it must refuse:

- a tag belongs to its line, and a line to its modality;
- a `same_variant` row has exactly one tag, so the ClinVar label is never mixed with a patient or an assay;
- a `clinvar_assertion` row has `value` 0 and cites ClinVar only: the label is recorded for the report and never counted;
- a `published_patient_same_variant` row with a non-zero value cites at least one publication (`pmid`, `pmcid` or `doi`); a ClinVar record alone is the label under another name. Its value is never negative: a patient report is not evidence against. On line 1 only a functional assay can count against;
- a `functional_assay_same_variant` row with a non-zero value cites a publication or a record of an assay database; a ClinVar record alone, a submitter's comment for one, is not the assay;
- a `similar_variants` row with a non-zero value has exactly one of the two status tags and at least one kind;
- `mouse_model` and `zebrafish_model` are each the only tag of their row: a model the base may already hold is one item, kept apart from a model in another species, a cell model or a rescue, and from each other;
- a row on a line with no cap against is never negative;
- an RNA row names at most one variant; one with a non-zero value names exactly one and cites a line of the outlier table; a positive one has a called-outlier tag and records, in `call_cutoffs`, one entry for each such tag and none for another, and no other row has `call_cutoffs`; `rna_no_outlier` is never positive and never shares a row with a called-outlier tag; a negative one has both `rna_no_outlier` and `splice_prediction`, and records its `read_support` with at least one gene-level entry. A prediction alone therefore always has value 0;
- a row tagged `splice_prediction` names the variant, cites a line of the candidates table and records its `splice_cutoff`, at any value; a row without the tag has no `splice_cutoff`;
- a `celltype_expression` row with a non-zero value cites the atlas slice manifest; an `anatomy_expression` row with a non-zero value cites the manifest or a line of a public table (a `public_table` source). `check_file_sources` adds that a row which cites the manifest cites its `/file` entry, which pins the slice by checksum; another value of the manifest does not say which file was measured.

### RNA evidence and the tested set

`outliers.tsv` holds the tested set of the samples it covers. Every gene the tool tested in a sample has a row for each kind of outlier it was tested for, with `is_outlier` true or false. "Tested, nothing called" is therefore a row, and the absence of a row means "not tested", which is not evidence.

| Column | Filled from (nf-core/drop 1.0.0) |
|---|---|
| `case_id`, `sample_role`, `genome_build`, `tool`, `tool_version` | Skill 8's own arguments and run record |
| `sample_id` | OUTRIDER `sampleID`; FRASER `sampleID`; MAE `ID` |
| `outlier_type` | The module the row comes from: `splicing` (FRASER), `expression` (OUTRIDER) or `allelic` (MAE) |
| `gene_mapped`, `gene_id`, `ensembl_gene_id`, `gene_symbol` | OUTRIDER `geneID` and `hgncSymbol`; FRASER `hgncSymbol`; MAE `gene_name`. See "Which gene" |
| `other_gene_names` | Other names the tool gives the same test: MAE `other_names`, split at commas; FRASER `hgncSymbol` of the other rows of the sample that report the same junction |
| `is_outlier`, `padj_used`, `padj_cutoff`, `effect_cutoff` | Skill 8's own call and the cut-offs it applied |
| `contig`, `start`, `end`, `strand` | FRASER `seqnames`, `start`, `end`, `strand`: the junction it reports for the gene. MAE `contig` and `position` |
| `variant_key` | Allelic rows: MAE `contig`, `position`, `refAllele`, `altAllele` |
| `effect_size`, `effect_metric` | Skill 8's choice among OUTRIDER `zScore` or `l2fc`, FRASER `deltaPsi`, MAE `log2FC` or `altRatio`, and the name of the column it took |
| `p_value`, `padj` | OUTRIDER `pValue`, `padjust`; FRASER `pValue`, `padjust`; MAE `pvalue`, `padj` |
| `p_value_gene`, `padj_gene` | FRASER `pValueGene`, `padjustGene` |
| `junction_counts`, `junction_total_counts` | FRASER `counts`, `totalCounts`: the reads of the one junction the row reports |
| `gene_split_reads` | Computed by skill 8 from the split-read counts of the FRASER dataset the run saves. Not a column of a DROP table |
| `raw_counts`, `norm_counts` | OUTRIDER `rawcounts`, `normcounts` |
| `ref_count`, `alt_count` | MAE `refCount`, `altCount` |

The schema's `x-source` says the same per column, and a test compares every DROP column named there with the header lines of the real tables, which the test carries.

**Who decides what is called.** Skill 8 does, from its own defaults, and every row records them: `padj_used` says which adjusted p-value the call was made on (`padj`, the row's own test, or `padj_gene`, FRASER's gene-level test), `padj_cutoff` the cut-off, and `effect_cutoff` the cut-off on the absolute `effect_size`, if one was applied. `is_outlier` is true exactly when those are met, and `contract_io` refuses a row where it is not. DROP's own flags are never copied. The reason is in the test-profile run on this machine: OUTRIDER's table marks every gene of every sample `aberrant`, each with an adjusted p-value of 1, because the profile runs with `ae_padj_cutoff` 1 and `ae_z_score_cutoff` 0. A writer that copied the flag would have handed skill 9 a "called outlier" for every gene. A quoted line now shows the cut-offs it was called by.

A cut-off has to exclude something: `padj_cutoff` is below 1 and `effect_cutoff`, where one is applied, is above 0. The profile's own values, 1 and 0, are refused, and with them a whole file written at those values. Which cut-offs are right is skill 8's default, and no contract holds the numbers.

**Whose sample.** `sample_role` says whose sample a row is: `proband`, `relative`, or `other` for a sample with no role in a case. This is how skill 9 knows the proband's RNA sample without reading another skill's files. It is a column of `outliers.tsv`, not a field of the evidence row or an argument of skill 9, for two reasons. Skill 8 is the one skill that holds the sample table and is told which samples belong to the case; DROP's own tables hold every sample of the cohort, and skill 8 exports the case's samples only. And the line an evidence row quotes then shows by itself that it is the proband's.

**Which gene.** DROP names genes by Ensembl identifier with a version and a suffix (OUTRIDER, `ENSG00000215458.8_5`) or by symbol only (FRASER and MAE). `gene_id` is the Ensembl identifier cut at the first dot, or the HGNC identifier where skill 8 can map it. For FRASER and MAE skill 8 maps the symbol through the annotation the run used; the run writes that mapping as a table. A row whose name could not be mapped has `gene_mapped` false, no `gene_id` and the name in `gene_symbol`. An evidence row is keyed as `candidates.tsv` is, usually by HGNC identifier; `check_file_sources` matches it to an outlier line by that identifier or, where the outlier line has only an Ensembl identifier, through `ensembl_gene_id` on the candidate's line, which the row then cites as well. One test can carry several names: MAE writes further gene names in `other_names` (`SLC5A3,AP000317.2`; a site MAE flags under `U2AF1L5` has `U2AF1` there), and FRASER reports one junction under several genes (164 sample and junction pairs of the test run; `results_per_junction.tsv` joins such names as `AF127577.4;NRIP1`). `other_gene_names` carries them, and the guard on evidence against reads them.

**Read counts.** A splicing row carries `junction_counts` and `junction_total_counts`, an expression row `raw_counts` and `norm_counts` (OUTRIDER), an allelic row `ref_count` and `alt_count`. DROP reports no TPM, so the "patient TPMs" that `PLAN.md` 5 lists for skill 9 do not exist; OUTRIDER's normalised count is what there is.

**The junction counts are not the gene's coverage.** The FRASER vignette ("Interpreting the results table") defines them: "counts, totalCounts: the count (k) and total count (n) of the splice junction or site for the sample where it is detected as aberrant", and "meanTotalCounts: the mean total count (n) of reads mapping to the same donor or acceptor site as this junction". DROP builds `results_gene_all.tsv` with `results(fds, psiType=psiTypes, aggregate=TRUE, collapse=FALSE, all=TRUE)` and writes it before filtering. No source read so far says which junction a gene's row reports. In the test run the table has one row per sample and gene, all of type `jaccard`; 558 of its 1320 rows have counts of 0 and 0 and still carry p-values. For sample HG00106, NRIP1's reported junction has 0 of 0 reads while OUTRIDER counts 109 reads for the gene, and U2AF1's has 197 of 585. The reads of the reported junction are therefore neither the gene's coverage nor the coverage at the variant. The two statements about FRASER and DROP are from the master branches of their repositories, not from the versions nf-core/drop 1.0.0 pins, and were established by the coordinator of this build.

`gene_split_reads` is the gene-level statistic: the split reads of the sample over the gene's junctions, which skill 8 computes from the FRASER dataset the run saves. It is not a DROP column; the column is empty until skill 8 fills it, and how it is computed on real data is a promotion criterion of `outliers`. The schema marks each read-support column with its scope (`x-read-support`: `gene` or `junction`), and a row of evidence against must be supported at gene level.

What skill 9 writes, and what `check_file_sources` confirms from the quoted lines:

| Row | Must cite | And |
|---|---|---|
| Positive: a called outlier fits the candidate variant | For each called-outlier tag of the row, a line of the proband's sample, the row's gene, `is_outlier` true, of the kind that tag names. A row with two such tags cites a line for each | The line's case and build are the row's; the row's `call_cutoffs` entry for the tag holds that line's `padj_used`, `padj_cutoff`, `effect_metric` and `effect_cutoff` |
| Negative: expressed, splice effect predicted, splicing tested with enough reads, nothing called | A **splicing** line of the proband's sample, the row's gene by identifier, `is_outlier` false; and the variant's line of `candidates.tsv` | The line meets every cut-off the row records in `read_support`, at least one of them on `gene_split_reads`; the variant's `spliceai_score` is at least the cut-off in `splice_cutoff`; the table holds no called outlier of the proband in that gene, under its identifier, its symbol or a name in `other_gene_names` |
| Not assessable: gene not expressed in blood, not in the tested set, or tested with read support below skill 9's cut-off | Nothing is required; the examples cite the `blood_expression.tsv` line, and for the under-covered gene its splicing line of the outlier table | `assessable` is false and the value 0, whatever was or was not predicted for the variant |

Evidence against is the narrow case of `PLAN.md` 7.2: "only if the gene is well covered in blood and the variant was predicted to disrupt splicing". Each part has its check:

- **Splicing was tested.** An expression or allelic line that was not called says nothing about splicing and supports no negative row. Neither does a line that is not mapped to an identifier.
- **Well covered.** The row records each statistic it compared, its scope and the cut-off it applied, and one cited line must meet them all. At least one entry is at gene level, which today means `gene_split_reads`. Entries on the junction columns may be added and never suffice: the reads of the one reported junction do not show that the gene is covered. A line with no gene-level count supports no evidence against. A cut-off of zero is refused, because it is no requirement.
- **Predicted to disrupt splicing.** The row records the splice score it compared and the cut-off it applied (`splice_cutoff`), and the variant's line of `candidates.tsv` must carry that score at or above the cut-off. A score of 0, an empty score or a score below the cut-off refuses the row. An empty `spliceai_score` means the variant was not scored. It never means that no effect was predicted, and a rationale must not say so.
- **One variant.** An RNA row is about one variant: it names at most one, and a counted row exactly one. The splice check is made for that variant, and the join applies the row to the base rows that rest on that variant and to no other. A candidate with two variants has one RNA row for each (FAKE2 in the examples). A row that named two could pass the splice check through one and reach the base through the other.

The cut-offs are defaults of skill 9, and no contract holds their values; the row records what was applied. The integrator reads the row and `candidates.tsv`: it checks the splice score again with `check_splice_prediction`, and it holds a floor of its own for each recorded cut-off, as named defaults of skill 10, so that a row written with a cut-off too low to mean anything is not counted. The examples use 100 split reads, 20 junction reads and a score of 0.5; these are illustrations.

**Below the coverage cut-off, where nothing was called, the row is not assessable.** A gene whose splicing test has less read support than skill 9's cut-off, and in which no outlier was called, cannot be judged from blood RNA. Skill 9 writes `assessable` false with the reason, never a row with value 0 that reads as "looked, nothing found", and never evidence against: not assessable is never negative (`PLAN.md` 7.4). FAKE-CLONE.4 in the examples has 9 split reads over the gene against the example cut-off of 100, and its variant has an empty `spliceai_score`; its row is not assessable and cites the splicing line. The read-support cut-off limits evidence against only. A called outlier is evidence for, whatever the read support: loss of expression leaves few split reads by its nature (FAKE6 in the example table is a called expression outlier with `raw_counts` of 2). Skill 9 therefore looks for a called line of the gene first and applies the coverage cut-off only where there is none; that order is checked at skill 9's gate.

**Evidence for records how it was called.** The contract refuses only a p-value cut-off of exactly 1 and an effect cut-off of exactly 0, and the integrator holds neither the outlier table nor its schema. A positive row therefore copies the cut-offs of each call it rests on into `call_cutoffs`: which adjusted p-value was used (`p_statistic`), its cut-off (`p_at_most`), the name of the effect statistic (`effect_statistic`) and its cut-off (`effect_at_least`, null where none was applied). `_outliers_support` refuses the row unless the entry equals the cited line's `padj_used`, `padj_cutoff`, `effect_metric` and `effect_cutoff`. Skill 10 holds a ceiling of its own for `p_at_most` and a floor for `effect_at_least`, per statistic, as named defaults, exactly as it holds floors for evidence against. A table called at a p-value cut-off of 0.99 is a valid file, and every positive row written from it shows 0.99 to the integrator. The example row shows 0.1 and 0.3, which are illustrations.

One limit stays. The junction nearest the variant may not be among those FRASER tested or reported, so a gene with many split reads can still be untested at the variant. Checking that a tested junction lies near the variant is skill 9's duty, from the positions on the outlier lines; no contract field proves it.

A header-only `outliers.tsv` is a valid file that says nothing was tested. No row can quote it, so no RNA row can be non-zero. The same holds for a DROP run without the splicing module, a gene FRASER filtered out, a missing proband sample, or another case's table: no fitting line, no evidence, and never evidence against.

### Joining evidence to the base

`join_evidence_to_base` applies these rules, and says for each evidence row which base rows it joined or which rule left none:

1. **One build.** Mixed builds within either file, or between them, are refused.
2. **Same case.** `case_id` equal, null and `""` being the same. A row made outside a case joins a base made outside a case.
3. **Same gene.** `gene_id` equal. A base row without `gene_id` joins nothing.
4. **Same mode.** `moi` equal, or `ANY` on either side. Evidence gathered for any mode applies to every mode of the gene. A base scored without modes (`ANY`) takes evidence of any mode. Evidence for `AD` does not apply to the gene's `AR` row.
5. **Variants.** A row with `variant_keys` applies to a base row that shares at least one of them, and only the shared keys are joined; the ACMG and ClinVar entries are read at their positions. A row about a variant that is not among the base row's contributing variants is not applied to it. A row without `variant_keys` is gene-level and applies to every base row that passed rules 2 to 4. An RNA row names one variant, so it applies exactly to the base rows that rest on that variant; a property test holds the join to this.

A row that joins nothing (`other_case`, `no_base_row_for_gene`, `no_base_row_for_mode`, `variant_not_in_base_row`) is reported and not scored. The usual reason is a hand-written candidate that did not pass Exomiser's filters (`PLAN.md` 7.1: "Only genes that pass Exomiser's variant filters are scored").

### Walk-through: can the integrator decide `PLAN.md` 7.1 to 7.4?

| 7.3: already in the base | What the integrator reads | Decision it can make |
|---|---|---|
| ClinVar assertion for the same variant (PP5, BP6, whitelist) | Row: line `same_variant` and its one tag | Nothing to decide for the label: a `clinvar_assertion` row has value 0 by contract, whether or not Exomiser assigned PP5 or BP6. Rows tagged `published_patient_same_variant` or `functional_assay_same_variant` are separate rows, cite a publication or an assay record, and count. The base row's `acmg_evidence`, `clinvar_whitelist`, `clinvar_interpretation` and `clinvar_star_rating` say for the report what Exomiser did with the label |
| Same amino-acid change, residue or hot spot from ClinVar (PS1, PM5, PM1) | Row: line `similar_variants`, its kind tag and its status tag. Base: PS1, PM5, PM1 in `acmg_evidence` of the joined variant (`variant_facts`) | Zero a row tagged `similar_variant_in_clinvar`. Zero a row, whatever its status tag, when the base holds PS1, PM5 or PM1 for one of the row's joined variants: the base's own criteria overrule the producer's tag. Count the others. The kind tag gives the cap: moderate for the first three kinds, supporting for cluster, domain and paralogue |
| Known human gene-phenotype match (human score, PP4) | Row: line `same_gene_other_patients`; each source's `published`. Base: `human_pheno_score`, PP4, `phenotype_data_date`, `hiphive_sources` | Count a row whose every source is newer than the release: `certainly_before(phenotype_data_date, published)`. Count every row of a gene for which the base took no human data: `base_took_human_data` is false when the row has no human score above 0 and either no disease, or a `hiphive_sources` that names sources without `human`. An empty `hiphive_sources` is Exomiser's default, all four. Zero the others |
| Mouse and zebrafish models (hiPHIVE mouse and fish) | Row: line `model_organism` and its tags; `published`. Base: `mouse_pheno_score`, `fish_pheno_score`, `phenotype_data_date`, `hiphive_sources` | Count rows tagged `other_model_organism`, `cell_model` or `rescue_experiment`. A row tagged `mouse_model` or `zebrafish_model` counts when every source is newer than the release, or when `hiphive_sources` names sources and that species is not among them (an empty list is all four) |
| Interactome proximity (hiPHIVE protein-interaction score) | Row: line `gene_function` and its tags. Base: `ppi_score`, `hiphive_sources` | Zero rows whose only tag is `interactome_proximity`; count `direct_function` and `direct_interaction` |
| SpliceAI and missense predictors (variant score, PP3, BP4) | Row: modality `rna` and its tags | Nothing to decide: a row whose only tag is `splice_prediction` has value 0 by contract. A counted RNA row has an observed tag and quotes the outlier table |

### Decisions for the integrator's first gate

Skill 10 is built first, and `PLAN.md` 7.4 requires its property tests at level 1. These points are therefore settled here, for gate 1, and not left to stage 2. Where `PLAN.md` 7 defines the rule, the rule is quoted. Where it does not, the point is a named default of skill 10 with a property test; no number is in a contract.

| Point | What `PLAN.md` 7 says | Decision for gate 1 |
|---|---|---|
| Monotonicity | 7.4: "more supporting evidence never lowers a score" | Stated over rows: adding a row with a positive value to a case's evidence never lowers the score of that row's gene, whatever the other rows. A row is the unit because a row is one independent item. Adding a source to an existing row changes that row; an older source can show that the item was already in the base and zero it, which is a correction and not more evidence |
| Order independence | 7.4 | The score does not depend on the order of rows in `evidence.jsonl`, of rows in `base_scores.tsv`, or of sources in a row |
| Combining lines | 7.1: `D_modality` is the "sum over its lines of ln(tier odds) x value, clipped to the modality cap", and the three modalities together are clipped at ln 350. 7.2 gives each line's caps and the two literature caps | As written |
| Combining rows within a line | Not defined. 7.2 gives the line's cap and, for lines 1 and 3, the cap by number of independent items (line 1: "Moderate; strong with two independent lines"; line 3: "Moderate with two unrelated families; supporting with one") | A default of skill 10, with property tests: the line's term never exceeds the line's cap for the number of counted rows; it never falls when a counted positive row is added; it does not depend on row order; a row with value 0 changes nothing |
| A base of 0 or 1 | Not defined; `logit` has no value there, and Exomiser writes both | A base above 0 and below 1 is used as it is: skill 10 takes its logit and moves nothing, however close the base is to an end (the JSON holds bases down to 1.3e-07). A base of exactly 0 or 1 gets a logit by a named default of skill 10 (`base_bounds.margin_log_odds`): that many log odds below the logit of the smallest base above 0 that a double holds, or above the logit of the largest base below 1. An end value so stays beyond every other base, and no evidence brings it back among them; that is the limit of the formula of 7.1 for such a base. Genes are ranked on the logit of the score, so scores that print alike near 0 or 1 keep their order. Property tests: the logit is finite for every base from 0 to 1; a base inside 0 and 1 is never changed; the order of bases is kept strictly, also below 0.0001 and above 0.9999. Known answer: a base of 1.3e-07 with one strong line gives 2.43e-06. The contract carries Exomiser's value unchanged, so a base its writer rounded to 0 or 1 is read as exactly 0 or 1 |
| Line 2 and the base's own criteria | 7.3: "Line 2 counts only similar variants that ClinVar lacks", decided "from each row's `basis` tags, the sub-scores and assigned criteria in `base_scores.tsv`" | As in the walk-through: the status tag, and PS1, PM5 or PM1 on the joined variant |
| A new report in a gene the base already knows | 7.3: "a report or model published after the data release counts as new" | The plan's rule, by date. Such a row counts in full even where the base already has a high human phenotype score and PP4 for the gene (FGFR2 in the smoke run: human score 0.86 and PP4), which may count one relationship twice. Skill 10 applies no discount at gate 1; 7.1 keeps the weights as priors until stage 2, and this is one of them to calibrate there. The files give a stricter rule what it would need: `human_pheno_score`, PP4, `disease_ids` |
| A source with no date, or a reduced one | 7.3 calls the date rule "an approximation" | No date cannot show that a source is new. A reduced date is compared by its first day (`date_floor`). Both lean towards "already in the base" |
| An older report in a gene the base holds nothing human for | 7.3: line 3 counts "only reports that Exomiser's data release lacks" | A report older than the release is zeroed as already in the base only when the base took human data for that gene: the row has a `human_pheno_score` above 0; or it has a disease in `disease_ids` and the run used the human source. The run used it when `hiphive_sources` lists `human`, and when the list is empty, which is Exomiser's default, all four sources ("What the real Exomiser output showed"). `base_took_human_data` is that whole test. A human score above 0 is never argued away by the list, because a wrong "no" counts one report twice. A row whose list names sources without `human` and whose human score is above 0 contradicts itself; `_check_base_scores` refuses it, as it refuses any sub-score above 0 for a source the list leaves out. An empty list cannot say that hiPHIVE was not run at all; such a base row with a disease reads as "took human data", which zeroes an older report and never counts one twice. Otherwise the report counts. Known answers in the examples, with a test: FAKE3 has one family reported in 2019, a human score of 0 and no disease, and its row counts; FAKE1 has a report of 2019, a human score above 0 and a disease, and its row is zeroed |
| The cut-offs a row of evidence against records | 7.2: "only if the gene is well covered in blood and the variant was predicted to disrupt splicing" | Skill 10 checks `splice_cutoff` against `candidates.tsv` again (`check_splice_prediction`) and applies its own floor to each cut-off in `read_support`, keyed by statistic and scope (`gene` or `junction`), and to `splice_cutoff`. The floors are named defaults of skill 10. A row below a floor is reported and not counted against the gene |
| The cut-offs a positive RNA row records | 7.2 gives the RNA line its cap; it does not say how an outlier is called | Skill 10 applies its own ceiling to `p_at_most` and its own floor to `effect_at_least` of every entry of `call_cutoffs`, keyed by the kind of call (`tag`) and the statistic named in `p_statistic` and `effect_statistic`. They are named defaults of skill 10. A row above the ceiling or below the floor is reported and not counted for the gene. An entry with no effect cut-off (`effect_at_least` null) is treated as below every floor, unless skill 10's defaults name that statistic as one that needs none. Where `effect_statistic` is null as well, that exemption has no name to key on: the entry is below every floor, reported and not counted, unless skill 10's gate decides an exemption keyed on what the entry does name, its `tag` and `p_statistic`. Skill 10's gate decided (6 December 2026): the exemption holds for expression calls on `zScore` and `l2fc` only, because nf-core/drop applies no effect cut-off to expression outliers by default; a splicing or allelic entry without an effect cut-off is not counted |
| A statistic skill 10 has no default for | Not defined | A read-support statistic (`read_support`), a splice score (`splice_cutoff`) or a call statistic (`call_cutoffs`) for which skill 10's defaults hold no floor or ceiling is reported and not counted. A new or renamed statistic therefore never counts by default; it counts once skill 10's defaults name it |
| Evidence about one variant | 7.3 decides overlap per variant ("assigned criteria") | Property: evidence about one variant never moves a base row that rests on another. For RNA rows the contract gives one variant per row and the join does the rest; skill 10 tests that adding, removing or changing a row about variant A leaves every base row that does not hold A unchanged. One exception, a correction and not evidence carried across: an RNA row for a gene voids every RNA row against that gene citing the same outlier table (by checksum), whatever variant or mode each names, because the contract allows a row against only when that table holds no called outlier of the proband in the gene. The voided row against is reported, both rows name each other, and the run warns. The other variant's base row returns to what it was without the row against; it never receives the row for |
| One observation, several rows | 7.2 caps the RNA line; 6.2: one row is one independent item | With one variant per RNA row, a gene-level observation is written once per variant and can join one compound-heterozygous base row twice. That holds for evidence against as for evidence for: one not-called splicing line of a gene with two splice-predicted variants gives two negative rows. Counted RNA rows of one case (value not 0) that share a cited line of the outlier table are one observation; a line is the same when the sources agree in `id`, `sha256` and `quote`. Skill 10 decides from the rows alone. For each base row and each sign, it counts the heaviest group of joined rows in which no two cite the same outlier line, a row weighing its tier weight times its absolute value, capped at the row cap; every other row that shares a line with a counted one is reported as covered by it and adds nothing. Rows that share a line but differ in `value` or `tier` are not refused: the heavier is counted. The search is exhaustive up to a named number of rows (skill 10's defaults) and greedy above it, with a warning, because the greedy route is not monotone. This replaces the rule agreed for the first gate, under which a set of rows sharing lines had to agree in its lines, `value` and `tier` or count not at all: refusing a set whose rows disagree let one more row lower a score, against "more evidence in one direction never moves the result the other way" (decided at skill 10's final review, 6 December 2026). Property: duplicating an RNA row under the candidate's other variant never changes a base row's score, up or down. Two consequences for skill 9: an observation at one variant (a splicing outlier next to it) and an observation of the whole gene (an expression outlier) go into separate rows, so that the gene-level one can be repeated per variant with the same lines; and a row with value 0 is outside the rule, so the not-assessable row of a candidate's other variant may cite a line a counted row cites. This is a gate rule of skill 10 and not a cross-row rule of `outliers`: skill 10 is the one skill that holds every row of a case and decides what is counted, and it needs no outlier table for it |
| A gap | 7.4: "missing input never yields a confident result" | Skill 10 runs `missing_evidence` on its inputs and reports each gap with the gene; a gap is never scored as a zero row. Skill 10 also reports, with their reasons, a mode of the base with no candidate row (`no_candidate_row_for_mode`) and a variant of a base row that the gene's candidate rows do not name (`no_candidate_row_for_variant`); a gene ranked on such a mode is never shown as complete |

The other rules:

- **7.1.** `base` is `combined_score` of the row for the gene and mode. The gene's score is its best mode, which is why rows are per mode.
- **7.2.** Caps are the integrator's. The line of a row and its kind tags say which cap applies. The schema holds the one part of the table that is not a number: which lines can count against at all.
- **7.4, not assessable is never negative.** Enforced by the schema.
- **7.4, phenotype-specific.** The producer's duty; the number of papers is not a field.
- **7.4, must review.** `must_review.tsv`, when there is one. Without the file the integrator's report says that no statement was made; it does not say "nothing to review".
- **7.4, GENMOD.** `genmod_rank_score` in `base_scores.tsv`.
- **7.4, gene labels.** Below.

### Gene labels

`PLAN.md` 7.4 labels each ranked gene "known disease gene, known gene with a new phenotype, or novel candidate". Sub-scores cannot tell these apart: in the smoke run ZP3 (which has OMIM:617712) and BTBD9 (which has no disease) both have a human phenotype score of 0 and an OMIM score of 1. Exomiser's JSON does tell them apart: `priorityResults.OMIM_PRIORITY.associatedDiseases` lists each disease with `diseaseId` (OMIM and Orphanet identifiers) and `diseaseType` (`DISEASE`, `NON_DISEASE`, `SUSCEPTIBILITY`, `UNCONFIRMED`, `CNV`), and 85 of the 249 genes have at least one.

`base_scores.tsv` carries the identifiers and types, per gene, and `disease_lookup`, which is true when the OMIM prioritiser ran (the key `OMIM_PRIORITY` is present for every gene when it did, with or without diseases). The integrator can then say:

| Label | From |
|---|---|
| Novel candidate | `disease_lookup` true and no disease of a type the integrator counts |
| Known disease gene | A disease, and a phenotype match by the integrator's rule on `human_pheno_score` or PP4 |
| Known gene with a new phenotype | A disease, and no such match |
| No label | `disease_lookup` false |

Which disease types count, and what is a match, are the integrator's defaults.

## What the real Exomiser output showed

Read from three runs of Exomiser 15.1.0 with data 2512 on this machine (hg19): the bundled Pfeiffer example as a single sample, the bundled family example with its PED, and the bundled POMP example without REMM. A check outside the repository filled `base_scores.tsv` and `candidates.tsv` from each (264 and 302 rows, 10 and 12, 4 and 5) and all validated.

| The plan expects | The output has |
|---|---|
| The data release in the output, and its date (5.2, 7.3) | Neither `genes.tsv`, `variants.tsv` nor the JSON names the release. It is in the log (`exomiser.phenotype.data-version: 2512`, and one line each for the genome and ClinVar data), and it is a label, not a date. The contract therefore carries three release labels and two dates; skill 3 takes the labels from the log or its own configuration and the dates from its defaults file, with their source |
| ACMG criteria per gene and mode (5.2) | Criteria are per variant, in `variants.tsv` (`EXOMISER_ACMG_EVIDENCE`, comma-separated, `PP3_Strong` style) and in the JSON. The contract keeps them per variant, aligned with `variant_keys`, because 7.3 asks about "the same variant" |
| HGNC identifier | Not in either TSV; in the JSON (`geneIdentifier.hgncId`), and absent there for a few genes, which have `ensemblId` |
| Sub-scores per inheritance mode | `HUMAN_PHENO_SCORE`, `MOUSE_PHENO_SCORE`, `FISH_PHENO_SCORE`, `WALKER_SCORE` and `PHIVE_ALL_SPECIES_SCORE` are per gene, repeated on each mode's row. Only the combined, phenotype, variant and OMIM scores and the p-value differ by mode |
| The combined score as `base` | `genes.tsv` rounds to four decimals: 123 of 264 rows read `0.0000` there. The JSON is not rounded (smallest value 1.3e-07) and leaves out a key whose value is 0 |
| Which hiPHIVE sources were used | Not in the result files. It is in the analysis file (`hiPhivePrioritiser: { runParams: ... }`, all four when empty) and in the log: an empty step logs `HiPhiveOptions{..., runPpi=true, runHuman=true, runMouse=true, runFish=true}`. Carried as `hiphive_sources`, where an empty list is that default, all four. A sub-score of 0 means "no match" only for a source that was used: of three runs on the Pfeiffer example with the same input and steps and different `runParams`, the one with `'human'` has `MOUSE_PHENO_SCORE`, `FISH_PHENO_SCORE` and `WALKER_SCORE` at 0 on all 19,742 rows of `genes.tsv`, the one with `'mouse,fish,ppi'` has `HUMAN_PHENO_SCORE` at 0 on all of them, and the one with an empty step has 3,499, 10,329, 2,546 and 11,965 rows above 0 in the four columns. `_check_base_scores` therefore refuses a sub-score above 0 for a source that a non-empty list leaves out |
| What the gene labels need (7.4) | Not in either TSV; in the JSON under the OMIM prioritiser |
| The ClinVar record of a variant | `CLINVAR_VARIATION_ID`, `CLINVAR_PRIMARY_INTERPRETATION` and `CLINVAR_STAR_RATING` in `variants.tsv`; `NOT_PROVIDED`, 0 stars and an empty identifier where ClinVar has none. COL4A1's variant is `CONFLICTING_PATHOGENICITY_INTERPRETATIONS` with one star, no PP5 and not whitelisted: the case that shows why the label must never count on line 1 |
| Splice prediction | One number per variant: `SPLICE_AI=<score>` in `ALL_PATH`, present for some variants only. No per-site scores or positions |
| Proband genotype | `GENOTYPE` is the proband's alone in a single-sample run and every sample's, colon-joined in VCF order, in a family run (`0/0:0/0:0/1:0/0`, `./.:0/1:1/1:0/1`); the sample names are not in the TSV. Phased genotypes use `|` (`1|0` in the POMP run) |
| A structural variant and a mitochondrial variant | Seen on 6 December 2026 in a run the main session made: the bundled `Pfeiffer.vcf` (hg19) with a symbolic deletion and a record on `MT` appended. `ID` is `10-123300000-123310000-N-<DEL>_AD` (and `_AR`) and `MT-3460-G-A_MT`; `CONTIG`, `START`, `END`, `REF`, `ALT` are `10`, `123300000`, `123310000`, `N`, `<DEL>` and `MT`, `3460`, `3460`, `G`, `A`; `MOI` is `MT` for the second. The log counts "1 structural variants". See "Variant key" |

**Skill 3 keeps the `inheritanceFilter` step.** Exomiser 15.1.0 writes no rows to `variants.tsv` or `genes.tsv` when an analysis runs neither `inheritanceFilter` nor `omimPrioritiser`. Four analyses of one VCF on 6 December 2026 show it: the bundled Pfeiffer example with a symbolic deletion and an `MT` record appended, hg19, data release 2512, the analyses alike except the steps that follow `failedVariantFilter` and `hiPhivePrioritiser`.

| Further steps | Rows of `variants.tsv` | Rows of `genes.tsv` |
|---|---|---|
| none | 0 | 0 |
| `inheritanceFilter` | 59,310 | 19,742 |
| `omimPrioritiser` | 59,267 | 19,732 |
| `inheritanceFilter`, `omimPrioritiser` | 59,310 | 19,742 |

The log of the first says "Analysed sample manuel with 12453 genes containing 37377 filtered variants", so its tables are header-only although variants were analysed. Either step brings the rows back. With `omimPrioritiser` alone the table lacks the 43 variant rows and 10 gene rows whose `MOI` is `ANY` and has the same number of rows per other mode; with `inheritanceFilter` alone it is as long as with both. The main session ran the first and the last analysis. The two in between were run for the sixth revision, because the first pair differs in two steps and does not say which one matters: it is not the inheritance filter alone. `GeneScoreRanker` of Exomiser 15.1.0, which `TsvVariantResultsWriter` takes its rows from, fits the empty table: a gene that has variants and no score under a compatible mode gets no ranked entry (read through a summary of the source, not line by line). Why the OMIM step also gives genes their modes was not read in the source. The five other header-only tables of that day belong to runs on GRCh38 inputs whose logs say "0 filtered variants"; they do not bear on this. So two things hold for skill 3: it keeps the inheritance filter in every analysis it writes, since that is the step that gives the full table, and it treats a header-only `variants.tsv` from a VCF that has records as a failed run to look into, never as "no candidates".

## What the real DROP output showed

Read from the `test` profile of nf-core/drop 1.0.0 on this machine (DROP's chr21 demo data, hg19, GENCODE v29; 134 tasks; the expression, splicing and allelic modules ran). A check outside the repository filled `outliers.tsv` for one sample from the three tables below (155 expression, 165 splicing and 25 allelic rows) and it validated; every gene name mapped to one identifier through the run's own mapping table.

| The first draft assumed | The output has |
|---|---|
| Text tables hold significant results only, so the tested set needs the R objects | Splicing: `results_gene_all.tsv` has one row per gene and sample (1320 rows, 8 samples by 165 genes), rows with an adjusted p-value of 1 included; `results.tsv` has 207. Allelic: `MAE_results_all_v29.tsv.gz` has every tested site (66 rows). Expression: `OUTRIDER_results.tsv` has 1240 rows, 8 samples by 155 genes, every one `aberrant` TRUE, because the profile's cut-offs let everything through. The table is the aberrant rows only, so at default cut-offs it will not hold the tested set; the full table is `OUTRIDER_results_all.Rds`, which skill 8 has to export. No run at default cut-offs has been seen here |
| The tool's flag is the call | Every OUTRIDER row is `aberrant` TRUE with `padjust` 1. The flag depends on the run's cut-offs (`ae_padj_cutoff`, `ae_z_score_cutoff`, `as_padj_cutoff`, `as_delta_psi_cutoff`, `mae_padj_cutoff`, `mae_allelic_ratio_cutoff` in the run's parameter file) |
| One p-value and one adjusted p-value per row | FRASER has two levels: `pValue` and `padjust` for the junction, `pValueGene` and `padjustGene` for the gene |
| A gene identifier | OUTRIDER: `geneID` with version and suffix, and `hgncSymbol`. FRASER: `hgncSymbol` only. MAE: `gene_name` only. The run writes a mapping table from the annotation (gene identifier and name; 805 names here, each with one identifier) |
| The sample's expression level, in some unit | OUTRIDER `rawcounts` and `normcounts`. No TPM anywhere |
| Read support of a junction | FRASER `counts` and `totalCounts`, for the one junction a row reports. `psiValue` and `deltaPsi` are empty for 558 of the 1320 gene-level rows, and the same number of rows have counts of 0 and 0. See "The junction counts are not the gene's coverage" |
| One name per test | MAE `other_names` holds further gene names, comma-separated. FRASER reports one junction under several genes |
| Contigs and sample column | `chr21`; `sampleID` in OUTRIDER and FRASER, `ID` in MAE |

## What the real raredisease output showed

Read from the `test` profile of nf-core/raredisease 4.0.0 on this machine (public test data; one family of three samples; a reference of eight contigs; 719 tasks, none failed). The profile skips `germlinecnvcaller`, `ngsbits` and `smncopynumbercaller`. A check outside the repository wrote a manifest over the pipeline's PED file and nine of its VCFs, and `check_variant_calls` accepted it; `genmod_rank_score` read a number for the family from every record of the ranked research files.

| The contracts assumed | The output has |
|---|---|
| One annotated VCF per variant class | Two for each ranked class: `<case>_snv_ranked_clinical.vcf.gz` and `<case>_snv_ranked_research.vcf.gz`, and the same for `sv` and `mt`, and for mobile elements (`<case>_me_pli_clinical.vcf.gz`, `_research`). The clinical small-variant, structural and mobile-element files held no record (the research files 602, 35 and 11); the mitochondrial ones held 16 and 19. The manifest's `selection` says which is which |
| A VCF header as the manifest requires | Every file: `##fileformat=VCFv4.2`, or `VCFv4.1` for the repeat VCF; contigs with the `chr` prefix (`chr1`, `chr7`, `chrX` and five more, the mitochondrion as `chrM`); `FORMAT` `GT`; the three samples of the PED file as columns; no record with more than one ALT |
| A filter column of `PASS` | In the small-variant files `FILTER` is `.` on 601 of 602 records and `MONOALLELIC` on one. A reader that keeps `PASS` only keeps nothing |
| INFO fields on every record | A header declares more than the records carry: `CSQ` is on 33 of the 35 structural records, `GeneticModels` on 94 of the 602 small-variant records. The empty clinical small-variant file does not declare `RankScore` at all |
| `RankScore` is a number | GENMOD 3.10.2 declares it `Number=.`, `Type=String`, "The rank score for this variant in this family. family_id:rank_score.", and writes `amusingmarmoset:-20.0`. `RankScoreMinMax` gives the range, `-29.0:29.0` for small variants and `-17.0:23.0` for structural ones. `RankResult` holds the parts of the score and `GeneticModels` the genetic models GENMOD lists for the variant, both as text with the family's name in front. The Stranger repeat VCF has its own `RankScore`, `1:10`, on nine of its ten records |
| A PED file without a header | `pedigree/<case>.ped` starts with `#family_id`, then `sample_id`, `father`, `mother`, `sex`, `phenotype`, tab-separated; a comment line for `pedigree/1.0`, which reads the file as it is |
| A sex check | None. peddy wrote `ped_check.csv`, `het_check.csv` and its own PED file, and no `sex_check` file; ngsbits was skipped |
| A contamination estimate | None. The pipeline runs VerifyBamID2 and GATK CalculateContamination only when their reference files are given, and the profile gives none |
| Relatedness per pair | peddy `ped_check.csv`: one row per pair, with `rel`, the pedigree's `pedigree_relatedness` and `pedigree_parents`, and the verdicts `parent_error` and `sample_duplication_error` as True or False. On this small test data peddy flags one parent pair and one duplication; pass and fail are the wrapper's decision |
| Coverage per sample | mosdepth `<sample>_mosdepth.mosdepth.summary.txt`: `chrom`, `length`, `bases`, `mean`, `min`, `max`, one row per contig and a row `total` (mean 43.25 for the proband, 140.27 on `chrM`). Picard CollectWgsMetrics: `MEAN_COVERAGE` and the `PCT_1X` to `PCT_100X` columns |
| Repeat expansions with a class | ExpansionHunter 5.0.0, per sample: `REPID`, `REPCN`, `REPCI`, `LC`, and the filters `PASS` and `LowDepth` (every record is `PASS`). Stranger 0.10.0, per family and ALT allele: `STR_STATUS`, `STR_NORMAL_MAX`, `STR_PATHOLOGIC_MIN`, `InheritanceMode`, `HGNCId`, `Disease`, `Source`, `SourceId`. Every status is `normal`. One locus, `NOP56_CGCCTG`, has no Stranger annotation |
| Mitochondrial deletions as calls | Two outputs. `<sample>_mitochondria_deletions.txt` is one line, `intermediate discordant  0 normal  8139 ratio ppk 0` for the proband: read-pair counts by insert size from `samtools stats`, as the pipeline's module `mt_deletion_script` computes them. MitoSAlt events would be records of the structural VCF with `HF`, the heteroplasmy fraction; there were none ("Total events: 0"), and the two `chrM` records of that file come from CNVnator and TIDDIT |
| SMN1 copy number | Nothing: the caller is skipped |

## Provisional parts

The four contracts at 0.9. For each: what real output has confirmed, what is still unseen, and what has to be seen before it can be promoted. A promotion is a reviewed step of its own; the rule is under "Provisional contracts and releases".

Three criteria hold for every promotion:

- **A rule over several rows or files goes into the contract's own function.** A promotion that adds such a rule (for one: `must-review/0.9` accepts a `call` and a `nothing_reported` row for the same sample and call type) writes it as a `check_...` function of that contract, listed in its `RULES`, as `check_qc` and `check_variant_calls` are. It does not edit `validate_rows` or any other shared rule, which would change every contract.
- **A statistic whose computation changes gets a new name.** Skill 10's floors and ceilings are keyed on the names of statistics that a 0.9 contract defines (`gene_split_reads`, the junction counts, the adjusted p-values, the effect statistics). If a promotion changes how one is computed, the column is renamed and the old name is not used again. Skill 10 has no default for the new name, so rows on it are reported and not counted until its defaults name it; a floor never changes its meaning silently.
- **The examples of other contracts that cite the promoted file are regenerated.** A promotion of `outliers` rewrites the rows of `evidence.jsonl` that cite `outliers.tsv` (their `contract`, checksum and quoted line). That is a patch of `evidence-row`: its `patch` number goes up in the same merge, and neither its schema nor its rules change.

**`outliers/0.9`.**

- Confirmed: every `x-source` that names a DROP column names a column of a file DROP wrote here, and a test checks the names against those files' header lines. The tested set is in the text tables for splicing and allelic tests.
- Still unseen: a run at default cut-offs; the full expression table, which is in `OUTRIDER_results_all.Rds`; FRASER's and MAE's gene names on a full annotation, where one name may have several identifiers; `gene_split_reads` computed from a saved FRASER dataset.
- To promote: a run of nf-core/drop at default cut-offs on real-sized data, from which skill 8 writes `outliers.tsv` with `gene_split_reads` filled and the tested set of all three modules, and the file validates; the computation of `gene_split_reads` is stated with the FRASER and DROP versions it was read from, and the column is renamed if that computation is not the one 0.9 describes (the split reads of the sample summed over every junction of the gene that FRASER counted); every cited line is validated before use, which `_outliers_support` does today; and the run is checked for a call criterion beyond the four values a `call_cutoffs` entry holds (one p-value and its cut-off, one effect statistic and its cut-off), because a third criterion costs a bump of `evidence-row/1.0` ("Known limits").

**`must-review/0.9`.**

- Confirmed: every VCF field an `x-source` names is declared in the header of the ExpansionHunter, Stranger or structural VCF of the run; the three numbers of the mitochondrial screen and how they are computed; a run in which MitoSAlt reported no event.
- Still unseen: any output of `smncopynumbercaller`, so the SMN1 rows have no source; a record that fails its filter; a Stranger status other than `normal`; a MitoSAlt event and a record with `HF`; a mitochondrial screen with a ratio above 0; the release of the repeat catalogue, which the files do not state.
- To promote: a run with `smncopynumbercaller` enabled, and the SMN1 columns named from its output; an expanded repeat and a filtered locus, from real data or from the tools' own test data; skill 2 writes `must_review.tsv` from a run and it validates. What cannot be produced stays listed as unseen in the 1.0 schema's notes.

**`qc/0.9`.**

- Confirmed: relatedness per pair (peddy `ped_check.csv`), heterozygosity and depth per sample (peddy `het_check.csv`), coverage per sample and contig (mosdepth, Picard CollectWgsMetrics); the names of those columns, which a test checks.
- Still unseen: any sex check and any contamination estimate. The test profile produces neither, so its case cannot be `pass`.
- To promote: a run with a sex check (ngsbits enabled, or a peddy run that writes its `sex_check` file) and a contamination estimate (VerifyBamID2 or GATK CalculateContamination, which need their reference files); skill 2 writes `qc.json` from that run with all four kinds of check and it validates. If the project's runs will never have a contamination estimate, the rule for `pass` has to change before promotion, which is a decision for the user.

**`variant-calls/0.9`.**

- Confirmed: the header requirements, on nine real VCFs; the pipeline's PED file; the two selections.
- Still unseen: a whole-genome run (all contigs, `chrY`); a clinical small-variant or structural file with records; `germlinecnvcaller` output; the wrapper that writes the manifest and the INFO fields it declares.
- To promote: skill 2 writes `variant_calls.json` from a run and `check_variant_calls` accepts it; skill 3 runs Exomiser on the file the manifest names and its output passes `base-scores/1.0` and `candidates/1.0`.

Parts of 1.0 contracts that no real output has confirmed yet are listed under "Known limits". Each can be confirmed without a change, or needs a bump of that contract if the output differs.

## Open questions

1. Does Exomiser 15.1.0 accept a Phenopacket 2.0 file? Its source suggests not. If it does, skill 3 needs no version 1 copy.
2. `base_scores.tsv` describes an Exomiser base. `PLAN.md` 5.2 says the integrator can score "any gene list for which someone supplies a base score"; with 1.0 that someone has to fill the Exomiser columns (sub-scores 0, empty per-variant lists, `disease_lookup` false, dates of their own base). A tool-neutral base file would be a new contract.
3. What does nf-core/drop write at default cut-offs? See "Provisional parts".
4. An expression row can pin the atlas slice it was measured in, by checksum, and quote the manifest's cell counts. It cannot quote the measurement itself: the manifest holds no expression value, and skill 7's own table is not a contract file. If the enrichment number has to be checkable from files, skill 7 needs a small output contract of its own, to be decided when skill 7 is designed.
5. `PLAN.md` 6.4, 11.1 and 11.3 do not yet record what the contracts decided: `must_review.tsv`, the integrator's inputs, where the patient's RNA values travel, the per-contract versions, and the release rule below. The plan is the main session's to edit.
6. Will the project's raredisease runs have a sex check and a contamination estimate? `qc/0.9` asks for both before a case can be `pass`, and the test profile produces neither. Skill 2 needs ngsbits or peddy's sex check, and the reference files of VerifyBamID2 or GATK CalculateContamination; or the rule for `pass` changes before `qc` is promoted.
7. Which VCF does skill 3 give Exomiser when the manifest names a clinical and a research file? The contract lets the manifest say which is which and leaves the choice to skill 3's defaults. The small-variant files of the test run have `FILTER` `.` on almost every record, which skill 3 has to allow for.
8. `RankResult` and `GeneticModels` are in the ranked VCFs and in no contract. `PLAN.md` 7.4 asks for the rank score only.

## Known limits

Found in review and left as they are; none blocks a skill.

- `direct_interaction` may name the very partner behind `ppi_score`; the contract cannot tell.
- `hiphive_score` is the maximum over sources, and a mode's `pheno_score` can ignore the human score. The integrator reads the sub-scores, not these.
- The ClinVar status tag of a `similar_variants` row is set against ClinVar on the retrieval date, while the base holds ClinVar as of its release. A similar variant added to ClinVar in between is zeroed although the base lacks it. `clinvar_data_date` is carried for that comparison and no rule uses it yet.
- Breakends (`BND`) have no variant key.
- `qc.json` reaches skill 3 and not the integrator.
- `verified` on a publication source is the producer's statement; only file sources can be checked again from the contract files.
- "One row is one independent item" is the producer's duty. No field lets a reader check that two rows are not the same family.
- A row of `outliers.tsv` that is not mapped to an identifier can hide a called outlier of a candidate gene under a name `candidates.tsv` does not use. The guard on evidence against compares identifiers, the symbol and the names in `other_gene_names`; it cannot see an alias the tool did not write.
- The junction nearest a variant may not be among those FRASER tested or reported. Gene-level read support does not show that splicing was tested at the variant; that check is skill 9's.
- Which junction a gene's row of `results_gene_all.tsv` reports is not stated by any source read so far.
- An expression row's source confirms the slice and the phenotype link, not the enrichment number (open question 4).
- The kinds of RNA observation and of read support are closed lists in 1.0 contracts. `read_support.scope` is `gene` or `junction`, although the limit named above is support at the variant; the three called-outlier tags of `evidence-row/1.0` and `rna_signal.outlier_type` of `truth/1.0` mirror the three kinds of `outliers/0.9`. This is accepted. A third scope or a fourth kind is a new enumeration value: a minor bump of `evidence-row` (1.0 to 1.1), which reopens the skills that carry it (4, 7, 9 and 10), and for a new kind also of `truth` (skill 12, the tests and the benchmark). A promotion of `outliers` that needs neither costs neither.
- An entry of `call_cutoffs` has a closed shape that mirrors how `outliers/0.9` records a call: one adjusted p-value with its cut-off, and one effect statistic with one cut-off on its absolute value. This is accepted. It fits what was read of DROP so far, one p-value and one effect cut-off per module ("What the real DROP output showed"). A call that rests on a third criterion could not be recorded: a field for it is a minor bump of `evidence-row` (1.0 to 1.1), which reopens the skills that carry it (4, 7, 9 and 10), together with the change of `outliers` that adds the column. The promotion of `outliers` checks this on the run at default cut-offs.
- One variant per RNA row means that a gene-level observation of a candidate with two variants is written twice. The contract cannot tell the two rows are one observation except through the lines they both cite; counting it once, by packing the rows so that no line counts twice, is skill 10's gate rule ("Decisions for the integrator's first gate"). No contract function checks it.
- A `public_table` source is checked for the file, the line and the gene. Which column holds the tissue and the value, and whether the table is the release it claims, are not checked; the checksum is what a second reader compares. The name of the database is free text. No GTEx table has been read: the gene tie accepts a symbol, an identifier and a versioned Ensembl identifier, and a GTEx table that names its genes in none of these ways cannot be cited without a bump of `evidence-row`.
- The date rule of line 3 is narrowed for human reports only (`base_took_human_data`). A mouse or zebrafish model older than the release is still zeroed by date alone when that species was among the sources, even where the base's sub-score for it is 0.

Parts of 1.0 contracts that no real output has confirmed yet:

- symbolic variant keys other than a deletion. `<DEL>` and the `MT` contig are confirmed ("Variant key"). Not seen in Exomiser's output: `<INS>`, `<DUP>`, `<INV>`, `<CNV>` and their sub-types, and what it writes for a breakend record. The key's form allows any symbolic allele with a start and an end; if Exomiser writes one of these otherwise, the shared `variant_key` definition changes, and with it every schema that repeats it;
- Exomiser's contig names on GRCh38 input with `chr`-prefixed contigs. The confirming run was hg19 with contigs `10` and `MT`; the GRCh38 runs tried here wrote header-only variant tables;
- where the two data dates of `base_scores.tsv` are read. The example's are made up, with made-up release labels;
- `genmod_rank_score` joined to an Exomiser run: the value's form is confirmed on the ranked VCFs of the raredisease test run, but no Exomiser run on those files has been made, and no VCF with more than one family has been seen;
- `gene_first_disease_report` and the dates of `truth.json` on a real synthetic case, which skill 12 builds.

## Versioning

- Each contract has its own version: in `index.json`, in its schema's `$id` and `x-contract`, in the first line of its TSV file, or in the `contract` field of its JSON document or evidence row. There is no version for the set. Three files are external formats and carry no contract version of their own: the Phenopacket (its own `phenopacketSchemaVersion`), the PED file and the VCFs. For the PED file and the VCFs, the version of `variant_calls.json`, the manifest that travels with them, stands.
- A reader checks the version of the file it reads, and refuses one it does not carry. It does not look at the version of any other contract.
- A contract is its schema and its rules in `contract_io.py` (`RULES`). A change to either that alters what is valid or what a field means bumps that contract's version and gets an entry in `CHANGELOG.md` that says why. A minor bump (1.0 to 1.1) is additive: a new optional field, a new enumeration value. A major bump (1.0 to 2.0) is anything a reader could misread: a removed or renamed field, a changed meaning, a new required field, a tighter rule.
- A change that alters neither validity nor meaning, such as a typo in a description or an added example, is a patch (1.0.1). It does not change the version string in files and does not fail the drift test. "Rules and fingerprints" says how the two are told apart.
- Schemas close their objects (`additionalProperties: false`), so even an additive change needs the readers' copies updated. A bump of either kind reopens every skill that carries that schema, and no other skill: its copy is replaced, its tests rerun, its version raised. The drift test of step 0.6 fails until that is done.
- A shared definition (`gene_id`, `variant_key`, `moi` and the others in `contract_io.SHARED_DEFS`) is repeated in every schema that uses it. Changing one changes each of those contracts.
- A change to a 1.0 contract after a skill that carries it has been released needs the user's agreement first (`CLAUDE.md`, "When to stop and ask").

### Provisional contracts and releases

0.9 means provisional: part of the layout waits for tool output that has not been seen. A promotion either confirms a 0.9 contract or corrects it; in both cases it becomes 1.0, which changes the contract's version string, the first line of its files and the schema copies of the skills that carry it. A promotion never changes another contract: no schema names another contract's version. No contract was promoted when the contracts were frozen; each promotion is a step of its own.

Which skill a 0.9 contract holds back, and which it does not:

| Contract | Carried by | A skill is released only after 1.0 | Released before 1.0, and reopened by the promotion |
|---|---|---|---|
| `outliers/0.9` | 8 writes, 9 reads | 8, 9 | None |
| `must-review/0.9` | 2 and 12 write, 10 reads | 2 | 10, 12 |
| `qc/0.9` | 2 and 12 write, 3 reads | 2, 3 | 12 |
| `variant-calls/0.9` | 2 and 12 write, 3 reads | 2, 3 | 12 |

The rule:

1. A skill whose own real output is what confirms a 0.9 contract (2 and 8), or whose evidence or score rests on a 0.9 input (9 on `outliers.tsv`; 3 on the pipeline's files), is not released before that contract is 1.0. `PLAN.md` 11.1 already makes these four wait for step 0.5.
2. Skill 10 may be released while `must-review/0.9` is provisional. `must_review.tsv` is an optional input of it. The scores of formula 7.1 do not read the file; the must-review block and its rule-based score do. The report says that this block follows a provisional contract, and skill 10's `VALIDATION.md` states that the must-review block is not validated against real output until the promotion.
3. Skill 12 may be released while `qc/0.9`, `variant-calls/0.9` and `must-review/0.9` are provisional. Its 1.0 outputs (Phenopacket, `hpo_terms.tsv`, PED, `truth.json`) are final. Its three 0.9 outputs are checked again when each contract reaches 1.0.
4. A contract is promoted when its criteria under "Provisional parts" are met by real output. The test profile of nf-core/raredisease skips `smncopynumbercaller` and `ngsbits`, so SMN1 rows, a sex check and anything else it does not produce need another run, or stay listed as unseen in the promoted contract's notes; a part that stays unseen is said so in the report of every skill that reads it.
5. Each promotion is reviewed by `final-reviewer` on Fable before it is merged, as a contract change is.
6. When a 0.9 contract reaches 1.0, each released skill in the last column gets a patch release: the schema copy and the module copy replaced, the fixtures regenerated, the tests rerun. If the promotion corrected the layout, the same release carries the code change. The promotion and those patch releases land in one merge, so the working branch never holds a 1.0 contract next to a released skill that still writes 0.9. Until then a released skill reads and writes 0.9 files only, which a reader of 1.0 refuses; the two never mix silently.
7. A patched skill passes gates 1 and 2 again before the merge. For skill 12 that includes its level-2 run.
8. No other skill is reopened by a promotion that confirms the layout. In particular `evidence-row/1.0`, and with it skills 4 and 7, does not change when `outliers` is promoted: its schema names no version or column of the outlier table, and `check_file_sources` reaches the table's rules only through the frozen support-rule call. The example rows that cite the outlier table are regenerated, which is a patch of `evidence-row`. A promotion that corrects a rule or a column reopens every skill that carries the contract, as any bump does.

Rules 4 to 7 were added after the third review. The user agreed to the rule as a whole on 6 December 2026 (`PLAN.md` 11.3).

## Sources

Read on 6 December 2026.

- This machine: three runs of Exomiser 15.1.0 with data 2512 (`genes.tsv`, `variants.tsv`, JSON and log of each) and its bundled `examples/` (PED, phenopackets, analysis files). `.fai` files of both GRCh38 FASTA files.
- [Exomiser 15.1.0](https://github.com/exomiser/Exomiser/tree/15.1.0): `TsvGeneResultsWriter`, `TsvVariantResultsWriter`, `JsonResultsWriter`, `VariantEvaluation`, `SampleGenotype`, `AlleleCall`, `Disease`, `ClinVarData`, `PedFiles`, `AcmgCriterion`, `AcmgClassification`, `PhenopacketSampleConverter`, `job.proto`, `pom.xml`; `docs/result_interpretation.rst`, `docs/acmg_assignment.rst`, `docs/input_files_and_options.rst`, `docs/sv_prioritisation.rst`.
- This machine, run by the main session on 6 December 2026: Exomiser 15.1.0 on the bundled `Pfeiffer.vcf` with a symbolic deletion and an `MT` record appended (`variants.tsv`, `genes.tsv`, the log, and the analysis file); and the logs, analysis files and `variants.tsv` of six further runs in the same folder, all six header-only: the same analysis without `inheritanceFilter` and `omimPrioritiser`, and five runs on GRCh38 inputs whose logs say "0 filtered variants". `GeneScoreRanker` of Exomiser 15.1.0 was read through a summary of its source.
- This machine, run for the sixth revision on 6 December 2026 and kept outside the repository: four more analyses of that VCF with Exomiser 15.1.0, each like the main session's except one setting. Two change `runParams` of the hiPHIVE step, to `'human'` and to `'mouse,fish,ppi'` (`genes.tsv` and the log of each). Two change the steps, to `inheritanceFilter` without `omimPrioritiser` and the reverse (`variants.tsv`, `genes.tsv` and the log of each). The `runParams` syntax is that of the analysis files in the distribution's `examples/` folder.
- [The Human Protein Atlas, version 24.1](https://v24.proteinatlas.org/humanproteome/tissue/data): the download page, and the first lines of `rna_tissue_consensus.tsv` from `rna_tissue_consensus.tsv.zip` (SHA-256 of the archive `d815123757837c51e6aa7af1ca4299bfc11195c1199608dcc2c244367b61b42a`). The header is the layout of the example table; no row of the real file is in the repository.
- [Jannovar 0.41](https://github.com/charite/jannovar/tree/v0.41): `ModeOfInheritance` and `VariantEffect` (`getSequenceOntologyTerm`, 69 strings).
- [GA4GH Phenopacket Schema 2.0.0](https://github.com/phenopackets/phenopacket-schema/tree/2.0.0): the version 2 proto files for `Phenopacket`, `PhenotypicFeature`, `Individual`, `MetaData`, `Pedigree` and `base`; the version 1 proto files; `docs/metadata.rst` and `docs/phenotype.rst`.
- [HPO release v2026-09-01](https://github.com/obophenotype/human-phenotype-ontology/releases/tag/v2026-09-01), `hp-base.obo`: the five terms of the examples.
- [CELLxGENE Census schema](https://github.com/chanzuckerberg/cellxgene-census/blob/main/docs/cellxgene_census_schema.md), version 2.4.0 on the main branch: the column names in the atlas example.
- [nf-core/raredisease 4.0.0](https://github.com/nf-core/raredisease/blob/4.0.0/docs/output.md), `docs/output.md`: the GENMOD tags `RankScore` and `RankScoreNormalized`, the clinical and research files, the Stranger, peddy, contamination and mitochondrial deletion outputs. `modules/local/mt_deletion_script/main.nf`: how the three numbers of the mitochondrial screen are computed. `main.nf`: when the two contamination tools are skipped.
- This machine: the `test` profile run of nf-core/raredisease 4.0.0. The six ranked VCFs, the two annotated mobile-element VCFs, the Stranger VCF and the three ExpansionHunter VCFs (headers and records); the called and annotated VCFs before ranking (headers and counts); the two PED files and peddy's own; peddy's `ped_check.csv` and `het_check.csv`; the mosdepth summaries and the Picard CollectWgsMetrics file; the three `_mitochondria_deletions.txt` files and the Saltshaker report; the run's parameter and version files.
- The FRASER vignette (gagneurlab/FRASER, master branch, `vignettes/FRASER.Rnw`, "Interpreting the results table") and DROP's `08_extract_results_FraseR.R` (master branch): quoted as the coordinator of this build read them. Neither is the version nf-core/drop 1.0.0 pins.
- [nf-core/drop 1.0.0](https://github.com/nf-core/drop/blob/1.0.0/docs/output.md), `docs/output.md`: which result tables are written.
- This machine: the `test` profile run of nf-core/drop 1.0.0: `OUTRIDER_results.tsv`, FRASER's `results.tsv`, `results_gene_all.tsv` and `results_per_junction.tsv`, `MAE_results_v29.tsv` and `MAE_results_all_v29.tsv.gz`, the gene name mapping table, and the run's parameter file. No `.Rds` or `.h5` file was opened.
- [VCF 4.3 specification](https://github.com/samtools/hts-specs/blob/master/VCFv4.3.tex), `VCFv4.3.tex` on the master branch, lines 611 and 618: `END` and `SVTYPE`.
- The reserved example identifiers: `https://rest.genenames.org/fetch/hgnc_id/<n>` returned no record for HGNC:99999901 to HGNC:99999908; NCBI E-utilities `esummary` returned "cannot get document summary" for 999999901 to 999999908 in `pubmed` and `gene`, 999999901 to 999999903 in `clinvar`, and 999999 and 999998 in `omim`; `https://rest.ensembl.org/lookup/id/<id>` returned "not found" for ENSG99999999901 to ENSG99999999908 and ENST99999999901 to ENST99999999904. The same calls returned HGNC:5, PMID 1, gene 1, ClinVar 12345, OMIM 101200 and ENSG00000066468. `https://www.ebi.ac.uk/ols4/api/ontologies/<cl|uberon>/terms?obo_id=<id>` returned 404 for CL:9999998, CL:9999999 and UBERON:9999999, and the terms for CL:0000000 and UBERON:0000178. `https://doi.org/api/handles/<doi>` answered that the handle was not found for `10.0000/fake.0001`, and returned a record for the DOI that `PLAN.md` 7.1 cites.

Not read: any GTEx file; any output of `smncopynumbercaller`, ngsbits, `germlinecnvcaller`, VerifyBamID2 or GATK CalculateContamination; a nf-core/raredisease run on a whole genome; a nf-core/drop run at default cut-offs; DROP's R objects and the saved FRASER dataset; the documentation of ExpansionHunter, Stranger, peddy, mosdepth, GENMOD and OUTRIDER, so what their fields mean is taken from the header lines, names and values of the files only; RFC 6901 itself (the pointer syntax is implemented as commonly described and tested on the examples); Tavtigian 2018 itself (the odds are quoted from `PLAN.md` 7.1).

ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.
