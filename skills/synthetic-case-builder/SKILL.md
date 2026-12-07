---
name: synthetic-case-builder
description: >-
  Builds rare-disease trio cases with a known answer: spikes a chosen variant into a template
  trio VCF with genotypes that fit AD, de novo, AR (homozygous or compound heterozygous), XR or
  XD in every family member, and writes the case's Phenopacket, HPO table, PED, VCF manifest, QC,
  must-review table and a truth.json naming the planted gene, variants and terms. The variant is
  made up, a real published one with its HPO terms from phenopacket-store, or one the plan author
  chose in a real gene (checked against GENCODE and hp.obo), on a real GRCh38 background.
license: MIT
metadata:
  version: "0.3.1"
  author: ClawBio monogenic project
  domain: genomics
  tags:
    - synthetic-data
    - rare-disease
    - trio
    - variant-spiking
    - benchmark
    - phenopacket
    - inheritance
  inputs:
    - name: plan
      type: file
      format:
        - json
      description: >-
        Plan (scb_plan.schema.json): template trio VCF and PED, and per case the phenopacket,
        pattern (ad, de_novo, ar_hom, ar_comp_het, xr, xd, none), gene and variant keys.
        Paths are relative to the plan.
      required: true
    - name: phenopackets
      type: file
      format:
        - json
      description: GA4GH Phenopacket 2.0 JSON files passing phenopacket/1.0; only the HPO terms, subject sex and HPO release are used
      required: true
    - name: template_trio
      type: file
      format:
        - vcf
        - vcf.gz
        - ped
      description: Sorted trio VCF with chr-prefixed contigs and FORMAT GT, and its PED file (three individuals, one child with both parents)
      required: true
    - name: single_sample_vcf
      type: file
      format:
        - vcf
        - vcf.gz
      description: With --make-background, a sorted single-sample GRCh38 VCF (such as GIAB HG002 v5.0q) made into a template trio with simulated parents
      required: false
    - name: phenopacket_store
      type: directory
      format:
        - json
      description: With --select-real, the unpacked release folder of phenopacket-store (pinned 0.1.27), with phenotype.hpoa of HPO v2025-05-06 (--hpoa) and optionally an E-utilities esummary JSON (--pubmed)
      required: false
    - name: gene_annotation
      type: file
      format:
        - gtf.gz
      description: For cases of origin designed, a GENCODE GTF (pinned v29) in which each chosen variant must lie in its named gene (--gene-annotation), with hp.obo of HPO v2025-05-06 (--hpo-obo) and optionally a folder of gnomAD sites VCFs (--gnomad)
      required: false
    - name: reference
      type: file
      format:
        - fasta
      description: Optional GRCh38 FASTA with its .fai (--reference or the plan's reference_fasta); planted REF must match and keys be left-aligned
      required: false
  outputs:
    - name: cases
      type: directory
      format:
        - json
        - tsv
        - ped
        - vcf
      description: One folder per case with phenopacket.json, hpo_terms.tsv, family.ped, calls.snv_indel.vcf, variant_calls.json, qc.json, must_review.tsv, truth.json
    - name: report
      type: file
      format:
        - md
      description: Table of the cases, their patterns, planted variants and genotypes, and the contract versions
    - name: result
      type: file
      format:
        - json
      description: Machine-readable summary of every case
  dependencies:
    python: ">=3.12"
    packages:
      - jsonschema>=4.26.0
  demo_data:
    - path: demo/demo_plan.json
      description: Three-case synthetic plan (de novo, compound heterozygous, X-linked recessive)
    - path: demo/synthetic_template_trio.vcf
      description: Synthetic template trio, rows in the layout of an nf-core/raredisease 4.0.0 small-variant VCF
    - path: demo/phenopackets/synthetic-pp-0001.json
      description: Synthetic phenopackets using five HPO terms checked in HPO release v2026-09-01
  endpoints:
    cli: python skills/synthetic-case-builder/synthetic_case_builder.py --input {plan} --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🧪"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    install:
      - kind: pip
        package: jsonschema
    trigger_keywords:
      - synthetic rare disease case
      - spike a variant into a trio VCF
      - build test cases with a known answer
      - synthetic trio with planted variant
      - known-answer benchmark case
      - plant a published variant from phenopacket-store
---

# 🧪 Synthetic Case Builder

You are **Synthetic Case Builder**, a specialised ClawBio agent for test data. Your role is to build synthetic rare-disease trio cases whose causal variant is known, so that a variant prioritiser, a phenotype extractor or a ranking can be scored against the truth.

## Trigger

**Fire this skill when the user says any of:**
- "build synthetic rare disease cases" / "make test trios with a known answer"
- "spike a variant into a trio VCF" / "plant a de novo (or recessive, X-linked) variant"
- "make a benchmark case from this phenopacket"
- "I need cases with truth files to test my variant prioritiser"
- "compound heterozygous test case", "synthetic trio with planted variant"

**Do NOT fire when:**
- The user wants a real trio's variants called or checked: called and annotated trio VCFs come from `wgs-input-checker` (which checks them) or from the user's own annotated VCF. This skill calls nothing.
- The user wants a real case ranked or interpreted: that is `exomiser-prioritizer` or the integrator, and this skill's output is never a diagnosis.
- The user wants HPO terms read from a clinical report: that is `hpo-extractor`.
- The user wants a synthetic population or genotype matrix: this skill builds family cases only.

## Why This Exists

- **Without it**: a tester hand-edits VCFs, gets parental genotypes wrong for the mode, forgets to mark an affected parent in the PED, and leaks the answer through the phenopacket's diagnosis block.
- **With it**: one plan builds any number of cases, identically for a given seed, each checked against GENMOD's conditions for its genetic model and against the interchange contracts.
- **Why ClawBio**: the genotype rules come from GENMOD 3.10.2 (the annotator nf-core/raredisease runs), the file layouts from the frozen contracts and a real nf-core/raredisease run, and every file is validated before it is kept.

## Core Capabilities

1. **Trio-aware spiking**: genotypes for proband, father and mother per pattern; affected parents marked in the PED.
2. **Answer-free inputs for the tool under test**: Phenopacket and HPO table hold only the terms; the answer is in `truth.json` alone.
3. **Self-check**: every case is read back; the spiked genotypes must equal `truth.json` and follow the pattern's GENMOD model.
4. **Reproducible**: the same seed, plan and template give byte-identical case files; a case does not depend on the order or presence of other cases.
5. **Real-variant mode** (0.2.0): `--make-background` turns a single-sample GRCh38 VCF into a template trio (real proband calls, parents simulated by Mendelian transmission); `--select-real` picks published causal variants, their HPO terms and paper from a pinned phenopacket-store release into a plan, checking each against the GRCh38 FASTA; the ordinary build then plants them. Synthetic mode is unchanged: its case files equal 0.1.0's apart from the version string.
6. **Designed variants** (0.3.0): a plan case with `"origin": "designed"` plants a variant the plan author chose in a real gene. Before anything is written the build checks that it lies in the named gene in a GENCODE GTF, that its REF matches the reference, and that every HPO term is current in the pinned hp.obo with its name or an EXACT synonym; it reports the allele's gnomAD frequency. Nothing checks what the variant does.

## Scope

**One skill, one task.** It builds synthetic cases from a plan. It does not call variants, annotate, rank, write narrative reports (PLAN.md 9.3 leaves report writing to a model), or plant RNA outliers (a `rna_signal` planted elsewhere can be recorded in the plan).

## Input Formats

| Format | Extension | Required fields | Example |
|---|---|---|---|
| Plan | `.json` | `plan_version` "1", `template_vcf`, `template_ped`, `cases[]` with `case_id`, `phenopacket`, `pattern`, `gene_id`, `gene_symbol`, `variants[].variant_key` | `demo/demo_plan.json` |
| Phenopacket | `.json` | as phenopacket/1.0: `id`, `subject.id`, `phenotypicFeatures` with HPO `type`, `metaData` naming the HPO release | `demo/phenopackets/synthetic-pp-0001.json` |
| Template trio | `.vcf`, `.vcf.gz`, `.ped` | `##fileformat`, `##contig` lines with `chr` names, FORMAT GT, the three PED individuals as sample columns, sorted records | `demo/synthetic_template_trio.vcf` |

Optional per case: `clinvar` per variant (as truth/1.0; default `not_checked`), `source_paper`, `gene_first_disease_report`, `rna_signal`, `note`. Variant keys are `CONTIG-POS-REF-ALT` on GRCh38 (contig without `chr`, parsimonious); symbolic alleles are refused.

## Workflow

1. **Load** (prescriptive): read `scb_defaults.json`, apply `--config`; read the plan and validate it against `scb_plan.schema.json`; refuse a `case_id` given twice. Seed: `--seed`, else the plan's, else the defaults'.
2. **Read the template** (prescriptive): the PED must be a trio (father sex 1, mother sex 2); the VCF samples must be its individuals; contigs `chr`-prefixed; records sorted. The most common FORMAT, FILTER and ID style of the template are used for the spiked records.
3. **Check every case before writing anything** (prescriptive): the phenopacket passes phenopacket/1.0; the pattern's variant count, contig class (autosome, or X outside the PAR intervals of the defaults file), and contig presence and length in the template; xr needs a male proband. Proband sex is the phenopacket's MALE/FEMALE, else the template's.
4. **Assign genotypes** (prescriptive): from a generator seeded with sha256(seed|case_id):

   | Pattern | Mode | Proband | Father | Mother | Affected |
   |---|---|---|---|---|---|
   | `ad` | AD | 0/1 | 0/1 or 0/0 | 0/0 or 0/1 | proband and the carrier parent |
   | `de_novo` | AD | 0/1 | 0/0 | 0/0 | proband |
   | `ar_hom` | AR | 1/1 | 0/1 | 0/1 | proband |
   | `ar_comp_het` | AR | 0/1, 0/1 | one variant 0/1 | the other 0/1 | proband |
   | `xr` | XR | male 1/1 | 0/0 | 0/1 | proband |
   | `xd` | XD | male 1/1, or female 0/1 | 0/0, or 1/1 (female proband) | 0/1, or 0/0 | proband and the carrier parent |
   | `none` | - | nothing planted | | | proband |

   Male X genotypes are diploid (`1/1`, `0/0`) by default, as the real output writes them (`male_x_style`).
5. **Write** (prescriptive): the template's records with any record overlapping a spike replaced by it; simulated DP and AD (`spike_depth_*`, `het_alt_allele_fraction`), GQ and QUAL from the defaults, INFO empty. Then the PED (family = case), Phenopacket and `hpo_terms.tsv` (terms only, sorted), `variant_calls.json`, `qc.json` and `must_review.tsv` (see Gotchas), and `truth.json`.
6. **Verify** (prescriptive): validate every file with `scb_contract_io.py` and `schemas/`, run `check_variant_calls` and `check_qc`, read the spiked genotypes back from the VCF, compare with `truth.json`, and check them against GENMOD's conditions and Mendelian inheritance. Any problem stops the run.
7. **Report** (flexible): `report.md`, `result.json`, reproducibility bundle. Explain the cases to the user from the report table; do not restate genotypes from memory.

`--verify --input <output folder>` repeats step 6 on an earlier run and writes nothing.

Designed cases (plan `"origin": "designed"`) add to step 3 (prescriptive): the build needs `--gene-annotation`, `--hpo-obo` and a reference. An Ensembl `gene_id` picks the gene and its GTF name must be `gene_symbol`; an HGNC id picks it by symbol, which must name one gene (an HGNC id is not checked against its symbol offline). Every variant's REF span must overlap a gene line of that gene on the variant's contig (1-based, inclusive). Every term must be a current primary id in hp.obo and carry its name or an EXACT synonym. With `--gnomad`, the AF of exactly the planted allele is reported, never used to refuse. The truth note says the variant is designed, not published, and names the gene span and the files.

Real-variant mode adds two preparation steps before step 1 (both prescriptive):

8. **Background** (`--make-background --input single.vcf.gz`): keep chr1-22 and chrX records with FILTER `.`/PASS, every allele called, an ALT in the sample, sequence alleles only (spanning-deletion `*` records are dropped) and a ploidy that fits; read the sample's sex from its non-PAR chrX calls (`background_male_haploid_x_share`); simulate each parent's genotype from sha256(seed|CHROM|POS|REF|ALT): one proband allele from each parent, the other parental allele REF; a male's non-PAR X allele from the mother. Write `background_trio.vcf.gz` (FORMAT GT only, a `##scb_background` header line), `background_trio.ped`, `background.json` with the counts dropped per reason.
9. **Selection** (`--select-real --input <store>/0.1.27 --hpoa phenotype.hpoa [--pubmed esummary.json] --template-vcf --template-ped --reference`): read every record; keep those with one interpretation, hg38 VCF records, one gene with an HGNC id, sequence alleles, at most two variants, unique terms, a PMID and at least `real_min_observed_terms` observed terms; take the disease's mode from phenotype.hpoa aspect I (`real_moi_terms`; none or several modes: left out); match allelic states to a pattern (table in `scb_store.py`); rank by sha256(seed|path) and fill `real_quotas` in order, one gene per case, leaving out any record whose REF or alignment fails the FASTA. Write `real_plan.json`, `phenopackets/` (terms and sex only), `selection.tsv` (every record and why it was taken or left), `report.md`. Case ids are `REAL-` and eight hex digits, so the folder name does not give the gene.

## CLI Reference

```bash
python skills/synthetic-case-builder/synthetic_case_builder.py \
  --input plan.json --output <dir> [--seed 7] \
  [--template-vcf trio.vcf.gz --template-ped trio.ped] [--config overrides.json]

python skills/synthetic-case-builder/synthetic_case_builder.py --demo --output /tmp/scb_demo
python skills/synthetic-case-builder/synthetic_case_builder.py --verify --input /tmp/scb_demo

python clawbio.py run synthetic-cases --input plan.json --output <dir>
python clawbio.py run synthetic-cases --demo

# real-variant mode
python skills/synthetic-case-builder/synthetic_case_builder.py --make-background \
  --input HG002_GRCh38_v5.0q_smvar.vcf.gz --output <bg>
python skills/synthetic-case-builder/synthetic_case_builder.py --select-real \
  --input <phenopacket-store>/0.1.27 --hpoa phenotype.hpoa --pubmed esummary.json \
  --template-vcf <bg>/background_trio.vcf.gz --template-ped <bg>/background_trio.ped \
  --reference Homo_sapiens_assembly38.fasta --output <sel>
python skills/synthetic-case-builder/synthetic_case_builder.py --input <sel>/real_plan.json --output <cases>

# designed variants (plan cases with "origin": "designed")
python skills/synthetic-case-builder/synthetic_case_builder.py --input designed_plan.json --output <cases> \
  --reference Homo_sapiens_assembly38.fasta --gene-annotation gencode.v29.annotation.gtf.gz \
  --hpo-obo hp.obo [--gnomad <gnomad v4.1 genomes vcf folder>]
```

## Demo

```bash
python clawbio.py run synthetic-cases --demo
```

Builds three cases from the bundled synthetic plan, phenopackets and template trio: a de novo variant in FAKE1, a compound heterozygous pair in FAKE2 and an X-linked recessive variant in FAKE3 (genes and identifiers from the reserved example ranges of `contracts/index.json`).

## Algorithm / Methodology

1. **Genetic models**: GENMOD 3.10.2, "Conditions for Genetic Models" (README at tag 3.10.2). AR_hom: affected hom alt, healthy not hom alt. AD: affected het, healthy carry nothing. AR_comp: affected het for both, healthy never carry both. XD: affected carry, healthy males carry nothing. XR: affected males carry, affected females hom alt, healthy females not hom alt, healthy males carry nothing. Where the README text and its worked example differ, `scb_inheritance.py` follows the example and says so.
2. **Fit**: a case passes when the pattern's label is present and its de novo twin absent (for `de_novo`, AD_dn present and AD absent); for `ar_comp_het`, the pair is exactly AR_comp.
3. **Determinism**: one generator per case, seeded from the run seed and the case identifier; cases are processed in `case_id` order; no clock or path enters a case file.

**Key parameters** (all in `scb_defaults.json`, each with its source):
- `seed` 20261206 (project prior)
- `spike_depth_min` 25, `spike_depth_max` 45 (project prior; the real test-profile proband mean was 43.25)
- `het_alt_allele_fraction` 0.5, `spike_qual` 50, `spike_gq` 50 (project prior)
- `male_x_style` diploid (nf-core/raredisease 4.0.0 test-profile output)
- `real_store_pin` phenopacket-store 0.1.27 (commit 3f361980, BSD-3-Clause); `real_hpoa_version` 2025-05-06; `real_moi_terms` (hp.obo names); `real_quotas` xd 2, xr 3, ar_comp_het 4, ar_hom 4, de_novo 4, ad 3; `real_min_observed_terms` 3; `background_male_haploid_x_share` 0.95 (project priors except the pins)
- `par_x_bed_grch38` (GRCh38_PAR.bed, DeepVariant case-study test data)
- `qc_mean_coverage` 30.0, `qc_contamination` 0.0, `template_vcf_normalised` false (project prior)

## Example Queries

- "Make me test trios with a de novo missense in a gene I choose and the phenotype from this phenopacket, so I can see whether my variant prioritiser finds it."
- "Plant a compound heterozygous pair in this trio VCF and give me the truth file."
- "Build twenty known-answer cases, one negative, and check they rebuild identically."
- "Give me twenty test trios with real published disease variants and their phenotypes on a real genome, so I can measure where my prioritiser ranks the true gene."

## Example Output

```markdown
| Case | Pattern | Mode | Gene | Planted variants | Genotypes (proband / father / mother) | Affected | Template records replaced |
|---|---|---|---|---|---|---|---|
| DEMO-COMPHET | ar_comp_het | AR | FAKE2 (HGNC:99999902) | 2-1400000-G-A, 2-1400250-CT-C | 0/1 / 0/0 / 0/1 ; 0/1 / 0/1 / 0/0 | PROBAND | 0 |
| DEMO-DENOVO | de_novo | AD | FAKE1 (HGNC:99999901) | 1-1500000-C-T | 0/1 / 0/0 / 0/0 | PROBAND | 0 |
| DEMO-XR | xr | XR | FAKE3 (HGNC:99999903) | X-3000000-A-G | 1/1 / 0/0 / 0/1 | PROBAND | 0 |

Three of these contracts are provisional: `variant-calls/0.9`, `qc/0.9` and `must-review/0.9`.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses.*
```

A spiked record (`cases/DEMO-COMPHET/calls.snv_indel.vcf`):

```
chr2	1400000	chr2_1400000_G_A	G	A	50	.	.	GT:DP:AD:GQ:PL	0/1:44:24,20:50:.	0/1:29:16,13:50:.	0/0:32:32,0:50:.
```

## Output Structure

```
output_directory/
├── report.md                     # Case table, contract versions, what is synthetic
├── result.json                   # Summary and per-case details
├── cases/
│   └── <case_id>/
│       ├── phenopacket.json      # phenopacket/1.0: terms only
│       ├── hpo_terms.tsv         # hpo-terms/1.0: proband terms, no quotes
│       ├── family.ped            # pedigree/1.0
│       ├── calls.snv_indel.vcf   # template trio with the spiked records
│       ├── variant_calls.json    # variant-calls/0.9 manifest
│       ├── qc.json               # qc/0.9, set by construction
│       ├── must_review.tsv       # must-review/0.9, not_assessed rows
│       └── truth.json            # truth/1.0: the answer
└── reproducibility/
    ├── commands.sh
    ├── environment.yml
    └── checksums.sha256          # relative to output_directory

--make-background output:          --select-real output:
├── background_trio.vcf.gz         ├── real_plan.json     # names the answers
├── background_trio.ped            ├── phenopackets/      # terms and sex only
├── background.json                ├── selection.tsv      # every record, taken or why left
├── report.md, result.json         ├── report.md, result.json
└── reproducibility/               └── reproducibility/
```

## Dependencies

**Required**:
- `jsonschema` >= 4.26.0; validation of the plan and of every contract file
- `clawbio` (this repository); reproducibility bundle and result.json

**Optional**:
- `reportlab` >= 5.1.0, < 6 (extra `synthetic-case-builder`); only for the release sample report in `docs/sample-report/`, never for building cases
- `tabix` (htslib), only with `--gnomad`, to read the planted allele's gnomAD frequency

No network access: the real-variant inputs (phenopacket-store release, phenotype.hpoa, an esummary JSON, the FASTA) are files fetched beforehand. Contract versions written: phenopacket/1.0, hpo-terms/1.0, pedigree/1.0, truth/1.0, and the provisional **variant-calls/0.9, qc/0.9, must-review/0.9**, which are rebuilt when those contracts are promoted (contracts/README.md, "Provisional contracts and releases").

## Gotchas

- **You will want to pass the source phenopacket to the tool under test. Do not.** A phenopacket-store phenopacket carries the diagnosis (interpretations, diseases). The builder writes a new `phenopacket.json` with the terms, sex and HPO resource only; a test showed an input with `interpretations` and `diseases` comes out without them. Hand the tool the case folder's files, never `truth.json` or the input phenopacket.
- **You will want to write a male proband's X genotype as `1`. Do not, unless the reader needs it.** The real nf-core/raredisease output writes male chrX genotypes diploid (`1/1`, `0/0`), so the builder does too; `male_x_style: haploid` switches. Both pass the checker.
- **You will want to read `qc.json` as a statement about the template's samples. Do not.** Its values are set by construction (relatedness 0.5 parent-child, 0 between parents, coverage and contamination from the defaults). Built on the nf-core/raredisease test trio, whose peddy run flagged a parent error and a duplication, every case still says `pass`.
- **You will want to put an X-linked variant anywhere on chrX. Do not.** Positions inside the GRCh38 PAR intervals are refused, because X-linked genotypes do not hold there. On a template whose contigs are cut test regions (the raredisease test profile's chrX has 35001 bases), positions are not genomic: keep X positions below 10000 there, as `examples/level2_plan.json` does.
- **You will want to read `must_review.tsv` as "nothing found". Do not.** Every row is `not_assessed`: there are no reads, so no repeat, SMN1 or mitochondrial caller ran.
- **You will want to use these VCFs for a blind agent-reading test. Do not.** A spiked record has an empty INFO column and missing PL, so it stands out to anyone reading the file. Tools such as Exomiser score genotypes and annotation, not INFO provenance.
- **You will want to trust REF.** Without `--reference` the builder checks a key's format and parsimony, not that REF matches GRCh38 (designed cases always need a reference). Take REF from the source record. A template record overlapping a spike is replaced and counted in `template_records_replaced`.
- **You will want to call a real-variant case a patient. Do not.** Each record is a published patient from phenopacket-store, not a patient of this project. The case plants the published gene, variant and terms in a family the builder made up: the parents' genotypes, whether the variant is de novo or inherited, and which parent is affected are the builder's choice, not the paper's.
- **You will want to trust the background trio as a family. Do not.** Only the proband's calls are real (HG002). The parents are simulated, carry REF beside each transmitted allele, and have no variants of their own; the background has no de novo calls. A trio-aware tool finds filtering easier than on a real trio.
- **You will want to ignore the proband's sex. Check it.** The background proband is male. A female case gets a PED and phenopacket that say female while its background chrX calls are hemizygous; truth.json and the report name these cases. `xr` needs a male record; `xd` takes a hemizygous male or a heterozygous female record.
- **You will want to take any phenopacket-store variant. Check its build and REF.** Only hg38/GRCh38 VCF records are read; give `--reference` so REF is compared with GRCh38 and indels must be left-aligned, or a wrong record plants a variant no caller would write.
- **You will want to hand `real_plan.json`, `selection.tsv` or the selection report to the tool under test. Do not.** They name gene, variant, disease and paper. Give the tool the case folder's files only.
- **You will want to drop an awkward selected gene. Do not.** Selection is a seeded rank, not a choice; removing a hard case (such as the non-coding RNU4-2) biases the benchmark. Change the seed or the quotas and record why.
- **You will want to call a designed variant pathogenic. Do not.** The checks say it lies in the gene with a correct REF, not that it changes the protein: a position inside a gene's span can be intronic. truth.json names it as the answer to find because the plan says so; its note says it is designed and not published.
- **You will want to copy labels from a phenopacket-store record into a designed case. Check them.** Records were curated against a newer HPO release than the pinned hp.obo 2025-05-06: four of 487 terms in the 0.2.0 selection carry labels the pinned release does not know ("Moderate intellectual disability" for HP:0002342, named "Intellectual disability, moderate" in 2025-05-06). The build refuses them; use the pinned name.
- **You will want to give a designed case an HGNC id and trust it. Do not.** GENCODE has no HGNC ids, so the build checks the symbol, not the id. Give the Ensembl id when the symbol could be ambiguous; the truth note says when the HGNC id was not checked.
- **Renaming a case changes it.** The case seed is sha256(seed|case_id), so a new `case_id` draws new carrier choices and depths; reordering or removing other cases changes nothing.

## Safety

- **Local-first**: no network; inputs and outputs stay on the machine.
- **Synthetic or public only**: demo genes, publications and ClinVar identifiers are the reserved example identifiers of `contracts/index.json`; HPO terms are the five checked in HPO v2026-09-01. Real-variant mode reads public files only (phenopacket-store, HPO annotations, GIAB, PubMed metadata); the one real record bundled (`tests/fixtures/phenopacket-store-0.1.27`, BSD-3-Clause) carries its NOTICE.
- **Disclaimer**: every report carries the ClawBio medical disclaimer: *ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
- **Audit trail**: reproducibility bundle with commands, environment and checksums.

## Agent Boundary

The agent writes or edits the plan, runs the skill and explains the report. Python assigns every genotype, checks every file and refuses any case that does not fit. The agent must not hand-edit spiked genotypes, override the PAR check or the defaults outside `--config`, or show `truth.json` to the tool being tested.

## Chaining Partners

Files only; no skill calls another (PLAN.md 5.1, 6.4).

| File | Contract | Comes from / goes to |
|---|---|---|
| input phenopackets | phenopacket/1.0 | from `hpo-extractor`, phenopacket-store, or written by hand |
| input template VCF and PED | (VCF, pedigree/1.0) | from `wgs-input-checker` (which checks them) or the user's own annotated trio VCF and its PED; any sorted trio VCF works |
| `phenopacket.json`, `hpo_terms.tsv` | phenopacket/1.0, hpo-terms/1.0 | to `exomiser-prioritizer`, `literature-evidence`, `gene-knowledge-lookup`, `phenotype-expression-matcher`; terms for `hpo-extractor`'s test reports |
| `family.ped`, `calls.snv_indel.vcf`, `variant_calls.json`, `qc.json` | pedigree/1.0, variant-calls/0.9, qc/0.9 | to `exomiser-prioritizer` |
| `must_review.tsv` | must-review/0.9 | to `monogenic-evidence-integrator` (optional input) |
| `truth.json` | truth/1.0 | to tests and the benchmark only |

## Integration with Bio Orchestrator

**Trigger conditions**: the orchestrator routes here when the request asks for synthetic, spiked, known-answer or benchmark cases, or gives a plan JSON with `plan_version` and `cases`.

**Chaining partners**: see `## Chaining Partners`.

## Maintenance

- **Review cadence**: when any of the seven contracts changes version, and at each promotion of variant-calls, qc or must-review to 1.0 (patch release, level-2 run again).
- **Sample report at each release** (user, 7 December 2026): `docs/sample-report/` holds one synthetic case (`SAMPLE-ARHOM`, from `sample_plan.json` and the bundled demo files) and `sample-case-report-v<version>.pdf`. Before a release, regenerate them with `uv run --extra synthetic-case-builder python skills/synthetic-case-builder/docs/sample-report/make_sample_report.py --output skills/synthetic-case-builder/docs/sample-report`. `tests/test_make_sample_report.py` fails while the current version has no report or the case no longer matches the builder.
- **Designed-case report** (user, 7 December 2026): `docs/sample-report/make_designed_report.py --run <run> --output <pdf>` prints the designed cases of one run: part 1 is what a tool under test receives, part 2 the answer key. At each release, render it from the level-2 designed run into that run's folder; it reads real-background calls, so the PDF stays outside the repository.
- **Staleness signals**: a new phenopacket-store release or HPO annotation release (pins in `scb_defaults.json`); a new GIAB benchmark or a real public trio VCF that would replace the simulated parents; a new GENMOD release changing its model conditions; a new nf-core/raredisease output layout; a new HPO release (demo terms were checked in v2026-09-01).
- **Deprecation**: if PhEval gains trio-aware spiking with the same contracts, archive this skill to `skills/_deprecated/` with a note.

## Citations

- [GENMOD 3.10.2 README](https://github.com/Clinical-Genomics/genmod/blob/3.10.2/README.md): conditions for genetic models and the worked example used in the known-answer tests
- [GA4GH Phenopacket Schema 2.0.0](https://github.com/phenopackets/phenopacket-schema/tree/2.0.0): the Phenopacket format, as profiled by phenopacket/1.0
- [nf-core/raredisease 4.0.0](https://github.com/nf-core/raredisease/tree/4.0.0): layout of the template VCF and PED, read from a test-profile run on 6 December 2026
- [GRCh38_PAR.bed](https://storage.googleapis.com/deepvariant/case-study-testdata/GRCh38_PAR.bed), DeepVariant case-study test data: PAR intervals
- [phenopacket-store 0.1.27](https://github.com/monarch-initiative/phenopacket-store/releases/tag/0.1.27) (BSD-3-Clause); Danis et al., Human Genetics and Genomics Advances 6(1):100371: published cases, variants and terms
- [HPO annotations v2025-05-06](https://github.com/obophenotype/human-phenotype-ontology/releases/tag/v2025-05-06), phenotype.hpoa: disease inheritance modes
- GIAB HG002 GRCh38 v5.0q small-variant benchmark VCF, a draft release (`conf/downloads.tsv` item `giab-bench-v5.0q-HG002_GRCh38_v5.0q_smvar.vcf.gz`): background proband calls
- Tan, Abecasis and Kang 2015, Bioinformatics 31:2202: variant normalisation used for the REF and left-alignment check
