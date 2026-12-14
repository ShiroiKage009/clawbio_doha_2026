# Monogenic variant prioritization workflow: build plan v3.5

Draft v3.5, 5 December 2026. Proof of concept on public and synthetic data. Research use only; not a medical device.

This file is the brief for the Claude Code session that builds and runs the workflow. Read it together with `AGENTS.md` (ClawBio's rules), `CLAUDE.md` (this project's rules) and `BUILD_STATUS.md` (where the build stands).

Changed in v3: the skills are built, tested and released one at a time, and wired into a workflow only afterwards. Sections 5.1, 6.4, 9 and 11 carry the change. Section 7.3 now gives every overlap check to the integrator, so that no evidence skill needs Exomiser's output.

Changed in v3.1: every large download is queued right after the machine survey, so no step waits on one. A new step 0.2 and section 10.6 carry the change; the later stage 0 steps move down by one.

Changed in v3.2: the repository stays local on the VM, with an optional off-machine backup remote. Section 10.9 also describes the bootstrap: clone ClawBio on the VM and extract the starter files. Section 10.9 sets out what is tracked, how commits are made, and how the history is protected; steps 0.3 and 0.6 and the gates carry it out.

Changed in v3.3: the project runs in the Claude desktop app on a Windows 11 Pro VM, as a WSL session inside an Ubuntu WSL 2 distribution. The user sets up WSL and clones the repository by hand. New section 10.10; sections 2, 10.1, 10.2, 10.4, 10.5, 10.7 and 10.9 carry the change.

Changed in v3.4: an elevated setup session has prepared the VM, and its report is `SETUP_REPORT.md` at the repository root. It installed Ubuntu 24.04 in WSL 2 with the user `bio`, the `/data` layout, Docker Engine, Nextflow, uv, nf-core tools and Claude Code. ClawBio is cloned at `/home/bio/src/ClawBio`. Section 10.10 and steps 0.1 and 0.3 now start from that set-up, and run state files move to `/data/runs`.

Changed in v3.5: Ubuntu's virtual disk and swap file were moved into the project folder, `X:\claw_bio_hackathon_2026\WSL`. The setup session skipped the clone at the user's request, so the user cloned ClawBio by hand. Two Windows settings the setup could not apply are recorded in section 10.10 and in the open items.

## 1. Goal

Build a set of ClawBio skills that are each useful alone, and then one agentic workflow that chains them, written to ClawBio's `templates/SKILL-TEMPLATE.md`. The workflow takes

- Illumina short-read WGS for a trio or family,
- bulk RNA-seq from the proband's whole blood,
- the proband's full medical report,

and returns genes ordered by a single evidence score, with the evidence behind every score.

The target is research on potentially novel variants and novel genes. Evidence must therefore not depend on the same variant having been published.

## 2. Decisions

| Topic | Decision |
|---|---|
| Case design | Trio or family; pedigree required |
| Variant classes | SNVs, indels, SVs, CNVs, repeat expansions, mitochondrial |
| RNA tissue | Whole blood |
| RNA controls | Public data only for now; no in-house cohort |
| Data in scope | Public and synthetic only; privacy controls come before any real data |
| Report parsing | Cloud model now; local model later, behind the same contract |
| Repository | A local git repository on the VM, cloned from ClawBio; no GitHub repository required. An off-machine backup remote is recommended. Upstream contributions later, through a public fork made at that point (section 10.9) |
| Version control | Everything that is code, configuration or a decision is committed; data, references and run outputs stay outside git (section 10.9) |
| Solved cases | None; benchmark on synthetic cases |
| Final score | Weighted evidence score (section 7) |
| Runtime | Claude Code in the Claude desktop app on a Windows 11 Pro VM, run as a WSL session inside an Ubuntu 24.04 WSL 2 distribution, which an elevated setup session prepared (`SETUP_REPORT.md`). The repository, tools, references and data live inside the distribution (sections 10 and 10.10) |
| Build sequence | Stage 1: every skill built, tested and released on its own. Stage 2: integration, started on the user's word (section 11) |
| Skill independence | A skill runs, demos and passes its tests with no other new skill present (section 5.1) |
| Downloads | Every large download is queued right after the machine survey, in the order it is needed; no build or validation step waits on a transfer (section 10.6) |
| Defaults adopted | GRCh38; English-language text reports; skill names below are working names |

## 3. Workflow at a glance

1. **Phenotype.** Medical report → observed and excluded HPO terms (Phenopacket).
2. **WGS.** The trio arrives aligned and annotated (annotated VCFs, BAM/CRAM, PED); a checker verifies the files and writes the case's call manifest and QC (user, 6 December 2026: no raw sequencing files are ingested).
3. **Base score.** Variants + HPO terms + pedigree → Exomiser score per gene and inheritance mode; shortlist.
4. **Evidence for the shortlist, in parallel.**
   - Literature and prior knowledge (five evidence lines, section 7.2).
   - Expression in phenotype-relevant cell types.
   - RNA: splicing, expression and allelic outliers linked to candidate variants.
5. **Integration.** One score per gene, a ranked list, and an evidence trail.

An orchestrator skill dispatches the steps, enforces QC gates and stops at human checkpoints. It is the last skill built.

## 4. Existing ClawBio skills to reuse

Checked against ClawBio `main` on 5 December 2026 (111 skills; none benchmark-validated, so all are research-grade).

| Need | Skill | Role here | Limit |
|---|---|---|---|
| WGS calling | `nfcore-sarek-wrapper` | Stand-in until skill 2 exists (SNVs, indels, SVs, CNVs, joint trio calling) | No repeat expansions, mitochondrial analysis or ranking |
| RNA-seq alignment | `nfcore-rnaseq-wrapper` | Aligns proband and controls; records the pipeline's BAM sample sheet | Stops at counts |
| Expression outliers | `rare-disease-rnaseq` | Fast z-score screen | No splicing; names DROP as the production route |
| ACMG classification | `clinical-variant-reporter`, `cnv-acmg-classifier` | Evidence codes for the final shortlist | The first calls Ensembl's public REST service: shortlist only |
| Literature | `lit-synthesizer`, `pubmed-summariser` | Reuse the PubMed client and the citation-provenance test pattern | Keyword search only |
| Target evidence | `omics-target-evidence-mapper` | Reuse its UniProt and PubMed clients | Built for drug-target triage |
| Cell-type specificity | `celltype-specificity-profiler` | Its specificity index, applied to gene lists inside skill 7 | One gene per run on a supplied atlas |
| QC | `sample-qc-triage`, `multiqc-reporter`, `trio-qc` (open PR #1075) | Sample and trio gates | `trio-qc` not merged |
| Read-level check | `igv-validator` | Read support for top candidates | Designed around tumour samples |
| Public data | `ena-fetch`, `geo-fetch` | Public reads for the proof of concept | |
| Authoring | `skill-builder`, `clawbio.providers` | Scaffolding; shared LLM connection (OpenAI-compatible or local Ollama) | |

Reuse means copying a pattern or a client into the new skill, or running the existing skill as a separate step. No new skill calls another skill at run time (section 5.1).

Not reused: `clinical-variant-prioritizer` (fixed gene panel; open PR #470 adds HPO severity labels, not phenotype matching), `gi-splice` (hosted sequence model), `profile-report` (consumer genomics).

## 5. Skills to build

Size is relative build effort. Every skill follows the ClawBio template, ships synthetic demo data and tests, obeys the standalone rule (5.1), and writes rows in the shared evidence format (section 6.2) where it produces evidence. The numbers are identifiers, not the build order; section 11.2 gives the order.

| # | Working name | Job | Built on | Size |
|---|---|---|---|---|
| 1 | `hpo-extractor` | Medical report → observed and excluded HPO terms, as a Phenopacket | Cloud model plus deterministic checks | M |
| 2 | `wgs-input-checker` | Already annotated trio VCFs + BAM/CRAM + PED → checked call manifest, QC and must-review rows (no pipeline run) | Python; layouts taken from a real nf-core/raredisease 4.0.0 run | M |
| 3 | `exomiser-prioritizer` | Variants + HPO + pedigree → base score per gene and inheritance mode | Exomiser 15.1 | M |
| 4 | `literature-evidence` | Candidate genes → graded, quote-verified evidence on five lines (section 7.2) | LitVar2, PubTator3, Europe PMC, ClinVar; agent-read papers | L |
| 5 | `gene-knowledge-lookup` | Structured facts per gene: animal and knockout models, function, interactions, similar variants | IMPC, Alliance of Genome Resources, Monarch, UniProt, GO, Reactome, IntAct, MaveDB | M |
| 6 | `cellxgene-census-fetch` | Phenotype-relevant atlas slices | CZ CELLxGENE Census (pinned release) | S |
| 7 | `phenotype-expression-matcher` | Is the gene expressed in cell types tied to the patient's phenotypes? | HPO-to-cell-type table, GTEx, HPA; atlas slices as skill 6 writes them | M |
| 8 | `rna-expression-outliers` | Gene count matrix + sample metadata (DESeq2-style) → aberrant-expression outliers; splicing and allelic tests not assessable | OUTRIDER (as packaged with nf-core/drop 1.0.0) | M |
| 9 | `rna-evidence-linker` | Joins outliers to candidate variants; separates "no effect" from "not assessable in blood" | Rules, SpliceAI scores, outlier calls with their read counts (no TPM: DROP reports raw and normalised counts) | S |
| 10 | `monogenic-evidence-integrator` | Final score, ranked list, evidence trail | Section 7 | M |
| 11 | `monogenic-case-orchestrator` | The agentic workflow (stage 2) | ClawBio template; dispatches skills 1 to 10 | M |
| 12 | `synthetic-case-builder` | Proof-of-concept cases with known answers | phenopacket-store, PhEval, public trio and RNA cohort | M |

### 5.1 Standalone rule

Every skill except 11 must work with none of the others present, so that it can be taken out, changed and used in another project before the workflow exists.

- **Plain-file inputs.** A skill reads documented files (section 6.4), never "the output folder of skill X". Where a file normally comes from another skill, the skill ships a small example of it and validates whatever it is given against the schema.
- **No cross-skill code.** No import from another skill's folder, and no call to another skill at run time. Chaining belongs to the orchestrator in stage 2, and before that to the person or agent using the skills. Shared helpers come only from `clawbio.common` as it stands; stage 1 adds nothing to `clawbio/` except each skill's CLI registration.
- **Own schemas.** The skill folder carries a copy of every schema it reads or writes, in `schemas/`, and a copy of `contracts/contract_io.py` when one of those contracts has rules that a schema cannot express. A repository test keeps the copies identical to `contracts/` (schemas by checksum, or by `schema_fingerprint` with a warning when the copy is only a description patch behind; rules by the per-contract fingerprints in `contracts/index.json`). A skill that validates at run time declares `jsonschema` as its own dependency.
- **Upstream example inputs.** A skill's own validation may feed a wrapped tool that tool's bundled example files as they are (skill 3 gives Exomiser its hg19 Pfeiffer and family examples). Those files are the tool's inputs, not interchange files, and need not pass a contract; what the skill writes from them does.
- **Own tunables.** Thresholds, tiers, caps, release pins and endpoints sit in one defaults file in the skill folder, overridable with `--config`. Each value cites its source or is labelled "project prior". Nothing tunable is hard-coded.
- **Agent steps travel with the skill.** Where an agent reads text (skills 1 and 4), the procedure is written in the skill's `SKILL.md`, and code brackets it: code prepares the material, the agent writes a proposals file, code verifies that file. The subagent files under `.claude/agents/` pin model, effort and tools for this project; where their text differs from the skill's `SKILL.md`, the skill wins. The same skill then runs under another agent, or with a model reached through `clawbio.providers`. Its `--demo` replays a recorded proposals file, so the demo needs no model.
- **Proof.** `scripts/standalone_check.py <skill>` copies the folder to an empty directory outside the repository, where only the `clawbio` package and the skill's declared dependencies are installed, and runs the demo and the skill's tests there. It leaves out the tests that need the repository or the outside world: the `demo_snapshot`, `integration` and `network` markers, and `tests/test_catalog_consistency.py`. Put every test that needs the catalog or the CLI registry in a file of that name, as `nfcore-sarek-wrapper` does for its catalog check. For the two pipeline wrappers the check runs `--check` in place of the demo, which needs Nextflow, containers and the network.

### 5.2 Notes per skill

**1 `hpo-extractor`.** An agent reads the report and proposes terms. Python then checks every term: it exists in a pinned HPO release and is not obsolete, its quoted span is found verbatim in the report, negated findings are marked excluded, family history is kept apart from the proband, and redundant ancestor terms are dropped. A term is rejected when the rules detect a disagreement with it (on a relative's row, a status disagreement is a flag), or when a relative is missing or does not match the family clause; where the rules detect no negation cue or no family context, the term is accepted with a flag, because not assessable is never negative (decisions of 6 December 2026, after held-out v2 and the 0.2.0 re-check). A status conflict never removes an observed term: the exclusion is rejected alone. Excluded terms in `hpo_terms.tsv` and the Phenopacket may be unverified (flags are in the skill's own `term_decisions.tsv`), so no downstream skill (4, 7 or the judge) may score an excluded term against a gene. Output: Phenopacket plus a table of term, status, quote and location. The skill has two entry points: validate terms proposed by any agent, or extract with a model reached through `clawbio.providers` and then validate. The validator and output contract are model-agnostic, so a local model can replace the cloud model later. Design basis: on 112 published case reports, a retrieval-augmented LLM reached F1 0.80 against 0.43 to 0.48 for three dictionary tools ([Garcia 2024](https://doi.org/10.1101/2024.12.01.24318253), preprint); that benchmark has no real clinical notes and no test of negation or family history, which is why the checks above exist.

**2 `wgs-input-checker` (was `nfcore-raredisease-wrapper`; rescoped by the user, 6 December 2026).** No pipeline runs: the trio arrives aligned and annotated. Inputs: the annotated VCFs (small variants; SV, mitochondrial and repeat-expansion VCFs when given), the PED, per-sample BAM/CRAM, and optional QC outputs that came with them (peddy, Somalier, VerifyBamID2 or GATK contamination, mosdepth). The checker verifies build and contigs, samples against the PED, the annotation fields present, and BAM/CRAM headers against samples and build; reads the given QC outputs, or computes light checks from the VCF (sex from chromosome X, relatedness and Mendelian errors); and writes `variant_calls.json`, `qc.json` and `must_review.tsv` under the frozen contracts. A check it cannot make is `not_assessed`, never a pass. Layouts come from the real step 0.5 nf-core/raredisease 4.0.0 run. The note below describes the superseded pipeline wrapper and is kept for its layout facts. Superseded: Model it on `nfcore-sarek-wrapper` (preflight, params file, provenance, outputs parser, `--check`). The pipeline takes one family per run; the sample sheet carries sex, affected status, parents and case ID. It bundles bwa-mem2 or BWA-MEME, DeepVariant, Manta, TIDDIT, CNVnator, GATK GermlineCNVCaller, ExpansionHunter with Stranger, the GATK mitochondrial pipeline, RetroSeq, VEP, vcfanno, CADD, GENMOD ranking, peddy, Somalier and VerifyBamID2. It needs Nextflow 25.10.4 or later. The reference bundle is the main cost: VEP cache and plugin files (the pLI plugin is mandatory when annotation is on), vcfanno resources, a gnomAD frequency table, GENMOD rank models and SVDB databases. Write a reference manifest with checksums and let preflight verify it. `--demo` runs the pipeline's own `test` profile: nine regions of the GIAB Ashkenazi trio covering SNVs, SVs, repeats and mobile elements, plus a downsampled mitochondrial genome, within 4 CPUs and 15 GB. That profile skips GermlineCNVCaller, the SMN copy-number caller and ngs-bits, so the demo does not exercise them. The `test_vcf` profile starts from precalled VCFs. GermlineCNVCaller needs a ploidy model and CNV models trained on a cohort of samples (the pipeline's notes point to nf-core/createpanelrefs). In the proof of concept, run without it unless the user adds a panel; Manta, TIDDIT and CNVnator still call CNVs. The reference bundle is downloaded ahead of time (10.6).

**3 `exomiser-prioritizer`.** Inputs: joint VCF, PED, Phenopacket. Outputs: Exomiser's gene and variant tables plus JSON, parsed into `base_scores.tsv` (one row per gene and inheritance mode, with the human, mouse, fish and interaction sub-scores, the ACMG criteria Exomiser assigned and the data release), which the integrator needs for section 7.3, and `candidates.tsv` (the top genes with their variants and inheritance mode), which the evidence skills take. Keep hiPHIVE at its default (`human, mouse, fish, ppi`): Exomiser's documentation advises human-only for clinical pipelines because that restricts ranking to known disease genes, and novel genes are in scope here. Exomiser needs Java 21 and 100 GB of free disk; its documented download of about 80 GB covers the phenotype data and both genome assemblies (release 2512). The bundled examples are hg19, so the known-answer test needs the hg19 data as well as hg38. `--demo` parses a synthetic output file in Exomiser's real layout and needs neither the install nor the data; `--check` verifies both. Record which Phenopacket schema version Exomiser accepts (its docs cite v1.0).

**4 `literature-evidence`.** Retrieval is code; reading and grading are done by an agent (here the `evidence-judge` subagent); verification is code again. Every claim needs a resolvable identifier and a quote that is found in the fetched text; otherwise it scores zero. Inputs are `candidates.tsv` and the HPO terms; `gene_facts.json` from skill 5 and a literature cutoff date are optional. The skill tags what kind of evidence each row rests on and never reads Exomiser's output (section 7.3). LitVar2 matters because about 85% of the unique variants it indexes appear only in supplementary files, which PubMed keyword search does not reach ([Allot 2023](https://doi.org/10.1038/s41588-023-01414-x)); its full-text coverage is limited to the open-access subset.

**5 `gene-knowledge-lookup`.** Deterministic lookups, cached with release identifiers: knockout-mouse phenotypes and viability (IMPC), phenotypes for mouse, rat, zebrafish, fly, worm, frog and yeast orthologues (Alliance), cross-species phenotype matching against the patient's HPO terms (Monarch), function and domains (UniProt), experimentally supported GO terms, pathways (Reactome), direct interactions (IntAct), and multiplexed-assay scores for the exact substitution where they exist (MaveDB). Gene constraint from gnomAD is shown as context and not scored by default. Tests run against recorded responses; live calls carry the `network` marker.

**6 and 7, expression.** A published table links 9,575 HPO phenotypes to 201 cell types and is downloadable as one file ([Schilder 2026](https://doi.org/10.1186/s13073-026-01692-0)). It was built for therapy-target discovery, not diagnosis, and only about 39% of associations replicated across its two atlases, so expression gets the smallest weight and an ontology-based fallback (HPO to anatomy terms) is kept. Skill 7 also reports whether each gene is expressed in blood (`blood_expression.tsv`), which skill 9 takes as a file.

**8 `rna-expression-outliers` (was `nfcore-drop-wrapper`; rescoped by the user, 6 December 2026).** RNA arrives as a combined gene count matrix and a sample metadata table, the kind DESeq2 takes; there are no BAMs. Only aberrant expression can be tested: the skill fits OUTRIDER on the matrix (the cohort is the other samples in it; DROP's minimum is 10 per group and it recommends 50) and writes expression rows of `outliers.tsv`. Splicing and mono-allelic expression need junction counts or reads, so they are reported not assessable, never as no outlier. The matrix's gene identifiers, annotation and strandedness are recorded from the metadata. The note below describes the superseded DROP wrapper and is kept for its facts. Superseded: nf-core/drop is a Nextflow rewrite of DROP and reports aberrant expression, aberrant splicing and mono-allelic expression. It takes RNA BAMs and a sample table, defaults to FRASER2, supports GRCh38 and external count tables, and asks for more than 30 samples; DROP's own documentation sets 10 per group as the minimum and recommends 50. It is a first release: pilot it early. `--demo` runs the pipeline's `test` profile (DROP's chromosome 21 demo data on hg19, within 4 CPUs and 15 GB). Its `test_full` profile still holds template placeholders in 1.0.0; do not rely on it. Fallbacks: the Snakemake DROP 1.6.1, or tomte (reads through STAR to DROP outliers in one pipeline). OUTRIDER and FRASER are CC-BY-NC 4.0. External counts must use the same gene annotation as the local samples, and for splicing only junctions that match exactly are merged. Align the cohort with the annotation of any external counts that may be used (10.6).

**9 `rna-evidence-linker`.** Rules only. A splicing candidate is a variant with SpliceAI of 0.2 or more; 0.1 or less argues against a splice effect ([Walker 2023](https://doi.org/10.1016/j.ajhg.2023.06.002)). Observed RNA evidence outranks prediction. A gene not expressed in blood is "not assessable", never "negative".

**10 `monogenic-evidence-integrator`.** Arithmetic only: `base_scores.tsv`, `candidates.tsv` and `evidence.jsonl` in (and `must_review.tsv` when there is one), ranked genes and an evidence trail out. It needs `candidates.tsv` to tell a missing evidence row from a zero and to repeat the splice-prediction check. Weights, caps, floors and the overlap rules of section 7.3 live in its defaults file; the decisions it must meet at gate 1 are listed in `contracts/README.md`. Used alone, it scores any gene list for which someone supplies base scores in the `base-scores` layout, a candidates table and evidence rows.

**12 `synthetic-case-builder`.** See section 9.3.

## 6. Shared contracts

The contracts are frozen before the first skill is built (step 0.4): versioned JSON Schema files in `contracts/`, each with a small example file. A later change bumps the contract version and reopens every skill that carries the schema.

### 6.1 Case file

`case.yaml`: case ID, genome build, PED path, the annotated WGS VCFs and per-sample BAM/CRAM paths, the RNA count matrix and its sample metadata, report path, Phenopacket path (written by skill 1), output directory. One case per file. Only the orchestrator reads it.

### 6.2 Evidence rows

Every evidence-producing skill writes JSON lines to `evidence.jsonl`:

```json
{
  "contract": "evidence-row/1.0",
  "case_id": "CASE001",
  "gene_id": "HGNC:0000",
  "gene_symbol": "GENE",
  "moi": "AD",
  "variant_keys": ["1-12345-A-G"],
  "modality": "literature",
  "line": "model_organism",
  "basis": ["rescue_experiment"],
  "value": 0.6,
  "tier": "moderate",
  "assessable": true,
  "rationale": "One sentence.",
  "sources": [{"type": "pmid", "id": "00000000", "published": "2020-01-01", "quote": "verbatim text", "locator": "Results, paragraph 3", "retrieved": "2026-12-05"}],
  "producer": {"skill": "literature-evidence", "version": "0.1.0", "model": "claude-fable-5-2", "effort": "high"}
}
```

`value` runs from -1 to +1. `assessable: false` means the evidence could not be evaluated and contributes zero. `basis` names the kind of evidence from a fixed list in the contract (for example ClinVar assertion, published patient, functional assay, same-residue variant, mouse model, zebrafish model, other model organism, cell model, rescue experiment, interaction proximity, direct function). Producers describe; the integrator alone decides overlap with the base (section 7.3). `case_id` may be empty when a skill is used outside a case. The base score is not an evidence row; it travels separately as `base_scores.tsv` from skill 3.

### 6.3 Provenance

Each run records tool and data release identifiers (Exomiser data release, HPO release, Census release, API retrieval dates), the model and effort behind each agent-produced row, and ClawBio's reproducibility bundle.

### 6.4 Interchange files

These are the only links between skills. Step 0.4 fixed names and columns: `contracts/README.md` and the schemas in `contracts/schemas/` are the authority, each contract with its own version (`contracts/index.json`). Eleven are frozen at 1.0; `outliers`, `qc`, `variant-calls` and `must-review` stay at 0.9 until real output confirms them (11.1, 11.3).

| File | Written by | Read by | Holds |
|---|---|---|---|
| Phenopacket, `hpo_terms.tsv` | 1 (or 12) | 3, 4, 5, 7 | Observed and excluded HPO terms, with quotes |
| Annotated VCFs, PED, `qc.json` | 2 (or 12) | 3 | Calls per variant class; sample and trio QC, relatedness per pair |
| `must_review.tsv` | 2 (or 12) | 10 (optional) | Calls at loci that need their own look (repeat expansions, SMN, mitochondrial deletions), or a statement that the caller ran and reported nothing |
| `base_scores.tsv` | 3 | 10 | Exomiser score and sub-scores per gene and inheritance mode; data release |
| `candidates.tsv` | 3, or written by hand | 4, 5, 7, 9, 10 | Gene, inheritance mode, variant keys, splice prediction where known; one canonical row order |
| `gene_facts.json` | 5 | 4 (optional) | Structured facts with source and release |
| Atlas slice and manifest | 6 | 7 | Expression for the requested cell types |
| `blood_expression.tsv` | 7 | 9 | Whether each gene is expressed in blood |
| `outliers.tsv` | 8 | 9 | The tested set per gene and sample (splicing, expression, allelic), each row with skill 8's own call, the cut-offs it applied, and raw and normalised counts; no TPM |
| `evidence.jsonl` | 4, 7, 9 | 10 | Evidence rows (6.2) |
| `truth.json` | 12 | Tests and benchmark | Planted gene, variant and terms |
| `case.yaml` | The user | 11 | Stage 2 only (6.1) |

## 7. Final score

### 7.1 Formula

Each gene is scored per inheritance mode on its best-supported variants; the gene's score is its best mode. Only genes that pass Exomiser's variant filters are scored.

```
logit(score) = logit(base) + min(D_rna + D_literature + D_expression, ln 350)
D_modality   = sum over its lines of ln(tier odds) x value, clipped to the modality cap
```

`base` is Exomiser's combined gene score, which already folds the phenotype score into the variant score. Tier odds reuse the ACMG Bayesian odds of pathogenicity ([Tavtigian 2018](https://doi.org/10.1038/gim.2017.210)):

| Tier | Odds | ln(odds) |
|---|---|---|
| Supporting | 2.08 | 0.732 |
| Moderate | 4.33 | 1.464 |
| Strong | 18.7 | 2.929 |
| Very strong | 350 | 5.858 |

For scale: a base of 0.50 becomes 0.81 with one moderate line and 0.95 with one strong line; a base of 0.20 becomes 0.82 with one strong line.

The odds scale is published. Which line gets which tier is this project's starting prior, to be tested in section 9.4, not a published value. The weights stay priors until stage 2, because calibrating them needs end-to-end runs.

### 7.2 Evidence lines and caps

| Modality | Line | Full support (+1) | Cap for | Cap against |
|---|---|---|---|---|
| RNA | Observed outlier | Splicing, expression or allelic outlier in the gene that fits the candidate variant's position and predicted effect | Strong | Moderate, only if the gene is well covered in blood and the variant was predicted to disrupt splicing |
| Literature | 1. Same variant | The same variant reported as causal in an unrelated patient with overlapping phenotype, or shown to be damaging in a functional assay | Moderate; strong with two independent lines (two reports, or a report plus functional data) | Supporting |
| Literature | 2. Similar variants | A causal variant at the same residue or splice site, documented outside ClinVar | Moderate; supporting for the same domain, cluster or paralogue-equivalent position | None |
| Literature | 3. Same gene in other patients | Other patients with different variants in the gene and overlapping phenotype, not yet in Exomiser's data | Moderate with two unrelated families; supporting with one | None |
| Literature | 4. Animal and knockout models | A model organism, knockout or knockdown that reproduces at least two of the patient's specific features, or a rescue experiment | Moderate; supporting for a partial match or a cell-level model only | None |
| Literature | 5. Gene function | Direct experimental evidence that ties the gene's function, or a direct interaction partner, to the phenotype's known biology | Supporting | None |
| Expression | Cell-type match | Gene expressed and enriched in phenotype-linked cell types | Supporting | None |

Caps on the literature modality:

- All five lines together: strong.
- Lines 4 and 5 together: moderate.

The order of lines 4 and 5 follows ClinGen's gene-disease validity framework, which weights model systems and rescue above functional alteration and both above gene function, and which does not let experimental data carry a gene-disease relationship on its own ([Strande 2017](https://doi.org/10.1016/j.ajhg.2017.04.015)). Take any point values from the current ClinGen SOP at build time and record its version.

### 7.3 Do not count what the base already counts

Exomiser already uses the following, so the integrator zeroes any overlapping line and records why. It decides from each row's `basis` tags, the sub-scores and assigned criteria in `base_scores.tsv`, and the date of Exomiser's data release. Evidence skills therefore never need Exomiser's output, and work the same in a project that has none.

| Already in the base | Where | Consequence |
|---|---|---|
| ClinVar pathogenic or benign assertion for the same variant | PP5 or BP6, and the ClinVar whitelist | Line 1 counts published patients and data, not the ClinVar label |
| Same amino-acid change, same residue, or a hotspot, from ClinVar | PS1, PM5, PM1 | Line 2 counts only similar variants that ClinVar lacks |
| Known human gene-phenotype match | Human phenotype score, PP4 | Line 3 counts only reports that Exomiser's data release lacks |
| Mouse and zebrafish model phenotypes | hiPHIVE mouse and fish scores | Line 4 counts only other species, cell models, rescue experiments, and models absent from the data release |
| Interactome proximity to phenotype-matched genes | hiPHIVE protein-interaction score | Line 5 counts only direct, experimentally shown function or interaction |
| SpliceAI and missense predictors | Variant score, PP3 or BP4 | RNA evidence must be observed, not predicted |

Whether a source is already in Exomiser's data is an approximation: a report or model published after the data release counts as new, and so does any kind of evidence for which Exomiser has no sub-score. Exomiser does not assign PS3 (functional studies), so variant-level functional data is new information and is scored.

### 7.4 Other rules

- Not assessable is never negative.
- Evidence must be phenotype-specific. The number of papers about a gene is context, not evidence; this limits the pull of well-studied genes.
- Calls Exomiser has no model for (repeat expansions, SMN1 copy number, large mitochondrial deletions) always appear in a "must review" block and receive a rule-based variant score where a sourced rule exists. In skill 10 0.1.x only repeat expansions measured as `REPCN` have one; SMN1 copy number and mitochondrial measurements are listed without a score, and the repeat rule does not yet take the locus's mode of inheritance into account (decided at skill 10's final review, 6 December 2026; skill 10 Known Limits).
- GENMOD's rank score is kept as a cross-check and is not summed.
- Each ranked gene is labelled: known disease gene, known gene with a new phenotype, or novel candidate.
- Required tests: monotonicity (more supporting evidence never lowers a score), order independence, missing input never yields a confident result, and known-answer cases worked by hand.

## 8. Running a case

This is the stage 2 target. Nothing in stage 1 depends on it.

1. Validate `case.yaml`; decide which arms can run.
2. Start the WGS and RNA pipelines as detached jobs; monitor; resume on failure.
3. Extract HPO terms. **Checkpoint:** a clinician confirms the list (auto-accept in the proof of concept).
4. QC gates: sex, relatedness, contamination, coverage. A pedigree mismatch stops the case.
5. Run Exomiser; shortlist the top genes plus every must-review call.
6. Gather evidence for the shortlist in parallel. Read deeper for the top few and for any gene with no established human disease link.
7. Integrate; run the sensitivity check (do the top five survive halving and doubling each cap?).
8. Independent review by the `final-reviewer` subagent before anything is reported.
9. Write the report: ranked genes, per-line contributions, citations, what could not be assessed, and which model produced each agent-read row. **Checkpoint:** human review.

Agent boundary, as in ClawBio: the agent decides what to run and reads the papers; Python computes every number; the agent cannot override a threshold.

## 9. Tests, data and benchmark

### 9.1 Three levels

| Level | When | What |
|---|---|---|
| 1 | Every skill, before merge | Unit, property and known-answer tests, and the demo. No network and minutes to run, except the two pipeline wrappers' demos, which pull the pipelines' public test data |
| 2 | Every skill, alone, before release | One validation run on public or synthetic data, with the result on record (9.2) |
| 3 | Stage 2 only | End-to-end benchmark of the chained workflow (9.4) |

### 9.2 Per-skill tests (stage 1)

Listed in build order. Sample sizes are starting sizes.

| # | Skill | Takes | Demo | Level-2 validation, skill alone |
|---|---|---|---|---|
| 10 | `monogenic-evidence-integrator` | `base_scores.tsv`, `candidates.tsv`, `evidence.jsonl`, optional `must_review.tsv` | Synthetic rows | None beyond level 1: the hand-worked examples of 7.1 and the property tests of 7.4. Weights are calibrated in stage 2 |
| 12 | `synthetic-case-builder` | Phenopackets, a template trio VCF, a seed | Three cases from bundled synthetic inputs | Twenty cases build twice to identical files; in each, the spiked genotypes fit the inheritance mode in every family member; `truth.json` lists the planted gene, variant and terms |
| 9 | `rna-evidence-linker` | `outliers.tsv`, `candidates.tsv`, `blood_expression.tsv` | Synthetic tables in the layout of `rna-expression-outliers` (expression rows; superseded 13 December 2026: was a real nf-core/drop run) | The three rule cases: expression outlier with a fitting variant; expressed gene, predicted splice variant, no outlier (not assessable since 0.1.2: splicing rows are not read, user 13 December 2026; was evidence against); gene not expressed in blood |
| 1 | `hpo-extractor` | A report as text, or proposed terms plus the report | Short synthetic reports with a recorded proposal | Precision and recall, observed and excluded terms apart, on reports written from known terms (skill 12; a small hand-written set until it is merged); then on an independent annotated corpus (section 13). Reduced route for 0.3.0 (2026-12-06): hand-written sets only (v1 to v3, sets A and B), not reports from skill 12; no independent corpus checked yet |
| 5 | `gene-knowledge-lookup` | A gene list; optional HPO terms and variant | Recorded responses | Live queries for about 20 genes; five checked against the services' own web pages by a second route; the recorded copy becomes the offline fixture |
| 4 | `literature-evidence` | `candidates.tsv`, HPO terms; optional `gene_facts.json` and cutoff date | Recorded retrieval and a recorded claims file | For about 20 published cases with a recorded source paper: the paper is found with no cutoff, and absent when the cutoff predates it. "Quoted" is reported as the ratio quoted / quotable: among the cases that were read and whose fetched text, full text or abstract, holds a passage for a same-variant quote (decided by code), those in which the paper is quoted on that line; every such case must be quoted. The quotable : unquotable split of all cases and the plain count of quoted cases out of all cases stand beside the ratio, which is never a rate over all cases (user, 14 December 2026: "Use abstracts but make sure that this is clearly denoted as a ratio of quotable vs unquotable evidence."; the registered text is the header of `skills/literature-evidence/validation/litev_level2.py`. Superseded 14 December 2026: was "the paper is found and quoted with no cutoff", with "quoted" counted out of all cases). For shuffled gene-phenotype pairs whose two patients share no observed HPO term, the literature support S of every shuffled pair is below one supporting line (ln 2.08 = 0.732, a project prior) and below S of the same gene's true pair; the number of shuffled pairs with any positive row is reported beside it (restated by the user, 6 December 2026, after the final review; S is the sum over positive rows of value times ln odds of the row's tier, capped at the literature cap). Every quote is found in the fetched text |
| 6 | `cellxgene-census-fetch` | A query: cell types, tissues, genes | Recorded metadata | A small live slice from the pinned release; cell and gene counts agree with the release's own metadata |
| 7 | `phenotype-expression-matcher` | `candidates.tsv`, HPO terms, atlas slices | A bundled synthetic mini atlas | Gene-phenotype pairs from the top of the HPO-to-cell-type table score above shuffled pairs; the anatomy fallback answers for a phenotype the table lacks; the blood flag agrees with GTEx whole blood on a sample of genes |
| 3 | `exomiser-prioritizer` | VCF, PED, Phenopacket | Synthetic output in Exomiser's layout | Exomiser's bundled Pfeiffer example ranks FGFR2 first, as its documentation shows; the bundled family example runs with its PED; then cases from skill 12, top 1, 5 and 10 |
| 8 | `rna-expression-outliers` | A gene count matrix and its sample metadata | A synthetic count matrix | A public whole-blood count matrix (9.3) with a planted expression outlier: recovered at default cut-offs or not, with the sample size used |
| 2 | `wgs-input-checker` | Annotated trio VCFs, PED, BAM/CRAM, optional QC outputs | Synthetic files in the layout of the step 0.5 raredisease run | The real step 0.5 raredisease outputs pass; a deliberately mislabelled pedigree and a sample swap are caught; a public aligned and annotated trio if one is available |

Rules for fixtures: files committed to the repository are synthetic rows in a real layout. Exception, by the user's decision of 6 December 2026: a lookup skill may commit trimmed recorded responses from a public service, as its offline fixture, when the service's licence permits it and the source and capture date are recorded. Take the layout from a real run of the tool (step 0.5), never from memory. Keep real upstream outputs outside the repository unless their licence is clear.

### 9.3 Data

**Cases.** phenopacket-store supplies published phenotypes with their causal variants. PhEval spikes variants into a template VCF; check whether it handles families, since trio-aware spiking (parent genotypes per inheritance mode, into a public trio) is probably our addition. A model writes each synthetic report from the HPO terms, with negated findings, family history and irrelevant findings added.

**Public trio.** Candidate: the GIAB Ashkenazi trio, from which the raredisease pipeline's own test regions are cut. Compare calls with the GIAB benchmark that is current at run time (not checked today).

**RNA controls and proband (6 December 2026).** Use a public whole-blood gene count matrix with its sample metadata (for example GTEx whole-blood gene read counts, or a count table deposited with an open cohort such as SRP429744); take its address and licence from the provider. One sample plays the proband. No reads are aligned. The paragraph below is superseded. **Superseded:** Use one open-access whole-blood cohort, realigned from reads with `nfcore-rnaseq-wrapper` as a separate step, and let one of its samples play the proband. First candidate: SRA SRP429744, with 138 donors, PAXgene whole blood, rRNA and globin depletion, paired-end 150 bp and about 40 million reads per sample ([O'Connell 2024](https://doi.org/10.1186/s12863-024-01223-z)). Check strandedness and read quality before committing; its donors were emergency-department patients, not healthy volunteers. Use at least 50 samples if the machine allows and never fewer than 30. Fallback: the GTEx count tables published by the DROP authors (49 tissues, hg38 build available), which drop novel junctions and so cannot show cryptic splice sites.

**RNA signal (6 December 2026).** Plant an expression outlier in the proband's counts for the gene under test (scale its count, as OUTRIDER's own injection does). Splice outliers cannot be planted or detected from a gene count matrix. **Superseded:** Plant a splice outlier in the proband for the gene under test. FRASER exports an outlier-injection function; verify whether it can target a chosen junction, and otherwise edit that junction's counts directly. In the proof of concept the DNA and RNA come from different people, so mono-allelic expression cannot be tested yet.

### 9.4 End-to-end benchmark (stage 2)

- *Known-gene set.* Cases as above. Report results separately for variants Exomiser already knows from ClinVar, so lookup does not pass for inference.
- *Novel-gene set.* The same cases with the answer hidden: hiPHIVE run without human data (`runParams: 'mouse,fish,ppi'`), ClinVar entries for the gene masked in lines 1 and 2, and literature restricted to papers dated before the gene's first disease report, excluding the source paper. This measures whether lines 2 to 5 and expression can lift a gene the system does not know.
- *Negative set.* Cases with nothing spiked, to set the threshold for "no confident candidate".

**Metrics.** Causal gene in the top 1, 5 and 10; ablation per modality and per literature line; cap sensitivity; share of cited sources that resolve with a matching quote (must be 100%).

### 9.5 Known weaknesses

A model wrote the reports and a model reads them, which flatters extraction; the independent corpus in 9.2 is there to correct that. The reading model may know a gene-disease link from training even when retrieval is date-limited; only quoted, retrieved text may count as evidence. A skill that passes alone can still misfit its neighbours; section 11.6 lists the guards.

## 10. Running this as a Claude Code project

### 10.1 Models and effort

| Role | Model | Effort | Why |
|---|---|---|---|
| Orchestrator (main session: builds skills, runs cases) | `opus` (Opus 5.5) | `high` | Long sessions where verification matters; numbers come from code, so discipline matters more than peak reasoning |
| `evidence-judge` (grades literature and knowledge evidence) | `fable` | `high` | Hardest judgment in the workflow, above all for novel genes |
| `final-reviewer` (adversarial check of contracts, skill releases, scoring code and rankings) | `fable` | `xhigh` | Independent, read-only second look before anything is accepted |
| `phenotype-extractor` | `opus` | `high` | Escalate a report to `fable` when the validator rejects terms twice |
| `skill-builder` (one skill per worktree, tests first) | `opus` | `high` | Routine engineering |
| `paper-reader` (extracts quoted facts from one paper) | `opus` | `medium` | High volume, narrow task |
| `pipeline-monitor` (reads logs and state files) | `haiku` | `low` | No biomedical reasoning |

Use Fable when one of these holds, by passing `model: fable` on the Agent call: the gene has no established human disease link; two evidence lines conflict; a benchmark or pipeline result contradicts expectation after one round of investigation; the scoring logic or a contract is being designed or changed; a ranking is about to be reported. Do not use Fable for routine coding, file handling, pipeline monitoring or abstract screening.

To run the orchestrator itself on Fable, change `"model"` in `.claude/settings.json` to `"fable"`. Optional: `"advisorModel": "fable"` lets the Opus orchestrator consult Fable at decision points; the advisor tool is experimental.

In the desktop app, check at the start of a session that the model picker shows Opus 5.5 and the effort menu (Ctrl+Shift+E on Windows) shows high, and set them there if not.

Do not use `max` effort; Claude Code's documentation describes it as prone to overthinking. Do not use Sonnet 5.5 for steps that read biomedical text (see 10.8).

### 10.2 Project files

| File | Purpose |
|---|---|
| `PLAN.md` | This plan |
| `BUILD_STATUS.md` | One row per skill: state, version, validation result, next action. A new session reads it first |
| `CLAUDE.md` | Imports `AGENTS.md`, then adds this project's rules |
| `.claude/settings.json` | Orchestrator model and effort, model switching on flags, worktree base, permission rules |
| `.claude/agents/*.md` | The six subagents above, each with `model` and `effort` |
| `.claude/workflows/` | Saved dynamic workflows (created during the build) |
| `contracts/` | Schemas and example files (section 6), created in step 0.4 |
| `conf/downloads.tsv` | Download manifest (10.6), written in step 0.2 |
| `.gitignore` | ClawBio's, changed in step 0.3 so the project's Claude Code files are tracked (10.9) |

ClawBio's `.gitignore` excludes the whole `.claude/` folder. Step 0.3 changes that line so the settings, subagents and saved workflows are tracked (10.9).

Keep `model` and `effort` out of ClawBio `SKILL.md` frontmatter. Claude Code accepts them there, but ClawBio's validator and the open Agent Skills format allow only `name`, `description`, `license`, `allowed-tools`, `compatibility` and `metadata` at the top level.

ClawBio skills live in `skills/`, not `.claude/skills/`. Read a skill's `SKILL.md` before using or changing it. Plugins are not available in the desktop app's WSL sessions, so this session reads skills from `skills/` directly; in a terminal session, `--plugin-dir .` would expose them as slash commands.

### 10.3 Spawning

- **Subagents** are the default. They may nest three levels below the main session.
- **Skill builds.** One `skill-builder` per skill, each in its own worktree (`isolation: worktree`), at most three at a time. Heavy validation runs (pipelines, Exomiser) go one at a time, sized from the machine profile.
- **Worktree base.** `worktree.baseRef` is set to `head`, so a builder's worktree starts from the working branch as it stands locally. The default would start it from the remote's default branch, without the contracts and the merged skills. Commit before spawning, and keep the main checkout on the working branch. A worktree is a fresh checkout: run `uv sync` in it.
- **Merging.** A builder commits on `skill/<name>` and returns the branch name. The main session reviews it, runs gate 1 (11.3) and merges one skill at a time. On a `catalog.json` conflict, regenerate the catalog, as `AGENTS.md` says; on a `uv.lock` conflict, run `uv lock` again. A skill's extra packages go in a `pyproject.toml` extra named after the skill and in its frontmatter.
- **Dynamic workflows** for fan-out with cross-checking: one `paper-reader` per source, one `evidence-judge` per gene, then independent verification of each claim. Save working scripts under `.claude/workflows/`. Default concurrency is 16 agents.
- **Detached shell jobs** for pipelines and downloads (10.4, 10.6).
- Not used: agent teams (experimental). Separate background sessions (`claude --bg`, research preview) are for the user to dispatch parallel build tracks if wanted.

### 10.4 Long-running jobs

Pipelines run for hours to days. Do not tie them to the session:

- Launch Nextflow detached (`tmux` or `setsid nohup`), with a fixed work directory under `/data/work` so `-resume` works, and outputs under `/data/runs/<run>/`. Both sit outside the repository, so removing a worktree cannot take results with it.
- Write `/data/runs/<run>/state.json`: stage, command, PID, log path, start time, last check. An absolute path outside the repository means every session and worktree finds the same file. In stage 1 a run is a validation run of one skill; in stage 2 it is a case. The download queue is a run too (`/data/runs/prefetch/`, 10.6).
- Poll with `/loop` (self-paced) or the Monitor tool; hand log reading to `pipeline-monitor`.
- Any new session must be able to continue from `state.json` alone.

Reason: in unattended sessions Claude Code stops background commands at a time limit (30 minutes by default, 2 hours at most unless raised), and background commands are not restarted when a session is resumed.

The Claude Code session itself runs in the desktop app (10.10), and pipelines run inside the distribution, detached from it. Keep WSL from stopping the distribution and Windows from restarting while jobs run (10.10).

### 10.5 Machine survey and allocation

First task of stage 0, repeated before each heavy run. Read-only.

Start from `SETUP_REPORT.md`: check that what it records is still true rather than repeat it. Record in `machine_profile.json`: CPU count and model, RAM and swap, free space and filesystem type for the work, scratch and reference directories, GPU if any, OS, container runtime and whether it runs rootless, Java, Nextflow, Python and uv, R, git, tmux, Claude Code version, and outbound access to the hosts the project needs (GitHub, container registries, Zenodo, ENA and SRA, NCBI, Ensembl, the Exomiser data host, IMPC, Alliance, Monarch). Also measure download throughput with one large file from a public data host, to estimate transfer times. On the Windows side, read without changing anything (the Windows `PATH` is not added inside the distribution, so call Windows programs by their full path): the VM's CPUs and RAM, the WSL limits in `.wslconfig`, the drive that holds the distribution's virtual disk and its free space, and the power and Windows Update settings (10.10).

Derive and write:

- `conf/machine.config` for Nextflow with `process.resourceLimits` (cpus, memory, time) set below the machine's totals, leaving headroom for the OS and the agent. For reference, the pipelines' `process_high` label asks for 12 CPUs and 72 GB per task before retries.
- Confirm the set-up's layout and its free space: `/data/refs` for references, indexes, the VEP cache and Exomiser data; `/data/inputs` for public reads and count tables; `/data/runs` for outputs and state files; `/data/work` for Nextflow work directories; `/data/containers` for container images; `/data/scratch` for temporary files. All of it is inside the distribution, never under `/mnt/c` or another Windows drive.
- Any change to `.wslconfig` or Windows settings that the checks show is needed, proposed for the user to apply (10.10).
- How many samples can run at once, and how many RNA controls can be aligned.
- A disk budget: the download manifest's total (10.6), plus each run's working space, estimated from input sizes before launch. Exomiser alone needs 100 GB free.
- Which level-2 validations run at full scale and which need a reduced route (pipeline test profile, a chromosome subset, fewer controls).

Rules: state the estimate before every heavy launch; if a run does not fit, choose the reduced route explicitly, record it in the profile and in the skill's `VALIDATION.md`, and tell the user; never truncate data silently; ask before anything that costs money.

### 10.6 Downloads ahead of time

Nothing waits on a big download. Every large file that stage 1 needs is listed and queued in step 0.2, right after the machine survey; stage 2 items are queued as soon as they are known. Large means more than 1 GB, or more than about ten minutes at the measured throughput (project default). Smaller pinned files, such as an HPO release, the HPO-to-cell-type table, GTEx expression tables or a phenopacket-store release, are fetched by the skill that needs them and cached in the references root.

**Manifest.** `conf/downloads.tsv`, committed, one row per item: what it is; release or version; source address, and the upstream document or configuration file it was taken from; expected size; published checksum, if any; destination; the step that needs it first; and whether it sits behind a sign-in, licence or access request. Addresses come from the tools' own documentation and configuration files, or from the provider's metadata, never from memory. Sizes come from the provider before anything is fetched.

**Items**, each pinned to the release this plan names:

| Item | First needed by | Note |
|---|---|---|
| Exomiser data, release 2512: phenotype data and hg38, plus hg19 for the bundled examples | Step 0.5, skill 3 | About 80 GB documented; 100 GB free required |
| Pipeline code and container images: nf-core/raredisease, nf-core/drop, nf-core/rnaseq, and nf-core/sarek while it is the stand-in | Step 0.5, skills 2 and 8 | Docker Engine is installed (set-up), so pull every image the pipelines list into its data root, `/data/containers/docker`. With Singularity or Apptainer instead, `nf-core pipelines download` has a Singularity container option and a shared cache (`NXF_SINGULARITY_CACHEDIR`). Fetch Nextflow plugins with one online run and pin their versions, as the nf-core offline guide says |
| GRCh38 FASTA and one gene annotation (GTF), shared by every tool | Skills 2 and 8 | One build and one annotation for all tools. If DROP's external GTEx counts might be used, take the annotation those counts were made with (5.2) |
| raredisease annotation resources: VEP cache and plugin files, vcfanno resources including the gnomAD frequency table, CADD indel resources, SVDB databases, rank models, repeat catalogue, mitochondrial references | Skill 2 | Take the list from the pipeline's usage notes and test configuration |
| Public trio reads (GIAB Ashkenazi trio) | Skill 2, level 2 | Full WGS for three people; probably the largest item |
| Public whole-blood RNA cohort, SRP429744 first: at least 50 samples if the disk allows, never fewer than 30 | Skill 8, level 2 | Use a standard route: nf-core/fetchngs or the existing `ena-fetch` skill |
| GTEx count tables from the DROP authors | Skill 8, fallback only | Queue only if the cohort fails its checks |
| Samples to train GermlineCNVCaller models | Skill 2, optional | Only if the user adds a CNV panel (5.2) |
| Local model weights for report parsing | Stage 2, step I6 | Once the user chooses a model |

**Order.** Sort by the step that needs each item first, and within that start the longest transfers first. The Exomiser data and the container images lead, because step 0.5 needs them. Run a few transfers at a time, within each host's published limits.

**How.** Run detached, as for pipelines (10.4), with progress in `/data/runs/prefetch/state.json`. Use only transfers that resume a partial file. Check each file against the provider's checksum, or record one on arrival when none is published. Unpack and index where needed, then make the verified files read-only.

**Where.** References go under `/data/refs` and reads and count tables under `/data/inputs` (10.5), outside the repository. Every skill configuration, worktree and run points there, so nothing is fetched twice, and removing a worktree cannot delete anything.

**Preparation that follows a download.** Slow one-off work starts as soon as its inputs land, so that it too is done before it is needed. That covers the aligner indices (raredisease documents `--save_reference` for keeping the indices it builds) and the alignment of the RNA cohort with `nfcore-rnaseq-wrapper`. It shares the machine with validation runs, one heavy job at a time, as 10.3 says.

**When something is late.** A step whose downloads are not verified does not start. The session builds the next skill instead, never sits idle on a transfer, and records the reorder in `BUILD_STATUS.md`.

**Stop and ask** when:

- a file sits behind a sign-in, a licence acceptance or an access request: list it for the user, and never sign in, accept terms or register for it;
- the manifest total does not fit the disk budget: propose what to defer or reduce;
- more disk or bandwidth would cost money.

In stage 2, cases read every reference locally. Before each integration step, check that its downloads are verified.

### 10.7 Permissions

Choose **Auto** in the desktop app's mode selector, where a classifier reviews actions, and keep it. Do not use **Bypass permissions**: Claude Code documents it for isolated machines without internet access, and this VM needs the network for references, containers and literature. Claude Code's auto mode configuration page describes how to declare trusted infrastructure, so that reference and container downloads are not held up; that page was not read for this plan. `.claude` is a protected path. Allow rules do not pre-approve writes there: in Manual mode Claude Code asks you, and in Auto mode a classifier decides. Expect that check when the session saves a workflow under `.claude/workflows/`. Administrator rights are covered in 10.10.

### 10.8 Known constraints

- The `fable` alias needs Claude Code 2.1.321 or later. Depending on the plan, Fable is billed to usage credits. Under zero data retention the Fable option is greyed out in the model picker; that matters once real data arrives, and every Fable role then falls back to `opus` at a higher effort.
- Claude Code's safety classifiers can divert a biology-flagged turn from Fable or Opus 5.5 to Opus 5; on Sonnet 5.5 the same flag ends the turn. Human disease genetics should rarely trigger this. `switchModelsOnFlag` is set to `true` so a flagged subagent switches instead of failing, and every evidence row records the model that produced it.
- Several subagents multiply token use. Use the dynamic-workflow size guideline and test fan-outs on three genes before thirty.

### 10.9 Repository and version control

No GitHub repository is needed to develop this. Git on the VM is the version control: history, branches, tags and merges all work locally, and nothing in this plan needs a remote. Worktrees branch from the local HEAD (`worktree.baseRef: head`); with no remote configured, Claude Code falls back to the local HEAD anyway.

**One repository.** A local clone of ClawBio on the VM holds everything: the new skills under `skills/`, the orchestrator in stage 2, `contracts/`, `conf/`, `scripts/` and the project files. The pipelines and Exomiser are used as pinned releases, not copied in. Data never enters the repository.

**Set-up, before stage 0.** An elevated setup session prepared the VM; its report is `SETUP_REPORT.md`. The user then cloned ClawBio into `/home/bio/src/ClawBio` with git, extracted the starter archive at its root, and copied the report there. Nothing was committed. If the starter files in the repository are older than the current archive, replace them with it before stage 0. They are untracked, so nothing is lost. Do not replace the clone with GitHub's "Download ZIP", which has no history, or with a copy on the Windows side. Then open a WSL session in the repository, because `CLAUDE.md`, the settings and the subagents load only when a session starts there.

**Set-up, in step 0.3.**

- Check `git remote -v`. If `origin` is ClawBio, rename it `upstream`. If `origin` is the user's own repository, keep it as the backup remote and add ClawBio as `upstream`. Either way, disable pushing to `upstream` (`git remote set-url --push upstream DISABLE`).
- In `.gitignore`, replace the line `.claude/` with four lines: `.claude/*`, `!.claude/settings.json`, `!.claude/agents/` and `!.claude/workflows/`. This tracks the settings, subagents and saved workflows, and keeps local permission approvals (`.claude/settings.local.json`) and worktrees (`.claude/worktrees/`) out. The set-up's entry for `.claude/worktrees/` in `.git/info/exclude` can stay. The change was tested against ClawBio's current `.gitignore`.
- Create the working branch `monogenic`, and commit the starter files, the machine profile, the download manifest and `SETUP_REPORT.md`, after checking that the report holds no credential.

**What is tracked.**

| Tracked | Not tracked |
|---|---|
| Skill code, tests, synthetic fixtures, `SKILL.md`, `VALIDATION.md` | Everything under `/data`: references, reads, Exomiser data, container images, pipeline work and outputs |
| `contracts/`, `conf/` (machine config, download manifest), `scripts/` | Run state files in `/data/runs`, which hold process IDs. Results go into `VALIDATION.md` and `BUILD_STATUS.md` |
| `PLAN.md`, `CLAUDE.md`, `BUILD_STATUS.md`, `machine_profile.json`, `SETUP_REPORT.md` | `.claude/settings.local.json` and `.claude/worktrees/` |
| `.claude/settings.json`, `.claude/agents/`, `.claude/workflows/` | `.env` files and any credential |
| `pyproject.toml`, `uv.lock` | Real upstream outputs kept as layout models (step 0.5); they stay under `/data/runs` |

**Commits.**

- A builder commits on `skill/<name>` each time the tests go green, and before it hands back. It works on that named branch, not on the branch Claude Code creates with the worktree: removing a worktree deletes the worktree's own branch but keeps any other branch and its commits.
- Merges into `monogenic` use `--no-ff`, so each skill's history stays together. Releases get annotated tags, `<name>-v<version>`.
- Changes to `PLAN.md`, `BUILD_STATUS.md` and the contracts are committed when they are made, with a message that says why.
- No uncommitted work is left at a pause or at the end of a session.
- No file over 5 MB is committed (project default). The repository check from step 0.6 enforces this.

**Backup.** A repository that exists only on the VM is lost with the VM: version control does not protect against that, and an off-machine copy does.

- In step 0.3 the session asks for a backup remote: any git remote the VM can push to and that others cannot read without permission.
- The simplest is a new, empty, private repository on GitHub or another host. Do not use a GitHub fork, because a fork of a public repository is public. A bare repository on another machine you control also works.
- The user creates it and gives the VM push access, for example a deploy key with write access. The session never handles the credential.
- With a backup set, the session pushes every branch and tag after each merge, each release and each pause (`git push backup --all` and `git push backup --tags`). Unfinished skill branches are then safe too.
- **Changed 6 December 2026, by the user's decision:** the backup repository holds a clean export instead of the fork. `scripts/export_clean_repo.py` writes only this project's files (skills, contracts, tooling, tests, conf, docs, `.claude/`) in a flat layout, with ClawBio as a submodule pinned at the upstream base commit, a patch for the upstream files we changed and a `setup.sh` that rebuilds a runnable tree. Its history is fresh, so the old commits holding the copied NegEx/ConText lists are not in it. After each merge, release and pause, the session runs the export with `--verify-into` into `/data/work/clean-repo` and pushes its `main` and the release tags (`git -C /data/work/clean-repo push backup main --tags`). Skill branches, unmerged work and the fork's full history stay on the VM only.
- Without one, the session records "local only" in `BUILD_STATUS.md` and says so again at each release.
- Disk snapshots of the VM help, but they do not replace an off-machine copy.

**Upstream ClawBio.** Take upstream changes only deliberately: merge them into a branch `sync/upstream-<date>`, run the full suite against the baseline, merge, and record it in `BUILD_STATUS.md`. To contribute skills upstream later (stage 2, step I6), create a public fork of ClawBio at that point, push only the skill branches you choose, and open pull requests from there.

### 10.10 Windows VM, WSL and the desktop app

The VM runs Windows 11 Pro, and the user drives Claude Code through the Claude desktop app. Nextflow, the containers and the nf-core tools need Linux, so the project session is a WSL session: the desktop app runs Claude Code, its tools and git inside an Ubuntu WSL 2 distribution, with Linux paths. The repository lives in the distribution's own filesystem; reaching it from Windows goes through a slow network filesystem.

**Requirements.** WSL 2 (WSL 1 is not supported), which on a virtual machine needs nested virtualization from the host; one installed distribution (Ubuntu); git inside the distribution. If WSL 2 cannot start on this VM, nothing in this plan that runs a pipeline can run here: stop and re-plan. On this VM WSL prints "Nested virtualization is not supported on this machine" at start. That concerns running virtual machines inside Ubuntu, which nothing here needs; WSL 2 itself runs.

**Where things go.** The repository is at `/home/bio/src/ClawBio`, and data is under `/data` (10.5), both inside the distribution and never under `/mnt/c` or another Windows drive (work in progress sits on a second virtual disk on C:, below). Ubuntu's virtual disk and its swap file sit in `X:\claw_bio_hackathon_2026\WSL`, on the 8 TB drive X:, so nothing large lands on the boot drive C:. The disk was moved there with `wsl --manage Ubuntu-24.04 --move` and is sized at 7.1 TB; the default limit, `defaultVhdSize`, would have been 1 TB. If the download manifest needs more than the disk allows, the session proposes enlarging it before step 0.2.

**Storage split (user, 8 December 2026).** X: is a hard drive, so work in progress moves off it. A dynamic ext4 virtual disk on C:, `C:\WSL-fast\fast.vhdx` (at most 150 GB; C: had 219 GB free), is attached with `wsl --mount --vhd ... --bare`, re-attached at each logon by a scheduled task the user created, and mounted at `/fast` (`/etc/fstab`, by label, `nofail`). Its folders are bind-mounted onto the usual paths, so no path changes: `/home/bio/src` (repository, worktrees, environments), `/home/bio/.cache`, `/data/work`, `/data/scratch`, `/data/containers/docker`. `TMPDIR` stays `/data/scratch` (set in `~/.bashrc` by the set-up), now on C:. uv's cache is `/home/bio/src/.uv-cache` (`~/.config/uv/uv.toml`): a hardlink cannot cross two bind mounts, so the cache shares the repository's mount. Moved on 8 December 2026 with `/data/runs/tools/fast_disk.sh` (stages detect, format, mount, presync, cutover, verify); `/etc/fstab` mounts `/fast` by label and the five binds with `nofail`. The original folders on X: are kept as `<name>.on-x` until the move is verified, and the empty mount points are made immutable, so an unmounted `/fast` makes writes fail instead of landing on X:. X: keeps `/data/refs`, `/data/inputs` (downloads are large sequential writes), `/data/runs` (finished results and state files) and the swap file; the clean export, `/data/work/clean-repo`, moved to C: with `/data/work` (the backup remote holds its copy of record). Exomiser's data (134 GB) stays on X: and is served from the page cache after the first run. Workflow: a job writes in `/data/work/<run>`; at the end the outputs worth keeping are copied to `/data/runs/<run>` in one pass, checksums verified, and the work folder deleted. Neither disk's media type is visible inside the VM (both report "QEMU HARDDISK, Unspecified"); the split rests on the user's statement that X: is a hard drive.

**Memory and CPUs.** By default WSL gets half of the VM's memory and all its logical processors. The set-up wrote `memory`, `processors` and `swap` in `C:\Users\<you>\.wslconfig`, leaving Windows 8 GB of RAM and a few vCPUs. Step 0.1 checks that the distribution sees these limits.

**Staying up.**

- WSL stops an idle distribution after 15 seconds by default; `instanceIdleTimeout=-1` in the `[general]` section of `.wslconfig` turns that off. The set-up was asked to set the idle timeouts so WSL never stops while processes run. Step 0.1 checks what it wrote, and the first long download confirms it.
- Keep the desktop app open while jobs run.
- Set Windows not to sleep, and stop Windows Update from restarting the VM while jobs run. A restart ends every job in WSL; jobs then continue from their state files with `-resume`.
- The setup set the power plan (no sleep, no hibernation), but its permission check blocked the Windows Update restart policy and the Defender exclusion for the WSL folder. It saved them in `C:\monogenic-setup\pending-admin-step3.ps1`. The user reviews that script, points the exclusion at `X:\claw_bio_hackathon_2026\WSL`, and runs it as administrator.

**Applying WSL settings.** A change to `.wslconfig` takes effect only after `wsl --shutdown`, which also ends the session's own Claude Code process. So the session proposes changes, and the user applies them: edit the file, run `wsl --shutdown` in PowerShell, wait a few seconds, then reopen the session. The session never runs `wsl --shutdown` and never changes Windows settings itself.

**Containers.** Docker Engine, installed inside the distribution by the set-up, with its data root at `/data/containers/docker`. Docker Desktop is not needed.

**Administrator rights.** Running the desktop app as a Windows administrator does not by itself make the WSL session root. Inside the distribution the session runs as the default user, `bio`, to whom the set-up gave passwordless `sudo`.

- The session is therefore root in the distribution, and through `/mnt/c` and Windows interoperability it can reach Windows files and programs.
- Take a snapshot of the VM before stage 0, keep Auto mode, and keep the rule that only the user changes Windows settings.

**Not available in WSL sessions.** Plugins; editing in the file pane (the session makes the changes); and possibly the integrated terminal and connectors. For anything done by hand, use the Ubuntu terminal from the Start menu.

## 11. Build sequence

Stage 0 sets up. Stage 1 builds and releases the skills one at a time. Stage 2 wires them together and starts only when the user says so.

### 11.1 Stage 0: setup

| Step | Work | Done when |
|---|---|---|
| 0.1 | Machine survey (10.5), starting from `SETUP_REPORT.md`: download throughput, the `/data` layout, and the Windows and WSL settings (10.10) | `machine_profile.json` and `conf/machine.config` exist; the user has been told what fits at full scale |
| 0.2 | Download manifest and prefetch (10.6): write `conf/downloads.tsv`, state its total size and estimated time against the disk budget, then start the queue | Queue running detached with its state file; anything that needs the user is listed for them |
| 0.3 | Repository set-up (10.9): remotes arranged, with pushing to ClawBio disabled; ignore rules changed; working branch `monogenic` with the starter files, machine profile and manifest committed; ClawBio's own test suite run once as a baseline; ask the user for a backup remote, or confirm local only | Branch exists; `git status` clean; baseline result and the backup answer recorded in `BUILD_STATUS.md`; if a backup is set, every branch and tag pushed to it once |
| 0.4 | Contracts: a schema and an example file for every entry in 6.4, each versioned on its own (1.0 frozen, or 0.9 provisional where no real output had been read) | `contracts/` committed after a `final-reviewer` pass |
| 0.5 | Upstream smoke runs, left in the background: Exomiser's bundled example once its data has arrived; `-profile test` of nf-core/raredisease and nf-core/drop; then what the four 0.9 contracts still need (their promotion criteria in `contracts/README.md`: for `outliers`, a DROP run at default cut-offs, the export of OUTRIDER's full table and gene-name mapping on a full annotation; for `must-review`, SMN output) | Each tool has run here once, or the reason it could not is recorded; real output layouts are saved outside the repository as models for fixtures; each 0.9 contract promoted to 1.0 after a `final-reviewer` pass on Fable, or its unconfirmed parts listed |
| 0.6 | Build tooling: `scripts/standalone_check.py`; a contract drift test (schema copies match `contracts/`, and each skill's copy of `contract_io.py` matches the rule fingerprints in `contracts/index.json` for the contracts it carries, computed with the canonical tooling); a contract chain test (each skill's demo output validates against the next skill's input schema); a repository check (no tracked file over the size limit, nothing copied from `/data`, no `.env` file) | All four run from the working branch and pick up each skill as it is merged |

Step 0.2 comes before everything else after the survey, so the longest transfers start first. The session does not wait for approval to start the queue, only for the items listed under "Stop and ask" in 10.6.

Step 0.5 also settles three open items early: the Phenopacket version Exomiser accepts, whether nf-core/drop 1.0.0 runs here, and the real column layouts the parsers must read. Stage 1 waits for neither 0.2 nor 0.5: only skills 9, 3, 8 and 2 need their outputs, and groups A to C mostly need small files, so stage 1 starts while the queue runs.

### 11.2 Stage 1: skills, one at a time

Default order: cheapest and least dependent first. It can be changed freely, because no skill needs another skill's code. A soft dependency means a skill uses another's output files for a larger test; it still passes level 1 on its own fixtures without them.

| Order | # | Skill | Why here | Soft dependency |
|---|---|---|---|---|
| A1 | 10 | `monogenic-evidence-integrator` | Arithmetic only; fixes the consumer side of the evidence contract | None |
| A2 | 12 | `synthetic-case-builder` | Supplies test cases to skills 1 and 3 | PhEval, phenopacket-store |
| A3 | 9 | `rna-evidence-linker` | Rules only | Output layout from the nf-core/drop test run (0.5) |
| B1 | 1 | `hpo-extractor` | First agent-read skill; small | Larger test set from 12 |
| B2 | 5 | `gene-knowledge-lookup` | Lookups only | None |
| B3 | 4 | `literature-evidence` | Largest agent-read skill | Optional facts from 5 |
| C1 | 6 | `cellxgene-census-fetch` | Small | None |
| C2 | 7 | `phenotype-expression-matcher` | Follows 6, whose slices it reads as files | Atlas slices from 6 |
| D1 | 3 | `exomiser-prioritizer` | Needs the Exomiser data queued in step 0.2 | Cases from 12 |
| D2 | 8 | `rna-expression-outliers` | Needs a public blood count matrix (9.3) | None |
| D3 | 2 | `wgs-input-checker` | Reads the layout of the step 0.5 raredisease run | None |

Groups A to C can be built two or three at a time. Group D shares the machine: write the code in parallel, run the heavy validations one at a time.

A skill's level-2 validation starts only when its downloads are verified. If they are not, build the next skill and come back; never sit idle on a transfer. Record any reorder in `BUILD_STATUS.md`.

### 11.3 Release gates

**Gate 1, merge. The skill becomes "built".**

1. Its level-1 tests pass alone (`uv run pytest skills/<name>/tests/`), and the full suite shows no failure that the baseline of step 0.3 did not have.
2. `--demo` runs from a clean checkout and writes only under `--output`. Its snapshot test exists, or `SKILL.md` says why not (a demo that needs the network).
3. `scripts/standalone_check.py <name>` passes.
4. The 18 conformance checks pass, the CLI is registered, and the regenerated catalog shows the skill at maturity tier `cli-registered`.
5. `SKILL.md` says what the skill is for on its own, with an example query that does not mention the workflow, and its `## Chaining Partners` section names the files it exchanges (6.4).
6. The contract drift and chain tests and the repository check pass.
7. The skill's branch is merged with `--no-ff`, and the merge commit includes the `BUILD_STATUS.md` update.

**Gate 2, release. The skill becomes "released".**

8. The level-2 validation (9.2) has run on the merged code. `skills/<name>/VALIDATION.md` records the command, the data and tool versions, the result and the limits, including any reduced route.
9. `final-reviewer` has reviewed every skill that scores, grades or decides assessability (1, 3, 4, 7, 9, 10). Its findings are closed or listed as known limits.
10. A sample report of this version is committed with the skill's documentation (user, 7 December 2026; every skill, every release): the skill's report on its synthetic demo or a small synthetic case, rendered to PDF, with a test that fails while the current version has none or while it no longer matches a fresh run. Skills released before this rule get one at their next release.
11. The commit is tagged `<name>-v<version>` (an annotated tag) and `BUILD_STATUS.md` is updated. If a backup remote is set, every branch and tag is pushed to it.

**Contracts still at 0.9** (proposed 6 December 2026 in `contracts/README.md`; agreed by the user on 6 December 2026, which covers the contract changes it plans after a release). Skills 2, 3, 8 and 9 are not released while a 0.9 contract they write or rest on is unpromoted. Skills 10 and 12 may be released while `must-review` (10) or `qc`, `variant-calls` and `must-review` (12) are at 0.9. When such a contract is promoted, the promotion and patch releases of 10 and 12 land in one merge; the patched skills pass gates 1 and 2 again (skill 12 with its level-2 run), `final-reviewer` on Fable reviews the promotion, and skill 10's `VALIDATION.md` says its must-review block is unvalidated until then. A promotion reopens no other skill.

A built skill is usable but unvalidated; a released skill has its level-2 result on record. Light skills pass both gates back to back; heavy ones wait their turn on the machine.

The session moves to the next skill without waiting for approval and reports each merge and release in a few lines. To make every release wait for a human look, tell it to review each skill with you.

Gate 1 covers what ClawBio's lifecycle document asks of its research tier: a valid `SKILL.md`, a script, tests, a demo and a declared code licence. Its benchmarked tier needs a published benchmark card and is out of scope. In the catalog, `status: mvp` is a curated list in `scripts/generate_catalog.py`; adding a released skill to it is the user's decision.

### 11.4 Pausing, and using a skill elsewhere

- The working branch never carries a test failure beyond the baseline of step 0.3. Unfinished work lives only on its `skill/<name>` branch.
- `BUILD_STATUS.md` holds one row per skill: state (not started, in progress, built, released), version, tag or commit, level-2 result in one line, known limits, next action. A new session reads it first.
- To pause, say so. The session commits any unfinished work on its skill branch (message starting `wip:`), leaves no uncommitted changes, updates the board, pushes to the backup remote if one is set, and lists any detached jobs still running with their state files.

Three ways to use a built or released skill in another project:

1. **From the repository's checkout, by command line:** `uv run python clawbio.py run <alias> --input <file> --output <dir>`.
2. **The whole repository as a Claude Code plugin:** start the other project's session with `claude --plugin-dir <path to a checkout>`, or add a clone or the backup remote as a plugin marketplace the way ClawBio's README does for upstream. On another machine this needs a clone, which is one reason for the backup remote.
3. **One folder, copied or symlinked:** every ClawBio skill is a plain Agent Skills folder. Put it under the other project's `.claude/skills/`, install the `clawbio` package from this repository for the Python part, and install the packages the skill's frontmatter names. `standalone_check.py` tests exactly this route.

Changes made elsewhere come back as commits on `skill/<name>`. The gates apply again and the version is bumped.

### 11.5 Stage 2: integration

Starts when the user says so. It can start with a subset: step I1 needs only skills 1, 3, 10 and 12.

| Step | Work | Done when |
|---|---|---|
| I1 | Orchestrator skeleton (skill 11) and a thin slice: report and spiked VCF through skills 1, 3 and 10 | Top 1, 5 and 10 reported on the known-gene set |
| I2 | Add evidence: skills 5, 4, 6, 7 | Ablations show what each line adds on both benchmark sets; every citation resolves |
| I3 | Add RNA: skills 8, 9 | A planted splice event moves the right gene |
| I4 | Checked inputs: skill 2 on a public aligned and annotated trio | Calls feed skill 3 unchanged; QC gates stop a mislabelled trio |
| I5 | Calibration and review | Cap sensitivity and the negative-set threshold reported; `final-reviewer` pass on the rankings |
| I6 | Hardening | Local model for report parsing, offline annotation only, licence fields, upstream PRs through a public fork (10.9); open items in section 13 closed |

Integration changes the orchestrator, not the released skills. If a skill has to change, it changes on its own branch, passes the gates again and gets a new version. A contract change bumps the contract version.

`nfcore-sarek-wrapper` covers WGS calling until skill 2 is released.

### 11.6 What this order costs

The first end-to-end ranking arrives later than it would if a thin end-to-end slice were built first, so a wrong assumption about how the skills fit together shows up later. Three guards limit that:

- The contracts are frozen before any skill is built.
- Fixtures are modelled on real tool output from step 0.5.
- The contract chain test feeds each skill's demo output to the next skill's input validator, without running any workflow.

## 12. Working rules for the agent

- Follow `AGENTS.md`: tests first, a property test for every score or parser, a known-answer test from an outside source, synthetic demo data, the reproducibility bundle, the 18 conformance checks, SKILL.md under 500 lines.
- Stage 1: one skill per branch, through the gates in 11.3. Do not build skill 11, and do not make one skill import or call another, before the user starts stage 2.
- Never type an identifier, citation, column name or threshold from memory. Thresholds trace to a cited source or are labelled "project prior".
- Evidence without a resolvable source and a matching quote scores zero.
- One skill, one task. If a skill grows a second job, split it.
- Work on a branch per skill and commit as section 10.9 says. Never push to upstream ClawBio. Push only to the backup remote the user named in step 0.3.
- Keep `BUILD_STATUS.md` current; it is how a paused build resumes.
- Queue every large download in step 0.2 and keep the queue ahead of the build. Never wait on a transfer; work on something else (10.6).
- Public and synthetic data only. Stop if anything else appears.
- Stop and ask when: a run cannot fit the machine even on a reduced route; the downloads do not fit the disk; a file needs a sign-in, licence acceptance or access request; a licence blocks a tool; a result still contradicts expectation after one investigation; a contract has to change after a skill was released; anything costs money; anything would delete data that existed before the session.
- In every report and summary, mark what was not verified and where you looked.

## 13. Open items

- *6 December 2026, input scope (user): no raw sequencing files are ingested. WGS arrives as annotated VCFs, BAM/CRAM and PED; RNA as a gene count matrix plus sample metadata. Items below about alignment, FRASER, the raredisease test profiles and the RNA cohort's alignment are moot unless the scope returns. The download queue keeps running at the user's choice.*
- Confirm which Phenopacket schema version Exomiser 15.1 accepts (step 0.5).
- Confirm nf-core/drop 1.0.0 runs FRASER2 end to end here (step 0.5), then on the public cohort on GRCh38; its `test` profile is hg19.
- Confirm strandedness and usability of SRP429744; otherwise choose another open blood cohort. *Step 0.2 (5 December 2026): 138 paired-end runs, PAXgene whole blood, stranded total RNA (TruSeq Stranded Total RNA Ribo-Zero Globin); donors have chronic diseases. Read direction to be measured after alignment.*
- Confirm whether FRASER's injection function can target a junction.
- Choose an independent annotated corpus for testing HPO extraction. None was checked today; verify availability and licence before use.
- The raredisease `test` profile skips GermlineCNVCaller, the SMN copy-number caller and ngs-bits; exercise them on the full trio.
- GermlineCNVCaller needs models trained on a panel of samples. Decide whether to add a public panel, which means more large downloads, or run without it (5.2).
- Before queuing them, check which annotation files sit behind a sign-in or a licence, for example the SpliceAI precomputed scores and CADD's terms of use. *Step 0.2: Illumina's SpliceAI scores (the only indel scores) need a BaseSpace sign-in, academic use only: not queued, listed for the user. Ensembl's SNV-only SpliceAI scores are open (model CC BY-NC 4.0). CADD v1.7 needs no sign-in and is free for non-commercial use: queued. gnomAD is CC0.*
- Choose the gene annotation for the RNA cohort before it is aligned, matching the GTEx external counts in case that fallback is needed (5.2). *Step 0.2: the GTEx counts (Zenodo 6078397) use GENCODE 29 but are unstranded poly(A), so they cannot share a DROP group with the stranded SRP429744 cohort; the fallback needs rethinking. GENCODE 29 is queued meanwhile. Also open: raredisease's interval lists match the Broad hg38 FASTA, not the NCBI no-alt set.*
- Which backup remote, if any (asked in step 0.3). *6 December 2026: local only for now; the user will raise it again.*
- Whether the set-up's WSL idle settings keep the distribution running with no window attached (step 0.1, then the first long download). *Step 0.1: `.wslconfig` holds `instanceIdleTimeout=-1` and `vmIdleTimeout=2147483647`; the first long download is running.*
- ~~The Windows Update restart policy and the Defender exclusion for `X:\claw_bio_hackathon_2026\WSL`~~ Settled 5 December 2026: the user applied both, and step 0.1 read them back. The user decided not to take a VM snapshot (10.10).
- Licences before upstreaming or any commercial use: OUTRIDER and FRASER (CC-BY-NC 4.0), Exomiser (AGPL-3.0), REVEL, AlphaMissense and the SpliceAI models (non-commercial). Declare them under `metadata.model_license` and `metadata.data_license`.
- Data and software licences for the HPO-to-cell-type table are not stated in its article.
- Reports in other languages or as scans are out of scope until asked for.

## 14. Sources and coverage

Repositories read on 5 December 2026:

- [ClawBio](https://github.com/ClawBio/ClawBio): template, catalog and `scripts/generate_catalog.py`, `AGENTS.md`, `CONTRIBUTING.md`, `README.md`, `docs/skill-lifecycle.md`, `.gitignore`, `pytest.ini`, data-handling notes, open PRs #470 and #1075
- [nf-core/raredisease 4.0.0](https://github.com/nf-core/raredisease), including its test profiles and its usage notes on reference files and offline runs
- [nf-core/drop 1.0.0](https://github.com/nf-core/drop), including its test profiles and its usage notes on external counts; [DROP 1.6.1](https://github.com/gagneurlab/drop); [FRASER](https://github.com/gagneurlab/FRASER)
- [nf-core guide to running offline](https://nf-co.re/docs/usage/offline): pipeline and container downloads, Nextflow plugins
- [Exomiser 15.1.0](https://github.com/exomiser/Exomiser), including its installation and running guides
- [PhEval](https://github.com/monarch-initiative/pheval), [phenopacket-store](https://github.com/monarch-initiative/phenopacket-store)

Claude Code documentation read on the same day: [model configuration](https://code.claude.com/docs/en/model-config.md), [subagents](https://code.claude.com/docs/en/sub-agents.md), [worktrees](https://code.claude.com/docs/en/worktrees.md), [skills](https://code.claude.com/docs/en/skills.md), [dynamic workflows](https://code.claude.com/docs/en/workflows.md), [permission modes](https://code.claude.com/docs/en/permission-modes.md), [settings reference](https://code.claude.com/docs/en/settings-reference.md), [tools reference](https://code.claude.com/docs/en/tools-reference.md), [scheduled tasks](https://code.claude.com/docs/en/scheduled-tasks.md), [advisor](https://code.claude.com/docs/en/advisor.md), [memory](https://code.claude.com/docs/en/memory.md), [running agents in parallel](https://code.claude.com/docs/en/agents.md), [agent view](https://code.claude.com/docs/en/agent-view.md), [headless mode](https://code.claude.com/docs/en/headless.md). The auto mode configuration page was not read. Also read: the [desktop app](https://code.claude.com/docs/en/desktop.md), in part, and [desktop sessions in WSL](https://code.claude.com/docs/en/desktop-wsl.md). Microsoft's WSL documentation read on the same day: [WSL configuration](https://learn.microsoft.com/en-us/windows/wsl/wsl-config) and [basic commands](https://learn.microsoft.com/en-us/windows/wsl/basic-commands). Of the settings reference, only the index entries for the worktree keys were read on this pass.

Data services named in section 5 and confirmed to offer open programmatic access: LitVar2, PubTator3, CZ CELLxGENE Census, IMPC, Alliance of Genome Resources, Monarch.

Coverage: the seven papers cited were read as an automatic summary of their full text, not the text itself, so check an exact number against the paper before reusing it; Garcia 2024 was read as a preprint, and the point tables in Strande 2017 are figures that the summary could not read. The two open ClawBio pull requests were read from their code branches, not their discussion threads. Europe PMC, UniProt, GO, Reactome, IntAct, MaveDB, GTEx and HPA were not re-checked today. The GIAB benchmark and the layout of phenopacket-store's release files were not checked today. No download size other than Exomiser's documented figure was checked; the session measures them in step 0.2. None of the Claude Code project files has been run on a real install.
