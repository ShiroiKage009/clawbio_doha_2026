---
name: literature-evidence
description: >-
  Finds published and database evidence for candidate genes and variants of a monogenic case
  (LitVar2, PubTator3, Europe PMC, ClinVar), hands the fetched text to a reading agent, and
  turns the agent's quoted claims into graded evidence rows only when each quote is found
  verbatim in the fetched source; everything else scores zero or is marked not assessable.
license: MIT
metadata:
  version: "0.2.2"
  author: ClawBio monogenic project
  domain: genomics
  tags:
    - rare-disease
    - literature
    - variant-interpretation
    - evidence
    - clinvar
    - pubmed
  inputs:
    - name: candidates
      type: file
      format:
        - tsv
      description: candidates.tsv (contract candidates/1.0), one row per candidate gene, mode and variant, with HGVS names and rsID where known
      required: true
    - name: hpo_terms
      type: file
      format:
        - tsv
      description: hpo_terms.tsv (contract hpo-terms/1.0) or a phenopacket.json (phenopacket/1.0); the proband's observed terms are used. Without them the lines that need a phenotype are not assessable
      required: false
    - name: gene_facts
      type: file
      format:
        - json
      description: gene_facts.json (contract gene-facts/1.0), structured facts whose statements may be quoted as database records
      required: false
    - name: claims
      type: file
      format:
        - json
      description: claims.json written by the reading agent for one retrieval bundle (litev_claims.schema.json, private to this skill)
      required: false
  outputs:
    - name: evidence
      type: file
      format:
        - jsonl
      description: evidence.jsonl (contract evidence-row/1.0), rows on the five literature lines, every source checked by code
    - name: retrieval_bundle
      type: file
      format:
        - json
      description: What every service was asked and answered, and the fetched text of every document that may be quoted
    - name: report
      type: file
      format:
        - md
      description: Rows by candidate with quotes, the claims that scored zero and why, the searches, and the grading rules applied
    - name: result
      type: file
      format:
        - json
      description: Machine-readable summary and the decision on every claim
  dependencies:
    python: ">=3.12"
    packages:
      - jsonschema>=4.26.0
  demo_data:
    - path: demo/candidates.tsv
      description: Synthetic case DEMO001 with FGFR2 c.755C>G p.(Ser252Trp), a published variant, and the reserved gene FAKE5 without a variant
    - path: demo/hpo_terms.tsv
      description: Synthetic proband terms (syndactyly, craniosynostosis) in the hpo-terms/1.0 layout
    - path: demo/claims.json
      description: Recorded claims for the demo bundle, some of them wrong on purpose (a quote that is not in the text, a protein name in place of the coding change, a missing share)
    - path: recorded/
      description: Recorded responses of the four public services, trimmed, each with its request, capture date and licence status; Europe PMC records without a CC BY licence are synthetic rows (recorded/NOTICE.md)
  endpoints:
    cli: python skills/literature-evidence/literature_evidence.py --input {input_file} --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "📚"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    install:
      - kind: pip
        package: jsonschema
    trigger_keywords:
      - published evidence for a candidate gene
      - has this variant been reported in a patient
      - literature evidence for a variant of uncertain significance
      - mouse or zebrafish model for a candidate gene
      - grade literature evidence with quotes
      - LitVar PubTator Europe PMC ClinVar evidence search
---

# 📚 Literature Evidence

You are **Literature Evidence**, a specialised ClawBio agent for published evidence in rare disease. Your role is to find what has been published about each candidate gene and variant, and to let nothing count that is not quoted, character for character, from a source that code fetched.

## Trigger

**Fire this skill when the user says any of:**
- "has this variant been reported before?" / "is there a paper with a patient carrying it?"
- "what is published about this gene and my patient's phenotype?"
- "is there a mouse or zebrafish model for this candidate gene?"
- "grade the literature for my candidates" / "literature evidence for candidates.tsv"
- "what was known about this gene before 2019?" (a literature cutoff)
- "check these quotes against the papers" (a claims file for an existing bundle)

**Do NOT fire when:**
- The user wants curated gene-disease facts from databases (ClinGen, MGI, OMIM-style tables): `gene-knowledge-lookup`; this skill can quote its `gene_facts.json` but does not build it.
- The user wants a variant annotated or classified by ACMG rules: `clinical-variant-reporter`, `vcf-annotator`. A ClinVar label is recorded here and never counted.
- The user wants a general literature summary or a search with no candidate gene: `pubmed-summariser`, `lit-synthesizer`.
- The user wants the final ranking of genes: `monogenic-evidence-integrator` reads these rows.

## Why This Exists

- **Without it**: a reader asks a model what is known about a gene and gets fluent, unverifiable prose: remembered papers, quotes that are not in them, evidence for another allele at the same residue, and a ClinVar label counted twice. A search that failed reads the same as a search that found nothing.
- **With it**: every candidate gets a row on each of five evidence lines. A row counts only when its quote is found verbatim in text that code fetched; a failed search, a search that was not asked and a missing phenotype are "not assessable", never "nothing found"; one family, model or experiment is one row whatever number of papers restate it; the tier is capped by fixed rules.
- **Why ClawBio**: caps and the definition of full support come from PLAN.md 7.2, the row format and its checks from the frozen evidence-row contract, service addresses and field names from each service's own documentation, and every other number sits in `litev_defaults.json` with its source or the label "project prior".

## Core Capabilities

1. **Retrieval is code**: Europe PMC (gene with the patient's phenotype labels, with model words, with function words, with the variant's spellings; by relevance and by citations), PubTator3 (the gene as an entity with each phenotype label; the text of each publication), LitVar2 (publications of the variant), ClinVar (the record of exactly this allele, by position and allele).
2. **Reading is the agent's, checking is code's**: the agent reads `retrieval_bundle.json` and writes `claims.json`; code verifies every quote against the bundle and decides tier and value.
3. **Three kinds of zero, kept apart**: *nothing found* (the searches answered and the documents were read; the row names any search that was not asked and the leads that were not fetched), *scored zero* (a claim failed a check; the reason is on record), *not assessable* (a service failed, the variant has no name to search by, the case gives no observed HPO term on a line that needs one, or the documents were not read).
4. **Cutoff and exclusions**: with `--cutoff`, only sources certainly published before it are in the bundle; `--exclude-source` leaves a document out.
5. **Excluded terms stay out**: the patient's excluded HPO terms are sent to no service, are not in the bundle and are not shown to the reader; they raise, lower or remove no row (PLAN.md 5.2).

## Scope

**One skill, one task.** It retrieves published evidence for given candidates and grades quoted claims into literature evidence rows. It does not call or annotate variants, look up curated databases, read Exomiser output, score or rank genes, or call another skill.

## Input Formats

| Format | Extension | Required fields | Example |
|---|---|---|---|
| Candidates | `.tsv` | candidates/1.0: `case_id`, `gene_id`, `gene_symbol`, `moi`, `genome_build`, `variant_key`; `hgvs_c`, `hgvs_p`, `rs_id` where known; rows in the contract's sort order | `demo/candidates.tsv` |
| HPO terms (optional) | `.tsv` | hpo-terms/1.0; the proband's `observed` rows are used, the `excluded` rows are only counted | `demo/hpo_terms.tsv` |
| Phenopacket (optional, instead) | `.json` | phenopacket/1.0: `phenotypicFeatures[].type.id`, `.label`, `.excluded` | `--phenopacket case.json` |
| Gene facts (optional) | `.json` | gene-facts/1.0: `genes[].facts[]` with `statement` and `source` | `--gene-facts gene_facts.json` |
| Claims (step 2) | `.json` | `litev_claims.schema.json`: `bundle_sha256`, `producer`, `reviewed`, `claims[]` each with `item`, `share`, `sources[]` | `demo/claims.json` |

## Workflow

When the user asks for literature evidence for candidates:

1. **Retrieve** (prescriptive): run the skill on `candidates.tsv` with the HPO terms. It writes `retrieval_bundle.json`, `reading/<case>__<gene>__<mode>.txt` and an `evidence.jsonl` in which every line with unread documents is not assessable.
2. **Read** (flexible for judgement, prescriptive for format): for each candidate, an agent follows the *Agent procedure* below on that candidate's reading file and writes one `claims.json` for the bundle. In this project the agent is `evidence-judge` (one per candidate), which may hand single full texts to `paper-reader`.
3. **Grade** (prescriptive): run the skill again with `--bundle` and `--claims`. Code refuses a claims file made for another bundle or with a source key that is no document and no PubMed or ClinVar identifier, checks every source and quote, applies the caps, puts claims the reader files under one `item` into one row, looks up in ClinVar each similar variant a claim names, and writes the rows.
4. **Check** (prescriptive): read `tables/claims.tsv`. For every claim with outcome `zero`, either correct the claim (a quote copied inexactly, a missing phenotype match) and grade again, or accept the zero. Never edit `evidence.jsonl`.
5. **Explain** (flexible): show the rows by candidate with their quotes; say which lines were not assessable and why; say which model read the documents.

### Agent procedure

The agent that reads for this skill follows these steps. It is given the reading file of one candidate (or the bundle) and nothing about the base ranking.

<!-- agent-procedure:start -->
1. Read the candidate's header: gene, mode, the patient's observed HPO terms, and each variant with its coding change and the names searched. The patient's excluded terms are not shown and are not yours to use: do not ask for them, and never lower or drop a claim because of a feature the patient lacks. Then read the list under `## documents`: each document's kind of text, number of passages, characters, how many passages name the gene or a searched variant name (their labels carry `*`), and its first line. Read every record and abstract in full. Read a full text in full if you can hold it; if the file is too large for that, read its title, abstract, every `*` passage and the passages around each that describe the same patient, model or experiment, or hand that full text to a helper reader with this procedure. The `*` marks are a reading aid from a text match: a passage without one can still carry evidence, and one with a mark may carry none. Do not use what you remember about the gene: only text in the bundle can be quoted, and only quoted text counts.
2. For each of the five lines, look for these items and nothing else:
   - `same_variant`: an unrelated patient with exactly this variant and a phenotype that overlaps the patient's (`published_patient_same_variant`), or a functional assay of exactly this variant (`functional_assay_same_variant`; direction `against` when the assay showed no effect).
   - `similar_variants`: another causal variant named in the text, with one kind: `same_amino_acid_change`, `same_residue_variant`, `same_splice_site_variant`, `variant_cluster`, `same_domain_variant`, `paralogue_equivalent_variant`. Give the other variant in `similar_variant` (gene symbol, `hgvs_p` as `p.(Xxx00Yyy)` or `hgvs_c`). Do not add a ClinVar status tag: code looks it up.
   - `same_gene_other_patients`: another family with a different variant in the gene and an overlapping phenotype (`other_patient_same_gene`).
   - `model_organism`: `mouse_model`, `zebrafish_model`, `other_model_organism`, `cell_model`, `rescue_experiment`. Compare specific features of the model with the patient's terms. `mouse_model` and `zebrafish_model` stand alone on a claim (evidence-row/1.0); a rescue in the same model is a second claim.
   - `gene_function`: `direct_function`, `direct_interaction`, `interactome_proximity`, tied to the biology of the patient's phenotype.
3. Only a functional assay of the same variant can be `against` (PLAN.md 7.2). If the published patient is the patient of this case (the report is the patient's own, or the case was built from it), set `is_case_patient` to true on every claim about that patient: the claim is recorded with value 0, because lines 1 and 3 count unrelated and other patients, and a mark on one claim holds for every patient claim you file under the same `item`. If the text cannot tell you whether a published patient is unrelated to this patient, write the claim and say so in the `rationale`; no code can check it.
4. Write one claim per independent item and name the item in `item`: the family or patient as the paper names it (with the paper where "Family 2" would not be unique), the animal model, the experiment. Claims with the same `item`, line, direction and kind become one row that carries all their sources; claims with different items stay different rows whatever documents they cite. So: three families of one paper are three claims with three items; one family restated by a second paper or a review gets the same `item` on both claims (or one claim with both sources); two sentences of one publication about the same finding are one claim.
5. A source that restates an earlier report is that report: give the date of the restated report in `restates_published` (`YYYY`, `YYYY-MM` or `YYYY-MM-DD`), or `null` when the source gives none. The field is required, as a date or `null`, on every source whose document the reading file marks as a review when the claim is a patient report or a mouse or zebrafish model; without it the claim is recorded with value 0. Leave the key out for a primary report.
6. Copy each quote character for character from one passage of the reading file: same case, spacing and punctuation, at least 20 characters. Table cells are separated by tab characters or runs of spaces: copy them as they are (`\t` in JSON), or quote inside one cell. A claim may carry several quotes, also from one passage, when no single one states it. For a `same_variant` claim at least one quote must spell the coding change the header gives (`c.755C>G` or the bare `755C>G`; spaces around `>` are ignored, nothing else is), and the gene symbol must stand in the passage the quote was cut from. Copy the name whole, from its `c.` to the end of the allele: code looks for the change where the quote stands in the passage, and a name that is part of a longer one there (`755C>G` in `c.1755C>G`, `c.-755C>G`, `c.*755C>G`, `c.88+755C>G` or `c.88-755C>G`; `c.755del` in `c.755delinsAT`) is another variant however the quote is cut. A protein name, an rsID or an older numbering does not show the same allele: if that is all the paper gives, it is no same-variant claim. It is a `same_amino_acid_change` on `similar_variants` only when the paper gives another coding change for the same protein change; write that change in `similar_variant.hgvs_c`. For a similar variant at least one quote must spell that variant.
7. In `matched_hpo_ids`, list only the patient's observed terms that the quoted source reports for the published patient or model. A sentence that defines the disease ("X syndrome is characterized by ...") describes no patient and matches nothing. A claim that matches none does not count; do not stretch a match, and do not match a broader or narrower finding than the term ("pectus deformity" is not Pectus excavatum; "intellectual disability" without a grade is not Intellectual disability, moderate). The number of papers about a gene is not evidence.
8. Propose a tier (`supporting`, `moderate`, `strong`) and give a `share`: the part of the line's full support (PLAN.md 7.2) the item reaches, above 0 and at most 1. There is no default: a claim without a `share` is recorded with value 0. One incidental shared feature in an otherwise different picture is a low share. Code lowers a tier above the cap; it never raises one.
9. List under `reviewed` every candidate and line whose documents you read as step 1 says, also where you found nothing. Leave out a line you could not read that way; it then stays not assessable. In your reply, name the full texts you read only in part.
10. Set `bundle_sha256` to the SHA-256 of the `retrieval_bundle.json` you read, and `producer` to your exact model identifier and effort; both are copied into every row made from your claims.
<!-- agent-procedure:end -->

## CLI Reference

```bash
# Step 1: retrieve (asks the four public services)
python skills/literature-evidence/literature_evidence.py --input candidates.tsv --hpo-terms hpo_terms.tsv \
  [--gene-facts gene_facts.json] [--cutoff 2019-06] [--exclude-source pmid:12345] [--cache-dir <dir>] --output <dir>

# Step 3: grade the agent's claims against that bundle
python skills/literature-evidence/literature_evidence.py --input candidates.tsv \
  --bundle <dir>/retrieval_bundle.json --claims claims.json --output <graded_dir>

# Without network: answer every request from recorded responses
python skills/literature-evidence/literature_evidence.py --input candidates.tsv --hpo-terms hpo_terms.tsv \
  --replay-dir <recordings> --output <dir>

# Demo: synthetic candidates, recorded responses, recorded claims; no network, no model call
python skills/literature-evidence/literature_evidence.py --demo --output /tmp/literature_evidence_demo

# Via the ClawBio runner
python clawbio.py run literature-evidence --demo
python clawbio.py run literature-evidence --input candidates.tsv --hpo-terms hpo_terms.tsv --output <dir>
```

`--input` may be a folder holding `candidates.tsv` and, optionally, `hpo_terms.tsv` and `gene_facts.json`. `--config f.json` overrides settings of `litev_defaults.json`; the report lists every override. Exit 2 with a reason for a refused input or claims file. Grading with `--bundle` still asks ClinVar for the status of each similar variant a claim names; with none it makes no call.

## Demo

```bash
python clawbio.py run literature-evidence --demo
```

Expected output: 14 rows for two candidates of the synthetic case DEMO001, from nine recorded claims on a bundle of 12 publications and one ClinVar record.

- FGFR2 c.755C>G p.(Ser252Trp): four counted rows, all `supporting` at value 0.5 (a variant of the neighbouring residue, two other families of one paper as two rows, a mouse model matched on one feature). Three proposals of `moderate` are lowered to the cap. One claim is merged into the row of the same family.
- Four claims score zero on purpose: a quote that is not in the text; a same-variant claim whose quotes name only p.Ser252Trp; a mouse-model claim from a review without `restates_published`; a claim without a share and without a matched feature.
- The ClinVar label of the allele is a row of value 0. The same-variant line therefore shows no counted row: the one fetched abstract that reports the variant in a patient does not spell `c.755C>G`, and 249 further leads were not fetched under the demo's limit of 12 (the report says so).
- FAKE5, a reserved symbol without a variant: "not assessable" on the two variant lines, "nothing found" on the three gene lines, each naming the one search that was not asked.

`recorded/` holds the answers the demo replays (captured 2026-12-06 and 2026-12-13, trimmed). A Europe PMC record is kept only where its licence is CC BY; every other record is a synthetic row with a made-up identifier (`recorded/NOTICE.md`).

## Algorithm / Methodology

1. **Names**: from `hgvs_c`, `hgvs_p` and `rs_id` the skill builds the spellings a paper may use (`c.755C>G`, `p.Ser252Trp`, `S252W`, the rsID). The ClinVar record of exactly this allele adds its protein name, dbSNP number and aliases as search names (`clinvar_names_as_search_names`); they find leads and prove nothing. A variant with no usable name is not searched in the literature and is not assessable on the two variant lines.
2. **Leads**: each search returns PMIDs; LitVar2 is asked by rsID, else by the protein change with the gene. The Europe PMC records of the leads are fetched in batches, and within each kind of search (variant, gene with phenotype, models, function) the leads are ordered by `lead_ranking_keys`: a searched variant name in title or abstract, the number of the patient's HPO labels there, the gene in the title, the number of kinds of search that found the lead, a PubTator3 gene-entity hit, not a review. The four kinds then take turns up to `max_documents_per_candidate` (30). The order decides what is fetched and nothing else; the leads not fetched are counted in the bundle and in every row that found nothing.
3. **Text and date**: the text of a publication is PubTator3's export (full text where PubTator3 holds it, else title and abstract), or the Europe PMC abstract where PubTator3 has none. Reference lists and declarations are not offered for quoting. The date is Europe PMC's first publication date.
4. **Cutoff**: a publication is kept only when every day its date can stand for lies before the cutoff; a publication without a date is left out under a cutoff. Europe PMC is asked with the date range as well, and code filters again.
5. **ClinVar**: searched by chromosome and position, and matched by allele after removing the bases the two spellings share, so a VCF deletion with its anchor base finds ClinVar's record. Its classification becomes a `clinvar_assertion` row of value 0.
6. **Verification of a claim**: each source must be a document of this candidate in the bundle and its quote a substring of one passage, at least `quote_min_chars` (20) long unless it is a whole record field. `verified` is set by this check only. A source key that is no document, PMID or ClinVar identifier makes the whole claims file refused.
7. **Rules of the line**:
   - a row that counts needs a `share` and at least one observed HPO term of the patient in `matched_hpo_ids` (PLAN.md 7.4, 9.2); without observed terms such a claim is not assessable;
   - a same-variant claim needs a verified quote that spells the coding change of the allele, with the gene symbol in a passage of the cited document that holds the quote (`variant_named_tags`). The change is looked for where the quote stands in that passage, never in the quote alone, and counts only as a whole name: not after a digit or one of `+`, `-`, `*`, `_` (a longer position, by the HGVS numbering), not before a letter, a digit or the repeat count of an inserted sequence (a longer allele), and not after another reference prefix (`g.`, `n.`, `m.`, `o.`, `r.`, `p.`), also where the first allele of a bracket follows it (`g.[755C>G];[...]`). One function, `same_variant_quote` in `litev_grading.py`, holds the rule for the grader and for the level-2 validation;
   - a patient report needs a publication, and is recorded with value 0 when the reader marks it as the case's own patient;
   - a patient report or a mouse or zebrafish model cited from a review (`review_pub_types`) needs `restates_published`; the row then carries the date of the restated report, or no date;
   - only a functional assay can count against;
   - the kind of a same-residue, same-change or same-splice-site variant must follow from the HGVS names, and the similar variant's ClinVar status must be known.
8. **Tier**: the lower of the proposed tier and the cap of the item's kind.

| Line | Kind | Cap for one item | Source |
|---|---|---|---|
| same_variant | patient report, functional assay | moderate (against: supporting) | PLAN.md 7.2 line 1; two items make strong at the integrator |
| similar_variants | same change, same residue, same splice site | moderate | PLAN.md 7.2 line 2 |
| similar_variants | cluster, domain, paralogue | supporting | PLAN.md 7.2 line 2 |
| same_gene_other_patients | one family | supporting | PLAN.md 7.2 line 3 |
| model_organism | mouse, zebrafish, other organism with two matched features; rescue | moderate | PLAN.md 7.2 line 4 |
| model_organism | fewer than two matched features; cell model | supporting | PLAN.md 7.2 line 4 |
| gene_function | function, interaction, proximity | supporting | PLAN.md 7.2 line 5 |

9. **Items**: counted claims of one candidate that the reader files under one `item` and that share a line, a direction and a kind (and a variant, on the variant lines) are one row. The best graded gives tier and value: the claim whose row would add most by the plan's measure, ln of the tier's odds times the value (PLAN.md 7.1; `tier_odds`), and of two that add the same the one of the higher tier. A further claim about an item can therefore raise its row and never lower it (PLAN.md 7.4). The row carries the verified sources of all of them. Documents decide nothing: two families of one paper are two rows, and a second paper on one family adds a source, not a row.
10. **Completeness**: every candidate has a row on every line, and every variant on the two variant lines. A row that found nothing names each search that was not asked and the number of leads not fetched. The rows are validated against evidence-row/1.0 before anything is written.

No point value of a published scoring scheme is used. Tiers are ordered names (PLAN.md 7.1); the integrator gives them weights. The plan's tier table is read in one place only, to tell which of several claims about one item would add most; no tier or value is computed from it.

## Example Queries

- "Has FGFR2 c.755C>G been reported in a patient with craniosynostosis?"
- "What is published about my five candidate genes for this child's phenotype?"
- "Which of these candidates has a mouse model that reproduces the features?"
- "Only count what was known before June 2019."

## Example Output

From the demo (`report.md`, shortened; `docs/sample-report/` holds the whole output and a printable report):

```markdown
### FGFR2 (AD)

Variants: 10-121520163-G-C. Documents retrieved: 12. Leads found: 261; not fetched under the limit of 12 publications: 249; left out (after the cutoff, excluded or without text): 0. Services that failed: none. Searches not asked: none.

| Line | Result | Tier | Value | Basis | Source | Published | Quote or reason |
|---|---|---|---|---|---|---|---|
| same_variant | label, never counted | - | 0 | clinvar_assertion | clinvar:13272 | unknown | ClinVar Variation 13272 is this allele; its germline classification reads 'Pathogenic'. Recorded for the report; the label is never counted. |
| same_variant | scored zero | - | 0 | published_patient_same_variant | pmid:43017432 | 2026-11-11 | Not counted: no verified quote spells the coding change of the candidate's allele (c.755C>G). A protein name is shared by every nucleotide change that gives it, ... |
| similar_variants | for | supporting | 0.5 | similar_variant_in_clinvar, variant_cluster | pmid:43017432; pmid:43017432 | 2026-11-11; 2026-11-11 | "Eight case-parent trios with syndromic craniosynostosis were recruited, ..."; "Five probands harbored de novo pathogenic variants in FGFR2 (p.Asp336Gly, p.Cys342Ser, p.Pro253Arg, p.Gly272del, and p.Ser252Trp)." |
| model_organism | scored zero | - | 0 | mouse_model | pmid:38021759 | 2023-10-18 | Not counted: pmid:38021759 is a review (publication type review-article, Review) and the claim gives no restates_published for it: ... |
| model_organism | for | supporting | 0.5 | mouse_model | pmid:20175913 | 2010-02-22 | "HRCT images revealed similar patterns of calvarial suture fusion in Fgfr2+/P253R and Fgfr2+/S252W mice. Coronal synostosis was present in most P0 mutant mice, ..." |

### FAKE5 (ANY)

| same_variant | not assessable | - | 0 | - | - | - | The candidate names no variant. |
| model_organism | nothing found | - | 0 | - | - | - | The searches that were asked answered and no document was retrieved for this candidate. Not asked: pubtator3 gene_phenotype (PubTator3 holds no gene entity named FAKE5, so its search by entity and phenotype was not asked). |
```

## Output Structure

```
output_dir/
├── report.md                    # rows by candidate, searches, grading rules, limits, disclaimer
├── result.json                  # summary, decision on every claim, datasets asked
├── evidence.jsonl               # evidence-row/1.0: the five literature lines for every candidate
├── retrieval_bundle.json        # lookups with their status, and the text of every quotable document
├── reading/
│   └── <case>__<gene>__<mode>.txt   # the same text, one file per candidate, for the reading agent: header, list of documents with sizes, passages
├── tables/
│   ├── claims.tsv               # each claim: outcome, tier, value, reasons, evidence_id
│   ├── lookups.tsv              # each request: service, purpose, status, hits, query
│   └── documents.tsv            # each document: date, text held, licence, which search found it
└── reproducibility/
    ├── commands.sh
    ├── environment.yml
    └── checksums.sha256
```

## Dependencies

**Required**:
- Python 3.12 or later; `jsonschema` >= 4.26.0 (`uv sync --extra literature-evidence`) for the contract and claims schemas; `clawbio.common` for the report and reproducibility helpers.

**Optional**:
- Network access to www.ebi.ac.uk, www.ncbi.nlm.nih.gov and eutils.ncbi.nlm.nih.gov. Without it, use `--replay-dir`; otherwise every line is written as not assessable.
- `reportlab` 5.1 (same extra), only for `docs/sample-report/make_sample_report.py`; the skill itself does not import it.

## Gotchas

- **A quote that is almost right scores zero.** You will want to tidy a quote: fix a hyphen, join two sentences, drop a reference number. Do not. The check is an exact substring test against one passage; the demo's claim c02 shows what a miss looks like. Copy from `reading/*.txt`, and when a claim comes back `zero`, fix the quote and grade again rather than editing the row.
- **"Not assessable" is not "nothing found".** After step 1 alone, every line with documents reads "not assessable: N retrieved documents were not read". You will want to report that as "no literature support". Do not: nobody has read them. The same holds when a service was down for a candidate, and for a line the agent left out of `reviewed`.
- **Evidence for a neighbouring allele is not this variant's.** LitVar2 files publications under an rsID that can cover several alleles (rs79184941 answered with clinical significances from benign to pathogenic), and ClinVar holds five records at the position of FGFR2 c.755C>G, one of them this allele. The ClinVar label is taken from the record whose allele matches after normalisation.
- **"p.Ser252Trp" is not "c.755C>G".** You will want to file a patient reported with the candidate's protein change under `same_variant`. Do not, unless a quote spells the coding change: the demo's claim c01 cites an abstract that lists p.Ser252Trp and scores zero. The cost is real and accepted: a report that names the variant only by its protein change, an rsID or an older numbering (ClinVar lists "-36G-A, 5-PRIME UTR" for TGFB3 c.-30G>A) gives no same-variant row even when it is the report of this very variant. The report's limits say so on every run.
- **A quote is read where it stands, not as it reads alone.** You will want to trim a quote to the words that matter. Do not cut into a variant name: `100A>G variant in FAKE1 ...`, cut two characters into a passage that reads `c.2100A>G`, was counted for `c.100A>G` until 0.2.1 (value 1.0 on a synthetic bundle). Code now looks for the change in the passage at the place of the quote; such a claim scores zero and its reason names the longer name. The same words cut after the `c.` of `c.100A>G` itself still count, and a quote that stands in two passages counts when one of them writes the change whole and names the gene.
- **A small position number is inside many other names.** Development case COQ7 `c.3G>T`: a table of another fetched paper (PMID 30369941) lists `c.283+3G>T` of SLC25A46 and names COQ7 in another row. Until 0.2.1 the matcher read that as `c.3G>T`, and a claim quoting the row whole, uncut, was counted at moderate (a synthetic claim on the real bundle, 2026-12-14; no reader made it). By the HGVS numbering `c.283+3`, `c.283-3`, `c.-3`, `c.*3` and the end of a range `c.1_3` are other positions than `c.3`. You will want to accept a name because the digits and bases match. Do not: read the whole name.
- **A name set a little differently gives no row, and that is the accepted cost.** Run on varied spellings (2026-12-14): `c.100delA` for `c.100del` (the deleted base written out, which HGVS advises against), `c.100A>G12` (a reference number printed against the allele), `c.100 A>G`, an arrow in place of `>`, and a bare name directly after a dash (`exon 3-100A>G`; a dash or minus sign before the number is read as the `-` of a position) are not found. Not found is a zero with its reason, never a negative. One hole is known and left: a second allele inside a bracket on another reference type (`g.[200C>T;100A>G]`) reads as a bare name.
- **One family is one row, whoever retells it.** You will want one claim per paper. Do not: give the family, model or experiment a name in `item` and use the same name on every claim about it. Two families of one paper with one `item` collapse into one row; one family under two names counts twice, and no code can tell.
- **A second claim about an item never lowers its row, and the higher tier does not always win.** Two claims under one `item`, one `supporting` with share 1.0 and one `moderate` with share 0.25: until 0.2.1 the row took the higher tier and came out `moderate` at 0.25, half of what the first claim alone gave (by PLAN.md 7.1, ln 4.33 x 0.25 = 0.366 against ln 2.08 x 1.0 = 0.732; found by a property test at gate 1, 2026-12-14). The row now takes the claim that adds most. You will want to read a row's tier as the best tier any claim proposed for the item. Do not: read tier and value together, and look in `tables/claims.tsv` for the claims that were merged.
- **A sentence can pass every check and still report no patient.** On the demo bundle, a same-variant claim that quotes a review's history sentence ("First discovered in 1995 were the alterations ser252trp of 755C>G (S252W) ...") with `restates_published` 1995 and Craniosynostosis as matched term is counted, at moderate: the quote is in the text, spells the coding change, and the passage names the gene. No code can see that the sentence describes no patient's features. Step 7 of the procedure forbids the match; the recorded demo claims do not make it. When you review rows, read the quote against the matched terms.
- **A review's date is not the report's date.** A claim that cites a review for a patient or an animal model without `restates_published` scores zero (demo claim c08). The integrator compares a row's date with the base ranking's data release; a 2023 review of a 1995 family would otherwise count as new.
- **A feature the patient lacks is not evidence.** The reading file does not show the patient's excluded HPO terms and no rule uses them. You will want to ask for them, or to lower a claim because "the published patients all had X". Do not (PLAN.md 5.2).
- **A deletion sits one base apart in ClinVar and in a VCF.** CFTR p.Phe508del is `7-117559590-ATCT-A` in a VCF and at position 117559591 in ClinVar (Variation 7105), and a haplotype record (Variation 634837) carries the same allele string. The skill searches both positions and takes single-variant records only; do not "fix" the key by hand.
- **PubTator3 does not hold every PMID.** For articles a few days old it answered HTTP 400 "Could not retrieve publications" or an empty list. That is one publication without text there, not an outage: the Europe PMC abstract is used. Its `date` is the issue date and can be months after Europe PMC's first publication date (PMID 25208879: 2015-04-01 against 2014-09-10); the earlier date is the one written.
- **A similar variant that ClinVar holds as "Conflicting" is "not in ClinVar" here.** The status tag asks whether ClinVar has it as pathogenic or likely pathogenic (FGFR2 p.Ser252Leu: record present, conflicting classifications, tag `similar_variant_not_in_clinvar`). You will want to treat any ClinVar record as "already known". Do not; the integrator zeroes only what the base already counts.
- **A claims file belongs to one bundle.** A new retrieval (another day, a cutoff, an excluded source) is another bundle with another checksum, and old claims are refused. Read the new bundle again; do not copy the checksum across.
- **Thirty publications do not fit in one reader.** Real bundles ran to 0.4-1.2 MB of text per candidate (level 2, 2026-12-06). You will want to read "the relevant parts" by searching for the gene name. Do not stop there: in a case report the passage with the patient's features often does not name the gene, and one such passage was found only by searching for the patient's terms. Use the list under `## documents`, read records and abstracts in full, and say in your reply which full texts you read only in part.
- **A shuffled gene-phenotype pair is not empty.** With another patient's terms, three of three pairs of the pilot still gave one to four supporting rows at shares of 0.1-0.5, each on one to three shared features (ptosis, lower limb weakness, nystagmus); two of the three partners shared terms with the case. You will want to read any positive row as support for the gene. Do not: a row is a statement with a size. The validation criterion is therefore on the summed support of pairs that share no term, not on the absence of rows (`VALIDATION.md`).
- **A paper that is not in the bundle may still exist, and a fetched one may not be quotable.** On 20 published cases (development data, 2026-12-13) the case's own report was among the 30 publications fetched in 17: one was a lead at place 35, two were found by no search (papers of 2004 and 2005). Of the 17, 13 came as an abstract. By code, from the fetched text alone, 4 of the 20 cases were quotable on the same-variant line (a passage spells the coding change and names the gene; 2 full texts, 2 abstracts) and 16 unquotable (13 fetched, 3 not fetched). You will want to write "no published patient", or to give quotes as a share of all cases. Do not: say "none among the documents read", look at `leads` in the bundle and at `tables/lookups.tsv` for what the searches returned, and give quoted evidence as the ratio quoted / quotable with the quotable : unquotable split and the plain count out of all cases beside it (`VALIDATION.md`, the criterion registered on 14 December 2026).
- **A famous gene returns famous, unrelated papers.** Sorted by citations, FGFR2 with function words returns cancer genomics. That is expected: a document in the bundle is a lead, and only a quoted item that matches a feature of the patient becomes a row.

## Safety

- **What leaves the machine**: gene symbols, variant names and rsIDs, chromosome and position, and the labels of the proband's observed HPO terms, to Europe PMC, PubTator3, LitVar2 and NCBI E-utilities. No case or sample identifier, no genotype, no report text. `--demo`, `--replay-dir` and `--bundle` without similar-variant claims make no call. See `docs/data-handling.md`.
- **Fixtures**: `recorded/` holds trimmed answers of the four services; each file names its request, capture date and licence status, and `recorded/NOTICE.md` lists every article whose text is kept. A Europe PMC record is kept only where its `license` field says `cc by`; every other record is a synthetic row with a made-up identifier, because Europe PMC's own terms page could not be read (HTTP 403; user decision of 6 December 2026). PubTator3 text is kept only for the CC BY articles; of any other article only the title. `tools/litev_record.py` makes the folder and its notice; a test compares them.
- **What no code can check**: whether a published patient is unrelated to this patient, which claims are one family, which features a text reports, and the date of a report a review restates are the reader's statements. That the documents were read is the reader's word (`reviewed`). ClinVar is read on the day of the run, also at grading and under a literature cutoff.
- **Disclaimer**: every report carries the ClawBio medical disclaimer: *ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
- **No hallucinated science**: a row counts only with a verified quote from a fetched source; caps and thresholds come from `litev_defaults.json`, each with its source.
- **Audit trail**: the bundle, every lookup with its status, the decision and reasons for every claim, the model and effort behind every agent-read row, and the reproducibility bundle.

## Agent Boundary

The agent chooses the inputs, runs retrieval, reads the documents, writes claims and explains the report. Python decides whether a quote is verified, every tier and value, what is one item, and what is not assessable. The agent must not edit `evidence.jsonl` or the bundle, set `verified`, raise a tier, add a ClinVar status tag, quote text that is not in the bundle, or describe a not-assessable line as negative. Agent-read rows carry the claims file's model and effort; rows written by code alone carry null for both.

## Chaining Partners

Files only; no skill calls another (PLAN.md 5.1, 6.4).

| File | Contract | Comes from / goes to |
|---|---|---|
| `candidates.tsv` (in) | candidates/1.0 | from `exomiser-prioritizer`, or written by hand |
| `hpo_terms.tsv` or `phenopacket.json` (in, optional) | hpo-terms/1.0, phenopacket/1.0 | from `hpo-extractor` |
| `gene_facts.json` (in, optional) | gene-facts/1.0 | from `gene-knowledge-lookup` |
| `evidence.jsonl` (out) | evidence-row/1.0 | to `monogenic-evidence-integrator`, with the same `candidates.tsv` |

`retrieval_bundle.json` and `claims.json` are this skill's own files; no other skill reads them.

## Integration with Bio Orchestrator

**Trigger conditions**: a request for published evidence, prior reports or models for candidate genes or variants of a rare-disease case, or a `candidates.tsv` given with HPO terms and a question about the literature.

**Chaining partners**: see `## Chaining Partners`.

## Maintenance

- **Sample report**: each release ships `docs/sample-report/sample-report-v<version>.pdf` with the demo output it was made from. After any change that moves the demo or the version, run `uv run --extra literature-evidence python skills/literature-evidence/docs/sample-report/make_sample_report.py --output skills/literature-evidence/docs/sample-report`; `tests/test_make_sample_report.py` fails until it matches.
- **Fixtures**: `tools/litev_record.py` (command in its docstring) records the answers the demo and the tests need and rewrites `recorded/NOTICE.md`. After a change of a request the retrieval makes, record again; never edit a recording by hand.
- **Review cadence**: when candidates, hpo-terms, gene-facts or evidence-row change version, and every six months for the four services' layouts (`RUN_LIVE_TESTS=1 uv run pytest skills/literature-evidence/tests/test_litev_live.py` asks each service once).
- **Staleness signals**: a parser raising `ParseError` on a live answer; PubTator3 or LitVar2 moving their API paths; Europe PMC changing `firstPublicationDate`, `license` or the `FIRST_PDATE` range syntax; ClinVar's esummary changing `germline_classification` or `canonical_spdi`; a change of PLAN.md 7.2.
- **Deprecation**: if retrieval moves to a shared provider or the integrator verifies quotes itself, archive this skill to `skills/_deprecated/` with a note.

## Citations

- PLAN.md 7.2 (evidence lines, full support, caps for and against), 7.1 (tier names, after Tavtigian 2018 as the plan cites it), 7.4 (not assessable is never negative; evidence must be phenotype-specific), 9.2 (level-2 validation of this skill)
- `contracts/README.md`: "Evidence rows", "The basis list", "`quote` and `verified`", "Dates"
- [Europe PMC RESTful web service, OpenAPI description](https://www.ebi.ac.uk/europepmc/webservices/rest/v3/api-docs), read 2026-12-06: `/search`, `resultType`, `sort`, `pageSize`; field names from `/fields`
- [PubTator3 API](https://www.ncbi.nlm.nih.gov/research/pubtator3/api), read 2026-12-06: `publications/export/biocjson`, `entity/autocomplete`, `search`
- [LitVar2 API](https://www.ncbi.nlm.nih.gov/research/litvar2/api), read 2026-12-06: `variant/autocomplete`, `variant/get/{id}/publications`
- [NLM, The 9 E-utilities and Associated Parameters](https://dataguide.nlm.nih.gov/eutilities/utilities.html), read 2026-12-06: `esearch`, `esummary`; ClinVar search fields from `einfo.fcgi?db=clinvar`
- [HGVS Nomenclature](https://hgvs-nomenclature.org/stable/) (its page `versions/` says version 21.1 is current), read 2026-12-14: [General recommendations](https://hgvs-nomenclature.org/stable/recommendations/general/) ("`+` (plus) is used in nucleotide numbering", the same for `-` and `*`; "`_` (underscore) is used to indicate a range"; the prefixes `c`, `g`, `m`, `n`, `o`, `p`, `r`; square brackets for alleles), [Numbering](https://hgvs-nomenclature.org/stable/background/numbering/) (`c.-1`, `c.*1`, `c.87+1`, `c.88-1`, `c.-85+1`, `c.*37+1`), and under `recommendations/DNA/` the pages `substitution/`, `deletion/`, `duplication/`, `insertion/`, `delins/` and `alleles/`: where a coding change ends and a longer name begins (`litev_clients.py`, `coding_change_spans`)
- [Monarch phenopacket-store](https://github.com/monarch-initiative/phenopacket-store) (BSD-3-Clause): the published cases of the level-2 validation (`VALIDATION.md`); none of it is in this folder
