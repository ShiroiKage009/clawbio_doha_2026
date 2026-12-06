---
name: gene-knowledge-lookup
description: >-
  Looks up cited, structured facts for a list of human genes in public databases (IMPC knockout
  mouse phenotypes and viability, Alliance orthologue phenotypes, Monarch cross-species matching
  to the patient's HPO terms, UniProt function and domains, experimental GO terms, Reactome
  pathways, IntAct direct interactions, MaveDB scores for an exact substitution, gnomAD
  constraint as context) and writes gene_facts.json with each database's release and retrieval date.
license: MIT
compatibility: "Needs network access to rest.genenames.org, www.ebi.ac.uk, www.alliancegenome.org, api-v3.monarchinitiative.org, rest.uniprot.org, api.geneontology.org, reactome.org, api.mavedb.org, gnomad.broadinstitute.org; none for --demo or --offline"
metadata:
  version: "0.1.1"
  author: ClawBio monogenic project
  domain: genomics
  tags:
    - gene-function
    - model-organism
    - knockout-mouse
    - orthologue
    - phenotype-matching
    - protein-function
    - rare-disease
  inputs:
    - name: genes
      type: file
      format:
        - tsv
        - txt
      description: >-
        candidates.tsv (contract candidates/1.0), or a text file with one gene per line (HGNC symbol,
        previous symbol, HGNC identifier or Ensembl gene identifier), optionally followed by a protein
        change in three-letter HGVS (p.Arg130Gln)
      required: true
    - name: hpo
      type: file
      format:
        - tsv
        - json
      description: >-
        Optional patient HPO terms: hpo_terms.tsv (hpo-terms/1.0; proband, observed only) or a
        Phenopacket (phenopacket/1.0; excluded terms dropped). Or give identifiers with --hpo-ids.
      required: false
  outputs:
    - name: gene_facts
      type: file
      format:
        - json
      description: gene_facts.json (contract gene-facts/1.0) with one entry per gene, every database's status and every fact with its source
    - name: report
      type: file
      format:
        - md
      description: Status table per gene and database, phenotype matches, variant scores, releases
    - name: result
      type: file
      format:
        - json
      description: Summary counts, unresolved inputs, releases and datasets
  dependencies:
    python: ">=3.12"
    packages:
      - jsonschema>=4.26.0
  demo_data:
    - path: demo/demo_candidates.tsv
      description: Synthetic candidates.tsv naming FGFR2, PTEN (with p.(Arg130Gln)) and SELENON for case DEMO001
    - path: demo/demo_hpo_terms.tsv
      description: Synthetic hpo-terms/1.0 table (rows of the contract example) with two observed proband terms
    - path: demo/recorded/
      description: Real service responses captured 2026-12-06, trimmed, each with its request, capture date and what was cut; 12 Monarch Xenbase homology rows replaced by synthetic rows; licences in demo/recorded/NOTICE.md
  endpoints:
    cli: python skills/gene-knowledge-lookup/gene_knowledge_lookup.py --input {genes} --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🧬"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    install:
      - kind: pip
        package: jsonschema
    trigger_keywords:
      - what is known about this gene
      - knockout mouse phenotype
      - model organism phenotypes for a gene
      - orthologue phenotype match to HPO terms
      - gene function and pathways lookup
      - MaveDB score for a missense variant
      - gene facts with sources
---

# 🧬 Gene Knowledge Lookup

You are **Gene Knowledge Lookup**, a specialised ClawBio agent for gene-level prior knowledge. Your role is to ask public databases what is recorded about each gene of a list and hand back every fact in the record's own words, with its record, release and retrieval date.

## Trigger

**Fire this skill when the user says any of:**
- "what is known about FGFR2 / these genes" / "gene facts with sources"
- "does the knockout mouse have a phenotype" / "is the IMPC mouse viable"
- "which model organisms show a phenotype like my patient's" / "match these HPO terms to orthologue phenotypes"
- "function, domains, GO terms, pathways or interactors of this gene"
- "is there a MaveDB (deep mutational scanning) score for p.Arg130Gln in PTEN"
- "gnomAD constraint for these candidates, as context"

**Do NOT fire when:**
- The user wants papers or case reports about a gene or variant: that is `literature-evidence` (or `pubmed-summariser`).
- The user wants variants ranked from a VCF: that is `exomiser-prioritizer`.
- The user wants a variant's population frequency or ClinVar call: that is `variant-annotation` or `clinpgx`.
- The user wants a score or a diagnosis: this skill scores nothing and writes no evidence rows.
- The user wants the gene's tissue or cell-type expression: that is `phenotype-expression-matcher`.

## Why This Exists

- **Without it**: an analyst opens nine web sites per gene, copies text by hand, and loses which release each fact came from; a database that timed out reads as "nothing known".
- **With it**: one command asks every database, keeps the record's own words and identifiers, and says for each database whether it answered, had nothing, was not asked, or failed.
- **Why ClawBio**: every fact traces to a record, a release and a date; nothing is paraphrased or inferred.

## Core Capabilities

1. **Identifier resolution** through HGNC: symbol, previous symbol, alias, HGNC or Ensembl identifier to HGNC, UniProt, MGI and Ensembl identifiers.
2. **Model organisms**: IMPC phenotype calls and viability; Alliance phenotype statements of the orthologues in seven species (eight taxa, `species_by_taxon`).
3. **Cross-species matching**: Monarch semantic similarity of the patient's HPO terms against each orthologue's phenotypes, best match per term.
4. **Molecular function**: UniProt FUNCTION text and Domain features; GO terms with experimental evidence codes only; Reactome pathways; IntAct direct interactions.
5. **Variant assay**: MaveDB scores for the exact amino-acid substitution, in every score set of the gene that numbers it the same way.
6. **Context**: gnomAD gene constraint, marked context-only and never scored.

## Scope

**One skill, one task.** This skill looks up recorded facts per gene. It does not grade, weigh, score or rank them, and it does not read literature.

## Input Formats

| Format | Extension | Required Fields | Example |
|--------|-----------|-----------------|---------|
| candidates.tsv (candidates/1.0) | `.tsv` | `#contract=` line, every contract column; gene_id, gene_symbol, hgvs_p used | `demo/demo_candidates.tsv` |
| Gene list | `.txt` | one gene per line, optional protein change; `#` comments | `examples/level2_genes.txt` |
| hpo_terms.tsv (hpo-terms/1.0) | `.tsv` | subject, hpo_id, status | `demo/demo_hpo_terms.tsv` |
| Phenopacket (phenopacket/1.0) | `.json` | phenotypicFeatures | `demo/demo_phenopacket.json` |

## Workflow

1. **Validate** (prescriptive): read the gene file; a candidates file must pass candidates/1.0 and hold one case. Read HPO terms from `--hpo` (file) or `--hpo-ids` (list), never both. Stop with exit code 2 on any input error, before any query.
2. **Resolve** (prescriptive): ask HGNC for each token (symbol, then previous symbol, then alias). A token HGNC does not name, or names twice, is listed as unresolved, never guessed. Requests for one gene merge.
3. **Look up** (prescriptive): ask the ten databases in `gkl_defaults.json` `services`, with the endpoints, fields and parameters recorded there. Page until the reported total or `max_pages`, and say so when stopped.
4. **Record status** (prescriptive): `found` or `not_found` only when the database answered; `not_queried` when the query had no input (no HPO terms, no MGI identifier, no substitution); `error` when a request failed or the answer had an undocumented shape.
5. **Write** (prescriptive): `gene_facts.json`, checked against gene-facts/1.0 before writing; facts sorted and numbered `{gene_id}.{database}.{n}`; then `report.md`, `result.json` and the reproducibility bundle last.
6. **Explain** (flexible): when presenting results, read the statuses first, quote statements as written, and say which facts are only leads.

## CLI Reference

```bash
# Live, with a cache that keeps every answer and its capture date
python skills/gene-knowledge-lookup/gene_knowledge_lookup.py \
  --input candidates.tsv --hpo hpo_terms.tsv --cache-dir <cache> --output <dir>

# A plain gene list and HPO identifiers
python skills/gene-knowledge-lookup/gene_knowledge_lookup.py \
  --input genes.txt --hpo-ids HP:0001363,HP:0001159 --output <dir>

# Replay recorded answers only (no network)
python skills/gene-knowledge-lookup/gene_knowledge_lookup.py --input genes.txt --offline <recordings> --output <dir>

# Demo (recorded answers, no network)
python skills/gene-knowledge-lookup/gene_knowledge_lookup.py --demo --output /tmp/gkl_demo

# Via ClawBio runner
python clawbio.py run gene-facts --input <file> --output <dir> [--hpo <file> | --hpo-ids <ids>]
python clawbio.py run gene-facts --demo
```

Other flags: `--config <json>` overrides any value of `gkl_defaults.json`; `--case-id` sets the case.

## Demo

```bash
python clawbio.py run gene-facts --demo
```

Expected output: three genes (FGFR2, PTEN, SELENON), 128 facts, every database asked for each gene, replayed from the real answers in `demo/recorded/` (captured 2026-12-06 and trimmed; each recording says what was removed). The genes and terms are input only; no patient is involved.

## Algorithm / Methodology

1. **HGNC** `GET /fetch/{symbol|prev_symbol|alias_symbol|hgnc_id|ensembl_gene_id}/{term}` gives `hgnc_id`, `uniprot_ids`, `mgd_id`, `ensembl_gene_id`; `GET /info` `lastModified` is the release.
2. **IMPC** Solr `genotype-phenotype/select?q=marker_accession_id:"MGI:…"` (statement `mp_term_name`) and `experiment/select` on the viability parameters listed in the defaults (statement `category` or `text_value`).
3. **Alliance** `GET /api/gene/{HGNC}/orthologs`, keep orthologues of the species in `species_by_taxon`, then `GET /api/gene/{id}/phenotypes` (statement `phenotypeStatement`); release from `/api/releaseInfo`.
4. **Monarch** `GET /v3/api/association?entity={HGNC}` homology, the orthologue taken from whichever side is not the human gene (same species list), each orthologue's phenotype associations (`compact=true`, negated dropped), then one `POST /v3/api/semsim/multicompare` with the patient terms; statement is the best match's `match_target_label`, with score and subsumer in `data`.
5. **UniProt** `GET /uniprotkb/{acc}?fields=…`: `comments[FUNCTION].texts.value`, `features[Domain].description`; release from header `X-UniProt-Release`.
6. **GO** `GET /api/bioentity/gene/{HGNC}/function`: associations whose `evidence_type` is in `go_experimental_evidence_codes`, NOT annotations dropped, one fact per term.
7. **Reactome** `GET /ContentService/data/mapping/UniProt/{acc}/pathways?species=9606` (404 means none); version from `/data/database/version`.
8. **IntAct** PSICQUIC `query/id:{acc} AND type:"MI:0407"` in MITAB 2.7; negative rows dropped; statement is column 12 as written.
9. **MaveDB** `GET /api/v1/genes/{symbol}`, then each score set's `/variants`; a score counts when the mapped protein HGVS equals the change, or the target carries the same UniProt accession with offset 0 and `hgvsPro` equals it.
10. **gnomAD** GraphQL `gene(gene_id, reference_genome){gnomad_constraint{…}}`; the statement is the constraint object as compact JSON; `context_only: true`.

**Key thresholds / parameters**: none are scores. Every tunable (page size, species, evidence codes, interaction type, retries) is in `gkl_defaults.json` with its source or the label "project prior". Each client cites its documentation URL and the date it was read.

## Example Queries

- "What do mouse and zebrafish models of SELENON show, and do they look like craniosynostosis?"
- "Give me function, domains and experimental GO terms for FGFR2, with sources."
- "Is there a deep mutational scanning score for PTEN p.Arg130Gln?"

## Example Output

From the demo `report.md`:

```markdown
| Gene | HGNC | IMPC | Alliance | Monarch | UniProt | GO | Reactome | IntAct | MaveDB | gnomAD |
|---|---|---|---|---|---|---|---|---|---|---|
| FGFR2 (HGNC:3689) | found | not_found | found | found | found | found | found | found | not_queried | found |
| PTEN (HGNC:9588) | found | not_found | found | found | found | found | found | found | found | found |
| SELENON (HGNC:15999) | found | found | found | found | found | found | not_found | not_found | not_queried | found |

- phenotype_match: "premature coronal suture closure" for HP:0001363 in Fgfr2 (mouse), ancestor_information_content 13.06 [Monarch MGI:95523]
- variant_assay: "PTEN lipid phosphatase scores" score -2.04016411 for p.Arg130Gln (urn:mavedb:00000054-a-1; score direction is the score set's own) [MaveDB urn:mavedb:00000054-a-1#5362]
- model_viability: "Homozygous - Viable" [IMPC 32ea19d017392df0e2868db6b2c1dd68]
```

One fact in `gene_facts.json`:

```json
{"fact_id": "HGNC:3689.go.1", "category": "go_annotation", "species": null,
 "statement": "positive regulation of cell population proliferation",
 "data": {"go_id": "GO:0008284", "evidence_codes": ["IDA", "IGI", "IMP"], "references": ["PMID:15629145", "PMID:8663044"], "statement_field": "associations.object.label", "...": "..."},
 "source": {"database": "GO", "record_id": "GO:0008284", "url": "https://api.geneontology.org/api/bioentity/gene/HGNC:3689/function?rows=500&start=0", "release": null, "retrieved": "2026-12-06", "published": null}}
```

## Output Structure

```
output_directory/
├── gene_facts.json        # gene-facts/1.0: genes, lookups (status per database), facts
├── report.md              # Status table, matches, scores, releases, disclaimer
├── result.json            # Summary, unresolved inputs, releases, datasets
└── reproducibility/
    ├── commands.sh         # Command to replay the run
    ├── environment.yml     # Environment snapshot
    └── checksums.sha256    # Output checksums, relative to output_directory
```

## Dependencies

**Required**: `jsonschema` >= 4.26.0 (contract validation; extra `gene-knowledge-lookup`). HTTP uses the standard library.

**Not used, by decision**: no service needing a sign-in, API key or licence acceptance. None of the ten needed one on 2026-12-06, so none was left out.

## Gotchas

- **You will want to read `not_found` from IMPC as "the knockout mouse is normal". Do not.** FGFR2 and PTEN returned `numFound` 0 from IMPC on 2026-12-06: IMPC has not phenotyped them. Only a phenotype call or a viability record says something; absence says nothing.
- **You will want to treat a Monarch match as evidence that the model looks like the patient. Do not.** Monarch returns a best match for every term against every orthologue, however weak: in the demo, syndactyly (HP:0001159) "matches" premature coronal suture closure in the Fgfr2 mouse at 5.2, and a yeast orthologue matches at 0.0. Read `data.score` and `match_subsumer_label` before using a match.
- **You will want to translate `p.R3C` or `p.Leu90fs` so MaveDB can be asked. Do not.** MaveDB is asked only for a single substitution in three-letter HGVS (`p.Arg130Gln` or `p.(Arg130Gln)`); anything else gives `not_queried` with the reason. Converting notation by hand is how one residue gets read for another.
- **You will want to read "no score in a score set" as a benign or tolerated result. Do not.** PTEN has two MaveDB score sets; p.Arg130Gln is scored in the lipid phosphatase set and is simply absent from the VAMP-seq set, which lists eleven other entries at position 130 (2026-12-06). Absence is not an assay result, and the sign of a score means what that score set says it means.
- **You will want to call an Alliance answer without `results` malformed. Do not.** An orthologue with no annotation answers `{"total":0,"returnedRecords":0,…}` with no `results` key (RGD:2611, 2026-12-06); that is `not_found` for that orthologue. A missing `results` with a non-zero total is an error.
- **You will want to assume IMPC `mp_term_id` holds MP terms. It does not always.** For Selenon it also carries MPATH histopathology terms (MPATH:639 hydrocephalus). The statement is kept as written; filter on the prefix if you need MP only.
- **You will want to pass HPO identifiers to `--hpo`. Use `--hpo-ids`.** `clawbio run` runs the script from its own folder and resolves `--hpo` as a path, so a list given there becomes a missing file.
- **You will want to ask Monarch for homology with `subject=` the human gene. Do not.** Monarch stores each pair once, and rows from ZFIN and Xenbase have the human gene as object: `subject=HGNC:2197` (COL1A1) returned 0 rows on 2026-12-06 and `entity=HGNC:2197` returned 7. The first level-2 run reported COL1A1 and TTN as `not_found` for this reason. Monarch also lists no mouse orthologue for COL1A1, while Alliance does; the two orthologue lists are each database's own.
- **You will want to take a score from any MaveDB set that lists the change. Do not.** A set's `hgvsPro` is in its own target numbering. TP53 urn:mavedb:00000059-a-1 is a fragment whose p.Arg74His maps to NP_000537.3:p.Arg175His; 15 other TP53 sets list p.Arg175His but carry no mapping and no UniProt target, so the skill cannot tie their numbering to the protein. It reports only the 2 sets it can tie and names the 15 in the lookup detail (2026-12-06).
- **You will want to keep one score per protein change and score set. Do not.** Several nucleotide changes can give the same substitution: TP53 p.Arg175His has two variants in urn:mavedb:00000059-a-1 (scores -0.1449 and 0.6246, 2026-12-06). Each is reported as its own fact; do not average them.
- **You will want to pass a long gene list without thinking about size. Think first.** Twenty genes gave 7475 facts and a 6.4 MB `gene_facts.json`, three quarters of it Alliance phenotype statements, and 301 MB of raw answers in the cache (one Alliance answer for mouse Fgfr2 is 14.5 MB). A first live run of 20 genes took 8 min 50 s; a cached rerun 1 min 21 s.
- **You will want to read every row in `demo/recorded/` as a real record. Do not.** The 12 Monarch homology rows whose source was Xenbase were replaced with synthetic rows in the same layout (`Xenbase:XB-GENE-FAKE0001` and up, `primary_knowledge_source` `infores:clawbio-synthetic-fixture`), because Xenbase's terms do not address redistribution (licence check of 2026-12-06). Each changed file says so in its `note`. Never cite a fake identifier, and never put the real rows back: re-trim with `tools/gkl_trim_recordings.py`, which replaces them again.
- **You will want to quote gnomAD constraint as evidence. Do not.** It is context only (`context_only: true`, PLAN.md 5.2); the API does not say which gnomAD version its GRCh38 constraint comes from.

## Safety

- **Local-first**: only gene identifiers and HPO term identifiers leave the machine; a protein change is matched locally against the downloaded MaveDB score sets and is not sent; no genotype, report text or sample identifier is sent.
- **Disclaimer**: every report carries the ClawBio medical disclaimer: *ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
- **Audit trail**: each fact carries its record, URL, release and retrieval date; `--cache-dir` keeps each raw answer with its capture date; the reproducibility bundle replays the run.
- **No hallucinated science**: statements are copied from records (`data.statement_field` names the field); a failed or unasked database is never a negative.
- **Fixture provenance and licences**: `demo/recorded/` holds trimmed public answers allowed as a fixture by PLAN.md 9.2 (amended 6 December 2026). `demo/recorded/NOTICE.md` gives each service's licence, the URL where it was read, the attribution it asks for, and the capture date and release. Keep that attribution when you pass the fixture on. A test fails if any recording holds an `infores:xenbase` row or names a host that NOTICE.md does not.

## Agent Boundary

The agent dispatches and explains; the skill executes. The agent must not add facts the skill did not return, reword a statement and present it as the record's, turn `error` or `not_queried` into "nothing known", or score the facts. If the run fails, give the user the exact command and the error.

## Chaining Partners

Files only; no skill calls another (PLAN.md 5.1, 6.4).

| File | Contract | Comes from / goes to |
|---|---|---|
| input `candidates.tsv` | candidates/1.0 | from `exomiser-prioritizer`, `synthetic-case-builder`, or written by hand |
| input `hpo_terms.tsv` or `phenopacket.json` | hpo-terms/1.0, phenopacket/1.0 | from `hpo-extractor` or `synthetic-case-builder` |
| `gene_facts.json` | gene-facts/1.0 | to `literature-evidence` (optional input); read by people as a gene summary |

This skill writes no `evidence.jsonl`; evidence rows come from skills 4, 7 and 9.

## Integration with Bio Orchestrator

**Trigger conditions**: the orchestrator routes here for gene-level questions about model organisms, function, pathways, interactions, constraint or MaveDB scores, or when given a `#contract=candidates/` file with a request for gene facts.

**Chaining partners**: see `## Chaining Partners`.

## Maintenance

- **Review cadence**: at each Alliance, Monarch KG, UniProt or Reactome release, re-run `VALIDATION.md` and re-capture the demo recordings with `tools/gkl_trim_recordings.py`.
- **Staleness signals**: a lookup turning to `error` with "not a JSON array" or a missing key (the service changed shape); IMPC Solr counts drifting from the IMPC release page; the Monarch ortholog-phenotype grid starting to work (it returned an error on 2026-12-06).
- **Deprecation**: archive to `skills/_deprecated/` if the services move to APIs this client cannot follow.

## Citations

- [HGNC REST](https://www.genenames.org/help/rest/); identifiers and cross-references
- [IMPC programmatic access](https://www.mousephenotype.org/help/programmatic-data-access/); knockout phenotypes and viability
- [Alliance of Genome Resources API](https://www.alliancegenome.org/swagger-ui/); orthologues and phenotypes
- [Monarch v3 API](https://api-v3.monarchinitiative.org/openapi.json); associations and semantic similarity
- [UniProt REST](https://www.uniprot.org/help/api_retrieve_entries); function and domains
- [GO evidence codes](https://geneontology.org/docs/guide-go-evidence-codes/) and [GO API](https://api.geneontology.org/openapi.json)
- [Reactome ContentService](https://reactome.org/ContentService/v3/api-docs); pathways
- [PSICQUIC](https://psicquic.github.io/PsicquicSpec_1_4_Rest.html) and [MITAB 2.7](https://psicquic.github.io/MITAB27Format.html); IntAct interactions
- [MaveDB API](https://api.mavedb.org/openapi.json); variant effect scores
- [gnomAD API](https://gnomad.broadinstitute.org/api); gene constraint
