# Notice: recorded responses in this folder

The JSON files here are trimmed copies of answers from public services, kept as the offline
fixture of `gene-knowledge-lookup` (PLAN.md 9.2 fixture rules, amended 6 December 2026). Each
file holds its request, its capture date (`captured`), what trimming removed (`trimmed`) and, where
rows were replaced, a `note`. Every file was captured on 2026-12-06.

The licences below were read on 2026-12-06 by a licence check kept outside the repository. URLs are
given as that check recorded them. Where it recorded no citation, this notice says "see <URL>".

## Synthetic rows

Monarch homology rows whose `primary_knowledge_source` was `infores:xenbase` are not in this folder.
Each was replaced by a synthetic row with the same keys, which keeps the real row's orientation (the
human gene as object) and its taxon (`NCBITaxon:8355` or `NCBITaxon:8364`):

- partner identifier `Xenbase:XB-GENE-FAKE0001` and up, label the same in lower case;
- `primary_knowledge_source` `infores:clawbio-synthetic-fixture`; `id`, `file_source`,
  `provided_by`, `provided_by_link` and `grouping_key` rewritten to match;
- publications and evidence emptied.

Monarch phenotype requests for those orthologues ask for the fake identifier; their bodies are the
empty answers Monarch gave for the real ones. Each such file says so in its `note`. The step is
`synthesize_unlicensed` in `tools/gkl_trim_recordings.py`. Alliance responses are Alliance's own
and were not changed: their orthologue lists still name Xenbase genes (see Alliance below).

## HGNC (rest.genenames.org)

- Licence: CC0.
- Read at: `genenames.org/about/license/`
- Attribution or citation: see `genenames.org/about/license/`
- Captured: 2026-12-06. Release: HGNC `/info` `lastModified` 2026-12-04T17:49:55.446Z.

## IMPC, EBI IMPC Solr (www.ebi.ac.uk, `/mi/impc/solr/`)

- Licence: CC BY 4.0.
- Read at: the mousephenotype.org FAQ (the licence check recorded no fuller address).
- Attribution or citation: attribution and a link to the licence are required; citation: see the
  mousephenotype.org FAQ.
- Captured: 2026-12-06. Release: none stated (the IMPC Solr API states no data release).

## IntAct, EBI IntAct PSICQUIC (www.ebi.ac.uk, `/Tools/webservices/psicquic/intact/`)

- Licence: CC BY 4.0 for data ("all IntAct data ... as well as data directly accessed via web
  pages/services"; "free to use, reproduce and adapt our data providing you give appropriate credit").
- Read at: `intact-portal.gitbook.io/intact-portal-doc/about/license-privacy`;
  `www.ebi.ac.uk/about/terms-of-use`
- Attribution or citation: EMBL-EBI expects attribution, and no use that prevents service to others.
  Citation: the IntAct Publications page (not opened); see
  `intact-portal.gitbook.io/intact-portal-doc/about/license-privacy`
- Captured: 2026-12-06. Release: none stated (PSICQUIC states its software version, not the IntAct
  data release).

## Alliance of Genome Resources (www.alliancegenome.org)

- Licence: CC BY 4.0 ("All annotations and data produced by Alliance members that are accessible
  from alliancegenome.org are distributed under a CC BY 4.0 license.").
- Read at: `public-api.wordpress.com/wp/v2/sites/alliancegenome.wordpress.com/pages?slug=privacy-warranty-licensing`
  (back-end of `alliancegenome.wordpress.com/about-us/privacy-warranty-licensing/`, modified 2025-12-22).
- Attribution or citation: the cite-us page asks for the retrieval date and the Alliance release;
  Genetics 2024 227(1):iyae049, doi:10.1093/genetics/iyae049. The AWS open-data registry entry says
  most data are CC0; the Alliance page (CC BY 4.0) is followed.
- Captured: 2026-12-06. Release: 9.2.0 (`releaseInfo` `releaseDate` 2026-10-28T05:01:35.521+00:00).
- The orthologue lists name genes of every Alliance member, Xenbase included; they are covered by the
  Alliance statement above and were kept.

## Monarch Initiative (api-v3.monarchinitiative.org)

- Licence: none for data. App and code BSD-3-Clause; data licences defer to each upstream source.
- Read at: `raw.githubusercontent.com/monarch-initiative/monarch-app/main/frontend/src/pages/knowledgeGraph/PageTerms.vue`;
  `data.monarchinitiative.org/monarch-kg/latest/NOTICE.md`
- Attribution or citation: Putman et al., NAR 52(D1):D938-D949, 2024, doi:10.1093/nar/gkad1082;
  cite the original records.
- Captured: 2026-12-06. Release: `monarch_kg_version` 2026-12-02 (`monarch_api_version` 1.32.0).
- Upstream sources of the association rows kept here are below. The `semsim/multicompare` answers
  (similarity scores Monarch computed) were not assessed separately by the licence check.

### PANTHER (Monarch homology rows, `infores:panther`)

- Licence: CC BY 4.0 ("PANTHER data and data products are licensed under the Creative Commons
  Attribution 4.0 International License"). **Read second-hand**: from a search excerpt of
  `pantherdb.org/tou.jsp` (which refused the fetcher) and from reusabledata.org, not first-hand.
- Read at: `pantherdb.org/tou.jsp` (second-hand, as above).
- Attribution or citation: see `pantherdb.org/tou.jsp`
- Captured: 2026-12-06, through Monarch (release above).

### ZFIN (Monarch homology rows, `infores:zfin`)

- Licence: CC BY 4.0.
- Read at: `zfin.atlassian.net/wiki/spaces/general/pages/1942160112`
- Attribution or citation: see `zfin.atlassian.net/wiki/spaces/general/pages/1942160112`
- Captured: 2026-12-06, through Monarch (release above).

### Alliance members (Monarch phenotype rows of model-organism genes)

- These rows reach Monarch through the Alliance ingest, per `monarch-app.monarchinitiative.org/Sources/alliance/`;
  their source fields were trimmed away.
- Licence: CC BY 4.0 per the Alliance page (see Alliance above); MGI CC BY 4.0; ZFIN CC BY 4.0.
- Read at: the Alliance page above; for ZFIN, `zfin.atlassian.net/wiki/spaces/general/pages/1942160112`.
- Attribution or citation: as for Alliance above.
- Captured: 2026-12-06, through Monarch (release above).

### Xenbase (replaced; not in this folder)

- Licence: none named. "Data are to be used only for purposes of research and education."
  "Commercial use is prohibited without written permission from Xenbase." Redistribution is not
  addressed.
- Read at: `xenbase.org/xenbase/static-xenbase/aboutMOD.jsp`
- Its rows were replaced with synthetic rows (see Synthetic rows above).

## UniProt (rest.uniprot.org)

- Licence: CC BY 4.0. Copy and redistribute freely, with the copyright statement with each copy.
- Read at: `ftp.uniprot.org .../LICENSE` (the licence check abbreviated the path).
- Copyright statement: the licence check recorded the requirement but not the statement's text; see
  `ftp.uniprot.org .../LICENSE`
- Captured: 2026-12-06. Release: 2026_04 (`x-uniprot-release-date` 04-November-2026).

## Gene Ontology (api.geneontology.org)

- Licence: CC BY 4.0. Redistribution needs creator identification, a link and the date.
- Read at: `geneontology.org/docs/go-citation-policy/`
- Attribution or citation: creator, see `geneontology.org/docs/go-citation-policy/` (the licence
  check did not record the wording). Each recorded association names the group that provided it in
  its own `provided_by` field. Link: the answers came from `api.geneontology.org`. Date: 2026-12-06.
- Captured: 2026-12-06. Release: none stated (the GO API states no release).

## Reactome (reactome.org)

- Licence: CC0.
- Read at: `reactome.org/license`
- Attribution or citation: see `reactome.org/license`
- Captured: 2026-12-06. Release: database version 98.

## MaveDB (api.mavedb.org)

- Licence: set per score set; the licence check found CC0 on the two recorded score sets. Each set's
  licence as its own record states it in the recorded `/api/v1/genes/PTEN` answer:
  - `urn:mavedb:00000054-a-1` (PTEN lipid phosphatase scores): CC0, CC0 (Public domain) 1.0, https://creativecommons.org/publicdomain/zero/1.0/; primary publication PubMed 29706350, doi:10.1016/j.ajhg.2018.03.018.
  - `urn:mavedb:00000013-a-1` (PTEN VAMP-seq): CC0, CC0 (Public domain) 1.0, https://creativecommons.org/publicdomain/zero/1.0/; primary publication PubMed 29785012, doi:10.1038/s41588-018-0122-z.
- Read at: each score set's `license` field in the recorded answer.
- Attribution or citation: the primary publication of each set, above, as its record lists it.
- Captured: 2026-12-06. Release: none stated (MaveDB states its API version, not a data release).

## gnomAD (gnomad.broadinstitute.org)

- Licence: CC0 for primary data ("available free of restrictions under the Creative Commons Zero
  Public Domain Dedication"). SpliceAI scores are CC BY-NC 4.0; no SpliceAI field is in these files.
- Read at: `raw.githubusercontent.com/broadinstitute/gnomad-browser/main/browser/about/policies/terms.md`
  and `citations.md` beside it.
- Attribution or citation: cite doi:10.1038/s41586-023-06045-0 and link the browser. Users agree not
  to reidentify participants.
- Captured: 2026-12-06. Release: none stated (the gnomAD API does not state which gnomAD version its
  GRCh38 constraint comes from); requests asked for `reference_genome` GRCh38.
