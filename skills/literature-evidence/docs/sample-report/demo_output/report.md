# Literature evidence

literature-evidence 0.2.2. Candidates: candidates.tsv. HPO terms: hpo_terms.tsv. Gene facts: none given. Retrieved 2026-12-13. Literature cutoff: none. Excluded sources: none.

Claims read by claude-fable-5-2 at effort high: 9 claims, 4 counted, 4 scored zero by the checks, 0 not assessable, 1 merged as the same item.

## Evidence by candidate

### FGFR2 (AD)

Variants: 10-121520163-G-C. Documents retrieved: 12. Leads found: 261; not fetched under the limit of 12 publications: 249; left out (after the cutoff, excluded or without text): 0. Services that failed: none. Searches not asked: none.

| Line | Result | Tier | Value | Basis | Source | Published | Quote or reason |
|---|---|---|---|---|---|---|---|
| same_variant | label, never counted | - | 0 | clinvar_assertion | clinvar:13272 | unknown | ClinVar Variation 13272 is this allele; its germline classification reads 'Pathogenic'. Recorded for the report; the label is never counted. |
| same_variant | scored zero | - | 0 | published_patient_same_variant | pmid:43017432; pmid:43017432 | 2026-11-11; 2026-11-11 | Not counted: no verified quote spells the coding change of the candidate's allele (c.755C>G). A protein name is shared by every nucleotide change that gives it, an rsID by every allele at its site, and a name in an older numbering is not recognised: none of them shows the same variant. The claim was: Deliberately wrong for the demo: the abstract names the protein change only. p.Ser252Trp does not… |
| same_variant | scored zero | - | 0 | published_patient_same_variant | pmid:43017432 | 2026-11-11 | Not counted: the quote is not in the fetched text of pmid:43017432. The claim was: Deliberately wrong for the demo: the quote is not in the fetched text of the article. |
| similar_variants | for | supporting | 0.5 | similar_variant_in_clinvar, variant_cluster | pmid:43017432; pmid:43017432 | 2026-11-11; 2026-11-11 | "Eight case-parent trios with syndromic craniosynostosis were recruited, and saliva/buccal swab samples were collected for DNA extraction."; "Five probands harbored de novo pathogenic variants in FGFR2 (p.Asp336Gly, p.Cys342Ser, p.Pro253Arg, p.Gly272del, and p.Ser252Trp)." |
| same_gene_other_patients | for | supporting | 0.5 | other_patient_same_gene | pmid:43017432; pmid:43017432; pmid:43017432 | 2026-11-11; 2026-11-11; 2026-11-11 | "Eight case-parent trios with syndromic craniosynostosis were recruited, and saliva/buccal swab samples were collected for DNA extraction."; "Five probands harbored de novo pathogenic variants in FGFR2 (p.Asp336Gly, p.Cys342Ser, p.Pro253Arg, p.Gly272del, and p.Ser252Trp)."; "These variants affected multiple cranial suture types, including coronal, sagittal, metopic, and lambdoid, and were associa… |
| same_gene_other_patients | for | supporting | 0.5 | other_patient_same_gene | pmid:43017432; pmid:43017432 | 2026-11-11; 2026-11-11 | "Eight case-parent trios with syndromic craniosynostosis were recruited, and saliva/buccal swab samples were collected for DNA extraction."; "Five probands harbored de novo pathogenic variants in FGFR2 (p.Asp336Gly, p.Cys342Ser, p.Pro253Arg, p.Gly272del, and p.Ser252Trp)." |
| model_organism | for | supporting | 0.5 | mouse_model | pmid:20175913 | 2010-02-22 | "HRCT images revealed similar patterns of calvarial suture fusion in Fgfr2+/P253R and Fgfr2+/S252W mice. Coronal synostosis was present in most P0 mutant mice, …" |
| model_organism | scored zero | - | 0 | mouse_model | pmid:38021759 | 2023-10-18 | Not counted: pmid:38021759 is a review (publication type review-article, Review) and the claim gives no restates_published for it: a review that restates a report takes the date of that report, or null when the review gives none. The claim was: Deliberately incomplete for the demo: the source is a review and the claim does not say which earlier report it restates. |
| gene_function | scored zero | - | 0 | direct_function | pmid:15310757 | 2004-08-13 | Not counted: the claim gives no share: a claim counts only with the share of the line's full support that the reader states for it; no observed phenotype term of the patient is matched: matched_hpo_ids must name terms the patient has. The claim was: Deliberately incomplete for the demo: a statement about the gene with no feature of the patient matched and no share. |

### FAKE5 (ANY)

Variants: none. Documents retrieved: 0. Leads found: 0; not fetched under the limit of 12 publications: 0; left out (after the cutoff, excluded or without text): 0. Services that failed: none. Searches not asked: pubtator3 gene_phenotype.

| Line | Result | Tier | Value | Basis | Source | Published | Quote or reason |
|---|---|---|---|---|---|---|---|
| same_variant | not assessable | - | 0 | - | - | - | The candidate names no variant. |
| similar_variants | not assessable | - | 0 | - | - | - | The candidate names no variant. |
| same_gene_other_patients | nothing found | - | 0 | - | - | - | The searches that were asked answered and no document was retrieved for this candidate. Not asked: pubtator3 gene_phenotype (PubTator3 holds no gene entity named FAKE5, so its search by entity and phenotype was not asked). |
| model_organism | nothing found | - | 0 | - | - | - | The searches that were asked answered and no document was retrieved for this candidate. Not asked: pubtator3 gene_phenotype (PubTator3 holds no gene entity named FAKE5, so its search by entity and phenotype was not asked). |
| gene_function | nothing found | - | 0 | - | - | - | The searches that were asked answered and no document was retrieved for this candidate. Not asked: pubtator3 gene_phenotype (PubTator3 holds no gene entity named FAKE5, so its search by entity and phenotype was not asked). |

## Searches

| Candidate | Service | Purpose | Status | Hits | Query |
|---|---|---|---|---|---|
| FGFR2 | europepmc | gene_phenotype | ok | 610 | (TITLE:"FGFR2" OR ABSTRACT:"FGFR2") AND ("Syndactyly" OR "Craniosynostosis") AND SRC:MED |
| FGFR2 | europepmc | gene_phenotype | ok | 610 | (TITLE:"FGFR2" OR ABSTRACT:"FGFR2") AND ("Syndactyly" OR "Craniosynostosis") AND SRC:MED [sort: CITED desc] |
| FGFR2 | europepmc | gene_models | ok | 1715 | (TITLE:"FGFR2" OR ABSTRACT:"FGFR2") AND (mouse OR mice OR zebrafish OR knockout OR knockdown OR morpholino OR drosophila OR xenopus OR rescue OR organoid) AND SRC:MED |
| FGFR2 | europepmc | gene_models | ok | 1715 | (TITLE:"FGFR2" OR ABSTRACT:"FGFR2") AND (mouse OR mice OR zebrafish OR knockout OR knockdown OR morpholino OR drosophila OR xenopus OR rescue OR organoid) AND SRC:MED [sort: CITED desc] |
| FGFR2 | europepmc | gene_function | ok | 2783 | (TITLE:"FGFR2" OR ABSTRACT:"FGFR2") AND (function OR interacts OR interaction OR pathway OR signaling OR signalling) AND SRC:MED |
| FGFR2 | europepmc | gene_function | ok | 2783 | (TITLE:"FGFR2" OR ABSTRACT:"FGFR2") AND (function OR interacts OR interaction OR pathway OR signaling OR signalling) AND SRC:MED [sort: CITED desc] |
| FGFR2 | pubtator3 | gene_entity | ok | 1 | FGFR2 |
| FGFR2 | pubtator3 | gene_phenotype | ok | 331 | @GENE_FGFR2 AND Syndactyly |
| FGFR2 | pubtator3 | gene_phenotype | ok | 987 | @GENE_FGFR2 AND Craniosynostosis |
| FGFR2 | clinvar | variant_position | ok | 5 | 10[CHR] AND 121520163[CPOS] |
| FGFR2 | clinvar | records | ok | 5 | id=4724910,549484,13280,13279,13272 |
| FGFR2 | europepmc | variant | ok | 493 | "FGFR2" AND ("755C>G" OR "S252W" OR "Ser252Trp" OR "c.755C>G" OR "p.(S252W)" OR "p.(Ser252Trp)" OR "p.S252W" OR "p.Ser252Trp" OR "rs79184941") AND SRC:MED |
| FGFR2 | europepmc | variant | ok | 493 | "FGFR2" AND ("755C>G" OR "S252W" OR "Ser252Trp" OR "c.755C>G" OR "p.(S252W)" OR "p.(Ser252Trp)" OR "p.S252W" OR "p.Ser252Trp" OR "rs79184941") AND SRC:MED [sort: CITED desc] |
| FGFR2 | litvar2 | variant | ok | 1 | rs79184941 |
| FGFR2 | litvar2 | variant_publications | ok | 495 | litvar@rs79184941## |
| FGFR2 | europepmc | document_metadata | ok | 50 | (ext_id:7668257 OR ext_id:7719344 OR ext_id:8651276 OR ext_id:8676562 OR ext_id:9002682 OR ext_id:9502772 OR ext_id:9586546 OR ext_id:9677057 OR ext_id:9700203 OR ext_id:9719378 OR ext_id:10067911 OR ext_id:10341409 OR ext_id:10541159 OR ext_id:10739663 OR ext_id:10820409 OR ext_id:10851026 OR ext_id:10910582 OR ext_id:11121055 OR ext_id:11277076 OR ext_id:11315998 OR ext_id:11337381 OR ext_id:11… |
| FGFR2 | europepmc | document_metadata | ok | 50 | (ext_id:18039182 OR ext_id:18076769 OR ext_id:18215098 OR ext_id:18242159 OR ext_id:18373495 OR ext_id:18407821 OR ext_id:18632557 OR ext_id:18726952 OR ext_id:19047043 OR ext_id:19117954 OR ext_id:19147536 OR ext_id:19186770 OR ext_id:19201948 OR ext_id:19247306 OR ext_id:19389359 OR ext_id:19403560 OR ext_id:19488047 OR ext_id:19581825 OR ext_id:19593369 OR ext_id:19627528 OR ext_id:19755431 OR… |
| FGFR2 | europepmc | document_metadata | ok | 50 | (ext_id:22171155 OR ext_id:22359510 OR ext_id:22383975 OR ext_id:22438645 OR ext_id:22532473 OR ext_id:22558232 OR ext_id:22563320 OR ext_id:22565872 OR ext_id:22664175 OR ext_id:22673519 OR ext_id:22687409 OR ext_id:22701813 OR ext_id:22872262 OR ext_id:22872267 OR ext_id:22879958 OR ext_id:22881429 OR ext_id:22888282 OR ext_id:22937127 OR ext_id:23154351 OR ext_id:23243591 OR ext_id:23244462 OR… |
| FGFR2 | europepmc | document_metadata | ok | 50 | (ext_id:24580805 OR ext_id:24632501 OR ext_id:24656465 OR ext_id:24711160 OR ext_id:25003013 OR ext_id:25003957 OR ext_id:25206089 OR ext_id:25206244 OR ext_id:25249557 OR ext_id:25254335 OR ext_id:25326804 OR ext_id:25372287 OR ext_id:25426492 OR ext_id:25433548 OR ext_id:25506526 OR ext_id:25523272 OR ext_id:25679016 OR ext_id:25684228 OR ext_id:25693202 OR ext_id:25742471 OR ext_id:25772309 OR… |
| FGFR2 | europepmc | document_metadata | ok | 14 | (ext_id:33937142 OR ext_id:34667527 OR ext_id:35549993 OR ext_id:35812652 OR ext_id:35885943 OR ext_id:36231091 OR ext_id:36457643 OR ext_id:37165329 OR ext_id:37325554 OR ext_id:38021759 OR ext_id:38409943 OR ext_id:41705932 OR ext_id:42299403 OR ext_id:42547069) AND src:med |
| FAKE5 | europepmc | gene_phenotype | ok | 0 | (TITLE:"FAKE5" OR ABSTRACT:"FAKE5") AND ("Syndactyly" OR "Craniosynostosis") AND SRC:MED |
| FAKE5 | europepmc | gene_phenotype | ok | 0 | (TITLE:"FAKE5" OR ABSTRACT:"FAKE5") AND ("Syndactyly" OR "Craniosynostosis") AND SRC:MED [sort: CITED desc] |
| FAKE5 | europepmc | gene_models | ok | 0 | (TITLE:"FAKE5" OR ABSTRACT:"FAKE5") AND (mouse OR mice OR zebrafish OR knockout OR knockdown OR morpholino OR drosophila OR xenopus OR rescue OR organoid) AND SRC:MED |
| FAKE5 | europepmc | gene_models | ok | 0 | (TITLE:"FAKE5" OR ABSTRACT:"FAKE5") AND (mouse OR mice OR zebrafish OR knockout OR knockdown OR morpholino OR drosophila OR xenopus OR rescue OR organoid) AND SRC:MED [sort: CITED desc] |
| FAKE5 | europepmc | gene_function | ok | 0 | (TITLE:"FAKE5" OR ABSTRACT:"FAKE5") AND (function OR interacts OR interaction OR pathway OR signaling OR signalling) AND SRC:MED |
| FAKE5 | europepmc | gene_function | ok | 0 | (TITLE:"FAKE5" OR ABSTRACT:"FAKE5") AND (function OR interacts OR interaction OR pathway OR signaling OR signalling) AND SRC:MED [sort: CITED desc] |
| FAKE5 | pubtator3 | gene_entity | ok | 0 | FAKE5 |
| FAKE5 | pubtator3 | gene_phenotype | not_queried |  | PubTator3 holds no gene entity named FAKE5, so its search by entity and phenotype was not asked |

## ClinVar status of similar variants

| Similar variant | Status | ClinVar Variation IDs |
|---|---|---|
| FGFR2 p.(Pro253Arg)  | in_clinvar | 13273 |

## How a claim is graded

A claim counts only when every source is a document of the candidate in the bundle and its quote is found character for character in that document's fetched text. The tier is the lower of the proposed tier and the cap below; a claim that fails a check is written with value 0 and the reason. A same-variant claim needs a quote that spells the coding change (c. notation) of the candidate's allele, with the gene named in the passage the quote stands in. The change must stand whole in that passage: a quote that holds it only as part of a longer position or allele (100A>G out of c.2100A>G or c.88+100A>G) shows another variant. A claim without a share scores zero. Claims the reader files under one item are one row with all their sources; different items are different rows.

| Line | Kind | Cap for one item |
|---|---|---|
| same_variant | published_patient_same_variant | moderate |
| same_variant | functional_assay_same_variant | moderate |
| similar_variants | same_amino_acid_change | moderate |
| similar_variants | same_residue_variant | moderate |
| similar_variants | same_splice_site_variant | moderate |
| similar_variants | variant_cluster | supporting |
| similar_variants | same_domain_variant | supporting |
| similar_variants | paralogue_equivalent_variant | supporting |
| same_gene_other_patients | other_patient_same_gene | supporting |
| model_organism | mouse_model | moderate |
| model_organism | zebrafish_model | moderate |
| model_organism | other_model_organism | moderate |
| model_organism | rescue_experiment | moderate |
| model_organism | cell_model | supporting |
| gene_function | direct_function | supporting |
| gene_function | direct_interaction | supporting |
| gene_function | interactome_proximity | supporting |

Cap against: {"same_variant": {"functional_assay_same_variant": "supporting"}} (every other line: none). Source: PLAN.md 7.2, column 'Cap for', read for one item alone. Line 1: 'Moderate; strong with two independent lines' (one row is one item, so moderate; two rows are combined by the integrator). Line 2: 'Moderate; supporting for the same domain, cluster or paralogue-equivalent position'. Line 3: 'Moderate with two unrelated families; supporting with one' (one row is one family). Line 4: 'Moderate; supporting for a partial match or a cell-level model only'. Line 5: 'Supporting'. contracts/README.md, 'Tiers': the tier on a row is the producer's grade of that item alone

A model row is moderate only with at least 2 matched features of the patient or a rescue experiment; otherwise supporting. The ClinVar label is recorded with value 0 and never counted. No point value of any published scoring scheme is used: tiers are ordered names, and the integrator gives them weights. Of several claims about one item, the one whose row would add most by the plan's tier table (PLAN.md 7.1: ln of the tier's odds times the value) gives the row its tier and value.

## Limits of this run

- The quote check shows that the words are in the source. It cannot show that the source means what the claim says; the rationale and the quote are there to be read.
- Which claims are one family or one model (the item), whether a published patient is unrelated to this patient, which features a text reports and the date of a report a review restates are the reader's statements. No code checks them. That the documents were read is the reader's statement as well: a line counts as read when the claims file lists it.
- A paper that writes the variant only by its protein change, an rsID or an older numbering gives no same-variant row, also when it is the report of this very variant.
- Only the given gene symbol is searched in Europe PMC; PubTator3 is asked for the gene as an entity. Preprints are not searched.
- LitVar2 files publications under an rsID, which can cover several alleles; its lists are leads. The names taken from the exact ClinVar record are search names and never evidence.
- ClinVar is read as it is on the day of the run, also under a literature cutoff: the record of the allele when the bundle is made, the status of a similar variant when the claims are graded, which can be a later day. A source without a date is left out under a cutoff.
- At most 12 publications are fetched per candidate; "nothing found" speaks for those documents only, and each such row says how many leads were not fetched.
- The patient's excluded HPO terms are not sent to any service, are not in the bundle and are not shown to the reader; they raise, lower or remove no row.

## Settings without a published source (project priors)

`clinvar_esearch_retmax`, `clinvar_esummary_batch`, `clinvar_names_as_search_names`, `clinvar_plp_descriptions`, `clinvar_record_url_template`, `epmc_metadata_batch`, `epmc_page_size`, `europepmc_gene_fields`, `europepmc_range_start`, `europepmc_sorts`, `function_terms`, `lead_ranking_keys`, `line_searches`, `line_services`, `litvar_max_pmids`, `min_interval_seconds`, `model_terms`, `moderate_similar_kinds_need_names`, `passage_sections_skipped`, `phenotype_min_features`, `publication_only_tags`, `pubmed_record_url_template`, `pubtator_autocomplete_limit`, `pubtator_search_max_labels`, `pubtator_search_page`, `quote_min_chars`, `retries`, `retry_wait_seconds`, `review_pub_types`, `timeout_seconds`, `user_agent`, `variant_named_tags`. Each is explained in `litev_defaults.json`.

Settings overridden for this run: `max_documents_per_candidate` = 12.

---

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
