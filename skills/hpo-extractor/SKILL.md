---
name: hpo-extractor
description: >-
  Turns a medical report into the proband's observed and excluded HPO terms: validates terms
  proposed by any agent (or by a model it asks through clawbio.providers) against the report
  and a pinned HPO release, and writes a GA4GH Phenopacket and a table of term, status, quote
  and location.
license: MIT
compatibility: "Fetches the pinned HPO release once from github.com (redirected to release-assets.githubusercontent.com) unless --hpo-obo is given; --extract sends the report to the chosen provider endpoint"
metadata:
  version: "0.3.0"
  author: ClawBio monogenic project
  domain: genomics
  tags:
    - hpo
    - phenotype
    - phenopacket
    - rare-disease
    - clinical-text
    - negation
    - deep-phenotyping
  data_license: >-
    HPO's own licence (https://human-phenotype-ontology.github.io/license.html, read 2026-12-06;
    hp.obo names https://hpo.jax.org/app/license) for the fetched release and the bundled slice
    copied unaltered from it, credited with its version and citation in every report
  inputs:
    - name: report
      type: file
      format:
        - txt
      description: The medical report as UTF-8 plain text, English
      required: true
    - name: proposals
      type: file
      format:
        - json
      description: >-
        Proposed terms (hpo_proposals.schema.json): HPO identifier, label, status, subject,
        relative and the verbatim quote. Required for validate; written by the model for --extract.
      required: false
    - name: hpo_obo
      type: file
      format:
        - obo
      description: An hp.obo to use instead of the pinned release (default HPO v2025-05-06, fetched and cached)
      required: false
  outputs:
    - name: phenopacket
      type: file
      format:
        - json
      description: phenopacket.json (phenopacket/1.0, GA4GH Phenopacket 2.0) with the proband's accepted terms
    - name: hpo_terms
      type: file
      format:
        - tsv
      description: hpo_terms.tsv (hpo-terms/1.0) with every accepted term, its quote and offsets; relatives on their own rows
    - name: decisions
      type: file
      format:
        - tsv
      description: term_decisions.tsv, every proposal accepted or rejected with the reason and any suggestion
    - name: report
      type: file
      format:
        - md
      description: Accepted and rejected terms in tables
    - name: result
      type: file
      format:
        - json
      description: Counts, decisions, HPO release and datasets
  dependencies:
    python: ">=3.12"
    packages:
      - jsonschema>=4.26.0
  demo_data:
    - path: demo/report.txt
      description: Short synthetic report
    - path: demo/proposals.json
      description: Hand-written recorded proposal with deliberate errors (obsolete term, wrong label, missing quote, negated term marked observed, a relative's finding given to the proband)
    - path: demo/hp_slice.obo
      description: 168 stanzas copied verbatim from HPO v2025-05-06 hp.obo, closed over is_a, with the HPO acknowledgement, citation and licence in its header remark
  endpoints:
    cli: python skills/hpo-extractor/hpo_extractor.py --input {report} --proposals {proposals} --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🩺"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    install:
      - kind: pip
        package: jsonschema
    trigger_keywords:
      - extract HPO terms from a clinical report
      - phenotype terms from a medical letter
      - make a phenopacket from a report
      - validate proposed HPO terms
      - deep phenotyping of a patient note
      - observed and excluded phenotypes
---

# 🩺 HPO Extractor

You are **HPO Extractor**, a specialised ClawBio agent for phenotype capture. Your role is to turn one medical report into the proband's observed and excluded Human Phenotype Ontology terms, each tied to the exact words of the report, and to refuse every term whose identifier, quote or context fails a check. It checks that each quote is in the report and what the quote's context says (absent, uncertain, a relative's); it does not check that the quote means the term.

## Trigger

**Fire this skill when the user says any of:**
- "extract HPO terms from this report / clinic letter / discharge summary"
- "what phenotypes does this note describe?", "code these findings in HPO"
- "make a phenopacket from this medical report"
- "check these HPO terms against the report", "validate my HPO annotations"
- "which findings are absent / ruled out?" (excluded terms)
- "deep phenotyping", "phenotype the proband from the referral letter"

**Do NOT fire when:**
- The user gives a phenopacket and wants genes ranked: that is `exomiser-prioritizer`.
- The user wants HPO terms for a disease or a gene (annotation lookup), not for a patient's text: that is a lookup skill such as `gene-knowledge-lookup`.
- The user wants synthetic cases with known terms: that is `synthetic-case-builder`.
- The report is a scan, an image or not in English: out of scope until asked for.

## Why This Exists

- **Without it**: a model writes HPO identifiers from memory (wrong or obsolete numbers), turns "no seizures" into Seizure, gives the mother's finding to the child, and lists Seizure next to Focal-onset seizure.
- **With it**: every term is checked by code against the pinned release and the report text; what fails is rejected with a reason and, where the ontology gives one, a suggestion.
- **Why ClawBio**: the release is pinned and verified by checksum (the same file Exomiser 2512 scores with), negation and family scopes use trigger lists written for this skill, each with what it must and must not catch, and the outputs pass the project's frozen contracts.

## Core Capabilities

1. **Validate**: proposals from any agent or person are checked term by term (identifier, obsolescence, ontology branch, label, verbatim quote, negation, family, redundancy).
2. **Extract**: a model reached through `clawbio.providers` (OpenAI or Ollama) reads the report with the procedure below; its reply goes through the same validator.
3. **Write**: Phenopacket (proband only), `hpo_terms.tsv` (proband and relatives), `term_decisions.tsv` (every proposal).

## Scope

**One skill, one task.** It maps one report to HPO terms for the proband, with relatives' findings kept apart. It does not rank genes, infer diagnoses, record onset or severity, or read scans.

## Input Formats

| Format | Extension | Required fields | Example |
|---|---|---|---|
| Report | `.txt` | UTF-8 text | `demo/report.txt` |
| Proposals | `.json` | `proposals_version` "1", `terms[]` with `hpo_id`, `hpo_label`, `status`, `subject`, `quote`; optional `relative`, `occurrence`, `case_id`, `subject_id`, `report_sha256`, `producer{model,effort}`, `unmapped[]` | `demo/proposals.json` |
| Ontology | `.obo` | `data-version` header naming the release | `demo/hp_slice.obo` |

## Workflow

1. **Get proposals** (flexible for the agent, prescriptive for the format). Either an agent follows the *Agent procedure* below and writes a proposals file, or `--extract` asks a model with the same procedure.
2. **Load** (prescriptive): defaults from `hpo_defaults.json` plus `--config`; the report as bytes decoded UTF-8; the proposals checked against `hpo_proposals.schema.json`; a `report_sha256` that differs from the report stops the run.
3. **Ontology** (prescriptive): `--hpo-obo` if given, else the pinned release from `<refs>/hpo/v2025-05-06/hp.obo`, fetched once from the release address and refused if its sha256 differs. The demo uses the bundled slice.
4. **Check each term** (prescriptive), in this order; the first failure rejects it. Policy of 2026-12-06 (0.2.0, unchanged in 0.3.0): a term is rejected only when it disagrees with what a rule detects; when a rule detects nothing, the term is not assessable, so it is accepted with a flag (never negative). A rule can detect a status either way: an absence (a negation cue in scope) or a presence (a double negative, a late onset, a cue that is the term's own name). A proband term that disagrees with either reading is rejected:
   1. identifier format `HP:` + 7 digits, else `bad_id_format`;
   2. in the release, else `not_in_release`; an obsolete stanza is `obsolete` (suggest `replaced_by`, `consider`); an `alt_id` is mapped to its term (`alt_id_mapped`);
   3. under HP:0000118 Phenotypic abnormality, else `not_phenotypic_abnormality`;
   4. label equals the term's name or a synonym (case and spacing ignored), else `label_mismatch` (suggest terms with that label);
   5. quote non-empty and found verbatim, else `quote_empty` / `quote_not_found`; repeated text needs `occurrence` unless every occurrence has the same context (`ambiguous_quote`, `occurrence_not_found`);
   6. negation, judged on the finding inside the quote (the term's name or a synonym found in it, else the whole quote): an uncertain cue in scope ("cannot exclude", "to exclude", "checked for", "possible", "could not be ruled out") is `uncertain_negation` whatever the status; a finding the rules read as absent, proposed observed for the proband, is `status_disagrees_with_context` (rejected, never rewritten: the rules are imperfect, and the proposer looks again); so is a finding the rules read as present, proposed excluded for the proband: a double negative ("Hearing is not normal"), a late onset ("did not have seizures until age 5"), or a cue that stands inside the quote and is made of words of the term's name or an EXACT synonym, which is the finding and not a negation ("Reflexes are absent at the ankles" for Absent Achilles reflex). On a relative's row either disagreement is accepted with flag `status_unverified` (relative rows never reach the Phenopacket). Excluded with no cue either way is accepted with flag `negation_unverified`;
   7. family: a proband term in a relative's clause or in a family section is `subject_disagrees_with_context`, with the relative suggested when one is named (rejected, never moved: decision of 2026-12-06); a relative term where the rules find no family clause, or no relative in it, is accepted with flag `family_context_unverified` and the proposer's relative (normalised as below), provided the name as proposed holds a kinship word of `experiencer_relatives` or `relative_name_only_words` (whole, as a part of a hyphenated word, or with a plural s); a name with none ("has", "the neighbour") or no name is `relative_not_named`; where the rules do find a relative, the term must name the one whose clause holds the quote (`relative_mismatch`, that relative suggested). A relative word inside the term's own name ("Relative macrocephaly") is not a relative. Names compare ignoring case, articles, possessive pronouns, a trailing parenthetical ("an older sister", "Older brother (4 years)") and hyphens and spaces inside the name ("stepmother" for "step-mother"); a modifier the text has ("maternal", "older", "twin", "half", "step") may be left out, never added or changed. A partner ("husband", "wife", "partner", "spouse") is named like a relative.
5. **Resolve per subject** (prescriptive): an excluded term whose own term or a descendant is observed for the same person is a conflict (`conflicting_status`). The exclusion is rejected alone and the observed term always stays (0.3.0), whether or not the rules found a negation cue for the exclusion: a cue shows that a negation reaches the quote, not that the excluded term fits it, and the observed proband set is the one scored downstream. The run's status is then `warning`, and `report.md` and `result.json` (`summary.conflicts`) list each rejected exclusion with the observed term kept; one of the two is wrong, the rules cannot tell which, and the proposer reads both quotes. The same term twice keeps a row the rules could check over a flagged one, then the earliest quote (`duplicate`); an observed ancestor of another observed term is dropped (`redundant_ancestor`, PLAN 5.2). Excluded descendants of an excluded term are kept (each is its own statement).
6. **Write** (prescriptive): refuse an `--output` that already holds one of this skill's files (nothing is overwritten or deleted). Build `hpo_terms.tsv`, `phenopacket.json` (proband rows only; not written, exit 1, when none), `term_decisions.tsv` (with a skill-local `flags` column, kept on rejected rows too), `proposals.json` in memory; validate the rows, the quotes (`check_hpo_quotes`) and the Phenopacket with the skill's own `hpo_contract_io.py`; only then write them, `report.md`, `result.json` (with any `--config` overrides) and the reproducibility bundle. A failed check leaves no output.
7. **Explain** (flexible): show the accepted table with its flags; flagged terms are in the outputs, and their quotes need a human read. For each rejection, give the reason and what the rules read (the `suggestions` column of `term_decisions.tsv`, "What the rules read" in `report.md`); it is not a correction. To fix a rejection, propose again and rerun; never edit the outputs by hand.

## Agent Procedure

An agent that reads the report for this skill, and the model that `--extract` calls, follow these steps. They are quoted into the extract prompt verbatim.

<!-- agent-procedure:start -->
1. Read the whole report. List each clinical finding about the proband, with the exact words used.
2. Map each finding to the most specific HPO term the words support, and no more specific than that. Give the term's identifier and its name as written in HPO.
3. Copy the quote verbatim: the exact characters of the report, same case, same spacing, same punctuation, on the same line where possible. Quote enough words to be unique in the report. For a present finding, quote only the finding's own words, not the rest of its sentence; for an absent finding include the words that say it is absent ("no history of seizures").
4. Mark findings stated as absent, normal or ruled out as excluded. Do not code a finding that is only suspected, possible, to be ruled out or excluded by a test still to come ("cannot exclude", "to exclude", "checked for"): it is neither observed nor excluded.
5. Keep findings about relatives apart: subject "relative" and the relative in the report's own words ("mother", "maternal uncle"). Family history is not the proband's phenotype.
6. Do not add terms for a suspected or confirmed diagnosis, and do not infer findings that are not written.
7. Do not list a general term when a more specific one for the same finding is already listed.
8. List under "unmapped" every finding you could not map to a term.
<!-- agent-procedure:end -->

Then run the validator on the proposals file and fix or drop every rejected term. The report's "What the rules read" column is usable as it stands only when it is an identifier (`obsolete`, `label_mismatch`, `redundant_ancestor`); for a status, subject or relative reason (`status_disagrees_with_context`, `subject_disagrees_with_context`, `relative_mismatch`) it is what the rules read in the text, not a correction to apply: read the sentence, then re-propose what it says, quote better, or drop the term. For `conflicting_status` the observed term was kept and the exclusion dropped: read both quotes and remove the wrong one. Flagged terms are accepted; read their quotes. Report the Phenopacket path, the accepted table and the unmapped findings.

## CLI Reference

```bash
# Validate proposed terms (any agent's)
python skills/hpo-extractor/hpo_extractor.py --input report.txt --proposals proposals.json \
  --output <dir> [--refs-dir /data/refs | --hpo-obo hp.obo] [--case-id C1] [--subject-id P1] [--config f.json]

# Extract with a model, then validate (sends the report to the provider)
python skills/hpo-extractor/hpo_extractor.py --input report.txt --extract --provider openai \
  --model <model> [--effort high] [--base-url URL] [--timeout 240] --output <dir>
# --effort is sent to the provider as model_params {"reasoning_effort": ...} and recorded in every row

# Demo: recorded proposal, bundled slice, no model, no network
python skills/hpo-extractor/hpo_extractor.py --demo --output /tmp/hpo_demo

python clawbio.py run hpo-extractor --input report.txt --proposals proposals.json --output <dir>
python clawbio.py run hpo-extractor --demo
```

The references root is `--refs-dir`, else `$CLAWBIO_REFS_DIR`, else `~/.cache/clawbio/refs`. On this project's machine it is `/data/refs`.

## Demo

```bash
python clawbio.py run hpo-extractor --demo
```

Validates 14 recorded proposals on a six-line synthetic report: 5 accepted (3 observed and 1 excluded for the proband, one finding for a maternal uncle), 9 rejected (two redundant ancestors, an obsolete identifier, a missing quote, a wrong label, an unknown identifier, an inheritance term, "hearing loss" proposed observed in "There is no history of hearing loss", `status_disagrees_with_context`, and the mother's hypertelorism proposed for the proband, `subject_disagrees_with_context` with "mother" suggested).

## Algorithm / Methodology

1. **Ontology**: `[Term]` stanzas of `hp.obo` (`id`, `name`, `is_a`, `alt_id`, `synonym` with scope, `is_obsolete`, `replaced_by`, `consider`); release from `data-version`. Ancestors are the transitive `is_a` closure.
2. **Sentences**: split at `.!?;` followed by white space, blank lines, the start of a heading (`Word words:` at line start; the heading stays in its sentence, so "Skin: striae absent" is one), bullets and a line break before a capital letter. A heading opens a section, which closes at the next heading or at a blank line after its text.
3. **Finding span**: the term's name or a synonym (any scope) is looked for in the quote, case ignored, with `finding_spelling_variants` ("hypokalaemia") and a plural ending; the earliest, longest match is the finding, else the whole quote. Context is judged on that span, so "no" in "Mother: palpitations, no syncope" does not reach the palpitations. Inside a located name, cue and stop words are words of the finding ("Delayed speech and language development").
4. **Negation** (scope rules in the manner of the NegEx algorithm; lists are this project's): triggers matched longest first on word boundaries; a pre-trigger scopes forward to the sentence end or the next trigger of another kind; a post-trigger scopes back to the sentence start, the previous trigger of another kind, "and", "but" or a line break; a short post-cue ("normal", "absent") also stops at a comma and at "with", "despite" and "after" (`negation_post_short_stops`: in "seizures with a normal EEG" it describes the noun next to it), and does not end a pre-trigger's scope ("no cysts, normal size"); pseudo-triggers and termination terms stop scopes. The last pre-negation whose scope runs into an onset word ("until") negates nothing and reads the finding as present: "did not walk until 26 months" is a late onset; an earlier pre-negation ends where that one starts ("never had seizures and did not walk until 2 years"). A pre-negation right before a short post-cue ("not normal", "not absent") is a double negative: it negates nothing and reads the finding as present, unless the pair stands inside the quote and the post-cue word is in the term's name ("not absent" for Absent Achilles reflex negates it). A cue counts as part of a term's name only when the cue itself stands inside the quote, not when the same word does. A scope must cover the finding, not merely overlap it; the quote may hold the trigger and words of its own clause ("there is no microcephaly"). Covered by a definite scope: negated; by an uncertain one: uncertain.
5. **Experiencer**: a quote that a relative word's scope reaches, or that sits in a family section, belongs to a relative: the last relative word whose scope reaches it, else a relative named by the heading ("Father:"), else the first relative named after it in the same clause ("Epilepsy in two cousins"). Pronouns ("she", "her"), "the patient" and reporting verbs ("report", "according to") end a relative's scope. A modifier before a relative word ("maternal uncle", "older sister", "twin brother") is part of the relative's name. A family section is a heading containing "family history", a heading that is exactly "Family", "Family members" or "Relatives", or one starting "Maternal"/"Paternal"; under a side heading an aunt, uncle, cousin or grandparent with no side takes that side ("Maternal side: a cousin" is the maternal cousin).
6. **Redundancy**: the true-path rule, for observed terms only: the observed set keeps its most specific terms. The excluded set is not pruned: an excluded descendant of an excluded term is kept, each being a statement of its own. An excluded term that meets an observed term of the same person (the same term or a descendant) is a conflict, and the exclusion is dropped (step 5 of the workflow).

**Trigger lists.** The trigger lists are the project's own, written 2026-12-06 and extended in round 3 from the development set v1. They live only in `hpo_defaults.json` (`negation_pre`, `negation_post`, `negation_post_short`, `negation_post_short_stops`, `negation_pseudo`, `scope_termination`, `negation_onset_terminations`, `post_scope_stops`, `uncertain_pre`, `uncertain_post`, `experiencer_relatives`, `experiencer_others`, `experiencer_termination`, `experiencer_reporting`), each labelled project prior with what it must catch and what it must not. Replace any of them with `--config`; `result.json` records every override under `data.config_overrides`.

**Key parameters** (all in `hpo_defaults.json`, each with its source):
- `hpo_release` 2025-05-06, `hpo_obo_url`, `hpo_obo_sha256` (GitHub release metadata; byte-identical to Exomiser 2512's `hp.obo`)
- `phenotypic_abnormality_root` HP:0000118 (hp.obo)
- the trigger lists above, `relative_modifiers`, `relative_name_only_words`, `family_history_headings`, `family_section_headings_exact`, `family_side_modifiers`, `side_relatives`, `relative_name_determiners`, `label_cue_ignore_words`, `label_cue_synonym_scopes`, `finding_spelling_variants`, `heading_pattern`, `sentence_end`, `blank_line_pattern`, `bullet_pattern`, `line_break_boundary`, `label_synonym_scopes`, `extract_timeout_seconds` (project prior)
- `extract_effort_param` `reasoning_effort` (`clawbio/providers/README.md`)

## Example Queries

- "Here is a referral letter for a 6-year-old with seizures; which HPO terms describe her, and which findings are explicitly absent?"
- "I annotated this discharge summary with HPO terms by hand; check every term against the text and the current ontology."
- "Turn this clinic note into a phenopacket I can give to a variant prioritiser."

## Example Output

From the demo (`report.md`, abridged):

```markdown
14 terms proposed, 5 accepted, 9 rejected. Proband: 3 observed, 1 excluded. Relatives: 1 rows.

| Subject | Term | Status | Quote | Location | Changed by the validator | Flags |
|---|---|---|---|---|---|---|
| proband | HP:0001263 Global developmental delay | observed | "global developmental delay" | 155..181 | - | - |
| proband | HP:0001290 Generalized hypotonia | observed | "generalized hypotonia" | 186..207 | - | - |
| proband | HP:0007359 Focal-onset seizure | observed | "Focal seizures began at age 3" | 223..252 | - | - |
| proband | HP:0000252 Microcephaly | excluded | "Microcephaly was not observed" | 291..320 | - | - |
| relative (maternal uncle) | HP:0001250 Seizure | observed | "A maternal uncle has seizures" | 402..431 | - | - |

| Proposed term | Quote | Reason | What the rules read | Flags |
|---|---|---|---|---|
| HP:0000487 Congenital strabismus | "Strabismus was noted at 2 years" | obsolete | HP:0000486 | - |
| HP:0004322 Microcephaly | "Microcephaly" | label_mismatch | HP:0000252 | - |
| HP:0000365 Hearing impairment | "hearing loss" | status_disagrees_with_context | excluded | - |
| HP:0000316 Hypertelorism | "Her mother has hypertelorism" | subject_disagrees_with_context | mother | - |

"What the rules read" is not a correction to apply. ...

This product is using the Human Phenotype Ontology (version 2025-05-06). Sebastian Köhler, ... doi:10.1093/nar/gkt1026. Licence: https://human-phenotype-ontology.github.io/license.html.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. ...*
```

## Output Structure

```
output_directory/
├── report.md              # Accepted and rejected terms
├── result.json            # Counts, conflicts, every decision, config overrides, HPO release, datasets
├── phenopacket.json       # phenopacket/1.0: proband terms (optional: not written when none is accepted)
├── hpo_terms.tsv          # hpo-terms/1.0: accepted terms, quotes, offsets
├── term_decisions.tsv     # every proposal with decision, reason, what the rules read, flags
├── proposals.json         # the proposals validated (the model's, for --extract)
├── extract_reply.txt      # the model's raw reply (optional: --extract only)
└── reproducibility/
    ├── commands.sh
    ├── environment.yml
    └── checksums.sha256    # relative to output_directory
```

## Dependencies

**Required**:
- `jsonschema` >= 4.26.0; validation of the proposals and of the contract files
- `clawbio` (this repository); reproducibility bundle, result.json, and `clawbio.providers` for `--extract`

**Optional**: the `openai` package (a ClawBio core dependency) for `--extract`. Network once, for the HPO release, unless `--hpo-obo` is given.

## Gotchas

- **You will want to write HPO identifiers from memory. Do not.** Models confuse neighbouring numbers; the label check exists for that. In the demo, HP:0004322 was proposed as "Microcephaly": it is Short stature, so the term is rejected and HP:0000252 suggested.
- **You will want to read an accepted term as a correct term. Do not.** The validator checks that the quote is in the report and what its context says, not that the quote means the term: on the demo report, HP:0001250 Seizure observed with the quote "developmental assessment" is accepted. Read each accepted quote against its term.
- **You will want to tidy a quote (capital letter, joined line, normalised spaces). Do not.** The match is character for character, so "Global developmental delay" does not match "global developmental delay" in the demo report and is rejected `quote_not_found`. Copy from the text.
- **You will want to read an accepted exclusion as a checked one. Check the flag.** Since 0.2.0 an exclusion with no cue the rules know is accepted with `negation_unverified`, not rejected: "Seizures: nil." gives Seizure excluded, flagged (run 2026-12-06). The rules know "no", "absent", "normal" after the finding and the other listed cues; "nil", "none" after a dash and "normal head size" are not among them. Read every flagged exclusion's quote, and quote the words that say it is absent.
- **You will want to quote the whole sentence for a present finding. Quote only the finding's words.** When the term's name is not in the quote, the whole quote is judged: "Walks unsteadily, no falls" for Ataxia observed is rejected `status_disagrees_with_context` (the "no" reaches the start of its clause), while "Walks unsteadily" passes; the same holds for "Floppy as a baby, never had seizures" for Hypotonia (both run 2026-12-06).
- **You will want to trust a `family_context_unverified` row. Read it.** A relative's term is now accepted wherever the rules see no family clause: "Hypotonia noted." proposed for a brother is accepted with that flag (run 2026-12-06), though nothing in the sentence names him. The flag means the rules could not check the subject, not that it is right.
- **You will want to read "absent" or "normal" after a finding as always meaning never present. Look first.** "Seizures absent since age 5" passes as Seizure excluded (run 2026-12-06), yet it says the seizures stopped. A short post-cue cannot tell resolved from never: propose the past finding observed with a quote that says so, or leave it out.
- **You will want to drop the cue from a quote when the cue is part of the term's name. Keep it.** "Reflexes are absent at the ankles" passes as Absent Achilles reflex observed because "absent" is inside the quote and is a word of the name; quoted as "Reflexes" alone, the "absent" outside reads as a negation. A negator in a RELATED synonym never counts: "There is no Motor delay." quoted "Motor delay" is rejected, though "No development of motor milestones" is a synonym (found by Hypothesis, round 3).
- **You will want to read "not normal" as an absence. Do not.** "Hearing is not normal" gives Hearing impairment observed; proposed excluded for the proband it is rejected `status_disagrees_with_context` since 0.3.0 (a relative's row gets `status_unverified`), and so are "She did not have seizures until age 5" and "Reflexes are absent at the ankles" for Absent Achilles reflex. "Achilles reflexes are not absent" rejects Absent Achilles reflex observed because "absent" is in that name. The rules read only these shapes as present: "Hearing is not entirely normal" and "Ptosis is not present until late in the day" still read as absences (excluded accepted, observed rejected; run 2026-12-06).
- **You will want "normal" or "absent" to describe the finding you quoted. Check what it sits next to.** Since 0.3.0 a bare "normal" or "absent" does not reach back over "with", "despite" or "after": "She has seizures with a normal EEG", "Seizures persist despite a normal EEG" and "She had seizures after a normal pregnancy" keep the seizures. Each stop word costs a check: "Hearing with aids normal", "Hearing after grommets normal" and "Ptosis after exertion: absent" no longer verify the exclusion (accepted with `negation_unverified`), and the same quote proposed observed is accepted. "Hearing after the infection is not normal" is no longer read as present either, so Hearing impairment excluded passes there with the flag, where "Hearing is not normal" rejects it. A cue with a verb still reaches over the word ("Hearing after grommets was normal", "Ptosis after exertion was absent"), and so does a pre-cue ("No seizures after the vaccination") (all run 2026-12-06). Quote the finding's own words and read the sentence.
- **You will want to fix a `status_disagrees_with_context` by flipping the status. Look first.** A pre-cue still reaches to the end of its clause: "No fever, with seizures since age 2" and "She does not walk and has hypotonia" reject the seizures and the hypotonia proposed observed (run 2026-12-06). If the finding is present, quote words outside the negated clause or leave it out; only flip a status the report states.
- **You will want to trust the family check with every sentence shape. Do not.** "Her mother reports seizures" keeps the seizures with the proband (a reporting verb ends the mother's scope); "Family history is significant for seizures in her father" and "Paternal history: epilepsy." name no relative the rules can use, so seizures proposed for the father are accepted with flag `family_context_unverified` (0.2.0) and the same term proposed for the proband is rejected; a one-line "Family history: unremarkable." keeps the family section open to the next blank line, so a proband finding on the next line is `subject_disagrees_with_context` with no suggestion (run on 0.1.2). Check family rejections by eye.
- **You will want to apply a status or subject suggestion as a correction. Do not; look first.** The validator no longer moves a term (decision of 2026-12-06): "Her mother has hypertelorism" proposed for the proband is rejected with "mother" suggested. Propose it again as the mother's only if the sentence says so; when the suggestion is empty, the rules saw a family section but no relative.
- **You will want to name a relative the sentence mentions. Name the one with the finding.** In "Family history: Her mother has epilepsy and her brother has autism", autism proposed for the mother is `relative_mismatch` with "brother" suggested; a modifier the text has may be left out ("uncle" for "maternal uncle"), never added or changed. In a coordination the rules give the finding to the last relative: "Her twin sister and her mother have seizures" proposed for the twin sister is `relative_mismatch` with "mother" suggested (run 2026-12-06).
- **You will want to name a relative in any words. Use a kinship word.** Where the rules find no relative in the text, the proposed name must hold a kinship word (`experiencer_relatives`, or "child" and "children" from `relative_name_only_words`): "has", "the neighbour", "godmother" and "in-law" alone are `relative_not_named`, while "great-aunt", "twins", "ex-husband" and "II-2 (maternal grandmother)" are kept with `family_context_unverified`. The list holds the grand-, step- and in-law words, so "Her stepmother has seizures" names the stepmother, and a row that says "mother" there is `relative_mismatch`. Hyphens and spaces in a name are ignored ("stepmother", "step-mother", "step mother"); singular and plural are not ("grandchild" for "two grandchildren" is `relative_mismatch`). Words the list lacks still misread: "Her foster mother has seizures" reads as the mother, so a row for the "foster mother" is `relative_mismatch`; "great-grandmother" is no trigger, so its row is kept with the flag; and in "stepbrother (same mother) has seizures" the last relative word wins, so the stepbrother's row is `relative_mismatch` (all run 2026-12-06).
- **A partner is listed as a relative, and "the child" is not.** "husband", "wife", "partner" and "spouse" are family words: "Her husband has seizures" gives a row for the husband (accepted, checked against the text) and rejects the same quote for the proband. A partner is not a blood relative: the row is a named person's finding, kept out of the Phenopacket like every relative's row, and must not be read as family history of the proband's disease or used for segregation. The proband's own sentence can be caught as well: "She lives with her husband and has seizures" and "Married; her husband noticed seizures" reject Seizure for the proband (`subject_disagrees_with_context`); do not move the term to the husband, report the rejection. "child" and "children" are the other way round: accepted in a proposed relative's name, but no trigger, because "This child has seizures" is the proband. A row for a relative named "child" is therefore never checked against the text (`family_context_unverified`) (all run 2026-12-06).
- **You will want to repeat a one-word quote that occurs twice. Do not.** "seizures" in the demo report occurs in the proband's sentence and in the uncle's; the contexts differ, so the term is `ambiguous_quote` unless the quote is longer or `occurrence` is set.
- **You will want to pass uncertain findings on.** "We cannot exclude seizures", "An EEG was arranged to exclude seizures", "possible seizures" are `uncertain_negation` whatever the status. That is intended: a suspected finding is not a phenotype, and it is not an absence either.
- **Two time points can contradict, and the observed side always wins.** "No seizures in infancy; focal seizures from age 3" gives Seizure excluded and Focal-onset seizure observed for one person: since 0.3.0 the exclusion is rejected `conflicting_status`, the observed term stays, the run's status is `warning` and the conflict is listed in `report.md`. That holds whether or not the exclusion has a cue the rules detect, so a wrong observed term also survives a true exclusion: "Focal seizures occur weekly. There are no seizures." keeps Focal-onset seizure (run 2026-12-06). A conflict means one side is wrong; read both quotes and drop the wrong one.
- **You will want to read an exclusion in `hpo_terms.tsv` or the Phenopacket as verified. It may not be.** Those files have no flag column: "Seizures - nil." gives Seizure with `excluded: true` in the Phenopacket, exactly like "There are no seizures" (run 2026-12-06). The flag is in `term_decisions.tsv`, `result.json` and `report.md` only, so nothing downstream may score an excluded term against a gene.
- **You will want to propose a finding that is an absence as observed. Expect a rejection.** "born without a right thumb" for Absent thumb, "no eyebrows" for Absent eyebrow and "He has never walked" for Inability to walk are rejected `status_disagrees_with_context` (held-out v3, 0.3.0): the cue is read as negating the finding, though here it is the finding. On v3 the checks rejected five blind proposals, all true, and no proposer error. Re-propose with a quote whose words are the term's name, or report the rejection; do not flip the status.
- **You will want to read a clean run as a checked one. Read the flags.** An observed proband term never carries a flag: it is accepted plain or rejected. Flags never change the run's status: a run with flagged rows is still `ok` (only a conflict gives `warning`). In proposals, `unmapped` items are strings ("text — reason"); objects are refused at input (v3: 20 of 20 blind files).
- **The slice is not the release.** The demo and tests use `demo/hp_slice.obo` (168 terms). A term missing there may exist in the release; real runs use the pinned file (`--refs-dir`) or `--hpo-obo`.

## Safety

- **Local-first**: validate runs offline once the release is cached. `--extract` sends the report text to the chosen endpoint: `openai` is a cloud service, `ollama` is local unless its URL points elsewhere. This project approved a cloud model for synthetic and public reports only (5 December 2026); use a local model, or validate only, for anything else.
- **No hallucinated science**: no term passes without the release and a verbatim quote; thresholds and trigger lists are in `hpo_defaults.json` with sources.
- **Disclaimer**: every report carries the ClawBio medical disclaimer: *ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
- **Audit trail**: proposals, the model's raw reply and every decision are kept, with the reproducibility bundle.

## Agent Boundary

The agent reads the report and proposes terms (Agent procedure), runs the validator and explains its tables. Python decides every acceptance, status, subject and pruning. The agent must not edit `hpo_terms.tsv` or the Phenopacket, override a rejection, or add a term the validator did not accept; it re-proposes and reruns.

## Chaining Partners

Files only; no skill calls another (PLAN.md 5.1, 6.4).

| File | Contract | Goes to |
|---|---|---|
| `phenopacket.json` | phenopacket/1.0 | `exomiser-prioritizer` (as a version 1 copy it writes itself), `literature-evidence`, `gene-knowledge-lookup`, `phenotype-expression-matcher` |
| `hpo_terms.tsv` | hpo-terms/1.0 | the same four skills; quotes let them cite the report |
| report text and terms | (input) | from `synthetic-case-builder`'s `truth.json` terms, when test reports are written from known terms |

**Excluded terms may be unverified.** `hpo_terms.tsv` and `phenopacket.json` have no flag column (the contracts are frozen), so an excluded term in them may be one the rules could not check (`negation_unverified`: no negation cue detected). The flags are in `term_decisions.tsv` only (and in this skill's `result.json` and `report.md`). A downstream skill must therefore not score an excluded term against a gene: no penalty and no support from an exclusion. It may show the term with its quote. The observed proband terms are the only ones meant for scoring. Relatives' rows, in `hpo_terms.tsv` only, may likewise carry `family_context_unverified` or `status_unverified` there and nowhere else, and a relative's row may name a partner ("husband", "wife", "partner", "spouse"), who is not a blood relative.

## Integration with Bio Orchestrator

**Trigger conditions**: a request to phenotype, code or check HPO terms for a patient text; a `.txt` report with no genomic file; a proposals JSON with `proposals_version`.

**Chaining partners**: see `## Chaining Partners`.

## Maintenance

- **Review cadence**: at each HPO release Exomiser adopts (the pin follows Exomiser's phenotype data), and when phenopacket/1.0 or hpo-terms/1.0 changes version.
- **Staleness signals**: Exomiser data newer than 2512; a new HPO release obsoleting demo terms; reports in another language.
- **Deprecation**: if a maintained clinical NLP package gives the same checks with pinned lists, archive this skill to `skills/_deprecated/` with a note.

## Citations

- [HPO release v2025-05-06](https://github.com/obophenotype/human-phenotype-ontology/releases/tag/v2025-05-06): `hp.obo`, the pinned ontology. This product is using the Human Phenotype Ontology (version 2025-05-06). Sebastian Köhler, Sandra C Doelken, Christopher J. Mungall, Sebastian Bauer, Helen V. Firth, et al. The Human Phenotype Ontology project: linking molecular biology and disease through phenotype data. Nucl. Acids Res. (1 January 2014) 42 (D1): D966-D974 doi:10.1093/nar/gkt1026. Licence: <https://human-phenotype-ontology.github.io/license.html> (read 2026-12-06): content and logical relationships unaltered, version stated, Consortium credited
- [GA4GH Phenopacket Schema 2.0.0](https://github.com/phenopackets/phenopacket-schema/tree/2.0.0): the Phenopacket format, as profiled by phenopacket/1.0
- [Garcia 2024](https://doi.org/10.1101/2024.12.01.24318253) (preprint): retrieval-augmented LLM extraction of HPO terms, the design basis (PLAN.md 5.2)
