# Build status

The session reads this file first and updates it whenever a skill or a setup step changes state. `PLAN.md` section 11 defines the stages, the order and the gates.

- **Stage:** 0 (setup), steps 0.1 to 0.4 done; 0.5 open (four 0.9 contracts to confirm); 0.6 done; stage 1 starting with skill 10
- **Stage 2 (integration):** not requested by the user
- **Contract versions:** per contract (`contracts/index.json`), frozen 2026-12-06 at `5ead8ce7`: eleven at 1.0 (case, phenopacket, hpo-terms, pedigree, base-scores, candidates, gene-facts, atlas-slice, blood-expression, evidence-row, truth); `outliers`, `qc`, `variant-calls`, `must-review` at 0.9 provisional. Release rule for 0.9 contracts (PLAN 11.3) agreed by the user 2026-12-06
- **Backup remote:** local only, by the user's decision (2026-12-06); the user will raise it again later. Say so at each release. `upstream` is ClawBio with pushing disabled
- **Baseline of ClawBio's own test suite:** upstream 43addedb, plain `uv sync`: 11 failed (4 also fail serially, 7 only under `-n 8`), 8994 passed, 270 skipped; `tests/`: 1002 passed. Failing IDs in `conf/test_baseline.tsv`
- **Runtime:** Claude desktop app, WSL session, Ubuntu 24.04 on Windows 11 Pro, user `bio`; repository `/home/bio/src/ClawBio`. Prepared by the setup session (`SETUP_REPORT.md`); Ubuntu's disk and swap file in `X:\claw_bio_hackathon_2026\WSL`
- **Windows settings:** the user applied the Windows Update restart policy and the Defender exclusion for `X:\claw_bio_hackathon_2026\WSL` (reported 2026-12-05; checked read-only in step 0.1). No VM snapshot: the user decided against one
- **Models:** Fable confirmed for subagents (test subagent with `model: fable` replied as asked, 2026-12-05). Auto-compaction on auto, near 400K tokens, for all models
- **Data layout:** `/data` (refs, inputs, runs, work, containers, scratch), one ext4 filesystem, 6.8 TB free; checked in step 0.1
- **Last push to backup:** none

## Setup steps

| Step | Work | State | Notes |
|---|---|---|---|
| 0.1 | Machine survey from `SETUP_REPORT.md`, download throughput, `/data` layout, WSL settings | done 2026-12-05 | `machine_profile.json`, `conf/machine.config` (12 CPUs, 48 GB, 240 h). Matches the setup report; Windows Update policy and Defender exclusion confirmed. Throughput 10-20 MB/s per stream; Exomiser's Globus host and Ensembl HTTPS about 0.1 MB/s |
| 0.2 | Download manifest written and queue started | done 2026-12-05 | `conf/downloads.tsv` (555 rows, 1,924 GB queued), `conf/container_images.tsv`. Queue and image pulls running detached. Ensembl-hosted files are slow (about 20 h) |
| 0.3 | Repository set-up, working branch, baseline tests, backup remote | done 2026-12-06 | `origin` renamed `upstream`, push disabled; `.gitignore` tracks `.claude` settings, agents, workflows; branch `monogenic`; baseline recorded. Backup: local only (user's decision) |
| 0.4 | Contracts frozen | done 2026-12-06 | Designed by a Fable agent on `contracts/v1.0` in six rounds, each reviewed by `final-reviewer` on Fable; the sixth review cleared the freeze on `5ead8ce7` (474 contract tests, `tests/` 1479 passed). Merged into `monogenic` with `--no-ff` (156c9120); full suite there: 10 failed, all in the step 0.3 baseline, 9474 passed (`/data/runs/suite-freeze-156c9120/`). Reviews and decisions: `/data/scratch/contracts-review/` |
| 0.5 | Upstream smoke runs (Exomiser example, both pipeline test profiles) | in progress | Exomiser 15.1.0 with data 2512 (hg19): bundled Pfeiffer example ranks FGFR2 first (combined score 0.9652), as its docs show; the Pfeiffer quartet example with PED also ran. Outputs kept as layout models in `/data/runs/smoke-exomiser/`. Accepts the bundled Phenopacket schema 1.0 YAML. nf-core/drop 1.0.0 test profile (hg19 chr21 demo): 134 tasks, 0 failed; OUTRIDER, FRASER2 and MAE ran (`/data/runs/smoke-drop/`). nf-core/raredisease 4.0.0 test profile: 719 tasks, 0 failed; ranked SNV/SV/MT VCFs, Stranger, peddy, mosdepth outputs kept as layout models (`/data/runs/smoke-raredisease/`); the test profile skips SMN calling. All three smoke runs done; step 0.5 stays open until the four 0.9 contracts are confirmed against these outputs. Exomiser variant IDs confirmed for a symbolic `<DEL>` (`CONTIG-POS-END-REF-<ALT>`) and `MT` (`/data/runs/smoke-exomiser-svmt/`). Still to do for promotion: DROP at default cut-offs with OUTRIDER's full table exported, SMN output, a sex and a contamination check (promotion criteria in `contracts/README.md`). From skill 9's build: with `effect_metric` altRatio and a cut-off on its absolute value, a reference-dominant MAE line (altRatio 0) can never be called; the real HG00106 MAE table has one (APP, padj 6e-5). Settle the MAE effect rule at the `outliers` promotion, with skill 8. From skill 9's final review (2026-12-06), also for that promotion and the patch releases it brings: `_outliers_support` (the outliers support rule in `contract_io`) knows only the row's `gene_symbol` and never compares junctions, so a hand-written row against passes `check_file_sources` beside a call under the tool's other symbol or at the same junction (reproduced synthetic); neither the contract nor skill 10 requires a junction-level `read_support` entry on a row against (only skill 9 does); the FAKE1 example row in `contracts/examples/evidence.jsonl` shows 1.0 strong for a fit on position alone, which skill 9 0.1.1 grades 0.5; and whether skill 8 writes one splicing line per gene and one proband sample per case |
| 0.6 | Standalone check, contract drift test, contract chain test, repository check | done 2026-12-06 | `scripts/standalone_check.py`, `scripts/contract_drift.py` + `tests/test_contract_drift.py`, `scripts/contract_chain.py` + `tests/test_contract_chain.py` (slow), `scripts/repository_check.py` + test, built on `tooling/step-0.6` and merged. Repository check passes on the checkout (1913 files; four upstream files over 5 MB pinned by checksum in `conf/repository_check_allow.tsv`). Drift and chain report 0 skills until the first skill lands; tested on synthetic skill folders only. Pipeline wrappers run `--demo --check` in the standalone check; the chain test skips them unless `CLAWBIO_CHAIN_PIPELINES=1` |

## Skills

States: not started, in progress, built (gate 1 passed, merged), released (gate 2 passed, tagged).

| Order | # | Skill | State | Version | Tag or commit | Level-2 result | Known limits | Next action |
|---|---|---|---|---|---|---|---|---|
| A1 | 10 | `monogenic-evidence-integrator` | released 2026-12-06 (gate 2 passed: level 1 on merged code, two final-review rounds closed) | 0.1.0 | `monogenic-evidence-integrator-v0.1.0` (merge 3a32bf25) | None set by PLAN 9.2; level 1 on merged code: 376 passed, standalone PASS | Must-review scores only for REPCN expansions; a base near 0 rises little (ln 350 cap); weights uncalibrated until stage 2 | Weights calibrated in stage 2; no level 2 by PLAN 9.2 |
| A2 | 12 | `synthetic-case-builder` | released 2026-12-06 (gate 2 passed) | 0.1.0 | `synthetic-case-builder-v0.1.0` | PASS on merged code 11d26165: 20 cases built twice identical on the synthetic and the raredisease test trio, `--verify` PASS | Writes qc, variant-calls, must-review at 0.9; QC is 'pass' by construction and must-review rows `not_assessed`; no RNA planted; planted records have an empty INFO column, so cases are not blind; PAR meaningless on cut test contigs | Patch release when qc, variant-calls or must-review reach 1.0 |
| A3 | 9 | `rna-evidence-linker` | built 2026-12-06 (gate 1 passed, merged; 0.1.1 re-merged after final-review fixes) | 0.1.1 | merge of `skill/rna-evidence-linker` (cf4d61b7) | 0.1.1 at cf4d61b7: 168 synthetic cases in 14 scenarios as expected, two runs identical, sources re-checked (`/data/runs/rel-level2-r3`); real HG00106 layout calls nothing at default cut-offs; with a synthetic `gene_split_reads` of 500 on real junctions, only the covered short junction gives a row against | No for/against row seen on real data; row against needs `junction_total_counts` >= 20 at a junction end within 250 bp and spans up to 100 kb (project priors measured on the smoke run with `as_skip_filter` true: recheck on skill 8's default-filter run); splice fit graded 1.0/0.5 strong (project prior); one event in several lines not merged (settle at `outliers` promotion); allelic fit only at the variant; ref-dominant MAE never called | Release after `outliers` reaches 1.0, with a final-review re-check of 0.1.1 |
| B1 | 1 | `hpo-extractor` | built 2026-12-06 (gate 1 passed; 0.2.0 merged, not released) | 0.2.0 | merge 8445b28f of `skill/hpo-extractor` (0717e219) | Held-out v2 (20 reports, blind) at 7a25fe22 recorded in /data/runs/hpo-heldout-v2-7a25fe22.log; review /data/scratch/contracts-review/skill1-v2-policy-review.md: rejections removed true terms, no clear error caught | Negation scope runs to sentence end; some negations missed ('normal head size'); mixed family sentences; level-2 set small and same model family; no independent corpus yet (PLAN 13) | Blind v3 being written; then blind proposals, error injection, score once at the release commit, final-review re-check, release | 0.1.1 fixes on `skill/hpo-extractor` (2183dfac: reject-not-rewrite on status, own trigger lists, review items). Held-out v1 (16 independent reports, blind proposals): validator rejected 19, of which 14 correct and 7 errors removed; raw/validated precision and recall in `/data/runs/hpo-heldout-2183dfac/`. v1 is now a development set; round 3 fix list in `/data/scratch/contracts-review/skill1-round3-fixlist.md` (normal/absent cues, cue inside the term's own label, relative-name matching, subject reject-not-rewrite, HPO licence acknowledgement), queued for a builder slot; fresh held-out v2 being written for the release number. HPO licence read 2026-12-06: excerpt allowed if unaltered, versioned and credited |
| B2 | 5 | `gene-knowledge-lookup` | in progress: built on its branch (d3fd3852; builder reports gate 1 and level 2 passed), fixture licence fix under way | | | | | Xenbase rows replaced and NOTICE added, then gate 1 and merge |
| B3 | 4 | `literature-evidence` | in progress (builder on Fable, branch `skill/literature-evidence`, started 2026-12-06) | | | | | Review the branch, gate 1, final review |
| C1 | 6 | `cellxgene-census-fetch` | in progress (builder, branch `skill/cellxgene-census-fetch`, started 2026-12-06) | | | | | Review the branch, gate 1 |
| C2 | 7 | `phenotype-expression-matcher` | not started | | | | | Gate: read a real GTEx layout before citing it; test removing the `atlas-slice` source |
| D1 | 3 | `exomiser-prioritizer` | not started | | | | | Gate: take `hiphive_sources` from the log flags, refuse a run without hiPHIVE; keep `inheritanceFilter`; check unrun sources are 0 in the JSON; choose clinical or research VCF |
| D2 | 8 | `nfcore-drop-wrapper` | not started | | | | | Must accept `--demo --check` (standalone check); released only after `outliers` reaches 1.0 |
| D3 | 2 | `nfcore-raredisease-wrapper` | not started | | | | | `qc` pass needs a sex and a contamination check per sample (test profile has neither: enable them or change the rule before `qc` 1.0); must accept `--demo --check` (standalone check) |
| Stage 2 | 11 | `monogenic-case-orchestrator` | waits for the user's go-ahead | | | | | |

Reorder, 2026-12-06: skills 1 (B1) and 9 (A3) merged before skill 10 (A1); skill 1 also before 9, which were still closing review fixes; build order is unchanged.

## Downloads

Summary of `conf/downloads.tsv` and `/data/runs/prefetch/state.json` (`PLAN.md` section 10.6). States for downloads: not queued, waiting, transferring, verified, failed, needs the user, deferred. Preparation rows: not started, running, done, failed.

| Item | First needed by | Size | State | Path |
|---|---|---|---|---|
| Exomiser data 2512 (phenotype, hg38, hg19) and CLI 15.1.0 | Step 0.5, skill 3 | 56.3 GB | verified 2026-12-05 (sha256 recorded, zips tested, unpacked to `/data/refs/exomiser/data/2512_*`) | `/data/refs/exomiser/` |
| Pipeline code, plugins and container images (raredisease 4.0.0, drop 1.0.0, rnaseq 3.26.0, sarek 3.8.1; 160 images) | Step 0.5, skills 2 and 8 | 239 GB of images | verified 2026-12-06 (160 images, none missing) | `/data/containers/` |
| GRCh38 FASTA (NCBI no-alt and Broad hg38) and GENCODE v29 GTF | Skills 2 and 8 | 4.2 GB | transferring (NCBI FASTA and GTF verified) | `/data/refs/grch38*`, `/data/refs/annotation/` |
| raredisease small references (Clinical-Genomics files, VEP plugins, QC resources, gnomAD chrM and SV) | Skill 2 | 1.9 GB | transferring | `/data/refs/raredisease/`, `/data/refs/vep/`, `/data/refs/gnomad/` |
| VEP cache 116 merged and Ensembl SpliceAI SNV scores | Skill 2 | 59.2 GB | transferring (Ensembl about 0.4 MB/s; about 20 h) | `/data/refs/vep/` |
| gnomAD v4.1 genomes (source for the frequency resources) | Skill 2 | 563.1 GB | waiting | `/data/refs/gnomad/4.1/` |
| CADD v1.7 GRCh38 (optional; non-commercial terms) | Skill 2 | 448.5 GB | waiting (last in queue) | `/data/refs/cadd/` |
| Public trio reads (GIAB AJ trio, 2x250, about 40-50x) and HG002 benchmark | Skill 2, level 2 | 464.1 GB | waiting | `/data/inputs/giab_aj_trio/`, `/data/refs/giab/` |
| Public blood RNA cohort SRP429744 (138 runs; first 60 first) | Skill 8, level 2 | 327.2 GB (first 60: 143.6 GB) | transferring | `/data/inputs/srp429744/` |
| DROP GTEx counts (Zenodo 6078397) | Skill 8, fallback | 18.9 GB | deferred | |
| Illumina SpliceAI scores (indel scores exist only here) | Skill 2 | unknown | needs the user (BaseSpace sign-in) | |
| gnomAD v4.1 exomes | Skill 2, optional | 198.4 GB | deferred | |
| Aligner indices (built after download) | Skills 2 and 8 | | not started | |
| RNA cohort alignment (after download) | Skill 8, level 2 | | not started | |

Queued total 1,924 GB in `conf/downloads.tsv` (552 rows) plus images; 6.7 TB free. Queue: `/data/runs/prefetch/state.json`; images: `/data/runs/prefetch-images/state.json`.

## Pause, 2026-12-06

The user paused the main session to set up a GitHub copy. No merge, push or new builder starts until they resume. These keep running in the background, each in its own worktree:

- skill 1 `hpo-extractor`, round 3 fixes (list in `/data/scratch/contracts-review/skill1-round3-fixlist.md`), branch `skill/hpo-extractor`. Next: score held-out v2 (`/data/scratch/hpo-heldout/v2/`, blind proposals ready), merge 0.1.2, final-review check, release.
- skill 10 `monogenic-evidence-integrator`: round 2 finished (105287b3; builder reports 376 skill tests, a 3000-example Hypothesis run passing, `human_pheno_match_min` 0.51 with Exomiser's `>=` confirmed by javap, p ceilings by tag). Next, on resume: gate 1 on a staged merge, merge, level 1 on the merge commit recorded in VALIDATION.md, tag `monogenic-evidence-integrator-v0.1.0`.
- skill 5 `gene-knowledge-lookup`: builder finished (d3fd3852, gate 1 and level 2 passed per the builder: 20 genes live, 178 of 178 second-route checks). Next, on resume: my gate-1 rerun on a staged merge, then merge. Open for the user before merge: its offline fixture is 2.0 MB of trimmed real API responses (PLAN 9.2 asks for the recorded copy; CLAUDE.md asks for synthetic rows in a real layout), and the Alliance, Monarch, IntAct and gnomAD responses are committed with their licences unread. Update 2026-12-06: fixture form allowed by the user; Alliance and IntAct CC BY 4.0, gnomAD CC0 (no SpliceAI field in the fixture); Monarch defers to upstream sources (PANTHER, ZFIN, Xenbase, phenotype rows without source), being checked with the other six services (/data/scratch/contracts-review/skill5-licences.md). Second check done: everything is cleared except Xenbase (12 homology rows in 4 files: research and education only, redistribution not addressed). Next: a builder replaces those rows with synthetic rows in the same layout and adds a NOTICE (licence, citation, capture date per service); then gate 1 and merge. Waiting for a builder slot.
- Download queue, PID 27600, state in `/data/runs/prefetch/state.json`.

Skill 9 0.1.1 is merged (80201921) and waits for `outliers` 1.0. Skill 4 starts at the next free builder slot.

## Detached jobs

| Run | What | State file | Started | Last check | State |
|---|---|---|---|---|---|
| prefetch | Download queue (`scripts/prefetch_queue.py --jobs 7 --per-host 2`, PID 27600) | `/data/runs/prefetch/state.json` | 2026-12-05 22:40 | 2026-12-06 pause | running, 278 verified, 4 transferring, 270 waiting, 2 deferred, 1 needs the user |
| prefetch-images | Pipeline code, plugins, 160 container images | `/data/runs/prefetch-images/state.json` | 2026-12-05 23:20 | 2026-12-06 01:31 | finished, 0 images missing |
| smoke-exomiser | Exomiser bundled examples (step 0.5) | `/data/runs/smoke-exomiser/state.json` | 2026-12-06 00:55 | 2026-12-06 01:01 | finished |
| smoke-drop | nf-core/drop 1.0.0 test profile (step 0.5) | `/data/runs/smoke-drop/state.json` | 2026-12-06 02:01 | 2026-12-06 03:05 | finished, 134 tasks, 0 failed |
| smoke-raredisease | nf-core/raredisease 4.0.0 test profile (step 0.5) | `/data/runs/smoke-raredisease/state.json` | 2026-12-06 02:40 | 2026-12-06 | finished, 719 tasks, 0 failed |
| smoke-exomiser-svmt | Exomiser SV and MT variant IDs; step-filter check | `/data/runs/smoke-exomiser-svmt/state.json` | 2026-12-06 05:08 | 2026-12-06 | finished |
| contracts-r6-exomiser | Exomiser step and hiPHIVE-source runs for contract round 6 | `/data/runs/contracts-r6-exomiser/state.json` | 2026-12-06 | 2026-12-06 | finished |
| suite-freeze-156c9120 | Full suite after the contract freeze merge | `/data/runs/suite-freeze-156c9120/state.json` | 2026-12-06 06:31 | 2026-12-06 06:37 | finished, no failure outside the baseline |
| suite-0.6-ad493d61 | Full suite after the step 0.6 merge | `/data/runs/suite-0.6-ad493d61/state.json` | 2026-12-06 | 2026-12-06 | finished; one load-sensitive upstream failure, passes alone |
| scb-level2-11d26165 | Skill 12 level-2 validation on merged code | `/data/runs/scb-level2-11d26165/state.json` | 2026-12-06 | 2026-12-06 | finished, PASS |
| baseline-tests | ClawBio suite baseline at 43addedb | `/data/runs/baseline-tests/state.json` | 2026-12-05 22:47 | 2026-12-05 22:58 | finished |

## Decisions and deviations

Dated, one line each: a changed order (including one caused by a late download), a reduced route, a deferred download, a contract change, an open item from `PLAN.md` section 13 that was settled.

- 2026-12-05: the user applied the Windows Update restart policy and the Defender exclusion (`PLAN.md` section 13 open item settled; checked in step 0.1).
- 2026-12-05: the user decided not to take a VM snapshot, against `PLAN.md` 10.10. An off-machine backup remote (step 0.3) is now the only protection against losing the VM.
- 2026-12-05: a Fable subagent ran successfully in this session (Claude Code 2.1.337).
- 2026-12-05: auto-compaction set to auto (near 400K tokens) for all models.
- 2026-12-05: Exomiser 2512 data fetched from Monarch's mirror (`data.monarchinitiative.org/exomiser/data/`, same file sizes): the Globus host named in the Exomiser 15.1.0 install guide ran at 0.1 MB/s. No checksum is published for these zips; sha256 recorded on arrival and `unzip -t` run.
- 2026-12-05: Ensembl (and its EBI mirror) run at 0.05-0.08 MB/s per connection from this VM; the VEP cache and SpliceAI SNV scores go through aria2c with 8-16 connections, about 20 h. Skill 2 is built last, so nothing waits on them.
- 2026-12-05: Container images follow the versions the existing wrappers pin (rnaseq 3.26.0, sarek 3.8.1), not the latest releases. Sentieon, Parabricks and GPU images are not pulled.
- 2026-12-05: GIAB AJ trio: `NIST_Illumina_2x250bps` chosen (only consistent PCR-free set at 30-60x for all three). The md5s in the GIAB index match a downloaded file; the md5 files inside the `reads/` folders are stale.
- 2026-12-05: SRP429744 confirmed: 138 paired-end runs, PAXgene whole blood, stranded total RNA (TruSeq Stranded Total RNA Ribo-Zero Globin). Donors are patients with chronic diseases. All 138 queued, the first 60 by accession first.
- 2026-12-05: raredisease 4.0.0's bundled interval lists match the Broad hg38 `Homo_sapiens_assembly38` dictionary, not the NCBI no-alt analysis set. Both FASTAs are queued; which one the RNA side shares is open (asked of the user).
- 2026-12-05: DROP's GTEx external counts (Zenodo 6078397, GENCODE 29) are unstranded poly(A); SRP429744 is stranded total RNA, so they cannot share a DROP group. The fallback in `PLAN.md` 9.3 does not work as assumed (asked of the user). GTEx counts stay deferred.
- 2026-12-05: Not public, so not queued: SweGen mobile-element frequencies, ClinVar SV BEDPE files, a production vcfanno config and HGNC clinical gene list for raredisease (to be built or the steps skipped when skill 2 is built). Illumina SpliceAI scores need a sign-in: listed for the user.
- 2026-12-06: no backup remote for now, by the user's decision (`PLAN.md` 10.9); the history exists only on this VM, with no snapshot. The user will raise it again.
- 2026-12-06: the Exomiser smoke run of step 0.5 ran before step 0.4, so the contract designer could read Exomiser's real gene and variant table layouts. Exomiser takes data settings as Java `-D` properties, not as CLI options.
- 2026-12-06: contracts frozen after six design rounds, each reviewed by `final-reviewer` on Fable. Each contract carries its own version; four stay 0.9 until real output confirms them. Decisions recorded in PLAN 5.1, 6.4, 9.2, 11.1 and 11.3: skill 10 reads four files; new `must_review.tsv`; `outliers.tsv` holds the tested set with skill 8's own calls and cut-offs, raw and normalised counts, no TPM; rules in `contracts/contract_io.py` are part of the contracts and fingerprinted per contract.
- 2026-12-06: the user agreed to the release rule for 0.9 contracts (PLAN 11.3): skills 10 and 12 may be released while a contract they carry is 0.9 and take a patch release, reviewed on Fable, at each promotion.
- 2026-12-06: the user approved step 0.6.
- 2026-12-06: Exomiser writes no table rows unless `inheritanceFilter` or `omimPrioritiser` runs; skill 3 keeps `inheritanceFilter` (`/data/runs/contracts-r6-exomiser/`).
- 2026-12-06: step 0.6 tooling merged. Four upstream files over 5 MB stay tracked, excused from the size rule only while their sha256 matches (`conf/repository_check_allow.tsv`). A schema copy one description patch behind passes the drift test with a warning, as `contracts/README.md` promises.
- 2026-12-06: `tests/agent_evals/test_run_summary.py::test_a_run_without_its_date_or_scope_is_always_rejected` (upstream) failed once on Hypothesis's too_slow health check while two builders ran their suites; it passes alone 3 of 3. Added to `conf/test_baseline.tsv` as `load`, not edited.
- 2026-12-06: skill 12 adds a plan file (`scb_plan.schema.json`) to choose gene, variant and inheritance mode, which PLAN 9.2 left unstated. Open for promotion of variant-calls: how `callers` and `normalised` are filled.
- 2026-12-06: the user decided that skill 1 (`hpo-extractor`) replaces the NegEx and ConText trigger lists, copied from a repository that states no licence, with the project's own lists labelled project prior. The old lists stay only in local, never-pushed history; accuracy is re-measured on level-2 sets A and B and the held-out set.
- 2026-12-06: the user chose a private GitHub repository with full history as the backup remote (step 0.3 had been local only). The copied NegEx/ConText lists remain in old `skill/hpo-extractor` commits reachable from `monogenic`, so the repository must not be made public until those commits are removed or a history-free snapshot replaces it.
- 2026-12-06: backup remote set: `backup` = https://github.com/ShiroiKage009/clawbio_doha_2026 (private; full history; Actions disabled by the user so upstream workflows do not run). Pushed `main`, `monogenic`, `contracts/v1.0`, `tooling/step-0.6`, `showcase/2026-12-06`, every `skill/*` branch and all tags. From now on every branch and tag is pushed after each merge, release and pause. The push credential is the user's fine-grained token held by `gh`; the session never handles it.
- 2026-12-06: the user allowed recorded, trimmed responses as a lookup skill's offline fixture (skill 5 asked; PLAN 9.2 fixture rules and CLAUDE.md amended). Condition kept from PLAN 9.2: the service's licence must permit it, so skill 5 merges only after its four services' licences are read.
- 2026-12-06: skill 1 validator policy changed after held-out v2 (Fable review): no detected negation cue or family context, and a relative's status disagreement, become flags, not rejections; an unverified exclusion never deletes an observed term; excluded-descendant pruning dropped (partly reverses final-review item 7); status and subject suggestions are not corrections. 0.1.2 merged as built and not released; 0.2.0 carries the change; v2 becomes a development set and a fresh blind v3, with blind error injection, scores the release once, whatever the result. Downstream check: Exomiser 15.1.0 and skill 5 drop excluded terms before scoring (javap; `gene_knowledge_lookup.py`).
- 2026-12-06: the user asked for a repository with only this project's work, referring to ClawBio. The backup repository is replaced by a clean export (`scripts/export_clean_repo.py`): our files in a flat layout, ClawBio as a submodule pinned at 43addedb, fresh history, `main` plus release tags. Skill branches and the fork's history stay on the VM only, so unmerged work has no off-machine copy (PLAN 10.9, CLAUDE.md).
