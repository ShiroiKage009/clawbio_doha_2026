# Validation: synthetic-case-builder

## Level 2 (PLAN.md 9.2)

Criterion, from PLAN.md section 9.2, row 12:

> Twenty cases build twice to identical files; in each, the spiked genotypes fit the
> inheritance mode in every family member; `truth.json` lists the planted gene,
> variant and terms.

### Inputs

- Plan: `examples/level2_plan.json`, 20 cases (`L2-01` to `L2-20`): three each of
  `ad`, `de_novo`, `ar_hom`, `xr` and `xd`, four `ar_comp_het`, one `none`.
  Phenopackets are the bundled synthetic ones in `demo/phenopackets/`.
- Template A: the bundled synthetic trio, `demo/synthetic_template_trio.vcf` and `.ped`.
- Template B: a real nf-core/raredisease test-profile trio, kept outside the
  repository: `<raredisease results>/rank_and_filter/<case>_snv_ranked_research.vcf.gz`
  and `<raredisease results>/pedigree/<case>.ped`. The positions in the level-2 plan
  fit the short test contigs of that profile (chrX positions below 10000).

### Commands

Run from the repository root. `OUT` is any empty folder outside the repository.

```bash
S=skills/synthetic-case-builder/synthetic_case_builder.py
P=skills/synthetic-case-builder/examples/level2_plan.json

# Template A, twice
uv run python $S --input $P --output $OUT/synthetic_a
uv run python $S --input $P --output $OUT/synthetic_b
diff -r $OUT/synthetic_a/cases $OUT/synthetic_b/cases
uv run python $S --verify --input $OUT/synthetic_a

# Template B, twice
TV=<raredisease results>/rank_and_filter/<case>_snv_ranked_research.vcf.gz
TP=<raredisease results>/pedigree/<case>.ped
uv run python $S --input $P --template-vcf $TV --template-ped $TP --output $OUT/raredisease_a
uv run python $S --input $P --template-vcf $TV --template-ped $TP --output $OUT/raredisease_b
diff -r $OUT/raredisease_a/cases $OUT/raredisease_b/cases
uv run python $S --verify --input $OUT/raredisease_a
```

`--verify` re-reads each case folder and checks, per case: every interchange file
validates against its contract; each planted variant has exactly one record in
`variant_calls.vcf` and its genotypes equal those in `truth.json`; the genotypes fit
the case's pattern under the GENMOD 3.10.2 conditions and are Mendelian-consistent in
every member; `truth.json` names the gene and variants and its `hpo_terms` equal the
phenopacket's terms. The run passes when both `diff -r` print nothing and `--verify`
prints `PASS`. The `diff` covers `cases/` only: `report.md`, `result.json` and
`reproducibility/` record the output path and time.

The level-2 plan also runs in the test suite on template A
(`test_the_level2_plan_builds_twenty_cases_covering_every_pattern`), so a change that breaks it fails CI.

### Result

Run on 2026-12-06 on branch `skill/synthetic-case-builder` (commit `b8045cbd`),
before merge. Output in `/data/runs/scb-level2-prerun/` (outside the repository).

| Template | Cases | Two builds identical | `--verify` | sha256 of the sorted `cases/` checksums (first 16) |
|---|---|---|---|---|
| A, bundled synthetic trio | 20 | yes (`diff -r` empty) | `verified 20 cases: PASS` | `c2b49ce09c55e034` |
| B, raredisease test trio | 20 | yes (`diff -r` empty) | `verified 20 cases: PASS` | `fda1ef94fbb40661` |

Template B input checksums (sha256):

- `amusingmarmoset_snv_ranked_research.vcf.gz`: `5906d40c090cf62237f460e4a69ad684db19738d983092bfab1190dc75f1a436`
- `amusingmarmoset.ped`: `2b8883afc5259be47c1ee4f3777620f0a8a6acbbb2d33f6656dca87c0b742923`

Level 2: **PASS** on both templates.

### Rerun on the merged code (gate 2)

- Commit: `11d26165` on `monogenic` (merge of `skill/synthetic-case-builder`), 2026-12-06.
- Same commands as above, `OUT=/data/runs/scb-level2-11d26165`; template B was the raredisease 4.0.0 test-profile
  `amusingmarmoset_snv_ranked_research.vcf.gz` and `amusingmarmoset.ped`, read in place.
- Result: both `diff -r` empty; `verified 20 cases: PASS` on each template.

### Limits of this validation

- It shows determinism and internal consistency. It does not show that downstream
  skills find the planted variant; that is the workflow's level 3.
- PAR handling cannot be exercised on template B: its chrX is a short cut region
  (35001 bases in the header), so every chrX position above 10000 lies inside the
  first PAR interval of full GRCh38 coordinates. The plan uses positions below
  10000, outside all PAR intervals, and the PAR refusal is tested only on template A.
- No RNA signal is planted (`rna_signal` in `truth.json` records only what the plan
  states).

## Version 0.2.0: real published variants on a real GRCh38 background

Why: skill 3 (`exomiser-prioritizer`) must measure top 1, 5 and 10 on cases from this skill
(PLAN.md 9.2 row 3). The 0.1.0 cases plant made-up genes at made-up positions, which
Exomiser cannot annotate (`/data/runs/exomiser-l2cases-27060231`: 37 variants loaded, none kept).

Criterion: PLAN.md 9.2 row 12 again (twenty cases build twice to identical files; the
spiked genotypes fit the mode in every member; `truth.json` lists gene, variant and terms),
now with real variants, plus: the 0.1.0 synthetic outputs do not change.

### Inputs (all outside the repository)

| Input | Release and file | Checksum (sha256) | Licence |
|---|---|---|---|
| Published cases | phenopacket-store 0.1.27, `all_phenopackets.zip` (GitHub release asset; tag commit `3f3619800b2c949f8bfb457a122346c2fae7e482`), unpacked to `/data/work/scb-sources/phenopacket-store-0.1.27/unpacked/0.1.27` (10,377 records) | zip `d0c70005bb09b87035087516252b6b539fbc0415be7c664b73c9cde7eedf205a`, matching the digest GitHub publishes | BSD-3-Clause (LICENSE at the tag) |
| Inheritance modes | HPO release v2025-05-06, `phenotype.hpoa` (`/data/work/scb-sources/hpo-v2025-05-06/`) | `c58e5296828054d5e9eca80297944e05b4b72f8610d58dc51405fdc99284cad3` (no digest published; recorded on arrival) | not read: LICENSE.md points to hpo.jax.org/app/license, which returned 404 on 2026-12-06. Used locally, not redistributed |
| Publication dates | NCBI E-utilities esummary for the 20 selected PMIDs, captured 2026-12-06 (`/data/work/scb-sources/pubmed/esummary-2026-12-06.json`) | `6d3e7c58e5c6e94ee1a33ab1895064fa4ff7092790b5c6c1f91847cc661cd67f` | public metadata |
| Background | GIAB HG002 GRCh38 v5.0q small-variant benchmark VCF, a draft release (`conf/downloads.tsv`, verified by the prefetch queue) | `c7f9d7a4781f1f0a8a42ec54b051d6b95db1935c5e12318bae219740f9c50dc8` | public (GIAB) |
| Reference | Broad `Homo_sapiens_assembly38.fasta` and `.fai` (`/data/refs/grch38_broad`, verified by the prefetch queue) | fasta `93157a161863464c9435062fd67c173fdaf99cb8b32f1455018361387ffa5564` (published md5 matched; `/data/runs/prefetch/state.json`) | public |

**Background choice.** GIAB HG002 v5.0q was chosen over the nf-core/raredisease test trio
because it is genome-wide (chr1 to chr22, X and Y: 5,945,525 records), while the test trio
covers nine short regions. The machine holds a GIAB benchmark VCF for HG002 only, so the
parents are simulated (`--make-background`): one proband allele from each parent, the
other parental allele REF; a male's non-PAR chrX allele from the mother. Kept 5,106,242
records (chr1-22 and chrX); dropped 690,722 for FILTER (HET, GAP, DIP), 85,168 on chrY,
63,392 with a spanning-deletion `*` allele, 1 for ploidy. HG002's sex was read from its
non-PAR chrX calls: 136,087 haploid, 99 diploid, so male. Each case VCF is about 256 MB
(4.8 GB for 20 cases).

### Commands

Run from the repository root on commit `ae34ecd4` (script `/data/runs/scb-real-ae34ecd4/run.sh`,
launched detached with `state.json`):

```bash
S=skills/synthetic-case-builder/synthetic_case_builder.py
R=/data/runs/scb-real-ae34ecd4
BG=/data/work/scb-bg-v5.0q-ae34ecd4
uv run python $S --make-background --input /data/refs/giab/benchmark/v5.0q/HG002_GRCh38_v5.0q_smvar.vcf.gz --output $BG
uv run python $S --select-real --input /data/work/scb-sources/phenopacket-store-0.1.27/unpacked/0.1.27 \
  --output $R/selection --hpoa /data/work/scb-sources/hpo-v2025-05-06/phenotype.hpoa \
  --pubmed /data/work/scb-sources/pubmed/esummary-2026-12-06.json \
  --template-vcf $BG/background_trio.vcf.gz --template-ped $BG/background_trio.ped \
  --reference /data/refs/grch38_broad/Homo_sapiens_assembly38.fasta
uv run python $S --input $R/selection/real_plan.json --output $R/real_a
uv run python $S --input $R/selection/real_plan.json --output $R/real_b
diff -r $R/real_a/cases $R/real_b/cases
uv run python $S --verify --input $R/real_a
```

The PMIDs for the esummary call were taken from a first selection run with the same inputs
and no `--pubmed` (selection does not depend on dates), then fetched with
`esummary.fcgi?db=pubmed&retmode=json&id=<the 20 PMIDs>`.

### Result (2026-12-06)

- Background: 1 min 46 s. Selection: 6 s, 20 cases from 10,377 records (6,336 usable;
  left out: 1,928 disease with no mode in phenotype.hpoa, 1,142 fewer than three observed
  terms, 635 no VCF record, 202 disease with several modes, 131 no pattern fits, 3 other).
  Every selected variant's REF matched GRCh38 and was left-aligned. Each build about 3 min.
- `diff -r` of the two builds: empty. `--verify`: `verified 20 cases: PASS`.
  sha256 of the sorted `cases/` checksums (first 16): `487dbd83dbb95722`.

| Pattern | Cases (gene, variant) |
|---|---|
| de_novo | GNB1 1-1806509-T-C; BRAF 7-140778066-G-T; NIPBL 5-36984850-TA-T; FBXO11 2-47822260-A-C |
| ad | RNU4-2 12-120291839-T-TA; ANKRD11 16-89282151-TTC-T; FBN1 15-48425483-C-T |
| ar_hom | NFU1 2-69419545-A-G; SLC6A17 1-110174012-G-A; TBK1 12-64474323-T-G; NHLRC1 6-18122148-A-C |
| ar_comp_het | CLDN16; LONP1; SLC45A2; PCYT1A (two variants each, one from each parent) |
| xr | FGD1 X-54470712-A-AG; PIGA X-15331551-G-A; ABCB7 X-75070433-C-T |
| xd | ZMYM3 X-71242334-A-G (male); MECP2 X-154030948-G-A (female) |

Eight cases have a female proband on the male background (listed in `report.md`, and in
each `truth.json` note). One background record was replaced by a planted variant (SLC45A2).

### Synthetic mode unchanged

- Demo: a test pins the sha256 of every 0.1.0 demo case file, as the released code wrote
  them (`test_synthetic_mode_writes_the_released_0_1_0_case_files_apart_from_the_version_string`);
  0.2.0 matches with the producer version written back to 0.1.0. The demo snapshot's
  `report.md`, `result.json` and case files differ from 0.1.0's only in the version string.
- Level-2 plan rebuilt on both templates (`/data/runs/scb-real-ae34ecd4/synthetic-recheck`)
  against `/data/runs/scb-level2-11d26165`: 160 case files each, 0 differ after the version
  string is normalised; the VCFs are byte-identical without normalisation. The version
  string sits in the case files (`producer`, `tool_version`, `createdBy`), so "byte-identical"
  holds only modulo it.

### Rerun on the merged code (gate 2, 0.2.0)

- Commit: `864e31ac` on `monogenic` (merge 4d48ce38 of `skill/synthetic-case-builder-r2` at 2a25258d), 7 December 2026.
- Script `/data/runs/scb-level2-4d48ce38/run.sh`: the level-2 plan on template A and on the raredisease 4.0.0 test-profile template B, each built twice; then the background, the selection and the real-variant plan built twice, all as in the commands above.
- Result: all three `diff -r` empty; `verified 20 cases: PASS` on each of synthetic, raredisease and real.
- Against the earlier runs: the 120 differing case files of each template versus 0.1.0 at `11d26165` differ only in the version string; the 20 real-variant cases equal the branch run at `ae34ecd4` file for file; the selection plan differs only in its output paths.

### Limits

- The background parents are simulated: no de novo calls, no parent-only variants, no
  homozygous-ALT parent where the proband is heterozygous. Trio filtering is easier than on
  a real trio. A real public trio VCF would remove this limit.
- Phenopacket-store records are published patients, not this project's; the family
  genotypes (de novo or inherited, which parent is affected) are the builder's choice.
- HG002 is male; female cases carry a male's chrX background calls.
- `gene_first_disease_report` is null in every case (not looked up), so these cases cannot
  serve the novel-gene benchmark yet; ClinVar status is `not_checked`.
- It shows determinism and internal consistency, not that Exomiser ranks the genes; that is
  skill 3's level 2, run by the main session.

## Version 0.2.1 (7 December 2026)

Patch release. The case-building code is unchanged from 0.2.0. New: the release sample report in `docs/sample-report/` (user, 7 December 2026: a sample report for each release), whose family table gives one row per person with roles from the PED links; `reportlab` added to the `synthetic-case-builder` extra.

- Demo snapshot: every changed line is the version string (0.2.0 to 0.2.1); `uv run pytest skills/synthetic-case-builder/tests -m demo_snapshot --inline-snapshot=fix`.
- Sample report: `uv run --extra synthetic-case-builder python skills/synthetic-case-builder/docs/sample-report/make_sample_report.py --output <dir>` run twice into separate folders gave identical case files and an identical PDF (reportlab 5.1.0, invariant mode).
- Skill tests 130 passed with all extras installed; from a fresh worktree with plain `uv sync`, the 3 rendering tests skip.

## Version 0.3.0 (7 December 2026): designed variants

A plan case with `"origin": "designed"` plants a variant the plan author chose in a real gene. Requested by the user on 7 December 2026 ("Pick my own"). Reviewed as a plan by the main session the same day.

### Inputs (on disk, not in the repository)

| Input | File | Release |
|---|---|---|
| Gene annotation | /data/refs/annotation/gencode_v29/gencode.v29.annotation.gtf.gz | GENCODE 29 (Ensembl 94), header date 2018-08-30 |
| HPO ontology | /data/refs/hpo/v2025-05-06/hp.obo | data-version hp/releases/2025-05-06 |
| gnomAD | /data/refs/gnomad/4.1/vcf/genomes | v4.1 genomes sites VCFs |
| Background, reference | as for 0.2.0 | HG002 v5.0q trio with simulated parents; Homo_sapiens_assembly38.fasta |

Coordinates: GENCODE's data format page gives column 4 as 1-based; Ensembl's GFF/GTF format page (release 116) says both start and end are included. Both were read on 7 December 2026 and are cited in `tests/test_scb_designed.py`.

### Checks on real data

The 20 published variants of the 0.2.0 run (`/data/runs/scb-real-ae34ecd4/selection/real_plan.json`) were checked with `scb_designed.gene_problems` against the real GENCODE v29 file. All 20 lie in their genes, including the snRNA gene RNU4-2 (ENSG00000202538.1). Reading the 20 gene rows took 11 s.

Their 487 HPO terms checked against hp.obo 2025-05-06:
- With names only, 6 were refused.
- Accepting EXACT synonyms clears 2 of them: "Sleep disturbance" for HP:0002360.
- The other 4 are labels from the records' newer HPO release, such as "Moderate intellectual disability" for HP:0002342, which the pinned release names "Intellectual disability, moderate". They stay refused; see Gotchas.

### Designed run

Run folder: `/data/runs/scb-designed-266afaa3/` (code at 266afaa3, version string 0.2.1; the code is otherwise as released). Plan: `/data/work/scb-designed-266afaa3/designed_plan.json`. It has two designed cases, each a different allele at the position of a published variant, with that record's terms relabelled from the pinned hp.obo:

| Case | Gene | Variant (published allele) | Pattern | gnomAD v4.1 AF |
|---|---|---|---|---|
| DESIGNED-BRAF | BRAF ENSG00000157764.13, chr7:140719327-140924928 | 7-140778066-G-A (G>T) | de_novo | absent |
| DESIGNED-FBN1 | FBN1 ENSG00000166147.13, chr15:48408306-48645849 | 15-48425483-C-G (C>T) | ad | absent |

```bash
uv run python skills/synthetic-case-builder/synthetic_case_builder.py --input designed_plan.json --output designed_a \
  --gene-annotation gencode.v29.annotation.gtf.gz --hpo-obo hp.obo --gnomad /data/refs/gnomad/4.1/vcf/genomes
uv run python skills/synthetic-case-builder/synthetic_case_builder.py --verify --input designed_a
```

Results:
- Built twice (designed_a and designed_b, about 45 s each, 976 MB in all); `diff -r` of the cases is empty.
- `--verify`: `verified 2 cases: PASS`.
- A plan naming MECP2 (ENSG00000169057) for the chr7 variant is refused before anything is written: `MECP2 is on chrX, not chr7`.

### Unchanged

- The synthetic demo snapshot changes only in the version string, as do the sample report case files.
- Cases without `origin` take none of the new checks; a test builds a real-gene plan without it, outside its gene, as before.

### Limits

- The checks place a variant in a gene's span; they do not predict its consequence, which can be intronic.
- The HGNC id is not checked against its symbol, because GENCODE has no HGNC ids.
- Derived variants (similar to published but different, and novel) are not built. They need a truth contract change and Fable design; see the main session's board.

### Rerun on the merged code (gate 2, 0.3.0)

- Commit: `60fa0234` on `monogenic` (merge f5d8c1d2 of `skill/synthetic-case-builder-r4` at ced6c61d), 7 December 2026. Script `/data/runs/scb-level2-60fa0234/run.sh`.
- Synthetic template A, raredisease template B, and the real-variant selection and plan, each built twice: all `diff -r` empty, `verified 20 cases: PASS` on each.
- Designed plan (`/data/work/scb-designed-266afaa3/designed_plan.json`) built twice: identical, `verified 2 cases: PASS`. The wrong plan (MECP2 named for a chr7 variant) exits 2 and writes nothing.
- Against the earlier runs (0.1.0 at 11d26165, 0.2.0 at 4d48ce38, the designed run at 266afaa3): every differing case file differs only in the version string.
- Sample report: `docs/sample-report/sample-case-report-v0.3.0.pdf`; its tests pass with the `synthetic-case-builder` extra (9 passed), and skip without reportlab.

## Version 0.3.1: designed-case report in the docs

- New `docs/sample-report/make_designed_report.py`: renders the designed cases of a run as a PDF (reportlab, `invariant=1`). Part 1 holds the family, the HPO terms, VCF record counts per chromosome, QC and must-review; part 2, after a page break, the answer key: gene and span, planted records read back from the VCF by exact allele, and file checksums.
- Tests (`tests/test_make_designed_report.py`, 6): exact-allele VCF scan, never another allele at the same position; part 1 carries no gene symbol, gene id, position or variant key and part 2 carries all four; two renders are byte-identical and write only under `--output`; a run without designed cases exits 2 and writes nothing; without reportlab a designed run exits 2 with the install hint (found by the standalone check, which runs without extras).
- Real run: `/data/runs/scb-level2-60fa0234/designed_a` (gate 2 of 0.3.0) rendered to `/data/runs/scb-level2-60fa0234-report/designed-cases-v0.3.0-docs-script.pdf`, 3 pages; read page by page. The planted records read back are 7-140778066-G-A (HG002 0/1, parents 0/0) and 15-48425483-C-G (HG002 and father 0/1, mother 0/0), as in each truth.json.
- The builder is unchanged: the demo snapshot and the sample case differ from 0.3.0 only in the version string. Sample report: `docs/sample-report/sample-case-report-v0.3.1.pdf`.

### Rerun on the merged code (gate 2, 0.3.1)

- Commit: `118da69d` on `monogenic` (merge of `skill/synthetic-case-builder-r5` at 4dba96db), 7 December 2026. Script `/data/runs/scb-level2-118da69d/run.sh`, the 0.3.0 gate-2 script plus the designed-case report.
- Synthetic, raredisease, real and designed cases each built twice: identical, `--verify` PASS on all four; the wrong designed plan exits 2 and writes nothing.
- Against 0.3.0 at `60fa0234`: the designed and real case files differ only in the version string.
- Designed-case report rendered from `designed_a` to `/data/runs/scb-level2-118da69d/designed-cases-report.pdf` (exit 0, 13,450 bytes); it stays outside the repository because it quotes real-background calls.
