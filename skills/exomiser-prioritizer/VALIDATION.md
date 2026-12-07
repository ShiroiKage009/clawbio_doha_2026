# Validation: exomiser-prioritizer

## Level 2 (PLAN.md 9.2)

Criterion, from PLAN.md section 9.2, row 3:

> Exomiser's bundled Pfeiffer example ranks FGFR2 first, as its documentation shows; the
> bundled family example runs with its PED; then cases from skill 12, top 1, 5 and 10

Script: `validation/exo_level2.py`. It runs this skill's own script, and Exomiser directly for
one probe. It imports no other skill. Exomiser 15.1.0 and data 2512 come from
`/data/refs/exomiser/` (read-only). The outputs stay outside the repository.

### Run 1: bundled examples and probes (code at 103a178a, 6 December 2026)

```bash
uv run python skills/exomiser-prioritizer/validation/exo_level2.py \
  --exomiser-home /data/refs/exomiser/cli/exomiser-cli-15.1.0 --exomiser-data /data/refs/exomiser/data \
  --work /data/work/exomiser-level2-103a178a --out /data/runs/exomiser-level2-103a178a \
  --steps pfeiffer,family,humanonly,v2probe
```

State file: `/data/runs/exomiser-level2-103a178a/state.json`; result: `level2.json` in the same folder. Total work disk was 12 MB.

| Step | What ran | Result | Time | Pass |
|---|---|---|---|---|
| pfeiffer | Skill on `examples/Pfeiffer.vcf.gz` with `pfeiffer-phenopacket.yml` (version 1 YAML, passed as given), GRCh37 | 264 base rows; rank 1 FGFR2 AD, combined 0.9652 (Exomiser's docs show FGFR2 first; the step 0.5 smoke run also gave 0.9652) | 54 s | yes |
| family | Skill on `Pfeiffer-quartet.vcf.gz` with `Pfeiffer-quartet.ped`, and the proband terms of `pfeiffer-family.yml` written as a version 2 Phenopacket (phenopacket/1.0, 0 contract errors), so Exomiser read the skill's version 1 copy | Exit 0; proband ISDBM322017, 4 samples, 10 genes with 12 variants; rank 1 ITGB1; FGFR2 not ranked | 150 s | yes (the criterion is that it runs with its PED) |
| humanonly | Pfeiffer with `hiphive_run_params: human` | Accepted; `hiphive_sources` ["human"], `hiphive_default` false; no mouse, fish or PPI score above 0 in any row (the skill refuses the run if the JSON or the TSV holds one); FGFR2 still rank 1 | 41 s | yes |
| v2probe | Exomiser itself, given a version 2 Phenopacket JSON of Pfeiffer by `--sample` | Exit 0; 264 gene rows, FGFR2 first; the JSON's `queryPhenotypeTerms` are the six terms of the file | 49 s | probe |

Findings:

- **Exomiser 15.1.0 accepts a Phenopacket version 2 JSON file.** That answers open question 1 of `contracts/README.md` ("Does Exomiser 15.1.0 accept a Phenopacket 2.0 file?"). The probe had no excluded term, so it does not show whether Exomiser reads `excluded` as it reads `negated`. The skill still writes the version 1 copy, which is tested end to end (family step). Dropping the copy is a contract decision for the caller.
- **Family: FGFR2 is not ranked.** In the quartet VCF, the proband's FGFR2 call at 10:123256215 is `1/0` with AD `1,0` and DP 1. The bundled family run of step 0.5, with its own analysis file (`/data/runs/smoke-exomiser/results/Pfeiffer-quartet-hiphive-exome-PASS_ONLY.genes.tsv`), also ranks ITGB1 first. Which filter removes the FGFR2 variant was not traced.
- With only the run's assembly configured (`-Dexomiser.hg19.data-version` and no hg38 setting), Exomiser starts and runs.

An earlier launch at 37fe9c94 was stopped during its first step (`/data/runs/exomiser-level2-37fe9c94/state.json`). Parsing the real smoke-run output had just shown that genes.tsv `OMIM_SCORE` is the score of the row's mode. That code was fixed with a known-answer test (103a178a) before this run.

### Run 2: cases from skill 12 (three of them, code at 27060231)

```bash
uv run python skills/exomiser-prioritizer/validation/exo_level2.py \
  --exomiser-home /data/refs/exomiser/cli/exomiser-cli-15.1.0 --exomiser-data /data/refs/exomiser/data \
  --work /data/work/exomiser-l2cases-27060231/runs --out /data/runs/exomiser-l2cases-27060231 \
  --steps cases --cases /data/work/exomiser-l2cases-27060231/cases
```

The cases folder links to L2-01, L2-02 and L2-03 of skill 12's level-2 output (`/data/runs/scb-level2-11d26165/synthetic_a/cases/`). Each case was run through `--input <case folder>`: variant_calls.json, family.ped, phenopacket.json (version 2) and qc.json (pass).

| Case | Exit | Time | Exomiser | Rows | Truth gene place |
|---|---|---|---|---|---|
| L2-01 | 0 | 40 s | 37 variants loaded, 0 passed its filters | 0 | not ranked |
| L2-02 | 0 | 42 s | as above | 0 | not ranked |
| L2-03 | 0 | 38 s | as above | 0 | not ranked |

The files of skill 12 pass this skill's checks (manifest, PED, Phenopacket, QC) and Exomiser runs on them. **Top 1, 5 and 10 cannot be measured on these cases.** They plant the reserved genes FAKE1 to FAKE8 at synthetic positions (L2-01: `1-1200-A-G`), which Exomiser's transcript data does not annotate. The empty ranking is correct for them. The skill does not refuse it, because the log reports 0 analysed variants.

### Run 3: top 1, 5 and 10 on skill-12 real-variant cases (code at 69e98766, 7 December 2026)

```bash
uv run python skills/exomiser-prioritizer/validation/exo_level2.py \
  --exomiser-home /data/refs/exomiser/cli/exomiser-cli-15.1.0 --exomiser-data /data/refs/exomiser/data \
  --work /data/work/exomiser-l2real-69e98766/runs --out /data/runs/exomiser-l2real-69e98766 \
  --steps cases --cases /data/work/exomiser-l2real-69e98766/cases
```

The cases folder links to the 20 cases of synthetic-case-builder 0.2.0's gate-2 run (`/data/runs/scb-level2-4d48ce38/real_a/cases/`): published GRCh38 variants from phenopacket-store 0.1.27 planted on an HG002 GIAB v5.0q background (about 5.2 million records per case) with simulated parents. Result (`level2.json`): **top 1: 18 of 20, top 5: 19, top 10: 19**; every case exited 0 in about 2 minutes.

| Case | Truth gene | Mode | Planted variants | Exit | Time | Rows | Truth gene place |
|---|---|---|---|---|---|---|---|
| REAL-00031312 | GNB1 | AD | 1 | 0 | 113 s | 346 | 1 |
| REAL-0020009a | BRAF | AD | 1 | 0 | 114 s | 346 | 1 |
| REAL-00376d6d | NFU1 | AR | 1 | 0 | 101 s | 281 | 1 |
| REAL-0038b965 | NIPBL | AD | 1 | 0 | 113 s | 281 | 1 |
| REAL-003b952e | SLC6A17 | AR | 1 | 0 | 105 s | 281 | 1 |
| REAL-005fcc83 | FBXO11 | AD | 1 | 0 | 109 s | 346 | 1 |
| REAL-006619ab | RNU4-2 | AD | 1 | 0 | 115 s | 344 | not ranked |
| REAL-007b0931 | ANKRD11 | AD | 1 | 0 | 110 s | 344 | 1 |
| REAL-00818e11 | FBN1 | AD | 1 | 0 | 107 s | 335 | 1 |
| REAL-00a86e3e | TBK1 | AR | 1 | 0 | 110 s | 346 | 1 |
| REAL-00d01186 | NHLRC1 | AR | 1 | 0 | 106 s | 346 | 1 |
| REAL-00d64f87 | CLDN16 | AR | 2 | 0 | 101 s | 346 | 1 |
| REAL-00e3a3fd | LONP1 | AR | 2 | 0 | 109 s | 346 | 3 |
| REAL-00fd794c | SLC45A2 | AR | 2 | 0 | 114 s | 281 | 1 |
| REAL-0120b231 | FGD1 | XR | 1 | 0 | 125 s | 346 | 1 |
| REAL-0152d8f3 | PCYT1A | AR | 2 | 0 | 113 s | 281 | 1 |
| REAL-01b59b9e | ZMYM3 | XD | 1 | 0 | 102 s | 403 | 1 |
| REAL-027238cf | PIGA | XR | 1 | 0 | 100 s | 346 | 1 |
| REAL-030e885e | MECP2 | XD | 1 | 0 | 113 s | 334 | 1 |
| REAL-09c0d865 | ABCB7 | XR | 1 | 0 | 114 s | 346 | 1 |

- RNU4-2 is not ranked as a gene, but its variant is: Exomiser labels `12-120291839-T-TA` `intergenic_variant` and assigns it to PXN, which ranks 2 on this variant alone (contributing, whitelisted, ClinVar primary interpretation PATHOGENIC in `variants.tsv`). So the truth variant is at place 2 under the wrong gene. That RNU4-2, a non-coding snRNA gene, is missing from Exomiser 2512's transcript data is inferred from the label, not looked up. Gene-level top-k counts this case as a miss, as it should: a reader would see PXN.
- A pilot of three cases on 0.1.0 (`/data/runs/exomiser-l2real-cfb5a88b-pilot`) found the dbVar `RS_ID` values fixed in 0.1.1; NFU1 was rank 1 there too.
- Limits: the parents are simulated from HG002 by Mendelian transmission (no real de novo background, no parent-only variants), so inheritance filtering is easier than on a real trio. The truth variants are published records; 9 of the 24 are on Exomiser's whitelist (`WHITELIST_VARIANT` 1), which keeps a variant through the frequency and effect filters. These numbers measure the skill on this case set, not Exomiser's accuracy in general.

### Planning note kept from before run 3: top 1, 5 and 10 on skill-12 cases with real genes

This needs a case set from skill 12 whose plan plants real disease variants (for example the GRCh38 `vcfRecord` of the CAUSATIVE interpretations in the phenopacket-store files at `/data/runs/lit-level2-prerun/phenopackets/`) on a template whose background is real exome or genome calls on GRCh38. Building it is skill 12's job, run separately. Then:

```bash
uv run python skills/exomiser-prioritizer/validation/exo_level2.py \
  --exomiser-home /data/refs/exomiser/cli/exomiser-cli-15.1.0 --exomiser-data /data/refs/exomiser/data \
  --work /data/work/exomiser-l2real-<commit> --out /data/runs/exomiser-l2real-<commit> \
  --steps cases --cases <folder of case folders with truth.json>
```

Estimate: Exomiser needed 54 s for the 37,709 records of Pfeiffer and 150 s for the 300,036 records of the quartet (300,925 alleles loaded), so about 40 s to start plus about 0.35 ms per record. An exome-sized background runs in about 1 to 2 min per case. A genome (about 4.5 million records) needs about 25 min per case, about 8 h for 20 cases. Disk is small (under 50 MB per case for the outputs). Run one heavy job at a time.

### Other checks on real output

`--parse` was run on the three real outputs of the step 0.5 smoke run (`/data/runs/smoke-exomiser/`: Pfeiffer, Pfeiffer quartet, NA19722 POMP hg38), copied to a scratch folder with the saved standard output as `<prefix>.log`. After the OMIM fix, all three parse with no error: 264 rows (249 genes), 10 and 4 rows. They pass base-scores/1.0 and candidates/1.0.

#### RS_ID holds dbVar accessions (7 December 2026, fixed in 0.1.1)

The top 1, 5 and 10 pilot on real-variant trio cases from synthetic-case-builder 0.2.0 (Exomiser 15.1.0, data 2512, GRCh38; skill at cfb5a88b) stopped two of three cases with exit 2: `error: candidate rows do not meet candidates/1.0: row 11 $.rs_id: 'nsv3281164' does not match '^rs[1-9][0-9]*$'` (logs `/data/work/exomiser-l2real-cfb5a88b/runs/cases/REAL-00031312.skill.log` and `REAL-00d64f87.skill.log`). The input VCFs' ID column is all `.`; Exomiser fills `RS_ID` itself. Counts of `RS_ID` cells per case, digits replaced by N:

| Case (variants.tsv under `/data/work/exomiser-l2real-cfb5a88b/runs/cases/<case>/exomiser/output/`) | rsN | empty | nsvN | esvN | Exit at cfb5a88b |
|---|---:|---:|---:|---:|---|
| REAL-00031312 | 1246 | 475 | 19 | 8 | 2 |
| REAL-00d64f87 | 1246 | 476 | 19 | 8 | 2 |
| REAL-00376d6d | 1122 | 389 | 12 | 2 | 0 (no dbVar cell in a shortlisted gene) |

NCBI E-utilities esummary (db=dbvar, read 7 December 2026) gives nsv3281164 (study nstd152) and esv3558241 (study estd215), both from REAL-00031312, as dbVar copy number variation records. candidates/1.0 defines `rs_id` as a dbSNP identifier, so 0.1.1 writes null for any `RS_ID` that does not match its pattern and counts the dropped cells by prefix (`rs_id_not_dbsnp` in result.json, the `RS_ID:` line of report.md).

Live rerun of REAL-00031312 with the fix (code at c06c2d02; output `/data/scratch/exo-r2-check/REAL-00031312`, log `/data/scratch/exo-r2-check/REAL-00031312.skill.log`):

```bash
uv run python skills/exomiser-prioritizer/exomiser_prioritizer.py --input /data/work/exomiser-l2real-cfb5a88b/cases/REAL-00031312 \
  --case-id REAL-00031312 --exomiser-home /data/refs/exomiser/cli/exomiser-cli-15.1.0 --exomiser-data /data/refs/exomiser/data \
  --output /data/scratch/exo-r2-check/REAL-00031312
```

Exit 0; Exomiser 186 s; 346 base rows, 14 candidate rows (11 shortlisted genes), both files pass their contracts. `rs_id_not_dbsnp` = 27 rows (nsv 19, esv 8, all dbVar). The truth gene GNB1 (AD) ranks 1, combined score 0.9799. VCX3B, whose contributing variant carried nsv3281164, is shortlisted with an empty `rs_id`. REAL-00d64f87 was not rerun.
