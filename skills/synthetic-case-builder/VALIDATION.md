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
