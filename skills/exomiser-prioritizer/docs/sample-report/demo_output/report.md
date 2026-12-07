# Exomiser base ranking (exomiser-prioritizer 0.1.1)

> ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.

## Run

- Mode: demo (bundled synthetic Exomiser output; genes FAKE1 to FAKE8 resolve to nothing)
- Case: DEMO-TRIO; proband PROBAND (sample 2 of 3 in the VCF)
- Exomiser 15.1.0, assembly hg38 (GRCh38), analysis mode from the bundled exome preset
- Data releases: genome 2512, ClinVar 2512 (dated 2025-12-04), phenotype 2512 (dated 2025-11-06)
- hiPHIVE sources: human, mouse, fish, ppi
- Inheritance filter: on; OMIM prioritiser: on
- Exomiser analysed 11 filtered variants in 8 genes
- RS_ID: 0 variants.tsv rows held an identifier that is not dbSNP

## Ranking (9 gene and mode rows)

| Rank | Gene | Mode | Combined | Phenotype | Variant | p | Human | Mouse | Fish | PPI | Diseases | Contributing variants |
|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| 1 | FAKE1 | AD | 0.9131 | 0.7214 | 1.0000 | 0.0004 | 0.7214 | 0.5532 | 0.0000 | 0.5021 | OMIM:999999 | 1-12345-A-G |
| 2 | FAKE2 | AR | 0.4127 | 0.5012 | 0.9388 | 0.0121 | 0.0000 | 0.5012 | 0.3108 | 0.5003 | OMIM:999998, OMIM:999999 | 2-20000-C-T, 2-20500-25000-N-<DEL> |
| 3 | FAKE3 | AD | 0.0522 | 0.2512 | 0.8644 | 0.2048 | 0.0000 | 0.0000 | 0.0000 | 0.2512 |  | 3-30000-G-A |
| 4 | FAKE-CLONE.4 | AD | 0.0000 | 0.0000 | 0.7026 | 0.6412 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |  | 4-40000-CT-C |
| 5 | FAKE2 | AD | 0.0731 | 0.5012 | 0.8420 | 0.1503 | 0.0000 | 0.5012 | 0.3108 | 0.5003 | OMIM:999998, OMIM:999999 | 2-21000-G-A |
| 6 | FAKE5 | XR | 0.0390 | 0.4411 | 0.7400 | 0.2301 | 0.4411 | 0.0000 | 0.0000 | 0.0000 | OMIM:999998 | X-50000-A-G |
| 7 | FAKE6 | AD | 0.0101 | 0.3301 | 0.6100 | 0.4120 | 0.0000 | 0.3301 | 0.0000 | 0.0000 |  | 6-60000-T-C |
| 7 | FAKE8 | MT | 0.0101 | 0.2700 | 0.6900 | 0.4120 | 0.0000 | 0.0000 | 0.2700 | 0.0000 |  | MT-3460-G-A |
| 9 | FAKE7 | ANY | 0.0000 | 0.0000 | 0.0000 | 1.0000 | 0.0000 | 0.0000 | 0.0000 | 0.0000 |  |  |

## Shortlist

candidates.tsv holds 10 rows: every mode and contributing variant of the 8 genes in the first 10 places of the ranking (ties kept). It carries no score and no rank; base_scores.tsv keeps every gene Exomiser ranked.

## Warnings

- FAKE7: mode ANY (no inheritance mode applied); its scores are the four decimals of genes.tsv, as the JSON holds no ANY entry

## Known limits

- The exome preset prioritises coding and splice-region variants only: REMM is not installed, so non-coding variants of a genome are filtered out, not scored.
- One VCF per run: structural variants and repeat expansions in other files of the manifest are not analysed here.
- The ranking is Exomiser's; this skill adds no score of its own.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
