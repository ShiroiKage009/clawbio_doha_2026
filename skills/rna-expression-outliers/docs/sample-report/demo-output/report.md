# RNA expression outliers (OUTRIDER)

- Mode: demo (bundled synthetic matrix and a synthetic results table; no OUTRIDER fit)
- Count matrix: counts.tsv (120 genes, 12 samples, gene identifiers: symbol)
- Metadata: metadata.tsv
- Proband: SYN01; relatives: SYN02
- Genome build: GRCh38

## Cohort

- 12 samples in the cohort; DROP's minimum is 10 and its recommendation 50.
- Warning: 12 samples, fewer than 50: DROP recommends at least 50, and power to call outliers is lower in a smaller cohort.

## Fit

- No fit: the demo reads a synthetic demo table in the OUTRIDER 1.26.3 layout made by demo/make_demo.py (leave-one-out z-scores), so its numbers are not OUTRIDER's.
- Genes tested: 119 of 120.
- Filter: OUTRIDER's minimum-count filter (no read in any sample, or fewer than one read per 100 samples). DROP's FPKM filter did not run: it needs gene lengths, so give --gtf with the annotation the counts were made with.
- Calls: padj (Benjamini-Yekutieli, transcriptome-wide, per sample) at most 0.05; no z-score cut-off (DROP's default 0).
- OUTRIDER is provided under the CC BY-NC 4.0 licence, for academic and non-commercial use (LICENSE file in the OUTRIDER 1.26.3 container, read 2026-12-06).

## Proband

- 2 gene rows written for SYN01 (genes of --genes only); 1 called.

| Gene | Ensembl | zScore | padj | raw | normalised |
|---|---|---|---|---|---|
| FAKE007 |  | -4.79 | 0.00108 | 16 | 15.1 |

## Genes of the list with no row

- FAKE999: not in the count matrix
- FAKE120: did not pass the expression filter

## Not assessable from this input

- **splicing**: not assessable: a gene count matrix holds no split-read or junction counts; FRASER needs junction counts from the RNA alignments. No row is written; this is never evidence that the proband has no splicing outlier.
- **allelic**: not assessable: a gene count matrix holds no allele-specific counts; mono-allelic expression needs read counts at heterozygous DNA variants. No row is written; this is never evidence that the proband has no allelic outlier.

## Contract

- outliers.tsv follows outliers/0.9; expression rows only.
- Columns this input cannot fill (always empty): other_gene_names, contig, start, end, strand, variant_key, p_value_gene, padj_gene, junction_counts, junction_total_counts, gene_split_reads, ref_count, alt_count.
- gene_id is the Ensembl identifier without version; a symbol matrix gives gene_mapped false.

## Warnings

- 12 samples, fewer than 50: DROP recommends at least 50, and power to call outliers is lower in a smaller cohort

---

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
