# WGS input check (wgs-input-checker 0.1.1)

> ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.

- Case: democase; proband: PROBAND; individuals: FATHER, MOTHER, PROBAND
- Mode: demo; options: --demo
- Input checks: **pass**
- Reference: synthetic_reference.fasta (source: pipeline params (fasta); sha256 not computed)
- QC overall status (qc/0.9): **pass**
- Must-review rows: 24

## Input checks

| Check | Subject | Status | Detail |
|---|---|---|---|
| pedigree | democase.ped | pass | family democase, 3 individuals, proband PROBAND |
| variant classes | case | pass | given: ['mitochondrial', 'mobile_element', 'repeat_expansion', 'snv_indel', 'sv_cnv']; not given: none |
| contig names | FATHER_repeat_expansion.vcf | pass | 25 contigs, primary ones in chr style |
| contig names | FATHER_sorted_md.cram | pass | 25 contigs, primary ones in chr style |
| contig names | MOTHER_repeat_expansion.vcf | pass | 25 contigs, primary ones in chr style |
| contig names | MOTHER_sorted_md.bam | pass | 25 contigs, primary ones in chr style |
| contig names | PROBAND_repeat_expansion.vcf | pass | 25 contigs, primary ones in chr style |
| contig names | PROBAND_sorted_md.bam | pass | 25 contigs, primary ones in chr style |
| contig names | democase_me_pli_clinical.vcf.gz | pass | 25 contigs, primary ones in chr style |
| contig names | democase_me_pli_research.vcf.gz | pass | 25 contigs, primary ones in chr style |
| contig names | democase_mt_ranked_clinical.vcf.gz | pass | 25 contigs, primary ones in chr style |
| contig names | democase_mt_ranked_research.vcf.gz | pass | 25 contigs, primary ones in chr style |
| contig names | democase_repeat_expansion_stranger.vcf.gz | pass | 25 contigs, primary ones in chr style |
| contig names | democase_snv_ranked_clinical.vcf.gz | pass | 25 contigs, primary ones in chr style |
| contig names | democase_snv_ranked_research.vcf.gz | pass | 25 contigs, primary ones in chr style |
| contig names | democase_sv_ranked_clinical.vcf.gz | pass | 25 contigs, primary ones in chr style |
| contig names | democase_sv_ranked_research.vcf.gz | pass | 25 contigs, primary ones in chr style |
| contig consistency | all files | pass | 25 contig names agree on their lengths across 15 files |
| genome build | all files | pass | the 25 primary contigs present have the GRCh38 lengths |
| samples | FATHER_repeat_expansion.vcf | pass | one file per sample: ['FATHER'] |
| samples | MOTHER_repeat_expansion.vcf | pass | one file per sample: ['MOTHER'] |
| samples | PROBAND_repeat_expansion.vcf | pass | one file per sample: ['PROBAND'] |
| samples | democase_me_pli_clinical.vcf.gz | pass | columns equal the pedigree's 3 individuals |
| samples | democase_me_pli_research.vcf.gz | pass | columns equal the pedigree's 3 individuals |
| samples | democase_mt_ranked_clinical.vcf.gz | pass | columns equal the pedigree's 3 individuals |
| samples | democase_mt_ranked_research.vcf.gz | pass | columns equal the pedigree's 3 individuals |
| samples | democase_repeat_expansion_stranger.vcf.gz | pass | columns equal the pedigree's 3 individuals |
| samples | democase_snv_ranked_clinical.vcf.gz | pass | columns equal the pedigree's 3 individuals |
| samples | democase_snv_ranked_research.vcf.gz | pass | columns equal the pedigree's 3 individuals |
| samples | democase_sv_ranked_clinical.vcf.gz | pass | columns equal the pedigree's 3 individuals |
| samples | democase_sv_ranked_research.vcf.gz | pass | columns equal the pedigree's 3 individuals |
| read groups | FATHER_sorted_md.cram | pass | @RG SM FATHER |
| read groups | MOTHER_sorted_md.bam | pass | @RG SM MOTHER |
| read groups | PROBAND_sorted_md.bam | pass | @RG SM PROBAND |
| required fields | FATHER_repeat_expansion.vcf | pass | declared: FORMAT GT, FORMAT REPCN |
| annotation fields | FATHER_repeat_expansion.vcf | pass | every field the nf-core/raredisease 4.0.0 files of this class declare |
| required fields | MOTHER_repeat_expansion.vcf | pass | declared: FORMAT GT, FORMAT REPCN |
| annotation fields | MOTHER_repeat_expansion.vcf | pass | every field the nf-core/raredisease 4.0.0 files of this class declare |
| required fields | PROBAND_repeat_expansion.vcf | pass | declared: FORMAT GT, FORMAT REPCN |
| annotation fields | PROBAND_repeat_expansion.vcf | pass | every field the nf-core/raredisease 4.0.0 files of this class declare |
| required fields | democase_me_pli_clinical.vcf.gz | pass | declared: FORMAT GT |
| annotation fields | democase_me_pli_clinical.vcf.gz | pass | every field the nf-core/raredisease 4.0.0 files of this class declare |
| required fields | democase_me_pli_research.vcf.gz | pass | declared: FORMAT GT |
| annotation fields | democase_me_pli_research.vcf.gz | pass | every field the nf-core/raredisease 4.0.0 files of this class declare |
| required fields | democase_mt_ranked_clinical.vcf.gz | pass | declared: FORMAT GT |
| annotation fields | democase_mt_ranked_clinical.vcf.gz | pass | every field the nf-core/raredisease 4.0.0 files of this class declare |
| required fields | democase_mt_ranked_research.vcf.gz | pass | declared: FORMAT GT |
| annotation fields | democase_mt_ranked_research.vcf.gz | pass | every field the nf-core/raredisease 4.0.0 files of this class declare |
| required fields | democase_repeat_expansion_stranger.vcf.gz | pass | declared: INFO REPID, FORMAT GT |
| annotation fields | democase_repeat_expansion_stranger.vcf.gz | pass | every field the nf-core/raredisease 4.0.0 files of this class declare |
| required fields | democase_snv_ranked_clinical.vcf.gz | pass | declared: FORMAT GT |
| annotation fields | democase_snv_ranked_clinical.vcf.gz | pass | every field the nf-core/raredisease 4.0.0 files of this class declare |
| required fields | democase_snv_ranked_research.vcf.gz | pass | declared: FORMAT GT |
| annotation fields | democase_snv_ranked_research.vcf.gz | pass | every field the nf-core/raredisease 4.0.0 files of this class declare |
| required fields | democase_sv_ranked_clinical.vcf.gz | pass | declared: FORMAT GT |
| annotation fields | democase_sv_ranked_clinical.vcf.gz | pass | every field the nf-core/raredisease 4.0.0 files of this class declare |
| required fields | democase_sv_ranked_research.vcf.gz | pass | declared: FORMAT GT |
| annotation fields | democase_sv_ranked_research.vcf.gz | pass | every field the nf-core/raredisease 4.0.0 files of this class declare |
| normalisation | democase_me_pli_clinical.vcf.gz | pass | no record: 'normalised' true holds vacuously |
| normalisation | democase_me_pli_research.vcf.gz | pass | 1 record: one ALT each, none to realign or trim (checked over every record from the alleles, as bcftools norm -f would judge them; that REF matches the reference is not checked) |
| normalisation | democase_mt_ranked_clinical.vcf.gz | pass | 1 record: one ALT each, none to realign or trim (checked over every record from the alleles, as bcftools norm -f would judge them; that REF matches the reference is not checked) |
| normalisation | democase_mt_ranked_research.vcf.gz | pass | 1 record: one ALT each, none to realign or trim (checked over every record from the alleles, as bcftools norm -f would judge them; that REF matches the reference is not checked) |
| normalisation | democase_repeat_expansion_stranger.vcf.gz | pass | 4 records: one ALT each, none to realign or trim (checked over every record from the alleles, as bcftools norm -f would judge them; that REF matches the reference is not checked) |
| normalisation | democase_snv_ranked_clinical.vcf.gz | pass | no record: 'normalised' true holds vacuously |
| normalisation | democase_snv_ranked_research.vcf.gz | pass | 374 records: one ALT each, none to realign or trim (checked over every record from the alleles, as bcftools norm -f would judge them; that REF matches the reference is not checked) |
| normalisation | democase_sv_ranked_clinical.vcf.gz | pass | no record: 'normalised' true holds vacuously |
| normalisation | democase_sv_ranked_research.vcf.gz | pass | 2 records: one ALT each, none to realign or trim (checked over every record from the alleles, as bcftools norm -f would judge them; that REF matches the reference is not checked) |
| reference | case | pass | synthetic_reference.fasta, from pipeline params (fasta) |
| tool versions | qc.json | pass | every tool output read has a stated version |

## Annotation fields per VCF

Declared in each header; the count is of records that carry the field.

Normalised: one ALT per record and no record that bcftools norm would realign or trim, judged from the alleles (REF is not compared with the reference).

| File | Class | Records | Multi-ALT | To realign or trim | INFO fields declared | Records carrying expected INFO fields |
|---|---|---|---|---|---|---|
| democase_mt_ranked_clinical.vcf.gz | mitochondrial/clinical | 1 | 0 | 0 | FOUND_IN, CSQ, most_severe_pli, GeneticModels, RankScore, RankScoreMinMax, RankResult | CSQ 1, RankScore 1, RankScoreMinMax 1, RankResult 0, GeneticModels 0, FOUND_IN 1, most_severe_pli 0 |
| democase_mt_ranked_research.vcf.gz | mitochondrial/research | 1 | 0 | 0 | FOUND_IN, CSQ, most_severe_pli, GeneticModels, RankScore, RankScoreMinMax, RankResult | CSQ 1, RankScore 1, RankScoreMinMax 1, RankResult 0, GeneticModels 0, FOUND_IN 1, most_severe_pli 0 |
| democase_me_pli_clinical.vcf.gz | mobile_element/clinical | 0 | 0 | 0 | MEINFO, SVTYPE, CSQ, most_severe_pli | SVTYPE 0, MEINFO 0, CSQ 0, most_severe_pli 0 |
| democase_me_pli_research.vcf.gz | mobile_element/research | 1 | 0 | 0 | MEINFO, SVTYPE, CSQ, most_severe_pli | SVTYPE 1, MEINFO 1, CSQ 1, most_severe_pli 0 |
| democase_repeat_expansion_stranger.vcf.gz | repeat_expansion/None | 4 | 0 | 0 | END, REF, REPID, RL, RU, SVTYPE, VARID, STR_STATUS, STR_NORMAL_MAX, STR_PATHOLOGIC_MIN, SourceDisplay, Source, SourceId, InheritanceMode, HGNCId, RankScore, Disease | END 4, REPID 4, RU 4, STR_STATUS 3, STR_NORMAL_MAX 3, STR_PATHOLOGIC_MIN 3, HGNCId 3, InheritanceMode 3, Disease 3, Source 3, SourceId 3, SourceDisplay 3 |
| democase_snv_ranked_clinical.vcf.gz | snv_indel/clinical | 0 | 0 | 0 | FOUND_IN, GNOMADAF, GNOMADAF_grpmax, CSQ, most_severe_pli, GeneticModels, RankScore, RankScoreMinMax, RankResult | CSQ 0, RankScore 0, RankScoreMinMax 0, RankResult 0, GeneticModels 0, FOUND_IN 0, GNOMADAF 0, GNOMADAF_grpmax 0, most_severe_pli 0 |
| democase_snv_ranked_research.vcf.gz | snv_indel/research | 374 | 0 | 0 | FOUND_IN, GNOMADAF, GNOMADAF_grpmax, CSQ, most_severe_pli, GeneticModels, RankScore, RankScoreMinMax, RankResult | CSQ 10, RankScore 10, RankScoreMinMax 10, RankResult 10, GeneticModels 10, FOUND_IN 374, GNOMADAF 374, GNOMADAF_grpmax 374, most_severe_pli 10 |
| democase_sv_ranked_clinical.vcf.gz | sv_cnv/clinical | 0 | 0 | 0 | END, SVTYPE, SVLEN, HF, svdb_origin, CSQ, most_severe_pli, GeneticModels, RankScore, RankScoreMinMax, RankResult | END 0, SVTYPE 0, SVLEN 0, CSQ 0, RankScore 0, RankScoreMinMax 0, RankResult 0, GeneticModels 0, most_severe_pli 0, svdb_origin 0 |
| democase_sv_ranked_research.vcf.gz | sv_cnv/research | 2 | 0 | 0 | END, SVTYPE, SVLEN, HF, svdb_origin, CSQ, most_severe_pli, GeneticModels, RankScore, RankScoreMinMax, RankResult | END 2, SVTYPE 2, SVLEN 2, CSQ 1, RankScore 2, RankScoreMinMax 2, RankResult 0, GeneticModels 0, most_severe_pli 0, svdb_origin 2 |

## BAM/CRAM headers

| File | Format | Read-group samples | Contigs | Read by |
|---|---|---|---|---|
| FATHER_sorted_md.cram | CRAM | FATHER | 25 | python |
| MOTHER_sorted_md.bam | BAM | MOTHER | 25 | python |
| PROBAND_sorted_md.bam | BAM | PROBAND | 25 | python |

## QC checks (qc.json)

Rows whose tool is 'wgs-input-checker VCF estimate' are estimates made from the small-variant VCF's genotypes, not outputs of a QC tool; their detail says how. Contamination is never estimated.

| Check | Samples | Status | Metric | Value | Expected | Tool |
|---|---|---|---|---|---|---|
| contamination | FATHER | pass | contamination | 0.0012 | None | GATK CalculateContamination |
| contamination | MOTHER | pass | contamination | 0.0031 | None | GATK CalculateContamination |
| contamination | PROBAND | pass | contamination | 0.0 | None | GATK CalculateContamination |
| coverage | FATHER | pass | mean | 38.9 | None | mosdepth |
| coverage | MOTHER | pass | mean | 41.0 | None | mosdepth |
| coverage | PROBAND | pass | mean | 43.25 | None | mosdepth |
| sex | FATHER | pass | het_ratio | 0.0 | male | wgs-input-checker VCF estimate |
| sex | MOTHER | pass | het_ratio | 1.288889 | female | wgs-input-checker VCF estimate |
| sex | PROBAND | pass | het_ratio | 0.0 | male | wgs-input-checker VCF estimate |
| relatedness | FATHER, MOTHER | pass | ibs0_fraction | 0.081633 | False | wgs-input-checker VCF estimate |
| relatedness | FATHER, PROBAND | pass | ibs0_fraction | 0.0 | True | wgs-input-checker VCF estimate |
| relatedness | MOTHER, PROBAND | pass | ibs0_fraction | 0.0 | True | wgs-input-checker VCF estimate |
| other | PROBAND, FATHER, MOTHER | pass | mendelian_error_rate | 0.008097 | None | wgs-input-checker VCF estimate |

## Must-review rows (must_review.tsv)

| Call type | Status | Rows |
|---|---|---|
| mitochondrial_deletion | measurement | 9 |
| mitochondrial_deletion | nothing_reported | 3 |
| repeat_expansion | call | 7 |
| repeat_expansion | not_assessed | 2 |
| smn1_copy_number | not_assessed | 3 |

Variant classes not given: none.

---

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
