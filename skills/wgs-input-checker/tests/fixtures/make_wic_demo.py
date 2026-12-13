#!/usr/bin/env python3
"""Write the synthetic demo case of wgs-input-checker and the peddy test fixtures.

Synthetic rows in the real layout of nf-core/raredisease 4.0.0. Folder and file names, header
lines, column names, INFO and FORMAT keys and the one-line mitochondrial screen were read from
two runs on this machine, kept outside the repository:

- /data/runs/smoke-raredisease/results (step 0.5, -profile test, 2026-12-06)
- /data/runs/raredisease-qc-test/results (-profile test with GATK CalculateContamination on,
  stopped after 328 tasks, 2026-12-06): contamination/gatk/<sample>_contamination.contamination.table

peddy's sex_check.csv was written by neither run; its columns are those of peddy 0.4.8
peddy.py ``sex_check`` (sample_id, ped_sex, hom_ref_count, het_count, hom_alt_count, het_ratio,
predicted_sex, error) and cli.py (``prefix + ".%s.csv" % check``).

The demo differs from the test-profile data in one deliberate way: its VCF and BAM/CRAM headers
carry the 25 primary GRCh38 contigs with their real lengths (wic_defaults.json), as a
whole-genome case would, so that the build check can pass and the chrX and chrY estimates have
sites. The BAM and CRAM files are written by samtools (``--no-PG``) from synthetic SAM text.

Every sample name, position, genotype and value is made up. Rerun to regenerate (needs samtools):

    uv run python skills/wgs-input-checker/tests/fixtures/make_wic_demo.py
"""

from __future__ import annotations

import gzip
import json
import random
import shutil
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
SKILL = HERE.parents[1]
DEMO = SKILL / "demo" / "democase"
PEDDY = HERE / "peddy"
CASE = "democase"
PROBAND, MOTHER, FATHER = "PROBAND", "MOTHER", "FATHER"
SAMPLES = [PROBAND, MOTHER, FATHER]
LENGTHS = json.loads((SKILL / "wic_defaults.json").read_text())["grch38_primary_contig_lengths"]["value"]
CONTIGS = list(LENGTHS.items())


def _write(path: Path, text: str, gz: bool = False) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if gz:
        # mtime=0 keeps the bytes the same between runs.
        with open(path, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as handle:
            handle.write(text.encode("utf-8"))
    else:
        path.write_text(text, encoding="utf-8")


def _contigs() -> str:
    return "".join(f"##contig=<ID={name},length={length}>\n" for name, length in CONTIGS)


def _chrom_line(samples: list[str]) -> str:
    return "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n"


RANK_INFO = (
    '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Gene">\n'
    '##INFO=<ID=most_severe_pli,Number=1,Type=Float,Description="Probability of a gene being loss-of-function intolerant score.">\n'
    '##INFO=<ID=GeneticModels,Number=.,Type=String,Description="\':\'-separated list of genetic models for this variant.">\n'
    '##INFO=<ID=RankScore,Number=.,Type=String,Description="The rank score for this variant in this family. family_id:rank_score.">\n'
    '##INFO=<ID=RankScoreMinMax,Number=.,Type=String,Description="The rank score MIN-MAX bounds. family_id:min:max.">\n'
    '##INFO=<ID=RankResult,Number=.,Type=String,Description="allele_frequency|protein_prediction|gene_intolerance_prediction|inheritance_models|consequence|conservation|variant_call_quality_filter|deleteriousness|clinical_significance|splicing">\n'
)

SNV_HEAD = (
    "##fileformat=VCFv4.2\n" '##FILTER=<ID=PASS,Description="All filters passed">\n'
    '##FILTER=<ID=MONOALLELIC,Description="Site represents one ALT allele in a region with multiple variants that could not be unified into non-overlapping multi-allelic sites">\n'
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Read depth for each allele">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n'
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Conditional genotype quality">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##INFO=<ID=FOUND_IN,Number=1,Type=String,Description="Program that called the variant">\n'
    '##INFO=<ID=GNOMADAF,Number=A,Type=Float,Description="Alternate allele frequency (from synthetic.vcf.gz)">\n'
    '##INFO=<ID=GNOMADAF_grpmax,Number=A,Type=Float,Description="Maximum allele frequency across genetic ancestry groups (from synthetic.vcf.gz)">\n'
)

_GT = {0: "0/0", 1: "0/1", 2: "1/1"}


def _transmit(genotype: int, rng: random.Random) -> int:
    """One allele a parent passes on (0 or 1) from its dosage."""
    return {0: 0, 2: 1}.get(genotype, rng.randint(0, 1))


def _snv_records(rng: random.Random) -> list[str]:
    """Autosomal sites that follow Mendel's rules except two de novo sites; chrX sites outside
    peddy's PARs, the father and the son hemizygous (written diploid, as DeepVariant writes
    them); a few chrY sites called in the two males only."""
    rows: list[tuple[str, int, str]] = []
    bases = "ACGT"
    autosomes = [c for c, _ in CONTIGS if c not in ("chrX", "chrY", "chrM")]
    for i in range(320):
        contig = autosomes[i % len(autosomes)]
        pos = 1_000_000 + 37_000 * (i // len(autosomes)) + rng.randint(0, 999)
        p = rng.choice((0.1, 0.3, 0.5, 0.7))
        mother = sum(rng.random() < p for _ in range(2))
        father = sum(rng.random() < p for _ in range(2))
        child = _transmit(mother, rng) + _transmit(father, rng)
        if i in (50, 200):  # two de novo variants
            mother, father, child = 0, 0, 1
        if mother == father == child == 0:
            continue
        rows.append((contig, pos, "|".join((_GT[child], _GT[mother], _GT[father]))))
    for i in range(160):
        pos = 3_000_000 + 900_000 * i + rng.randint(0, 999)
        p = rng.choice((0.2, 0.5, 0.8))
        mother = sum(rng.random() < p for _ in range(2))
        father = 2 if rng.random() < p else 0
        son = 2 * _transmit(mother, rng)
        if mother == father == son == 0:
            continue
        rows.append(("chrX", pos, "|".join((_GT[son], _GT[mother], _GT[father]))))
    for i in range(12):
        rows.append(("chrY", 3_000_000 + 1_000_000 * i, "|".join(("1/1", "./.", "1/1"))))
    order = {c: k for k, (c, _) in enumerate(CONTIGS)}
    out = []
    for contig, pos, gts in sorted(rows, key=lambda r: (order[r[0]], r[1])):
        ref, alt = rng.sample(bases, 2)
        cells = []
        for gt in gts.split("|"):
            if gt == "./.":
                cells.append("./.:.:.:.")
                continue
            alt_reads = {"0/0": 0, "0/1": 14, "1/1": 29}[gt]
            cells.append(f"{gt}:{30 - alt_reads},{alt_reads}:30:{rng.randint(30, 60)}")
        af = rng.choice(("0.0001", "0.02", "0.3"))
        info = f"FOUND_IN=deepvariant;GNOMADAF={af};GNOMADAF_grpmax={af}"
        if len(out) % 40 == 0:
            info += f";CSQ={alt}|missense_variant|MODERATE|FAKE{len(out)}|ENSG999999999{len(out):02d};most_severe_pli=0.01"
            info += f";GeneticModels={CASE}:AD_dn;RankScore={CASE}:12.0;RankScoreMinMax={CASE}:-29.0:29.0;RankResult=3|0|0|5|3|0|1|0|0|0"
        out.append(f"{contig}\t{pos}\t.\t{ref}\t{alt}\t40\t.\t{info}\tGT:AD:DP:GQ\t" + "\t".join(cells) + "\n")
    return out


def ranked_snv(selection: str, rng: random.Random) -> str:
    # The demo declares every field of the real research file in both selections. (The real
    # smoke run's clinical file, which holds no record, declares no RankScore: see SKILL.md Gotchas.)
    head = SNV_HEAD + RANK_INFO
    head += _contigs() + "##source=SelectVariants\n" + _chrom_line(SAMPLES)
    return head if selection == "clinical" else head + "".join(_snv_records(rng))


def ranked_sv(selection: str) -> str:
    head = "##fileformat=VCFv4.2\n" + '##FILTER=<ID=PASS,Description="All filters passed">\n'
    head += '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant described in this record">\n'
    head += '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">\n'
    head += '##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="Difference in length between REF and ALT alleles">\n'
    head += '##INFO=<ID=HF,Number=1,Type=Float,Description="Heteroplasmy fraction">\n'
    head += '##INFO=<ID=svdb_origin,Number=.,Type=String,Description="pipe separated list of the VCF for which the variant was found">\n'
    head += RANK_INFO
    head += '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    head += '##FORMAT=<ID=CN,Number=1,Type=Integer,Description="Copy number genotype for imprecise events">\n'
    head += _contigs() + _chrom_line(SAMPLES)
    if selection == "clinical":
        return head
    rows = [
        f"chr12\t2000000\t.\tN\t<DEL>\t30\tPASS\tEND=2006000;SVTYPE=DEL;SVLEN=-6000;svdb_origin=manta|tiddit;CSQ=deletion|feature_truncation|HIGH|FAKE3|ENSG99999999903;RankScore={CASE}:8.0;RankScoreMinMax={CASE}:-17.0:23.0\tGT:CN\t0/1:1\t0/0:2\t0/1:1\n",
        f"chrM\t5000\t.\tN\t<DEL>\t10\tPASS\tEND=9000;SVTYPE=DEL;SVLEN=-4000;svdb_origin=cnvnator;RankScore={CASE}:-3.0;RankScoreMinMax={CASE}:-17.0:23.0\tGT:CN\t0/1:1\t0/0:2\t0/0:2\n",
    ]
    return head + "".join(rows)


def ranked_mt(selection: str) -> str:
    head = "##fileformat=VCFv4.2\n" + '##FILTER=<ID=PASS,Description="All filters passed">\n'
    head += '##INFO=<ID=FOUND_IN,Number=1,Type=String,Description="Program that called the variant">\n'
    head += RANK_INFO
    head += '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    head += '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles in the order listed">\n'
    head += '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele fractions of alternate alleles in the tumor">\n'
    head += '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth (reads with MQ=255 or with bad mates are filtered)">\n'
    head += _contigs() + _chrom_line(SAMPLES)
    return head + f"chrM\t263\t.\tA\tG\t.\tPASS\tFOUND_IN=mutect2;CSQ=G|intergenic_variant|MODIFIER||;RankScore={CASE}:-5.0;RankScoreMinMax={CASE}:-29.0:29.0\tGT:AD:AF:DP\t0/1:1,110:0.991:111\t0/1:1,99:0.99:100\t0/1:1,99:0.99:100\n"


def me(selection: str) -> str:
    head = "##fileformat=VCFv4.2\n" + '##FILTER=<ID=PASS,Description="All filters passed">\n'
    head += '##INFO=<ID=MEINFO,Number=4,Type=String,Description="Mobile element info of the form NAME,START,END,POLARITY">\n'
    head += '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">\n'
    head += '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Gene">\n'
    head += '##INFO=<ID=most_severe_pli,Number=1,Type=Float,Description="Probability of a gene being loss-of-function intolerant score.">\n'
    head += '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">\n'
    head += '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    head += _contigs() + _chrom_line(SAMPLES)
    if selection == "clinical":
        return head
    return head + "chr1\t10534000\t.\tT\t<INS:ME>\t14\t.\tMEINFO=ALU,10534000,10534001,NA;SVTYPE=INS;CSQ=mobile_element_insertion|intergenic_variant|MODIFIER||\tGT\t1/1\t./.\t0/1\n"


EH_HEADER = (
    "##fileformat=VCFv4.1\n"
    '##FILTER=<ID=PASS,Description="All filters passed">\n'
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">\n'
    '##INFO=<ID=REF,Number=1,Type=Integer,Description="Reference copy number">\n'
    '##INFO=<ID=REPID,Number=1,Type=String,Description="Repeat identifier as specified in the variant catalog">\n'
    '##INFO=<ID=RL,Number=1,Type=Integer,Description="Reference length in bp">\n'
    '##INFO=<ID=RU,Number=1,Type=String,Description="Repeat unit in the reference orientation">\n'
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">\n'
    '##INFO=<ID=VARID,Number=1,Type=String,Description="Variant identifier as specified in the variant catalog">\n'
    '##FILTER=<ID=LowDepth,Description="The overall locus depth is below 10x or number of reads spanning one or both breakends is below 5">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=LC,Number=1,Type=Float,Description="Locus coverage">\n'
    '##FORMAT=<ID=REPCI,Number=1,Type=String,Description="Confidence interval for REPCN">\n'
    '##FORMAT=<ID=REPCN,Number=1,Type=String,Description="Number of repeat units spanned by the allele">\n'
    '##FORMAT=<ID=SO,Number=1,Type=String,Description="Type of reads that support the allele; can be SPANNING, FLANKING, or INREPEAT meaning that the reads span, flank, or are fully contained in the repeat">\n'
)

# Per sample: (locus, contig, pos, end, ref_units, ru, alt, filter, GT, REPCN, REPCI, LC)
EH_ROWS = {
    PROBAND: [
        ("FAKEREP1", "chr12", 38721000, 38721035, 11, "GGC", "<STR12>,<STR95>", "PASS", "1/2", "12/95", "12-12/80-110", "28.4"),
        ("FAKEREP2", "chr16", 5908000, 5908015, 5, "GCC", "<STR6>", "PASS", "0/1", "5/6", "5-5/6-6", "27.6"),
        ("FAKEREPX", "chrX", 4734000, 4734024, 4, "GGCCTG", "<STR7>", "PASS", "1", "7", "7-7", "15.1"),
    ],
    MOTHER: [
        ("FAKEREP1", "chr12", 38721000, 38721035, 11, "GGC", "<STR12>", "PASS", "1/1", "12/12", "12-12/12-12", "27.2"),
        ("FAKEREP2", "chr16", 5908000, 5908015, 5, "GCC", "<STR6>", "LowDepth", "0/1", "5/6", "5-5/6-6", "4.0"),
        ("FAKEREPX", "chrX", 4734000, 4734024, 4, "GGCCTG", ".", "PASS", "0/0", "4/4", "4-4/4-4", "29.0"),
    ],
    FATHER: [
        ("FAKEREP1", "chr12", 38721000, 38721035, 11, "GGC", "<STR12>", "PASS", "1/1", "12/12", "12-12/12-12", "32.9"),
        ("FAKEREP2", "chr16", 5908000, 5908015, 5, "GCC", ".", "PASS", "0/0", "5/5", "5-5/5-5", "33.2"),
        ("FAKEREPX", "chrX", 4734000, 4734024, 4, "GGCCTG", ".", "PASS", "./.", ".", ".", "0.0"),
    ],
}


def eh_vcf(sample: str) -> str:
    text = EH_HEADER + _contigs() + _chrom_line([sample])
    for locus, contig, pos, end, ref, ru, alt, flt, gt, repcn, repci, lc in EH_ROWS[sample]:
        info = f"END={end};REF={ref};RL={end - pos};RU={ru};VARID={locus};REPID={locus}"
        text += f"{contig}\t{pos}\t.\tG\t{alt}\t.\t{flt}\t{info}\tGT:SO:REPCN:REPCI:LC\t{gt}:SPANNING/SPANNING:{repcn}:{repci}:{lc}\n"
    return text


STRANGER_INFO = (
    '##INFO=<ID=STR_STATUS,Number=A,Type=String,Description="Repeat expansion status. Alternatives in [normal, pre_mutation, full_mutation]">\n'
    '##INFO=<ID=STR_NORMAL_MAX,Number=1,Type=Integer,Description="Max number of repeats allowed to call as normal">\n'
    '##INFO=<ID=STR_PATHOLOGIC_MIN,Number=1,Type=Integer,Description="Min number of repeats required to call as pathologic">\n'
    '##INFO=<ID=SourceDisplay,Number=1,Type=String,Description="Source for variant definition, display">\n'
    '##INFO=<ID=Source,Number=1,Type=String,Description="Source collection for variant definition">\n'
    '##INFO=<ID=SourceId,Number=1,Type=String,Description="Source id for variant definition">\n'
    '##INFO=<ID=InheritanceMode,Number=1,Type=String,Description="Main mode of inheritance for disorder">\n'
    '##INFO=<ID=HGNCId,Number=1,Type=Integer,Description="HGNC gene id for associated disease gene">\n'
    '##INFO=<ID=RankScore,Number=1,Type=String,Description="RankScore for variant in this family as family(str):score(int)">\n'
    '##INFO=<ID=Disease,Number=1,Type=String,Description="Associated disorder">\n'
)


def stranger_vcf() -> str:
    head = EH_HEADER.replace("##FILTER=<ID=PASS", "##source=MergeVCF\n##FILTER=<ID=PASS", 1)
    text = head + _contigs() + STRANGER_INFO + _chrom_line(SAMPLES)
    rep1 = "STR_NORMAL_MAX=30;STR_PATHOLOGIC_MIN=60;SourceDisplay=Synthetic et al (2026);Source=PubMed;SourceId=99999901;HGNCId=99999901;InheritanceMode=AD;Disease=SYNTHETIC-DISEASE-1;RankScore=1:10"
    rep2 = "STR_NORMAL_MAX=60;STR_PATHOLOGIC_MIN=70;SourceDisplay=Synthetic et al (2026);Source=PubMed;SourceId=99999902;HGNCId=99999902;InheritanceMode=AR;Disease=SYNTHETIC-DISEASE-2;RankScore=1:10"
    rows = [
        f"chr12\t38721000\t.\tG\t<STR12>\t.\tPASS\tEND=38721035;REF=11;REPID=FAKEREP1;RU=GGC;VARID=FAKEREP1;STR_STATUS=normal;{rep1}\tGT:REPCN\t1/0:12/95\t1/1:12/12\t1/1:12/12\n",
        f"chr12\t38721000\t.\tG\t<STR95>\t.\tPASS\tEND=38721035;REF=11;REPID=FAKEREP1;RU=GGC;VARID=FAKEREP1;STR_STATUS=full_mutation;{rep1}\tGT:REPCN\t0/1:12/95\t./.:.\t./.:.\n",
        f"chr16\t5908000\t.\tG\t<STR6>\t.\tPASS\tEND=5908015;REF=5;REPID=FAKEREP2;RU=GCC;VARID=FAKEREP2;STR_STATUS=normal;{rep2}\tGT:REPCN\t0/1:5/6\t0/1:5/6\t./.:.\n",
        # FAKEREPX has no Stranger annotation, as NOP56_CGCCTG had none in the real run.
        "chrX\t4734000\t.\tG\t<STR7>\t.\tPASS\tEND=4734024;REF=4;REPID=FAKEREPX;RU=GGCCTG;VARID=FAKEREPX\tGT:REPCN\t1:7\t./.:.\t./.:.\n",
    ]
    return text + "".join(rows)


def mosdepth(mean_total: float) -> str:
    rows = ["chrom\tlength\tbases\tmean\tmin\tmax\n"]
    for name, length in CONTIGS:
        rows.append(f"{name}\t{length}\t{length * 30}\t30.00\t0\t60\n")
    total = sum(LENGTHS.values())
    rows.append(f"total\t{total}\t{int(total * mean_total)}\t{mean_total:.2f}\t0\t277\n")
    return "".join(rows)


def gatk_contamination(sample: str, value: str) -> str:
    return f"sample\tcontamination\terror\n{sample}\t{value}\t4.76837158203125E-7\n"


def sam_text(sample: str) -> str:
    head = "@HD\tVN:1.6\tSO:coordinate\n" + "".join(f"@SQ\tSN:{name}\tLN:{length}\n" for name, length in CONTIGS)
    head += f"@RG\tID:{sample}_L001\tPL:ILLUMINA\tSM:{sample}\n@RG\tID:{sample}_L002\tPL:ILLUMINA\tSM:{sample}\n"
    seq, qual = "ACGT" * 25, "F" * 100
    reads = [f"read{i}\t0\tchr1\t{100000 + 50 * i}\t60\t100M\t*\t0\t0\t{seq}\t{qual}\tRG:Z:{sample}_L00{1 + i % 2}\n" for i in range(4)]
    return head + "".join(reads)


def write_alignment(sample: str, cram: bool) -> None:
    folder = DEMO / "alignment"
    folder.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        sam = Path(tmp) / f"{sample}.sam"
        sam.write_text(sam_text(sample), encoding="utf-8")
        if cram:
            target = folder / f"{sample}_sorted_md.cram"
            subprocess.run(["samtools", "view", "--no-PG", "-C", "--output-fmt-option", "no_ref=1", "-o", str(target), str(sam)], check=True)
        else:
            target = folder / f"{sample}_sorted_md.bam"
            subprocess.run(["samtools", "view", "--no-PG", "-b", "-o", str(target), str(sam)], check=True)
        subprocess.run(["samtools", "index", str(target)], check=True)


def peddy_fixtures() -> None:
    """peddy outputs for the qc tests, in the layout of the step 0.5 run (ped_check, het_check)
    and of peddy 0.4.8's source (sex_check). The FATHER is a depth outlier."""
    _write(PEDDY / f"{CASE}.ped_check.csv",
           "sample_a,sample_b,rel,hets_a,hets_b,shared_hets,ibs0,ibs2,n,pedigree_parents,pedigree_relatedness,predicted_parents,parent_error,sample_duplication_error,rel_difference\n"
           f"{PROBAND},{MOTHER},0.5123,272,266,209,0,363,482,True,0.5,True,False,False,-0.0123\n"
           f"{PROBAND},{FATHER},0.4870,272,208,150,1,294,482,True,0.5,True,False,False,0.013\n"
           f"{MOTHER},{FATHER},0.0102,266,208,125,38,223,482,False,0,False,False,False,-0.0102\n")
    _write(PEDDY / f"{CASE}.het_check.csv",
           "sample_id,depth_outlier,het_count,het_ratio,idr_baf,mean_depth,median_depth,p10,p90,sampled_sites,call_rate\n"
           f"{PROBAND},False,277,0.5957,0.281,44.95,38,0.3534,0.6344,463,1\n"
           f"{MOTHER},False,267,0.5742,0.3094,42.73,37,0.3038,0.6132,464,1\n"
           f"{FATHER},True,215,0.4624,0.2857,47.77,41,0.3571,0.6429,465,1\n")
    _write(PEDDY / f"{CASE}.sex_check.csv",
           "sample_id,ped_sex,hom_ref_count,het_count,hom_alt_count,het_ratio,predicted_sex,error\n"
           f"{PROBAND},male,120,3,90,0.0333,male,False\n"
           f"{MOTHER},female,110,80,70,1.143,female,False\n"
           f"{FATHER},male,118,2,95,0.02105,male,False\n")


def main() -> None:
    rng = random.Random(20261206)
    if DEMO.exists():
        shutil.rmtree(DEMO)
    ped = f"#family_id\tsample_id\tfather\tmother\tsex\tphenotype\n{CASE}\t{PROBAND}\t{FATHER}\t{MOTHER}\t1\t2\n{CASE}\t{MOTHER}\t0\t0\t2\t1\n{CASE}\t{FATHER}\t0\t0\t1\t1\n"
    _write(DEMO / "pedigree" / f"{CASE}.ped", ped)
    for sample, mean, contamination in ((PROBAND, 43.25, "0.0"), (MOTHER, 41.0, "0.0031"), (FATHER, 38.9, "0.0012")):
        _write(DEMO / "qc_bam" / f"{sample}_mosdepth.mosdepth.summary.txt", mosdepth(mean))
        _write(DEMO / "contamination" / "gatk" / f"{sample}_contamination.contamination.table", gatk_contamination(sample, contamination))
        _write(DEMO / "repeat_expansions" / f"{sample}_repeat_expansion.vcf", eh_vcf(sample))
        write_alignment(sample, cram=sample == FATHER)
    _write(DEMO / "call_sv" / f"{PROBAND}_mitochondria_deletions.txt", "intermediate discordant  12 normal  7988 ratio ppk 1.5\n")
    _write(DEMO / "call_sv" / f"{MOTHER}_mitochondria_deletions.txt", "intermediate discordant  0 normal  8108 ratio ppk 0\n")
    _write(DEMO / "call_sv" / f"{FATHER}_mitochondria_deletions.txt", "intermediate discordant  0 normal  8154 ratio ppk 0\n")
    _write(DEMO / "repeat_expansions" / f"{CASE}_repeat_expansion_stranger.vcf.gz", stranger_vcf(), gz=True)
    for selection in ("clinical", "research"):
        _write(DEMO / "rank_and_filter" / f"{CASE}_snv_ranked_{selection}.vcf.gz", ranked_snv(selection, rng), gz=True)
        _write(DEMO / "rank_and_filter" / f"{CASE}_sv_ranked_{selection}.vcf.gz", ranked_sv(selection), gz=True)
        _write(DEMO / "rank_and_filter" / f"{CASE}_mt_ranked_{selection}.vcf.gz", ranked_mt(selection), gz=True)
        _write(DEMO / "annotate_mobile_elements" / f"{CASE}_me_pli_{selection}.vcf.gz", me(selection), gz=True)
    _write(DEMO / "pipeline_info" / "nf_core_raredisease_software_mqc_versions.yml",
           "EXPANSIONHUNTER:\n  bgzip: 1.22.1\n  expansionhunter: 5.0.0\nGATK4_CALCULATECONTAMINATION:\n  gatk4: 4.6.2.0\nMITOSALT:\n  mitosalt: 1.1.1\n"
           "MOSDEPTH:\n  mosdepth: 0.3.11\nMT_DELETION:\n  mitodel: 1.0\n  samtools: 1.23\nSTRANGER:\n  stranger: 0.10.0\n  tabix: 1.23\n"
           "Workflow:\n    nf-core/raredisease: v4.0.0-g4846681\n    Nextflow: 26.10.7\n")
    _write(DEMO / "pipeline_info" / "params_2026-12-06_00-00-00.json",
           '{\n    "outdir": "results",\n    "genome": "GRCh38",\n    "mito_name": "chrM",\n    "analysis_type": "wgs",\n'
           '    "skip_tools": "germlinecnvcaller,ngsbits,smncopynumbercaller",\n    "skip_subworkflows": null,\n'
           '    "variant_catalog": "synthetic_variant_catalog.json",\n    "fasta": "synthetic_reference.fasta"\n}\n')
    peddy_fixtures()


if __name__ == "__main__":
    main()
