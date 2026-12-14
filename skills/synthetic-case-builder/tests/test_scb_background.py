"""Tests of scb_background: a trio template made from a single-sample VCF.

The proband's calls are the source sample's own; the parents' genotypes at those sites
are simulated by Mendelian transmission. The single-sample VCFs here are synthetic rows
in the layout of the GIAB HG002 GRCh38 v5.0q small-variant benchmark VCF (phased GT and
AD, FILTER '.' or the HET/GAP/DIP filters, haploid non-PAR chrX and chrY calls), read from
that file's header and records on 2026-12-06.
"""

from __future__ import annotations

import gzip
import importlib.util
import json
import random
import sys
from pathlib import Path

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parents[1]


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


bg = _load("scb_background")
inh = _load("scb_inheritance")
cio = _load("scb_contract_io")
scb = _load("synthetic_case_builder")

PAR = [[10000, 44821], [94821, 133871], [222346, 226276], [226351, 1949345], [2132994, 2137388], [2137488, 2781479], [155701383, 156030895]]
HEADER = [
    "##fileformat=VCFv4.2",
    '##FILTER=<ID=PASS,Description="All filters passed">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles in the order listed">',
    '##FILTER=<ID=HET1,Description="Heterozygous in the first haplotype">',
    '##FILTER=<ID=GAP1,Description="Uncalled in the first haplotype">',
    '##FILTER=<ID=DIPX,Description="Diploid chrX in non-PAR">',
    '##INFO=<ID=TRF,Number=0,Type=Flag,Description="Entry hits a tandem repeat region">',
    "##contig=<ID=chr1,length=248956422>",
    "##contig=<ID=chr2,length=242193529>",
    "##contig=<ID=chrX,length=156040895>",
    "##contig=<ID=chrY,length=57227415>",
    "##contig=<ID=chrM,length=16569>",
]
# (record, why it is dropped or None)
ROWS = [
    ("chr1\t1000\t.\tA\tG\t30\t.\t.\tGT:AD\t0|1:1,1", None),
    ("chr1\t1500\t.\tC\tT\t30\t.\tTRF\tGT:AD\t1|1:0,2", None),
    ("chr1\t2000\t.\tAT\tA,ATT\t30\t.\t.\tGT:AD\t1|2:0,1,1", None),
    ("chr1\t2500\t.\tG\tC\t30\tHET1\t.\tGT:AD\t1|0:1,1", "filter"),
    ("chr1\t3000\t.\tT\tC\t30\t.\t.\tGT:AD\t.|1:0,1", "no_call"),
    ("chr1\t3500\t.\tG\tA\t30\t.\t.\tGT:AD\t0|0:2,0", "no_alt"),
    ("chr1\t4000\t.\tG\tA\t30\t.\t.\tGT:AD\t1:0,1", "ploidy"),
    ("chr2\t100\t.\tC\t*\t30\t.\t.\tGT:AD\t0|1:1,1", "allele"),
    ("chr2\t200\t.\tCAG\tC\t30\t.\t.\tGT:AD\t1|0:1,1", None),
    ("chrX\t20000\t.\tA\tT\t30\t.\t.\tGT:AD\t0|1:1,1", None),  # in the first PAR interval: diploid
    ("chrX\t3000000\t.\tG\tT\t30\t.\t.\tGT:AD\t1:0,1", None),
    ("chrX\t3100000\t.\tG\tT\t30\t.\t.\tGT:AD\t0:1,0", "no_alt"),
    ("chrX\t3200000\t.\tC\tA\t30\tDIPX\t.\tGT:AD\t0|1:1,1", "filter"),
    ("chrX\t3300000\t.\tC\tA\t30\t.\t.\tGT:AD\t0|1:1,1", "ploidy"),
    ("chrY\t3000000\t.\tC\tA\t30\t.\t.\tGT:AD\t1:0,1", "contig"),
    ("chrM\t100\t.\tC\tA\t30\t.\t.\tGT:AD\t1:0,1", "contig"),
]


def write_single(path: Path, rows: list[str], sample: str = "SRC1", header: list[str] = HEADER) -> Path:
    text = "\n".join(header + ["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + sample] + rows) + "\n"
    if str(path).endswith(".gz"):
        # mtime=0: the gzip header would otherwise carry the clock, the source checksum the
        # background records would differ between two files written in different seconds,
        # and the byte-identity test below failed when its two builds straddled a second.
        path.write_bytes(gzip.compress(text.encode("utf-8"), mtime=0))
    else:
        path.write_text(text, encoding="utf-8")
    return path


def records(vcf: Path) -> list[list[str]]:
    with gzip.open(vcf, "rt", encoding="utf-8") as handle:
        return [line.rstrip("\n").split("\t") for line in handle if not line.startswith("#")]


def header_lines(vcf: Path) -> list[str]:
    with gzip.open(vcf, "rt", encoding="utf-8") as handle:
        return [line.rstrip("\n") for line in handle if line.startswith("#")]


def make(tmp_path: Path, rows=None, name="out", **kwargs) -> tuple[Path, dict]:
    (tmp_path / f"src_{name}").mkdir()
    src = write_single(tmp_path / f"src_{name}" / "single.vcf.gz", [r for r, _ in (rows or ROWS)])
    out = tmp_path / name
    summary = bg.make_background(src, out, seed=kwargs.pop("seed", 7), par=PAR, male_x_style=kwargs.pop("male_x_style", "diploid"), male_haploid_x_share=kwargs.pop("share", 0.6), **kwargs)
    return out, summary


# ------------------------------------------------------- parental genotypes

AUTOSOMAL_ALLELES = st.lists(st.integers(0, 3), min_size=2, max_size=2).filter(lambda a: any(a))


@settings(max_examples=300, deadline=None)
@given(alleles=AUTOSOMAL_ALLELES, site_seed=st.integers(0, 2**64 - 1))
def test_simulated_parents_each_transmit_one_proband_allele_and_carry_ref_beside_it(alleles, site_seed):
    """Property: on an autosome the father and the mother each carry one of the proband's
    alleles and REF; together they transmit exactly the proband's alleles, so the trio is
    Mendelian; the same site seed gives the same genotypes."""
    gts = bg.parental_genotypes(alleles, site_seed=site_seed, region="autosome", proband_sex="1", male_x_style="diploid")
    again = bg.parental_genotypes(alleles, site_seed=site_seed, region="autosome", proband_sex="1", male_x_style="diploid")
    assert gts == again
    proband, father, mother = (inh.parse_genotype(gts[r]) for r in ("proband", "father", "mother"))
    assert proband == sorted(alleles)
    assert 0 in father and 0 in mother
    transmitted = sorted([max(father), max(mother)]) if 0 not in alleles else None
    if transmitted is not None:
        assert transmitted == sorted(alleles)
    family = {"P": {"father": "F", "mother": "M", "sex": "1"}, "F": {"father": None, "mother": None, "sex": "1"}, "M": {"father": None, "mother": None, "sex": "2"}}
    assert inh.mendelian_problems({"P": gts["proband"], "F": gts["father"], "M": gts["mother"]}, family, on_x=False) == []
    assert all("|" not in g for g in gts.values())


@settings(max_examples=200, deadline=None)
@given(allele=st.integers(1, 3), site_seed=st.integers(0, 2**64 - 1), style=st.sampled_from(["diploid", "haploid"]))
def test_a_male_probands_x_allele_comes_from_the_mother_and_the_father_carries_ref(allele, site_seed, style):
    gts = bg.parental_genotypes([allele], site_seed=site_seed, region="x_nonpar", proband_sex="1", male_x_style=style)
    assert gts["proband"] == (f"{allele}/{allele}" if style == "diploid" else str(allele))
    assert gts["father"] == ("0/0" if style == "diploid" else "0")
    assert gts["mother"] == f"0/{allele}"
    family = {"P": {"father": "F", "mother": "M", "sex": "1"}, "F": {"father": None, "mother": None, "sex": "1"}, "M": {"father": None, "mother": None, "sex": "2"}}
    assert inh.mendelian_problems({"P": gts["proband"], "F": gts["father"], "M": gts["mother"]}, family, on_x=True) == []


@settings(max_examples=200, deadline=None)
@given(alleles=AUTOSOMAL_ALLELES, site_seed=st.integers(0, 2**64 - 1))
def test_a_female_probands_x_alleles_come_one_from_each_parent(alleles, site_seed):
    gts = bg.parental_genotypes(alleles, site_seed=site_seed, region="x_nonpar", proband_sex="2", male_x_style="diploid")
    father = inh.parse_genotype(gts["father"])
    assert len(set(father)) == 1 and father[0] in alleles  # a male carries one X allele
    assert 0 in inh.parse_genotype(gts["mother"])


def test_site_seeds_depend_on_the_seed_and_the_site_only():
    assert bg.site_seed(7, "chr1", 1000, "A", "G") == bg.site_seed(7, "chr1", 1000, "A", "G")
    assert bg.site_seed(7, "chr1", 1000, "A", "G") != bg.site_seed(8, "chr1", 1000, "A", "G")
    assert bg.site_seed(7, "chr1", 1000, "A", "G") != bg.site_seed(7, "chr1", 1001, "A", "G")
    seeds = {bg.site_seed(7, "chr1", p, "A", "G") for p in range(1, 2000)}
    # the father transmits the first sorted allele about half the time
    firsts = sum(random.Random(s).random() < 0.5 for s in seeds)
    assert 850 < firsts < 1150


# --------------------------------------------------------- whole background


def test_the_background_keeps_the_probands_called_variants_and_says_why_it_drops_the_rest(tmp_path):
    out, summary = make(tmp_path)
    vcf = out / bg.BACKGROUND_VCF
    rows = records(vcf)
    kept = [r for r, why in ROWS if why is None]
    assert [(r[0], r[1]) for r in rows] == [(k.split("\t")[0], k.split("\t")[1]) for k in kept]
    dropped = {}
    for _, why in ROWS:
        if why:
            dropped[why] = dropped.get(why, 0) + 1
    assert summary["dropped"] == dropped
    assert summary["records_read"] == len(ROWS) and summary["records_kept"] == len(kept)
    assert summary["proband"] == "SRC1" and summary["proband_sex"] == "1"
    assert summary["sex_evidence"] == {"x_nonpar_haploid": 2, "x_nonpar_diploid": 1}  # passing calls only
    samples = header_lines(vcf)[-1].split("\t")[9:]
    assert samples == ["SRC1", "SRC1_sim_father", "SRC1_sim_mother"]
    by_pos = {r[1]: r for r in rows}
    assert by_pos["1000"][8] == "GT" and by_pos["1000"][9] == "0/1"
    assert by_pos["1500"][9:] == ["1/1", "0/1", "0/1"] and by_pos["1500"][7] == "TRF"
    assert by_pos["2000"][9] == "1/2" and sorted([by_pos["2000"][10], by_pos["2000"][11]]) == ["0/1", "0/2"]
    assert by_pos["3000000"][9:] == ["1/1", "0/0", "0/1"]  # haploid source call, diploid male style
    assert by_pos["20000"][9] == "0/1"  # PAR: diploid, transmitted like an autosome
    family = {"SRC1": {"father": "SRC1_sim_father", "mother": "SRC1_sim_mother", "sex": "1"}, "SRC1_sim_father": {"father": None, "mother": None, "sex": "1"}, "SRC1_sim_mother": {"father": None, "mother": None, "sex": "2"}}
    for r in rows:
        gts = dict(zip(samples, r[9:]))
        on_x = r[0] == "chrX" and not any(s < int(r[1]) <= e for s, e in PAR)
        assert inh.mendelian_problems(gts, family, on_x=on_x) == [], r


def test_the_background_header_keeps_the_source_lines_names_the_simulation_and_drops_unused_contigs(tmp_path):
    out, _ = make(tmp_path)
    header = header_lines(out / bg.BACKGROUND_VCF)
    assert header[0] == "##fileformat=VCFv4.2"
    assert '##INFO=<ID=TRF,Number=0,Type=Flag,Description="Entry hits a tandem repeat region">' in header
    assert [h for h in header if h.startswith("##FORMAT")] == ['##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">']
    assert [h.split(",")[0] for h in header if h.startswith("##contig")] == ["##contig=<ID=chr1", "##contig=<ID=chr2", "##contig=<ID=chrX"]
    note = [h for h in header if h.startswith("##scb_background=")]
    assert len(note) == 1 and "simulated" in note[0] and "SRC1" in note[0] and "Seed=7" in note[0]
    assert str(tmp_path) not in "\n".join(header)


def test_the_background_pedigree_is_a_trio_and_the_builder_reads_the_pair_as_its_template(tmp_path):
    out, _ = make(tmp_path)
    ped = out / bg.BACKGROUND_PED
    assert cio.validate_file(ped, cio.load_schema("pedigree")) == []
    template = scb.read_template(out / bg.BACKGROUND_VCF, ped)
    assert (template.proband, template.father, template.mother) == ("SRC1", "SRC1_sim_father", "SRC1_sim_mother")
    assert template.sexes["SRC1"] == "1"
    assert template.format_keys == ["GT"]
    assert template.background is not None and template.background["proband_sex"] == "1"


def test_the_background_is_byte_identical_when_made_twice_and_a_site_does_not_depend_on_other_sites(tmp_path):
    out_a, summary_a = make(tmp_path, name="a")
    out_b, _ = make(tmp_path, name="b")
    assert (out_a / bg.BACKGROUND_VCF).read_bytes() == (out_b / bg.BACKGROUND_VCF).read_bytes()
    assert (out_a / bg.BACKGROUND_PED).read_bytes() == (out_b / bg.BACKGROUND_PED).read_bytes()
    assert json.loads((out_a / "background.json").read_text())["output_sha256"] == summary_a["output_sha256"]
    # drop every second kept record: the remaining sites keep their genotypes
    fewer = [row for i, row in enumerate(ROWS) if row[1] is not None or i % 2 == 0]
    out_c, _ = make(tmp_path, rows=fewer, name="c")
    full = {(r[0], r[1]): r[9:] for r in records(out_a / bg.BACKGROUND_VCF)}
    for r in records(out_c / bg.BACKGROUND_VCF):
        assert full[(r[0], r[1])] == r[9:]


def test_a_background_sample_with_no_clear_sex_or_two_samples_is_refused(tmp_path):
    mixed = ["chrX\t3000000\t.\tG\tT\t30\t.\t.\tGT\t1", "chrX\t3300000\t.\tC\tA\t30\t.\t.\tGT\t0|1"]
    src = write_single(tmp_path / "mixed.vcf.gz", mixed)
    with pytest.raises(bg.BackgroundError, match="sex"):
        bg.make_background(src, tmp_path / "m", seed=1, par=PAR, male_x_style="diploid", male_haploid_x_share=0.95)
    two = HEADER + ["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB", "chr1\t1\t.\tA\tG\t30\t.\t.\tGT\t0/1\t0/1"]
    (tmp_path / "two.vcf").write_text("\n".join(two) + "\n", encoding="utf-8")
    with pytest.raises(bg.BackgroundError, match="one sample"):
        bg.make_background(tmp_path / "two.vcf", tmp_path / "t", seed=1, par=PAR, male_x_style="diploid", male_haploid_x_share=0.95)
    unsorted = write_single(tmp_path / "unsorted.vcf", ["chr1\t2000\t.\tA\tG\t30\t.\t.\tGT\t0|1", "chr1\t1000\t.\tA\tG\t30\t.\t.\tGT\t0|1", "chrX\t3000000\t.\tG\tT\t30\t.\t.\tGT\t1"])
    with pytest.raises(bg.BackgroundError, match="sorted"):
        bg.make_background(unsorted, tmp_path / "u", seed=1, par=PAR, male_x_style="diploid", male_haploid_x_share=0.95)


def test_a_female_background_sample_is_recognised_by_heterozygous_non_par_x_calls(tmp_path):
    rows = ["chr1\t1000\t.\tA\tG\t30\t.\t.\tGT\t0|1", "chrX\t3000000\t.\tG\tT\t30\t.\t.\tGT\t0|1", "chrX\t3300000\t.\tC\tA\t30\t.\t.\tGT\t1|1"]
    src = write_single(tmp_path / "f.vcf.gz", rows)
    summary = bg.make_background(src, tmp_path / "f", seed=1, par=PAR, male_x_style="diploid", male_haploid_x_share=0.95)
    assert summary["proband_sex"] == "2"
    x = [r for r in records(tmp_path / "f" / bg.BACKGROUND_VCF) if r[0] == "chrX"]
    assert all(len(set(inh.parse_genotype(r[10]))) == 1 for r in x)  # the father is hemizygous
