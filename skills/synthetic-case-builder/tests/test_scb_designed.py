"""Tests of scb_designed: the checks on a variant the plan author chose in a real gene.

The GTF rows are synthetic rows in the layout of GENCODE v29 gene lines
(gencode.v29.annotation.gtf.gz); the OBO terms are synthetic terms in the layout of hp.obo
v2025-05-06; the gnomAD rows are synthetic rows in the layout of the gnomAD v4.1 genomes
sites VCF. The known-answer tests cite their source in their docstrings.
"""

from __future__ import annotations

import gzip
import importlib.util
import random
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from hypothesis import example, given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parents[1]


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


des = _load("scb_designed")
needs_tabix = pytest.mark.skipif(shutil.which("tabix") is None or shutil.which("bgzip") is None, reason="needs tabix and bgzip (htslib)")


def _gene_line(contig, start, end, gene_id, name, gene_type="protein_coding", strand="+", extra=""):
    return (f"{contig}\tHAVANA\tgene\t{start}\t{end}\t.\t{strand}\t.\tgene_id \"{gene_id}\"; gene_type \"{gene_type}\"; "
            f"gene_name \"{name}\"; level 2;{extra} havana_gene \"OTTHUMG00000000001.1\";")


def _transcript_line(contig, start, end, gene_id, name):
    return (f"{contig}\tHAVANA\ttranscript\t{start}\t{end}\t.\t+\t.\tgene_id \"{gene_id}\"; transcript_id \"ENST00000000001.1\"; "
            f"gene_type \"protein_coding\"; gene_name \"{name}\"; transcript_type \"protein_coding\"; level 2;")


HEADER = ["##description: synthetic rows in the layout of GENCODE v29", "##provider: GENCODE", "##format: gtf", "##date: 2018-08-30"]


def _gtf(tmp_path: Path, lines: list[str], name="genes.gtf.gz") -> Path:
    path = tmp_path / name
    with gzip.open(path, "wt") as handle:
        handle.write("\n".join(HEADER + lines) + "\n")
    return path


ROWS = [
    _gene_line("chr1", 1000, 2000, "ENSG00000000001.4", "ALPHA"),
    _transcript_line("chr1", 1000, 2000, "ENSG00000000001.4", "ALPHA"),
    _gene_line("chr2", 5000, 9000, "ENSG00000000002.1", "BETA", strand="-"),
    _gene_line("chrX", 100, 400, "ENSG00000000003.7", "PARGENE"),
    _gene_line("chrY", 100, 400, "ENSG00000000003.7_PAR_Y", "PARGENE", extra=' tag "PAR";'),
    _gene_line("chr3", 10, 50, "ENSG00000000004.2", "TWIN"),
    _gene_line("chr7", 10, 50, "ENSG00000000005.2", "TWIN"),
]


# ---------------------------------------------------------------- GENCODE genes


def test_read_genes_keeps_gene_lines_of_the_wanted_genes_only(tmp_path):
    genes = des.read_genes(_gtf(tmp_path, ROWS), ids={"ENSG00000000002"}, symbols={"ALPHA"})
    assert [(g.gene_id, g.version_id, g.name, g.contig, g.start, g.end, g.par_y) for g in genes] == [
        ("ENSG00000000001", "ENSG00000000001.4", "ALPHA", "1", 1000, 2000, False),
        ("ENSG00000000002", "ENSG00000000002.1", "BETA", "2", 5000, 9000, False),
    ]


def test_read_genes_marks_the_par_y_copy(tmp_path):
    genes = des.read_genes(_gtf(tmp_path, ROWS), symbols={"PARGENE"})
    assert [(g.contig, g.par_y, g.gene_id) for g in genes] == [("X", False, "ENSG00000000003"), ("Y", True, "ENSG00000000003")]


def test_read_genes_refuses_a_file_that_is_not_a_gtf(tmp_path):
    bad = tmp_path / "bad.gtf.gz"
    with gzip.open(bad, "wt") as handle:
        handle.write("not\ta\tgtf\n")
    with pytest.raises(des.DesignError, match="not a GTF"):
        des.read_genes(bad, symbols={"ALPHA"})


def test_gencode_coordinates_are_one_based_and_inclusive(tmp_path):
    """Two sources, read 7 December 2026. GENCODE data format
    (https://www.gencodegenes.org/pages/data_format.html): column 4 is "genomic start location |
    integer-value (1-based)". Ensembl GFF/GTF File Format, release 116
    (https://jun2026.archive.ensembl.org/info/website/upload/gff.html; GTF "is identical to GFF
    version 2"): "Both, the start and end position are included. For example, setting start-end to
    1-2 describes two bases". So a variant on the first or the last base of the gene overlaps it;
    one base outside does not."""
    genes = des.read_genes(_gtf(tmp_path, ROWS), symbols={"ALPHA"})
    for pos, inside in [(1000, True), (2000, True), (999, False), (2001, False)]:
        problems, _ = des.gene_problems("ENSG00000000001", "ALPHA", [f"1-{pos}-A-G"], genes)
        assert (problems == []) is inside, (pos, problems)


def test_a_deletion_that_starts_before_the_gene_and_ends_inside_overlaps_it(tmp_path):
    genes = des.read_genes(_gtf(tmp_path, ROWS), symbols={"ALPHA"})
    problems, _ = des.gene_problems("ENSG00000000001", "ALPHA", ["1-997-GATCA-G"], genes)
    assert problems == []
    problems, _ = des.gene_problems("ENSG00000000001", "ALPHA", ["1-996-GATC-G"], genes)
    assert problems and "outside" in problems[0]


def test_the_published_aagab_variant_lies_in_aagab_in_gencode_v29():
    """Known answer from two sources outside this repository:
    - gencode.v29.annotation.gtf.gz (GENCODE release 29, Ensembl 94), gene line of AAGAB, read
      7 December 2026: chr15 67201033-67255195, gene_id ENSG00000103591.12, strand '-'.
    - phenopacket-store 0.1.27 record AAGAB/PMID_28239884_Family_1_proband.json (committed in
      tests/fixtures): vcfRecord chr15 67231842 A>ATT, gene HGNC:25662 AAGAB."""
    gene = des.Gene(gene_id="ENSG00000103591", version_id="ENSG00000103591.12", name="AAGAB", gene_type="protein_coding",
                    contig="15", start=67201033, end=67255195, strand="-", par_y=False)
    assert des.gene_problems("HGNC:25662", "AAGAB", ["15-67231842-A-ATT"], [gene]) == ([], gene)
    assert des.gene_problems("ENSG00000103591", "AAGAB", ["15-67231842-A-ATT"], [gene]) == ([], gene)
    problems, _ = des.gene_problems("ENSG00000103591", "AAGAB", ["15-67255196-A-G"], [gene])
    assert problems and "outside AAGAB" in problems[0]


def test_an_ensembl_id_whose_symbol_differs_is_refused(tmp_path):
    genes = des.read_genes(_gtf(tmp_path, ROWS), ids={"ENSG00000000001"}, symbols={"BETA"})
    problems, _ = des.gene_problems("ENSG00000000001", "BETA", ["1-1500-A-G"], genes)
    assert problems and "ALPHA" in problems[0] and "BETA" in problems[0]


def test_a_symbol_not_in_the_annotation_is_refused(tmp_path):
    genes = des.read_genes(_gtf(tmp_path, ROWS), symbols={"GAMMA"})
    problems, gene = des.gene_problems("HGNC:99999901", "GAMMA", ["1-1500-A-G"], genes)
    assert gene is None and problems and "not in the gene annotation" in problems[0]


def test_a_symbol_of_two_genes_needs_the_ensembl_id(tmp_path):
    genes = des.read_genes(_gtf(tmp_path, ROWS), ids={"ENSG00000000005"}, symbols={"TWIN"})
    problems, _ = des.gene_problems("HGNC:99999902", "TWIN", ["3-20-A-G"], genes)
    assert problems and "ENSG00000000004" in problems[0] and "ENSG00000000005" in problems[0]
    assert des.gene_problems("ENSG00000000005", "TWIN", ["7-20-A-G"], genes)[0] == []


def test_a_variant_on_another_contig_is_refused(tmp_path):
    genes = des.read_genes(_gtf(tmp_path, ROWS), symbols={"BETA"})
    problems, _ = des.gene_problems("HGNC:99999902", "BETA", ["3-6000-A-G"], genes)
    assert problems and "chr3" in problems[0]


def test_a_par_gene_accepts_its_x_and_its_y_copy(tmp_path):
    genes = des.read_genes(_gtf(tmp_path, ROWS), symbols={"PARGENE"})
    assert des.gene_problems("HGNC:99999903", "PARGENE", ["X-200-A-G"], genes)[0] == []
    assert des.gene_problems("HGNC:99999903", "PARGENE", ["Y-200-A-G"], genes)[0] == []


def test_every_variant_of_a_case_is_checked(tmp_path):
    genes = des.read_genes(_gtf(tmp_path, ROWS), symbols={"ALPHA"})
    problems, _ = des.gene_problems("HGNC:99999901", "ALPHA", ["1-1500-A-G", "1-2500-C-T"], genes)
    assert len(problems) == 1 and "1-2500-C-T" in problems[0]


@settings(deadline=None, max_examples=60)
@given(start=st.integers(1, 10_000), length=st.integers(1, 5_000), pos=st.integers(1, 20_000), ref_len=st.integers(1, 30))
@example(start=1000, length=1001, pos=2000, ref_len=1)
@example(start=1000, length=1001, pos=999, ref_len=2)
def test_overlap_is_interval_arithmetic(start, length, pos, ref_len):
    end = start + length - 1
    gene = des.Gene(gene_id="ENSG00000000001", version_id="ENSG00000000001.1", name="ALPHA", gene_type="protein_coding",
                    contig="1", start=start, end=end, strand="+", par_y=False)
    ref = "A" * ref_len
    alt = "G" if ref_len == 1 else "A"
    problems, _ = des.gene_problems("ENSG00000000001", "ALPHA", [f"1-{pos}-{ref}-{alt}"], [gene])
    assert (problems == []) == (pos <= end and pos + ref_len - 1 >= start)


@settings(deadline=None, max_examples=25)
@given(seed=st.integers(0, 10_000))
def test_the_order_of_the_gtf_lines_does_not_change_the_result(tmp_path_factory, seed):
    tmp = tmp_path_factory.mktemp("order")
    rows = list(ROWS)
    random.Random(seed).shuffle(rows)
    genes = des.read_genes(_gtf(tmp, rows), ids={"ENSG00000000005"}, symbols={"TWIN", "ALPHA", "PARGENE"})
    reference = des.read_genes(_gtf(tmp, ROWS, name="ref.gtf.gz"), ids={"ENSG00000000005"}, symbols={"TWIN", "ALPHA", "PARGENE"})
    assert genes == reference
    for case in [("HGNC:1", "TWIN", ["3-20-A-G"]), ("ENSG00000000005", "TWIN", ["7-20-A-G"]), ("HGNC:2", "PARGENE", ["Y-150-A-G"])]:
        assert des.gene_problems(*case, genes) == des.gene_problems(*case, reference)


# ---------------------------------------------------------------- HPO ontology

OBO = """format-version: 1.2
data-version: hp/releases/2025-05-06
subsetdef: hposlim_core "Core clinical terminology"

[Term]
id: HP:0000001
name: All

[Term]
id: HP:0001250
name: Seizure
alt_id: HP:0001275
alt_id: HP:0002279
synonym: "Fits" RELATED layperson []
def: "A synthetic definition." [https://example.org]
is_a: HP:0000001 ! All

[Term]
id: HP:0000057
name: obsolete Clitoromegaly
is_obsolete: true
replaced_by: HP:0008665

[Term]
id: HP:0001363
name: Craniosynostosis
synonym: "Premature closure of cranial sutures" EXACT []
synonym: "Skull shape abnormality" RELATED []
is_a: HP:0000001 ! All

[Typedef]
id: part_of
name: part of
"""


def _obo(tmp_path: Path) -> Path:
    path = tmp_path / "hp.obo"
    path.write_text(OBO)
    return path


def test_read_obo_gives_the_release_names_alt_ids_and_obsolete_terms(tmp_path):
    onto = des.read_obo(_obo(tmp_path))
    assert onto.version == "2025-05-06"
    assert onto.names == {"HP:0000001": "All", "HP:0001250": "Seizure", "HP:0000057": "obsolete Clitoromegaly", "HP:0001363": "Craniosynostosis"}
    assert onto.alt == {"HP:0001275": "HP:0001250", "HP:0002279": "HP:0001250"}
    assert onto.obsolete == {"HP:0000057": "HP:0008665"}


def test_hpo_problems_accepts_an_exact_synonym_but_not_a_related_one(tmp_path):
    """hp.obo v2025-05-06 lists "Sleep disturbance" as an EXACT synonym of HP:0002360 Sleep
    abnormality; phenopacket-store 0.1.27 records use that label (PMID_30679813_Individual_20)."""
    onto = des.read_obo(_obo(tmp_path))
    assert onto.synonyms["HP:0001363"] == {"Premature closure of cranial sutures"}
    assert des.hpo_problems([("HP:0001363", "Premature closure of cranial sutures", False)], onto) == []
    assert des.hpo_problems([("HP:0001250", "Fits", False)], onto) != []


def test_hpo_problems_accepts_current_terms_with_their_names(tmp_path):
    onto = des.read_obo(_obo(tmp_path))
    assert des.hpo_problems([("HP:0001250", "Seizure", False), ("HP:0001363", "Craniosynostosis", True)], onto) == []


@pytest.mark.parametrize("feature,needle", [
    (("HP:9999999", "Made up", False), "not in hp.obo 2025-05-06"),
    (("HP:0001275", "Seizure", False), "alternative id of HP:0001250"),
    (("HP:0000057", "Clitoromegaly", False), "obsolete; replaced by HP:0008665"),
    (("HP:0001363", "Seizure", False), "is Craniosynostosis"),
])
def test_hpo_problems_refuses_unknown_alternative_obsolete_and_mislabelled_terms(tmp_path, feature, needle):
    onto = des.read_obo(_obo(tmp_path))
    problems = des.hpo_problems([feature], onto)
    assert len(problems) == 1 and needle in problems[0]


def test_read_obo_refuses_a_file_without_a_data_version(tmp_path):
    path = tmp_path / "x.obo"
    path.write_text("format-version: 1.2\n\n[Term]\nid: HP:0000001\nname: All\n")
    with pytest.raises(des.DesignError, match="data-version"):
        des.read_obo(path)


# ---------------------------------------------------------------- gnomAD

GNOMAD_HEADER = [
    "##fileformat=VCFv4.2",
    '##INFO=<ID=AF,Number=A,Type=Float,Description="Alternate allele frequency">',
    "##contig=<ID=chr1,length=248956422>",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
]


def _gnomad(tmp_path: Path, rows: list[str]) -> Path:
    folder = tmp_path / "gnomad"
    folder.mkdir(exist_ok=True)
    plain = folder / "gnomad.genomes.v4.1.sites.chr1.vcf"
    plain.write_text("\n".join(GNOMAD_HEADER + rows) + "\n")
    subprocess.run(["bgzip", "-f", str(plain)], check=True)
    bgz = folder / "gnomad.genomes.v4.1.sites.chr1.vcf.bgz"
    Path(str(plain) + ".gz").rename(bgz)
    subprocess.run(["tabix", "-p", "vcf", str(bgz)], check=True)
    return folder


@needs_tabix
def test_gnomad_af_reads_the_frequency_of_the_planted_allele_only(tmp_path):
    folder = _gnomad(tmp_path, ["chr1\t100\t.\tA\tT,G\t.\tPASS\tAC=3;AF=0.1,0.4;AN=30", "chr1\t200\t.\tC\tT\t.\tPASS\tAF=1.5e-05"])
    assert des.gnomad_af(folder, "1-100-A-G") == {"status": "found", "af": 0.4, "file": "gnomad.genomes.v4.1.sites.chr1.vcf.bgz"}
    assert des.gnomad_af(folder, "1-100-A-T")["af"] == 0.1
    assert des.gnomad_af(folder, "1-100-A-C") == {"status": "absent", "af": None, "file": "gnomad.genomes.v4.1.sites.chr1.vcf.bgz"}
    assert des.gnomad_af(folder, "1-200-C-T")["af"] == 1.5e-05


@needs_tabix
def test_gnomad_af_needs_the_same_position_and_ref(tmp_path):
    folder = _gnomad(tmp_path, ["chr1\t100\t.\tAT\tA\t.\tPASS\tAF=0.2"])
    assert des.gnomad_af(folder, "1-100-A-G")["status"] == "absent"
    assert des.gnomad_af(folder, "1-101-T-A")["status"] == "absent"
    assert des.gnomad_af(folder, "1-100-AT-A")["af"] == 0.2


def test_gnomad_af_without_a_file_for_the_contig_is_not_checked(tmp_path):
    assert des.gnomad_af(tmp_path, "5-100-A-G") == {"status": "not_checked", "af": None, "file": None}


@needs_tabix
@settings(deadline=None, max_examples=20)
@given(afs=st.lists(st.floats(1e-6, 1.0, allow_nan=False), min_size=1, max_size=3), pick=st.integers(0, 2))
def test_the_frequency_of_one_allele_is_never_read_from_another(tmp_path_factory, afs, pick):
    alts = "TGC"[: len(afs)]
    folder = _gnomad(tmp_path_factory.mktemp("g"), [f"chr1\t100\t.\tA\t{','.join(alts)}\t.\tPASS\tAF={','.join(repr(a) for a in afs)}"])
    for i, alt in enumerate(alts):
        assert des.gnomad_af(folder, f"1-100-A-{alt}")["af"] == afs[i]
    if pick >= len(afs):
        missing = "TGC"[pick]
        assert des.gnomad_af(folder, f"1-100-A-{missing}")["status"] == "absent"
