"""Tests for wic_estimates: sex, relatedness and Mendelian errors estimated from the VCF's
genotypes when no QC tool output covers them."""

from __future__ import annotations

import random

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from wic_test_helpers import DEMO_PED, SMOKE_PED, SMOKE_RESULTS

SNV = ("rank_and_filter", "democase_snv_ranked_research.vcf.gz")


def _vcf(path, samples, rows, contigs=(("chr1", 248956422), ("chrX", 156040895), ("chrY", 57227415))):
    head = "##fileformat=VCFv4.2\n" + "".join(f"##contig=<ID={c},length={n}>\n" for c, n in contigs)
    head += '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    head += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples) + "\n"
    path.write_text(head + "".join(f"{c}\t{p}\t.\tA\tG\t.\t.\t.\tGT\t" + "\t".join(g) + "\n" for c, p, g in rows))
    return path


def test_known_answer_sex_counts_equal_peddy(estimates, defaults, demo_dir):
    """Known answer: peddy 0.4.8 Ped.sex_check on the demo's small-variant VCF (bgzipped and
    indexed copy; container community.wave.seqera.io/library/peddy_numpy:a2456db0b53651ad,
    2026-12-06) wrote:
    PROBAND male 40 hom_ref, 0 het, 75 hom_alt, het_ratio 0.0, predicted male;
    MOTHER female 12, 58, 45, 1.288888888888889, female;
    FATHER male 47, 0, 68, 0.0, male."""
    stats = estimates.estimate_vcf(demo_dir.joinpath(*SNV), DEMO_PED, defaults)
    sex = stats["sex"]
    assert (sex["PROBAND"]["hom_ref"], sex["PROBAND"]["het"], sex["PROBAND"]["hom_alt"]) == (40, 0, 75)
    assert (sex["MOTHER"]["hom_ref"], sex["MOTHER"]["het"], sex["MOTHER"]["hom_alt"]) == (12, 58, 45)
    assert (sex["FATHER"]["hom_ref"], sex["FATHER"]["het"], sex["FATHER"]["hom_alt"]) == (47, 0, 68)
    assert sex["MOTHER"]["het_ratio"] == pytest.approx(1.288888888888889)
    assert {s: v["predicted_sex"] for s, v in sex.items()} == {"PROBAND": "male", "MOTHER": "female", "FATHER": "male"}


def test_demo_estimates_pass_against_the_true_pedigree(estimates, defaults, demo_dir):
    stats = estimates.estimate_vcf(demo_dir.joinpath(*SNV), DEMO_PED, defaults)
    checks = estimates.checks_from(stats, DEMO_PED, defaults, source_file=SNV[1], tool_version="0.1.0")
    assert {c["status"] for c in checks} == {"pass"}
    kinds = sorted((c["check"], tuple(c["sample_ids"])) for c in checks)
    assert ("sex", ("MOTHER",)) in kinds and ("other", ("PROBAND", "FATHER", "MOTHER")) in kinds
    assert len([k for k in kinds if k[0] == "relatedness"]) == 3
    assert all("estimate" in c["tool"] and "estimate" in c["detail"].lower() for c in checks)
    # chrY: the two males carry the twelve chrY calls, the mother none.
    assert stats["sex"]["FATHER"]["chrY_nonref_calls"] == 12 and stats["sex"]["MOTHER"]["chrY_nonref_calls"] == 0


def test_a_mislabelled_pedigree_fails_the_estimates(estimates, defaults, demo_dir):
    """The father recorded as the child's mother's partner but the roles of child and father swapped."""
    swapped = [dict(p) for p in DEMO_PED]
    for p in swapped:
        if p["individual_id"] == "PROBAND":
            p.update(paternal_id="0", maternal_id="0", phenotype="1")
        if p["individual_id"] == "FATHER":
            p.update(paternal_id="PROBAND", maternal_id="MOTHER", phenotype="2")
    stats = estimates.estimate_vcf(demo_dir.joinpath(*SNV), swapped, defaults)
    checks = estimates.checks_from(stats, swapped, defaults, source_file=SNV[1], tool_version="0.1.0")
    by = {(c["check"], tuple(sorted(c["sample_ids"]))): c for c in checks}
    assert by[("relatedness", ("FATHER", "MOTHER"))]["status"] == "fail"
    assert by[("relatedness", ("FATHER", "PROBAND"))]["status"] == "pass"
    assert by[("other", ("FATHER", "MOTHER", "PROBAND"))]["status"] == "fail"


def test_worked_example_pair_counts(estimates, defaults, tmp_path):
    """The documented contract of the pair count: over autosomal biallelic SNVs where both are
    called and at least one carries the ALT, ibs0 counts opposite homozygotes and ibs2 equal
    genotypes. Rows: (0/1,0/1) ibs2; (1/1,0/0) ibs0; (0/1,1/1) neither; (0/0,0/0) not counted;
    (./.,1/1) not counted; chrX not counted."""
    rows = [("chr1", 100, ("0/1", "0/1")), ("chr1", 200, ("1/1", "0/0")), ("chr1", 300, ("0/1", "1/1")),
            ("chr1", 400, ("0/0", "0/0")), ("chr1", 500, ("./.", "1/1")), ("chrX", 3000000, ("1/1", "0/0"))]
    ped = [{"family_id": "f", "individual_id": s, "paternal_id": "0", "maternal_id": "0", "sex": "0", "phenotype": "1"} for s in ("A", "B")]
    stats = estimates.estimate_vcf(_vcf(tmp_path / "p.vcf", ["A", "B"], rows), ped, defaults)
    assert stats["pairs"][("A", "B")] == {"n": 3, "ibs0": 1, "ibs2": 1}


def test_too_few_sites_is_not_assessed_never_a_guess(estimates, defaults, tmp_path):
    """peddy predicts 'male' for a sample with no chrX site (het_ratio 0 / 1): the estimate refuses
    to guess below estimate_min_sites."""
    rows = [("chr1", 100 + i, ("0/1", "0/1")) for i in range(5)]
    ped = [{"family_id": "f", "individual_id": "A", "paternal_id": "0", "maternal_id": "0", "sex": "2", "phenotype": "2"},
           {"family_id": "f", "individual_id": "B", "paternal_id": "0", "maternal_id": "0", "sex": "1", "phenotype": "1"}]
    stats = estimates.estimate_vcf(_vcf(tmp_path / "f.vcf", ["A", "B"], rows), ped, defaults)
    checks = estimates.checks_from(stats, ped, defaults, source_file="f.vcf", tool_version="0.1.0")
    assert checks and all(c["status"] == "not_assessed" and c["detail"] for c in checks)
    assert {c["check"] for c in checks} == {"sex", "relatedness"}


def _simulate(rng, n_sites):
    rows = []
    for i in range(n_sites):
        p = rng.choice((0.1, 0.5, 0.9))
        mom, dad = (sum(rng.random() < p for _ in range(2)) for _ in range(2))
        pass_on = lambda g: {0: 0, 2: 1}.get(g, rng.randint(0, 1))  # noqa: E731
        kid = pass_on(mom) + pass_on(dad)
        rows.append(("chr1", 1000 + i, (kid, mom, dad)))
    return rows


GT = {0: "0/0", 1: "0/1", 2: "1/1"}


@settings(deadline=None, max_examples=25)
@given(st.integers(min_value=0, max_value=10**6), st.permutations(["KID", "MOM", "DAD"]))
def test_mendelian_trio_has_no_errors_whatever_the_column_order(estimates, defaults, tmp_path_factory, seed, order):
    rng = random.Random(seed)
    rows = _simulate(rng, 150)
    ped = [{"family_id": "f", "individual_id": "KID", "paternal_id": "DAD", "maternal_id": "MOM", "sex": "1", "phenotype": "2"},
           {"family_id": "f", "individual_id": "MOM", "paternal_id": "0", "maternal_id": "0", "sex": "2", "phenotype": "1"},
           {"family_id": "f", "individual_id": "DAD", "paternal_id": "0", "maternal_id": "0", "sex": "1", "phenotype": "1"}]
    index = {"KID": 0, "MOM": 1, "DAD": 2}
    vcf_rows = [(c, p, tuple(GT[g[index[s]]] for s in order)) for c, p, g in rows]
    stats = estimates.estimate_vcf(_vcf(tmp_path_factory.mktemp("m") / "t.vcf", list(order), vcf_rows), ped, defaults)
    trio = stats["trios"]["KID"]
    assert trio["errors"] == 0
    # A parent and child never are opposite homozygotes.
    assert stats["pairs"][tuple(sorted(("KID", "MOM")))]["ibs0"] == 0
    assert stats["pairs"][tuple(sorted(("KID", "DAD")))]["ibs0"] == 0


@pytest.mark.integration
@pytest.mark.skipif(not SMOKE_RESULTS.is_dir(), reason="needs the step 0.5 smoke run outside the repository")
def test_known_answer_smoke_trio_mendelian_errors_equal_bcftools(estimates, defaults):
    """Known answer: bcftools 1.19 +mendelian2 -P on the step 0.5 run's ranked research VCF cut to
    autosomal biallelic SNVs (bcftools view -v snps -m2 -M2 -t ^chrX,chrY,chrM), with the
    pipeline's PED (2026-12-06): ngood 333, nmerr 4 for the trio ACC13778A1, father ACC13778A3,
    mother ACC13778A2, so 337 complete sites and 4 with an error."""
    path = SMOKE_RESULTS / "rank_and_filter" / "amusingmarmoset_snv_ranked_research.vcf.gz"
    stats = estimates.estimate_vcf(path, SMOKE_PED, defaults)
    assert stats["trios"]["ACC13778A1"] == {"father": "ACC13778A3", "mother": "ACC13778A2", "n": 337, "errors": 4}
