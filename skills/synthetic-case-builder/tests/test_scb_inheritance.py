"""Tests of scb_inheritance: genotype assignment per inheritance pattern, and the checker
that says which genetic models a family's genotypes follow.

The checker implements the "Conditions for Genetic Models" of GENMOD 3.10.2, the tool
nf-core/raredisease 4.0.0 uses to annotate inheritance (its ranked VCFs carry GENMOD's
``GeneticModels`` tag). The known-answer tests take their genotypes and expected labels
from the worked example in GENMOD's README:
https://raw.githubusercontent.com/Clinical-Genomics/genmod/3.10.2/README.md, read
2026-12-06 ("genmod models - --family_file examples/recessive_trio.ped" and its output),
first family only (columns father, mother, proband; examples/recessive_trio.ped at the
same tag makes the proband male and affected and both parents unaffected).
"""

from __future__ import annotations

import importlib.util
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


inh = _load("scb_inheritance")

# examples/recessive_trio.ped of GENMOD 3.10.2: proband father mother 1 2; mother 2 1; father 1 1.
GENMOD_TRIO = {
    "proband": {"father": "father", "mother": "mother", "sex": "1", "affected": True},
    "mother": {"father": None, "mother": None, "sex": "2", "affected": False},
    "father": {"father": None, "mother": None, "sex": "1", "affected": False},
}


def _gts(father: str, mother: str, proband: str) -> dict[str, str]:
    return {"father": father, "mother": mother, "proband": proband}


# (README row, genotypes of family 1 as father, mother, proband, labels GENMOD wrote)
SINGLE_ROWS = [
    ("1 879537", _gts("0/1", "0/1", "1/1"), False, {"AR_hom"}),
    ("1 879541", _gts("./.", "0/1", "1/1"), False, {"AR_hom", "AR_hom_dn"}),
    ("1 879595", _gts("0/1", "0/0", "1/1"), False, {"AR_hom_dn"}),
    ("1 880199", _gts("0/0", "0/0", "0/1"), False, {"AD_dn"}),
    ("1 880217", _gts("0/0", "0/0", "0/1"), False, {"AD_dn"}),
    ("10 76154076", _gts("./.", "0/0", "0/1"), False, {"AD", "AD_dn"}),
    ("X 302253", _gts("0/0", "0/1", "1/1"), True, {"XD", "XR"}),
    ("MT 302253", _gts("0/0", "0/1", "1/1"), False, {"AR_hom_dn"}),
]


@pytest.mark.parametrize("row,genotypes,on_x,expected", SINGLE_ROWS, ids=[r[0] for r in SINGLE_ROWS])
def test_single_variant_models_match_genmod_readme(row, genotypes, on_x, expected):
    """Known answer: GENMOD 3.10.2 README, worked example, family 1."""
    assert inh.genmod_models(genotypes, GENMOD_TRIO, on_x=on_x) == expected


def test_a_row_genmod_left_unannotated_follows_no_model():
    """README row 1 879676: father 0/1, mother 1/1, proband 1/1 has no GeneticModels tag
    (the healthy mother is homozygous alternative)."""
    assert inh.genmod_models(_gts("0/1", "1/1", "1/1"), GENMOD_TRIO, on_x=False) == set()


def test_compound_pair_from_both_parents_is_ar_comp():
    """README rows 1 879911 and 1 880012: one variant from each parent. GENMOD writes
    AR_comp|AR_comp_dn on both, the _dn coming from their pairing with the de novo 1 880086;
    the pair of the two alone is AR_comp."""
    first = _gts("0/1", "0/0", "0/1")
    second = _gts("0/0", "0/1", "0/1")
    assert inh.genmod_compound(first, second, GENMOD_TRIO) == {"AR_comp"}


def test_compound_pair_with_a_de_novo_variant_is_ar_comp_dn():
    """README rows 10 76154051 (mother 0/1) and 10 76154073 (in neither parent): AR_comp_dn,
    and the second also AD_dn."""
    first = _gts("0/0", "0/1", "0/1")
    second = _gts("0/0", "0/0", "0/1")
    assert inh.genmod_compound(first, second, GENMOD_TRIO) == {"AR_comp_dn"}
    assert inh.genmod_models(second, GENMOD_TRIO, on_x=False) == {"AD_dn"}
    # 1 879911 with the de novo 1 880086: AR_comp_dn.
    assert inh.genmod_compound(_gts("0/1", "0/0", "0/1"), _gts("0/0", "0/0", "0/1"), GENMOD_TRIO) == {"AR_comp_dn"}


def test_a_pair_both_inherited_from_one_healthy_parent_is_not_compound():
    """GENMOD: healthy individuals can be het for one of the variants but cannot have both."""
    assert inh.genmod_compound(_gts("0/1", "0/0", "0/1"), _gts("0/1", "0/0", "0/1"), GENMOD_TRIO) == set()


# ---------------------------------------------------------------- the patterns

ROLES_FAMILY = {
    "proband": {"father": "father", "mother": "mother", "sex": "1", "affected": True},
    "father": {"father": None, "mother": None, "sex": "1", "affected": False},
    "mother": {"father": None, "mother": None, "sex": "2", "affected": False},
}


def _family(proband_sex: str, affected: set[str]) -> dict:
    family = {name: dict(person) for name, person in ROLES_FAMILY.items()}
    family["proband"]["sex"] = proband_sex
    for name in family:
        family[name]["affected"] = name in affected
    return family


def test_every_pattern_names_its_mode_and_variant_count():
    assert inh.PATTERNS["ad"].moi == "AD" and inh.PATTERNS["de_novo"].moi == "AD"
    assert inh.PATTERNS["ar_hom"].moi == "AR" and inh.PATTERNS["ar_comp_het"].moi == "AR"
    assert inh.PATTERNS["xr"].moi == "XR" and inh.PATTERNS["xd"].moi == "XD"
    assert inh.PATTERNS["ar_comp_het"].n_variants == 2
    assert inh.PATTERNS["none"].n_variants == 0 and inh.PATTERNS["none"].moi is None


SEXES_FOR = {"ad": ["1", "2"], "de_novo": ["1", "2"], "ar_hom": ["1", "2"], "ar_comp_het": ["1", "2"], "xr": ["1"], "xd": ["1", "2"]}
PLANTED = sorted(SEXES_FOR)


@settings(max_examples=200, deadline=None)
@given(pattern=st.sampled_from(PLANTED), seed=st.integers(0, 2**32), style=st.sampled_from(["diploid", "haploid"]), data=st.data())
def test_assigned_genotypes_follow_the_patterns_model_in_every_member(pattern, seed, style, data):
    """Property: for every pattern, seed and proband sex, the genotypes fit the pattern's
    GENMOD model and no other de novo label, for every member of the trio."""
    sex = data.draw(st.sampled_from(SEXES_FOR[pattern]))
    assignment = inh.assign_genotypes(pattern, proband_sex=sex, rng=random.Random(seed), male_x_style=style)
    family = _family(sex, assignment.affected)
    assert "proband" in assignment.affected
    assert len(assignment.genotypes) == inh.PATTERNS[pattern].n_variants
    for genotypes in assignment.genotypes:
        assert set(genotypes) == {"proband", "father", "mother"}
    assert inh.fit_problems(pattern, assignment.genotypes, family) == []


@settings(max_examples=100, deadline=None)
@given(pattern=st.sampled_from(PLANTED), seed=st.integers(0, 2**32), data=st.data())
def test_assigned_genotypes_are_mendelian_except_de_novo(pattern, seed, data):
    sex = data.draw(st.sampled_from(SEXES_FOR[pattern]))
    assignment = inh.assign_genotypes(pattern, proband_sex=sex, rng=random.Random(seed))
    family = _family(sex, assignment.affected)
    on_x = inh.PATTERNS[pattern].chromosome == "X"
    problems = [p for g in assignment.genotypes for p in inh.mendelian_problems(g, family, on_x=on_x)]
    if pattern == "de_novo":
        assert problems, "a de novo variant is absent from both parents"
    else:
        assert problems == []


def test_unaffected_carrier_of_both_compound_variants_is_caught():
    """The checker refuses what the builder must never write: a healthy parent with both."""
    bad = [_gts("0/1", "0/0", "0/1"), _gts("0/1", "0/0", "0/1")]
    family = _family("2", {"proband"})
    assert inh.fit_problems("ar_comp_het", [{"proband": g["proband"], "father": g["father"], "mother": g["mother"]} for g in bad], family)


def test_a_healthy_carrier_father_breaks_xr():
    family = _family("1", {"proband"})
    assert inh.fit_problems("xr", [{"proband": "1/1", "father": "1/1", "mother": "0/1"}], family)


def test_xr_in_a_female_proband_is_refused():
    with pytest.raises(ValueError, match="male"):
        inh.assign_genotypes("xr", proband_sex="2", rng=random.Random(1))


def test_unknown_pattern_is_refused():
    with pytest.raises(ValueError, match="pattern"):
        inh.assign_genotypes("mitochondrial", proband_sex="1", rng=random.Random(1))


@settings(max_examples=200)
@given(gt=st.text(alphabet="01./|2", max_size=5))
def test_genotype_parser_never_reads_garbage_as_a_carrier(gt):
    """Property: a string that is not a VCF genotype is refused, never read as carrying."""
    if inh.GENOTYPE.match(gt):
        alleles = inh.parse_genotype(gt)
        assert len(alleles) == len(gt.replace("|", "/").split("/"))
    else:
        with pytest.raises(ValueError):
            inh.parse_genotype(gt)


def test_missing_genotypes_neither_carry_nor_clear():
    assert inh.carries("./.") is None and inh.carries(".") is None
    assert inh.carries("0/0") is False and inh.carries("0|1") is True and inh.carries("1") is True
