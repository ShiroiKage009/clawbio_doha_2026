"""Inheritance patterns for synthetic-case-builder: genotypes per pattern, and a checker.

``assign_genotypes`` gives the genotypes of a trio (proband, father, mother) for one
inheritance pattern. ``genmod_models`` and ``genmod_compound`` say which genetic models a
family's genotypes follow, by the "Conditions for Genetic Models" of GENMOD 3.10.2
(https://raw.githubusercontent.com/Clinical-Genomics/genmod/3.10.2/README.md, read
2026-12-06), the annotator nf-core/raredisease 4.0.0 runs. The builder uses the checker to
refuse any case whose spiked genotypes do not follow the pattern's model.

Where the README's text and its worked example differ, the example is followed:

- AR_hom_dn is written when not both parents carry (row 1 879595: father 0/1, mother 0/0),
  although the text says "both parents ... do not carry".
- A parent with no call could carry or not, so both labels are given (rows 1 879541 and
  10 76154076), as GENMOD does without ``--strict``.
- Autosomal models are not applied on chromosome X (row X 302253 gets XD|XR only), and the
  mitochondrion is treated as an autosome (row MT 302253 gets AR_hom_dn).
"""

from __future__ import annotations

import random
import re
from dataclasses import dataclass, field

GENOTYPE = re.compile(r"^(?:[0-9]+|\.)(?:[/|](?:[0-9]+|\.))*$")


@dataclass(frozen=True)
class Pattern:
    moi: str | None
    n_variants: int
    chromosome: str | None  # "autosome", "X", or None when nothing is planted
    model: str | None  # the GENMOD label the genotypes must carry
    description: str


PATTERNS: dict[str, Pattern] = {
    "ad": Pattern("AD", 1, "autosome", "AD", "heterozygous in the proband and in one affected parent; the other parent unaffected and homozygous reference"),
    "de_novo": Pattern("AD", 1, "autosome", "AD_dn", "heterozygous in the proband, absent from both unaffected parents"),
    "ar_hom": Pattern("AR", 1, "autosome", "AR_hom", "homozygous alternative in the proband, heterozygous in both unaffected parents"),
    "ar_comp_het": Pattern("AR", 2, "autosome", "AR_comp", "two variants, each heterozygous in the proband and in a different unaffected parent"),
    "xr": Pattern("XR", 1, "X", "XR", "hemizygous in a male proband, heterozygous in the unaffected mother, absent from the unaffected father"),
    "xd": Pattern("XD", 1, "X", "XD", "on X in the proband and in one affected parent: the mother for a male proband; the mother or the father for a female proband"),
    "none": Pattern(None, 0, None, None, "negative case: nothing planted"),
}


@dataclass
class Assignment:
    genotypes: list[dict[str, str]]  # one dict per variant, by role: proband, father, mother
    affected: set[str] = field(default_factory=set)


# ------------------------------------------------------------------ genotypes


def parse_genotype(gt: str) -> list[int | None]:
    """The alleles of a VCF GT value; None for a missing allele. Refuses anything else."""
    if not isinstance(gt, str) or not GENOTYPE.match(gt):
        raise ValueError(f"not a VCF genotype: {gt!r}")
    return [None if a == "." else int(a) for a in gt.replace("|", "/").split("/")]


def carries(gt: str) -> bool | None:
    """True if any allele is an ALT, False if every allele is called and REF, None if no call."""
    alleles = parse_genotype(gt)
    if any(a for a in alleles if a is not None):
        return True
    if all(a is None for a in alleles):
        return None
    return False if all(a == 0 for a in alleles) else None


def _hom_alt(gt: str) -> bool | None:
    alleles = parse_genotype(gt)
    if all(a is None for a in alleles):
        return None
    return all(a is not None and a > 0 for a in alleles)


def _het(gt: str) -> bool | None:
    alleles = parse_genotype(gt)
    if all(a is None for a in alleles):
        return None
    called = [a for a in alleles if a is not None]
    return any(a == 0 for a in called) and any(a > 0 for a in called)


def _maybe(value: bool | None) -> bool:
    """A missing call could be either way."""
    return value is None or value


def _maybe_not(value: bool | None) -> bool:
    return value is None or not value


# ------------------------------------------------------------- GENMOD models


def _children(family: dict) -> list[str]:
    return [name for name, person in family.items() if person.get("affected") and person.get("father") in family and person.get("mother") in family]


def genmod_models(genotypes: dict[str, str], family: dict, *, on_x: bool) -> set[str]:
    """Single-variant models (AR_hom, AD, XD, XR and their _dn labels) the genotypes follow.

    ``family`` maps each sample to ``father``, ``mother`` (sample names or None), ``sex``
    (PED code "1" male, "2" female) and ``affected`` (bool). AR_comp needs a pair; see
    ``genmod_compound``.
    """
    gt = {name: genotypes[name] for name in family}
    models: set[str] = set()
    children = _children(family)

    def labels(base: str, inherited: list[bool], de_novo: list[bool]) -> set[str]:
        if not children:
            return {base}
        out = set()
        if all(inherited):
            out.add(base)
        if any(de_novo):
            out.add(base + "_dn")
        return out

    if not on_x:
        # Autosomal recessive: affected hom alt; healthy not hom alt.
        if all(_maybe(_hom_alt(gt[n])) if p["affected"] else _maybe_not(_hom_alt(gt[n])) for n, p in family.items()):
            parents = [[family[c]["father"], family[c]["mother"]] for c in children]
            models |= labels(
                "AR_hom",
                [all(_maybe(carries(gt[p])) for p in pair) for pair in parents],
                [any(_maybe_not(carries(gt[p])) for p in pair) for pair in parents],
            )
        # Autosomal dominant: affected het; healthy carry nothing.
        if all(_maybe(_het(gt[n])) if p["affected"] else _maybe_not(carries(gt[n])) for n, p in family.items()):
            parents = [[family[c]["father"], family[c]["mother"]] for c in children]
            models |= labels(
                "AD",
                [any(_maybe(carries(gt[p])) for p in pair) for pair in parents],
                [all(_maybe_not(carries(gt[p])) for p in pair) for pair in parents],
            )
        return models

    # X-linked dominant: affected carry; healthy males carry nothing; healthy females may carry.
    def xd_ok(n, p):
        if p["affected"]:
            return _maybe(carries(gt[n]))
        return _maybe_not(carries(gt[n])) if p["sex"] == "1" else True

    def x_parents_inherited_dn(child: str, recessive: bool) -> tuple[bool, bool]:
        father, mother = family[child]["father"], family[child]["mother"]
        if family[child]["sex"] == "1":
            return _maybe(carries(gt[mother])), _maybe_not(carries(gt[mother]))
        pair = [father, mother]
        if recessive:
            return all(_maybe(carries(gt[p])) for p in pair), any(_maybe_not(carries(gt[p])) for p in pair)
        return any(_maybe(carries(gt[p])) for p in pair), all(_maybe_not(carries(gt[p])) for p in pair)

    if all(xd_ok(n, p) for n, p in family.items()):
        pairs = [x_parents_inherited_dn(c, recessive=False) for c in children]
        models |= labels("XD", [i for i, _ in pairs], [d for _, d in pairs])

    # X-linked recessive: affected males carry, affected females hom alt; healthy females
    # not hom alt; healthy males carry nothing.
    def xr_ok(n, p):
        male = p["sex"] == "1"
        if p["affected"]:
            return _maybe(carries(gt[n])) if male else _maybe(_hom_alt(gt[n]))
        return _maybe_not(carries(gt[n])) if male else _maybe_not(_hom_alt(gt[n]))

    if all(xr_ok(n, p) for n, p in family.items()):
        pairs = [x_parents_inherited_dn(c, recessive=True) for c in children]
        models |= labels("XR", [i for i, _ in pairs], [d for _, d in pairs])
    return models


def genmod_compound(first: dict[str, str], second: dict[str, str], family: dict) -> set[str]:
    """AR_comp or AR_comp_dn for a pair of variants in one gene (non-phased data).

    Affected are het for both; healthy may be het for one, never carry both. The pair is
    de novo when fewer than two of its variants are found in the parents.
    """
    for name, person in family.items():
        if person["affected"]:
            if not (_maybe(_het(first[name])) and _maybe(_het(second[name]))):
                return set()
        elif carries(first[name]) and carries(second[name]):
            return set()
    children = _children(family)
    if not children:
        return {"AR_comp"}
    out = set()
    for child in children:
        parents = [family[child]["father"], family[child]["mother"]]
        possibly = [any(_maybe(carries(v[p])) for p in parents) for v in (first, second)]
        certainly = [any(carries(v[p]) is True for p in parents) for v in (first, second)]
        if all(possibly):
            out.add("AR_comp")
        if not all(certainly):
            out.add("AR_comp_dn")
    return out


# ------------------------------------------------------------ fit and Mendel


def fit_problems(pattern: str, genotypes: list[dict[str, str]], family: dict) -> list[str]:
    """Why the genotypes do not follow the pattern's model in this family; empty when they do.

    The pattern's GENMOD label must be present and its de novo twin absent (for ``de_novo``,
    the reverse: AD_dn present, AD absent).
    """
    spec = PATTERNS.get(pattern)
    if spec is None:
        return [f"unknown pattern {pattern!r}"]
    if len(genotypes) != spec.n_variants:
        return [f"{pattern} plants {spec.n_variants} variant(s); {len(genotypes)} given"]
    if spec.model is None:
        return []
    problems = []
    if pattern == "ar_comp_het":
        got = genmod_compound(genotypes[0], genotypes[1], family)
        if got != {"AR_comp"}:
            problems.append(f"the pair follows {sorted(got)}, not ['AR_comp']")
        for genotype in genotypes:
            for name, person in family.items():
                if person["affected"] and _het(genotype[name]) is not True:
                    problems.append(f"{name} is affected and not heterozygous ({genotype[name]})")
        return problems
    on_x = spec.chromosome == "X"
    got = genmod_models(genotypes[0], family, on_x=on_x)
    wanted, unwanted = spec.model, ("AD" if pattern == "de_novo" else spec.model + "_dn")
    if wanted not in got:
        problems.append(f"the genotypes follow {sorted(got)}, which lacks {wanted}")
    if unwanted in got:
        problems.append(f"the genotypes also follow {unwanted}")
    return problems


def mendelian_problems(genotypes: dict[str, str], family: dict, *, on_x: bool) -> list[str]:
    """Alleles of a child that neither parent can have given. On X a male child takes his
    one X from his mother; a male's X genotype may be written haploid or diploid (0/0, 1/1)."""
    problems = []
    for child, person in family.items():
        father, mother = person.get("father"), person.get("mother")
        if father not in family or mother not in family:
            continue
        kid = [a for a in parse_genotype(genotypes[child]) if a is not None]
        mum = {a for a in parse_genotype(genotypes[mother]) if a is not None}
        dad = {a for a in parse_genotype(genotypes[father]) if a is not None}
        if not kid or not mum or not dad:
            continue
        if on_x and person["sex"] == "1":
            ok = len(set(kid)) == 1 and kid[0] in mum
        elif len(kid) == 2:
            a, b = kid
            ok = (a in mum and b in dad) or (b in mum and a in dad)
        else:
            ok = False
        if not ok:
            problems.append(f"{child} {genotypes[child]} cannot come from mother {genotypes[mother]} and father {genotypes[father]}")
    return problems


# -------------------------------------------------------------- assignment


def _male_x(allele: int, style: str) -> str:
    if style == "haploid":
        return str(allele)
    if style == "diploid":
        return f"{allele}/{allele}"
    raise ValueError(f"male_x_style must be 'diploid' or 'haploid', not {style!r}")


def assign_genotypes(pattern: str, *, proband_sex: str, rng: random.Random, male_x_style: str = "diploid") -> Assignment:
    """Genotypes of proband, father and mother for one pattern; random choices from ``rng``.

    ``proband_sex`` is a PED code: "1" male, "2" female. The father is male, the mother female.
    """
    if pattern not in PATTERNS:
        raise ValueError(f"unknown pattern {pattern!r}; one of {sorted(PATTERNS)}")
    if proband_sex not in ("1", "2"):
        raise ValueError(f"proband sex must be 1 (male) or 2 (female), not {proband_sex!r}")
    het, ref, hom = "0/1", "0/0", "1/1"
    if pattern == "none":
        return Assignment([], {"proband"})
    if pattern == "ad":
        carrier = rng.choice(["father", "mother"])
        other = "mother" if carrier == "father" else "father"
        return Assignment([{"proband": het, carrier: het, other: ref}], {"proband", carrier})
    if pattern == "de_novo":
        return Assignment([{"proband": het, "father": ref, "mother": ref}], {"proband"})
    if pattern == "ar_hom":
        return Assignment([{"proband": hom, "father": het, "mother": het}], {"proband"})
    if pattern == "ar_comp_het":
        paternal_first = rng.random() < 0.5
        from_father = {"proband": het, "father": het, "mother": ref}
        from_mother = {"proband": het, "father": ref, "mother": het}
        return Assignment([from_father, from_mother] if paternal_first else [from_mother, from_father], {"proband"})
    male_ref, male_alt = _male_x(0, male_x_style), _male_x(1, male_x_style)
    if pattern == "xr":
        if proband_sex != "1":
            raise ValueError("xr plants a hemizygous variant and needs a male proband; a female XR proband needs an affected father, which this pattern does not build")
        return Assignment([{"proband": male_alt, "father": male_ref, "mother": het}], {"proband"})
    # xd
    if proband_sex == "1":
        return Assignment([{"proband": male_alt, "father": male_ref, "mother": het}], {"proband", "mother"})
    carrier = rng.choice(["father", "mother"])
    if carrier == "father":
        return Assignment([{"proband": het, "father": male_alt, "mother": ref}], {"proband", "father"})
    return Assignment([{"proband": het, "father": male_ref, "mother": het}], {"proband", "mother"})
