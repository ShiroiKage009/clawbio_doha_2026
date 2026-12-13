"""Light QC estimates from the small-variant VCF's genotypes, for the kinds of check no QC tool
output covers. Each result is written as an estimate: its tool is 'wgs-input-checker VCF
estimate' and its detail says how it was made. Contamination is never estimated.

Sex (peddy 0.4.8 ``sex_check``, followed step by step): chrX records outside peddy's PARs, with
a one-base REF and one ALT, a call rate of at least 0.5 and an ALT frequency over the VCF's
samples of at least 0.01; a sample counts at a record when its FORMAT DP is at least 7 (every
sample counts when no sample has a depth); genotype classes as cyvcf2 gives them; at most 10000
records. het_ratio = het / hom_alt (hom_alt 0 read as 1); male below 0.6, female otherwise.
Below estimate_min_sites counted sites the estimate is not made. Non-reference calls on chrY
are counted and reported beside it.

Pairs: over autosomal records with a one-base REF and one one-base ALT where both samples have a
called biallelic genotype and at least one carries the ALT, n counts the sites, ibs0 the sites
where one is 0/0 and the other 1/1, ibs2 the sites with equal genotypes. A pair is predicted
parent and child when ibs0 / n is below peddy's cutoff, and the same person twice when, in
addition, ibs2 / n reaches duplicate_ibs2_min. Trios: over the same sites with all three called
and one carrying the ALT, an error is a child genotype that no allele of the father and one of
the mother can make. FILTER is not read, as neither peddy nor bcftools +mendelian2 reads it.
"""

from __future__ import annotations

import importlib.util
import itertools
import sys
from pathlib import Path


def _load_sibling(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, Path(__file__).resolve().parent / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


_vcf = _load_sibling("wic_vcf")
TOOL = "wgs-input-checker VCF estimate"
_AUTOSOMES = {f"chr{n}" for n in range(1, 23)}
_TRANSMIT = {0: (0,), 1: (0, 1), 2: (1,)}


def _depth(cell: dict) -> int | None:
    try:
        return int(cell.get("DP", "."))
    except ValueError:
        return None


class Estimator:
    def __init__(self, pedigree: list[dict], defaults: dict):
        self.d = defaults
        self.samples = sorted(p["individual_id"] for p in pedigree)
        self.sex = {s: {"hom_ref": 0, "het": 0, "hom_alt": 0, "chrY_nonref_calls": 0} for s in self.samples}
        self.sex_sites = 0
        self.pairs = {pair: {"n": 0, "ibs0": 0, "ibs2": 0} for pair in itertools.combinations(self.samples, 2)}
        self.trios = {c: {"father": f, "mother": m, "n": 0, "errors": 0} for c, f, m in
                      ((p["individual_id"], p["paternal_id"], p["maternal_id"]) for p in pedigree if p["paternal_id"] != "0" and p["maternal_id"] != "0")}
        self.vcf_samples: list[str] = []

    def _in_par(self, start0: int) -> bool:
        return any(lo <= start0 <= hi for lo, hi in self.d["sex_par_regions"])

    def add(self, record: dict) -> None:
        chrom = record["chrom"]
        present = [s for s in self.samples if s in record["samples"]]
        if chrom == "chrX":
            self._add_x(record, present)
        elif chrom == "chrY":
            for s in present:
                if _vcf.cyvcf2_gt_type(record["samples"][s].get("GT", ".")) in (1, 2):
                    self.sex[s]["chrY_nonref_calls"] += 1
        elif chrom in _AUTOSOMES and len(record["ref"]) == 1 and len(record["alt"]) == 1 and len(record["alt"][0]) == 1:
            self._add_autosome(record)

    def _add_x(self, record: dict, present: list[str]) -> None:
        if self.sex_sites >= self.d["sex_max_sites"]:
            return
        if len(record["ref"]) > 1 or len(record["alt"]) > 1:
            return
        cells = record["samples"]
        # peddy opens the VCF with the pedigree's samples only, so call rate and ALT frequency
        # are over those.
        all_samples = present
        types = {s: _vcf.cyvcf2_gt_type(cells[s].get("GT", ".")) for s in all_samples}
        called = [s for s in all_samples if types[s] != 3]
        if not all_samples or len(called) / len(all_samples) < self.d["sex_min_call_rate"]:
            return
        aaf = sum({0: 0, 1: 1, 2: 2}[types[s]] for s in called) / (2.0 * len(called))
        if aaf < self.d["sex_min_aaf"]:
            return
        if self._in_par(record["pos"] - 1):
            return
        depths = {s: _depth(cells[s]) for s in all_samples}
        use_all = all(d is None or d < 0 for d in depths.values())
        for s in present:
            if not use_all and (depths[s] is None or depths[s] < self.d["sex_min_depth"]):
                continue
            kind = types[s]
            if kind == 0:
                self.sex[s]["hom_ref"] += 1
            elif kind == 1:
                self.sex[s]["het"] += 1
            elif kind == 2:
                self.sex[s]["hom_alt"] += 1
        self.sex_sites += 1

    def _add_autosome(self, record: dict) -> None:
        dose = {s: _vcf.gt_dosage(record["samples"][s].get("GT", ".")) if s in record["samples"] else None for s in self.samples}
        for (a, b), stats in self.pairs.items():
            x, y = dose[a], dose[b]
            if x is None or y is None or (x == 0 and y == 0):
                continue
            stats["n"] += 1
            stats["ibs0"] += abs(x - y) == 2
            stats["ibs2"] += x == y
        for child, trio in self.trios.items():
            c, f, m = dose.get(child), dose.get(trio["father"]), dose.get(trio["mother"])
            if c is None or f is None or m is None or c == f == m == 0:
                continue
            trio["n"] += 1
            if not any(x + y == c for x in _TRANSMIT[f] for y in _TRANSMIT[m]):
                trio["errors"] += 1

    def result(self) -> dict:
        sex = {}
        for s, counts in self.sex.items():
            hom_alt = counts["hom_alt"] or 1
            ratio = counts["het"] / hom_alt
            sex[s] = dict(counts, het_ratio=ratio, sites=counts["hom_ref"] + counts["het"] + counts["hom_alt"],
                          predicted_sex="male" if ratio < self.d["sex_het_ratio_male_max"] else "female")
        return {"sex": sex, "sex_sites": self.sex_sites, "pairs": self.pairs, "trios": self.trios, "vcf_samples": self.vcf_samples}


def estimate_vcf(path: Path, pedigree: list[dict], defaults: dict) -> dict:
    """Counts for every individual of the pedigree with a column in the VCF."""
    est = Estimator(pedigree, defaults)
    info = _vcf.scan_vcf(path, on_record=est.add)
    est.vcf_samples = info["samples"]
    out = est.result()
    out["chrY_declared"] = any(c == "chrY" for c, _ in info["contigs"])
    return out


_SEX = {"1": "male", "2": "female"}


def _check(kind, sample_ids, status, metric, value, expected, *, source_file, tool_version, detail):
    return {"check": kind, "sample_ids": list(sample_ids), "status": status, "metric": metric, "value": value, "expected": expected,
            "region": None, "tool": TOOL, "tool_version": tool_version, "source_file": source_file, "detail": detail}


def checks_from(stats: dict, pedigree: list[dict], defaults: dict, *, source_file: str, tool_version: str) -> list[dict]:
    """qc/0.9 checks from the counts: one sex check per individual, one relatedness check per
    pair, one 'other' check (Mendelian error rate) per individual with both parents."""
    minimum = defaults["estimate_min_sites"]
    in_vcf = set(stats.get("vcf_samples") or [p["individual_id"] for p in pedigree])
    out = []
    for person in sorted(pedigree, key=lambda p: p["individual_id"]):
        s = person["individual_id"]
        c = stats["sex"][s]
        expected = _SEX.get(person["sex"])
        base = (f"Estimate from the VCF genotypes (peddy 0.4.8 sex_check method), not a QC tool output: "
                f"{c['het']} het and {c['hom_alt']} hom-alt calls on chrX outside the PARs over {c['sites']} counted sites; "
                f"male below het_ratio {defaults['sex_het_ratio_male_max']}; {c['chrY_nonref_calls']} non-reference calls on chrY"
                + ("" if stats.get("chrY_declared") else " (the VCF declares no chrY)"))
        if s not in in_vcf:
            out.append(_check("sex", [s], "not_assessed", "het_ratio", None, expected, source_file=source_file, tool_version=tool_version,
                              detail="estimate not made: the individual has no column in the small-variant VCF"))
        elif c["sites"] < minimum:
            out.append(_check("sex", [s], "not_assessed", "het_ratio", None, expected, source_file=source_file, tool_version=tool_version,
                              detail=f"estimate not made: {c['sites']} chrX sites counted, fewer than estimate_min_sites {minimum}. {base}"))
        elif expected is None:
            out.append(_check("sex", [s], "not_assessed", "het_ratio", round(c["het_ratio"], 6), None, source_file=source_file, tool_version=tool_version,
                              detail=f"the pedigree gives no sex to compare with; predicted {c['predicted_sex']}. {base}"))
        else:
            status = "pass" if c["predicted_sex"] == expected else "fail"
            detail = f"predicted {c['predicted_sex']}. {base}"
            if status == "pass" and c["predicted_sex"] == "male" and stats.get("chrY_declared") and c["chrY_nonref_calls"] == 0:
                status, detail = "not_assessed", f"chrX says male but the sample has no chrY call although the VCF declares chrY: the estimate is inconsistent. {base}"
            out.append(_check("sex", [s], status, "het_ratio", round(c["het_ratio"], 6), expected, source_file=source_file, tool_version=tool_version, detail=detail))
    parents = {frozenset((p["individual_id"], p[r])) for p in pedigree for r in ("paternal_id", "maternal_id") if p[r] != "0"}
    cutoff, dup_min = defaults["peddy_parent_ibs0_max"], defaults["duplicate_ibs2_min"]
    for (a, b), c in sorted(stats["pairs"].items()):
        expected = frozenset((a, b)) in parents
        if a not in in_vcf or b not in in_vcf or c["n"] < minimum:
            out.append(_check("relatedness", [a, b], "not_assessed", "ibs0_fraction", None, expected, source_file=source_file, tool_version=tool_version,
                              detail=f"estimate not made: {c['n']} informative autosomal sites, fewer than estimate_min_sites {minimum} (or a sample has no column)"))
            continue
        ibs0, ibs2 = c["ibs0"] / c["n"], c["ibs2"] / c["n"]
        predicted = ibs0 < cutoff
        duplicate = predicted and ibs2 >= dup_min
        status = "pass" if predicted == expected and not duplicate else "fail"
        detail = (f"Estimate from the VCF genotypes, not a QC tool output: n {c['n']}, ibs0 {c['ibs0']}, ibs2 {c['ibs2']} (ibs2/n {ibs2:.3f}); "
                  f"predicted parent and child: {predicted} (ibs0/n below {cutoff}, peddy 0.4.8's cutoff, here over the VCF's own sites); "
                  f"the pedigree says parent and child: {expected}" + ("; the genotypes look like one person twice" if duplicate else ""))
        out.append(_check("relatedness", [a, b], status, "ibs0_fraction", round(ibs0, 6), expected, source_file=source_file, tool_version=tool_version, detail=detail))
    for child, t in sorted(stats["trios"].items()):
        ids = [child, t["father"], t["mother"]]
        if not set(ids) <= in_vcf or t["n"] < minimum:
            out.append(_check("other", ids, "not_assessed", "mendelian_error_rate", None, None, source_file=source_file, tool_version=tool_version,
                              detail=f"estimate not made: {t['n']} informative trio sites, fewer than estimate_min_sites {minimum} (or a sample has no column)"))
            continue
        rate = t["errors"] / t["n"]
        status = "pass" if rate <= defaults["mendelian_error_rate_max"] else "fail"
        out.append(_check("other", ids, status, "mendelian_error_rate", round(rate, 6), None, source_file=source_file, tool_version=tool_version,
                          detail=f"Estimate from the VCF genotypes, not a QC tool output: {t['errors']} Mendelian errors in {t['n']} autosomal SNV sites "
                                 f"for child {child}, father {t['father']}, mother {t['mother']}; passes at or below {defaults['mendelian_error_rate_max']} (project prior)"))
    return out
