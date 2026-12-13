"""qc.json (qc/0.9) from the QC tool outputs given with the case, with VCF estimates for the
kinds no tool output covers.

Tool verdicts are judged against the pedigree this skill was given, not the one the tool ran
with: peddy's ``predicted_parents`` (ibs0 / n < 0.012, peddy 0.4.8 peddy.py line 1016) against
whether the given PED makes the pair parent and child; peddy's ``predicted_sex`` and ngs-bits'
``gender`` against the given PED's sex. peddy's ``sample_duplication_error`` and
``depth_outlier`` do not depend on the pedigree and are taken as they are. Coverage and
contamination have no tool verdict and are compared with coverage_min_mean and
contamination_max of wic_defaults.json (project priors).

A kind of check with neither a tool output nor an estimate says so: one not_assessed check per
sample, or per pair, with the reason. qc/0.9 can never read a missing check as a pass.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

_SEX_WORD = {"1": "male", "2": "female"}
PRODUCER = "wgs-input-checker"


def verdict_status(cell: str) -> str:
    """A peddy verdict cell: 'False' passes, 'True' fails, anything else is no verdict."""
    return {"False": "pass", "True": "fail"}.get(str(cell).strip(), "not_assessed")


def threshold_status(value: float, *, minimum: float | None = None, maximum: float | None = None) -> str:
    if not isinstance(value, (int, float)) or isinstance(value, bool) or not math.isfinite(value):
        return "not_assessed"
    if minimum is not None and value < minimum:
        return "fail"
    if maximum is not None and value > maximum:
        return "fail"
    return "pass"


def overall_status(checks: list[dict], samples: list[str]) -> str:
    """qc/0.9: fail if any check failed; pass if every check passed and every sample has a passed
    sex, contamination and coverage check and every pair a passed relatedness check; otherwise
    incomplete."""
    if any(c["status"] == "fail" for c in checks):
        return "fail"
    if any(c["status"] != "pass" for c in checks):
        return "incomplete"
    for sample in samples:
        for kind in ("sex", "contamination", "coverage"):
            if not any(c["check"] == kind and sample in c["sample_ids"] for c in checks):
                return "incomplete"
    pairs = {frozenset(c["sample_ids"]) for c in checks if c["check"] == "relatedness"}
    ordered = sorted(samples)
    for i, a in enumerate(ordered):
        for b in ordered[i + 1:]:
            if frozenset((a, b)) not in pairs:
                return "incomplete"
    return "pass"


def _check(kind, sample_ids, status, metric, value, *, tool, version, source, expected=None, region=None, detail=None) -> dict:
    if status in ("pass", "fail") and value is None:
        status, detail = "not_assessed", detail or "the tool wrote no value"
    if status == "not_assessed" and not detail:
        detail = "the tool gave no verdict"
    return {"check": kind, "sample_ids": list(sample_ids), "status": status, "metric": metric, "value": value, "expected": expected,
            "region": region, "tool": tool, "tool_version": version or "unknown", "source_file": source, "detail": detail}


def _missing(kind, sample_ids, reason, producer_version) -> dict:
    return {"check": kind, "sample_ids": list(sample_ids), "status": "not_assessed", "metric": f"{kind} check", "value": None, "expected": None,
            "region": None, "tool": PRODUCER, "tool_version": producer_version, "source_file": None, "detail": reason}


def _read_csv(path: Path, delimiter: str = ",") -> list[dict]:
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def _number(text) -> float | None:
    try:
        value = float(text)
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) else None


def _bool_cell(text):
    return {"True": True, "False": False}.get(str(text).strip(), text)


def _peddy(tools: dict, pedigree: list[dict], defaults: dict, versions: dict) -> list[dict]:
    checks: list[dict] = []
    version = versions.get("peddy")
    samples = {p["individual_id"] for p in pedigree}
    sex_of = {p["individual_id"]: _SEX_WORD.get(p["sex"]) for p in pedigree}
    parents = {frozenset((p["individual_id"], p[r])) for p in pedigree for r in ("paternal_id", "maternal_id") if p[r] != "0"}
    for entry in tools.get("peddy_ped_check", []):
        path = entry["path"]
        for row in _read_csv(path):
            pair = [row.get("sample_a", ""), row.get("sample_b", "")]
            if not set(pair) <= samples or pair[0] == pair[1]:
                continue
            expected = frozenset(pair) in parents
            predicted = _bool_cell(row.get("predicted_parents"))
            if not isinstance(predicted, bool):
                ibs0, n = _number(row.get("ibs0")), _number(row.get("n"))
                predicted = (ibs0 / n < defaults["peddy_parent_ibs0_max"]) if ibs0 is not None and n else None
            status = "not_assessed" if predicted is None else ("pass" if predicted == expected else "fail")
            detail = None
            ped_parents = _bool_cell(row.get("pedigree_parents"))
            if isinstance(ped_parents, bool) and ped_parents != expected:
                detail = (f"peddy ran with a pedigree in which this pair {'was' if ped_parents else 'was not'} parent and child; "
                          "its verdict is judged here against the pedigree given to this skill")
            checks.append(_check("relatedness", pair, status, "predicted_parents", predicted, tool="peddy", version=version, source=path.name,
                                 expected=expected, detail=detail or (None if predicted is not None else "no predicted_parents, ibs0 or n value")))
            checks.append(_check("relatedness", pair, verdict_status(row.get("sample_duplication_error", "")), "sample_duplication_error",
                                 _bool_cell(row.get("sample_duplication_error")), tool="peddy", version=version, source=path.name, expected=False))
    for entry in tools.get("peddy_het_check", []):
        path = entry["path"]
        for row in _read_csv(path):
            if row.get("sample_id") in samples:
                checks.append(_check("other", [row["sample_id"]], verdict_status(row.get("depth_outlier", "")), "depth_outlier",
                                     _bool_cell(row.get("depth_outlier")), tool="peddy", version=version, source=path.name, expected=False))
    for entry in tools.get("peddy_sex_check", []):
        path = entry["path"]
        for row in _read_csv(path):
            s = row.get("sample_id")
            if s not in samples:
                continue
            predicted = row.get("predicted_sex") or None
            status, expected, detail = _compare_sex(predicted, sex_of.get(s))
            checks.append(_check("sex", [s], status, "predicted_sex", predicted, tool="peddy", version=version, source=path.name,
                                 expected=expected, detail=detail))
    return checks


def _compare_sex(predicted: str | None, expected: str | None) -> tuple[str, str | None, str | None]:
    if expected is None:
        return "not_assessed", None, "the pedigree gives no sex for the sample"
    if predicted not in ("male", "female"):
        return "not_assessed", expected, f"the tool gave {predicted!r}"
    return ("pass" if predicted == expected else "fail"), expected, None


def _ngsbits(tools: dict, pedigree: list[dict], versions: dict) -> list[dict]:
    """ngs-bits SampleGender: one TSV per sample with a header; the pipeline reads its 'gender'
    column ('male', 'female', 'unknown') (workflows/raredisease.nf of nf-core/raredisease 4.0.0,
    row.gender). No real file has been read here."""
    checks = []
    sex_of = {p["individual_id"]: _SEX_WORD.get(p["sex"]) for p in pedigree}
    for entry in tools.get("ngsbits_sex", []):
        s = entry.get("sample")
        if s not in sex_of:
            continue
        rows = _read_csv(entry["path"], delimiter="\t")
        predicted = rows[0].get("gender") if rows else None
        status, expected, detail = _compare_sex(predicted, sex_of[s])
        checks.append(_check("sex", [s], status, "gender", predicted, tool="ngs-bits SampleGender", version=versions.get("ngs-bits"),
                             source=entry["path"].name, expected=expected, detail=detail))
    return checks


def _table_lines(path: Path) -> list[list[str]]:
    return [line.rstrip("\n").split("\t") for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]


def _gatk(tools: dict, samples: set, defaults: dict, versions: dict) -> list[dict]:
    """GATK CalculateContamination <sample>_contamination.contamination.table: header 'sample
    contamination error' and one data line (real file of /data/runs/raredisease-qc-test,
    2026-12-06). The sample is read from the 'sample' column; the value by column name."""
    checks = []
    for entry in tools.get("gatk_contamination", []):
        lines = _table_lines(entry["path"])
        header = lines[0] if lines else []
        data = dict(zip(header, lines[1])) if len(lines) > 1 else {}
        s = data.get("sample") or entry.get("sample")
        if s not in samples:
            continue
        value = _number(data.get("contamination"))
        checks.append(_check("contamination", [s], threshold_status(value, maximum=defaults["contamination_max"]) if value is not None else "not_assessed",
                             "contamination", value, tool="GATK CalculateContamination", version=versions.get("gatk4"), source=entry["path"].name,
                             detail=None if value is not None else "no contamination value in the table"))
    return checks


def _verifybamid(tools: dict, samples: set, defaults: dict, versions: dict) -> list[dict]:
    """VerifyBamID2 <sample>.selfSM: FREEMIX is the contamination estimate (meta.yml of the
    nf-core verifybamid2 module). No real selfSM has been read here: the column is found by name
    in the header line, never by position."""
    checks = []
    for entry in tools.get("verifybamid_selfsm", []):
        s = entry.get("sample")
        if s not in samples:
            continue
        lines = _table_lines(entry["path"])
        header = [h.lstrip("#") for h in lines[0]] if lines else []
        value = None
        if "FREEMIX" in header and len(lines) > 1 and len(lines[1]) > header.index("FREEMIX"):
            value = _number(lines[1][header.index("FREEMIX")])
        checks.append(_check("contamination", [s], threshold_status(value, maximum=defaults["contamination_max"]) if value is not None else "not_assessed",
                             "FREEMIX", value, tool="VerifyBamID2", version=versions.get("verifybamid2"), source=entry["path"].name,
                             detail=None if value is not None else "no FREEMIX value in the file"))
    return checks


def _coverage(tools: dict, samples: set, defaults: dict, versions: dict) -> list[dict]:
    """mosdepth <sample>_mosdepth.mosdepth.summary.txt: columns chrom, length, bases, mean, min,
    max; the 'total' row is the whole (step 0.5 run)."""
    checks = []
    for entry in tools.get("mosdepth_summary", []):
        s = entry.get("sample")
        if s not in samples:
            continue
        rows = {row.get("chrom"): row for row in _read_csv(entry["path"], delimiter="\t")}
        value = _number(rows.get("total", {}).get("mean"))
        checks.append(_check("coverage", [s], threshold_status(value, minimum=defaults["coverage_min_mean"]) if value is not None else "not_assessed",
                             "mean", value, tool="mosdepth", version=versions.get("mosdepth"), source=entry["path"].name, region="total",
                             detail=None if value is not None else "no 'total' row with a mean"))
    return checks


def qc_document(tools: dict, *, case_id: str, pedigree: list[dict], defaults: dict, versions: dict, producer_version: str,
                estimate_checks: list[dict] | None = None, genome_build: str = "GRCh38") -> dict:
    """The qc/0.9 document. ``tools`` is the inventory's tool_outputs; ``estimate_checks`` are
    the VCF estimates, used only for a sample or pair that no tool output covers."""
    samples = sorted(p["individual_id"] for p in pedigree)
    sample_set = set(samples)
    checks = _peddy(tools, pedigree, defaults, versions) + _ngsbits(tools, pedigree, versions)
    checks += _gatk(tools, sample_set, defaults, versions) + _verifybamid(tools, sample_set, defaults, versions)
    checks += _coverage(tools, sample_set, defaults, versions)

    def covered(kind: str, ids) -> bool:
        if kind == "relatedness":
            return any(c["check"] == "relatedness" and frozenset(c["sample_ids"]) == frozenset(ids) for c in checks if "estimate" not in c["tool"])
        return any(c["check"] == kind and ids[0] in c["sample_ids"] for c in checks if "estimate" not in c["tool"])

    tool_pairs = {frozenset(c["sample_ids"]) for c in checks if c["check"] == "relatedness"}
    for est in estimate_checks or []:
        if est["check"] in ("sex", "relatedness") and not covered(est["check"], est["sample_ids"]):
            checks.append(est)
        elif est["check"] == "other":
            # The Mendelian check speaks for a trio's relationships: kept when no tool output
            # covers the child's pairs with its parents.
            child, father, mother = est["sample_ids"]
            if frozenset((child, father)) not in tool_pairs and frozenset((child, mother)) not in tool_pairs:
                checks.append(est)
    for s in samples:
        if not any(c["check"] == "sex" and s in c["sample_ids"] for c in checks):
            checks.append(_missing("sex", [s], "no sex check: no peddy sex_check or ngs-bits output names the sample, and no VCF estimate was made", producer_version))
        if not any(c["check"] == "contamination" and s in c["sample_ids"] for c in checks):
            checks.append(_missing("contamination", [s], "no contamination estimate given (GATK CalculateContamination table or VerifyBamID2 selfSM); "
                                   "this skill does not estimate contamination", producer_version))
        if not any(c["check"] == "coverage" and s in c["sample_ids"] for c in checks):
            checks.append(_missing("coverage", [s], "no mosdepth summary for the sample", producer_version))
    for i, a in enumerate(samples):
        for b in samples[i + 1:]:
            if not any(c["check"] == "relatedness" and frozenset(c["sample_ids"]) == frozenset((a, b)) for c in checks):
                checks.append(_missing("relatedness", [a, b], "no relatedness output for this pair (no peddy ped_check row) and no VCF estimate", producer_version))
    return {"contract": "qc/0.9", "case_id": case_id, "genome_build": genome_build, "samples": samples, "overall_status": overall_status(checks, samples),
            "checks": checks, "producer": {"skill": PRODUCER, "version": producer_version}}
