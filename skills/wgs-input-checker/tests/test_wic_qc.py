"""Tests for wic_qc: checks read from the QC tool outputs given with the case, the VCF estimates
for the kinds no tool covers, and the overall status that qc/0.9 asks for."""

from __future__ import annotations

import json

import pytest
from hypothesis import given
from hypothesis import strategies as st

from wic_test_helpers import DEMO_PED, PEDDY_FIXTURES, QC_TEST_RESULTS, SMOKE_PED, SMOKE_RESULTS

SAMPLES = ["FATHER", "MOTHER", "PROBAND"]


def _check(kind, samples, status, metric="m", tool="t"):
    return {"check": kind, "sample_ids": list(samples), "status": status, "metric": metric, "value": None if status == "not_assessed" else 1,
            "expected": None, "region": None, "tool": tool, "tool_version": "1", "source_file": "f", "detail": "x" if status == "not_assessed" else None}


def _complete(status="pass"):
    checks = []
    for s in SAMPLES:
        for kind in ("sex", "contamination", "coverage"):
            checks.append(_check(kind, [s], status, metric=kind))
    for i, a in enumerate(SAMPLES):
        for b in SAMPLES[i + 1:]:
            checks.append(_check("relatedness", [a, b], status))
    return checks


def test_overall_status_rules(qc):
    assert qc.overall_status(_complete(), SAMPLES) == "pass"
    missing_sex = [c for c in _complete() if not (c["check"] == "sex" and c["sample_ids"] == ["MOTHER"])]
    assert qc.overall_status(missing_sex, SAMPLES) == "incomplete"
    not_assessed = _complete() + [_check("contamination", ["MOTHER"], "not_assessed", tool="other")]
    assert qc.overall_status(not_assessed, SAMPLES) == "incomplete"
    failed = _complete() + [_check("other", ["FATHER"], "fail", tool="other")]
    assert qc.overall_status(failed, SAMPLES) == "fail"
    no_pair = [c for c in _complete() if c["sample_ids"] != ["MOTHER", "PROBAND"]]
    assert qc.overall_status(no_pair, SAMPLES) == "incomplete"


statuses = st.sampled_from(["pass", "fail", "not_assessed"])


@given(st.lists(st.tuples(st.sampled_from(["sex", "contamination", "coverage", "other"]), st.sampled_from(SAMPLES), statuses), max_size=15), st.randoms())
def test_overall_status_is_order_free_and_a_failure_always_fails(qc, specs, rnd):
    checks = _complete() + [_check(k, [s], st_, metric=f"x{i}", tool="extra") for i, (k, s, st_) in enumerate(specs)]
    shuffled = list(checks)
    rnd.shuffle(shuffled)
    status = qc.overall_status(checks, SAMPLES)
    assert status == qc.overall_status(shuffled, SAMPLES)
    if any(c["status"] == "fail" for c in checks):
        assert status == "fail"
    assert qc.overall_status(checks + [_check("coverage", ["FATHER"], "fail", metric="added", tool="added")], SAMPLES) == "fail"


def _tools(demo_dir, peddy=True):
    tools = {
        "mosdepth_summary": [{"path": demo_dir / "qc_bam" / f"{s}_mosdepth.mosdepth.summary.txt", "sample": s} for s in SAMPLES],
        "gatk_contamination": [{"path": demo_dir / "contamination" / "gatk" / f"{s}_contamination.contamination.table", "sample": s} for s in SAMPLES],
    }
    if peddy:
        for kind, suffix in (("peddy_ped_check", "ped_check"), ("peddy_het_check", "het_check"), ("peddy_sex_check", "sex_check")):
            tools[kind] = [{"path": PEDDY_FIXTURES / f"democase.{suffix}.csv", "case": "democase"}]
    return tools


VERSIONS = {"peddy": "0.4.8", "mosdepth": "0.3.11", "gatk4": "4.6.2.0"}


def _doc(qc, defaults, tools, ped=DEMO_PED, estimate_checks=None):
    return qc.qc_document(tools, case_id="democase", pedigree=ped, defaults=defaults, versions=VERSIONS, producer_version="0.1.0",
                          estimate_checks=estimate_checks)


def test_tool_outputs_follow_their_verdicts_against_the_given_pedigree(qc, defaults, cio, demo_dir, tmp_path):
    doc = _doc(qc, defaults, _tools(demo_dir))
    assert cio.validate(doc, cio.load_schema("qc")) == []
    by = {(c["check"], tuple(c["sample_ids"]), c["metric"]): c for c in doc["checks"]}
    # peddy's predicted_parents against the pedigree this skill was given (peddy 0.4.8 peddy.py 1016-1017).
    parent = by[("relatedness", ("PROBAND", "MOTHER"), "predicted_parents")]
    assert (parent["status"], parent["value"], parent["expected"]) == ("pass", True, True)
    assert by[("relatedness", ("MOTHER", "FATHER"), "predicted_parents")]["expected"] is False
    assert by[("relatedness", ("PROBAND", "MOTHER"), "sample_duplication_error")]["status"] == "pass"
    sex = by[("sex", ("MOTHER",), "predicted_sex")]
    assert (sex["status"], sex["value"], sex["expected"]) == ("pass", "female", "female")
    cov = by[("coverage", ("PROBAND",), "mean")]
    assert (cov["status"], cov["value"], cov["region"]) == ("pass", 43.25, "total")
    cont = by[("contamination", ("MOTHER",), "contamination")]
    assert (cont["status"], cont["value"], cont["tool"]) == ("pass", 0.0031, "GATK CalculateContamination")
    # peddy's depth_outlier True is its own verdict: a failed 'other' check.
    assert by[("other", ("FATHER",), "depth_outlier")]["status"] == "fail"
    assert doc["overall_status"] == "fail"


def test_a_pedigree_that_differs_from_peddys_is_judged_against_the_given_one(qc, defaults, demo_dir):
    """peddy ran with the true pedigree; the given pedigree makes MOTHER and FATHER parent and child.
    peddy predicted no parent relation for that pair, so the check fails although peddy's own
    parent_error column says False."""
    ped = [dict(p) for p in DEMO_PED]
    for p in ped:
        if p["individual_id"] == "FATHER":
            p.update(maternal_id="MOTHER")
    doc = _doc(qc, defaults, _tools(demo_dir), ped=ped)
    by = {(c["check"], tuple(c["sample_ids"]), c["metric"]): c for c in doc["checks"]}
    assert by[("relatedness", ("MOTHER", "FATHER"), "predicted_parents")]["status"] == "fail"


def test_without_tool_or_estimate_every_kind_is_not_assessed(qc, defaults):
    doc = _doc(qc, defaults, {})
    for kind in ("sex", "contamination", "coverage"):
        found = [c for c in doc["checks"] if c["check"] == kind]
        assert sorted(c["sample_ids"][0] for c in found) == SAMPLES
        assert all(c["status"] == "not_assessed" and c["detail"] for c in found)
    assert len([c for c in doc["checks"] if c["check"] == "relatedness"]) == 3
    assert doc["overall_status"] == "incomplete"


def test_estimates_fill_only_the_kinds_no_tool_covers(qc, defaults, demo_dir):
    est = [_check("sex", ["MOTHER"], "pass", metric="het_ratio", tool="wgs-input-checker VCF estimate"),
           _check("relatedness", ["MOTHER", "PROBAND"], "pass", metric="ibs0_fraction", tool="wgs-input-checker VCF estimate"),
           _check("other", ["PROBAND", "FATHER", "MOTHER"], "pass", metric="mendelian_error_rate", tool="wgs-input-checker VCF estimate")]
    with_peddy = _doc(qc, defaults, _tools(demo_dir), estimate_checks=est)
    assert not any("estimate" in c["tool"] for c in with_peddy["checks"])
    without = _doc(qc, defaults, _tools(demo_dir, peddy=False), estimate_checks=est)
    estimated = [c for c in without["checks"] if "estimate" in c["tool"]]
    assert sorted(c["check"] for c in estimated) == ["other", "relatedness", "sex"]
    # Contamination is never estimated: without a tool output it stays not_assessed.
    assert all(c["tool"] == "GATK CalculateContamination" for c in without["checks"] if c["check"] == "contamination")


def test_contamination_without_a_tool_is_not_assessed(qc, defaults, demo_dir):
    tools = _tools(demo_dir, peddy=False)
    del tools["gatk_contamination"]
    doc = _doc(qc, defaults, tools)
    cont = [c for c in doc["checks"] if c["check"] == "contamination"]
    assert len(cont) == 3 and all(c["status"] == "not_assessed" for c in cont)


@pytest.mark.parametrize("cell, status", [("False", "pass"), ("True", "fail"), ("", "not_assessed"), ("maybe", "not_assessed")])
def test_peddy_verdict_cells(qc, cell, status):
    """peddy writes its verdict columns as True or False (pandas to_csv); anything else is no verdict."""
    assert qc.verdict_status(cell) == status


@pytest.mark.parametrize("value, maximum, status", [(0.01, 0.02, "pass"), (0.02, 0.02, "pass"), (0.021, 0.02, "fail"), (float("nan"), 0.02, "not_assessed")])
def test_contamination_threshold(qc, value, maximum, status):
    assert qc.threshold_status(value, maximum=maximum) == status


@pytest.mark.parametrize("value, minimum, status", [(30.0, 20.0, "pass"), (20.0, 20.0, "pass"), (19.99, 20.0, "fail"), (float("inf"), 20.0, "not_assessed")])
def test_coverage_threshold(qc, value, minimum, status):
    assert qc.threshold_status(value, minimum=minimum) == status


def test_qc_document_round_trips_through_json(qc, defaults, demo_dir, cio, tmp_path):
    doc = _doc(qc, defaults, _tools(demo_dir))
    path = tmp_path / "qc.json"
    path.write_text(json.dumps(doc))
    ped = tmp_path / "family.ped"
    ped.write_text("".join("\t".join(p[k] for k in ("family_id", "individual_id", "paternal_id", "maternal_id", "sex", "phenotype")) + "\n" for p in DEMO_PED))
    assert cio.check_qc(path, ped) == []


@pytest.mark.integration
@pytest.mark.skipif(not SMOKE_RESULTS.is_dir(), reason="needs the step 0.5 smoke run outside the repository")
def test_known_answer_smoke_run_qc(qc, defaults):
    """Known answer from the real test-profile run, /data/runs/smoke-raredisease/results
    (2026-12-06): peddy ped_check.csv gives predicted_parents False for ACC13778A1-ACC13778A3 (a
    parent pair in the PED, so parent_error True) and sample_duplication_error True for
    ACC13778A1-ACC13778A2 (read with head; contracts/README.md: 'peddy flags one parent pair and one
    duplication'); mosdepth total mean 43.25 for the proband."""
    case = "amusingmarmoset"
    tools = {"peddy_ped_check": [{"path": SMOKE_RESULTS / "peddy" / f"{case}.ped_check.csv", "case": case}],
             "mosdepth_summary": [{"path": SMOKE_RESULTS / "qc_bam" / f"{s}_mosdepth.mosdepth.summary.txt", "sample": s} for s in ("ACC13778A1", "ACC13778A2", "ACC13778A3")]}
    doc = qc.qc_document(tools, case_id=case, pedigree=SMOKE_PED, defaults=defaults, versions={}, producer_version="0.1.0")
    by = {(c["check"], tuple(c["sample_ids"]), c["metric"]): c for c in doc["checks"]}
    assert by[("relatedness", ("ACC13778A1", "ACC13778A3"), "predicted_parents")]["status"] == "fail"
    assert by[("relatedness", ("ACC13778A1", "ACC13778A2"), "sample_duplication_error")]["status"] == "fail"
    assert by[("relatedness", ("ACC13778A2", "ACC13778A3"), "predicted_parents")]["status"] == "pass"
    assert by[("coverage", ("ACC13778A1",), "mean")]["value"] == 43.25
    assert doc["overall_status"] == "fail"


@pytest.mark.integration
@pytest.mark.skipif(not (QC_TEST_RESULTS / "contamination" / "gatk").is_dir(), reason="needs the stopped skill-2 QC run outside the repository")
def test_known_answer_gatk_contamination_table(qc, defaults):
    """Known answer: /data/runs/raredisease-qc-test/results/contamination/gatk/ACC13778A1_contamination.contamination.table
    (GATK 4.6.2.0 CalculateContamination, 2026-12-06) holds 'sample contamination error' and
    'ACC13778A1 0.0 4.76837158203125E-7'."""
    path = QC_TEST_RESULTS / "contamination" / "gatk" / "ACC13778A1_contamination.contamination.table"
    tools = {"gatk_contamination": [{"path": path, "sample": "ACC13778A1"}]}
    doc = qc.qc_document(tools, case_id="amusingmarmoset", pedigree=SMOKE_PED, defaults=defaults, versions={}, producer_version="0.1.0")
    [check] = [c for c in doc["checks"] if c["check"] == "contamination" and c["sample_ids"] == ["ACC13778A1"]]
    assert (check["metric"], check["value"], check["status"]) == ("contamination", 0.0, "pass")
