"""Tests of hpo_level2: precision and recall of the proband's observed and excluded terms,
apart, and of relatives' rows, against truth files of reports written from known terms
(PLAN.md 9.2, row 1)."""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parents[1]
LEVEL2 = SKILL_DIR / "examples" / "level2"
SLICE = SKILL_DIR / "demo" / "hp_slice.obo"


def _load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


l2 = _load("hpo_level2")


def test_perfect_predictions_score_one_and_none_scores_nothing_confident():
    truth = {("o", "HP:0000001"), ("o", "HP:0000002")}
    perfect = l2.prf(l2.Counts(tp=2, fp=0, fn=0))
    assert perfect == {"tp": 2, "fp": 0, "fn": 0, "precision": 1.0, "recall": 1.0, "f1": 1.0}
    empty = l2.prf(l2.Counts(tp=0, fp=0, fn=len(truth)))
    assert empty["precision"] is None and empty["recall"] == 0.0 and empty["f1"] is None
    nothing = l2.prf(l2.Counts(tp=0, fp=0, fn=0))
    assert nothing["precision"] is None and nothing["recall"] is None


@given(st.sets(st.integers(0, 20)), st.sets(st.integers(0, 20)), st.integers(0, 20))
def test_scores_are_bounded_and_a_correct_addition_never_lowers_recall(truth, predicted, extra):
    a = l2.prf(l2.compare(predicted, truth))
    for key in ("precision", "recall", "f1"):
        assert a[key] is None or 0.0 <= a[key] <= 1.0
    if extra in truth:
        b = l2.prf(l2.compare(predicted | {extra}, truth))
        assert a["recall"] is None or b["recall"] >= a["recall"]


def test_the_level2_set_is_well_formed():
    cases = sorted(p.stem for p in (LEVEL2 / "truth").glob("*.json"))
    assert cases == [f"L2-0{i}" for i in range(1, 9)]
    for case in cases:
        truth = json.loads((LEVEL2 / "truth" / f"{case}.json").read_text())
        assert (LEVEL2 / truth["report"]).is_file()
        assert truth["hpo_release"] == "2025-05-06"
        assert (LEVEL2 / "adversarial_proposals" / f"{case}.json").is_file()


def test_the_adversarial_set_is_scored_before_and_after_validation(tmp_path):
    """The hand-written proposals of examples/level2/adversarial_proposals carry one or more
    injected errors per report (see VALIDATION.md). Validation removes every false positive
    they hold and loses the terms whose only proposal was unusable (an obsolete identifier,
    a paraphrased quote, an ambiguous quote). Since 0.1.1 it also loses the four absent
    findings proposed observed (L2-01 microcephaly, L2-02 cleft palate, L2-03 seizures,
    L2-06 nystagmus, read from the committed proposals): they are rejected
    status_disagrees_with_context instead of being rewritten to excluded, so validated
    excluded is 9 - 4 = 5 found and 1 + 4 = 5 missed.

    Since 0.1.2 the subject is not rewritten either (round 3, item 6). Three relatives'
    findings proposed for the proband (L2-01 "His father has intellectual disability", L2-02
    "Her mother also has short stature", L2-06 "A maternal aunt developed ataxia", read from
    the committed proposals and truth) were moved to the relative and scored there; now they
    are rejected subject_disagrees_with_context with the relative as a suggestion. The fourth
    truth relative row, the L2-04 brother's ventricular septal defect, was already lost to
    ambiguous_quote. So validated relatives go from 3 found, 1 missed to 0 found, 4 missed."""
    result = l2.run_set(LEVEL2, LEVEL2 / "adversarial_proposals", tmp_path, hpo_obo=SLICE)
    raw, validated = result["raw"], result["validated"]
    assert (raw["observed"]["tp"], raw["observed"]["fp"], raw["observed"]["fn"]) == (17, 11, 1)
    assert (raw["excluded"]["tp"], raw["excluded"]["fp"], raw["excluded"]["fn"]) == (6, 1, 4)
    assert (raw["relatives"]["tp"], raw["relatives"]["fp"], raw["relatives"]["fn"]) == (1, 0, 3)
    assert (validated["observed"]["tp"], validated["observed"]["fp"], validated["observed"]["fn"]) == (17, 0, 1)
    assert (validated["excluded"]["tp"], validated["excluded"]["fp"], validated["excluded"]["fn"]) == (5, 0, 5)
    assert (validated["relatives"]["tp"], validated["relatives"]["fp"], validated["relatives"]["fn"]) == (0, 0, 4)
    assert (tmp_path / "level2.json").is_file() and (tmp_path / "level2.md").is_file()


def test_a_case_without_outputs_counts_every_truth_term_as_missed(tmp_path):
    case_dir = tmp_path / "runs" / "L2-01"
    case_dir.mkdir(parents=True)
    truth = json.loads((LEVEL2 / "truth" / "L2-01.json").read_text())
    counts = l2.score_case(truth, case_dir, mode="validated")
    assert counts["observed"].tp == 0 and counts["observed"].fn == len(truth["proband"]["observed"])


def test_the_level2_command_fails_when_a_case_run_fails(tmp_path):
    """Review finding 12: a case whose run errored was scored as all-missed and the command
    still exited 0."""
    proposals = tmp_path / "proposals"
    proposals.mkdir()
    for path in sorted((LEVEL2 / "adversarial_proposals").glob("*.json")):
        if path.stem != "L2-03":
            (proposals / path.name).write_bytes(path.read_bytes())
    code = l2.main(["--set", str(LEVEL2), "--proposals-dir", str(proposals), "--hpo-obo", str(SLICE), "--output", str(tmp_path / "out")])
    assert code == 1
    result = json.loads((tmp_path / "out" / "level2.json").read_text())
    assert result["failed_cases"] == ["L2-03"]


def test_the_level2_command_succeeds_when_every_case_runs(tmp_path):
    code = l2.main(["--set", str(LEVEL2), "--proposals-dir", str(LEVEL2 / "agent_proposals"), "--hpo-obo", str(SLICE), "--output", str(tmp_path / "out")])
    assert code == 0
    assert json.loads((tmp_path / "out" / "level2.json").read_text())["failed_cases"] == []


# ------------------------------------------------------------------ round 4 measurement (C1)


def _slice():
    ont = _load("hpo_ontology")
    return ont.load_obo(SLICE)


def test_a_descendant_on_the_same_quote_covers_its_truth_term():
    """hp.obo v2025-05-06: HP:0007359 Focal-onset seizure is_a HP:0001250 Seizure. The
    tolerant count credits a more specific accepted term on the truth's own words; an
    ancestor, or a descendant on other words, is not credited."""
    o = _slice()
    truth = [(("observed",), "HP:0001250", [(8, 22)])]
    assert l2.tolerant_compare([(("observed",), "HP:0007359", [(8, 22)])], truth, o) == l2.Counts(1, 0, 0)
    assert l2.tolerant_compare([(("observed",), "HP:0007359", [(30, 40)])], truth, o) == l2.Counts(0, 1, 1)
    assert l2.tolerant_compare([(("excluded",), "HP:0007359", [(8, 22)])], truth, o) == l2.Counts(0, 1, 1)
    truth_specific = [(("observed",), "HP:0007359", [(8, 22)])]
    assert l2.tolerant_compare([(("observed",), "HP:0001250", [(8, 22)])], truth_specific, o) == l2.Counts(0, 1, 1)
    # An exact identifier needs no quote.
    assert l2.tolerant_compare([(("observed",), "HP:0001250", [])], [(("observed",), "HP:0001250", [])], o) == l2.Counts(1, 0, 0)


@settings(deadline=None, max_examples=60)
@given(st.lists(st.sampled_from(["HP:0001250", "HP:0007359", "HP:0001252", "HP:0001290"]), max_size=4),
       st.lists(st.sampled_from(["HP:0001250", "HP:0007359", "HP:0001252", "HP:0001290"]), max_size=4))
def test_the_tolerant_count_never_scores_below_the_exact_one(pred_ids, truth_ids):
    o = _slice()
    pred = [(("observed",), i, [(0, 5)]) for i in set(pred_ids)]
    truth = [(("observed",), i, [(0, 5)]) for i in set(truth_ids)]
    exact = l2.compare(set(pred_ids), set(truth_ids))
    tol = l2.tolerant_compare(pred, truth, o)
    assert tol.tp >= exact.tp and tol.fn <= exact.fn and tol.fp <= exact.fp
    assert tol.tp + tol.fn == len(set(truth_ids))


def test_set_a_rejections_are_counted_by_reason_against_the_truth(tmp_path):
    """Hand-checked against examples/level2/truth and the 0.2.0 decisions on set A: of 17
    rejections, five name a truth term (subject, relative, status and identifier): L2-04
    HP:0001629 proposed with the label "Atrial septal defect" (the proband's ventricular
    septal defect, proposed correctly elsewhere); the L2-04 brother's ventricular septal
    defect (ambiguous_quote); L2-08 cleft palate excluded quoted with words the report does
    not hold (quote_not_found); and two subject_disagrees_with_context rows, L2-02 short
    stature and L2-06 ataxia, which the truth gives to both the proband and the relative:
    the rejected proposals quote the relative's sentence, and the proband's own term is
    proposed elsewhere. The count is by term, not by quote."""
    result = l2.run_set(LEVEL2, LEVEL2 / "adversarial_proposals", tmp_path, hpo_obo=SLICE)
    assert result["rejections"] == {
        "ambiguous_quote": {"in_truth": 1, "not_in_truth": 0},
        "label_mismatch": {"in_truth": 1, "not_in_truth": 0},
        "obsolete": {"in_truth": 0, "not_in_truth": 2},
        "quote_not_found": {"in_truth": 1, "not_in_truth": 0},
        "redundant_ancestor": {"in_truth": 0, "not_in_truth": 3},
        "status_disagrees_with_context": {"in_truth": 0, "not_in_truth": 4},
        "subject_disagrees_with_context": {"in_truth": 2, "not_in_truth": 2},
        "uncertain_negation": {"in_truth": 0, "not_in_truth": 1},
    }
    assert result["flags"] == {}
    # The set's truth carries no quotes, so the tolerant count equals the exact one.
    assert result["tolerant"]["validated"] == result["validated"]
    md = (tmp_path / "level2.md").read_text()
    assert "agreement with one annotator" in md
    assert "Descendant-tolerant" in md and "Rejections by reason" in md and "Flagged terms" in md


def test_flagged_terms_and_tolerant_counts_on_a_small_set(tmp_path):
    """Invented report. hp.obo v2025-05-06: HP:0007359 Focal-onset seizure is_a HP:0001250."""
    set_dir = tmp_path / "set"
    (set_dir / "reports").mkdir(parents=True)
    (set_dir / "truth").mkdir()
    text = "She has focal seizures. Hearing loss - none.\n"
    (set_dir / "reports" / "T1.txt").write_text(text, encoding="utf-8")
    truth = {
        "case_id": "T1", "report": "reports/T1.txt", "hpo_release": "2025-05-06",
        "proband": {
            "observed": [{"hpo_id": "HP:0001250", "hpo_label": "Seizure", "quote": "focal seizures"}],
            "excluded": [{"hpo_id": "HP:0000365", "hpo_label": "Hearing impairment", "quote": "Hearing loss - none"}],
        },
        "relatives": [],
    }
    (set_dir / "truth" / "T1.json").write_text(json.dumps(truth), encoding="utf-8")
    proposals = tmp_path / "proposals"
    proposals.mkdir()
    (proposals / "T1.json").write_text(json.dumps({"proposals_version": "1", "terms": [
        {"hpo_id": "HP:0007359", "hpo_label": "Focal-onset seizure", "status": "observed", "subject": "proband", "relative": None, "quote": "focal seizures"},
        {"hpo_id": "HP:0000365", "hpo_label": "Hearing impairment", "status": "excluded", "subject": "proband", "relative": None, "quote": "Hearing loss - none"},
    ]}), encoding="utf-8")
    result = l2.run_set(set_dir, proposals, tmp_path / "out", hpo_obo=SLICE)
    v, t = result["validated"], result["tolerant"]["validated"]
    assert (v["observed"]["tp"], v["observed"]["fp"], v["observed"]["fn"]) == (0, 1, 1)
    assert (t["observed"]["tp"], t["observed"]["fp"], t["observed"]["fn"]) == (1, 0, 0)
    assert (v["excluded"]["tp"], v["excluded"]["fp"], v["excluded"]["fn"]) == (1, 0, 0)
    assert result["flags"] == {"negation_unverified": {"in_truth": 1, "not_in_truth": 0}}
    assert result["rejections"] == {}


# ------------------------------------------------------------ held-out layout (0.3.0)
# The held-out and development sets under /data/scratch/hpo-heldout use another truth layout
# (their README, "Layout": truth/<case>.json holds {"case", "terms": [{"id", "label",
# "status", "who", "quote"}]}, reports/<case>.txt). hpo_level2 reads it directly, so no
# converted copy is needed. The set below is invented.


def _heldout_set(tmp_path: Path) -> tuple[Path, Path]:
    set_dir = tmp_path / "heldout"
    (set_dir / "reports").mkdir(parents=True)
    (set_dir / "truth").mkdir()
    text = "She has focal seizures. Hearing loss - none. Possible ataxia. ?hypotonia.\nFamily history: her mother has seizures.\n"
    (set_dir / "reports" / "X1.txt").write_text(text, encoding="utf-8")
    truth = {"case": "X1", "terms": [
        {"id": "HP:0001250", "label": "Seizure", "status": "observed", "who": "proband", "quote": "focal seizures"},
        {"id": "HP:0000365", "label": "Hearing impairment", "status": "excluded", "who": "proband", "quote": "Hearing loss - none"},
        {"id": "HP:0001251", "label": "Ataxia", "status": "uncertain", "who": "proband", "quote": "Possible ataxia"},
        {"id": "HP:0001252", "label": "Hypotonia", "status": "uncertain", "who": "proband", "quote": "?hypotonia"},
        {"id": "HP:0001250", "label": "Seizure", "status": "observed", "who": "Mother", "quote": "her mother has seizures"},
    ]}
    (set_dir / "truth" / "X1.json").write_text(json.dumps(truth), encoding="utf-8")
    proposals = tmp_path / "proposals"
    proposals.mkdir()

    def term(hpo_id, label, quote, status="observed", subject="proband", relative=None):
        return {"hpo_id": hpo_id, "hpo_label": label, "status": status, "subject": subject, "relative": relative, "quote": quote}

    (proposals / "X1.json").write_text(json.dumps({"proposals_version": "1", "terms": [
        term("HP:0007359", "Focal-onset seizure", "focal seizures"),
        term("HP:0000365", "Hearing impairment", "Hearing loss - none", "excluded"),
        term("HP:0001251", "Ataxia", "ataxia"),  # "Possible": rejected uncertain_negation
        term("HP:0001252", "Hypotonia", "hypotonia"),  # "?" is no cue the rules know: accepted
        term("HP:0001250", "Seizure", "her mother has seizures", subject="relative", relative="mother"),
    ]}), encoding="utf-8")
    return set_dir, proposals


def test_a_held_out_truth_file_is_read_without_conversion(tmp_path):
    set_dir, _ = _heldout_set(tmp_path)
    truth = l2.load_truth(set_dir / "truth" / "X1.json")
    assert (truth["case_id"], truth["report"]) == ("X1", "reports/X1.txt")
    assert [(t["hpo_id"], t["quote"]) for t in truth["proband"]["observed"]] == [("HP:0001250", "focal seizures")]
    assert [(t["hpo_id"], t["quote"]) for t in truth["proband"]["excluded"]] == [("HP:0000365", "Hearing loss - none")]
    assert [(t["relative"], t["hpo_id"], t["status"]) for t in truth["relatives"]] == [("Mother", "HP:0001250", "observed")]
    # Uncertain truth terms are kept apart, never in the expected set.
    assert [(t["subject"], t["relative"], t["hpo_id"]) for t in truth["uncertain"]] == [("proband", None, "HP:0001251"), ("proband", None, "HP:0001252")]


def test_the_bundled_layout_still_loads_and_has_no_uncertain_terms():
    truth = l2.load_truth(LEVEL2 / "truth" / "L2-01.json")
    assert truth["case_id"] == "L2-01" and truth["report"] == "reports/L2-01.txt"
    assert [t["hpo_id"] for t in truth["proband"]["excluded"]] == ["HP:0000252"] and truth["uncertain"] == []


def test_a_held_out_set_is_scored_and_accepted_uncertain_terms_get_their_own_line(tmp_path):
    """Counted by hand from the invented set: expected are Seizure observed, Hearing
    impairment excluded and the mother's Seizure; the two uncertain terms are in no expected
    set. A proposal that names an uncertain truth term is neither a true nor a false
    positive (v3 scoring plan, "Truth conversion"): it is in no table and is listed apart.
    Validated: Focal-onset seizure is accepted observed and is not the expected identifier
    (0 found, 1 false, 1 missed); Hypotonia, accepted too, names an uncertain term and is
    left out; the exclusion and the mother's row are found. Ataxia is rejected for
    "Possible": it is left out of the raw row and of the rejections table."""
    set_dir, proposals = _heldout_set(tmp_path)
    result = l2.run_set(set_dir, proposals, tmp_path / "out", hpo_obo=SLICE)
    v = result["validated"]
    assert (v["observed"]["tp"], v["observed"]["fp"], v["observed"]["fn"]) == (0, 1, 1)
    assert (v["excluded"]["tp"], v["excluded"]["fp"], v["excluded"]["fn"]) == (1, 0, 0)
    assert (v["relatives"]["tp"], v["relatives"]["fp"], v["relatives"]["fn"]) == (1, 0, 0)
    assert (result["raw"]["observed"]["tp"], result["raw"]["observed"]["fp"], result["raw"]["observed"]["fn"]) == (0, 1, 1)
    # Descendant-tolerant: Focal-onset seizure on the truth's own words covers Seizure.
    t = result["tolerant"]["validated"]["observed"]
    assert (t["tp"], t["fp"], t["fn"]) == (1, 0, 0)
    t = result["tolerant"]["raw"]["observed"]
    assert (t["tp"], t["fp"], t["fn"]) == (1, 0, 0)
    # The one flag is the exclusion ("- none" is no cue the rules know), a truth term.
    assert result["rejections"] == {} and result["flags"] == {"negation_unverified": {"in_truth": 1, "not_in_truth": 0}}
    u = result["uncertain"]
    assert (u["truth_terms"], u["matched_raw"], u["matched_validated"], u["matched_rejected"]) == (2, 2, 1, 1)
    assert [(r["case_id"], r["hpo_id"], r["status"]) for r in u["accepted"]] == [("X1", "HP:0001252", "observed")]
    md = (tmp_path / "out" / "level2.md").read_text()
    assert "Accepted terms that match an uncertain truth term: 1" in md
    assert "neither a true positive nor a false positive" in md and "also counts as a false positive" not in md


@pytest.mark.parametrize("dropped", [(), ("HP:0001251",), ("HP:0001252",), ("HP:0001251", "HP:0001252")])
def test_proposals_that_name_an_uncertain_truth_term_never_move_a_table(tmp_path, dropped):
    """With or without the proposals for the two uncertain terms, every count of every table
    is the same."""
    set_dir, proposals = _heldout_set(tmp_path)
    full = l2.run_set(set_dir, proposals, tmp_path / "full", hpo_obo=SLICE)
    doc = json.loads((proposals / "X1.json").read_text())
    doc["terms"] = [t for t in doc["terms"] if t["hpo_id"] not in dropped]
    fewer = tmp_path / "fewer"
    fewer.mkdir()
    (fewer / "X1.json").write_text(json.dumps(doc), encoding="utf-8")
    part = l2.run_set(set_dir, fewer, tmp_path / "part", hpo_obo=SLICE)
    for key in ("raw", "validated", "tolerant", "rejections", "flags"):
        assert part[key] == full[key], key
    assert part["uncertain"]["matched_raw"] == 2 - len(dropped)


def test_an_uncertain_term_is_matched_by_person_and_identifier_whatever_the_status(tmp_path):
    """Invented set: the mother's Seizure is uncertain. The mother's row, proposed excluded
    and flagged, is in no table; the same identifier for the proband is scored as usual."""
    set_dir = tmp_path / "set"
    (set_dir / "reports").mkdir(parents=True)
    (set_dir / "truth").mkdir()
    (set_dir / "reports" / "Y1.txt").write_text("She has seizures.\nFamily history: her mother may have had seizures.\n", encoding="utf-8")
    truth = {"case": "Y1", "terms": [
        {"id": "HP:0001250", "label": "Seizure", "status": "observed", "who": "proband", "quote": "seizures"},
        {"id": "HP:0001250", "label": "Seizure", "status": "uncertain", "who": "Mother", "quote": "may have had seizures"},
    ]}
    (set_dir / "truth" / "Y1.json").write_text(json.dumps(truth), encoding="utf-8")
    proposals = tmp_path / "proposals"
    proposals.mkdir()
    (proposals / "Y1.json").write_text(json.dumps({"proposals_version": "1", "terms": [
        {"hpo_id": "HP:0001250", "hpo_label": "Seizure", "status": "observed", "subject": "proband", "relative": None, "quote": "She has seizures"},
        {"hpo_id": "HP:0001250", "hpo_label": "Seizure", "status": "excluded", "subject": "relative", "relative": "mother", "quote": "had seizures"},
    ]}), encoding="utf-8")
    result = l2.run_set(set_dir, proposals, tmp_path / "out", hpo_obo=SLICE)
    for mode in ("raw", "validated"):
        assert (result[mode]["observed"]["tp"], result[mode]["observed"]["fp"], result[mode]["observed"]["fn"]) == (1, 0, 0)
        assert (result[mode]["relatives"]["tp"], result[mode]["relatives"]["fp"], result[mode]["relatives"]["fn"]) == (0, 0, 0)
        assert result[mode]["relatives"]["precision"] is None
        assert (result["tolerant"][mode]["relatives"]["tp"], result["tolerant"][mode]["relatives"]["fp"]) == (0, 0)
    u = result["uncertain"]
    assert (u["truth_terms"], u["matched_raw"], u["matched_validated"] + u["matched_rejected"]) == (1, 1, 1)
    assert result["flags"] == {} and result["rejections"] == {}


def test_set_a_reports_no_uncertain_truth_terms(tmp_path):
    result = l2.run_set(LEVEL2, LEVEL2 / "adversarial_proposals", tmp_path, hpo_obo=SLICE)
    assert result["uncertain"] == {"truth_terms": 0, "matched_raw": 0, "matched_validated": 0, "matched_rejected": 0, "accepted": []}
