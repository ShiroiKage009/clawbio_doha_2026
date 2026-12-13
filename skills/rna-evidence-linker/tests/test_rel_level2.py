"""The level-2 generator (validation/rel_level2.py) builds what VALIDATION.md says and its
expected outcomes agree with the skill, on a small draw. The full run and the parts that
read real output are recorded in VALIDATION.md; real output is never read here."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

SKILL_DIR = Path(__file__).resolve().parent.parent
SCRIPT = SKILL_DIR / "validation" / "rel_level2.py"

# The scenarios VALIDATION.md lists. Accepted set: the three rule cases of PLAN.md 9.2 row
# 9 as the decision of 13 December 2026 leaves them (the first split by the kind of variant
# the outlier fits), and controls. Hand-written set: the 14 scenarios that validated 0.1.1.
ACCEPTED = {
    "fit-expression", "fit-expression-splice-candidate", "predicted-no-outlier", "not-expressed", "control-no-reference", "control-wrong-direction",
    "control-missense-call", "control-no-effect-size", "control-not-in-table", "control-relative-only", "control-other-identifier",
}
HAND = {
    "fit-splicing", "fit-expression", "covered-predicted", "not-expressed", "control-position-only", "control-inside-junction",
    "control-no-reference", "control-not-candidate", "control-under-covered", "control-far-junction", "control-junction-no-reads",
    "control-long-junction", "control-long-called-missense", "control-same-junction-other-gene",
}


@pytest.mark.slow
@pytest.mark.parametrize("seed", [20261206, 7])
def test_synthetic_sets_pass_on_a_small_draw(tmp_path, seed):
    proc = subprocess.run([sys.executable, str(SCRIPT), "--output", str(tmp_path / "l2"), "--per-case", "3", "--seed", str(seed)],
                          capture_output=True, text=True, timeout=600)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-2000:]
    summary = json.loads((tmp_path / "l2" / "level2_summary.json").read_text())
    assert summary["result"] == "PASS"
    assert "drop_layout" not in summary and "skill8_table" not in summary

    accepted = summary["accepted_set"]
    assert {name.removeprefix("L2-") for name in accepted["per_scenario_pass_fail"]} == ACCEPTED
    assert all(counts == [3, 0] for counts in accepted["per_scenario_pass_fail"].values())
    assert accepted["mismatches"] == [] and accepted["two_runs_identical"] is True
    assert accepted["outlier_rows_not_read"] == {"splicing": {"rows": 0, "called": 0}, "allelic": {"rows": 0, "called": 0}}
    assert accepted["tags_of_counted_rows"] == ["rna_expression_outlier"]

    hand = summary["hand_written_set"]
    assert {name.removeprefix("L2-") for name in hand["per_scenario_pass_fail"]} == HAND
    assert all(counts == [3, 0] for counts in hand["per_scenario_pass_fail"].values())
    assert hand["same_rows_as_the_table_without_its_splicing_and_allelic_lines"] is True
    # every case holds three splicing distractors, and twelve of the fourteen scenarios one or two splicing lines of their own
    assert hand["rows_built_by_kind"]["splicing"] == hand["outlier_rows_not_read"]["splicing"]["rows"] >= 14 * 3 * 3
    assert hand["warned_of_rows_not_read"] is True

    for part in (accepted, hand):
        # 0.1.1 built two scenarios of the hand-written set to be evidence against; none may be now
        assert part["n_rows_against"] == 0
        assert part["not_assessable_rows_with_a_value"] == 0
        assert part["kinds_cited_or_looked_at"] == ["expression"]
        assert part["check_file_sources_again"] == []


def test_real_layout_needs_the_pipeline_schema(tmp_path):
    proc = subprocess.run([sys.executable, str(SCRIPT), "--output", str(tmp_path / "l2"), "--per-case", "1", "--drop-results", str(tmp_path / "none")],
                          capture_output=True, text=True, timeout=600)
    assert proc.returncode != 0
    assert "--drop-schema" in proc.stderr
