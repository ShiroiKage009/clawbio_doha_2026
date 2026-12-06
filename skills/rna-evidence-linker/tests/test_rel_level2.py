"""The level-2 generator (validation/rel_level2.py) builds what VALIDATION.md says and its
expected outcomes agree with the skill, on a small draw. The full run and the real-layout
part are recorded in VALIDATION.md; real output is never read here."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

SKILL_DIR = Path(__file__).resolve().parent.parent
SCRIPT = SKILL_DIR / "validation" / "rel_level2.py"

# The scenarios VALIDATION.md lists: the three rule cases of PLAN.md 9.2 row 9 (the first
# split by kind of outlier) and the controls the final review asked for.
SCENARIOS = {
    "fit-splicing", "fit-expression", "covered-predicted", "not-expressed", "control-position-only", "control-inside-junction",
    "control-no-reference", "control-not-candidate", "control-under-covered", "control-far-junction", "control-junction-no-reads",
    "control-long-junction", "control-long-called-missense", "control-same-junction-other-gene",
}


@pytest.mark.parametrize("seed", [20261206, 7])
def test_synthetic_set_passes_on_a_small_draw(tmp_path, seed):
    proc = subprocess.run([sys.executable, str(SCRIPT), "--output", str(tmp_path / "l2"), "--per-case", "3", "--seed", str(seed)],
                          capture_output=True, text=True, timeout=600)
    assert proc.returncode == 0, proc.stdout[-2000:] + proc.stderr[-2000:]
    summary = json.loads((tmp_path / "l2" / "level2_summary.json").read_text())
    assert summary["result"] == "PASS"
    assert {name.removeprefix("L2-") for name in summary["per_scenario_pass_fail"]} == SCENARIOS
    assert all(counts == [3, 0] for counts in summary["per_scenario_pass_fail"].values())
    assert summary["mismatches"] == [] and summary["two_runs_identical"] is True
    # two scenarios are built to be evidence against, and no other row may be
    assert summary["n_rows_against"] == 2 * 3
    assert summary["every_row_against_records_gene_and_junction_read_support"] is True
    assert summary["not_assessable_rows_with_a_value"] == 0
    assert "real_layout" not in summary


def test_real_layout_needs_the_pipeline_schema(tmp_path):
    proc = subprocess.run([sys.executable, str(SCRIPT), "--output", str(tmp_path / "l2"), "--per-case", "1", "--drop-results", str(tmp_path / "none")],
                          capture_output=True, text=True, timeout=600)
    assert proc.returncode != 0
    assert "--drop-schema" in proc.stderr
