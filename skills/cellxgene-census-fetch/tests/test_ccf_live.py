"""Live tests against the CZ CELLxGENE Census at the pinned release. They need the
network and the extra (uv sync --extra cellxgene-census-fetch; Python below 3.13)."""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest

pytestmark = [
    pytest.mark.network,
    pytest.mark.slow,
    pytest.mark.skipif(importlib.util.find_spec("cellxgene_census") is None, reason="needs cellxgene-census (uv sync --extra cellxgene-census-fetch; Python < 3.13)"),
]

SKILL_DIR = Path(__file__).resolve().parents[1]
RECORDED = SKILL_DIR / "recorded" / "census-2025-11-08"


def _load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def test_live_demo_query_matches_the_recorded_replay(tmp_path):
    """The demo query fetched live gives the same cells, genes and counts as its replay
    from the recorded capture (the release is fixed, so they must agree)."""
    ccf = _load("cellxgene_census_fetch")
    live, rec = tmp_path / "live", tmp_path / "rec"
    assert ccf.main(["--input", str(SKILL_DIR / "demo" / "query.json"), "--output", str(live)]) == 0
    assert ccf.main(["--demo", "--output", str(rec)]) == 0
    ml, mr = (json.loads((d / "atlas_slice.json").read_text(encoding="utf-8")) for d in (live, rec))
    assert ml["cell_counts"] == mr["cell_counts"]
    assert ml["n_cells"] == mr["n_cells"] and ml["n_genes"] == mr["n_genes"]
    rl, rr = (json.loads((d / "result.json").read_text(encoding="utf-8")) for d in (live, rec))
    assert rl["data"]["gene_summary"] == rr["data"]["gene_summary"]
    assert rl["summary"]["release_disagreements"] == []
