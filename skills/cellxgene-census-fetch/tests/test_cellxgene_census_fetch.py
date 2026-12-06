"""End-to-end tests of cellxgene_census_fetch.py on the recorded capture: the demo, the
manifest contract, empty and failed queries, order independence, determinism, the size
guard and the reproducibility bundle. No network."""

from __future__ import annotations

import hashlib
import importlib.util
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import anndata as ad
import pytest
from hypothesis import HealthCheck, given, settings
from hypothesis import strategies as st
from inline_snapshot import snapshot

SKILL_DIR = Path(__file__).resolve().parents[1]
SCRIPT = SKILL_DIR / "cellxgene_census_fetch.py"
RECORDED = SKILL_DIR / "recorded" / "census-2025-11-08"
DEMO_QUERY = SKILL_DIR / "demo" / "query.json"


def _load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


ccf = _load("cellxgene_census_fetch")
cio = _load("ccf_contract_io")


def _capture() -> dict:
    return json.loads((RECORDED / "capture.json").read_text(encoding="utf-8"))


def _run(args: list[str], cwd: Path | None = None) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(SCRIPT), *args], capture_output=True, text=True, cwd=cwd, timeout=600)


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _write_query(path: Path, query: dict) -> Path:
    path.write_text(json.dumps(query), encoding="utf-8")
    return path


# ---------------------------------------------------------------- demo


def test_demo_writes_a_valid_slice_and_manifest(tmp_path):
    out = tmp_path / "out"
    proc = _run(["--demo", "--output", str(out)], cwd=tmp_path)
    assert proc.returncode == 0, proc.stderr
    manifest_path = out / "atlas_slice.json"
    assert cio.check_atlas_slice(manifest_path, SKILL_DIR / "schemas") == []
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert manifest["contract"] == "atlas-slice/1.0"
    assert manifest["source"]["release"] == "2025-11-08"
    assert manifest["source"]["schema_version"] == "2.4.0"
    adata = ad.read_h5ad(out / manifest["file"]["path"])
    assert adata.n_obs == manifest["n_cells"] > 0
    assert adata.n_vars == manifest["n_genes"]
    for column in manifest["obs_columns"].values():
        assert column in adata.obs.columns
    for column in manifest["var_columns"].values():
        assert column in adata.var.columns
    by_type = adata.obs[manifest["obs_columns"]["cell_type_id"]].value_counts().to_dict()
    for row in manifest["cell_counts"]:
        assert by_type.get(row["cell_type_id"], 0) == row["n_cells"]
    assert [r["cell_type_id"] for r in manifest["cell_counts"]] == [t["id"] for t in manifest["query"]["cell_types"]]
    for name in ("report.md", "result.json", "reproducibility/commands.sh", "reproducibility/environment.yml", "reproducibility/checksums.sha256"):
        assert (out / name).is_file(), name
    result = json.loads((out / "result.json").read_text(encoding="utf-8"))
    assert result["summary"]["status"] == "slice"
    assert result["summary"]["source_kind"] == "recorded"
    assert result["summary"]["release_disagreements"] == []
    report = (out / "report.md").read_text(encoding="utf-8")
    assert "not a medical device" in report
    assert "2025-11-08" in report


def test_demo_asks_for_a_cell_type_absent_from_the_release_and_counts_it_zero(tmp_path):
    """The demo query includes brown adipocyte (CL:0000449), which the release's human
    summary_cell_counts does not list (it is listed for Mus musculus): zero cells, not an error."""
    out = tmp_path / "out"
    assert _run(["--demo", "--output", str(out)]).returncode == 0
    manifest = json.loads((out / "atlas_slice.json").read_text(encoding="utf-8"))
    counts = {r["cell_type_id"]: r["n_cells"] for r in manifest["cell_counts"]}
    assert counts["CL:0000449"] == 0
    result = json.loads((out / "result.json").read_text(encoding="utf-8"))
    absent = [g for g in result["data"]["gene_summary"] if g["cell_type_id"] == "CL:0000449"]
    assert absent and all(g["status"] == "not_assessable" and g["reason"] == "no_cells" for g in absent)


def test_report_states_the_cc_by_4_licence_and_attribution(tmp_path):
    """Census data are CC BY 4.0 (AWS Open Data registry entry biohub-cellxgene-census.yaml,
    'License: CC-BY 4.0'; cellxgene-census README; Discover Data Submission Policy: 'without
    restriction beyond providing attribution to the original data contributor(s)'; read
    2026-12-06). The report and result.json say so and ask for attribution."""
    out = tmp_path / "out"
    assert _run(["--demo", "--output", str(out)]).returncode == 0
    report = (out / "report.md").read_text(encoding="utf-8")
    licence = json.loads((out / "result.json").read_text(encoding="utf-8"))["data"]["licence"]
    for text in (report, licence):
        assert "CC BY 4.0" in text
        assert "https://creativecommons.org/licenses/by/4.0/" in text
        assert "attribution" in text
        assert "names a licence" not in text


def test_demo_writes_nothing_outside_output(tmp_path):
    before = sorted(p.relative_to(SKILL_DIR) for p in SKILL_DIR.rglob("*") if "__pycache__" not in p.parts and ".hypothesis" not in p.parts)
    out = tmp_path / "out"
    assert _run(["--demo", "--output", str(out)], cwd=tmp_path).returncode == 0
    after = sorted(p.relative_to(SKILL_DIR) for p in SKILL_DIR.rglob("*") if "__pycache__" not in p.parts and ".hypothesis" not in p.parts)
    assert before == after
    assert sorted(p.name for p in tmp_path.iterdir()) == ["out"]


def test_outputs_hold_no_absolute_input_path(tmp_path):
    out = tmp_path / "out"
    query = _write_query(tmp_path / "my_query.json", json.loads(DEMO_QUERY.read_text(encoding="utf-8")))
    assert _run(["--input", str(query), "--recorded", str(RECORDED), "--output", str(out)]).returncode == 0
    for name in ("report.md", "result.json", "atlas_slice.json"):
        text = (out / name).read_text(encoding="utf-8")
        assert str(tmp_path) not in text, name
        assert str(SKILL_DIR) not in text, name


def test_demo_twice_gives_identical_files(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    assert _run(["--demo", "--output", str(a)]).returncode == 0
    assert _run(["--demo", "--output", str(b)]).returncode == 0
    for name in ("atlas_slice.h5ad", "atlas_slice.json"):
        assert _sha(a / name) == _sha(b / name), name


def test_reproducibility_checksums_verify(tmp_path):
    out = tmp_path / "out"
    assert _run(["--demo", "--output", str(out)]).returncode == 0
    proc = subprocess.run(["sha256sum", "-c", "reproducibility/checksums.sha256"], cwd=out, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    commands = (out / "reproducibility" / "commands.sh").read_text(encoding="utf-8")
    assert "cellxgene_census_fetch.py" in commands and "--demo" in commands


# ---------------------------------------------------------------- recorded replay


def test_tissue_filter_narrows_the_slice(tmp_path):
    cap = _capture()
    ct = cap["covered"]["cell_types"][0]
    obs = ad.read_h5ad(RECORDED / "slice.h5ad").obs
    tissue = sorted(obs.loc[obs["cell_type_ontology_term_id"] == ct, "tissue_general_ontology_term_id"].unique())[0]
    query = _write_query(tmp_path / "q.json", {"cell_types": [ct], "tissues": [tissue], "genes": cap["covered"]["genes"][:2], "primary_only": False})
    out = tmp_path / "out"
    assert _run(["--input", str(query), "--recorded", str(RECORDED), "--output", str(out)]).returncode == 0
    adata = ad.read_h5ad(out / "atlas_slice.h5ad")
    assert set(adata.obs["tissue_general_ontology_term_id"]) == {tissue}
    expected = int(((obs["cell_type_ontology_term_id"] == ct) & (obs["tissue_general_ontology_term_id"] == tissue)).sum())
    assert adata.n_obs == expected
    manifest = json.loads((out / "atlas_slice.json").read_text(encoding="utf-8"))
    assert manifest["query"]["tissues"][0]["id"] == tissue
    assert manifest["query"]["tissues"][0]["label"] != tissue, "the label comes from the release summary"


def test_recorded_replay_refuses_what_the_capture_does_not_cover(tmp_path):
    cap = _capture()
    query = _write_query(tmp_path / "q.json", {"cell_types": [cap["covered"]["cell_types"][0]], "genes": ["ENSG00000000001"]})
    proc = _run(["--input", str(query), "--recorded", str(RECORDED), "--output", str(tmp_path / "out")])
    assert proc.returncode == 2
    assert "does not cover" in proc.stderr
    big = max(cap["release"]["cell_types"].items(), key=lambda kv: kv[1]["total_cell_count"])[0]
    query = _write_query(tmp_path / "q2.json", {"cell_types": [big], "genes": cap["covered"]["genes"][:1]})
    proc = _run(["--input", str(query), "--recorded", str(RECORDED), "--output", str(tmp_path / "out2")])
    assert proc.returncode == 2 and "does not cover" in proc.stderr
    query = _write_query(tmp_path / "q3.json", {"cell_types": [cap["covered"]["cell_types"][0]], "genes": None})
    proc = _run(["--input", str(query), "--recorded", str(RECORDED), "--output", str(tmp_path / "out3")])
    assert proc.returncode == 2 and "does not cover" in proc.stderr


def test_recorded_replay_refuses_another_release(tmp_path):
    config = _write_query(tmp_path / "c.json", {"census_version": "2025-01-30"})
    proc = _run(["--demo", "--config", str(config), "--output", str(tmp_path / "out")])
    assert proc.returncode == 2
    assert "2025-01-30" in proc.stderr and "2025-11-08" in proc.stderr


def test_empty_match_writes_an_empty_slice_with_a_reason(tmp_path):
    """Only cell types the release does not list for Homo sapiens: n_cells 0, which the
    contract tells a reader to treat as not assessable; status 'empty' with a reason."""
    cap = _capture()
    query = _write_query(tmp_path / "q.json", {"cell_types": [{"id": "CL:0000449", "label": "brown adipocyte"}], "genes": cap["covered"]["genes"][:2]})
    out = tmp_path / "out"
    proc = _run(["--input", str(query), "--recorded", str(RECORDED), "--output", str(out)])
    assert proc.returncode == 0, proc.stderr
    manifest = json.loads((out / "atlas_slice.json").read_text(encoding="utf-8"))
    assert manifest["n_cells"] == 0
    assert cio.check_atlas_slice(out / "atlas_slice.json", SKILL_DIR / "schemas") == []
    assert ad.read_h5ad(out / "atlas_slice.h5ad").n_obs == 0
    result = json.loads((out / "result.json").read_text(encoding="utf-8"))
    assert result["summary"]["status"] == "empty"
    assert result["summary"]["assessable"] is False
    assert result["summary"]["reason"]
    assert all(g["status"] == "not_assessable" for g in result["data"]["gene_summary"])


def test_failed_fetch_is_not_assessable_with_a_reason_and_no_manifest(tmp_path, monkeypatch):
    def boom(*_args, **_kwargs):
        raise ccf.sources.FetchError("the Census could not be opened: connection refused")

    monkeypatch.setattr(ccf.sources, "fetch_live", boom)
    query = _write_query(tmp_path / "q.json", json.loads(DEMO_QUERY.read_text(encoding="utf-8")))
    out = tmp_path / "out"
    code = ccf.main(["--input", str(query), "--output", str(out)])
    assert code == 1
    assert not (out / "atlas_slice.json").exists()
    result = json.loads((out / "result.json").read_text(encoding="utf-8"))
    assert result["summary"]["status"] == "failed"
    assert result["summary"]["assessable"] is False
    assert "connection refused" in result["summary"]["reason"]
    assert "not assessable" in (out / "report.md").read_text(encoding="utf-8")


def test_live_without_the_extra_fails_cleanly(tmp_path, monkeypatch):
    monkeypatch.setitem(sys.modules, "cellxgene_census", None)
    query = _write_query(tmp_path / "q.json", json.loads(DEMO_QUERY.read_text(encoding="utf-8")))
    out = tmp_path / "out"
    assert ccf.main(["--input", str(query), "--output", str(out)]) == 1
    result = json.loads((out / "result.json").read_text(encoding="utf-8"))
    assert "cellxgene-census-fetch" in result["summary"]["reason"]


def test_size_guard_refuses_before_reading_the_matrix(tmp_path):
    config = _write_query(tmp_path / "c.json", {"max_cells": 5})
    out = tmp_path / "out"
    proc = _run(["--demo", "--config", str(config), "--output", str(out)])
    assert proc.returncode == 2
    assert "--allow-large" in proc.stderr
    assert not (out / "atlas_slice.h5ad").exists()
    proc = _run(["--demo", "--config", str(config), "--allow-large", "--output", str(tmp_path / "out2")])
    assert proc.returncode == 0, proc.stderr


def test_estimate_only_writes_no_slice(tmp_path):
    out = tmp_path / "out"
    proc = _run(["--demo", "--estimate-only", "--output", str(out)])
    assert proc.returncode == 0, proc.stderr
    assert not (out / "atlas_slice.h5ad").exists() and not (out / "atlas_slice.json").exists()
    result = json.loads((out / "result.json").read_text(encoding="utf-8"))
    assert result["summary"]["status"] == "estimate"
    assert result["summary"]["estimate"]["cells"] >= 0


def test_estimate_only_above_the_limit_reports_instead_of_refusing(tmp_path):
    """Found live (2026-12-06): an estimate of T cell (1,330,245 primary cells) was refused by
    the size guard, so the cost could not be read before deciding. --estimate-only fetches
    nothing; it reports the estimate and that it exceeds the limit."""
    config = _write_query(tmp_path / "c.json", {"max_cells": 5})
    out = tmp_path / "out"
    proc = _run(["--demo", "--estimate-only", "--config", str(config), "--output", str(out)])
    assert proc.returncode == 0, proc.stderr
    est = json.loads((out / "result.json").read_text(encoding="utf-8"))["summary"]["estimate"]
    assert est["exceeds_limit"] is True and est["limit_cells"] == 5
    assert "--allow-large" in (out / "report.md").read_text(encoding="utf-8")


def test_estimate_counts_cell_metadata_bytes():
    """A one-gene slice of many cells is dominated by the cell metadata, not the matrix."""
    sources = ccf.sources
    cfg = ccf.load_defaults(None)
    query = ccf.cq.normalise_query({"cell_types": ["CL:0000001"], "genes": ["ENSG00000000001"], "primary_only": False}, cfg)
    release = {"cell_types": {"CL:0000001": {"label": "x", "total_cell_count": 1000, "unique_cell_count": 1000}}, "n_var": 10}
    est = sources.size_check(query, release, cfg, allow_large=True)
    assert est["bytes"] >= 1000 * cfg["estimate_bytes_per_cell_obs"]


def test_bad_query_exits_2(tmp_path):
    query = _write_query(tmp_path / "q.json", {"cell_types": []})
    proc = _run(["--input", str(query), "--recorded", str(RECORDED), "--output", str(tmp_path / "out")])
    assert proc.returncode == 2 and "cell type" in proc.stderr


@settings(deadline=None, max_examples=6, suppress_health_check=[HealthCheck.function_scoped_fixture])
@given(st.randoms(use_true_random=False))
def test_property_output_does_not_depend_on_query_order(tmp_path, rnd):
    base = json.loads(DEMO_QUERY.read_text(encoding="utf-8"))
    shuffled = json.loads(json.dumps(base))
    rnd.shuffle(shuffled["cell_types"])
    rnd.shuffle(shuffled["genes"])
    work = Path(tempfile.mkdtemp(dir=tmp_path))
    outs = []
    for name, query in (("a", base), ("b", shuffled)):
        qpath = _write_query(work / f"{name}.json", query)
        out = work / f"out_{name}"
        assert ccf.main(["--input", str(qpath), "--recorded", str(RECORDED), "--output", str(out)]) == 0
        outs.append(out)
    for name in ("atlas_slice.h5ad", "atlas_slice.json"):
        assert _sha(outs[0] / name) == _sha(outs[1] / name), name
    ra, rb = (json.loads((o / "result.json").read_text(encoding="utf-8"))["data"]["gene_summary"] for o in outs)
    assert ra == rb


def test_existing_nonempty_output_is_refused(tmp_path):
    out = tmp_path / "out"
    out.mkdir()
    (out / "keep.txt").write_text("x")
    proc = _run(["--demo", "--output", str(out)])
    assert proc.returncode == 2 and "not empty" in proc.stderr
    assert (out / "keep.txt").read_text() == "x"


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    from clawbio.common import demo_runner

    assert demo_runner.demo_outputs("cellxgene-census-fetch", tmp_path) == snapshot({'atlas_slice.json': """\
{
  "contract": "atlas-slice/1.0",
  "source": {
    "name": "CZ CELLxGENE Discover Census",
    "release": "2025-11-08",
    "schema_version": "2.4.0",
    "retrieved": "2026-12-06"
  },
  "organism": "Homo sapiens",
  "query": {
    "cell_types": [
      {
        "id": "CL:0000449",
        "label": "brown adipocyte"
      },
      {
        "id": "CL:0002457",
        "label": "epidermal Langerhans cell"
      },
      {
        "id": "CL:0008024",
        "label": "pancreatic endocrine cell"
      }
    ],
    "tissues": [],
    "genes": [
      "ENSG00000100604",
      "ENSG00000111640",
      "ENSG00000115263",
      "ENSG00000116031",
      "ENSG00000157005",
      "ENSG00000254647"
    ],
    "filter": "obs_value_filter: cell_type_ontology_term_id in ['CL:0000449', 'CL:0002457', 'CL:0008024'] and is_primary_data == True; var_value_filter: feature_id in ['ENSG00000100604', 'ENSG00000111640', 'ENSG00000115263', 'ENSG00000116031', 'ENSG00000157005', 'ENSG00000254647']"
  },
  "file": {
    "path": "atlas_slice.h5ad",
    "format": "h5ad",
    "sha256": "a92ce5f23d25f6d8f09b60191cf525951cd86271c56ffb4699f9e07ed05270bc",
    "bytes": 80928
  },
  "n_cells": 56,
  "n_genes": 6,
  "matrix": "raw_counts",
  "obs_columns": {
    "cell_type_id": "cell_type_ontology_term_id",
    "cell_type_label": "cell_type",
    "tissue_id": "tissue_general_ontology_term_id",
    "tissue_label": "tissue_general",
    "dataset_id": "dataset_id",
    "donor_id": "donor_id"
  },
  "var_columns": {
    "ensembl_gene_id": "feature_id",
    "gene_symbol": "feature_name"
  },
  "cell_counts": [
    {
      "cell_type_id": "CL:0000449",
      "n_cells": 0
    },
    {
      "cell_type_id": "CL:0002457",
      "n_cells": 48
    },
    {
      "cell_type_id": "CL:0008024",
      "n_cells": 8
    }
  ],
  "producer": {
    "skill": "cellxgene-census-fetch",
    "version": "0.1.0"
  }
}
""", 'report.md': """\
# CELLxGENE Census slice

- **Release:** CZ CELLxGENE Discover Census 2025-11-08 (Census schema 2.4.0, dataset schema 7.0.0)
- **Source:** recorded (recorded capture of the release, replayed offline)
- **Retrieved:** 2026-12-06
- **Status:** slice

## Query

- Organism: Homo sapiens
- Primary cells only: True
- Tissues: any
- Genes: ENSG00000100604, ENSG00000111640, ENSG00000115263, ENSG00000116031, ENSG00000157005, ENSG00000254647

Filter sent: `obs_value_filter: cell_type_ontology_term_id in ['CL:0000449', 'CL:0002457', 'CL:0008024'] and is_primary_data == True; var_value_filter: feature_id in ['ENSG00000100604', 'ENSG00000111640', 'ENSG00000115263', 'ENSG00000116031', 'ENSG00000157005', 'ENSG00000254647']`

## Size

Estimated from the release's own cell counts before the fetch: 56 cells x 6 genes, about 0.02 MB in memory (limit 200,000 cells).

## Cells per requested cell type

| Cell type | Label | Cells in slice | Release, all cells | Release, primary cells |
|---|---|---:|---:|---:|
| CL:0000449 | brown adipocyte | 0 | 0 | 0 |
| CL:0002457 | epidermal Langerhans cell | 48 | 48 | 48 |
| CL:0008024 | pancreatic endocrine cell | 8 | 8 | 8 |

The slice's cells per type agree with the release's own counts.

## Cells with counts above zero, per cell type and gene

Counted among cells whose dataset measured the gene (Census feature presence matrix). Descriptive only: no enrichment, no call of expressed or not expressed.

| Cell type | Gene | Symbol | Cells with counts > 0 |
|---|---|---|---|
| CL:0000449 | ENSG00000100604 | CHGA | not assessable (no cells) |
| CL:0000449 | ENSG00000111640 | GAPDH | not assessable (no cells) |
| CL:0000449 | ENSG00000115263 | GCG | not assessable (no cells) |
| CL:0000449 | ENSG00000116031 | CD207 | not assessable (no cells) |
| CL:0000449 | ENSG00000157005 | SST | not assessable (no cells) |
| CL:0000449 | ENSG00000254647 | INS | not assessable (no cells) |
| CL:0002457 | ENSG00000100604 | CHGA | 0 of 48 (0.0%) |
| CL:0002457 | ENSG00000111640 | GAPDH | 12 of 48 (25.0%) |
| CL:0002457 | ENSG00000115263 | GCG | 0 of 48 (0.0%) |
| CL:0002457 | ENSG00000116031 | CD207 | 13 of 48 (27.1%) |
| CL:0002457 | ENSG00000157005 | SST | 0 of 48 (0.0%) |
| CL:0002457 | ENSG00000254647 | INS | 0 of 48 (0.0%) |
| CL:0008024 | ENSG00000100604 | CHGA | 8 of 8 (100.0%) |
| CL:0008024 | ENSG00000111640 | GAPDH | 8 of 8 (100.0%) |
| CL:0008024 | ENSG00000115263 | GCG | 8 of 8 (100.0%) |
| CL:0008024 | ENSG00000116031 | CD207 | not assessable (gene not measured in these datasets) |
| CL:0008024 | ENSG00000157005 | SST | 8 of 8 (100.0%) |
| CL:0008024 | ENSG00000254647 | INS | 3 of 8 (37.5%) |

## Warnings

- cell type CL:0000449 is not listed in the release's summary for this organism: no cells

## Source datasets

| Dataset | Title | Collection DOI |
|---|---|---|
| 4ed927e9-c099-49af-b8ce-a2652d069333 | Single-nucleus cross-tissue molecular reference maps to decipher disease gene function | 10.1126/science.abl4290 |
| b07e5164-baf6-43d2-bdba-5a249d0da879 | A Single-Cell Transcriptome Atlas of the Human Pancreas | 10.1016/j.cels.2016.09.002 |

## Data licence

Census data are licensed under CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/): the AWS Open Data registry entry biohub-cellxgene-census says "License: CC-BY 4.0", the cellxgene-census README says "Data in the Census are available for re-use under the CC-BY license.", and the CZ CELLxGENE Discover Data Submission Policy allows use "without restriction beyond providing attribution to the original data contributor(s)" (all read 2026-12-06). Give attribution: cite the source datasets the report lists, with their collection DOIs, and CZ CELLxGENE Discover Census at the release above. The CELLxGENE Terms of Use (cellxgene.cziscience.com/tos, last updated 15 December 2025) add: "You further agree not to attempt to re-identify any individual from the datasets provided on the Site."

---

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "status": "slice",
  "ok": true,
  "skill": "cellxgene-census-fetch",
  "version": "0.1.0",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "sha256:038d9efa755ece990d06482028d5ee3f18ca46e6d5910221c5eb5d4bd1c694dd",
  "datasets": [
    {
      "namespace": "s3://cellxgene-census-public-us-west-2",
      "name": "cell-census/2025-11-08/soma",
      "version": "2025-11-08"
    }
  ],
  "summary": {
    "status": "slice",
    "assessable": true,
    "reason": null,
    "source_kind": "recorded",
    "retrieved": "2026-12-06",
    "census_version": "2025-11-08",
    "n_cells": 56,
    "n_genes": 6,
    "estimate": {
      "cells": 56,
      "cells_is_upper_bound": false,
      "genes": 6,
      "bytes": 22804,
      "bytes_matrix": 404,
      "limit_cells": 200000,
      "exceeds_limit": false
    },
    "release_disagreements": [],
    "warnings": [
      "cell type CL:0000449 is not listed in the release's summary for this organism: no cells"
    ]
  },
  "data": {
    "query": {
      "organism": "Homo sapiens",
      "primary_only": true,
      "tissues": [],
      "genes": [
        "ENSG00000100604",
        "ENSG00000111640",
        "ENSG00000115263",
        "ENSG00000116031",
        "ENSG00000157005",
        "ENSG00000254647"
      ]
    },
    "release": {
      "census_version": "2025-11-08",
      "genes": {
        "ENSG00000100604": {
          "feature_name": "CHGA",
          "in_release": true,
          "n_measured_obs": 151156944,
          "nnz": 13459505
        },
        "ENSG00000111640": {
          "feature_name": "GAPDH",
          "in_release": true,
          "n_measured_obs": 158369402,
          "nnz": 115716703
        },
        "ENSG00000115263": {
          "feature_name": "GCG",
          "in_release": true,
          "n_measured_obs": 135753796,
          "nnz": 622599
        },
        "ENSG00000116031": {
          "feature_name": "CD207",
          "in_release": true,
          "n_measured_obs": 141116003,
          "nnz": 167831
        },
        "ENSG00000157005": {
          "feature_name": "SST",
          "in_release": true,
          "n_measured_obs": 149618071,
          "nnz": 3738532
        },
        "ENSG00000254647": {
          "feature_name": "INS",
          "in_release": true,
          "n_measured_obs": 122305356,
          "nnz": 583395
        }
      },
      "n_var": 61497,
      "organism": "Homo sapiens",
      "organism_all": {
        "total_cell_count": 162025130,
        "unique_cell_count": 99633637
      },
      "other_organism_terms": {
        "CL:0000021": {
          "label": "female germ cell",
          "organism": "mus_musculus"
        },
        "CL:0000114": {
          "label": "surface ectodermal cell",
          "organism": "mus_musculus"
        },
        "CL:0000118": {
          "label": "basket cell",
          "organism": "macaca_mulatta"
        },
        "CL:0000119": {
          "label": "cerebellar Golgi cell",
          "organism": "mus_musculus"
        },
        "CL:0000152": {
          "label": "exocrine cell",
          "organism": "mus_musculus"
        },
        "CL:0000175": {
          "label": "luteal cell",
          "organism": "mus_musculus"
        },
        "CL:0000207": {
          "label": "olfactory receptor cell",
          "organism": "mus_musculus"
        },
        "CL:0000221": {
          "label": "ectodermal cell",
          "organism": "mus_musculus"
        },
        "CL:0000234": {
          "label": "phagocyte",
          "organism": "mus_musculus"
        },
        "CL:0000324": {
          "label": "metanephric mesenchyme stem cell",
          "organism": "mus_musculus"
        },
        "CL:0000349": {
          "label": "extraembryonic cell",
          "organism": "mus_musculus"
        },
        "CL:0000394": {
          "label": "plasmatocyte",
          "organism": "mus_musculus"
        },
        "CL:0000449": {
          "label": "brown adipocyte",
          "organism": "mus_musculus"
        },
        "CL:0000485": {
          "label": "mucosal type mast cell",
          "organism": "macaca_mulatta"
        },
        "CL:0000516": {
          "label": "perineuronal satellite cell",
          "organism": "mus_musculus"
        },
        "CL:0000527": {
          "label": "efferent neuron",
          "organism": "mus_musculus"
        },
        "CL:0000753": {
          "label": "type 1 cone bipolar cell (sensu Mus)",
          "organism": "mus_musculus"
        },
        "CL:0000754": {
          "label": "type 2 cone bipolar cell (sensu Mus)",
          "organism": "mus_musculus"
        },
        "CL:0000756": {
          "label": "type 4 cone bipolar cell (sensu Mus)",
          "organism": "mus_musculus"
        },
        "CL:0000757": {
          "label": "type 5 cone bipolar cell (sensu Mus)",
          "organism": "mus_musculus"
        },
        "CL:0000758": {
          "label": "type 6 cone bipolar cell (sensu Mus)",
          "organism": "mus_musculus"
        },
        "CL:0000759": {
          "label": "type 7 cone bipolar cell (sensu Mus)",
          "organism": "mus_musculus"
        },
        "CL:0000760": {
          "label": "type 8 cone bipolar cell (sensu Mus)",
          "organism": "mus_musculus"
        },
        "CL:0000761": {
          "label": "type 9 cone bipolar cell (sensu Mus)",
          "organism": "mus_musculus"
        },
        "CL:0000805": {
          "label": "immature single positive thymocyte",
          "organism": "mus_musculus"
        },
        "CL:0000807": {
          "label": "DN3 thymocyte",
          "organism": "mus_musculus"
        },
        "CL:0000808": {
          "label": "DN4 thymocyte",
          "organism": "mus_musculus"
        },
        "CL:0000866": {
          "label": "thymic macrophage",
          "organism": "mus_musculus"
        },
        "CL:0000889": {
          "label": "myeloid suppressor cell",
          "organism": "mus_musculus"
        },
        "CL:0000928": {
          "label": "activated CD4-negative, CD8-negative type I NK T cell",
          "organism": "mus_musculus"
        },
        "CL:0000983": {
          "label": "IgM plasmablast",
          "organism": "mus_musculus"
        },
        "CL:0001000": {
          "label": "CD8-alpha-positive CD11b-negative dendritic cell",
          "organism": "mus_musculus"
        },
        "CL:0002076": {
          "label": "endo-epithelial cell",
          "organism": "mus_musculus"
        },
        "CL:0002085": {
          "label": "tanycyte",
          "organism": "mus_musculus"
        },
        "CL:0002099": {
          "label": "type I cell of adrenal cortex",
          "organism": "mus_musculus"
        },
        "CL:0002167": {
          "label": "olfactory epithelial cell",
          "organism": "mus_musculus"
        },
        "CL:0002191": {
          "label": "granulocytopoietic cell",
          "organism": "mus_musculus"
        },
        "CL:0002203": {
          "label": "tuft cell of large intestine",
          "organism": "mus_musculus"
        },
        "CL:0002214": {
          "label": "type IIa muscle cell",
          "organism": "mus_musculus"
        },
        "CL:0002215": {
          "label": "type IIb muscle cell",
          "organism": "mus_musculus"
        },
        "CL:0002216": {
          "label": "intermediate muscle cell",
          "organism": "mus_musculus"
        },
        "CL:0002253": {
          "label": "epithelial cell of large intestine",
          "organism": "mus_musculus"
        },
        "CL:0002257": {
          "label": "epithelial cell of thyroid gland",
          "organism": "mus_musculus"
        },
        "CL:0002260": {
          "label": "epithelial cell of parathyroid gland",
          "organism": "mus_musculus"
        },
        "CL:0002335": {
          "label": "brown preadipocyte",
          "organism": "mus_musculus"
        },
        "CL:0002337": {
          "label": "keratinocyte stem cell",
          "organism": "mus_musculus"
        },
        "CL:0002361": {
          "label": "primitive erythroid progenitor",
          "organism": "mus_musculus"
        },
        "CL:0002372": {
          "label": "myotube",
          "organism": "mus_musculus"
        },
        "CL:0002405": {
          "label": "gamma-delta thymocyte",
          "organism": "mus_musculus"
        },
        "CL:0002418": {
          "label": "hemangioblast",
          "organism": "mus_musculus"
        },
        "CL:0002428": {
          "label": "double-positive blast",
          "organism": "mus_musculus"
        },
        "CL:0002436": {
          "label": "mature CD4 single-positive thymocyte",
          "organism": "mus_musculus"
        },
        "CL:0002437": {
          "label": "mature CD8 single-positive thymocyte",
          "organism": "mus_musculus"
        },
        "CL:0002461": {
          "label": "CD103-positive dendritic cell",
          "organism": "mus_musculus"
        },
        "CL:0002477": {
          "label": "adipose macrophage",
          "organism": "mus_musculus"
        },
        "CL:0002483": {
          "label": "hair follicle melanocyte",
          "organism": "mus_musculus"
        },
        "CL:0002491": {
          "label": "auditory epithelial cell",
          "organism": "mus_musculus"
        },
        "CL:0002536": {
          "label": "epithelial cell of amnion",
          "organism": "mus_musculus"
        },
        "CL:0002539": {
          "label": "aortic smooth muscle cell",
          "organism": "mus_musculus"
        },
        "CL:0002544": {
          "label": "aortic endothelial cell",
          "organism": "mus_musculus"
        },
        "CL:0002554": {
          "label": "fibroblast of lymphatic vessel",
          "organism": "mus_musculus"
        },
        "CL:0002565": {
          "label": "iris pigment epithelial cell",
          "organism": "mus_musculus"
        },
        "CL:0002600": {
          "label": "smooth muscle cell of trachea",
          "organism": "mus_musculus"
        },
        "CL:0002603": {
          "label": "astrocyte of the cerebellum",
          "organism": "mus_musculus"
        },
        "CL:0002608": {
          "label": "hippocampal neuron",
          "organism": "mus_musculus"
        },
        "CL:0002621": {
          "label": "gingival epithelial cell",
          "organism": "mus_musculus"
        },
        "CL:0002652": {
          "label": "endothelial cell of high endothelial venule",
          "organism": "mus_musculus"
        },
        "CL:0003001": {
          "label": "bistratified retinal ganglion cell",
          "organism": "mus_musculus"
        },
        "CL:0004213": {
          "label": "type 3a cone bipolar cell",
          "organism": "mus_musculus"
        },
        "CL:0004214": {
          "label": "type 3b cone bipolar cell",
          "organism": "mus_musculus"
        },
        "CL:0004215": {
          "label": "type 5a cone bipolar cell",
          "organism": "mus_musculus"
        },
        "CL:0004216": {
          "label": "type 5b cone bipolar cell",
          "organism": "mus_musculus"
        },
        "CL:0005000": {
          "label": "spinal cord interneuron",
          "organism": "mus_musculus"
        },
        "CL:0007005": {
          "label": "notochordal cell",
          "organism": "mus_musculus"
        },
        "CL:0008046": {
          "label": "extrafusal muscle fiber",
          "organism": "mus_musculus"
        },
        "CL:0009104": {
          "label": "B cell zone reticular cell",
          "organism": "mus_musculus"
        },
        "CL:0009107": {
          "label": "lymphatic endothelial cell of subcapsular sinus ceiling",
          "organism": "mus_musculus"
        },
        "CL:0009108": {
          "label": "lymphatic endothelial cell of subcapsular sinus floor",
          "organism": "mus_musculus"
        },
        "CL:0009110": {
          "label": "lymphatic endothelial cell of medulla ceiling",
          "organism": "mus_musculus"
        },
        "CL:0009115": {
          "label": "lymph node lymphatic vessel endothelial cell",
          "organism": "mus_musculus"
        },
        "CL:0011001": {
          "label": "spinal cord motor neuron",
          "organism": "mus_musculus"
        },
        "CL:0011028": {
          "label": "olfactory ensheathing cell",
          "organism": "mus_musculus"
        },
        "CL:0011102": {
          "label": "parasympathetic neuron",
          "organism": "mus_musculus"
        },
        "CL:0011113": {
          "label": "spiral ganglion neuron",
          "organism": "mus_musculus"
        },
        "CL:0015000": {
          "label": "cranial motor neuron",
          "organism": "mus_musculus"
        },
        "CL:1000123": {
          "label": "metanephric nephron tubule epithelial cell",
          "organism": "mus_musculus"
        },
        "CL:1000147": {
          "label": "cardiac valve cell",
          "organism": "mus_musculus"
        },
        "CL:1000409": {
          "label": "myocyte of sinoatrial node",
          "organism": "mus_musculus"
        },
        "CL:1000454": {
          "label": "kidney collecting duct epithelial cell",
          "organism": "mus_musculus"
        },
        "CL:1000493": {
          "label": "mesothelial cell of visceral pleura",
          "organism": "mus_musculus"
        },
        "CL:1000507": {
          "label": "kidney tubule cell",
          "organism": "mus_musculus"
        },
        "CL:1000510": {
          "label": "kidney glomerular epithelial cell",
          "organism": "mus_musculus"
        },
        "CL:1000615": {
          "label": "kidney cortex tubule cell",
          "organism": "mus_musculus"
        },
        "CL:1000839": {
          "label": "kidney proximal straight tubule epithelial cell",
          "organism": "mus_musculus"
        },
        "CL:1001045": {
          "label": "kidney cortex artery cell",
          "organism": "mus_musculus"
        },
        "CL:1001096": {
          "label": "kidney afferent arteriole endothelial cell",
          "organism": "mus_musculus"
        },
        "CL:1001099": {
          "label": "kidney efferent arteriole endothelial cell",
          "organism": "mus_musculus"
        },
        "CL:1001108": {
          "label": "kidney loop of Henle medullary thick ascending limb epithelial cell",
          "organism": "mus_musculus"
        },
        "CL:1001319": {
          "label": "bladder cell",
          "organism": "mus_musculus"
        },
        "CL:1001430": {
          "label": "urethra urothelial cell",
          "organism": "mus_musculus"
        },
        "CL:1001597": {
          "label": "seminal vesicle glandular cell",
          "organism": "mus_musculus"
        },
        "CL:2000004": {
          "label": "pituitary gland cell",
          "organism": "mus_musculus"
        },
        "CL:2000008": {
          "label": "microvascular endothelial cell",
          "organism": "mus_musculus"
        },
        "CL:2000043": {
          "label": "brain pericyte",
          "organism": "mus_musculus"
        },
        "CL:2000075": {
          "label": "anterior visceral endoderm cell",
          "organism": "mus_musculus"
        },
        "CL:4023047": {
          "label": "L2/3 intratelencephalic projecting glutamatergic neuron of the primary motor cortex",
          "organism": "mus_musculus"
        },
        "CL:4023048": {
          "label": "L4/5 intratelencephalic projecting glutamatergic neuron of the primary motor cortex",
          "organism": "mus_musculus"
        },
        "CL:4023056": {
          "label": "vascular leptomeningeal cell (Mmus)",
          "organism": "mus_musculus"
        },
        "CL:4023065": {
          "label": "meis2 expressing cortical GABAergic cell",
          "organism": "mus_musculus"
        },
        "CL:4023120": {
          "label": "cochlea auditory hair cell",
          "organism": "mus_musculus"
        },
        "CL:4023169": {
          "label": "trigeminal neuron",
          "organism": "mus_musculus"
        },
        "CL:4023181": {
          "label": "hypendymal cell",
          "organism": "mus_musculus"
        },
        "CL:4030007": {
          "label": "fallopian tube multiciliated epithelial cell",
          "organism": "mus_musculus"
        },
        "CL:4030010": {
          "label": "epithelial cell of proximal tubule segment 2",
          "organism": "mus_musculus"
        },
        "CL:4030032": {
          "label": "valve interstitial cell",
          "organism": "mus_musculus"
        },
        "CL:4030033": {
          "label": "valve endothelial cell",
          "organism": "mus_musculus"
        },
        "CL:4030066": {
          "label": "ureteric bud cell",
          "organism": "mus_musculus"
        },
        "CL:4033053": {
          "label": "small bistratified retinal ganglion cell",
          "organism": "mus_musculus"
        },
        "CL:4033056": {
          "label": "onychocyte",
          "organism": "mus_musculus"
        },
        "CL:4047054": {
          "label": "migratory dendtritic cell",
          "organism": "mus_musculus"
        },
        "CL:4052010": {
          "label": "pre-theca cell",
          "organism": "mus_musculus"
        },
        "CL:4052024": {
          "label": "myotendinous junction nucleus",
          "organism": "mus_musculus"
        },
        "CL:4052025": {
          "label": "neuromuscular junction nucleus",
          "organism": "mus_musculus"
        },
        "CL:4052026": {
          "label": "type IIx muscle cell",
          "organism": "mus_musculus"
        }
      },
      "soma_uri": "s3://cellxgene-census-public-us-west-2/cell-census/2025-11-08/soma/",
      "summary": {
        "census_build_date": "2025-11-08",
        "census_schema_version": "2.4.0",
        "dataset_schema_version": "7.0.0",
        "total_cell_count": "217768036",
        "unique_cell_count": "125463259"
      },
      "tissue_category": "tissue_general",
      "requested_terms": {
        "CL:0002457": {
          "label": "epidermal Langerhans cell",
          "total_cell_count": 48,
          "unique_cell_count": 48
        },
        "CL:0008024": {
          "label": "pancreatic endocrine cell",
          "total_cell_count": 8,
          "unique_cell_count": 8
        }
      }
    },
    "filter": "obs_value_filter: cell_type_ontology_term_id in ['CL:0000449', 'CL:0002457', 'CL:0008024'] and is_primary_data == True; var_value_filter: feature_id in ['ENSG00000100604', 'ENSG00000111640', 'ENSG00000115263', 'ENSG00000116031', 'ENSG00000157005', 'ENSG00000254647']",
    "cell_counts": [
      {
        "cell_type_id": "CL:0000449",
        "n_cells": 0,
        "label": "brown adipocyte",
        "release_total": 0,
        "release_unique": 0
      },
      {
        "cell_type_id": "CL:0002457",
        "n_cells": 48,
        "label": "epidermal Langerhans cell",
        "release_total": 48,
        "release_unique": 48
      },
      {
        "cell_type_id": "CL:0008024",
        "n_cells": 8,
        "label": "pancreatic endocrine cell",
        "release_total": 8,
        "release_unique": 8
      }
    ],
    "gene_summary": [
      {
        "cell_type_id": "CL:0000449",
        "ensembl_gene_id": "ENSG00000100604",
        "n_cells": 0,
        "n_cells_measured": 0,
        "n_cells_nonzero": 0,
        "fraction_nonzero": null,
        "presence_known": true,
        "status": "not_assessable",
        "reason": "no_cells"
      },
      {
        "cell_type_id": "CL:0000449",
        "ensembl_gene_id": "ENSG00000111640",
        "n_cells": 0,
        "n_cells_measured": 0,
        "n_cells_nonzero": 0,
        "fraction_nonzero": null,
        "presence_known": true,
        "status": "not_assessable",
        "reason": "no_cells"
      },
      {
        "cell_type_id": "CL:0000449",
        "ensembl_gene_id": "ENSG00000115263",
        "n_cells": 0,
        "n_cells_measured": 0,
        "n_cells_nonzero": 0,
        "fraction_nonzero": null,
        "presence_known": true,
        "status": "not_assessable",
        "reason": "no_cells"
      },
      {
        "cell_type_id": "CL:0000449",
        "ensembl_gene_id": "ENSG00000116031",
        "n_cells": 0,
        "n_cells_measured": 0,
        "n_cells_nonzero": 0,
        "fraction_nonzero": null,
        "presence_known": true,
        "status": "not_assessable",
        "reason": "no_cells"
      },
      {
        "cell_type_id": "CL:0000449",
        "ensembl_gene_id": "ENSG00000157005",
        "n_cells": 0,
        "n_cells_measured": 0,
        "n_cells_nonzero": 0,
        "fraction_nonzero": null,
        "presence_known": true,
        "status": "not_assessable",
        "reason": "no_cells"
      },
      {
        "cell_type_id": "CL:0000449",
        "ensembl_gene_id": "ENSG00000254647",
        "n_cells": 0,
        "n_cells_measured": 0,
        "n_cells_nonzero": 0,
        "fraction_nonzero": null,
        "presence_known": true,
        "status": "not_assessable",
        "reason": "no_cells"
      },
      {
        "cell_type_id": "CL:0002457",
        "ensembl_gene_id": "ENSG00000100604",
        "n_cells": 48,
        "n_cells_measured": 48,
        "n_cells_nonzero": 0,
        "fraction_nonzero": 0.0,
        "presence_known": true,
        "status": "measured",
        "reason": null
      },
      {
        "cell_type_id": "CL:0002457",
        "ensembl_gene_id": "ENSG00000111640",
        "n_cells": 48,
        "n_cells_measured": 48,
        "n_cells_nonzero": 12,
        "fraction_nonzero": 0.25,
        "presence_known": true,
        "status": "measured",
        "reason": null
      },
      {
        "cell_type_id": "CL:0002457",
        "ensembl_gene_id": "ENSG00000115263",
        "n_cells": 48,
        "n_cells_measured": 48,
        "n_cells_nonzero": 0,
        "fraction_nonzero": 0.0,
        "presence_known": true,
        "status": "measured",
        "reason": null
      },
      {
        "cell_type_id": "CL:0002457",
        "ensembl_gene_id": "ENSG00000116031",
        "n_cells": 48,
        "n_cells_measured": 48,
        "n_cells_nonzero": 13,
        "fraction_nonzero": 0.2708333333333333,
        "presence_known": true,
        "status": "measured",
        "reason": null
      },
      {
        "cell_type_id": "CL:0002457",
        "ensembl_gene_id": "ENSG00000157005",
        "n_cells": 48,
        "n_cells_measured": 48,
        "n_cells_nonzero": 0,
        "fraction_nonzero": 0.0,
        "presence_known": true,
        "status": "measured",
        "reason": null
      },
      {
        "cell_type_id": "CL:0002457",
        "ensembl_gene_id": "ENSG00000254647",
        "n_cells": 48,
        "n_cells_measured": 48,
        "n_cells_nonzero": 0,
        "fraction_nonzero": 0.0,
        "presence_known": true,
        "status": "measured",
        "reason": null
      },
      {
        "cell_type_id": "CL:0008024",
        "ensembl_gene_id": "ENSG00000100604",
        "n_cells": 8,
        "n_cells_measured": 8,
        "n_cells_nonzero": 8,
        "fraction_nonzero": 1.0,
        "presence_known": true,
        "status": "measured",
        "reason": null
      },
      {
        "cell_type_id": "CL:0008024",
        "ensembl_gene_id": "ENSG00000111640",
        "n_cells": 8,
        "n_cells_measured": 8,
        "n_cells_nonzero": 8,
        "fraction_nonzero": 1.0,
        "presence_known": true,
        "status": "measured",
        "reason": null
      },
      {
        "cell_type_id": "CL:0008024",
        "ensembl_gene_id": "ENSG00000115263",
        "n_cells": 8,
        "n_cells_measured": 8,
        "n_cells_nonzero": 8,
        "fraction_nonzero": 1.0,
        "presence_known": true,
        "status": "measured",
        "reason": null
      },
      {
        "cell_type_id": "CL:0008024",
        "ensembl_gene_id": "ENSG00000116031",
        "n_cells": 8,
        "n_cells_measured": 0,
        "n_cells_nonzero": 0,
        "fraction_nonzero": null,
        "presence_known": true,
        "status": "not_assessable",
        "reason": "gene_not_measured_in_these_datasets"
      },
      {
        "cell_type_id": "CL:0008024",
        "ensembl_gene_id": "ENSG00000157005",
        "n_cells": 8,
        "n_cells_measured": 8,
        "n_cells_nonzero": 8,
        "fraction_nonzero": 1.0,
        "presence_known": true,
        "status": "measured",
        "reason": null
      },
      {
        "cell_type_id": "CL:0008024",
        "ensembl_gene_id": "ENSG00000254647",
        "n_cells": 8,
        "n_cells_measured": 8,
        "n_cells_nonzero": 3,
        "fraction_nonzero": 0.375,
        "presence_known": true,
        "status": "measured",
        "reason": null
      }
    ],
    "gene_symbols": {
      "ENSG00000100604": "CHGA",
      "ENSG00000111640": "GAPDH",
      "ENSG00000115263": "GCG",
      "ENSG00000116031": "CD207",
      "ENSG00000157005": "SST",
      "ENSG00000254647": "INS"
    },
    "genes_not_in_release": [],
    "datasets": [
      {
        "citation": "Publication: https://doi.org/10.1126/science.abl4290 Dataset Version: https://datasets.cellxgene.cziscience.com/002308e1-0121-4aa1-b8f2-9d034cf44b0f.h5ad curated and distributed by CZ CELLxGENE Discover in Collection: https://cellxgene.cziscience.com/collections/a3ffde6c-7ad2-498a-903c-d58e732f7470",
        "collection_doi": "10.1126/science.abl4290",
        "collection_id": "a3ffde6c-7ad2-498a-903c-d58e732f7470",
        "collection_name": "Single-nucleus cross-tissue molecular reference maps to decipher disease gene function",
        "dataset_id": "4ed927e9-c099-49af-b8ce-a2652d069333",
        "dataset_title": "Single-nucleus cross-tissue molecular reference maps to decipher disease gene function",
        "dataset_total_cell_count": 209126,
        "dataset_version_id": "002308e1-0121-4aa1-b8f2-9d034cf44b0f"
      },
      {
        "citation": "Publication: https://doi.org/10.1016/j.cels.2016.09.002 Dataset Version: https://datasets.cellxgene.cziscience.com/e4218427-f7ce-4506-a8fd-40607a652149.h5ad curated and distributed by CZ CELLxGENE Discover in Collection: https://cellxgene.cziscience.com/collections/6e8c5415-302c-492a-a5f9-f29c57ff18fb",
        "collection_doi": "10.1016/j.cels.2016.09.002",
        "collection_id": "6e8c5415-302c-492a-a5f9-f29c57ff18fb",
        "collection_name": "Muraro Pancreas",
        "dataset_id": "b07e5164-baf6-43d2-bdba-5a249d0da879",
        "dataset_title": "A Single-Cell Transcriptome Atlas of the Human Pancreas",
        "dataset_total_cell_count": 2126,
        "dataset_version_id": "e4218427-f7ce-4506-a8fd-40607a652149"
      }
    ],
    "manifest": "atlas_slice.json",
    "slice": "atlas_slice.h5ad",
    "licence": "Census data are licensed under CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/): the AWS Open Data registry entry biohub-cellxgene-census says \\"License: CC-BY 4.0\\", the cellxgene-census README says \\"Data in the Census are available for re-use under the CC-BY license.\\", and the CZ CELLxGENE Discover Data Submission Policy allows use \\"without restriction beyond providing attribution to the original data contributor(s)\\" (all read 2026-12-06). Give attribution: cite the source datasets the report lists, with their collection DOIs, and CZ CELLxGENE Discover Census at the release above. The CELLxGENE Terms of Use (cellxgene.cziscience.com/tos, last updated 15 December 2025) add: \\"You further agree not to attempt to re-identify any individual from the datasets provided on the Site.\\""
  }
}\
"""})
