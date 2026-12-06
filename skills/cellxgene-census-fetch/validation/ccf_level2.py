#!/usr/bin/env python3
"""Level-2 validation of cellxgene-census-fetch (PLAN.md 9.2, row 6).

Criterion: "A small live slice from the pinned release; cell and gene counts agree with the
release's own metadata."

Runs the skill's CLI live, twice, then reads the release's metadata again by its own route
(``cellxgene_census`` directly, not through the skill) and compares:

- slice A, two small cell types, every gene, primary and duplicate cells:
  1. cells per cell type = ``total_cell_count`` of that type in census_info/summary_cell_counts;
  2. primary cells per type (``is_primary_data``) = ``unique_cell_count``;
  3. genes in the slice = rows of census_data/<organism>/ms/RNA/var;
  4. for every cell, the non-zero values in the slice's row = the cell's ``nnz`` in the
     release's obs table (all genes are in the slice, so the two must be equal);
  5. for every gene, the non-zero values in the slice's column <= the gene's release-wide
     ``nnz`` in var;
- slice B, the same types, primary cells only, six genes: cells per type = unique_cell_count;
  genes = the six; the skill's own release check reports no disagreement.

Usage (needs the network and the extra; about 10 to 15 minutes, under 200 MB on disk):

    uv run --extra cellxgene-census-fetch python skills/cellxgene-census-fetch/validation/ccf_level2.py \
        --out /data/runs/census-level2-prerun
"""

from __future__ import annotations

import argparse
import datetime
import json
import subprocess
import sys
import time
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parents[1]
SCRIPT = SKILL_DIR / "cellxgene_census_fetch.py"
VERSION = "2025-11-08"
# Small human cell types of the release (summary_cell_counts, category cell_type, read when
# the capture was recorded): PP cell 761 cells, all primary; eosinophil 935 cells, 502 primary.
CELL_TYPES = [{"id": "CL:0000696", "label": "PP cell"}, {"id": "CL:0000771", "label": "eosinophil"}]
# The six genes of the recorded capture, resolved from the release's var table by symbol
# (INS, GCG, SST, CHGA, CD207, GAPDH) when it was recorded.
GENES = ["ENSG00000254647", "ENSG00000115263", "ENSG00000157005", "ENSG00000100604", "ENSG00000116031", "ENSG00000111640"]


def run_skill(query: dict, out: Path, log) -> tuple[int, float]:
    out.parent.mkdir(parents=True, exist_ok=True)
    qpath = out.parent / f"{out.name}_query.json"
    qpath.write_text(json.dumps(query, indent=1), encoding="utf-8")
    t0 = time.time()
    proc = subprocess.run([sys.executable, str(SCRIPT), "--input", str(qpath), "--output", str(out)], capture_output=True, text=True)
    log.write(f"$ {SCRIPT.name} --input {qpath} --output {out}\nexit {proc.returncode}\n{proc.stdout}{proc.stderr[-4000:]}\n")
    log.flush()
    return proc.returncode, time.time() - t0


def release_metadata(type_ids: list[str]) -> dict:
    import cellxgene_census

    with cellxgene_census.open_soma(census_version=VERSION) as census:
        summary = {r["label"]: str(r["value"]) for r in census["census_info"]["summary"].read().concat().to_pylist()}
        counts = census["census_info"]["summary_cell_counts"].read(value_filter="organism == 'homo_sapiens' and category == 'cell_type'").concat().to_pandas()
        var = census["census_data"]["homo_sapiens"].ms["RNA"].var.read(column_names=["feature_id", "nnz"]).concat().to_pandas()
    rows = counts[counts["ontology_term_id"].astype(str).isin(type_ids)]
    return {
        "summary": summary,
        "cell_types": {str(r["ontology_term_id"]): {"total": int(r["total_cell_count"]), "unique": int(r["unique_cell_count"]), "label": str(r["label"])} for _, r in rows.iterrows()},
        "n_var": int(len(var)),
        "var_nnz": dict(zip(var["feature_id"].astype(str), var["nnz"].astype(int))),
    }


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    import anndata as ad
    import numpy as np

    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    log = (out / "level2.log").open("a", encoding="utf-8")
    started = datetime.datetime.now().isoformat(timespec="seconds")
    checks: list[dict] = []

    def check(name: str, ok: bool, detail: str) -> None:
        checks.append({"check": name, "pass": bool(ok), "detail": detail})
        log.write(f"{'PASS' if ok else 'FAIL'} {name}: {detail}\n")
        log.flush()

    meta = release_metadata([t["id"] for t in CELL_TYPES])
    check("release build date", meta["summary"].get("census_build_date") == VERSION, f"census_build_date {meta['summary'].get('census_build_date')}")

    code_a, secs_a = run_skill({"cell_types": CELL_TYPES, "tissues": [], "genes": None, "primary_only": False}, out / "slice_A", log)
    check("slice A ran", code_a == 0, f"exit {code_a} in {secs_a:.0f} s")
    timings = {"slice_A_seconds": round(secs_a, 1)}
    if code_a == 0:
        a = ad.read_h5ad(out / "slice_A" / "atlas_slice.h5ad")
        manifest = json.loads((out / "slice_A" / "atlas_slice.json").read_text(encoding="utf-8"))
        for t in CELL_TYPES:
            rel = meta["cell_types"].get(t["id"], {"total": 0, "unique": 0})
            mask = (a.obs["cell_type_ontology_term_id"].astype(str) == t["id"]).to_numpy()
            check(f"A cells {t['id']}", int(mask.sum()) == rel["total"], f"slice {int(mask.sum())}, release total_cell_count {rel['total']}")
            prim = int((mask & a.obs["is_primary_data"].astype(bool).to_numpy()).sum())
            check(f"A primary cells {t['id']}", prim == rel["unique"], f"slice {prim}, release unique_cell_count {rel['unique']}")
            listed = next(r["n_cells"] for r in manifest["cell_counts"] if r["cell_type_id"] == t["id"])
            check(f"A manifest cell_counts {t['id']}", listed == rel["total"], f"manifest {listed}")
        check("A genes", a.n_vars == meta["n_var"] == manifest["n_genes"], f"slice {a.n_vars}, manifest {manifest['n_genes']}, release var rows {meta['n_var']}")
        X = a.X.tocsr()
        row_nnz = np.diff(X.indptr)
        obs_nnz = a.obs["nnz"].astype("int64").to_numpy()
        bad = int((row_nnz != obs_nnz).sum())
        check("A per-cell nnz equals release obs nnz", bad == 0, f"{bad} of {a.n_obs} cells differ; total slice nnz {int(X.nnz):,}")
        col_nnz = np.diff(X.tocsc().indptr)
        rel_nnz = np.asarray([meta["var_nnz"][g] for g in a.var["feature_id"].astype(str)])
        over = int((col_nnz > rel_nnz).sum())
        check("A per-gene nnz at most release var nnz", over == 0, f"{over} of {a.n_vars} genes exceed")
        timings["slice_A_bytes"] = (out / "slice_A" / "atlas_slice.h5ad").stat().st_size

    code_b, secs_b = run_skill({"cell_types": CELL_TYPES, "tissues": [], "genes": GENES, "primary_only": True}, out / "slice_B", log)
    check("slice B ran", code_b == 0, f"exit {code_b} in {secs_b:.0f} s")
    timings["slice_B_seconds"] = round(secs_b, 1)
    if code_b == 0:
        b = ad.read_h5ad(out / "slice_B" / "atlas_slice.h5ad")
        result = json.loads((out / "slice_B" / "result.json").read_text(encoding="utf-8"))
        for t in CELL_TYPES:
            rel = meta["cell_types"].get(t["id"], {"unique": 0})
            n = int((b.obs["cell_type_ontology_term_id"].astype(str) == t["id"]).sum())
            check(f"B primary cells {t['id']}", n == rel["unique"], f"slice {n}, release unique_cell_count {rel['unique']}")
        check("B genes", sorted(b.var["feature_id"].astype(str)) == sorted(GENES), f"{b.n_vars} genes")
        check("B skill's own release check", result["summary"]["release_disagreements"] == [], str(result["summary"]["release_disagreements"]))

    passed = all(c["pass"] for c in checks)
    record = {"criterion": "PLAN.md 9.2 row 6", "release": VERSION, "started": started, "finished": datetime.datetime.now().isoformat(timespec="seconds"),
              "cell_types": CELL_TYPES, "genes_slice_B": GENES, "release_metadata": {k: v for k, v in meta.items() if k != "var_nnz"},
              "timings": timings, "checks": checks, "result": "PASS" if passed else "FAIL"}
    (out / "level2_result.json").write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    log.write(f"RESULT {'PASS' if passed else 'FAIL'}\n")
    print(f"RESULT {'PASS' if passed else 'FAIL'} ({sum(c['pass'] for c in checks)}/{len(checks)} checks) in {out}")
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
