#!/usr/bin/env python3
"""Score a level-2 run: was each planted outlier called at the skill's default cut-offs?

Usage: uv run python skills/rna-expression-outliers/validation/score_level2.py --truth truth.json --run <output folder> [--run ...]

For each run and each planted (sample, gene): is_outlier, padj, z-score, the gene's padj rank among
the sample's rows, and how many other genes the sample has called. Prints Markdown and JSON.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path

_ENSG = re.compile(r"^(ENSG[0-9]{11})")


def read_outliers(path: Path) -> list[dict]:
    with open(path, encoding="utf-8") as handle:
        lines = [line for line in handle if not line.startswith("#contract=")]
    return list(csv.DictReader(lines, delimiter="\t"))


def score(truth: dict, run: Path) -> dict:
    rows = read_outliers(run / "outliers.tsv")
    result = json.loads((run / "result.json").read_text(encoding="utf-8"))
    by_sample: dict[str, list[dict]] = {}
    for r in rows:
        by_sample.setdefault(r["sample_id"], []).append(r)
    out = []
    for plant in truth["plants"]:
        gene = _ENSG.match(plant["gene"]).group(1)
        sample_rows = sorted(by_sample.get(plant["sample_id"], []), key=lambda r: float(r["padj"]))
        hit = next((r for r in sample_rows if r["gene_id"] == gene), None)
        rank = next((i for i, r in enumerate(sample_rows, start=1) if r["gene_id"] == gene), None)
        others = sum(1 for r in sample_rows if r["is_outlier"] == "true" and r["gene_id"] != gene)
        out.append({"sample_id": plant["sample_id"], "role": plant["role"], "gene": gene, "gene_symbol": plant["gene_symbol"],
                    "injected_z": plant["injected_z"], "direction": plant["direction"], "count_before": plant["count_before"],
                    "count_after": plant["count_after"], "tested": hit is not None,
                    "called": hit is not None and hit["is_outlier"] == "true", "padj": float(hit["padj"]) if hit else None,
                    "zScore": float(hit["effect_size"]) if hit and hit["effect_size"] else None, "padj_rank": rank,
                    "n_rows_sample": len(sample_rows), "other_calls_in_sample": others})
    fit = result["data"]["fit"]
    return {"run": run.name, "n_samples": result["data"]["cohort"]["n_samples"], "filter": fit["filter"], "q": fit["q"],
            "n_genes_tested": fit["n_genes_passed_filter"], "genes_missing_from_gtf": fit.get("genes_missing_from_gtf"),
            "skipped": result["data"]["skipped"], "plants": out,
            "recovered": sum(p["called"] for p in out), "n_plants": len(out)}


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--truth", type=Path, required=True)
    p.add_argument("--run", type=Path, action="append", required=True)
    args = p.parse_args()
    truth = json.loads(args.truth.read_text(encoding="utf-8"))
    scored = [score(truth, run) for run in args.run]
    for s in scored:
        print(f"\n### {s['run']}: {s['n_samples']} samples, filter {s['filter']}, q {s['q']}, {s['n_genes_tested']} genes tested; "
              f"recovered {s['recovered']} of {s['n_plants']}\n")
        print("| sample role | gene | injected z | count before -> after | called | padj | zScore | padj rank | other calls in sample |")
        print("|---|---|---|---|---|---|---|---|---|")
        for x in s["plants"]:
            padj = f"{x['padj']:.3g}" if x["padj"] is not None else "not tested"
            print(f"| {x['role']} | {x['gene_symbol']} ({x['gene']}) | {'-' if x['direction'] == 'low' else '+'}{x['injected_z']} | "
                  f"{x['count_before']} -> {x['count_after']} | {'yes' if x['called'] else 'no'} | {padj} | {x['zScore']} | {x['padj_rank']} | {x['other_calls_in_sample']} |")
    print("\n" + json.dumps(scored, indent=1))


if __name__ == "__main__":
    main()
