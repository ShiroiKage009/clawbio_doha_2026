#!/usr/bin/env python3
"""Level-2 validation of exomiser-prioritizer (PLAN.md 9.2): real Exomiser 15.1.0 runs.

Steps (choose with --steps; default all but 'cases'):
  pfeiffer   the bundled Pfeiffer example (hg19, single sample, Phenopacket version 1 YAML,
             passed as given); expected: FGFR2 at rank 1, as Exomiser's documentation shows
  family     the bundled Pfeiffer quartet VCF and PED, with the proband's terms of
             pfeiffer-family.yml written as a version 2 Phenopacket (phenopacket/1.0), so the
             skill's version 1 copy is what Exomiser reads; expected: runs, FGFR2 ranked
  humanonly  Pfeiffer with hiphive_run_params 'human': the skill must accept the run, record
             hiPHIVE sources ['human'] and find no mouse, fish or ppi score in the JSON
  v2probe    Exomiser itself, given a version 2 Phenopacket of Pfeiffer directly (not through
             the skill): records whether Exomiser 15.1.0 accepts version 2
  cases      every case folder under --cases holding truth.json (synthetic-case-builder layout):
             the skill on --input <case>, then the truth gene's best rank; top 1, 5 and 10

Writes <out>/level2.json and one folder per step under <work>. Uses only this skill's own
script and Exomiser; it imports no other skill.
"""

from __future__ import annotations

import argparse
import datetime
import json
import os
import subprocess
import sys
import time
from pathlib import Path


SKILL_DIR = Path(__file__).resolve().parents[1]
SCRIPT = SKILL_DIR / "exomiser_prioritizer.py"
sys.path.insert(0, str(SKILL_DIR))


def _load(name: str):
    import importlib.util

    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


cio = _load("exo_contract_io")
runner = _load("exo_runner")


def _skill(args: list, log: Path, env: dict) -> tuple[int, float]:
    started = time.time()
    with open(log, "w", encoding="utf-8") as handle:
        proc = subprocess.run([sys.executable, str(SCRIPT), *map(str, args)], stdout=handle, stderr=subprocess.STDOUT, env=env)
    return proc.returncode, round(time.time() - started, 1)


def _rows(out: Path) -> list[dict]:
    path = out / "base_scores.tsv"
    return cio.read_tsv(path, cio.load_schema("base-scores", SKILL_DIR / "schemas")) if path.is_file() else []


def _rank_of(rows: list[dict], symbol: str | None = None, gene_id: str | None = None) -> int | None:
    ranks = [r["rank"] for r in rows if (gene_id and r["gene_id"] == gene_id) or (symbol and r["gene_symbol"] == symbol)]
    return min(ranks) if ranks else None


def _gene_place(rows: list[dict], rank: int | None) -> int | None:
    """The gene's place among distinct genes (a gene counts once, at its best rank)."""
    if rank is None:
        return None
    best: dict[str, int] = {}
    for r in rows:
        key = r["gene_id"] or r["gene_symbol"]
        best[key] = min(best.get(key, r["rank"]), r["rank"])
    return 1 + sum(1 for v in best.values() if v < rank)


def _v2_from_v1(v1: dict, created: str) -> dict:
    """A version 2 Phenopacket (phenopacket/1.0) with the terms and the HPO resource of a version 1 file."""
    resources = []
    for res in (v1.get("metaData") or {}).get("resources", []):
        res = dict(res)
        if res.get("namespacePrefix") == "HP" and str(res.get("version", "")).startswith("hp/releases/"):
            res["version"] = res["version"].split("/")[-1]
        resources.append(res)
    return {"id": v1["id"], "subject": dict(v1["subject"]),
            "phenotypicFeatures": [{"type": f["type"], **({"excluded": True} if f.get("negated") else {})} for f in v1["phenotypicFeatures"]],
            "metaData": {"created": created, "createdBy": "exomiser-prioritizer level-2", "resources": resources, "phenopacketSchemaVersion": "2.0"}}


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--exomiser-home", required=True, type=Path)
    p.add_argument("--exomiser-data", required=True, type=Path)
    p.add_argument("--work", required=True, type=Path, help="new folder for the runs")
    p.add_argument("--out", required=True, type=Path, help="folder for level2.json")
    p.add_argument("--steps", default="pfeiffer,family,humanonly,v2probe")
    p.add_argument("--cases", type=Path, help="folder of case folders with truth.json (step 'cases')")
    p.add_argument("--java", default="java")
    args = p.parse_args(argv)
    steps = args.steps.split(",")
    examples = args.exomiser_home / "examples"
    args.work.mkdir(parents=True, exist_ok=False)
    args.out.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ)
    common = ["--exomiser-home", args.exomiser_home, "--exomiser-data", args.exomiser_data, "--java", args.java]
    created = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    inputs = args.work / "inputs"
    inputs.mkdir()
    pf_v1 = cio.read_document(examples / "pfeiffer-phenopacket.yml")
    result: dict = {"started": created, "steps": {}}

    def record(name: str, entry: dict) -> None:
        result["steps"][name] = entry
        (args.out / "level2.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
        print(name, json.dumps(entry), flush=True)

    if "pfeiffer" in steps:
        out = args.work / "pfeiffer"
        rc, secs = _skill(["--vcf", examples / "Pfeiffer.vcf.gz", "--phenopacket", examples / "pfeiffer-phenopacket.yml", "--assembly", "GRCh37",
                           "--case-id", "PFEIFFER", *common, "--output", out], args.work / "pfeiffer.skill.log", env)
        rows = _rows(out)
        top = rows[0] if rows else {}
        record("pfeiffer", {"exit": rc, "seconds": secs, "n_rows": len(rows), "rank1_gene": top.get("gene_symbol"), "rank1_moi": top.get("moi"),
                            "rank1_combined": top.get("combined_score"), "fgfr2_rank": _rank_of(rows, "FGFR2"),
                            "pass": rc == 0 and top.get("gene_symbol") == "FGFR2"})

    if "family" in steps:
        fam = cio.read_document(examples / "pfeiffer-family.yml")
        proband = fam["proband"]
        v1_like = {"id": fam["id"], "subject": proband["subject"], "phenotypicFeatures": proband["phenotypicFeatures"], "metaData": pf_v1["metaData"]}
        v2 = _v2_from_v1(v1_like, created)
        errors = cio.validate(v2, cio.load_schema("phenopacket", SKILL_DIR / "schemas"))
        pp = inputs / "pfeiffer-family.phenopacket.v2.json"
        pp.write_text(json.dumps(v2, indent=2) + "\n", encoding="utf-8")
        out = args.work / "family"
        rc, secs = _skill(["--vcf", examples / "Pfeiffer-quartet.vcf.gz", "--ped", examples / "Pfeiffer-quartet.ped", "--phenopacket", pp,
                           "--assembly", "GRCh37", "--case-id", "PFEIFFER-FAMILY", *common, "--output", out], args.work / "family.skill.log", env)
        rows = _rows(out)
        res = json.loads((out / "result.json").read_text()) if (out / "result.json").is_file() else {}
        log = (res.get("data") or {}).get("log", {})
        record("family", {"exit": rc, "seconds": secs, "phenopacket_contract_errors": errors, "n_rows": len(rows),
                          "rank1_gene": rows[0]["gene_symbol"] if rows else None, "fgfr2_rank": _rank_of(rows, "FGFR2"),
                          "proband": log.get("proband"), "n_samples": log.get("n_samples"),
                          "phenopacket_given_to_exomiser": (res.get("data") or {}).get("phenopacket_given_to_exomiser"),
                          "pass": rc == 0 and log.get("n_samples") == 4 and bool(rows)})

    if "humanonly" in steps:
        cfg = inputs / "human_only.json"
        cfg.write_text(json.dumps({"hiphive_run_params": "human"}) + "\n", encoding="utf-8")
        out = args.work / "humanonly"
        rc, secs = _skill(["--vcf", examples / "Pfeiffer.vcf.gz", "--phenopacket", examples / "pfeiffer-phenopacket.yml", "--assembly", "GRCh37",
                           "--case-id", "PFEIFFER-HUMAN", "--config", cfg, *common, "--output", out], args.work / "humanonly.skill.log", env)
        rows = _rows(out)
        res = json.loads((out / "result.json").read_text()) if (out / "result.json").is_file() else {}
        nonzero = sorted({c for r in rows for c in ("mouse_pheno_score", "fish_pheno_score", "ppi_score") if r[c] > 0})
        record("humanonly", {"exit": rc, "seconds": secs, "n_rows": len(rows), "hiphive_sources": (res.get("summary") or {}).get("hiphive_sources"),
                             "hiphive_default": (res.get("summary") or {}).get("hiphive_default"), "rank1_gene": rows[0]["gene_symbol"] if rows else None,
                             "unrun_columns_above_zero": nonzero,
                             "pass": rc == 0 and (res.get("summary") or {}).get("hiphive_sources") == ["human"] and not nonzero})

    if "v2probe" in steps:
        v2 = _v2_from_v1(pf_v1, created)
        pp = inputs / "pfeiffer.phenopacket.v2.json"
        pp.write_text(json.dumps(v2, indent=2) + "\n", encoding="utf-8")
        work = args.work / "v2probe"
        (work / "output").mkdir(parents=True)
        analysis = work / "analysis.yml"
        defaults = json.loads((SKILL_DIR / "exo_defaults.json").read_text())
        analysis.write_text(runner.analysis_text(runner.analysis_document(defaults["analysis"]["value"], "")), encoding="utf-8")
        cmd = runner.java_command(java=args.java, xmx=defaults["java_xmx"]["value"], jar=args.exomiser_home / "exomiser-cli-15.1.0.jar",
                                  data_dir=args.exomiser_data, data_version=defaults["data_version"]["value"], assembly="hg19", analysis=analysis,
                                  vcf=examples / "Pfeiffer.vcf.gz", ped=None, sample=pp, out_dir=work / "output", prefix="v2probe")
        started = time.time()
        with open(work / "v2probe.log", "w", encoding="utf-8") as handle:
            rc = subprocess.run(cmd, stdout=handle, stderr=subprocess.STDOUT, cwd=work).returncode
        genes = work / "output" / "v2probe.genes.tsv"
        lines = genes.read_text().splitlines()[1:] if genes.is_file() else []
        first = lines[0].split("\t")[2] if lines else None
        tail = [line for line in (work / "v2probe.log").read_text(errors="replace").splitlines() if "ERROR" in line or "Exception" in line][:5]
        record("v2probe", {"exit": rc, "seconds": round(time.time() - started, 1), "n_gene_rows": len(lines), "rank1_gene": first,
                           "errors": tail, "exomiser_accepts_v2": rc == 0 and bool(lines)})

    if "cases" in steps:
        if args.cases is None:
            raise SystemExit("--cases is required for the step 'cases'")
        per, counts = [], {"top1": 0, "top5": 0, "top10": 0}
        case_dirs = sorted(d for d in args.cases.iterdir() if (d / "truth.json").is_file())
        for case in case_dirs:
            truth = json.loads((case / "truth.json").read_text())
            out = args.work / "cases" / case.name
            out.parent.mkdir(exist_ok=True)
            rc, secs = _skill(["--input", case, "--case-id", truth["case_id"], *common, "--output", out], args.work / "cases" / f"{case.name}.skill.log", env)
            rows = _rows(out)
            place = _gene_place(rows, _rank_of(rows, truth.get("gene_symbol"), truth.get("gene_id"))) if truth.get("planted", True) else None
            for k in (1, 5, 10):
                counts[f"top{k}"] += int(place is not None and place <= k)
            per.append({"case": case.name, "exit": rc, "seconds": secs, "truth_gene": truth.get("gene_symbol"), "gene_place": place, "n_rows": len(rows)})
            result["cases"] = per
            record("cases", {"n_cases": len(case_dirs), "done": len(per), **counts})
    result["finished"] = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    (args.out / "level2.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    ok = all(entry.get("pass", True) for entry in result["steps"].values())
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
