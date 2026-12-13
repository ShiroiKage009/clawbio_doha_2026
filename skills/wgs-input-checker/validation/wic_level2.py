#!/usr/bin/env python3
"""Level-2 validation of wgs-input-checker (PLAN.md 9.2, row 2).

Criterion: the real step 0.5 nf-core/raredisease outputs pass; a deliberately mislabelled
pedigree and a sample swap are each caught; a public aligned and annotated trio if one is
available.

Steps (all by default; choose with --steps):
  smoke_cut       the step 0.5 results folder with --cut-reference: accepted, contract files valid
  smoke_nocut     the same without --cut-reference: refused at the genome build check
  mislabel_peddy  the results folder with a wrong PED (ACC13778A3 as child of A1 and A2): caught
                  by peddy's ped_check read against the given PED
  mislabel_vcf    the wrong PED with explicit files and no peddy output: caught by the VCF estimates
  swap_smoke      the correct PED, the small-variant VCF with the columns of ACC13778A1 (child)
                  and ACC13778A3 (father) swapped, no peddy output: caught by the VCF estimates
  swap_demo_sex   the synthetic demo with the MOTHER and FATHER columns swapped: caught by the sex
                  estimate (the step 0.5 data has no chrX site outside peddy's PARs)
  hg002_sex       the VCF sex estimate alone on chrX and chrY of the GIAB HG002 v5.0q small-variant
                  benchmark (one male; a truth set, not a caller's output)

Uses only this skill's script and modules, bcftools for the chrX/chrY cut, and Python's gzip for
the swapped copies. Writes <out>/level2.json; working copies go under <work>.
"""

from __future__ import annotations

import argparse
import datetime
import gzip
import importlib.util
import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parents[1]
SCRIPT = SKILL_DIR / "wgs_input_checker.py"
SMOKE = Path("/data/runs/smoke-raredisease/results")
HG002 = Path("/data/refs/giab/benchmark/v5.0q/HG002_GRCh38_v5.0q_smvar.vcf.gz")
STEPS = ["smoke_cut", "smoke_nocut", "mislabel_peddy", "mislabel_vcf", "swap_smoke", "swap_demo_sex", "hg002_sex"]


def _load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def run_skill(args: list, out: Path) -> dict:
    if out.exists():
        shutil.rmtree(out)
    start = time.time()
    proc = subprocess.run([sys.executable, str(SCRIPT), *map(str, args), "--output", str(out)], capture_output=True, text=True)
    found = {"exit": proc.returncode, "seconds": round(time.time() - start, 1), "stderr_tail": proc.stderr[-600:], "stdout": proc.stdout.strip()}
    if (out / "result.json").is_file():
        result = json.loads((out / "result.json").read_text())
        found["summary"] = result["summary"]
        found["input_fails"] = [f"{i['check']} ({i['subject']}): {i['detail']}" for i in result["data"]["input_checks"] if i["status"] == "fail"]
    if (out / "qc.json").is_file():
        doc = json.loads((out / "qc.json").read_text())
        found["qc_overall"] = doc["overall_status"]
        found["qc_fails"] = [f"{c['check']} {'/'.join(c['sample_ids'])} {c['metric']}={c['value']} [{c['tool']}]: {c['detail']}" for c in doc["checks"] if c["status"] == "fail"]
    return found


def swap_columns(src: Path, dest: Path, a: str, b: str) -> None:
    """Copy a VCF, swapping the names of two sample columns in the #CHROM line only."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(src, "rt") as fin, gzip.open(dest, "wt") as fout:
        for line in fin:
            if line.startswith("#CHROM"):
                cols = line.rstrip("\n").split("\t")
                cols = [b if c == a else a if c == b else c for c in cols]
                line = "\t".join(cols) + "\n"
            fout.write(line)


def explicit_smoke(ped: Path, snv: Path) -> list:
    args = ["--ped", ped, "--snv-vcf", snv, "--cut-reference"]
    for sample in ("ACC13778A1", "ACC13778A2", "ACC13778A3"):
        args += ["--alignment", SMOKE / "alignment" / f"{sample}_sorted_md.bam"]
        args += ["--tool-output", SMOKE / "qc_bam" / f"{sample}_mosdepth.mosdepth.summary.txt"]
    return args


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--work", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--steps", default=",".join(STEPS))
    a = p.parse_args()
    steps = a.steps.split(",")
    a.work.mkdir(parents=True, exist_ok=True)
    a.out.mkdir(parents=True, exist_ok=True)
    wrong_ped = a.work / "mislabelled.ped"
    wrong_ped.write_text("#family_id\tsample_id\tfather\tmother\tsex\tphenotype\n"
                         "amusingmarmoset\tACC13778A1\t0\t0\t1\t1\namusingmarmoset\tACC13778A2\t0\t0\t2\t1\n"
                         "amusingmarmoset\tACC13778A3\tACC13778A1\tACC13778A2\t1\t2\n")
    right_ped = SMOKE / "pedigree" / "amusingmarmoset.ped"
    snv = SMOKE / "rank_and_filter" / "amusingmarmoset_snv_ranked_research.vcf.gz"
    record = {"date": datetime.date.today().isoformat(), "skill_head": subprocess.run(["git", "-C", str(SKILL_DIR), "rev-parse", "--short", "HEAD"],
              capture_output=True, text=True).stdout.strip(), "steps": {}}
    res = record["steps"]
    if "smoke_cut" in steps:
        r = run_skill(["--input", SMOKE, "--cut-reference"], a.work / "smoke_cut")
        r["pass"] = r["exit"] == 0 and r["summary"]["contract_errors"] == 0
        res["smoke_cut"] = r
    if "smoke_nocut" in steps:
        r = run_skill(["--input", SMOKE], a.work / "smoke_nocut")
        r["pass"] = r["exit"] == 1 and any(f.startswith("genome build") for f in r.get("input_fails", []))
        res["smoke_nocut"] = r
    if "mislabel_peddy" in steps:
        r = run_skill(["--input", SMOKE, "--cut-reference", "--ped", wrong_ped], a.work / "mislabel_peddy")
        r["pass"] = r["exit"] == 0 and r["qc_overall"] == "fail" and any("relatedness" in f and "[peddy]" in f for f in r["qc_fails"])
        res["mislabel_peddy"] = r
    if "mislabel_vcf" in steps:
        r = run_skill(explicit_smoke(wrong_ped, snv), a.work / "mislabel_vcf")
        r["pass"] = r["exit"] == 0 and r["qc_overall"] == "fail" and any("VCF estimate" in f for f in r["qc_fails"])
        res["mislabel_vcf"] = r
    if "swap_smoke" in steps:
        swapped = a.work / "swap" / "amusingmarmoset_snv_ranked_research.vcf.gz"
        swap_columns(snv, swapped, "ACC13778A1", "ACC13778A3")
        r = run_skill(explicit_smoke(right_ped, swapped), a.work / "swap_smoke")
        r["pass"] = r["exit"] == 0 and r["qc_overall"] == "fail" and any("VCF estimate" in f for f in r["qc_fails"])
        res["swap_smoke"] = r
    if "swap_demo_sex" in steps:
        demo = SKILL_DIR / "demo" / "democase"
        swapped = a.work / "swap_demo" / "democase_snv_ranked_research.vcf.gz"
        swap_columns(demo / "rank_and_filter" / "democase_snv_ranked_research.vcf.gz", swapped, "MOTHER", "FATHER")
        args = ["--ped", demo / "pedigree" / "democase.ped", "--snv-vcf", swapped]
        r = run_skill(args, a.work / "swap_demo_sex")
        r["pass"] = r["exit"] == 0 and sum(f.startswith("sex ") for f in r["qc_fails"]) == 2
        res["swap_demo_sex"] = r
    if "hg002_sex" in steps:
        cut = a.work / "hg002" / "HG002_chrXY.vcf.gz"
        cut.parent.mkdir(parents=True, exist_ok=True)
        start = time.time()
        subprocess.run(["bcftools", "view", "-r", "chrX,chrY", "-Oz", "-o", str(cut), str(HG002)], check=True)
        defaults = _load("wic_config").load_defaults(None)
        ped = [{"family_id": "HG002", "individual_id": "HG002", "paternal_id": "0", "maternal_id": "0", "sex": "1", "phenotype": "1"}]
        stats = _load("wic_estimates").estimate_vcf(cut, ped, defaults)
        checks = _load("wic_estimates").checks_from(stats, ped, defaults, source_file=cut.name, tool_version="level2")
        sex = [c for c in checks if c["check"] == "sex"]
        res["hg002_sex"] = {"seconds": round(time.time() - start, 1), "counts": stats["sex"],
                            "checks": sex, "note": "recorded, not scored: a benchmark truth set has no hom-ref records and writes haploid "
                            "chrX calls as partial diploid genotypes"}
    (a.out / "level2.json").write_text(json.dumps(record, indent=2, default=str) + "\n")
    for name, r in res.items():
        print(name, "pass" if r.get("pass") else ("recorded" if "pass" not in r else "FAIL"))
    return 0 if all(r.get("pass", True) for r in res.values()) else 1


if __name__ == "__main__":
    sys.exit(main())
