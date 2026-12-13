#!/usr/bin/env python3
"""Level-2 validation of rna-evidence-linker (PLAN.md 9.2, row 9), version 0.1.2.

The criterion: "The three rule cases: outlier with a fitting variant; expressed gene,
predicted splice variant, no outlier; gene not expressed in blood."

Since 13 December 2026 the skill reads the expression rows of outliers.tsv and no other:
the project's only writer of the table, rna-expression-outliers, writes expression rows,
and a splicing or allelic table written by hand is not an accepted input (contracts/
README.md, "RNA evidence and the tested set"). The second rule case therefore has no
splicing test behind it and must come out not assessable, never against. This script
checks four things through the skill's CLI:

1. **Accepted set.** A seeded synthetic set of expression rows in the layout skill 8
   writes (``gene_id`` the Ensembl identifier, one adjusted p-value, no effect cut-off),
   with many instances of each rule case and of controls, each case with distractor
   lines. Every row's outcome, reason, value and tier is compared with what the case was
   built for; two runs must write the same bytes.
2. **Hand-written set.** The seeded synthetic set that validated 0.1.1 (14 scenarios
   built on splicing lines), unchanged. The skill must write for it exactly the rows it
   writes for the same table without its splicing lines, count every such line as not
   read, cite none of them and write no row against.
3. Optionally (``--drop-results``), the tables of one sample of a real nf-core/drop run,
   converted to outliers.tsv: a hand conversion, which is the excluded kind of input. No
   splicing or allelic line may be read and no row may be against, with or without a
   synthetic ``gene_split_reads``.
4. Optionally (``--skill8-outliers``), a table that rna-expression-outliers wrote from a
   real fit: the skill must read it without a contract error and write evidence for the
   proband's called gene from its own line.

Real output is read where it is and never copied into the repository; everything is
written under ``--output``.

Usage::

    uv run python skills/rna-evidence-linker/validation/rel_level2.py --output /data/runs/rel-level2-r4 \\
        [--per-case 12] [--seed 20261206] \\
        [--drop-results /data/runs/smoke-drop/results/processed_results --drop-sample HG00106 \\
         --drop-schema /data/containers/nextflow/assets/.repos/nf-core/drop/clones/<commit of tag 1.0.0>/nextflow_schema.json] \\
        [--skill8-outliers /data/runs/reo-level2/output_gtf/outliers.tsv]
"""

from __future__ import annotations

import argparse
import copy
import csv
import gzip
import hashlib
import importlib.util
import json
import random
import subprocess
import sys
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parents[1]
SD = SKILL_DIR / "schemas"


def _load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


cio = _load("rel_contract_io")
DEFAULTS = {k: v["value"] for k, v in json.loads((SKILL_DIR / "rel_defaults.json").read_text()).items() if not k.startswith("_")}
FLANK = DEFAULTS["junction_flank_bp"]
MAX_SPAN = DEFAULTS["junction_max_span_bp"]
GSR_MIN = next(e["cutoff"] for e in DEFAULTS["read_support"] if e["statistic"] == "gene_split_reads")
JTC_MIN = next(e["cutoff"] for e in DEFAULTS["read_support"] if e["statistic"] == "junction_total_counts")
# Walker 2023 (https://doi.org/10.1016/j.ajhg.2023.06.002), Table 1: '>=0.2' is 'moderate
# evidence (spliceogenicity)'. Written here, not read from the defaults, so that a changed
# default cannot move the expected outcomes with it.
SPLICE_MIN = 0.2
if DEFAULTS["splice_candidate_min"] != SPLICE_MIN:
    raise SystemExit("the defaults no longer hold the plan's splicing-candidate threshold of 0.2; the expected outcomes of this script assume it")
STRONG, MODERATE = "strong", "moderate"
# The decision of 13 December 2026, written here and not read from the skill: the kinds of
# row that are read, and the kinds that are not.
READ_KINDS = ("expression",)
NOT_READ_KINDS = ("splicing", "allelic")
SILENT = ("not_assessable", 0.0, "")


def gene(n: int) -> tuple[str, str, str]:
    return f"HGNC:9999990{n}", f"FAKE{n}", f"ENSG9999999990{n}"


def outlier(case: str, n: int, kind: str, called: bool, role: str = "proband", **kw) -> dict:
    gid, sym, ens = gene(n)
    row = dict.fromkeys(cio.load_schema("outliers", SD)["x-columns"])
    row.update(case_id=case, sample_id="P1" if role == "proband" else "M1", sample_role=role, gene_mapped=True, gene_id=gid,
               gene_symbol=sym, ensembl_gene_id=ens, other_gene_names=[], outlier_type=kind, is_outlier=called, genome_build="GRCh38",
               p_value=1e-7 if called else 0.6, padj=0.001 if called else 1.0)
    if kind == "splicing":
        row.update(padj_used="padj_gene", padj_cutoff=0.1, effect_cutoff=0.3, effect_metric="deltaPsi", effect_size=-0.4 if called else 0.01,
                   p_value_gene=1e-7 if called else 0.8, padj_gene=0.001 if called else 1.0, strand="+", junction_counts=12, junction_total_counts=50,
                   tool="FRASER", tool_version="synthetic")
    else:
        row.update(padj_used="padj", padj_cutoff=0.05, effect_metric="zScore", effect_size=-4.5 if called else 0.1, raw_counts=200, norm_counts=210.0,
                   tool="OUTRIDER", tool_version="synthetic")
    row.update(kw)
    return row


def candidate(case: str, n: int, pos: int, score, consequence: str, symbol: str | None = None) -> dict:
    gid, sym, ens = gene(n)
    row = dict.fromkeys(cio.load_schema("candidates", SD)["x-columns"])
    row.update(case_id=case, gene_id=gid, gene_symbol=symbol or sym, ensembl_gene_id=ens, moi="AD", genome_build="GRCh38", variant_key=f"{n}-{pos}-A-G",
               proband_genotype="0/1", consequence=consequence, spliceai_score=score, spliceai_source="synthetic" if score is not None else None)
    return row


def blood(case: str, n: int, status: str) -> dict:
    gid, sym, ens = gene(n)
    return {"case_id": case, "gene_id": gid, "gene_symbol": sym, "ensembl_gene_id": ens, "blood_status": status,
            "tpm": {"expressed": 10.0, "not_expressed": 0.1}.get(status), "source": "synthetic whole-blood reference",
            "source_release": "synthetic-1", "retrieved": "2026-12-06"}


# ------------------------------------------ 1. the accepted set: expression rows only

# scenario -> the row it is built for: outcome, reason, value, tier. The first four are the
# rule cases of PLAN.md 9.2 row 9 as the decision of 13 December 2026 leaves them (the
# first split by the kind of variant the outlier fits); the others are controls.
ACCEPTED = {
    "fit_expression": ("positive", "called_expression", 1.0, MODERATE),
    "fit_expression_splice_candidate": ("positive", "called_expression", 1.0, MODERATE),
    "predicted_no_outlier": ("not_assessable", "not_tested", 0.0, ""),
    "not_expressed": ("not_assessable", "not_expressed", 0.0, ""),
    "control_no_reference": ("not_assessable", "not_tested", 0.0, ""),
    "control_wrong_direction": ("no_effect", "called_not_fitting", 0.0, ""),
    "control_missense_call": ("no_effect", "called_not_fitting", 0.0, ""),
    "control_no_effect_size": ("not_assessable", "called_not_comparable", 0.0, ""),
    "control_not_in_table": ("not_assessable", "not_tested", 0.0, ""),
    "control_relative_only": ("not_assessable", "not_tested", 0.0, ""),
    "control_other_identifier": ("not_assessable", "called_under_other_identifier", 0.0, ""),
}
TRUNCATING = ["stop_gained", "frameshift_truncation"]


def expression(case: str, n: int, called: bool, role: str = "proband", **kw) -> dict:
    """An expression row as skill 8 writes it: gene_id is the Ensembl identifier."""
    return outlier(case, n, "expression", called, role, **{"gene_id": gene(n)[2], **kw})


def build_accepted(rnd: random.Random, per_case: int) -> tuple[list, list, list, dict]:
    outliers, cands, bloods, expected = [], [], [], {}
    for scenario, wanted in ACCEPTED.items():
        for i in range(per_case):
            case = f"L2-{scenario.replace('_', '-')}-{i:03d}"
            pos = 5_000_000 + rnd.randrange(0, 900_000)
            lower = -round(rnd.uniform(2.0, 12.0), 2)
            splice_score = rnd.choice([SPLICE_MIN, round(rnd.uniform(SPLICE_MIN, 1.0), 3)])
            # Distractors in every case: a call of the proband in another gene, and a relative's call in the candidate's gene.
            outliers.append(expression(case, 2, True))
            outliers.append(expression(case, 1, True, role="relative"))
            status, cand = "expressed", None
            if scenario == "fit_expression":
                outliers.append(expression(case, 1, True, effect_size=lower, raw_counts=rnd.randrange(0, 50)))
                cand = candidate(case, 1, pos, rnd.choice([None, 0.01]), rnd.choice(TRUNCATING))
                status = rnd.choice(["expressed", "unknown", "not_expressed", None])
            elif scenario == "fit_expression_splice_candidate":
                outliers.append(expression(case, 1, True, effect_size=lower))
                cand = candidate(case, 1, pos, splice_score, rnd.choice(["splice_region_variant", "intron_variant", "synonymous_variant"]))
                status = rnd.choice(["expressed", "unknown", "not_expressed", None])
            elif scenario in ("predicted_no_outlier", "not_expressed", "control_no_reference"):
                outliers.append(expression(case, 1, False, raw_counts=rnd.randrange(100, 5000)))
                cand = candidate(case, 1, pos, splice_score, "splice_region_variant")
                status = {"predicted_no_outlier": "expressed", "not_expressed": "not_expressed"}.get(scenario, rnd.choice(["unknown", None]))
            elif scenario == "control_wrong_direction":
                outliers.append(expression(case, 1, True, effect_size=-lower))
                cand = candidate(case, 1, pos, rnd.choice([None, 0.01]), rnd.choice(TRUNCATING))
            elif scenario == "control_missense_call":
                outliers.append(expression(case, 1, True, effect_size=rnd.choice([lower, -lower])))
                cand = candidate(case, 1, pos, rnd.choice([None, 0.0, 0.1, 0.19]), "missense_variant")
            elif scenario == "control_no_effect_size":
                outliers.append(expression(case, 1, True, effect_size=None, effect_metric=None))
                cand = candidate(case, 1, pos, rnd.choice([None, 0.01]), rnd.choice(TRUNCATING))
            elif scenario == "control_not_in_table":
                cand = candidate(case, 1, pos, splice_score, "splice_region_variant")
            elif scenario == "control_relative_only":
                outliers.append(expression(case, 1, False))
                cand = candidate(case, 1, pos, None, rnd.choice(TRUNCATING))
            else:  # control_other_identifier: the candidate does not carry the Ensembl identifier the table is keyed by
                outliers.append(expression(case, 1, True, effect_size=lower))
                cand = candidate(case, 1, pos, None, rnd.choice(TRUNCATING))
                cand["ensembl_gene_id"] = None
            cands.append(cand)
            if status is not None:
                bloods.append(blood(case, 1, status))
            expected[case] = wanted
    return outliers, cands, bloods, expected


# ------------------------------- 2. the hand-written set: the synthetic set of 0.1.1

# scenario -> the row 0.1.1 wrote for it, when splicing and allelic lines were read. Kept
# to show what the set was built for. Under the decision only fit_expression keeps its
# row: every other scenario rests on a splicing line and must be silent.
HAND_0_1_1 = {
    "fit_splicing": ("positive", "called_splicing", 1.0, STRONG),
    "fit_expression": ("positive", "called_expression", 1.0, MODERATE),
    "covered_predicted": ("negative", "covered_no_outlier_predicted", -0.5, MODERATE),
    "not_expressed": ("not_assessable", "not_expressed", 0.0, ""),
    "control_position_only": ("positive", "called_splicing_position_only", 0.5, STRONG),
    "control_inside_junction": ("positive", "called_splicing_inside_junction", 0.5, STRONG),
    "control_no_reference": ("negative", "covered_no_outlier_predicted", -0.5, MODERATE),
    "control_not_candidate": ("no_effect", "covered_no_outlier", 0.0, ""),
    "control_under_covered": ("not_assessable", "under_covered", 0.0, ""),
    "control_far_junction": ("not_assessable", "junction_not_near", 0.0, ""),
    "control_junction_no_reads": ("not_assessable", "junction_under_covered", 0.0, ""),
    "control_long_junction": ("not_assessable", "junction_too_long", 0.0, ""),
    "control_long_called_missense": ("no_effect", "called_not_fitting", 0.0, ""),
    "control_same_junction_other_gene": ("not_assessable", None, 0.0, ""),
}


def junction_at(rnd: random.Random, pos: int, distance: int, width: int) -> dict:
    """A junction on contig 1 whose nearer end is exactly ``distance`` bases from the
    variant at ``pos``, placed on a drawn side: after the variant, before it, or around it
    with the variant just inside one end (only when the junction is wide enough for the
    other end to be farther away)."""
    sides = ["after", "before"] + (["inside_start", "inside_end"] if width >= 2 * distance + 1 else [])
    side = rnd.choice(sides)
    if side == "after":
        start = pos + distance
    elif side == "before":
        start = pos - distance - width + 1
    elif side == "inside_start":
        start = pos - distance
    else:
        start = pos + distance - width + 1
    return dict(contig="1", start=start, end=start + width - 1)


def junction_around(rnd: random.Random, pos: int, least: int, most: int) -> dict:
    """A junction on contig 1 that contains the variant, each end between ``least`` and
    ``most`` bases from it."""
    return dict(contig="1", start=pos - rnd.randrange(least, most + 1), end=pos + rnd.randrange(least, most + 1))


def build_hand(rnd: random.Random, per_case: int) -> tuple[list, list, list, dict]:
    """The rows of the three tables as the level-2 script of 0.1.1 built them (same draws
    in the same order), and, per case, the row the decision of 13 December 2026 allows:
    evidence for from a called expression outlier, and silence everywhere else, with the
    reason the blood status gives."""
    outliers, cands, bloods, expected = [], [], [], {}
    for scenario in HAND_0_1_1:
        for i in range(per_case):
            case = f"L2-{scenario.replace('_', '-')}-{i:03d}"
            pos = 5_000_000 + rnd.randrange(0, 900_000)
            gsr_high = rnd.choice([GSR_MIN, rnd.randrange(GSR_MIN, 5000)])
            jtc_high = rnd.choice([JTC_MIN, rnd.randrange(JTC_MIN, 600)])
            # A near case is decided by the flank: the nearer end is 0, 1, one short of the flank or exactly the flank away.
            near = junction_at(rnd, pos, rnd.choice([0, 1, FLANK - 1, FLANK]), rnd.choice([2, 500, 5_000, MAX_SPAN]))
            covered = dict(gene_split_reads=gsr_high, junction_total_counts=jtc_high, **near)
            # Distractors in every case: a relative's call in the gene at the same junction, a call in another gene, and
            # an unmapped line that carries the candidate gene's name, covered and at the variant, which supports nothing.
            outliers.append(outlier(case, 1, "splicing", True, role="relative", gene_split_reads=gsr_high, **near))
            outliers.append(outlier(case, 2, "splicing", True, contig="2", start=5000, end=5600, gene_split_reads=900))
            unmapped = outlier(case, 1, "splicing", False, contig="1", start=pos + 5, end=pos + 605, gene_split_reads=900, junction_total_counts=90)
            unmapped.update(gene_mapped=False, gene_id=None, ensembl_gene_id=None)
            outliers.append(unmapped)
            status, symbol = "expressed", None
            if scenario == "fit_splicing":
                outliers.append(outlier(case, 1, "splicing", True, gene_split_reads=rnd.choice([None, 0, 7, 99, gsr_high]), junction_total_counts=rnd.choice([0, 3, jtc_high]), **near))
                score, consequence = rnd.choice([(SPLICE_MIN, "missense_variant"), (0.3, "splice_region_variant"), (0.9, "synonymous_variant"), (None, "splice_donor_variant"), (0.05, "splice_acceptor_variant")])
                cands.append(candidate(case, 1, pos, score, consequence))
                status = rnd.choice(["expressed", "unknown", "not_expressed"])
            elif scenario == "control_position_only":
                outliers.append(outlier(case, 1, "splicing", True, gene_split_reads=rnd.choice([None, 0, gsr_high]), **near))
                cands.append(candidate(case, 1, pos, rnd.choice([None, 0.0, 0.05, 0.1, 0.19]), rnd.choice(["missense_variant", "synonymous_variant", "splice_region_variant"])))
                status = rnd.choice(["expressed", "unknown", "not_expressed"])
            elif scenario == "control_inside_junction":
                outliers.append(outlier(case, 1, "splicing", True, gene_split_reads=gsr_high, **junction_around(rnd, pos, FLANK + 1, MAX_SPAN // 2 - 1)))
                cands.append(candidate(case, 1, pos, rnd.choice([SPLICE_MIN, 0.6]), "intron_variant"))
            elif scenario == "fit_expression":
                outliers.append(outlier(case, 1, "expression", True, raw_counts=rnd.randrange(0, 50)))
                cands.append(candidate(case, 1, pos, rnd.choice([None, 0.01]), rnd.choice(["stop_gained", "frameshift_truncation"])))
                status = rnd.choice(["expressed", "unknown", "not_expressed"])
            elif scenario in ("covered_predicted", "not_expressed", "control_no_reference"):
                outliers.append(outlier(case, 1, "splicing", False, **covered))
                outliers.append(outlier(case, 1, "expression", False))
                cands.append(candidate(case, 1, pos, rnd.choice([SPLICE_MIN, round(rnd.uniform(SPLICE_MIN, 1.0), 3)]), "splice_region_variant"))
                status = {"covered_predicted": "expressed", "not_expressed": "not_expressed"}.get(scenario, rnd.choice(["unknown", None]))
            elif scenario == "control_not_candidate":
                outliers.append(outlier(case, 1, "splicing", False, **covered))
                cands.append(candidate(case, 1, pos, rnd.choice([None, 0.0, 0.1, 0.19]), "missense_variant"))
            elif scenario == "control_under_covered":
                outliers.append(outlier(case, 1, "splicing", False, **dict(covered, gene_split_reads=rnd.choice([None, 0, GSR_MIN - 1]))))
                cands.append(candidate(case, 1, pos, 0.8, "splice_region_variant"))
            elif scenario == "control_far_junction":
                # one base beyond the flank, farther, or deep inside a junction: never near
                far = (junction_around(rnd, pos, FLANK + 1, 40_000) if i % 3 == 2
                       else junction_at(rnd, pos, FLANK + 1 + (0 if i % 3 == 0 else rnd.randrange(1, 10_000)), 500))
                outliers.append(outlier(case, 1, "splicing", False, gene_split_reads=gsr_high, junction_total_counts=jtc_high, **far))
                cands.append(candidate(case, 1, pos, 0.8, "splice_region_variant"))
            elif scenario == "control_junction_no_reads":
                outliers.append(outlier(case, 1, "splicing", False, **dict(covered, gene_split_reads=5000, junction_counts=0, junction_total_counts=rnd.choice([0, 0, JTC_MIN - 1]))))
                cands.append(candidate(case, 1, pos, 0.8, "splice_region_variant"))
            elif scenario == "control_long_junction":
                # one base over the limit, or the 2,445,977 bases of the real table's widest junction; an end at the variant, reads in plenty
                long = junction_at(rnd, pos, rnd.choice([0, 1, FLANK]), rnd.choice([MAX_SPAN + 1, 2_445_977]))
                outliers.append(outlier(case, 1, "splicing", False, gene_split_reads=5000, junction_total_counts=585, **long))
                cands.append(candidate(case, 1, pos, 0.8, "splice_region_variant"))
            elif scenario == "control_long_called_missense":
                outliers.append(outlier(case, 1, "splicing", True, gene_split_reads=5000, **junction_around(rnd, pos, MAX_SPAN, 1_200_000)))
                cands.append(candidate(case, 1, pos, rnd.choice([None, 0.0]), "missense_variant"))
            else:  # control_same_junction_other_gene: the candidate's symbol is not the tool's
                symbol = "NEWSYM1"
                outliers.append(outlier(case, 1, "splicing", False, **covered))
                named = i % 2 == 0
                outliers.append(outlier(case, 2, "splicing", True, other_gene_names=[gene(1)[1]] if named else [], **near))
                cands.append(candidate(case, 1, pos, 0.8, "splice_region_variant", symbol=symbol))
            if status is not None:
                bloods.append(blood(case, 1, status))
            if scenario == "fit_expression":
                expected[case] = HAND_0_1_1["fit_expression"]
            else:
                expected[case] = ("not_assessable", "not_expressed" if status == "not_expressed" else "not_tested", 0.0, "")
    return outliers, cands, bloods, expected


# ------------------------------------------------------------------ running the skill


def write(folder: Path, outliers: list, cands: list, bloods: list) -> None:
    folder.mkdir(parents=True, exist_ok=True)
    for rows, contract, name in ((outliers, "outliers", "outliers.tsv"), (cio.sorted_rows(cands, cio.load_schema("candidates", SD)), "candidates", "candidates.tsv"),
                                 (bloods, "blood-expression", "blood_expression.tsv")):
        schema = cio.load_schema(contract, SD)
        problems = cio.validate_rows(rows, schema)
        if problems:
            raise SystemExit(f"{name}: {problems[0]}")
        cio.write_tsv(rows, schema, folder / name)


def run_skill(inputs: Path, out: Path, outliers: Path | None = None) -> subprocess.CompletedProcess:
    command = [sys.executable, str(SKILL_DIR / "rna_evidence_linker.py"), "--input", str(inputs), "--output", str(out), "--retrieved", "2026-12-06"]
    if outliers is not None:
        command += ["--outliers", str(outliers)]
    return subprocess.run(command, capture_output=True, text=True, timeout=3600)


def read_links(path: Path) -> list[dict]:
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def count_kinds(rows: list[dict]) -> dict:
    """Per kind that is not read: the rows built and how many of them are called."""
    return {kind: {"rows": sum(1 for r in rows if r["outlier_type"] == kind), "called": sum(1 for r in rows if r["outlier_type"] == kind and r["is_outlier"])} for kind in NOT_READ_KINDS}


def kinds_cited(out: Path) -> list[str]:
    """The outlier_type of every line of the outlier table that an evidence row cites or
    that the links table says a row looked at."""
    quotes = [s["quote"] for row in cio.read_jsonl(out / "evidence.jsonl") for s in row["sources"] if s["contract"].startswith("outliers/")]
    for link in read_links(out / "tables" / "rna_links.tsv"):
        quotes += [entry["quote"] for entry in json.loads(link["looked_at"]) if entry["id"].endswith("outliers.tsv")]
    return sorted({quote.split("\t")[8] for quote in quotes})


def without_table_checksum(rows: list[dict]) -> list[dict]:
    rows = copy.deepcopy(rows)
    for row in rows:
        for source in row["sources"]:
            if source["contract"].startswith("outliers/"):
                source.pop("sha256")
    return rows


def compare(out: Path, expected: dict) -> tuple[dict, list]:
    by_case: dict[str, list[dict]] = {}
    for link in read_links(out / "tables" / "rna_links.tsv"):
        by_case.setdefault(link["case_id"], []).append(link)
    tally: dict[str, list[int]] = {}
    mismatches = []
    for case, wanted in sorted(expected.items()):
        got = [(link["outcome"], link["reason"], float(link["value"]), link["tier"]) for link in by_case.get(case, [])]
        ok = got == [wanted]
        tally.setdefault(case.rsplit("-", 1)[0], [0, 0])[0 if ok else 1] += 1
        if not ok:
            mismatches.append({"case": case, "expected": list(wanted), "got": got})
    return tally, mismatches


def row_checks(out: Path, inputs: Path) -> dict:
    rows = cio.read_jsonl(out / "evidence.jsonl")
    files = {p.name: p for p in inputs.iterdir()}
    summary = json.loads((out / "result.json").read_text())["summary"]
    return {
        "n_rows": len(rows), "n_rows_against": sum(1 for r in rows if r["value"] < 0),
        "not_assessable_rows_with_a_value": sum(1 for r in rows if not r["assessable"] and (r["value"] != 0 or r["tier"] is not None)),
        "tags_of_counted_rows": sorted({tag for r in rows if r["value"] != 0 for tag in r["basis"]}),
        "kinds_cited_or_looked_at": kinds_cited(out), "check_file_sources_again": cio.check_file_sources(rows, files, SD)[:5],
        "outlier_types_read": summary["outlier_types_read"], "outlier_rows_not_read": summary["outlier_rows_not_read"],
        "warned_of_rows_not_read": any("not read" in warning for warning in summary["warnings"]),
    }


def rows_ok(checks: dict) -> bool:
    return (checks["n_rows_against"] == 0 and checks["not_assessable_rows_with_a_value"] == 0 and checks["tags_of_counted_rows"] in ([], ["rna_expression_outlier"])
            and set(checks["kinds_cited_or_looked_at"]) <= set(READ_KINDS) and not checks["check_file_sources_again"] and checks["outlier_types_read"] == list(READ_KINDS))


def accepted_set(args, out: Path) -> dict:
    outliers, cands, bloods, expected = build_accepted(random.Random(args.seed), args.per_case)
    inputs = out / "accepted" / "inputs"
    write(inputs, outliers, cands, bloods)
    first, second = run_skill(inputs, out / "accepted" / "run1"), run_skill(inputs, out / "accepted" / "run2")
    if first.returncode or second.returncode:
        raise SystemExit(f"skill failed: {first.stderr[-1000:]} {second.stderr[-1000:]}")
    tally, mismatches = compare(out / "accepted" / "run1", expected)
    identical = (out / "accepted" / "run1" / "evidence.jsonl").read_bytes() == (out / "accepted" / "run2" / "evidence.jsonl").read_bytes()
    checks = row_checks(out / "accepted" / "run1", inputs)
    nothing_unread = checks["outlier_rows_not_read"] == {kind: {"rows": 0, "called": 0} for kind in NOT_READ_KINDS} and not checks["warned_of_rows_not_read"]
    return {"n_cases": len(expected), "per_scenario_pass_fail": tally, "mismatches": mismatches, "two_runs_identical": identical, **checks,
            "inputs_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(inputs.iterdir())},
            "as_expected": not mismatches and identical and rows_ok(checks) and nothing_unread}


def hand_written_set(args, out: Path) -> dict:
    outliers, cands, bloods, expected = build_hand(random.Random(args.seed), args.per_case)
    inputs, kept = out / "hand_written" / "inputs", out / "hand_written" / "inputs_expression_rows_only"
    write(inputs, outliers, cands, bloods)
    write(kept, [row for row in outliers if row["outlier_type"] in READ_KINDS], cands, bloods)
    full, plain = run_skill(inputs, out / "hand_written" / "run_full_table"), run_skill(kept, out / "hand_written" / "run_expression_rows_only")
    if full.returncode or plain.returncode:
        raise SystemExit(f"skill failed: {full.stderr[-1000:]} {plain.stderr[-1000:]}")
    tally, mismatches = compare(out / "hand_written" / "run_full_table", expected)
    checks = row_checks(out / "hand_written" / "run_full_table", inputs)
    same = (without_table_checksum(cio.read_jsonl(out / "hand_written" / "run_full_table" / "evidence.jsonl"))
            == without_table_checksum(cio.read_jsonl(out / "hand_written" / "run_expression_rows_only" / "evidence.jsonl")))
    built = count_kinds(outliers)
    counted = checks["outlier_rows_not_read"] == built and checks["warned_of_rows_not_read"] and "not read" in full.stderr
    return {"n_cases": len(expected), "rows_built_by_kind": {kind: sum(1 for r in outliers if r["outlier_type"] == kind) for kind in READ_KINDS + NOT_READ_KINDS},
            "rows_not_read_as_built": built, "per_scenario_pass_fail": tally, "mismatches": mismatches,
            "same_rows_as_the_table_without_its_splicing_and_allelic_lines": same, **checks,
            "inputs_sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(inputs.iterdir())},
            "as_expected": not mismatches and same and rows_ok(checks) and counted}


# ----------------------------------------------------------- 3. real nf-core/drop layout


def _num(text: str | None):
    if text in (None, "", "NA", "NaN", "nan", "Inf", "-Inf"):
        return None
    value = float(text)
    return int(value) if value.is_integer() and "." not in text and "e" not in text.lower() else value


def drop_defaults(schema_path: Path) -> dict:
    """The cut-off defaults of nf-core/drop, read from its nextflow_schema.json."""
    found = {}

    def walk(node):
        for key, value in node.items():
            if isinstance(value, dict):
                if "default" in value and key.endswith(("_cutoff",)):
                    found[key] = value["default"]
                walk(value)
    walk(json.loads(schema_path.read_text()))
    return found


def convert_drop(results: Path, sample: str, cutoffs: dict, case: str) -> list[dict]:
    """outliers/0.9 rows for one sample from FRASER's results_gene_all.tsv, OUTRIDER's
    OUTRIDER_results.tsv and MAE's MAE_results_all_*.tsv.gz, called at the given cut-offs.
    gene_split_reads stays empty: no DROP table holds it. This is a conversion by hand of
    DROP's tables: the kind of table the project does not accept."""
    columns = cio.load_schema("outliers", SD)["x-columns"]
    mapping: dict[str, set[str]] = {}
    for path in results.glob("mae/gene_name_mapping*.tsv"):
        with path.open() as handle:
            for record in csv.DictReader(handle):
                mapping.setdefault(record["gene_name"], set()).add(record["gene_id"].split(".")[0])
    rows = []

    def base(kind, symbol, ensembl, tool):
        row = dict.fromkeys(columns)
        mapped = ensembl is not None
        row.update(case_id=case, sample_id=sample, sample_role="proband", gene_mapped=mapped, gene_id=ensembl, gene_symbol=symbol,
                   ensembl_gene_id=ensembl, other_gene_names=[], outlier_type=kind, genome_build="GRCh37", tool=tool, tool_version="nf-core/drop 1.0.0")
        return row

    def one_id(symbol):
        ids = mapping.get(symbol, set())
        return next(iter(ids)) if len(ids) == 1 else None

    def contig(name):
        return name[3:] if name.startswith("chr") else name

    fraser = next(results.glob("aberrant_splicing/results/*/fraser/fraser/results_gene_all.tsv"))
    with fraser.open() as handle:
        records = [r for r in csv.DictReader(handle, delimiter="\t") if r["sampleID"] == sample]
    by_junction: dict[tuple, set] = {}
    for r in records:
        by_junction.setdefault((r["seqnames"], r["start"], r["end"], r["strand"]), set()).add(r["hgncSymbol"])
    for r in records:
        row = base("splicing", r["hgncSymbol"], one_id(r["hgncSymbol"]), "FRASER")
        others = sorted(by_junction[(r["seqnames"], r["start"], r["end"], r["strand"])] - {r["hgncSymbol"]})
        row.update(padj_used="padj_gene", padj_cutoff=cutoffs["as_padj_cutoff"], effect_cutoff=cutoffs["as_delta_psi_cutoff"], effect_metric="deltaPsi",
                   effect_size=_num(r["deltaPsi"]), contig=contig(r["seqnames"]), start=int(r["start"]), end=int(r["end"]), strand=r["strand"],
                   p_value=_num(r["pValue"]), padj=_num(r["padjust"]), p_value_gene=_num(r["pValueGene"]), padj_gene=_num(r["padjustGene"]),
                   junction_counts=_num(r["counts"]), junction_total_counts=_num(r["totalCounts"]), other_gene_names=others)
        rows.append(row)
    outrider = next(results.glob("aberrant_expression/*/outrider/outrider/OUTRIDER_results.tsv"))
    with outrider.open() as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            if r["sampleID"] != sample:
                continue
            row = base("expression", r["hgncSymbol"], r["geneID"].split(".")[0], "OUTRIDER")
            z_cut = cutoffs["ae_z_score_cutoff"]
            row.update(padj_used="padj", padj_cutoff=cutoffs["ae_padj_cutoff"], effect_cutoff=z_cut if z_cut else None, effect_metric="zScore",
                       effect_size=_num(r["zScore"]), p_value=_num(r["pValue"]), padj=_num(r["padjust"]), raw_counts=_num(r["rawcounts"]), norm_counts=_num(r["normcounts"]))
            rows.append(row)
    mae = next(results.glob("mae/mae/MAE_results_all_*.tsv.gz"))
    with gzip.open(mae, "rt") as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            if r["ID"] != sample:
                continue
            row = base("allelic", r["gene_name"], one_id(r["gene_name"]), "MAE")
            key = f"{contig(r['contig'])}-{r['position']}-{r['refAllele']}-{r['altAllele']}"
            row.update(padj_used="padj", padj_cutoff=cutoffs["mae_padj_cutoff"], effect_cutoff=cutoffs["mae_allelic_ratio_cutoff"], effect_metric="altRatio",
                       effect_size=_num(r["altRatio"]), contig=contig(r["contig"]), start=int(r["position"]), end=int(r["position"]), variant_key=key,
                       p_value=_num(r["pvalue"]), padj=_num(r["padj"]), ref_count=_num(r["refCount"]), alt_count=_num(r["altCount"]),
                       other_gene_names=sorted({n for n in r["other_names"].split(",") if n} - {r["gene_name"]}))
            rows.append(row)
    for row in rows:
        used = row.get(row["padj_used"])
        effect, cut = row.get("effect_size"), row.get("effect_cutoff")
        row["is_outlier"] = used is not None and used <= row["padj_cutoff"] and (cut is None or (effect is not None and abs(effect) >= cut))
    return rows


FILLED_GENE_SPLIT_READS = 500  # synthetic: no DROP table holds the column


def _real_candidate(case: str, row: dict, pos: int, score: float, moi: str = "AD") -> dict:
    c = dict.fromkeys(cio.load_schema("candidates", SD)["x-columns"])
    c.update(case_id=case, gene_id=row["gene_id"], gene_symbol=row["gene_symbol"], ensembl_gene_id=row["ensembl_gene_id"], moi=moi, genome_build="GRCh37",
             variant_key=f"{row['contig']}-{pos}-N-A", proband_genotype="0/1", consequence="splice_region_variant", spliceai_score=score,
             spliceai_source="synthetic, placed on a real junction")
    return c


def _real_blood(case: str, row: dict, status: str) -> dict:
    return {"case_id": case, "gene_id": row["gene_id"], "gene_symbol": row["gene_symbol"], "ensembl_gene_id": row["ensembl_gene_id"], "blood_status": status,
            "tpm": 10.0 if status == "expressed" else 0.1, "source": "synthetic whole-blood reference", "source_release": "synthetic-1", "retrieved": "2026-12-06"}


def _run_real(folder: Path, rows: list, cands: list, bloods: list) -> tuple[subprocess.CompletedProcess, list[dict], dict]:
    write(folder / "inputs", rows, cands, bloods)
    proc = run_skill(folder / "inputs", folder / "out")
    if proc.returncode:
        return proc, [], {}
    return proc, read_links(folder / "out" / "tables" / "rna_links.tsv"), row_checks(folder / "out", folder / "inputs")


def drop_layout(args, out: Path) -> dict:
    """Two runs on the converted tables of one real sample, which are a hand conversion of
    DROP's results. ``as_is``: the tables as DROP wrote them. ``filled``: the same lines
    with a synthetic gene_split_reads on every splicing line and splice candidates placed
    on real junctions, among them the junction that gave 0.1.1 its one row against. In both
    every candidate must be silent, no splicing or allelic line may be read, and the run
    must count them all as not read."""
    cutoffs = drop_defaults(args.drop_schema)
    case = "DROPTEST"
    rows = convert_drop(args.drop_results, args.drop_sample, cutoffs, case)
    schema = cio.load_schema("outliers", SD)
    problems = cio.validate_rows(rows, schema)
    if problems:
        return {"status": "conversion refused by outliers/0.9", "problem": problems[0], "n_rows": len(rows), "as_expected": False}
    called = sum(1 for r in rows if r["is_outlier"])
    splicing = sorted((r for r in rows if r["outlier_type"] == "splicing" and r["gene_mapped"]), key=lambda r: (-(r["junction_total_counts"] or 0), r["gene_symbol"]))
    built = count_kinds(rows)

    def width(r: dict) -> int:
        return r["end"] - r["start"] + 1

    summary = {
        "sample": args.drop_sample, "cutoffs_from_nextflow_schema": {k: cutoffs[k] for k in sorted(cutoffs) if k.startswith(("as_", "ae_", "mae_"))},
        "n_rows": len(rows), "by_kind": {k: sum(1 for r in rows if r["outlier_type"] == k) for k in ("splicing", "expression", "allelic")},
        "n_called_at_default_cutoffs": called, "n_unmapped": sum(1 for r in rows if not r["gene_mapped"]), "rows_not_read_as_built": built,
    }

    def silent(links: list[dict], cands: list[dict], bloods: dict) -> bool:
        got = {(link["gene_id"], link["variant_key"]): (link["outcome"], link["reason"], float(link["value"])) for link in links}
        wanted = {(c["gene_id"], c["variant_key"]): ("not_assessable", "not_expressed" if bloods.get(c["gene_id"]) == "not_expressed" else "not_tested", 0.0) for c in cands}
        return len(links) == len(cands) and got == wanted

    def part(folder: str, table: list, cands: list, statuses: list[tuple[dict, str]]) -> dict:
        bloods = [_real_blood(case, row, status) for row, status in statuses]
        proc, links, checks = _run_real(out / folder, table, cands, bloods)
        ok = (proc.returncode == 0 and silent(links, cands, {b["gene_id"]: b["blood_status"] for b in bloods}) and rows_ok(checks)
              and checks["outlier_rows_not_read"] == built and checks["warned_of_rows_not_read"])
        return {"status": "ran" if proc.returncode == 0 else f"skill failed: {proc.stderr[-500:]}",
                "candidates": [{"gene": c["gene_symbol"], "variant_key": c["variant_key"], "spliceai": c["spliceai_score"]} for c in cands],
                "rows": [{"gene": link["gene_symbol"], "variant_key": link["variant_key"], "outcome": link["outcome"], "reason": link["reason"], "value": float(link["value"])} for link in links],
                **checks, "as_expected": ok}

    # As the tables are: three candidates 10 bases into the junctions with the most reads.
    picks = splicing[:3]
    cands = [_real_candidate(case, row, row["start"] + 10, score) for row, score in zip(picks, [0.6, 0.05, 0.6])]
    summary["as_is"] = part("drop_layout", rows, cands, list(zip(picks, ["expressed", "expressed", "not_expressed"])))

    # gene_split_reads filled: the junction with the most reads within the span limit is the one that gave 0.1.1 a row against.
    filled = [dict(r, gene_split_reads=FILLED_GENE_SPLIT_READS) if r["outlier_type"] == "splicing" else r for r in rows]
    with_reads = [r for r in splicing if (r["junction_total_counts"] or 0) >= JTC_MIN and width(r) <= MAX_SPAN][:3]
    cands = [_real_candidate(case, row, row["start"] + 10, 0.6) for row in with_reads]
    summary["filled"] = part("drop_layout_filled", filled, cands, [(row, "expressed") for row in with_reads])
    summary["filled"]["gene_split_reads"] = f"synthetic value {FILLED_GENE_SPLIT_READS} on every splicing line; no DROP table holds the column"
    summary["filled"]["junctions"] = [{"gene": r["gene_symbol"], "junction": f"{r['contig']}:{r['start']}-{r['end']}", "width": width(r),
                                       "junction_counts": r["junction_counts"], "junction_total_counts": r["junction_total_counts"]} for r in with_reads]
    summary["as_expected"] = bool(with_reads) and summary["as_is"]["as_expected"] and summary["filled"]["as_expected"]
    return summary


# ------------------------------------------- 4. a table written by rna-expression-outliers


def skill8_table(args, out: Path) -> dict:
    """The skill on a table that rna-expression-outliers wrote from a real fit, read where
    it is. Candidates are synthetic and keyed by the Ensembl identifier the table carries,
    with a placeholder variant (an expression outlier is gene-level and no rule reads the
    position): the proband's called genes under a truncating variant; a gene called in
    another sample only; and a reserved example identifier that the table cannot hold.
    Expected, from the lines themselves: evidence for where the proband's call is lower
    expression, 'assessed, nothing' where it is higher, and silence for the other two."""
    path = args.skill8_outliers
    schema = cio.load_schema("outliers", SD)
    lines = cio.read_tsv(path, schema)
    kinds = {kind: sum(1 for r in lines if r["outlier_type"] == kind) for kind in READ_KINDS + NOT_READ_KINDS}
    proband_called = [r for r in lines if r["sample_role"] == "proband" and r["is_outlier"]]
    proband_called_ids = {r["gene_id"] for r in proband_called}
    other_only = sorted((r for r in lines if r["sample_role"] != "proband" and r["is_outlier"] and r["gene_id"] not in proband_called_ids), key=lambda r: r["gene_id"])[:1]
    case, build = lines[0]["case_id"], lines[0]["genome_build"]

    def cand(gene_id, symbol, n):
        c = dict.fromkeys(cio.load_schema("candidates", SD)["x-columns"])
        c.update(case_id=case, gene_id=gene_id, gene_symbol=symbol, ensembl_gene_id=gene_id, moi="AD", genome_build=build, variant_key=f"1-{n}-N-A",
                 proband_genotype="0/1", consequence="stop_gained")
        return c

    cands, wanted = [], {}
    for n, r in enumerate(sorted(proband_called, key=lambda r: r["gene_id"])[:5], start=1):
        cands.append(cand(r["gene_id"], r["gene_symbol"], n))
        effect = r["effect_size"]
        wanted[r["gene_id"]] = ("not_assessable", "called_not_comparable", 0.0) if not effect else (("positive", "called_expression", 1.0) if effect < 0 else ("no_effect", "called_not_fitting", 0.0))
    for n, r in enumerate(other_only, start=11):
        cands.append(cand(r["gene_id"], r["gene_symbol"], n))
        wanted[r["gene_id"]] = ("not_assessable", "not_tested", 0.0)
    absent = gene(1)[2]
    if not any(r["gene_id"] == absent for r in lines):
        cands.append(cand(absent, gene(1)[1], 21))
        wanted[absent] = ("not_assessable", "not_tested", 0.0)
    inputs = out / "skill8_table" / "inputs"
    inputs.mkdir(parents=True)
    cio.write_tsv(cio.sorted_rows(cands, cio.load_schema("candidates", SD)), cio.load_schema("candidates", SD), inputs / "candidates.tsv")
    proc = run_skill(inputs, out / "skill8_table" / "out", outliers=path)
    summary = {"file": path.name, "sha256": hashlib.sha256(path.read_bytes()).hexdigest(), "n_rows": len(lines), "by_kind": kinds,
               "n_samples": len({r["sample_id"] for r in lines}), "n_called_in_the_proband": len(proband_called),
               "n_called_in_other_samples": sum(1 for r in lines if r["sample_role"] != "proband" and r["is_outlier"]),
               "status": "ran" if proc.returncode == 0 else f"skill failed: {proc.stderr[-800:]}"}
    if proc.returncode:
        return {**summary, "as_expected": False}
    links = read_links(out / "skill8_table" / "out" / "tables" / "rna_links.tsv")
    got = {link["gene_id"]: (link["outcome"], link["reason"], float(link["value"])) for link in links}
    rows = cio.read_jsonl(out / "skill8_table" / "out" / "evidence.jsonl")
    files = {path.name: path, "candidates.tsv": inputs / "candidates.tsv"}
    recheck = cio.check_file_sources(rows, files, SD)
    result = json.loads((out / "skill8_table" / "out" / "result.json").read_text())["summary"]
    positive = [r for r in rows if r["value"] > 0]
    cited_roles = sorted({s["quote"].split("\t")[2] for r in positive for s in r["sources"] if s["contract"].startswith("outliers/")})
    summary.update({
        "candidates": [{"gene": c["gene_symbol"], "gene_id": c["gene_id"], "expected": list(wanted[c["gene_id"]]), "got": list(got.get(c["gene_id"], []))} for c in cands],
        "call_cutoffs_of_rows_for": [r["call_cutoffs"] for r in positive], "sample_roles_cited_by_rows_for": cited_roles,
        "n_rows_against": sum(1 for r in rows if r["value"] < 0), "check_file_sources_again": recheck[:5],
        "outlier_rows_not_read": result["outlier_rows_not_read"], "warnings": result["warnings"],
    })
    summary["as_expected"] = (bool(proband_called) and got == wanted and not recheck and summary["n_rows_against"] == 0 and cited_roles in ([], ["proband"])
                              and result["outlier_rows_not_read"] == {kind: {"rows": kinds[kind], "called": sum(1 for r in lines if r["outlier_type"] == kind and r["is_outlier"])} for kind in NOT_READ_KINDS})
    return summary


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--per-case", type=int, default=12)
    parser.add_argument("--seed", type=int, default=20261206)
    parser.add_argument("--drop-results", type=Path)
    parser.add_argument("--drop-sample", default="HG00106")
    parser.add_argument("--drop-schema", type=Path)
    parser.add_argument("--skill8-outliers", type=Path, help="an outliers.tsv that rna-expression-outliers wrote from a real fit; read where it is")
    args = parser.parse_args(argv)
    out = args.output
    if out.exists() and any(out.iterdir()):
        raise SystemExit(f"{out} is not empty")
    if args.drop_results and not args.drop_schema:
        raise SystemExit("--drop-results needs --drop-schema <nf-core/drop nextflow_schema.json>")
    summary = {
        "criterion": "PLAN.md 9.2 row 9: outlier with a fitting variant; expressed gene, predicted splice variant, no outlier; gene not expressed in blood",
        "decision": "13 December 2026: expression rows only; a splicing or allelic row is not read, and RNA evidence against a gene cannot come from one",
        "seed": args.seed, "per_case": args.per_case,
        "accepted_set": accepted_set(args, out),
        "hand_written_set": hand_written_set(args, out),
    }
    if args.drop_results:
        summary["drop_layout"] = drop_layout(args, out)
    if args.skill8_outliers:
        summary["skill8_table"] = skill8_table(args, out)
    parts = [summary[name] for name in ("accepted_set", "hand_written_set", "drop_layout", "skill8_table") if name in summary]
    summary["result"] = "PASS" if all(part.get("as_expected") is True for part in parts) else "FAIL"
    (out / "level2_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({name: ({k: v for k, v in value.items() if k != "inputs_sha256"} if isinstance(value, dict) else value) for name, value in summary.items()}, indent=2))
    return 0 if summary["result"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
