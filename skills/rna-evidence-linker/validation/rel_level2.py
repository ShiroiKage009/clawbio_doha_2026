#!/usr/bin/env python3
"""Level-2 validation of rna-evidence-linker (PLAN.md 9.2, row 9).

The criterion: "The three rule cases: outlier with a fitting variant; expressed gene,
predicted splice variant, no outlier; gene not expressed in blood." This script builds a
seeded synthetic set in the outliers/0.9 layout with many instances of each rule case and
of the controls the final review asked for (a junction without reads, a junction over the
span limit, a variant just beyond the flank of a junction end, a missense variant inside a
long called junction, a call for the same junction under another gene), each case with
distractor lines (a relative's call in the gene, a call in another gene, an unmapped line
that carries the candidate gene's name), runs the skill's CLI on it twice, and compares
every row's outcome, reason, value and tier with what the case was built for.

Optionally (``--drop-results``) it also converts the tables of one sample of a real
nf-core/drop run into outliers.tsv, with the cut-offs read from that pipeline's
``nextflow_schema.json`` (``--drop-schema``), and runs the skill on them twice: once as
the tables are (``gene_split_reads`` empty, because no DROP table holds it), and once with
a synthetic ``gene_split_reads`` on every splicing line, which is the review's scenario
"skill 8 fills gene_split_reads" on real junction positions and counts. Real output is
read where it is and never copied into the repository; everything is written under
``--output``.

Usage::

    uv run python skills/rna-evidence-linker/validation/rel_level2.py --output /data/runs/rel-level2-r3 \
        [--per-case 12] [--seed 20261206] \
        [--drop-results /data/runs/smoke-drop/results/processed_results --drop-sample HG00106 \
         --drop-schema /data/containers/nextflow/assets/.repos/nf-core/drop/clones/<commit of tag 1.0.0>/nextflow_schema.json]
"""

from __future__ import annotations

import argparse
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


# scenario -> the row it is built for: outcome, reason, value, tier. The first four are the
# rule cases of PLAN.md 9.2 row 9; the others are controls.
SCENARIOS = {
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
    "control_same_junction_other_gene": ("not_assessable", None, 0.0, ""),  # the reason depends on the case, see below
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


def build_synthetic(rnd: random.Random, per_case: int) -> tuple[list, list, list, dict]:
    """Rows of the three tables and, per case, the row it was built for (outcome, reason,
    value, tier)."""
    outliers, cands, bloods, expected = [], [], [], {}
    for scenario, wanted in SCENARIOS.items():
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
                wanted = (wanted[0], "called_under_other_name" if named else "called_same_junction_other_gene", wanted[2], wanted[3])
            if status is not None:
                bloods.append(blood(case, 1, status))
            expected[case] = wanted
    return outliers, cands, bloods, expected


def write(folder: Path, outliers: list, cands: list, bloods: list) -> None:
    folder.mkdir(parents=True, exist_ok=True)
    for rows, contract, name in ((outliers, "outliers", "outliers.tsv"), (cio.sorted_rows(cands, cio.load_schema("candidates", SD)), "candidates", "candidates.tsv"),
                                 (bloods, "blood-expression", "blood_expression.tsv")):
        schema = cio.load_schema(contract, SD)
        problems = cio.validate_rows(rows, schema)
        if problems:
            raise SystemExit(f"{name}: {problems[0]}")
        cio.write_tsv(rows, schema, folder / name)


def run_skill(inputs: Path, out: Path) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(SKILL_DIR / "rna_evidence_linker.py"), "--input", str(inputs), "--output", str(out), "--retrieved", "2026-12-06"],
                          capture_output=True, text=True, timeout=1800)


def read_links(path: Path) -> list[dict]:
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


# ----------------------------------------------------------- real nf-core/drop layout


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
    gene_split_reads stays empty: no DROP table holds it."""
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


def _run_real(folder: Path, rows: list, cands: list, bloods: list) -> tuple[subprocess.CompletedProcess, list[dict]]:
    write(folder / "inputs", rows, cands, bloods)
    proc = run_skill(folder / "inputs", folder / "out")
    return proc, read_links(folder / "out" / "tables" / "rna_links.tsv") if proc.returncode == 0 else []


def real_layout(args, out: Path) -> dict:
    """Two runs on the converted tables of one real sample. ``as_is``: the tables as DROP
    wrote them, where every splicing line lacks gene_split_reads. ``filled``: the same lines
    with a synthetic gene_split_reads, and splice candidates placed on real junctions chosen
    by their counts and widths, each with the outcome its junction must give."""
    cutoffs = drop_defaults(args.drop_schema)
    case = "DROPTEST"
    rows = convert_drop(args.drop_results, args.drop_sample, cutoffs, case)
    schema = cio.load_schema("outliers", SD)
    problems = cio.validate_rows(rows, schema)
    if problems:
        return {"status": "conversion refused by outliers/0.9", "problem": problems[0], "n_rows": len(rows), "as_expected": False}
    called = sum(1 for r in rows if r["is_outlier"])
    splicing = sorted((r for r in rows if r["outlier_type"] == "splicing" and r["gene_mapped"]), key=lambda r: (-(r["junction_total_counts"] or 0), r["gene_symbol"]))

    def width(r: dict) -> int:
        return r["end"] - r["start"] + 1

    summary = {
        "sample": args.drop_sample, "cutoffs_from_nextflow_schema": {k: cutoffs[k] for k in sorted(cutoffs) if k.startswith(("as_", "ae_", "mae_"))},
        "n_rows": len(rows), "by_kind": {k: sum(1 for r in rows if r["outlier_type"] == k) for k in ("splicing", "expression", "allelic")},
        "n_called_at_default_cutoffs": called, "n_unmapped": sum(1 for r in rows if not r["gene_mapped"]),
        "splicing_lines": {"n": len(splicing), "junction_0_of_0": sum(1 for r in splicing if r["junction_counts"] == 0 and r["junction_total_counts"] == 0),
                           "junction_total_counts_at_least_cutoff": sum(1 for r in splicing if (r["junction_total_counts"] or 0) >= JTC_MIN),
                           "junction_over_span_limit": sum(1 for r in splicing if width(r) > MAX_SPAN), "widest_junction": max(width(r) for r in splicing),
                           "gene_split_reads_filled": sum(1 for r in splicing if r["gene_split_reads"] is not None)},
    }

    # As the tables are: three candidates 10 bases into the junctions with the most reads.
    picks = splicing[:3]
    cands = [_real_candidate(case, row, row["start"] + 10, score) for row, score in zip(picks, [0.6, 0.05, 0.6])]
    bloods = [_real_blood(case, row, status) for row, status in zip(picks, ["expressed", "expressed", "not_expressed"])]
    wanted = [("not_assessable", "under_covered"), ("not_assessable", "under_covered"), ("not_assessable", "not_expressed")]
    proc, links = _run_real(out / "real_layout", rows, cands, bloods)
    got = {link["gene_symbol"]: (link["outcome"], link["reason"]) for link in links}
    as_is_ok = proc.returncode == 0 and [got.get(c["gene_symbol"]) for c in cands] == wanted and all(float(link["value"]) == 0 for link in links)
    summary["as_is"] = {
        "status": "ran" if proc.returncode == 0 else f"skill failed: {proc.stderr[-500:]}",
        "candidates": [{"gene": c["gene_symbol"], "variant_key": c["variant_key"], "spliceai": c["spliceai_score"], "blood": b["blood_status"], "expected": list(w)} for c, b, w in zip(cands, bloods, wanted)],
        "rows": [{"gene": link["gene_symbol"], "outcome": link["outcome"], "reason": link["reason"], "value": float(link["value"])} for link in links],
        "never_negative": all(float(link["value"]) >= 0 for link in links), "as_expected": as_is_ok,
    }

    # gene_split_reads filled: the review's scenario on real junction positions and counts.
    filled = [dict(r, gene_split_reads=FILLED_GENE_SPLIT_READS) if r["outlier_type"] == "splicing" else r for r in rows]
    by_symbol = sorted(splicing, key=lambda r: r["gene_symbol"])
    taken: set[str] = set()

    def pick(test) -> dict | None:
        for r in (splicing if test.__name__ == "most_reads" else by_symbol):
            if r["gene_symbol"] not in taken and test(r):
                taken.add(r["gene_symbol"])
                return r
        return None

    def most_reads(r):
        return (r["junction_total_counts"] or 0) >= JTC_MIN and width(r) <= MAX_SPAN

    def no_reads(r):
        return r["junction_counts"] == 0 and r["junction_total_counts"] == 0 and width(r) <= MAX_SPAN

    def few_reads(r):
        return 0 < (r["junction_total_counts"] or 0) < JTC_MIN and width(r) <= MAX_SPAN

    def widest(r):
        return width(r) == summary["splicing_lines"]["widest_junction"] and width(r) > MAX_SPAN

    def long_with_reads(r):
        return width(r) > MAX_SPAN and (r["junction_total_counts"] or 0) >= JTC_MIN

    plan = []  # (what, line, position, expected)
    for test, what, reason in ((most_reads, "junction with reads, within the span limit", ("negative", "covered_no_outlier_predicted")),
                               (no_reads, "junction with 0 of 0 reads", ("not_assessable", "junction_under_covered")),
                               (few_reads, "junction with fewer reads than the cut-off", ("not_assessable", "junction_under_covered")),
                               (widest, "the widest junction, variant 10 bases from its end", ("not_assessable", "junction_too_long")),
                               (long_with_reads, "junction over the span limit with reads", ("not_assessable", "junction_too_long"))):
        row = pick(test)
        if row is not None:
            plan.append((what, row, row["start"] + 10, reason, "AD"))
            if test is widest:
                plan.append(("the widest junction, variant in its middle", row, (row["start"] + row["end"]) // 2, ("not_assessable", "junction_not_near"), "AR"))
    cands = [_real_candidate(case, row, pos, 0.6, moi) for _, row, pos, _, moi in plan]
    bloods = [_real_blood(case, row, "expressed") for row in {id(row): row for _, row, _, _, _ in plan}.values()]
    proc, links = _run_real(out / "real_layout_filled", filled, cands, bloods)
    got = {link["variant_key"]: (link["outcome"], link["reason"], float(link["value"])) for link in links}
    checks = []
    for (what, row, pos, reason, _), c in zip(plan, cands):
        found = got.get(c["variant_key"])
        checks.append({"what": what, "gene": row["gene_symbol"], "junction": f"{row['contig']}:{row['start']}-{row['end']}", "width": width(row),
                       "junction_counts": row["junction_counts"], "junction_total_counts": row["junction_total_counts"], "variant_key": c["variant_key"],
                       "expected": list(reason), "got": list(found) if found else None, "ok": found is not None and found[:2] == reason})
    filled_ok = proc.returncode == 0 and called == 0 and len(plan) >= 4 and all(check["ok"] for check in checks)
    summary["filled"] = {
        "status": "ran" if proc.returncode == 0 else f"skill failed: {proc.stderr[-500:]}",
        "gene_split_reads": f"synthetic value {FILLED_GENE_SPLIT_READS} on every splicing line; no DROP table holds the column",
        "checks": checks, "n_rows_against": sum(1 for link in links if float(link["value"]) < 0), "as_expected": filled_ok,
    }
    summary["as_expected"] = as_is_ok and filled_ok
    return summary


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--per-case", type=int, default=12)
    parser.add_argument("--seed", type=int, default=20261206)
    parser.add_argument("--drop-results", type=Path)
    parser.add_argument("--drop-sample", default="HG00106")
    parser.add_argument("--drop-schema", type=Path)
    args = parser.parse_args(argv)
    out = args.output
    if out.exists() and any(out.iterdir()):
        raise SystemExit(f"{out} is not empty")
    outliers, cands, bloods, expected = build_synthetic(random.Random(args.seed), args.per_case)
    write(out / "synthetic" / "inputs", outliers, cands, bloods)
    first, second = run_skill(out / "synthetic" / "inputs", out / "synthetic" / "run1"), run_skill(out / "synthetic" / "inputs", out / "synthetic" / "run2")
    if first.returncode or second.returncode:
        raise SystemExit(f"skill failed: {first.stderr[-1000:]} {second.stderr[-1000:]}")
    links = read_links(out / "synthetic" / "run1" / "tables" / "rna_links.tsv")
    by_case: dict[str, list[dict]] = {}
    for link in links:
        by_case.setdefault(link["case_id"], []).append(link)
    mismatches = []
    tally: dict[str, list[int]] = {}
    for case, wanted in sorted(expected.items()):
        got = [(link["outcome"], link["reason"], float(link["value"]), link["tier"]) for link in by_case.get(case, [])]
        scenario = case.rsplit("-", 1)[0]
        ok = got == [wanted]
        tally.setdefault(scenario, [0, 0])[0 if ok else 1] += 1
        if not ok:
            mismatches.append({"case": case, "expected": list(wanted), "got": got})
    identical = (out / "synthetic" / "run1" / "evidence.jsonl").read_bytes() == (out / "synthetic" / "run2" / "evidence.jsonl").read_bytes()
    rows = cio.read_jsonl(out / "synthetic" / "run1" / "evidence.jsonl")
    files = {p.name: p for p in (out / "synthetic" / "inputs").iterdir()}
    recheck = cio.check_file_sources(rows, files, SD)
    negative = [r for r in rows if r["value"] < 0]
    never_bare = all({e["scope"] for e in r.get("read_support") or []} == {"gene", "junction"} for r in negative)
    summary = {
        "criterion": "PLAN.md 9.2 row 9: outlier with a fitting variant; expressed gene, predicted splice variant, no outlier; gene not expressed in blood",
        "seed": args.seed, "per_case": args.per_case, "n_cases": len(expected), "n_rows": len(rows),
        "per_scenario_pass_fail": tally, "mismatches": mismatches, "two_runs_identical": identical,
        "n_rows_against": len(negative), "every_row_against_records_gene_and_junction_read_support": never_bare,
        "not_assessable_rows_with_a_value": sum(1 for r in rows if not r["assessable"] and (r["value"] != 0 or r["tier"] is not None)),
        "check_file_sources_again": recheck[:5], "inputs_sha256": {name: hashlib.sha256(p.read_bytes()).hexdigest() for name, p in sorted(files.items())},
    }
    ok = not mismatches and identical and not recheck and never_bare and summary["not_assessable_rows_with_a_value"] == 0
    if args.drop_results:
        if not args.drop_schema:
            raise SystemExit("--drop-results needs --drop-schema <nf-core/drop nextflow_schema.json>")
        summary["real_layout"] = real_layout(args, out)
        ok = ok and summary["real_layout"].get("as_expected") is True
    summary["result"] = "PASS" if ok else "FAIL"
    (out / "level2_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps({k: v for k, v in summary.items() if k != "inputs_sha256"}, indent=2))
    return 0 if summary["result"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
