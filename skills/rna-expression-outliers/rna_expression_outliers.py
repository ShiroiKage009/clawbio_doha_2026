#!/usr/bin/env python3
"""rna-expression-outliers: call aberrant gene expression in one proband's RNA-seq against a cohort
with OUTRIDER, from a gene count matrix and its sample metadata, and write the expression rows of
outliers.tsv (outliers/0.9).

The fit is OUTRIDER 1.26.3, run in the nf-core/drop 1.0.0 OUTRIDER container (or a local Rscript
with OUTRIDER), with DROP's default settings: autoencoder, encoding dimension by the optimal hard
threshold, padj cut-off 0.05, z-score cut-off 0. A cohort below DROP's documented minimum of 10
samples is reported not assessable and never fitted. Splicing and mono-allelic expression cannot be
tested from a gene count matrix and are reported not assessable.

Modes:
  --demo      validate the bundled synthetic matrix and metadata, then read a bundled synthetic
              results table in OUTRIDER's layout (no container, no network, no fit)
  --check     validate the inputs and the cohort size, say whether the engine is ready, and exit
  --input     fit OUTRIDER and write the outputs
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
SKILL_NAME = "rna-expression-outliers"
SCHEMA_DIR = SKILL_DIR / "schemas"
R_DIR = SKILL_DIR / "r"
DEFAULTS_FILE = SKILL_DIR / "reo_defaults.json"
DEMO_DIR = SKILL_DIR / "demo"
DISCLAIMER = (
    "ClawBio is a research and educational tool. It is not a medical device and does not "
    "provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
)
LICENCE_NOTE = ("OUTRIDER is provided under the CC BY-NC 4.0 licence, for academic and non-commercial use "
                "(LICENSE file in the OUTRIDER 1.26.3 container, read 2026-12-06).")
NOT_ASSESSABLE = {
    "splicing": "a gene count matrix holds no split-read or junction counts; FRASER needs junction counts from the RNA alignments",
    "allelic": "a gene count matrix holds no allele-specific counts; mono-allelic expression needs read counts at heterozygous DNA variants",
}

try:
    from clawbio.common.reproducibility import ReproCommand, ReproPath, write_checksums, write_environment_yml, write_portable_commands_sh
    from clawbio.common.report import Dataset, skill_version, write_result_json
except ImportError:  # run from a checkout without the package installed
    sys.path.insert(0, str(SKILL_DIR.parents[1]))
    from clawbio.common.reproducibility import ReproCommand, ReproPath, write_checksums, write_environment_yml, write_portable_commands_sh
    from clawbio.common.report import Dataset, skill_version, write_result_json


def _load_sibling(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


cio = _load_sibling("reo_contract_io")
matrix = _load_sibling("reo_matrix")
outrider = _load_sibling("reo_outrider")
VERSION = skill_version(__file__)


class ReoError(Exception):
    """An input, a setting or a fit the skill refuses; the message says which."""


# ---------------------------------------------------------------- defaults


def load_defaults(config: Path | None) -> dict:
    """The values of reo_defaults.json, with the keys of a --config JSON file over them."""
    values = {k: v for k, v in json.loads(DEFAULTS_FILE.read_text(encoding="utf-8")).items() if not k.startswith("_")}
    if config is not None:
        try:
            override = json.loads(Path(config).read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as error:
            raise ReoError(f"cannot read --config {Path(config).name}: {error}") from error
        unknown = sorted(set(override) - set(values))
        if unknown:
            raise ReoError(f"--config names unknown settings: {', '.join(unknown)}")
        values.update(override)
    return values


# ---------------------------------------------------------------- inputs


def prepare(counts: Path, metadata: Path, proband: str, relatives: list[str], cfg: dict) -> dict:
    """Read and check the inputs; nothing is fitted here."""
    try:
        m = matrix.read_counts(counts)
        md = matrix.read_metadata(metadata)
        matrix.check_samples(m, md)
        id_type = matrix.gene_id_type(m.genes)
    except matrix.InputError as error:
        raise ReoError(str(error)) from error
    if proband not in m.samples:
        raise ReoError(f"--proband {proband} is not a sample of the count matrix")
    roles = {proband: "proband"}
    for rel in relatives:
        if rel == proband:
            raise ReoError(f"--relatives names the proband {proband}")
        if rel not in m.samples:
            raise ReoError(f"--relatives {rel} is not a sample of the count matrix")
        roles[rel] = "relative"
    gate = matrix.cohort_gate(len(m.samples), cfg)
    summary, warnings = {}, []
    for column in sorted({k for r in md for k in r} - {"sample_id"}):
        values = sorted({r.get(column, "") for r in md})
        summary[column] = {"n_distinct": len(values), "values": values[:10]}
        if column.lower() in cfg["single_value_columns"] and len(values) > 1:
            warnings.append(f"metadata column {column} holds {len(values)} values ({', '.join(values[:5])}); OUTRIDER needs every sample counted the same way, with the same gene annotation")
    return {"matrix": matrix.canonical(m), "metadata": summary, "id_type": id_type, "roles": roles, "gate": gate, "warnings": warnings}


# ---------------------------------------------------------------- the fit


def _image_ready(image: str) -> bool:
    if shutil.which("docker") is None:
        return False
    return subprocess.run(["docker", "image", "inspect", image], capture_output=True).returncode == 0


def engine_ready(engine: str, cfg: dict) -> tuple[bool, str]:
    if engine == "rscript":
        path = shutil.which("Rscript")
        return (path is not None, f"Rscript at {path}" if path else "no Rscript on PATH")
    ok = _image_ready(cfg["image"])
    return ok, ("OUTRIDER image present" if ok else f"docker or the image {cfg['image']} is missing (docker pull it first)")


def fit_commands(engine: str, cfg: dict, work: Path, roles: dict, gtf: Path | None, threads: int) -> list[list[str]]:
    """The two R calls: the fit, then the export of the case's rows."""
    keep = ",".join(sorted(roles))
    if engine == "rscript":
        rscript = shutil.which("Rscript")
        if rscript is None:
            raise ReoError("--engine rscript needs Rscript on PATH, with OUTRIDER installed")
        r_dir, w, g = R_DIR, work, (gtf.parent if gtf else None)
        prefix = [rscript]
    else:
        if shutil.which("docker") is None:
            raise ReoError("--engine docker needs Docker; use --engine rscript for a local R with OUTRIDER")
        r_dir, w, g = Path("/r"), Path("/w"), Path("/g")
        prefix = ["docker", "run", "--rm", "--user", f"{os.getuid()}:{os.getgid()}", "-e", "HOME=/w", "-v", f"{work}:/w", "-v", f"{R_DIR}:/r:ro"]
        if gtf:
            prefix += ["-v", f"{gtf.parent}:/g:ro"]
        prefix += [cfg["image"], "Rscript"]
    fit = [str(r_dir / "reo_fit_outrider.R"), f"counts={w / 'counts.tsv'}", f"out={w}", f"implementation={cfg['implementation']}",
           f"fpkm_cutoff={cfg['fpkm_cutoff']}", f"percentile={cfg['fpkm_percentile']}", f"padj_cutoff={cfg['padj_cutoff']}",
           f"z_cutoff={cfg['z_score_cutoff']}", f"round={cfg['round_digits']}", f"seed={cfg['random_seed']}", f"threads={threads}"]
    if gtf:
        fit.append(f"gtf={g / gtf.name}")
    export = [str(r_dir / "reo_export_outrider.R"), str(w / "outrider_results_all.Rds"), str(w / "outrider_results_all.tsv"), keep]
    return [prefix + fit, prefix + export]


def read_fit_info(path: Path) -> dict:
    info = {}
    for row in outrider.read_table(path):
        value = row["value"]
        info[row["key"]] = int(value) if value.lstrip("-").isdigit() else value
    return info


def run_fit(prepared: dict, cfg: dict, engine: str, work: Path, gtf: Path | None, threads: int, log_path: Path) -> tuple[list[dict], dict]:
    work.mkdir(parents=True, exist_ok=True)
    matrix.write_counts(prepared["matrix"], work / "counts.tsv")
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with open(log_path, "w", encoding="utf-8") as log:
        for command in fit_commands(engine, cfg, work, prepared["roles"], gtf, threads):
            log.write("$ " + " ".join(command) + "\n")
            log.flush()
            try:
                done = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, timeout=cfg["fit_timeout_seconds"])
            except subprocess.TimeoutExpired as error:
                raise ReoError(f"the OUTRIDER step did not finish within {cfg['fit_timeout_seconds']} s") from error
            if done.returncode != 0:
                log.flush()
                tail = "\n".join(log_path.read_text(encoding="utf-8").splitlines()[-12:])
                raise ReoError(f"the OUTRIDER step failed (exit {done.returncode}); last lines of logs/outrider_fit.log:\n{tail}")
    return outrider.read_table(work / "outrider_results_all.tsv"), read_fit_info(work / "fit_info.tsv")


# ---------------------------------------------------------------- outputs


def _fmt(value, digits: int = 3) -> str:
    if value is None:
        return "NA"
    if isinstance(value, float):
        return f"{value:.{digits}g}"
    return str(value)


def write_report(output_dir: Path, summary: dict, data: dict, rows: list[dict]) -> None:
    gate, fit = data["cohort"], data.get("fit") or {}
    lines = ["# RNA expression outliers (OUTRIDER)", "", f"- Mode: {summary['mode']}" + (" (bundled synthetic matrix and a synthetic results table; no OUTRIDER fit)" if summary["mode"] == "demo" else ""),
             f"- Count matrix: {data['inputs']['counts']} ({data['n_genes_input']} genes, {gate['n_samples']} samples, gene identifiers: {data['gene_id_type']})",
             f"- Metadata: {data['inputs']['metadata']}", f"- Proband: {data['proband']}" + (f"; relatives: {', '.join(data['relatives'])}" if data["relatives"] else ""),
             f"- Genome build: {data['genome_build']}", ""]
    lines += ["## Cohort", "", f"- {gate['n_samples']} samples in the cohort; DROP's minimum is {gate['minimum']} and its recommendation {gate['recommended']}."]
    if gate["status"] == "not_assessable":
        lines += [f"- **Not assessable**: {gate['reason']}. No outlier was called and outliers.tsv holds no row (no gene was tested).", ""]
    else:
        if gate["warning"]:
            lines.append(f"- Warning: {gate['warning']}.")
        lines.append("")
        fit_line = (f"- No fit: the demo reads a {fit.get('outrider_version')} made by demo/make_demo.py (leave-one-out z-scores), so its numbers are not OUTRIDER's."
                    if summary["mode"] == "demo" else
                    f"- OUTRIDER {fit.get('outrider_version', 'NA')}, implementation {data['settings']['implementation']}, encoding dimension q = {fit.get('q', 'NA')} (optimal hard threshold).")
        lines += ["## Fit", "", fit_line,
                  f"- Genes tested: {fit.get('n_genes_passed_filter', 'NA')} of {data['n_genes_input']}.",
                  ("- Filter: FPKM above " + _fmt(data['settings']['fpkm_cutoff']) + " at the 95th percentile, gene lengths from " + str(data['inputs'].get('gtf')) +
                   (f"; {fit.get('genes_missing_from_gtf')} genes of the matrix are absent from the GTF, and OUTRIDER sets their length to 1 bp" if fit.get("genes_missing_from_gtf") else "")
                   if fit.get("filter") == "fpkm" else
                   "- Filter: OUTRIDER's minimum-count filter (no read in any sample, or fewer than one read per 100 samples). DROP's FPKM filter did not run: it needs gene lengths, so give --gtf with the annotation the counts were made with."),
                  f"- Calls: padj (Benjamini-Yekutieli, transcriptome-wide, per sample) at most {data['cut']['padj_cutoff']}" +
                  (f" and |zScore| at least {data['cut']['effect_cutoff']}" if data["cut"]["effect_cutoff"] else "; no z-score cut-off (DROP's default 0)") + ".",
                  f"- {LICENCE_NOTE}", ""]
        proband = [r for r in rows if r["sample_role"] == "proband"]
        called = [r for r in proband if r["is_outlier"]]
        lines += ["## Proband", "", f"- {len(proband)} gene rows written for {data['proband']}" + (" (genes of --genes only)" if data["genes_requested"] else "") + f"; {len(called)} called.", ""]
        if called:
            lines += ["| Gene | Ensembl | zScore | padj | raw | normalised |", "|---|---|---|---|---|---|"]
            for r in sorted(called, key=lambda r: (r["padj"], r["gene_id"] or r["gene_symbol"])):
                lines.append(f"| {r['gene_symbol'] or ''} | {r['gene_id'] or ''} | {_fmt(r['effect_size'])} | {_fmt(r['padj'])} | {_fmt(r['raw_counts'])} | {_fmt(r['norm_counts'])} |")
            lines.append("")
    if data["genes_not_tested"]:
        lines += ["## Genes of the list with no row", ""] + [f"- {g['gene']}: {g['reason']}" for g in data["genes_not_tested"]] + [""]
    lines += ["## Not assessable from this input", ""]
    lines += [f"- **{kind}**: not assessable: {reason}. No row is written; this is never evidence that the proband has no {kind} outlier." for kind, reason in NOT_ASSESSABLE.items()]
    lines += ["", "## Contract", "", f"- outliers.tsv follows {data['contract']}; expression rows only.",
              f"- Columns this input cannot fill (always empty): {', '.join(data['fields_not_filled'])}.",
              "- gene_id is the Ensembl identifier without version; a symbol matrix gives gene_mapped false." , ""]
    if data["warnings"]:
        lines += ["## Warnings", ""] + [f"- {w}" for w in data["warnings"]] + [""]
    lines += ["---", "", f"*{DISCLAIMER}*", ""]
    (output_dir / "report.md").write_text("\n".join(lines), encoding="utf-8")


def write_outputs(output_dir: Path, prepared: dict, table: list[dict] | None, fit: dict | None, cfg: dict, mode: str, args, record: list,
                  input_file: Path) -> dict:
    schema = cio.load_schema("outliers", SCHEMA_DIR)
    m, roles, gate = prepared["matrix"], prepared["roles"], prepared["gate"]
    cut = outrider.call_cut(cfg)
    report_genes = matrix.read_genes(Path(args.genes)) if args.genes else None
    warnings = ([gate["warning"]] if gate["warning"] else []) + prepared["warnings"]
    rows, skipped, not_tested = [], {}, []
    if table is not None:
        tool_version = str(fit.get("outrider_version") or "unknown")
        raw, skipped = outrider.expression_rows(table, roles, cut, ("OUTRIDER", tool_version), prepared["id_type"], m.symbols, report_genes)
        rows = outrider.contract_rows(raw, args.case_id, args.genome_build)
        tested = sorted({line["geneID"] for line in table})
        if report_genes is not None:
            not_tested = outrider.untested(report_genes, m.genes, tested, prepared["id_type"], m.symbols)
        if skipped.get(outrider.COLLISION):
            warnings.append(f"{skipped[outrider.COLLISION]} row(s) skipped: their Ensembl identifier repeats another once the version is cut (for example a _PAR_Y copy)")
        if fit.get("genes_missing_from_gtf"):
            warnings.append(f"{fit['genes_missing_from_gtf']} matrix genes are absent from the GTF; OUTRIDER gives them a length of 1 bp, so they always pass the FPKM filter")
    elif report_genes is not None:
        not_tested = [{"gene": g["label"], "reason": "cohort not assessable"} for g in report_genes]
    output_dir.mkdir(parents=True, exist_ok=True)
    out_tsv = output_dir / "outliers.tsv"
    cio.write_tsv(rows, schema, out_tsv)
    problems = cio.validate_file(out_tsv, schema)
    if problems:
        raise ReoError(f"outliers.tsv fails its contract: {problems[:3]}")
    status = gate["status"]
    kinds = {"expression": {"status": "tested" if table is not None else "not_assessable",
                            "reason": None if table is not None else gate["reason"]},
             **{kind: {"status": "not_assessable", "reason": reason} for kind, reason in NOT_ASSESSABLE.items()}}
    called = [r for r in rows if r["is_outlier"] and r["sample_role"] == "proband"]
    summary = {"mode": mode, "status": status, "n_samples": gate["n_samples"], "n_rows": len(rows),
               "n_called_proband": len(called), "called_proband": [r["gene_symbol"] or r["gene_id"] for r in called],
               "contract": schema["x-contract"], "warnings": warnings}
    data = {
        "status": status, "cohort": gate, "gene_id_type": prepared["id_type"], "matrix_layout": m.layout, "n_genes_input": len(m.genes),
        "proband": next(s for s, r in roles.items() if r == "proband"), "relatives": sorted(s for s, r in roles.items() if r == "relative"),
        "case_id": args.case_id, "genome_build": args.genome_build, "kinds": kinds, "fit": fit, "cut": cut,
        "genes_requested": len(report_genes) if report_genes is not None else 0, "genes_not_tested": not_tested, "skipped": dict(skipped),
        "fields_not_filled": list(outrider.NOT_FILLED), "contract": schema["x-contract"], "metadata": prepared["metadata"],
        "matrix_sha256": matrix.matrix_digest(m), "warnings": warnings, "settings": cfg,
        "inputs": {"counts": Path(args.input).name, "metadata": Path(args.metadata).name, "genes": Path(args.genes).name if args.genes else None,
                   "gtf": Path(args.gtf).name if args.gtf else None},
    }
    write_report(output_dir, summary, data, rows)
    datasets = [Dataset("clawbio", f"skills/{SKILL_NAME}/demo", VERSION)] if mode == "demo" else []
    write_result_json(output_dir, SKILL_NAME, VERSION, summary, data, input_checksum=cio.sha256_of(input_file), datasets=datasets)
    write_portable_commands_sh(output_dir, ReproCommand(script_path=Path("skills") / SKILL_NAME / "rna_expression_outliers.py", args=record,
                                                        comment=f"{SKILL_NAME} {VERSION}"), repo_root=SKILL_DIR.parents[1])
    write_environment_yml(output_dir, f"clawbio-{SKILL_NAME}", ["jsonschema>=4.26.0"],
                          conda_deps=["bioconductor-outrider=1.26.3", "bioconductor-txdbmaker", "r-data.table"])
    files = sorted(p for p in output_dir.rglob("*") if p.is_file() and p.name != "checksums.sha256")
    write_checksums(files, output_dir, anchor=output_dir)
    return summary


# --------------------------------------------------------------------- CLI


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Call aberrant gene expression with OUTRIDER (DROP defaults) from a gene count matrix and sample metadata; write outliers.tsv.")
    p.add_argument("--input", "--counts", dest="input", help="gene count matrix: genes as rows, samples as columns, raw integer counts (TSV, CSV or GTEx GCT; gzip allowed)")
    p.add_argument("--metadata", help="sample metadata: one row per sample with a sample_id column matching the matrix columns")
    p.add_argument("--proband", help="sample_id of the proband")
    p.add_argument("--relatives", default="", help="comma-separated sample_ids of relatives whose rows are also written")
    p.add_argument("--genes", help="genes to report: candidates.tsv or one gene identifier or symbol per line; other genes get no row")
    p.add_argument("--case-id", help="case identifier written on every row")
    p.add_argument("--genome-build", help="GRCh38 or GRCh37: the build of the annotation the counts were made with")
    p.add_argument("--gtf", type=Path, help="GTF of the annotation the counts were made with; enables DROP's FPKM filter")
    p.add_argument("--engine", choices=["docker", "rscript"], help="docker (default: the nf-core/drop 1.0.0 OUTRIDER image) or a local Rscript")
    p.add_argument("--threads", type=int, help="BiocParallel workers for the fit")
    p.add_argument("--work-dir", type=Path, help="keep the fit's intermediate files here (default: a temporary folder, removed)")
    p.add_argument("--config", type=Path, help="JSON file of {name: value} overriding reo_defaults.json")
    p.add_argument("--check", action="store_true", help="validate the inputs and the cohort size, report whether the engine is ready, and exit")
    p.add_argument("--demo", action="store_true", help="bundled synthetic matrix and metadata, with a synthetic results table; no fit")
    p.add_argument("--output", type=Path, help="output folder (must be new or empty)")
    return p


def _rp(value) -> ReproPath:
    return ReproPath(Path(value).resolve())


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        cfg = load_defaults(args.config)
        if args.demo:
            demo = cfg["demo"]
            args.input, args.metadata, args.genes = DEMO_DIR / "counts.tsv", DEMO_DIR / "metadata.tsv", DEMO_DIR / "genes.txt"
            args.proband, args.relatives, args.case_id, args.genome_build = demo["proband"], ",".join(demo["relatives"]), demo["case_id"], demo["genome_build"]
            args.gtf = None
        if not (args.input and args.metadata and args.proband):
            raise ReoError("give --input (count matrix), --metadata and --proband, or --demo")
        if args.genome_build not in cfg["genome_builds"]:
            raise ReoError(f"--genome-build must be one of {', '.join(cfg['genome_builds'])} (the build of the annotation the counts were made with)")
        if args.case_id and not matrix.SAMPLE_ID.match(args.case_id):
            raise ReoError(f"--case-id {args.case_id!r} is not an identifier (letters, digits, '_', '.', '-')")
        if args.gtf and not Path(args.gtf).is_file():
            raise ReoError(f"--gtf {Path(args.gtf).name} does not exist")
        engine = args.engine or cfg["engine"]
        threads = args.threads or int(cfg["threads"])
        relatives = [r.strip() for r in args.relatives.split(",") if r.strip()]
        prepared = prepare(Path(args.input), Path(args.metadata), args.proband, relatives, cfg)
        if args.check:
            ready, detail = engine_ready(engine, cfg)
            gate = prepared["gate"]
            print(json.dumps({"status": gate["status"], "cohort": gate, "gene_id_type": prepared["id_type"], "matrix_layout": prepared["matrix"].layout,
                              "n_genes": len(prepared["matrix"].genes), "roles": prepared["roles"], "filter": "fpkm" if args.gtf else "min_counts",
                              "engine": engine, "engine_ready": ready, "engine_detail": detail}, indent=2))
            return 0
        if not args.output:
            raise ReoError("--output is required")
        output_dir = Path(args.output)
        if output_dir.exists() and (not output_dir.is_dir() or any(output_dir.iterdir())):
            raise ReoError(f"{output_dir.name} already exists and is not empty; choose a new output folder")
        if args.demo:
            mode = "demo"
            record = ["--demo"]
        else:
            mode = "run"
            record = ["--input", _rp(args.input), "--metadata", _rp(args.metadata), "--proband", args.proband]
            if relatives:
                record += ["--relatives", ",".join(relatives)]
            for flag, value in (("--genes", args.genes), ("--gtf", args.gtf)):
                if value:
                    record += [flag, _rp(value)]
            for flag, value in (("--case-id", args.case_id), ("--genome-build", args.genome_build), ("--engine", engine), ("--threads", threads)):
                if value:
                    record += [flag, str(value)]
        if args.config is not None:
            record += ["--config", _rp(args.config)]
        record += ["--output", ReproPath(output_dir, anchor="output_dir")]
        table = fit = None
        if prepared["gate"]["status"] == "assessable":
            if args.demo:
                table = outrider.read_table(DEMO_DIR / "outrider_results_all.tsv")
                fit = {"outrider_version": cfg["demo"]["tool_version"], "filter": "min_counts", "q": None, "n_genes_passed_filter": len({line["geneID"] for line in table}),
                       "n_genes_input": len(prepared["matrix"].genes), "genes_missing_from_gtf": 0, "n_samples": prepared["gate"]["n_samples"]}
            else:
                log_path = output_dir / "logs" / "outrider_fit.log"
                if args.work_dir:
                    table, fit = run_fit(prepared, cfg, engine, Path(args.work_dir).resolve(), Path(args.gtf).resolve() if args.gtf else None, threads, log_path)
                else:
                    with tempfile.TemporaryDirectory(prefix="reo_fit_") as tmp:
                        table, fit = run_fit(prepared, cfg, engine, Path(tmp), Path(args.gtf).resolve() if args.gtf else None, threads, log_path)
        summary = write_outputs(output_dir, prepared, table, fit, cfg, mode, args, record, Path(args.input))
    except ReoError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    for warning in summary["warnings"]:
        print(f"warning: {warning}", file=sys.stderr)
    if summary["status"] == "not_assessable":
        print(f"not assessable: {summary['n_samples']} samples is below the minimum; wrote an outliers.tsv with no row, report.md and result.json in {args.output}")
    else:
        print(f"wrote {summary['n_rows']} expression rows; {summary['n_called_proband']} called in the proband"
              + (f" ({', '.join(summary['called_proband'])})" if summary["called_proband"] else "") + f"; in {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
