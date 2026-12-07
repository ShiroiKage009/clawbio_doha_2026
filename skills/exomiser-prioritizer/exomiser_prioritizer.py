#!/usr/bin/env python3
"""exomiser-prioritizer: run Exomiser 15.1.0 on a proband's VCF and HPO terms with its default
hiPHIVE prioritiser and inheritance filter, or parse the output of a run, and write the base
ranking (base_scores.tsv, base-scores/1.0) and the shortlist for the evidence skills
(candidates.tsv, candidates/1.0).

Modes:
  --demo                 parse the bundled synthetic Exomiser output (no install, no data)
  --parse DIR            parse the output of a finished run (<prefix>.genes.tsv, .variants.tsv,
                         .jsonl and the saved standard output <prefix>.log)
  --input DIR / --vcf    run Exomiser, then parse what it wrote
  --check                check Java, the jar and the data files, and exit
"""

from __future__ import annotations

import argparse
import datetime
import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
SKILL_NAME = "exomiser-prioritizer"
SCHEMA_DIR = SKILL_DIR / "schemas"
DEFAULTS_FILE = SKILL_DIR / "exo_defaults.json"
DEMO_OUTPUT = SKILL_DIR / "demo" / "exomiser_output"
DEMO_PREFIX = "demo-trio"
DATA_NAMESPACE = "https://data.monarchinitiative.org"
DISCLAIMER = (
    "ClawBio is a research and educational tool. It is not a medical device and does not "
    "provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
)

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


cio = _load_sibling("exo_contract_io")
parse = _load_sibling("exo_parse")
runner = _load_sibling("exo_runner")
VERSION = skill_version(__file__)


class ExoError(Exception):
    """An input, a setting or an Exomiser run the skill refuses; the message says which."""


# ---------------------------------------------------------------- defaults


def load_defaults(config: Path | None) -> dict:
    """The values of exo_defaults.json, with the entries of a --config JSON file over them."""
    raw = json.loads(DEFAULTS_FILE.read_text(encoding="utf-8"))
    values = {name: entry["value"] for name, entry in raw.items() if not name.startswith("_")}
    if config is not None:
        try:
            override = json.loads(Path(config).read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as error:
            raise ExoError(f"cannot read --config {Path(config).name}: {error}") from error
        unknown = sorted(set(override) - set(values))
        if unknown:
            raise ExoError(f"--config names unknown settings: {unknown}")
        values.update(override)
    try:
        runner.check_hiphive_run_params(values["hiphive_run_params"])
    except runner.RunnerError as error:
        raise ExoError(f"hiphive_run_params: {error}") from error
    n = values["shortlist_top_genes"]
    if not isinstance(n, int) or isinstance(n, bool) or n < 1:
        raise ExoError("shortlist_top_genes must be a whole number of genes, 1 or more")
    tol = values["tsv_json_tolerance"]
    if not isinstance(tol, (int, float)) or isinstance(tol, bool) or not 0 <= tol < 0.01:
        raise ExoError("tsv_json_tolerance must be a number from 0 to below 0.01")
    prefixes = values["dbvar_id_prefixes"]
    if not isinstance(prefixes, list) or not all(isinstance(x, str) and x.isalpha() for x in prefixes):
        raise ExoError("dbvar_id_prefixes must be a list of letter prefixes")
    if values["vcf_selection"] not in ("research", "clinical"):
        raise ExoError("vcf_selection must be research or clinical")
    return values


# ---------------------------------------------------------------- releases


def release_info(log: dict, cfg: dict) -> dict:
    """The release columns of base-scores/1.0: labels from the log, dates from the defaults."""
    assembly = log["assembly"]
    dates = cfg["release_dates"]
    pheno, clinvar = log["phenotype_data_release"], log["clinvar_data_release"]
    if not pheno or not log["genome_data_release"] or not clinvar:
        raise ExoError("the log names no data release for the phenotype data or the genome assembly (ExomiserConfigReporter lines)")
    pheno_entry = dates["phenotype"].get(pheno)
    if pheno_entry is None:
        raise ExoError(f"phenotype data release {pheno} has no recorded date in exo_defaults.json release_dates; record it with its source first")
    clinvar_entry = dates["clinvar"].get(assembly, {}).get(clinvar)
    if clinvar_entry is None:
        raise ExoError(f"ClinVar data release {clinvar} ({assembly}) has no recorded date in exo_defaults.json release_dates; record it with its source first")
    return {
        "hiphive_sources": parse.hiphive_sources(log["hiphive_flags"]),
        "exomiser_version": log["exomiser_version"],
        "genome_build": runner.BUILD_OF[assembly],
        "genome_data_release": log["genome_data_release"],
        "clinvar_data_release": clinvar,
        "phenotype_data_release": pheno,
        "clinvar_data_date": clinvar_entry["date"],
        "phenotype_data_date": pheno_entry["date"],
        "phenotype_data_date_for_release": pheno,
        "phenotype_data_date_source": pheno_entry["source"],
    }


# ------------------------------------------------------------------- parse


def _output_files(folder: Path, prefix: str | None) -> tuple[str, dict]:
    folder = Path(folder)
    if not folder.is_dir():
        raise ExoError(f"{folder.name}: not a folder")
    if prefix is None:
        found = sorted(p.name[: -len(".genes.tsv")] for p in folder.glob("*.genes.tsv"))
        if len(found) != 1:
            raise ExoError(f"{folder.name} holds {len(found)} *.genes.tsv files; give --prefix")
        prefix = found[0]
    files = {kind: folder / f"{prefix}.{suffix}" for kind, suffix in (("genes", "genes.tsv"), ("variants", "variants.tsv"), ("json", "jsonl"), ("log", "log"))}
    missing = [p.name for p in files.values() if not p.is_file()]
    if missing:
        raise ExoError(f"{folder.name}: missing {', '.join(missing)} (the .log is Exomiser's standard output, saved by this skill when it runs Exomiser)")
    return prefix, files


def parse_output(folder: Path, prefix: str | None, cfg: dict, *, case_id: str | None, genmod: dict | None = None,
                 expected_sources: list[str] | None = None) -> dict:
    """Read one run's output and build the rows; refuse a run that is not the analysis this
    skill stands for (another version, no hiPHIVE, no inheritance filter, unfinished)."""
    prefix, files = _output_files(folder, prefix)
    log = parse.parse_log(files["log"].read_text(encoding="utf-8", errors="replace"))
    if log["exomiser_version"] != cfg["exomiser_version"]:
        raise ExoError(f"the log is of Exomiser {log['exomiser_version']}; this skill reads Exomiser {cfg['exomiser_version']} only")
    if not log["finished"]:
        raise ExoError(f"{files['log'].name}: the run did not finish ('Exomising finished' is missing)")
    if log["hiphive_flags"] is None:
        raise ExoError("the run has no hiPHIVE prioritiser (no 'Running Prioritiser: HiPhivePriority' line); this skill reads hiPHIVE runs only")
    if not log["inheritance_filter"]:
        raise ExoError("the run has no inheritanceFilter step; this skill reads runs that keep it")
    if log["assembly"] is None or log["proband"] is None:
        raise ExoError(f"{files['log'].name}: no assembly or proband line")
    release = release_info(log, cfg)
    sources = release["hiphive_sources"]
    if not sources:
        raise ExoError("the log says hiPHIVE ran with no source at all")
    if expected_sources is not None and sources != expected_sources:
        raise ExoError(f"hiPHIVE ran with {sources}, but the analysis asked for {expected_sources}")
    try:
        genes = parse.read_exomiser_tsv(files["genes"], parse.GENE_COLUMNS)
        variants = parse.read_exomiser_tsv(files["variants"], parse.VARIANT_COLUMNS)
        gene_json = parse.read_gene_json(files["json"])
        if not genes and (log["analysed_variants"] or 0) > 0:
            raise ExoError(f"header-only {files['genes'].name} from a run that analysed {log['analysed_variants']} variants: a failed run to look into, not 'no candidates'")
        problems = parse.unrun_source_problems(genes, gene_json, sources)
        if problems:
            more = f" (and {len(problems) - 3} more)" if len(problems) > 3 else ""
            raise ExoError("scores for hiPHIVE sources the log says were not run: " + "; ".join(problems[:3]) + more)
        rows, details, warnings = parse.build_base_rows(genes, variants, gene_json, log, case_id=case_id, release=release,
                                                       tolerance=cfg["tsv_json_tolerance"], genmod=genmod)
        shortlisted = parse.shortlist(rows, cfg["shortlist_top_genes"])
        source = cfg["spliceai_source"].format(version=release["exomiser_version"], release=release["genome_data_release"])
        cands, cand_warnings = parse.candidate_rows(rows, details, shortlisted, spliceai_source=source)
        rs_dropped = parse.non_dbsnp_rs_ids(variants, cfg["dbvar_id_prefixes"])
    except parse.ParseError as error:
        raise ExoError(str(error)) from error
    base_schema = cio.load_schema("base-scores", SCHEMA_DIR)
    cand_schema = cio.load_schema("candidates", SCHEMA_DIR)
    errors = cio.validate_rows(rows, base_schema)
    if errors:
        raise ExoError("base rows do not meet base-scores/1.0: " + "; ".join(errors[:5]))
    cands = cio.sorted_rows(cands, cand_schema)
    errors = cio.validate_rows(cands, cand_schema)
    if errors:
        raise ExoError("candidate rows do not meet candidates/1.0: " + "; ".join(errors[:5]))
    if not genes:
        warnings.append("Exomiser ranked no gene: the log reports no analysed variant, so the tables are empty")
    return {"prefix": prefix, "files": files, "log": log, "release": release, "rows": rows, "candidates": cands,
            "shortlisted": shortlisted, "rs_id_not_dbsnp": rs_dropped, "warnings": warnings + cand_warnings}


# --------------------------------------------------------------------- run


def _read_ped(path: Path) -> list[dict]:
    schema = cio.load_schema("pedigree", SCHEMA_DIR)
    try:
        rows = cio.read_tsv(path, schema)
    except cio.ContractError as error:
        raise ExoError(f"{Path(path).name}: {error}") from error
    errors = cio.validate_rows(rows, schema)
    if errors:
        raise ExoError(f"{Path(path).name} does not meet pedigree/1.0: {errors[0]}")
    return rows


def _pick_vcf(manifest_path: Path, cfg: dict) -> tuple[dict, Path, list[dict], dict]:
    errors = cio.check_variant_calls(manifest_path, SCHEMA_DIR)
    if errors:
        raise ExoError(f"{manifest_path.name} does not meet variant-calls/0.9: " + "; ".join(errors[:3]))
    manifest = cio.read_document(manifest_path)
    entries = [e for e in manifest["files"] if e["variant_class"] == cfg["variant_class"]]
    if not entries:
        raise ExoError(f"{manifest_path.name} lists no {cfg['variant_class']} VCF")
    chosen = [e for e in entries if e["selection"] == cfg["vcf_selection"]]
    warnings = []
    if len(chosen) != 1:
        if len(entries) == 1:
            chosen = entries
            warnings.append(f"no {cfg['vcf_selection']} {cfg['variant_class']} VCF in the manifest; analysed the only one, {entries[0]['path']} ({entries[0]['selection']})")
        else:
            raise ExoError(f"{manifest_path.name} lists {len(chosen)} {cfg['vcf_selection']} {cfg['variant_class']} VCFs; expected one")
    pick = chosen[0]
    others = [{"file": Path(e["path"]).name, "variant_class": e["variant_class"], "selection": e["selection"]} for e in manifest["files"] if e is not pick]
    record = {"file": Path(pick["path"]).name, "variant_class": pick["variant_class"], "selection": pick["selection"]}
    return manifest, manifest_path.parent / pick["path"], others, {"record": record, "warnings": warnings}


def _resolve_inputs(args, cfg: dict) -> dict:
    """The run's files: from --input <case folder> (variant_calls.json, phenopacket.json or
    hpo_terms.tsv, qc.json, the PED), with explicit flags over them."""
    folder = Path(args.input) if args.input else None
    if folder is not None and not folder.is_dir():
        raise ExoError(f"--input {folder.name} is not a folder")

    def found(name: str) -> Path | None:
        return folder / name if folder is not None and (folder / name).is_file() else None

    inputs = {"warnings": [], "manifest": None, "vcf_record": None, "vcf_not_analysed": []}
    manifest_path = Path(args.variant_calls) if args.variant_calls else found("variant_calls.json")
    vcf = Path(args.vcf) if args.vcf else None
    ped = Path(args.ped) if args.ped else None
    if manifest_path is not None and vcf is None:
        manifest, vcf, others, picked = _pick_vcf(manifest_path, cfg)
        inputs.update(manifest=manifest, vcf_record=picked["record"], vcf_not_analysed=others)
        inputs["warnings"] += picked["warnings"]
        if ped is None:
            ped = manifest_path.parent / manifest["pedigree"]["path"]
    if vcf is None and folder is not None:
        vcfs = sorted(list(folder.glob("*.vcf")) + list(folder.glob("*.vcf.gz")))
        if len(vcfs) == 1:
            vcf = vcfs[0]
    if vcf is None or not vcf.is_file():
        raise ExoError("no VCF: give --vcf, --variant-calls, or --input <folder> holding variant_calls.json or one VCF")
    if ped is None and folder is not None:
        peds = sorted(folder.glob("*.ped"))
        ped = peds[0] if len(peds) == 1 else None
    if inputs["vcf_record"] is None:
        inputs["vcf_record"] = {"file": vcf.name, "variant_class": None, "selection": None}
    inputs.update(vcf=vcf, ped=ped,
                  phenopacket=Path(args.phenopacket) if args.phenopacket else found("phenopacket.json"),
                  hpo_terms=Path(args.hpo_terms) if args.hpo_terms else found("hpo_terms.tsv"),
                  qc=Path(args.qc) if args.qc else found("qc.json"))
    return inputs


def _assembly(args, manifest: dict | None) -> str:
    given = args.assembly or (manifest or {}).get("genome_build") or "GRCh38"
    if given not in runner.ASSEMBLIES:
        raise ExoError(f"assembly {given!r} is not GRCh38, GRCh37, hg38 or hg19")
    assembly = runner.ASSEMBLIES[given]
    if manifest and runner.ASSEMBLIES.get(manifest["genome_build"]) != assembly:
        raise ExoError(f"--assembly {args.assembly} differs from the manifest's genome_build {manifest['genome_build']}")
    return assembly


def run_exomiser(args, cfg: dict, output_dir: Path) -> dict:
    """Check the inputs and the install, write the analysis and the Phenopacket, run Exomiser
    and parse what it wrote."""
    inputs = _resolve_inputs(args, cfg)
    warnings = list(inputs["warnings"])
    vcf, ped = inputs["vcf"], inputs["ped"]
    assembly = _assembly(args, inputs["manifest"])
    samples = cio.read_vcf_header(vcf)["samples"] or []

    # Phenotypes: a version 2 Phenopacket (phenopacket/1.0), an upstream version 1 file, or hpo_terms.tsv.
    pp_doc, pp_given, terms = None, None, []
    people = {r["individual_id"]: r for r in _read_ped(ped)} if ped is not None else {}
    if inputs["phenopacket"] is not None:
        try:
            pp_doc = cio.read_document(inputs["phenopacket"])
        except cio.ContractError as error:
            raise ExoError(str(error)) from error
        version = runner.phenopacket_version(pp_doc) or ""
        if version.startswith("1"):
            pp_given = "1.0 (upstream file, passed as given)"
            terms = [f["type"]["id"] for f in pp_doc.get("phenotypicFeatures", []) if not f.get("negated")]
        else:
            errors = cio.validate(pp_doc, cio.load_schema("phenopacket", SCHEMA_DIR))
            if errors:
                raise ExoError(f"{inputs['phenopacket'].name} does not meet phenopacket/1.0: {errors[0]}")
            pp_given = "1.0"
            terms = [f["type"]["id"] for f in pp_doc["phenotypicFeatures"] if not f.get("excluded")]
        proband = (pp_doc.get("subject") or {}).get("id")
    elif inputs["hpo_terms"] is not None:
        schema = cio.load_schema("hpo-terms", SCHEMA_DIR)
        rows = cio.read_tsv(inputs["hpo_terms"], schema)
        errors = cio.validate_rows(rows, schema)
        if errors:
            raise ExoError(f"{inputs['hpo_terms'].name} does not meet hpo-terms/1.0: {errors[0]}")
        proband = (inputs["manifest"] or {}).get("proband_id")
        if proband is None:
            affected = [pid for pid, r in people.items() if r["phenotype"] == "2"]
            proband = affected[0] if len(affected) == 1 else (samples[0] if len(samples) == 1 else None)
        if proband is None:
            raise ExoError("cannot tell the proband: give a variant_calls.json or a PED with one affected individual")
        sex = {"1": "MALE", "2": "FEMALE"}.get(people.get(proband, {}).get("sex"))
        created = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        pp_doc = runner.phenopacket_v1_from_terms(rows, proband, sex, created)
        pp_given = "1.0 (from hpo_terms.tsv)"
        terms = [r["hpo_id"] for r in rows if r["subject"] == "proband" and r["status"] == "observed"]
    else:
        raise ExoError("no phenotypes: give --phenopacket or --hpo-terms (or --input with phenopacket.json or hpo_terms.tsv)")
    manifest_proband = (inputs["manifest"] or {}).get("proband_id")
    if manifest_proband and proband != manifest_proband:
        raise ExoError(f"the Phenopacket's subject is {proband}, the manifest's proband {manifest_proband}")
    if not terms:
        raise ExoError("no observed HPO term for the proband; hiPHIVE has nothing to match")

    # Samples, pedigree, QC.
    if proband not in samples:
        raise ExoError(f"proband {proband} is not a sample column of {vcf.name} (samples: {', '.join(samples)})")
    if len(samples) > 1 and ped is None:
        raise ExoError(f"{vcf.name} holds {len(samples)} samples; a multi-sample VCF needs a PED (--ped) so Exomiser knows the family")
    if ped is not None:
        if proband not in people:
            raise ExoError(f"proband {proband} is not in {ped.name}")
        if people[proband]["phenotype"] != "2":
            raise ExoError(f"proband {proband} is not marked affected in {ped.name}")
    qc_status = None
    if inputs["qc"] is not None:
        errors = cio.check_qc(inputs["qc"], ped, SCHEMA_DIR) if ped is not None else cio.validate(cio.read_document(inputs["qc"]), cio.load_schema("qc", SCHEMA_DIR))
        if errors:
            raise ExoError(f"{inputs['qc'].name} does not meet qc/0.9: " + "; ".join(errors[:3]))
        qc_status = cio.read_document(inputs["qc"])["overall_status"]
        if qc_status in cfg["qc_refuse_status"]:
            raise ExoError(f"QC overall_status is {qc_status} in {inputs['qc'].name}; the case stops before Exomiser (PLAN.md 8 step 4)")
        if qc_status != "pass":
            warnings.append(f"QC overall_status is {qc_status}: the run went ahead, but not every QC check passed")

    # Install.
    home = Path(args.exomiser_home or os.environ.get("EXOMISER_HOME", "")) if (args.exomiser_home or os.environ.get("EXOMISER_HOME")) else None
    data = Path(args.exomiser_data or os.environ.get("EXOMISER_DATA_DIRECTORY", "")) if (args.exomiser_data or os.environ.get("EXOMISER_DATA_DIRECTORY")) else None
    java = args.java or "java"
    needed = {"java", "jar", f"data phenotype {cfg['data_version']}", f"data {assembly} {cfg['data_version']}"}
    failed = [i for i in runner.check_install(home=home, data_dir=data, java=java, defaults=cfg) if i["item"] in needed and not i["ok"]]
    if failed:
        raise ExoError("the Exomiser install is not ready: " + "; ".join(f"{i['item']}: {i['detail']}" for i in failed))
    hpo = None
    obo = data / f"{cfg['data_version']}_phenotype" / "hp.obo"
    if obo.is_file():
        hpo = runner.read_obo(obo)
        unknown = runner.unknown_terms(terms, hpo)
        for ident, why in sorted(unknown.items()):
            warnings.append(f"{ident}: {why} ({hpo['release']}); Exomiser cannot match it")
    else:
        unknown = {}

    # Inputs for Exomiser.
    work = output_dir / "exomiser"
    (work / "input").mkdir(parents=True, exist_ok=True)
    analysis = work / "input" / "analysis.yml"
    analysis.write_text(runner.analysis_text(runner.analysis_document(cfg["analysis"], cfg["hiphive_run_params"])), encoding="utf-8")
    if pp_given.startswith("1.0 (upstream"):
        sample = inputs["phenopacket"].resolve()
    else:
        v1 = runner.phenopacket_v1(pp_doc) if pp_given == "1.0" else pp_doc
        sample = work / "input" / "phenopacket.v1.json"
        sample.write_text(json.dumps(v1, indent=2) + "\n", encoding="utf-8")
    case_id = args.case_id or (inputs["manifest"] or {}).get("case_id")
    prefix = case_id or "case"
    out = work / "output"
    out.mkdir(parents=True, exist_ok=True)
    cmd = runner.java_command(java=java, xmx=cfg["java_xmx"], jar=home / f"exomiser-cli-{cfg['exomiser_version']}.jar", data_dir=data.resolve(),
                              data_version=cfg["data_version"], assembly=assembly, analysis=analysis.resolve(), vcf=vcf.resolve(),
                              ped=ped.resolve() if ped is not None else None, sample=sample, out_dir=out.resolve(), prefix=prefix)
    log_path = out / f"{prefix}.log"
    started = datetime.datetime.now()
    with open(log_path, "w", encoding="utf-8") as handle:
        proc = subprocess.run(cmd, stdout=handle, stderr=subprocess.STDOUT, cwd=work)
    seconds = round((datetime.datetime.now() - started).total_seconds())
    if proc.returncode != 0:
        raise ExoError(f"Exomiser stopped with exit code {proc.returncode}; its log is exomiser/output/{log_path.name}")
    family = people.get(proband, {}).get("family_id")
    genmod = parse.genmod_scores(vcf, family) if family else {}
    parsed = parse_output(out, prefix, cfg, case_id=case_id, genmod=genmod, expected_sources=runner.check_hiphive_run_params(cfg["hiphive_run_params"]))
    if parsed["log"]["proband"] != proband:
        raise ExoError(f"Exomiser analysed {parsed['log']['proband']}, not the proband {proband}")
    parsed["warnings"] = warnings + parsed["warnings"]
    parsed["run"] = {
        "vcf": inputs["vcf_record"], "vcf_not_analysed": inputs["vcf_not_analysed"], "pedigree": ped.name if ped else None,
        "phenopacket": (inputs["phenopacket"] or inputs["hpo_terms"]).name, "phenopacket_given_to_exomiser": pp_given,
        "qc_status": qc_status, "assembly": assembly, "exomiser_seconds": seconds, "genmod_scores_read": len(genmod),
        "exomiser_hpo_release": hpo["release"] if hpo else None, "terms_unknown_to_exomiser": unknown,
        "inputs_for_reproducibility": {"vcf": vcf, "home": home, "data": data},
    }
    return parsed


# ------------------------------------------------------------------ report


def _fmt(value) -> str:
    if value is None:
        return ""
    if isinstance(value, float):
        return f"{value:.4f}"
    return str(value)


def _short(items: list[str], n: int = 4) -> str:
    return ", ".join(items[:n]) + (f" and {len(items) - n} more" if len(items) > n else "")


def _rs_id_line(counts: dict) -> str:
    """The report line on RS_ID cells that are not dbSNP identifiers (left out of rs_id)."""
    line = f"- RS_ID: {counts['n_rows']} variants.tsv rows held an identifier that is not dbSNP"
    if not counts["n_rows"]:
        return line
    parts = ", ".join(f"{prefix} {n}" for prefix, n in counts["by_prefix"].items())
    line += (f" ({parts}); {counts['n_dbvar']} are dbVar structural-variant accessions, which Exomiser adds itself, not dbSNP identifiers"
             + (f", and {counts['n_other']} are of another kind" if counts["n_other"] else "")
             + ". rs_id is left empty for them (empty means no dbSNP identifier given, not that none exists)")
    return line


def _report(parsed: dict, cfg: dict, mode: str, run: dict | None) -> str:
    rel, log, rows, cands = parsed["release"], parsed["log"], parsed["rows"], parsed["candidates"]
    default = rel["hiphive_sources"] == list(runner.SOURCES)
    lines = [f"# Exomiser base ranking ({SKILL_NAME} {VERSION})", "", f"> {DISCLAIMER}", "", "## Run", ""]
    lines += [
        f"- Mode: {mode}" + (" (bundled synthetic Exomiser output; genes FAKE1 to FAKE8 resolve to nothing)" if mode == "demo" else ""),
        f"- Case: {rows[0]['case_id'] if rows else None}; proband {log['proband']} (sample {log['proband_index']} of {log['n_samples']} in the VCF)",
        f"- Exomiser {rel['exomiser_version']}, assembly {log['assembly']} ({rel['genome_build']}), analysis mode from the bundled exome preset",
        f"- Data releases: genome {rel['genome_data_release']}, ClinVar {rel['clinvar_data_release']} (dated {rel['clinvar_data_date']}), "
        f"phenotype {rel['phenotype_data_release']} (dated {rel['phenotype_data_date']})",
        f"- hiPHIVE sources: {', '.join(rel['hiphive_sources'])}" + ("" if default else " (**non-default**: the sources left out were not run; their scores are not zero evidence)"),
        "- Inheritance filter: on; OMIM prioritiser: " + ("on" if log["omim_prioritiser"] else "off"),
        f"- Exomiser analysed {log['analysed_variants']} filtered variants in {log['analysed_genes']} genes",
        _rs_id_line(parsed["rs_id_not_dbsnp"]),
    ]
    if run:
        v = run["vcf"]
        lines.append(f"- VCF analysed: {v['file']}" + (f" ({v['variant_class']}, {v['selection']})" if v["variant_class"] else ""))
        for other in run["vcf_not_analysed"]:
            lines.append(f"- Not analysed by this run (not negative): {other['file']} ({other['variant_class']}, {other['selection']})")
        lines.append(f"- Phenotypes: {run['phenopacket']}; given to Exomiser as Phenopacket {run['phenopacket_given_to_exomiser']}")
        lines.append(f"- Pedigree: {run['pedigree'] or 'none (single-sample VCF)'}; QC: {run['qc_status'] or 'not given'}")
        lines.append(f"- Exomiser run time: {run['exomiser_seconds']} s")
    lines += ["", f"## Ranking ({len(rows)} gene and mode rows)", "",
              "| Rank | Gene | Mode | Combined | Phenotype | Variant | p | Human | Mouse | Fish | PPI | Diseases | Contributing variants |",
              "|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|"]
    for r in rows[:25]:
        lines.append(f"| {r['rank']} | {r['gene_symbol']} | {r['moi']} | {_fmt(r['combined_score'])} | {_fmt(r['pheno_score'])} | {_fmt(r['variant_score'])} | "
                     f"{_fmt(r['p_value'])} | {_fmt(r['human_pheno_score'])} | {_fmt(r['mouse_pheno_score'])} | {_fmt(r['fish_pheno_score'])} | "
                     f"{_fmt(r['ppi_score'])} | {_short(r['disease_ids'])} | {', '.join(r['variant_keys'])} |")
    if len(rows) > 25:
        lines.append(f"| ... | {len(rows) - 25} more rows in base_scores.tsv | | | | | | | | | | | |")
    lines += ["", "## Shortlist", "",
              f"candidates.tsv holds {len(cands)} rows: every mode and contributing variant of the {len(parsed['shortlisted'])} genes in the first "
              f"{cfg['shortlist_top_genes']} places of the ranking (ties kept). It carries no score and no rank; base_scores.tsv keeps every gene Exomiser ranked."]
    if parsed["warnings"]:
        lines += ["", "## Warnings", ""] + [f"- {w}" for w in parsed["warnings"]]
    lines += ["", "## Known limits", "",
              "- The exome preset prioritises coding and splice-region variants only: REMM is not installed, so non-coding variants of a genome are filtered out, not scored.",
              "- One VCF per run: structural variants and repeat expansions in other files of the manifest are not analysed here.",
              "- The ranking is Exomiser's; this skill adds no score of its own.",
              "", f"*{DISCLAIMER}*", ""]
    return "\n".join(lines)


# ------------------------------------------------------------------ output


def write_outputs(output_dir: Path, parsed: dict, cfg: dict, mode: str, record: list, run: dict | None = None, input_file: Path | None = None) -> dict:
    base_schema = cio.load_schema("base-scores", SCHEMA_DIR)
    cand_schema = cio.load_schema("candidates", SCHEMA_DIR)
    output_dir.mkdir(parents=True, exist_ok=True)
    cio.write_tsv(parsed["rows"], base_schema, output_dir / "base_scores.tsv")
    cio.write_tsv(parsed["candidates"], cand_schema, output_dir / "candidates.tsv")
    (output_dir / "report.md").write_bytes(_report(parsed, cfg, mode, run).encode("utf-8"))
    rel = parsed["release"]
    rows = parsed["rows"]
    summary = {
        "mode": mode,
        "n_base_rows": len(rows),
        "n_genes": len({parse._gene_key(r) for r in rows}),
        "n_candidate_rows": len(parsed["candidates"]),
        "n_shortlisted_genes": len(parsed["shortlisted"]),
        "top_genes": [r["gene_symbol"] for r in rows[:10]],
        "hiphive_sources": rel["hiphive_sources"],
        "hiphive_default": rel["hiphive_sources"] == list(runner.SOURCES),
        "exomiser_version": rel["exomiser_version"],
        "genome_build": rel["genome_build"],
        "rs_id_not_dbsnp": parsed["rs_id_not_dbsnp"],
        "contracts": {"base_scores": base_schema["x-contract"], "candidates": cand_schema["x-contract"]},
        "warnings": parsed["warnings"],
    }
    data = {
        "exomiser_output": {"prefix": parsed["prefix"], "files": sorted(p.name for p in parsed["files"].values())},
        "releases": {k: rel[k] for k in parse.RELEASE_COLUMNS if k != "hiphive_sources"},
        "log": {k: parsed["log"][k] for k in ("assembly", "proband", "proband_index", "n_samples", "inheritance_filter", "omim_prioritiser", "hiphive_flags", "analysed_genes", "analysed_variants")},
        "shortlisted_gene_ids": sorted(parsed["shortlisted"]),
        "settings": cfg,
    }
    if run:
        data.update({k: v for k, v in run.items() if k != "inputs_for_reproducibility"})
    datasets = []
    if mode == "demo":
        datasets.append(Dataset("clawbio", f"skills/{SKILL_NAME}/demo/exomiser_output", VERSION))
    else:
        datasets.append(Dataset(DATA_NAMESPACE, f"exomiser/data/{rel['phenotype_data_release']}_phenotype", rel["phenotype_data_release"]))
        assembly = parsed["log"]["assembly"]
        datasets.append(Dataset(DATA_NAMESPACE, f"exomiser/data/{rel['genome_data_release']}_{assembly}", rel["genome_data_release"]))
    checksum = cio.sha256_of(input_file) if input_file is not None and Path(input_file).is_file() else ""
    write_result_json(output_dir, SKILL_NAME, VERSION, summary, data, input_checksum=checksum, datasets=datasets)
    write_portable_commands_sh(
        output_dir,
        ReproCommand(script_path=Path("skills") / SKILL_NAME / "exomiser_prioritizer.py", args=record, comment=f"{SKILL_NAME} {VERSION}"),
        repo_root=SKILL_DIR.parents[1],
    )
    write_environment_yml(output_dir, f"clawbio-{SKILL_NAME}", ["jsonschema>=4.26.0", "pyyaml>=6.0"], conda_deps=["openjdk>=21"])
    files = sorted(p for p in output_dir.rglob("*") if p.is_file() and p.name != "checksums.sha256")
    write_checksums(files, output_dir, anchor=output_dir)
    return summary


# --------------------------------------------------------------------- CLI


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Run Exomiser 15.1.0 (hiPHIVE, inheritance filter) or parse its output, and write base_scores.tsv and candidates.tsv.")
    p.add_argument("--input", help="case folder: variant_calls.json (or one VCF), the PED, phenopacket.json or hpo_terms.tsv, and optionally qc.json")
    p.add_argument("--output", type=Path, help="output folder (must be new or empty)")
    p.add_argument("--demo", action="store_true", help="parse the bundled synthetic Exomiser output; needs no install")
    p.add_argument("--check", action="store_true", help="check Java, the Exomiser jar and the data files, then exit")
    p.add_argument("--parse", type=Path, help="parse a finished run's output folder instead of running Exomiser")
    p.add_argument("--prefix", help="output file prefix inside --parse (default: the only *.genes.tsv)")
    p.add_argument("--vcf", help="VCF to analyse (overrides the manifest)")
    p.add_argument("--ped", help="PED file of the family (pedigree/1.0)")
    p.add_argument("--phenopacket", help="phenopacket.json (phenopacket/1.0, version 2), or an upstream version 1 example file")
    p.add_argument("--hpo-terms", help="hpo_terms.tsv (hpo-terms/1.0); used when no Phenopacket is given")
    p.add_argument("--variant-calls", help="variant_calls.json (variant-calls/0.9)")
    p.add_argument("--qc", help="qc.json (qc/0.9); a failed QC stops the run before Exomiser")
    p.add_argument("--case-id", help="case identifier written on every row")
    p.add_argument("--assembly", help="GRCh38 (default), GRCh37, hg38 or hg19")
    p.add_argument("--config", type=Path, help="JSON file of {name: value} overriding exo_defaults.json")
    p.add_argument("--exomiser-home", help="folder of exomiser-cli-15.1.0.jar (default: $EXOMISER_HOME)")
    p.add_argument("--exomiser-data", help="Exomiser data folder holding 2512_phenotype, 2512_hg38, 2512_hg19 (default: $EXOMISER_DATA_DIRECTORY)")
    p.add_argument("--java", help="Java 21+ executable (default: java on PATH)")
    return p


def _check(args, cfg: dict) -> int:
    home = args.exomiser_home or os.environ.get("EXOMISER_HOME")
    data = args.exomiser_data or os.environ.get("EXOMISER_DATA_DIRECTORY")
    items = runner.check_install(home=Path(home) if home else None, data_dir=Path(data) if data else None, java=args.java or "java", defaults=cfg)
    for item in items:
        print(f"{'PASS' if item['ok'] else 'FAIL'}  {item['item']}: {item['detail']}")
    obo = Path(data) / f"{cfg['data_version']}_phenotype" / "hp.obo" if data else None
    if obo is not None and obo.is_file():
        print(f"INFO  HPO release of the phenotype data: {runner.read_obo(obo)['release']}")
    return 0 if all(i["ok"] for i in items) else 1


def _rp(value) -> ReproPath | None:
    return ReproPath(Path(value).resolve()) if value else None


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        cfg = load_defaults(args.config)
        if args.check:
            return _check(args, cfg)
        if not args.output:
            raise ExoError("--output is required")
        output_dir = Path(args.output)
        if output_dir.exists() and (not output_dir.is_dir() or any(output_dir.iterdir())):
            raise ExoError(f"{output_dir.name} already exists and is not empty; choose a new output folder")
        record: list = []
        if args.config is not None:
            record += ["--config", _rp(args.config)]
        run = None
        if args.demo:
            mode, input_file = "demo", DEMO_OUTPUT / f"{DEMO_PREFIX}.genes.tsv"
            parsed = parse_output(DEMO_OUTPUT, DEMO_PREFIX, cfg, case_id=cfg["demo_case_id"])
            record = ["--demo"] + record
        elif args.parse:
            mode = "parse"
            parsed = parse_output(args.parse, args.prefix, cfg, case_id=args.case_id)
            input_file = parsed["files"]["genes"]
            record = ["--parse", _rp(args.parse), "--prefix", parsed["prefix"]] + (["--case-id", args.case_id] if args.case_id else []) + record
        elif args.input or args.vcf or args.variant_calls:
            mode = "run"
            output_dir.mkdir(parents=True, exist_ok=True)
            parsed = run_exomiser(args, cfg, output_dir)
            run = parsed.pop("run")
            paths = run["inputs_for_reproducibility"]
            input_file = paths["vcf"]
            for flag, value in (("--input", args.input), ("--variant-calls", args.variant_calls), ("--vcf", args.vcf), ("--ped", args.ped),
                                ("--phenopacket", args.phenopacket), ("--hpo-terms", args.hpo_terms), ("--qc", args.qc),
                                ("--exomiser-home", paths["home"]), ("--exomiser-data", paths["data"])):
                if value:
                    record += [flag, _rp(value)]
            if args.java:
                record += ["--java", _rp(args.java) if os.sep in args.java else args.java]
            for flag, value in (("--case-id", args.case_id), ("--assembly", args.assembly)):
                if value:
                    record += [flag, value]
        else:
            raise ExoError("give --demo, --parse <folder>, --input <case folder>, --vcf or --check")
        record += ["--output", ReproPath(output_dir, anchor="output_dir")]
        summary = write_outputs(output_dir, parsed, cfg, mode, record, run=run, input_file=input_file)
    except ExoError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    for warning in summary["warnings"]:
        print(f"warning: {warning}", file=sys.stderr)
    print(f"wrote {summary['n_base_rows']} base rows ({summary['n_genes']} genes) and {summary['n_candidate_rows']} candidate rows "
          f"({summary['n_shortlisted_genes']} shortlisted genes); hiPHIVE sources {', '.join(summary['hiphive_sources'])}; in {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
