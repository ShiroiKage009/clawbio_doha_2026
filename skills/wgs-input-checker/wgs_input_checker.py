#!/usr/bin/env python3
"""wgs-input-checker: check an aligned and annotated trio (annotated VCFs, PED, BAM/CRAM and the
QC outputs that came with them) and write its call manifest, QC and must-review rows under the
contracts variant-calls/0.9, qc/0.9 and must-review/0.9. Runs no pipeline and no aligner.

    python wgs_input_checker.py --demo --output out/
    python wgs_input_checker.py --input results/ --output out/            # nf-core/raredisease layout
    python wgs_input_checker.py --ped fam.ped --snv-vcf calls.vcf.gz --alignment a.cram ... --output out/

Exit status: 0 when the contract files were written (whatever the QC outcome, which is in
qc.json), 1 when an input check failed (report.md and result.json say which; no contract file is
written), 2 for a usage or configuration error.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import sys
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
SKILL_NAME = "wgs-input-checker"
DEMO_CASE = SKILL_DIR / "demo" / "democase"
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


config = _load_sibling("wic_config")
inputs = _load_sibling("wic_inputs")
outputs = _load_sibling("wic_outputs")
VERSION = skill_version(__file__)
VCF_FLAGS = {"snv_vcf": "snv_indel", "sv_vcf": "sv_cnv", "mt_vcf": "mitochondrial", "me_vcf": "mobile_element", "repeat_vcf": "repeat_expansion"}


class UsageError(ValueError):
    pass


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Check an aligned and annotated trio and write variant_calls.json, qc.json and must_review.tsv.")
    p.add_argument("--input", help="a folder holding the case's files, laid out as nf-core/raredisease 4.0.0 writes its results")
    p.add_argument("--output", help="new or empty output folder")
    p.add_argument("--demo", action="store_true", help="check the bundled synthetic trio")
    p.add_argument("--ped", help="the PED file (replaces the folder's)")
    p.add_argument("--snv-vcf", action="append", default=[], help="annotated small-variant VCF (required, from here or the folder)")
    p.add_argument("--sv-vcf", action="append", default=[], help="annotated structural-variant VCF")
    p.add_argument("--mt-vcf", action="append", default=[], help="annotated mitochondrial VCF")
    p.add_argument("--me-vcf", action="append", default=[], help="annotated mobile-element VCF")
    p.add_argument("--repeat-vcf", action="append", default=[], help="Stranger-annotated repeat-expansion VCF")
    p.add_argument("--alignment", action="append", default=[], help="a BAM or CRAM file, one per sample (its index next to it)")
    p.add_argument("--tool-output", action="append", default=[], help="a QC or caller output recognised by its file name (peddy, mosdepth, GATK "
                   "contamination, VerifyBamID2, ngs-bits, ExpansionHunter per-sample VCF, mitochondrial deletion screen, pipeline versions)")
    p.add_argument("--versions", help="tab-separated table with the columns 'tool' and 'version' (others ignored): the versions of the tools "
                   "whose outputs are given, named as qc.json names them (e.g. 'VerifyBamID2', 'ngs-bits SampleGender', 'mosdepth')")
    p.add_argument("--reference-name", help="file name of the reference FASTA the calls were made on")
    p.add_argument("--reference-fasta", help="the reference FASTA the calls were made on: its name is recorded and its sha256 computed; "
                   "a Picard .dict next to it is compared by MD5 with the BAM/CRAM and VCF headers")
    p.add_argument("--proband", help="the proband, when several individuals are affected")
    p.add_argument("--case-id", help="the expected case: must equal the PED family")
    p.add_argument("--cut-reference", action="store_true", help="accept contig lengths that differ from GRCh38 (test data cut from GRCh38)")
    p.add_argument("--config", help="JSON file of {name: value} overriding wic_defaults.json")
    return p


def _rp(value) -> ReproPath:
    return ReproPath(Path(value).resolve())


def _relative_name(path: Path) -> str:
    return Path(path).name


def write_input_checks(path: Path, items: list[dict]) -> None:
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["check", "subject", "status", "detail"])
        for item in items:
            writer.writerow([item["check"], item["subject"], item["status"], item["detail"]])


def input_status(items: list[dict]) -> str:
    statuses = {i["status"] for i in items}
    return "fail" if "fail" in statuses else ("warn" if statuses & {"warn", "not_assessed"} else "pass")


def _qc_rows(doc: dict) -> list[str]:
    rows = ["| Check | Samples | Status | Metric | Value | Expected | Tool |", "|---|---|---|---|---|---|---|"]
    for c in doc["checks"]:
        rows.append(f"| {c['check']} | {', '.join(c['sample_ids'])} | {c['status']} | {c['metric']} | {c['value']} | {c.get('expected')} | {c['tool']} |")
    return rows


def render_report(summary: dict, mode: str, args_used: list[str]) -> str:
    status = input_status(summary["input_checks"])
    lines = [f"# WGS input check ({SKILL_NAME} {VERSION})", "", f"> {DISCLAIMER}", "",
             f"- Case: {summary['case_id'] or 'unknown'}; proband: {summary['proband'] or 'unknown'}; individuals: {', '.join(summary['samples']) or 'none'}",
             f"- Mode: {mode}; options: {' '.join(args_used) or 'none'}",
             f"- Input checks: **{status}**" + (" (contract files not written)" if summary["blocked"] else ""),
             ]
    if summary.get("reference"):
        ref = summary["reference"]
        lines.append(f"- Reference: {ref['name']} (source: {ref['source'] or 'none'}; sha256 {ref['sha256'] or 'not computed'})")
    if summary.get("qc"):
        lines.append(f"- QC overall status (qc/0.9): **{summary['qc']['overall_status']}**")
        lines.append(f"- Must-review rows: {summary['must_review_rows']}")
    lines += ["", "## Input checks", "", "| Check | Subject | Status | Detail |", "|---|---|---|---|"]
    lines += [f"| {i['check']} | {i['subject']} | {i['status']} | {i['detail']} |" for i in summary["input_checks"]]
    if summary["vcf_reports"]:
        lines += ["", "## Annotation fields per VCF", "", "Declared in each header; the count is of records that carry the field.", "",
                  "Normalised: one ALT per record and no record that bcftools norm would realign or trim, judged from the alleles "
                  "(REF is not compared with the reference).", "",
                  "| File | Class | Records | Multi-ALT | To realign or trim | INFO fields declared | Records carrying expected INFO fields |",
                  "|---|---|---|---|---|---|---|"]
        for f in summary["vcf_reports"]:
            carried = ", ".join(f"{k} {v}" for k, v in f["records_with_field"].items()) or "none expected"
            lines.append(f"| {f['name']} | {f['variant_class']}/{f['selection']} | {f['records']} | {f['multi_alt_records']} | {f['realign_records']} | "
                         f"{', '.join(f['info_ids'])} | {carried} |")
    if summary["alignment_reports"]:
        lines += ["", "## BAM/CRAM headers", "", "| File | Format | Read-group samples | Contigs | Read by |", "|---|---|---|---|---|"]
        lines += [f"| {a['name']} | {a['format']} | {', '.join(a['read_group_samples'])} | {a['contigs']} | {a['reader']} |" for a in summary["alignment_reports"]]
    if summary.get("qc"):
        lines += ["", "## QC checks (qc.json)", "",
                  "Rows whose tool is 'wgs-input-checker VCF estimate' are estimates made from the small-variant VCF's genotypes, "
                  "not outputs of a QC tool; their detail says how. Contamination is never estimated.", ""]
        lines += _qc_rows(summary["qc"])
        counts: dict = {}
        for row in summary.get("must_review", []):
            counts[(row["call_type"], row["status"])] = counts.get((row["call_type"], row["status"]), 0) + 1
        lines += ["", "## Must-review rows (must_review.tsv)", "", "| Call type | Status | Rows |", "|---|---|---|"]
        lines += [f"| {k[0]} | {k[1]} | {v} |" for k, v in sorted(counts.items())]
        lines += ["", f"Variant classes not given: {', '.join(summary['absent_classes']) or 'none'}."]
    lines += ["", "---", "", f"*{DISCLAIMER}*", ""]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        cfg = config.load_defaults(Path(args.config) if args.config else None)
        if not args.output:
            raise UsageError("--output is required")
        out = Path(args.output)
        if out.exists() and (not out.is_dir() or any(out.iterdir())):
            raise UsageError(f"{out.name} already exists and is not empty; choose a new output folder")
        explicit_vcfs = {cls: getattr(args, flag) for flag, cls in VCF_FLAGS.items() if getattr(args, flag)}
        if not (args.demo or args.input or args.ped or explicit_vcfs):
            raise UsageError("give --demo, --input <folder>, or --ped with --snv-vcf")
        if args.reference_name is not None and args.reference_fasta is not None:
            raise UsageError("give one of --reference-name and --reference-fasta")
        if args.reference_name is not None and (not args.reference_name.strip() or any(c in args.reference_name for c in "/\\")):
            raise UsageError("--reference-name takes a file name, without a folder (use --reference-fasta for the file itself)")
        for flag, value in (("--versions", args.versions), ("--reference-fasta", args.reference_fasta)):
            if value is not None and not Path(value).is_file():
                raise UsageError(f"{flag} {Path(value).name}: not found")
        input_dir = DEMO_CASE if args.demo else (Path(args.input) if args.input else None)
        inv = inputs.collect(cfg, input_dir=input_dir, ped=args.ped, vcfs=explicit_vcfs, alignments=args.alignment, tool_outputs=args.tool_output)
    except (config.ConfigError, inputs.InputsError, UsageError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2

    record: list = ["--demo"] if args.demo else []
    used: list[str] = ["--demo"] if args.demo else []
    if args.input and not args.demo:
        record += ["--input", _rp(args.input)]
        used += ["--input", _relative_name(args.input)]
    if args.ped:
        record += ["--ped", _rp(args.ped)]
        used += ["--ped", _relative_name(args.ped)]
    for flag in VCF_FLAGS:
        for value in getattr(args, flag):
            record += [f"--{flag.replace('_', '-')}", _rp(value)]
            used += [f"--{flag.replace('_', '-')}", _relative_name(value)]
    for flag, values in (("--alignment", args.alignment), ("--tool-output", args.tool_output)):
        for value in values:
            record += [flag, _rp(value)]
            used += [flag, _relative_name(value)]
    for flag, value in (("--versions", args.versions), ("--reference-fasta", args.reference_fasta)):
        if value:
            record += [flag, _rp(value)]
            used += [flag, _relative_name(value)]
    for flag, value in (("--reference-name", args.reference_name), ("--proband", args.proband), ("--case-id", args.case_id)):
        if value:
            record += [flag, value]
            used += [flag, value]
    if args.cut_reference:
        record.append("--cut-reference")
        used.append("--cut-reference")
    if args.config:
        record += ["--config", _rp(args.config)]
        used += ["--config", _relative_name(args.config)]
    record += ["--output", ReproPath(out, anchor="output_dir")]

    out.mkdir(parents=True, exist_ok=True)
    summary = outputs.check_case(inv, out, cfg, producer_version=VERSION, proband=args.proband, expected_case=args.case_id, cut_reference=args.cut_reference,
                                 versions_table=Path(args.versions) if args.versions else None, reference_name=args.reference_name,
                                 reference_fasta=Path(args.reference_fasta) if args.reference_fasta else None)
    mode = "demo" if args.demo else "check"
    write_input_checks(out / "input_checks.tsv", summary["input_checks"])
    (out / "report.md").write_text(render_report(summary, mode, used), encoding="utf-8")
    status = input_status(summary["input_checks"])
    result_summary = {"case_id": summary["case_id"], "proband": summary["proband"], "input_status": status,
                      "qc_overall_status": summary["qc"]["overall_status"] if summary.get("qc") else None,
                      "must_review_rows": summary["must_review_rows"], "contract_files_written": not summary["blocked"],
                      "contract_errors": len(summary["contract_errors"])}
    data = {"mode": mode, "options": used, "input_checks": summary["input_checks"], "vcfs": summary["vcf_reports"],
            "alignments": summary["alignment_reports"], "absent_classes": summary["absent_classes"], "contract_errors": summary["contract_errors"],
            "estimates": summary.get("estimates"), "reference": summary.get("reference"), "tool_versions": summary.get("versions"), "settings": cfg}
    datasets = [Dataset("clawbio", f"skills/{SKILL_NAME}/demo/democase", VERSION)] if args.demo else []
    snv = next((v["path"] for v in inv["vcfs"] if v["variant_class"] == "snv_indel"), None)
    checksum = outputs.cio.sha256_of(snv) if snv else ""
    ok = not summary["blocked"] and not summary["contract_errors"]
    write_result_json(out, SKILL_NAME, VERSION, result_summary, data, input_checksum=checksum, datasets=datasets,
                      status="ok" if ok else "error", ok=ok)
    write_portable_commands_sh(out, ReproCommand(script_path=Path("skills") / SKILL_NAME / "wgs_input_checker.py", args=record,
                                                  comment=f"{SKILL_NAME} {VERSION}"), repo_root=SKILL_DIR.parents[1])
    write_environment_yml(out, f"clawbio-{SKILL_NAME}", ["jsonschema>=4.26.0"])
    files = sorted(p for p in out.rglob("*") if p.is_file() and p.name != "checksums.sha256")
    write_checksums(files, out, anchor=out)

    if summary["blocked"]:
        failed = [f"{i['check']} ({i['subject']}): {i['detail']}" for i in summary["input_checks"] if i["status"] == "fail"]
        print("input check failed; no contract file written:\n  " + "\n  ".join(failed), file=sys.stderr)
        return 1
    if summary["contract_errors"]:
        print("contract validation failed:\n  " + "\n  ".join(summary["contract_errors"]), file=sys.stderr)
        return 1
    print(f"case {summary['case_id']}: input checks {status}; QC {summary['qc']['overall_status']}; {len(summary['files'])} VCFs in the manifest; "
          f"{summary['must_review_rows']} must-review rows; in {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
