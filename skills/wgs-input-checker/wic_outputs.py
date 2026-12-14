"""Check a case's inputs, then write its contract files: family.ped (pedigree/1.0),
variant_calls.json with the VCFs under calls/ (variant-calls/0.9), qc.json (qc/0.9) and
must_review.tsv (must-review/0.9). Each file is validated with the skill's copy of contract_io.
A failed input check writes none of them.
"""

from __future__ import annotations

import importlib.util
import json
import os
import shutil
import sys
from pathlib import Path


def _load_sibling(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, Path(__file__).resolve().parent / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


cio = _load_sibling("wic_contract_io")
vcf = _load_sibling("wic_vcf")
aln = _load_sibling("wic_alignment")
pedmod = _load_sibling("wic_pedigree")
checksmod = _load_sibling("wic_checks")
est = _load_sibling("wic_estimates")
qc = _load_sibling("wic_qc")
mr = _load_sibling("wic_must_review")
verm = _load_sibling("wic_versions")
refm = _load_sibling("wic_reference")

PRODUCER = "wgs-input-checker"


def read_versions(path: Path | None) -> dict:
    """{tool: version} from nf_core_raredisease_software_mqc_versions.yml: indented 'key: value'
    lines under each process (two-level YAML read line by line); the first value of a key wins."""
    versions: dict = {}
    if path is None:
        return versions
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line.startswith((" ", "\t")) and ":" in line:
            key, _, value = line.strip().partition(":")
            value = value.strip().strip("'\"")
            if key and value:
                versions.setdefault(key, value)
    return versions


def read_params(paths: list[Path]) -> dict:
    """The newest params_<date>.json of the pipeline, or {}."""
    for path in sorted(paths, key=lambda p: p.name, reverse=True):
        try:
            return json.loads(Path(path).read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            continue
    return {}


def _item(check, subject, status, detail):
    return {"check": check, "subject": subject, "status": status, "detail": detail}


def _callers(cls: str, info: dict, defaults: dict) -> list[str]:
    if cls in ("snv_indel", "mitochondrial"):
        return sorted(set(info["caller_values"]))
    if cls == "sv_cnv":
        return sorted({part for value in info["caller_values"] for part in value.split("|") if part})
    if cls == "mobile_element":
        return list(defaults["mobile_element_callers"])
    return list(defaults["repeat_callers"])


def _caller_field(cls: str, defaults: dict) -> str | None:
    if cls in ("snv_indel", "mitochondrial"):
        return defaults["small_variant_caller_info_field"]
    if cls == "sv_cnv":
        return defaults["sv_caller_info_field"]
    return None


def _place(source: Path, target: Path) -> str:
    """Hard-link the VCF next to the manifest where the filesystem allows, else copy it; the same
    for its index."""
    target.parent.mkdir(parents=True, exist_ok=True)
    how = "linked"
    try:
        os.link(source, target)
    except OSError:
        shutil.copy2(source, target)
        how = "copied"
    for suffix in (".tbi", ".csi"):
        index = Path(str(source) + suffix)
        if index.is_file():
            try:
                os.link(index, Path(str(target) + suffix))
            except OSError:
                shutil.copy2(index, Path(str(target) + suffix))
    return how


def _estimate_source(vcfs: list[dict]) -> dict | None:
    snv = [v for v in vcfs if v["variant_class"] == "snv_indel"]
    for selection in ("research", None, "clinical"):
        for v in snv:
            if v["selection"] == selection:
                return v
    return None


def _normalisation_item(info: dict) -> dict:
    """variant-calls/0.9 'normalised': true only when every record has one ALT and none would be
    realigned or trimmed by bcftools norm (wic_vcf.needs_realign, from the alleles)."""
    how = ("checked over every record from the alleles, as bcftools norm -f would judge them; "
           "that REF matches the reference is not checked")
    if info["records"] == 0:
        return _item("normalisation", info["name"], "pass", "no record: 'normalised' true holds vacuously")
    if info["multi_alt_records"] == 0 and info["realign_records"] == 0:
        n = info["records"]
        return _item("normalisation", info["name"], "pass", f"{n} record{'s' if n != 1 else ''}: one ALT each, none to realign or trim ({how})")
    parts = []
    if info["multi_alt_records"]:
        parts.append(f"{info['multi_alt_records']} record{'s' if info['multi_alt_records'] != 1 else ''} with more than one ALT")
    if info["realign_records"]:
        parts.append(f"{info['realign_records']} record{'s' if info['realign_records'] != 1 else ''} that bcftools norm would realign or trim")
    return _item("normalisation", info["name"], "warn", f"{' and '.join(parts)} of {info['records']}: 'normalised' is false ({how})")


def _unknown_versions_item(qc_doc: dict, rows: list[dict]) -> dict:
    tools = sorted({c["tool"] for c in qc_doc["checks"] if c["tool_version"] == "unknown"}
                   | {r["tool"] for r in rows if r.get("tool_version") == "unknown" and r.get("status") != "not_assessed"})
    if tools:
        return _item("tool versions", "qc.json", "warn", f"no version stated for {', '.join(tools)}: tool_version is 'unknown'. "
                     "Give a --versions table (columns tool and version) or the pipeline's software-versions file")
    return _item("tool versions", "qc.json", "pass", "every tool output read has a stated version")


def check_case(inv: dict, out_dir: Path, defaults: dict, *, producer_version: str, proband: str | None = None,
               expected_case: str | None = None, cut_reference: bool = False, versions_table: Path | None = None,
               reference_name: str | None = None, reference_fasta: Path | None = None) -> dict:
    out = Path(out_dir)
    found: list[dict] = []
    summary = {"blocked": True, "input_checks": found, "vcf_reports": [], "alignment_reports": [], "contract_errors": [],
               "case_id": None, "proband": None, "samples": [], "qc": None, "must_review_rows": 0, "files": [], "absent_classes": [],
               "reference": None, "versions": {}}

    if inv["pedigree"] is None:
        found.append(_item("pedigree", "case", "fail", "no PED file given (--ped, or pedigree/<case>.ped in the folder)"))
        return summary
    try:
        ped = pedmod.read_ped(inv["pedigree"])
        chosen = pedmod.proband(ped, proband)
    except pedmod.PedigreeError as error:
        found.append(_item("pedigree", inv["pedigree"].name, "fail", str(error)))
        return summary
    case_id = pedmod.family_id(ped)
    summary.update(case_id=case_id, proband=chosen, samples=pedmod.samples(ped))
    if expected_case and expected_case != case_id:
        found.append(_item("pedigree", inv["pedigree"].name, "fail", f"the pedigree's family is {case_id}; --case-id gave {expected_case}"))
    else:
        found.append(_item("pedigree", inv["pedigree"].name, "pass", f"family {case_id}, {len(ped)} individuals, proband {chosen}"))

    present = sorted({v["variant_class"] for v in inv["vcfs"]})
    for required in defaults["required_variant_classes"]:
        if required not in present:
            found.append(_item("variant classes", "case", "fail", f"no {required} VCF given (required): small variants are the case's base"))
    absent = sorted(set(defaults["variant_vcf_patterns"]) - set(present))
    summary["absent_classes"] = absent
    keys = [(v["variant_class"], v["selection"]) for v in inv["vcfs"]]
    for key in sorted(set(keys), key=str):
        if keys.count(key) > 1:
            found.append(_item("variant classes", "case", "fail", f"two VCFs of class {key[0]}, selection {key[1]}: name one"))
    found.append(_item("variant classes", "case", "pass" if present else "fail", f"given: {present or 'none'}; not given: {absent or 'none'}"))

    headers: dict[str, list] = {}
    vcf_infos: list[dict] = []
    source = _estimate_source(inv["vcfs"])
    estimator = est.Estimator(ped, defaults)
    for entry in inv["vcfs"]:
        path, cls = entry["path"], entry["variant_class"]
        hook = estimator.add if entry is source else None
        try:
            info = vcf.scan_vcf(path, caller_field=_caller_field(cls, defaults), fields=defaults["expected_info_fields"].get(cls, []), on_record=hook)
        except (ValueError, OSError, EOFError) as error:
            found.append(_item("vcf readable", path.name, "fail", str(error)))
            continue
        info.update(name=path.name, variant_class=cls, selection=entry["selection"], path=path)
        if entry is source:
            estimator.vcf_samples = info["samples"]
        headers[path.name] = info["contigs"]
        vcf_infos.append(info)
    eh_infos = []
    for entry in inv["tool_outputs"].get("expansionhunter_vcf", []):
        try:
            info = vcf.scan_vcf(entry["path"])
        except (ValueError, OSError, EOFError) as error:
            found.append(_item("vcf readable", entry["path"].name, "fail", str(error)))
            continue
        info.update(name=entry["path"].name, variant_class="expansionhunter_vcf")
        headers[entry["path"].name] = info["contigs"]
        eh_infos.append(info)
    alignment_infos, alignment_sq = {}, {}
    for path in inv["alignments"]:
        try:
            header = aln.read_header(path)
        except aln.AlignmentError as error:
            found.append(_item("alignment readable", path.name, "fail", str(error)))
            continue
        headers[path.name] = header["contigs"]
        alignment_sq[path.name] = header.get("sq", {})
        alignment_infos[path.name] = {"read_group_samples": header["read_group_samples"], "index": aln.index_of(path) is not None}
        summary["alignment_reports"].append({"name": path.name, "format": header["format"], "reader": header["reader"],
                                             "read_group_samples": header["read_group_samples"], "contigs": len(header["contigs"])})

    found += checksmod.contig_checks(headers, defaults, cut_reference=cut_reference)
    found += checksmod.sample_checks(vcf_infos + [dict(i, variant_class="expansionhunter_vcf") for i in eh_infos], ped)
    found += checksmod.alignment_checks(alignment_infos, ped)
    found += checksmod.field_checks(vcf_infos + eh_infos, defaults)
    found += [_normalisation_item(info) for info in sorted(vcf_infos, key=lambda i: i["name"])]

    nfcore = read_versions(next((e["path"] for e in inv["tool_outputs"].get("software_versions", [])), None))
    table = None
    if versions_table is not None:
        try:
            table = verm.read_versions_table(versions_table)
        except (verm.VersionsError, OSError, UnicodeDecodeError) as error:
            found.append(_item("tool versions", Path(versions_table).name, "fail", str(error)))
    versions, version_items = verm.merge(nfcore, table, source_name=Path(versions_table).name if versions_table else None)
    found += version_items
    summary["versions"] = versions
    params = read_params([e["path"] for e in inv["tool_outputs"].get("pipeline_params", [])])
    source_info = next((i for i in vcf_infos if source is not None and i["path"] == source["path"]), None)
    resolved = refm.resolve(fasta=reference_fasta, name=reference_name, params_fasta=params.get("fasta"),
                            vcf_reference=vcf.reference_line(source_info["meta"]) if source_info else None, alignment_sq=alignment_sq,
                            vcf_md5=vcf.contig_md5(source_info["meta"]) if source_info else {}, vcf_name=source_info["name"] if source_info else None)
    found += resolved["items"]
    summary["reference"] = {"name": resolved["reference"]["name"], "sha256": resolved["reference"]["sha256"], "source": resolved["source"],
                            "statements": resolved["statements"]}
    individuals = set(pedmod.samples(ped))
    for kind, entries in sorted(inv["tool_outputs"].items()):
        for entry in entries:
            if entry.get("sample") and entry["sample"] not in individuals:
                found.append(_item("tool outputs", entry["path"].name, "warn", f"names sample {entry['sample']}, not an individual of the pedigree: not read"))
    for info in vcf_infos:
        summary["vcf_reports"].append({k: info[k] for k in ("name", "variant_class", "selection", "fileformat", "samples", "records", "multi_alt_records",
                                                            "realign_records", "info_ids", "format_ids", "records_with_field")})
    if any(c["status"] == "fail" for c in found):
        return summary

    summary["blocked"] = False
    out.mkdir(parents=True, exist_ok=True)
    ped_path = out / "family.ped"
    pedmod.write_ped(ped, ped_path)
    files = []
    for info in sorted(vcf_infos, key=lambda i: (i["variant_class"], i["selection"] or "")):
        cls = info["variant_class"]
        rel = f"calls/{info['name']}"
        how = _place(info["path"], out / rel)
        files.append({
            "path": rel, "sha256": cio.sha256_of(out / rel), "variant_class": cls, "selection": info["selection"],
            "samples": info["samples"], "callers": _callers(cls, info, defaults),
            # Checked over every record: one ALT each, and no record that bcftools norm would realign
            # or trim (judged from the alleles; REF against the reference is not checked).
            "normalised": info["multi_alt_records"] == 0 and info["realign_records"] == 0,
            "info_fields": [f for f in defaults["expected_info_fields"].get(cls, []) if f in info["info_ids"]],
            "format_fields": [f for f in defaults["expected_format_fields"].get(cls, []) if f in info["format_ids"] and f != "GT"],
        })
        summary["files"].append({"path": rel, "placed": how})
    manifest = {"contract": "variant-calls/0.9", "case_id": case_id, "genome_build": defaults["genome_build"], "contig_style": "chr",
                "reference": dict(resolved["reference"]), "proband_id": chosen,
                "pedigree": {"path": "family.ped", "sha256": cio.sha256_of(ped_path)}, "files": files,
                "producer": {"skill": PRODUCER, "version": producer_version}}
    (out / "variant_calls.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    estimate_checks = []
    if source is not None and any(i["path"] == source["path"] for i in vcf_infos):
        stats = estimator.result()
        stats["vcf_samples"] = estimator.vcf_samples
        stats["chrY_declared"] = any(c == "chrY" for c, _ in headers.get(source["path"].name, []))
        estimate_checks = est.checks_from(stats, ped, defaults, source_file=source["path"].name, tool_version=producer_version)
        summary["estimates"] = {"source_file": source["path"].name, "sex": stats["sex"],
                                "pairs": {f"{a}|{b}": v for (a, b), v in stats["pairs"].items()}, "trios": stats["trios"]}
    qc_doc = qc.qc_document(inv["tool_outputs"], case_id=case_id, pedigree=ped, defaults=defaults, versions=versions,
                            producer_version=producer_version, estimate_checks=estimate_checks, genome_build=defaults["genome_build"])
    (out / "qc.json").write_text(json.dumps(qc_doc, indent=2) + "\n", encoding="utf-8")
    summary["qc"] = qc_doc

    sv = next((i["path"] for i in vcf_infos if i["variant_class"] == "sv_cnv" and i["selection"] in ("research", None)), None)
    stranger = next((i["path"] for i in vcf_infos if i["variant_class"] == "repeat_expansion"), None)
    rows = mr.must_review_rows(inv["tool_outputs"], case_id=case_id, pedigree=ped, proband=chosen, defaults=defaults, versions=versions,
                               params=params, sv_vcf=sv, stranger_vcf=stranger)
    schema = cio.load_schema("must-review")
    cio.write_tsv(rows, schema, out / "must_review.tsv")
    summary["must_review_rows"] = len(rows)
    summary["must_review"] = rows
    found.append(_unknown_versions_item(qc_doc, rows))

    errors = [f"variant_calls.json: {e}" for e in cio.check_variant_calls(out / "variant_calls.json")]
    errors += [f"qc.json: {e}" for e in cio.check_qc(out / "qc.json", ped_path)]
    errors += [f"must_review.tsv: {e}" for e in cio.validate_file(out / "must_review.tsv", schema)]
    summary["contract_errors"] = errors
    return summary
