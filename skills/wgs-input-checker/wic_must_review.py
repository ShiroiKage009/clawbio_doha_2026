"""must_review.tsv (must-review/0.9) from nf-core/raredisease 4.0.0 outputs.

Rows, per sample: one per ExpansionHunter locus (Stranger's catalogue facts attached), one
SMN1 row, the three numbers of the mitochondrial deletion screen, and MitoSAlt's events or the
statement that it reported none. Facts only; no score and no threshold (PLAN.md 7.4).
"""

from __future__ import annotations

import importlib.util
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


_vcf = _load_sibling("wic_vcf")
parse_mt_deletions, parse_repci, parse_repcn, read_vcf, strip_chr = (_vcf.parse_mt_deletions, _vcf.parse_repci, _vcf.parse_repcn, _vcf.read_vcf, _vcf.strip_chr)

COLUMNS_EMPTY = {"gene_id": None, "gene_symbol": None, "locus": None, "contig": None, "start": None, "end": None, "measure": None, "values": [],
                 "value_intervals": [], "locus_coverage": None, "filters": [], "tool_calls": [], "catalogue_normal_max": None,
                 "catalogue_pathologic_min": None, "reference_source": None, "inheritance_mode": None, "disease_label": None,
                 "source_file": None, "detail": None}


def _row(case_id, sample, role, call_type, status, tool, version, **fields) -> dict:
    row = {"case_id": case_id, "sample_id": sample, "sample_role": role, "call_type": call_type, "status": status, "genome_build": "GRCh38",
           "tool": tool, "tool_version": version or "unknown"}
    row.update(COLUMNS_EMPTY)
    row.update(fields)
    return row


def _roles(pedigree: list[dict], proband: str) -> dict:
    return {p["individual_id"]: ("proband" if p["individual_id"] == proband else "relative") for p in pedigree}


def _float(text) -> float | None:
    try:
        return float(text)
    except (TypeError, ValueError):
        return None


def _carried(gt: str) -> bool:
    """True when the sample's GT in a Stranger record holds that record's ALT allele (1)."""
    return "1" in gt.replace("|", "/").split("/")


def _stranger(path: Path | None) -> tuple[dict, str | None]:
    if path is None or not Path(path).is_file():
        return {}, None
    path = Path(path)
    _, _, records = read_vcf(path)
    by_locus: dict[str, list[dict]] = {}
    for record in records:
        locus = record["info"].get("REPID")
        if isinstance(locus, str):
            by_locus.setdefault(locus, []).append(record)
    return by_locus, path.name


def _repeat_rows(path, case_id, sample, role, versions, catalogue, stranger, stranger_file) -> list[dict]:
    eh_version = versions.get("expansionhunter")
    if path is None:
        return [_row(case_id, sample, role, "repeat_expansion", "not_assessed", "ExpansionHunter", eh_version,
                     detail="no ExpansionHunter VCF given for this sample (<sample>_repeat_expansion.vcf)")]
    _, samples, records = read_vcf(path)
    rows = []
    for record in records:
        locus = record["info"].get("REPID")
        fields = record["samples"].get(sample) or (record["samples"].get(samples[0]) if samples else {})
        values = parse_repcn(fields.get("REPCN", "."))
        intervals = parse_repci(fields.get("REPCI", "."))
        coverage = _float(fields.get("LC"))
        filters = list(record["filter"])
        annotated = stranger.get(locus, [])
        info = annotated[0]["info"] if annotated else {}
        tool_calls = [r["info"].get("STR_STATUS") for r in annotated if _carried(r["samples"].get(sample, {}).get("GT", "./."))
                      and isinstance(r["info"].get("STR_STATUS"), str)]
        hgnc = info.get("HGNCId")
        source_bits = [b for b in (info.get("SourceDisplay"), " ".join(x for x in (info.get("Source"), info.get("SourceId")) if isinstance(x, str))) if b]
        reference = "; ".join([f"ExpansionHunter variant catalogue {catalogue}" if catalogue else "ExpansionHunter variant catalogue"] + source_bits)
        base = dict(locus=locus if isinstance(locus, str) else None, contig=strip_chr(record["chrom"]), start=record["pos"],
                    end=int(record["info"]["END"]) if str(record["info"].get("END", "")).isdigit() else None,
                    measure="REPCN", locus_coverage=coverage, filters=filters,
                    gene_id=f"HGNC:{int(hgnc)}" if isinstance(hgnc, str) and hgnc.isdigit() and int(hgnc) > 0 else None,
                    catalogue_normal_max=_float(info.get("STR_NORMAL_MAX")), catalogue_pathologic_min=_float(info.get("STR_PATHOLOGIC_MIN")),
                    reference_source=reference, inheritance_mode=info.get("InheritanceMode") if isinstance(info.get("InheritanceMode"), str) else None,
                    disease_label=info.get("Disease") if isinstance(info.get("Disease"), str) else None, source_file=path.name)
        if values is None:
            rows.append(_row(case_id, sample, role, "repeat_expansion", "not_assessed", "ExpansionHunter", eh_version,
                             **base, detail="ExpansionHunter wrote no repeat count for this locus (REPCN missing)"))
            continue
        base.update(values=values, value_intervals=intervals if intervals and len(intervals) == len(values) else [])
        if any(f != "PASS" for f in filters) or not filters:
            rows.append(_row(case_id, sample, role, "repeat_expansion", "not_assessed", "ExpansionHunter", eh_version,
                             **base, detail=f"the locus failed the caller's filter ({';'.join(filters) or 'no FILTER'}); the values are what ExpansionHunter wrote and are not a call"))
            continue
        tool = "ExpansionHunter" + (" + Stranger" if annotated else "")
        version = eh_version + (f" + {versions.get('stranger', 'unknown')}" if annotated else "") if eh_version else None
        rows.append(_row(case_id, sample, role, "repeat_expansion", "call", tool, version, **base, tool_calls=tool_calls,
                         detail=None if annotated else f"no Stranger annotation for this locus in {stranger_file or 'the Stranger VCF'}"))
    return rows


def _skipped(params: dict, tool: str) -> bool:
    return tool in str(params.get("skip_tools") or "").split(",")


def _smn_rows(case_id, sample, role, params, versions) -> list[dict]:
    if _skipped(params, "smncopynumbercaller"):
        detail = "SMN copy-number caller not run: smncopynumbercaller is in the pipeline's skip_tools"
    else:
        detail = ("no SMN copy-number output read: no real smncopynumbercaller output has been seen to define its columns "
                  "(must-review/0.9 lists it as unseen), so this skill has no reader for it")
    return [_row(case_id, sample, role, "smn1_copy_number", "not_assessed", "SMNCopyNumberCaller", versions.get("smncopynumbercaller"), detail=detail)]


def _mt_rows(path, case_id, sample, role, versions, sv_records, sv_file, sv_samples, params) -> list[dict]:
    rows = []
    if path is None:
        # contig MT keeps this row apart from MitoSAlt's row (must-review/0.9 x-unique key).
        rows.append(_row(case_id, sample, role, "mitochondrial_deletion", "not_assessed", "mt_deletion_script", versions.get("mitodel"),
                         contig="MT", detail="no mitochondrial deletion screen given for this sample (<sample>_mitochondria_deletions.txt)"))
    else:
        try:
            numbers = parse_mt_deletions(path.read_text(encoding="utf-8").splitlines()[0] if path.read_text(encoding="utf-8") else "")
        except ValueError as error:
            rows.append(_row(case_id, sample, role, "mitochondrial_deletion", "not_assessed", "mt_deletion_script", versions.get("mitodel"),
                             contig="MT", source_file=path.name, detail=f"unreadable screen line: {error}"))
        else:
            for label, value in numbers.items():
                rows.append(_row(case_id, sample, role, "mitochondrial_deletion", "measurement", "mt_deletion_script", versions.get("mitodel"),
                                 contig="MT", measure=label, values=[value], source_file=path.name))
    if _skipped(params, "mitosalt"):
        rows.append(_row(case_id, sample, role, "mitochondrial_deletion", "not_assessed", "MitoSAlt", versions.get("mitosalt"),
                         detail="MitoSAlt not run: mitosalt is in skip_tools"))
    elif sv_file is None or "mitosalt" not in versions:
        rows.append(_row(case_id, sample, role, "mitochondrial_deletion", "not_assessed", "MitoSAlt", versions.get("mitosalt"),
                         detail="no MitoSAlt run recorded (no SV research VCF, or MitoSAlt absent from the software versions)"))
    else:
        events = [r for r in sv_records if strip_chr(r["chrom"]) == "MT" and "HF" in r["info"]
                  and "1" in r["samples"].get(sample, {}).get("GT", "./.").replace("|", "/").split("/")]
        if not events:
            rows.append(_row(case_id, sample, role, "mitochondrial_deletion", "nothing_reported", "MitoSAlt", versions.get("mitosalt"),
                             reference_source=f"MitoSAlt {versions.get('mitosalt', '')}: the whole mitochondrial genome".replace("  ", " "),
                             source_file=sv_file))
        else:
            # No MitoSAlt event has been seen in real output (must-review/0.9, unseen): each is
            # handed on for review as not_assessed rather than read as a call of a known layout.
            for r in events:
                rows.append(_row(case_id, sample, role, "mitochondrial_deletion", "not_assessed", "MitoSAlt", versions.get("mitosalt"),
                                 contig="MT", start=r["pos"], end=int(r["info"]["END"]) if str(r["info"].get("END", "")).isdigit() else None,
                                 measure="HF", values=[v for v in [_float(r["info"]["HF"])] if v is not None], source_file=sv_file,
                                 detail="MitoSAlt event (record with HF); no real MitoSAlt event has been read, so the layout is unconfirmed: review the record"))
    return rows


def must_review_rows(tools: dict, *, case_id: str, pedigree: list[dict], proband: str, defaults: dict, versions: dict, params: dict,
                     sv_vcf: Path | None, stranger_vcf: Path | None) -> list[dict]:
    """Rows for every individual of the pedigree. ``tools`` is the inventory's tool_outputs
    (expansionhunter_vcf and mt_deletions entries, by sample); ``sv_vcf`` is the structural VCF
    that would carry MitoSAlt's events (records with HF)."""
    roles = _roles(pedigree, proband)
    stranger, stranger_file = _stranger(stranger_vcf)
    catalogue = Path(str(params.get("variant_catalog"))).name if params.get("variant_catalog") else None
    sv_records, sv_samples, sv_file = [], [], None
    if sv_vcf is not None and Path(sv_vcf).is_file():
        _, sv_samples, sv_records = read_vcf(sv_vcf)
        sv_file = Path(sv_vcf).name
    eh = {e.get("sample"): e["path"] for e in tools.get("expansionhunter_vcf", [])}
    screens = {e.get("sample"): e["path"] for e in tools.get("mt_deletions", [])}
    rows: list[dict] = []
    for sample in sorted(roles):
        role = roles[sample]
        rows += _repeat_rows(eh.get(sample), case_id, sample, role, versions, catalogue, stranger, stranger_file)
        rows += _smn_rows(case_id, sample, role, params, versions)
        rows += _mt_rows(screens.get(sample), case_id, sample, role, versions, sv_records, sv_file, sv_samples, params)
    return rows
