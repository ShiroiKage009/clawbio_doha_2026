"""Input checks: build and contig names, samples against the pedigree, read groups, annotation
fields. Each check is {check, subject, status, detail}, status pass, warn, fail or not_assessed.
A 'fail' blocks the contract files; a 'warn' is reported and does not.
"""

from __future__ import annotations


def _item(check: str, subject: str, status: str, detail: str) -> dict:
    return {"check": check, "subject": subject, "status": status, "detail": detail}


def contig_checks(headers: dict, defaults: dict, *, cut_reference: bool) -> list[dict]:
    """``headers`` maps a file name to its [(contig, length)] from ##contig lines or @SQ lines."""
    found: list[dict] = []
    grch38 = defaults["grch38_primary_contig_lengths"]
    plain = set(defaults["primary_contigs_without_prefix"])
    lengths: dict[str, dict[str, int | None]] = {}
    for name in sorted(headers):
        contigs = headers[name]
        if not contigs:
            found.append(_item("contig names", name, "fail", "no ##contig lines (VCF) or @SQ lines (BAM/CRAM): the contigs cannot be checked"))
            continue
        bare = sorted({c for c, _ in contigs if c in plain})
        if bare:
            found.append(_item("contig names", name, "fail", f"primary contigs named without the chr prefix ({', '.join(bare[:5])}); "
                               "the contracts need chr1 to chr22, chrX, chrY, chrM (variant-calls/0.9 contig_style 'chr')"))
            continue
        found.append(_item("contig names", name, "pass", f"{len(contigs)} contigs, primary ones in chr style"))
        for contig, length in contigs:
            lengths.setdefault(contig, {})[name] = length
    disagree = []
    for contig in sorted(lengths):
        values = {v for v in lengths[contig].values() if v is not None}
        if len(values) > 1:
            disagree.append(f"{contig}: " + ", ".join(f"{f} {v}" for f, v in sorted(lengths[contig].items())))
    if disagree:
        found.append(_item("contig consistency", "all files", "fail", "the same contig has different lengths: " + "; ".join(disagree[:5])))
    elif lengths:
        found.append(_item("contig consistency", "all files", "pass", f"{len(lengths)} contig names agree on their lengths across {len(headers)} files"))
    primary = {c: next((v for v in lengths[c].values() if v is not None), None) for c in lengths if c in grch38}
    if not primary:
        found.append(_item("genome build", "all files", "fail" if lengths else "not_assessed", "no primary GRCh38 contig name in any header"))
        return found
    differ = sorted(c for c, v in primary.items() if v != grch38[c])
    if not differ:
        found.append(_item("genome build", "all files", "pass", f"the {len(primary)} primary contigs present have the GRCh38 lengths"))
    elif cut_reference:
        found.append(_item("genome build", "all files", "warn", f"{len(differ)} of {len(primary)} primary contigs differ from GRCh38 in length "
                           f"({', '.join(differ[:4])}); accepted as a reference cut from GRCh38 because --cut-reference was given"))
    else:
        found.append(_item("genome build", "all files", "fail", f"{len(differ)} of {len(primary)} primary contigs differ from the GRCh38 lengths "
                           f"({', '.join(f'{c} {primary[c]} vs {grch38[c]}' for c in differ[:3])}): another build, or a cut test reference "
                           "(then give --cut-reference)"))
    return found


def sample_checks(vcf_infos: list[dict], pedigree: list[dict]) -> list[dict]:
    """The small-variant VCF must hold exactly the pedigree's individuals; every other VCF only
    individuals of the pedigree."""
    found = []
    individuals = {p["individual_id"] for p in pedigree}
    for info in sorted(vcf_infos, key=lambda i: i["name"]):
        samples = set(info["samples"])
        extra = sorted(samples - individuals)
        missing = sorted(individuals - samples)
        if extra:
            found.append(_item("samples", info["name"], "fail", f"samples not in the pedigree: {extra}"))
        elif info["variant_class"] == "snv_indel" and missing:
            found.append(_item("samples", info["name"], "fail", f"individuals of the pedigree without a column in the small-variant VCF: {missing}"))
        elif missing and info["variant_class"] == "expansionhunter_vcf":
            found.append(_item("samples", info["name"], "pass", f"one file per sample: {sorted(samples)}"))
        elif missing:
            found.append(_item("samples", info["name"], "warn", f"no column for {missing}"))
        else:
            found.append(_item("samples", info["name"], "pass", f"columns equal the pedigree's {len(individuals)} individuals"))
    return found


def alignment_checks(alignment_infos: dict, pedigree: list[dict]) -> list[dict]:
    """``alignment_infos`` maps a file name to {read_group_samples, index (bool)}. Each file must
    name exactly one sample of the pedigree in its @RG SM tags, and no two files the same one."""
    found = []
    individuals = sorted(p["individual_id"] for p in pedigree)
    owner: dict[str, list[str]] = {}
    for name in sorted(alignment_infos):
        info = alignment_infos[name]
        sms = info["read_group_samples"]
        if len(sms) != 1:
            found.append(_item("read groups", name, "fail", f"the @RG SM tags name {sms or 'no sample'}; a file holds one sample"))
            continue
        if sms[0] not in individuals:
            found.append(_item("read groups", name, "fail", f"@RG SM {sms[0]} is not an individual of the pedigree"))
            continue
        owner.setdefault(sms[0], []).append(name)
        found.append(_item("read groups", name, "pass", f"@RG SM {sms[0]}"))
        if not info.get("index"):
            found.append(_item("alignment index", name, "warn", "no .bai, .csi or .crai next to the file; tools that read regions will need one"))
    for sample, names in sorted(owner.items()):
        if len(names) > 1:
            found.append(_item("read groups", sample, "fail", f"{len(names)} files name {sample}: {names}"))
    if alignment_infos:
        for sample in individuals:
            if sample not in owner:
                found.append(_item("alignment present", sample, "not_assessed", f"no BAM/CRAM names {sample} in its read groups"))
    else:
        found.append(_item("alignment present", "all samples", "not_assessed", "no BAM or CRAM given: read groups and their contigs were not checked"))
    return found


def field_checks(vcf_infos: list[dict], defaults: dict) -> list[dict]:
    """Fields a consumer contract needs are a fail when absent; the other fields the real
    nf-core/raredisease files declare are a warning when absent."""
    found = []
    for info in sorted(vcf_infos, key=lambda i: i["name"]):
        cls = info["variant_class"]
        need_info = defaults["consumer_required_info_fields"].get(cls, [])
        need_format = defaults["consumer_required_format_fields"].get(cls, [])
        lacking = [f"INFO {f}" for f in need_info if f not in info["info_ids"]] + [f"FORMAT {f}" for f in need_format if f not in info["format_ids"]]
        if lacking:
            found.append(_item("required fields", info["name"], "fail", f"not declared in the header: {', '.join(lacking)} (needed by the contracts)"))
        else:
            found.append(_item("required fields", info["name"], "pass", "declared: " + ", ".join([f"INFO {f}" for f in need_info] + [f"FORMAT {f}" for f in need_format])))
        expected = [f"INFO {f}" for f in defaults["expected_info_fields"].get(cls, []) if f not in info["info_ids"]]
        expected += [f"FORMAT {f}" for f in defaults["expected_format_fields"].get(cls, []) if f not in info["format_ids"]]
        if expected:
            found.append(_item("annotation fields", info["name"], "warn", f"fields the nf-core/raredisease 4.0.0 files declare but this one does not: {', '.join(expected)}"))
        else:
            found.append(_item("annotation fields", info["name"], "pass", "every field the nf-core/raredisease 4.0.0 files of this class declare"))
    return found
