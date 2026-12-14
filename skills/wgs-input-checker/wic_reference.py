"""The reference FASTA a case names, and whether the stated sequences agree.

variant-calls/0.9 asks for reference.name, 'File name of the reference FASTA the calls were made
on', and an optional sha256. The statements, in the order they are trusted:

  --reference-fasta   the file itself: its name, and its sha256 computed here
  --reference-name    a file name the user states
  pipeline params     'fasta' of nf-core/raredisease's params_<date>.json
  VCF ##reference     the small-variant VCF's header line (VCF 4.3 example:
                      ##reference=file:///seq/references/1000GenomesPilot-NCBI36.fasta)
  BAM/CRAM @SQ UR     the alignment headers' URI of each sequence (SAM spec, @SQ UR). This is the
                      reference the reads were aligned to; the calls are usually made on it, but
                      the inputs do not say so, and the input check says which source was used.

Sequences are compared by MD5 (SAM spec, 'Reference MD5 calculation'): the @SQ M5 of each
BAM/CRAM, the md5 of the small-variant VCF's ##contig lines (VCF 4.3, reserved attribute), and the
@SQ M5 of a Picard .dict next to --reference-fasta. A contig with two different MD5s fails.
"""

from __future__ import annotations

import hashlib
import re
from pathlib import Path

NOT_STATED = "not stated in the inputs"
SOURCES = ("--reference-fasta", "--reference-name", "pipeline params (fasta)", "VCF ##reference", "BAM/CRAM @SQ UR")
_PROTOCOL = re.compile(r"^[A-Za-z][A-Za-z0-9+.-]*://")


def basename_of_uri(value: str | None) -> str | None:
    """The last path component of a URI or file-system path; None when there is none."""
    if not value:
        return None
    text = _PROTOCOL.sub("", str(value).strip())
    text = text.split("?", 1)[0].split("#", 1)[0]
    name = text.rstrip("/").rsplit("/", 1)[-1].strip()
    return name or None


def sha256_of(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 22), b""):
            digest.update(block)
    return digest.hexdigest()


def dict_for(fasta: Path) -> Path | None:
    """The Picard sequence dictionary next to a FASTA: <stem>.dict or <name>.dict."""
    fasta = Path(fasta)
    candidates = [fasta.with_suffix(".dict"), Path(str(fasta) + ".dict")]
    if fasta.suffix == ".gz":
        candidates.insert(0, Path(fasta.with_suffix("")).with_suffix(".dict"))
    return next((c for c in candidates if c.is_file()), None)


def read_dict(path: Path) -> dict[str, dict[str, str]]:
    """{contig: {LN, M5, UR}} from the @SQ lines of a .dict (SAM header text)."""
    out: dict[str, dict[str, str]] = {}
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if not line.startswith("@SQ"):
            continue
        fields = dict(f.split(":", 1) for f in line.split("\t")[1:] if ":" in f)
        if fields.get("SN"):
            out[fields["SN"]] = {k: fields[k] for k in ("LN", "M5", "UR") if fields.get(k)}
    return out


def _item(check: str, status: str, detail: str, subject: str = "case") -> dict:
    return {"check": check, "subject": subject, "status": status, "detail": detail}


def _m5_sources(alignment_sq: dict, vcf_md5: dict, vcf_name: str | None, dict_sq: dict | None, dict_name: str | None) -> dict:
    """{source name: {contig: md5}} for every source that gives at least one MD5."""
    sources: dict[str, dict[str, str]] = {}
    for name in sorted(alignment_sq):
        m5 = {c: tags["M5"].lower() for c, tags in alignment_sq[name].items() if tags.get("M5")}
        if m5:
            sources[name] = m5
    if vcf_md5:
        sources[f"{vcf_name or 'small-variant VCF'} ##contig md5"] = {c: v.lower() for c, v in vcf_md5.items()}
    if dict_sq:
        m5 = {c: tags["M5"].lower() for c, tags in dict_sq.items() if tags.get("M5")}
        if m5:
            sources[dict_name or "reference .dict"] = m5
    return sources


def _compare_m5(sources: dict) -> dict | None:
    if len(sources) < 2:
        return None
    by_contig: dict[str, dict[str, str]] = {}
    for source, m5 in sources.items():
        for contig, value in m5.items():
            by_contig.setdefault(contig, {})[source] = value
    shared = {c: v for c, v in by_contig.items() if len(v) > 1}
    differ = sorted(c for c, v in shared.items() if len(set(v.values())) > 1)
    if differ:
        shown = "; ".join(f"{c}: " + ", ".join(f"{s} {m}" for s, m in sorted(shared[c].items())) for c in differ[:3])
        return _item("reference sequences", "fail", f"{len(differ)} contigs have different MD5s in different files, so the files were not made "
                     f"on one reference: {shown}")
    if not shared:
        return None
    return _item("reference sequences", "pass", f"{len(shared)} contigs have the same MD5 in every file that states one "
                 f"({', '.join(sorted(sources))})")


def resolve(*, fasta: Path | None, name: str | None, params_fasta: str | None, vcf_reference: str | None, alignment_sq: dict,
            vcf_md5: dict, vcf_name: str | None) -> dict:
    """{reference {name, sha256}, source, statements [{source, name}], items [input checks]}.
    ``alignment_sq`` maps an alignment file name to its {contig: {M5, UR}}."""
    statements: list[dict] = []
    items: list[dict] = []
    sha = None
    if fasta is not None:
        statements.append({"source": "--reference-fasta", "name": Path(fasta).name})
        sha = sha256_of(fasta)
    if name:
        statements.append({"source": "--reference-name", "name": name})
    if params_fasta and basename_of_uri(params_fasta):
        statements.append({"source": "pipeline params (fasta)", "name": basename_of_uri(params_fasta)})
    if basename_of_uri(vcf_reference):
        statements.append({"source": "VCF ##reference", "name": basename_of_uri(vcf_reference)})
    urs = sorted({b for sq in alignment_sq.values() for tags in sq.values() if (b := basename_of_uri(tags.get("UR")))})
    if len(urs) == 1:
        statements.append({"source": "BAM/CRAM @SQ UR", "name": urs[0]})
    elif len(urs) > 1:
        items.append(_item("reference", "warn", f"the BAM/CRAM @SQ UR fields name several references ({', '.join(urs)}); none is taken from them"))

    if statements:
        chosen = statements[0]
        if chosen["source"] == "BAM/CRAM @SQ UR":
            items.insert(0, _item("reference", "warn", f"{chosen['name']}, taken from the @SQ UR of the BAM/CRAM headers: the reference the reads "
                                  "were aligned to. The inputs do not state the reference of the calls; give --reference-name or "
                                  "--reference-fasta to state it"))
        else:
            items.insert(0, _item("reference", "pass", f"{chosen['name']}, from {chosen['source']}"
                                  + ("; sha256 computed from the file" if sha else "")))
        others = [s for s in statements[1:] if s["name"] != chosen["name"]]
        if others:
            items.append(_item("reference", "warn", f"other inputs name another file: " + "; ".join(f"{s['source']} {s['name']}" for s in others)
                               + ". A file name does not identify a sequence: the MD5 comparison below does, where the files state one"))
        reference = {"name": chosen["name"], "sha256": sha}
        source = chosen["source"]
    else:
        items.insert(0, _item("reference", "warn", "no input names the reference FASTA (no --reference-fasta or --reference-name, "
                              "no pipeline params, no VCF ##reference, no BAM/CRAM @SQ UR); variant_calls.json says 'not stated in the inputs'"))
        reference = {"name": NOT_STATED, "sha256": None}
        source = None

    dict_sq, dict_name = None, None
    if fasta is not None:
        found = dict_for(fasta)
        if found is None:
            items.append(_item("reference sequences", "not_assessed", f"no .dict next to {Path(fasta).name}: its sequences were not compared by MD5 "
                               "with the other files"))
        else:
            dict_sq, dict_name = read_dict(found), found.name
    compared = _compare_m5(_m5_sources(alignment_sq, vcf_md5, vcf_name, dict_sq, dict_name))
    if compared:
        items.append(compared)
    return {"reference": reference, "source": source, "statements": statements, "items": items}
