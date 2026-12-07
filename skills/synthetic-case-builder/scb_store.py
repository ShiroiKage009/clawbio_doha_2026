"""Real published variants for synthetic-case-builder, from GA4GH phenopacket-store.

``read_record`` reads one phenopacket-store record: its gene (HGNC id and symbol), its
causal variants as GRCh38 VCF records with their allelic state, the subject's sex, the
disease, the PubMed identifier and the HPO terms. A record the builder cannot use raises
``Ineligible`` with a reason code.

``patterns_for`` says which of the builder's patterns a record fits, from its allelic
states and the inheritance modes the HPO annotations (phenotype.hpoa, aspect I) give its
disease:

| Disease mode | Variants and states | Patterns |
|---|---|---|
| AD | one, heterozygous, autosome | ad, de_novo |
| AR | one, homozygous, autosome | ar_hom |
| AR | two in one gene on one contig, both heterozygous | ar_comp_het |
| XR | one, hemizygous, non-PAR chrX, male | xr |
| XD | one on non-PAR chrX: hemizygous in a male or heterozygous in a female | xd |

``select`` ranks the usable records by sha256(seed|path) and fills each pattern's quota,
one gene per case, in the order the quotas are listed; ``write_selection`` writes the plan,
a phenopacket per case with the terms and sex only, and a table of every record with the
reason it was taken or left. Whether the published variant was de novo or inherited, and
the parents' genotypes, are chosen by the builder, not read from the paper.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import re
import sys
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
_SEQ = re.compile(r"^[ACGTN]+$")
_SAFE_ID = re.compile(r"[^A-Za-z0-9_.-]+")
STATES = {"GENO:0000135": "heterozygous", "GENO:0000136": "homozygous", "GENO:0000134": "hemizygous"}
MONTHS = {m: i for i, m in enumerate(["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"], 1)}


def _sibling(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


class Ineligible(ValueError):
    """A record the builder cannot use; ``reason`` is a short code."""

    def __init__(self, reason: str, detail: str = ""):
        super().__init__(f"{reason}: {detail}" if detail else reason)
        self.reason = reason


class SelectionError(ValueError):
    """The selection cannot be made; the message says why."""


# ------------------------------------------------------------------ records


def variant_key(vcf_record: dict) -> str:
    """CONTIG-POS-REF-ALT of a phenopacket vcfRecord, contig without chr."""
    chrom = str(vcf_record["chrom"])
    chrom = chrom[3:] if chrom.startswith("chr") else chrom
    return f"{'MT' if chrom == 'M' else chrom}-{int(vcf_record['pos'])}-{vcf_record['ref']}-{vcf_record['alt']}"


def safe_id(text: str) -> str:
    """An identifier in the contracts' sample_id alphabet."""
    cleaned = _SAFE_ID.sub("_", text).strip("_.-")
    return cleaned or "record"


def read_record(path: Path, store_root: Path) -> dict:
    cio = _sibling("scb_contract_io")
    path, store_root = Path(path), Path(store_root)
    doc = json.loads(path.read_text(encoding="utf-8"))
    interpretations = doc.get("interpretations") or []
    if len(interpretations) != 1:
        raise Ineligible("not_one_interpretation", f"{len(interpretations)} interpretations")
    diagnosis = interpretations[0].get("diagnosis") or {}
    genomic = diagnosis.get("genomicInterpretations") or []
    variants, genes = [], set()
    for gi in genomic:
        vd = (gi.get("variantInterpretation") or {}).get("variationDescriptor")
        if not vd or "vcfRecord" not in vd:
            raise Ineligible("no_vcf_record", "a causal variant has no VCF record")
        record = vd["vcfRecord"]
        if record.get("genomeAssembly") not in ("hg38", "GRCh38"):
            raise Ineligible("not_grch38", f"genome assembly {record.get('genomeAssembly')}")
        gene = vd.get("geneContext") or {}
        genes.add((gene.get("valueId"), gene.get("symbol")))
        if not _SEQ.match(str(record.get("ref", ""))) or not _SEQ.match(str(record.get("alt", ""))):
            raise Ineligible("not_sequence_allele", f"{record.get('ref')}>{record.get('alt')}")
        key = variant_key(record)
        if cio.parse_variant_key(key) is None or cio.variant_key_problems(key):
            raise Ineligible("bad_variant_key", "; ".join(cio.variant_key_problems(key)) or key)
        state = STATES.get((vd.get("allelicState") or {}).get("id"))
        if state is None:
            raise Ineligible("allelic_state", str(vd.get("allelicState")))
        parts = cio.parse_variant_key(key)
        variants.append({"variant_key": key, "contig": parts["contig"], "pos": parts["pos"], "allelic_state": state})
    if not variants:
        raise Ineligible("no_vcf_record", "no causal variant")
    if len(genes) != 1:
        raise Ineligible("not_one_gene", f"{len(genes)} genes")
    (gene_id, gene_symbol), = genes
    if not isinstance(gene_id, str) or not re.match(r"^HGNC:[1-9][0-9]*$", gene_id) or not gene_symbol or not re.match(r"^\S+$", gene_symbol):
        raise Ineligible("no_hgnc_id", f"gene {gene_id} {gene_symbol}")
    if len(variants) > 2:
        raise Ineligible("too_many_variants", f"{len(variants)} variants")
    if len({v["variant_key"] for v in variants}) != len(variants):
        raise Ineligible("bad_variant_key", "the same variant twice")
    features = []
    for f in doc.get("phenotypicFeatures") or []:
        features.append((f["type"]["id"], f["type"]["label"], bool(f.get("excluded", False))))
    ids = [f[0] for f in features]
    if len(set(ids)) != len(ids):
        raise Ineligible("duplicate_term", "an HPO term is listed twice")
    pmids = [r["id"].split(":", 1)[1] for r in (doc.get("metaData") or {}).get("externalReferences") or [] if str(r.get("id", "")).startswith("PMID:")]
    if not pmids or not re.match(r"^[1-9][0-9]*$", pmids[0]):
        raise Ineligible("no_pmid", "no PubMed reference")
    hp = [r for r in doc["metaData"].get("resources", []) if r.get("namespacePrefix") == "HP"]
    if not hp:
        raise Ineligible("no_hpo_release", "no HP resource in metaData")
    return {
        "rel_path": path.relative_to(store_root).as_posix(),
        "record_id": safe_id(str(doc.get("id", path.stem))),
        "subject_id": str((doc.get("subject") or {}).get("id", "")),
        "sex": (doc.get("subject") or {}).get("sex"),
        "disease_id": (diagnosis.get("disease") or {}).get("id"),
        "pmid": pmids[0],
        "hpo_release": hp[0].get("version"),
        "hpo_resource": hp[0],
        "created": doc["metaData"].get("created"),
        "features": features,
        "gene_id": gene_id,
        "gene_symbol": gene_symbol,
        "variants": sorted(variants, key=lambda v: (v["pos"], v["variant_key"])) if len(variants) == 2 else variants,
    }


def patterns_for(record: dict, mois: set[str], par: list) -> list[str]:
    """The builder patterns ``record`` fits, given its disease's inheritance modes."""
    if not mois:
        raise Ineligible("disease_moi_unknown", f"HPO annotations give no inheritance mode for {record['disease_id']}")
    if len(mois) > 1:
        raise Ineligible("disease_moi_ambiguous", f"{record['disease_id']} has modes {sorted(mois)}")
    (moi,) = mois
    variants = record["variants"]
    states = [v["allelic_state"] for v in variants]
    contigs = {v["contig"] for v in variants}
    on_x = contigs == {"X"}
    if on_x and any(any(start < v["pos"] <= end for start, end in par) for v in variants):
        raise Ineligible("par", "the variant lies in a pseudoautosomal interval of chrX")
    if on_x and moi in ("XR", "XD") and record["sex"] not in ("MALE", "FEMALE"):
        raise Ineligible("sex_unknown_x", "an X-linked case needs the proband's sex")
    autosome = contigs <= {str(i) for i in range(1, 23)} and len(contigs) == 1
    found: list[str] = []
    if moi == "AD" and autosome and states == ["heterozygous"]:
        found = ["ad", "de_novo"]
    elif moi == "AR" and autosome and states == ["homozygous"]:
        found = ["ar_hom"]
    elif moi == "AR" and autosome and states == ["heterozygous", "heterozygous"]:
        found = ["ar_comp_het"]
    elif moi == "XR" and on_x and states == ["hemizygous"] and record["sex"] == "MALE":
        found = ["xr"]
    elif moi == "XD" and on_x and len(states) == 1 and ((record["sex"] == "MALE" and states == ["hemizygous"]) or (record["sex"] == "FEMALE" and states == ["heterozygous"])):
        found = ["xd"]
    if not found:
        raise Ineligible("pattern", f"mode {moi} with {', '.join(states)} on {sorted(contigs)} ({record['sex']}) fits no pattern")
    return found


def case_phenopacket(record: dict, *, producer: str) -> dict:
    """A phenopacket/1.0 document with the record's terms and sex only: no disease, no variant."""
    subject = {"id": safe_id(record["subject_id"]) if record["subject_id"] else "proband"}
    if record["sex"] in ("MALE", "FEMALE"):
        subject["sex"] = record["sex"]
    return {
        "id": record["record_id"],
        "subject": subject,
        "phenotypicFeatures": [{"type": {"id": i, "label": label}, **({"excluded": True} if ex else {})} for i, label, ex in record["features"]],
        "metaData": {
            "created": record["created"],
            "createdBy": f"{producer}, from phenopacket-store record {record['record_id']}",
            "resources": [record["hpo_resource"]],
            "phenopacketSchemaVersion": "2.0",
        },
    }


# --------------------------------------------------------- other sources


def read_hpoa_moi(path: Path, moi_terms: dict[str, str]) -> tuple[str | None, dict[str, set[str]]]:
    """The release version of phenotype.hpoa and, per disease, the modes of ``moi_terms``
    its aspect-I rows name."""
    version, moi = None, {}
    header = None
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith("#version:"):
                version = line.split(":", 1)[1].strip()
                continue
            if line.startswith("#") or not line:
                continue
            cells = line.split("\t")
            if header is None:
                header = cells
                continue
            row = dict(zip(header, cells))
            if row.get("aspect") == "I" and row.get("hpo_id") in moi_terms:
                moi.setdefault(row["database_id"], set()).add(moi_terms[row["hpo_id"]])
    if header is None or "database_id" not in header:
        raise SelectionError(f"{Path(path).name} is not a phenotype.hpoa file (no database_id header)")
    return version, moi


def _one_date(text: str) -> tuple[str, tuple[int, int, int]] | None:
    tokens = (text or "").split()
    if not tokens or not re.match(r"^[0-9]{4}$", tokens[0]):
        return None
    year = tokens[0]
    # "Jan-Feb" or a season names no one month: the year alone is known
    month = MONTHS.get(tokens[1]) if len(tokens) > 1 else None
    day = int(tokens[2]) if month and len(tokens) > 2 and tokens[2].isdigit() and 1 <= int(tokens[2]) <= 31 else None
    if month and day:
        return f"{year}-{month:02d}-{day:02d}", (int(year), month, day)
    if month:
        return f"{year}-{month:02d}", (int(year), month, 1)
    return year, (int(year), 1, 1)


def paper_date(entry: dict) -> str | None:
    """The earlier of an esummary entry's pubdate and epubdate, at the precision it gives."""
    dates = [d for d in (_one_date(entry.get("pubdate", "")), _one_date(entry.get("epubdate", ""))) if d]
    if not dates:
        return None
    return min(dates, key=lambda d: d[1])[0]


def read_esummary(path: Path) -> dict[str, str]:
    """PMID to publication date from an E-utilities esummary JSON response."""
    doc = json.loads(Path(path).read_text(encoding="utf-8"))
    result = doc.get("result") or {}
    out = {}
    for uid in result.get("uids", []):
        date = paper_date(result.get(uid) or {})
        if date:
            out[str(uid)] = date
    return out


# --------------------------------------------------------------- selection


def _rank(seed: int, rel_path: str) -> str:
    return hashlib.sha256(f"{seed}|{rel_path}".encode("utf-8")).hexdigest()


def select(store_root: Path, *, hpoa: Path, moi_terms: dict[str, str], quotas: list, seed: int, min_observed: int, pin: dict, par: list, fasta=None, pubmed: Path | None = None, files: list[Path] | None = None) -> tuple[list[dict], list[dict]]:
    """Choose cases; returns (picked, one row per record)."""
    store_root = Path(store_root)
    if store_root.name != pin["release"]:
        raise SelectionError(f"the store folder is {store_root.name!r}; the pinned phenopacket-store release is {pin['release']} (the release zip unpacks into a folder of that name)")
    reference = _sibling("scb_reference")
    hpoa_version, moi = read_hpoa_moi(hpoa, moi_terms)
    dates = read_esummary(pubmed) if pubmed else {}
    paths = sorted(Path(p) for p in (files if files is not None else store_root.rglob("*.json")))
    rows, usable = {}, []
    for path in paths:
        rel = path.relative_to(store_root).as_posix()
        try:
            record = read_record(path, store_root)
            if sum(1 for f in record["features"] if not f[2]) < min_observed:
                raise Ineligible("few_terms", f"fewer than {min_observed} observed terms")
            patterns = patterns_for(record, moi.get(record["disease_id"], set()), par)
        except Ineligible as why:
            rows[rel] = {"rel_path": rel, "record_id": "", "gene_symbol": "", "patterns": "", "status": f"ineligible:{why.reason}"}
            continue
        except (json.JSONDecodeError, KeyError, TypeError):
            rows[rel] = {"rel_path": rel, "record_id": "", "gene_symbol": "", "patterns": "", "status": "ineligible:unreadable"}
            continue
        record["moi"] = next(iter(moi[record["disease_id"]]))
        record["hpoa_version"] = hpoa_version
        rows[rel] = {"rel_path": rel, "record_id": record["record_id"], "gene_symbol": record["gene_symbol"], "patterns": ",".join(patterns), "status": "eligible:not_needed"}
        usable.append((_rank(seed, rel), record, patterns))
    usable.sort(key=lambda item: item[0])
    picked, genes = [], set()
    for pattern, count in quotas:
        taken = 0
        for rank, record, patterns in usable:
            if taken == count:
                break
            if pattern not in patterns or record["gene_id"] in genes or rows[record["rel_path"]]["status"].startswith(("selected:", "ineligible:")):
                continue
            if fasta is not None:
                problems = [p for v in record["variants"] for p in reference.key_problems(v["variant_key"], fasta)]
                if problems:
                    rows[record["rel_path"]]["status"] = "ineligible:reference"
                    continue
            case_id = f"REAL-{rank[:8]}"
            picked.append({"case_id": case_id, "pattern": pattern, "record": record, "published": dates.get(record["pmid"])})
            genes.add(record["gene_id"])
            rows[record["rel_path"]]["status"] = f"selected:{case_id}"
            taken += 1
        if taken < count:
            raise SelectionError(f"only {taken} usable records with distinct genes for pattern {pattern}; the quota is {count}")
    return picked, [rows[k] for k in sorted(rows)]


def write_selection(out_dir: Path, picked: list[dict], rows: list[dict], *, template_vcf: Path, template_ped: Path, reference: Path | None, seed: int, about: dict, producer: str, pin: dict) -> dict:
    """Write ``real_plan.json``, ``phenopackets/`` and ``selection.tsv`` under ``out_dir``."""
    out_dir = Path(out_dir)
    if (out_dir / "real_plan.json").exists():
        raise SelectionError(f"{out_dir.name}/real_plan.json exists already; choose an empty output folder")
    (out_dir / "phenopackets").mkdir(parents=True, exist_ok=True)
    cases = []
    for item in picked:
        record = item["record"]
        packet_name = f"phenopackets/{record['record_id']}.json"
        (out_dir / packet_name).write_bytes((json.dumps(case_phenopacket(record, producer=producer), indent=2, ensure_ascii=False) + "\n").encode("utf-8"))
        paper = {"type": "pmid", "id": record["pmid"], "published": item["published"]} if item["published"] else None
        dated = "" if paper else f" The source paper is PMID {record['pmid']}; its date was not looked up, so source_paper is empty."
        cases.append({
            "case_id": item["case_id"],
            "phenopacket": packet_name,
            "pattern": item["pattern"],
            "gene_id": record["gene_id"],
            "gene_symbol": record["gene_symbol"],
            "variants": [{"variant_key": v["variant_key"]} for v in record["variants"]],
            "source_paper": paper,
            "gene_first_disease_report": None,
            "note": (
                f"Real published variant from phenopacket-store {pin['release']} (commit {pin['commit'][:12]}, {pin['licence']}): "
                f"record {record['rel_path']}, disease {record['disease_id']}, mode {record['moi']} from HPO annotations "
                f"{record['hpoa_version']}, allelic state {' and '.join(v['allelic_state'] for v in record['variants'])}. "
                f"The family genotypes are the builder's, for pattern {item['pattern']}: whether the variant was de novo or "
                f"inherited in the published family was not taken from the paper. The published patient is not a patient of this project."
                + dated
            ),
        })
    plan = {
        "plan_version": "1",
        "seed": seed,
        "template_vcf": str(template_vcf),
        "template_ped": str(template_ped),
        **({"reference_fasta": str(reference)} if reference else {}),
        "note": (
            f"Real-variant plan written by {producer} from phenopacket-store {pin['release']} ({pin['url']}); "
            f"{len(cases)} cases, one gene each; modes from HPO annotations {about.get('hpoa_version')}."
        ),
        "cases": cases,
    }
    (out_dir / "real_plan.json").write_bytes((json.dumps(plan, indent=2, ensure_ascii=False) + "\n").encode("utf-8"))
    lines = ["\t".join(["rel_path", "record_id", "gene_symbol", "patterns", "status"])]
    lines += ["\t".join(r[k] for k in ("rel_path", "record_id", "gene_symbol", "patterns", "status")) for r in rows]
    (out_dir / "selection.tsv").write_bytes(("\n".join(lines) + "\n").encode("utf-8"))
    counts: dict[str, int] = {}
    for r in rows:
        status = r["status"] if r["status"].startswith("ineligible:") else r["status"].split(":")[0]
        counts[status] = counts.get(status, 0) + 1
    return {"n_cases": len(cases), "n_records": len(rows), "statuses": dict(sorted(counts.items()))}
