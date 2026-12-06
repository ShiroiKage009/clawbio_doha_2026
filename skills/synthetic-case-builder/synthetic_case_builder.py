#!/usr/bin/env python3
"""synthetic-case-builder: monogenic test cases with a known answer.

From a plan (which cases, which phenopackets, what to plant), a template trio VCF with
its PED file, and a seed, it writes one folder per case with the case's interchange files
(Phenopacket, hpo_terms.tsv, PED, VCF and its manifest, qc.json, must_review.tsv) and a
truth.json naming the planted gene, variants and terms. The spiked genotypes follow the
inheritance pattern in every member of the trio; a checker of GENMOD's conditions for
genetic models refuses any case where they do not. Every file written is validated with
the skill's own copy of the contract reader.

Usage::

    python synthetic_case_builder.py --input plan.json --output <dir> [--seed N]
        [--template-vcf trio.vcf] [--template-ped trio.ped] [--config overrides.json]
    python synthetic_case_builder.py --demo --output <dir>
    python synthetic_case_builder.py --verify --input <dir written by an earlier run>
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import importlib.util
import json
import random
import re
import sys
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
SKILL_NAME = "synthetic-case-builder"
DEMO_PLAN = SKILL_DIR / "demo" / "demo_plan.json"
DEFAULTS_FILE = SKILL_DIR / "scb_defaults.json"
PLAN_SCHEMA = SKILL_DIR / "scb_plan.schema.json"
VCF_NAME = "calls.snv_indel.vcf"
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


cio = _load_sibling("scb_contract_io")
inh = _load_sibling("scb_inheritance")

VERSION = skill_version(__file__)
CONTRACTS = {name: cio.contract_of(cio.load_schema(name)) for name in ("phenopacket", "hpo-terms", "pedigree", "variant-calls", "qc", "must-review", "truth")}
CASE_FILES = {
    "phenopacket.json": "phenopacket",
    "hpo_terms.tsv": "hpo-terms",
    "family.ped": "pedigree",
    "variant_calls.json": "variant-calls",
    "qc.json": "qc",
    "must_review.tsv": "must-review",
    "truth.json": "truth",
}
SEX_CODE = {"MALE": "1", "FEMALE": "2"}
SEX_WORD = {"1": "male", "2": "female"}
AUTOSOMES = {str(i) for i in range(1, 23)}
NOT_CHECKED = {"status": "not_checked", "variation_id": None, "classification": None, "checked": None, "release": None}


class BuildError(ValueError):
    """The plan, an input or a case cannot be built; the message says why."""


# ---------------------------------------------------------------- defaults


def load_defaults(config: Path | None = None) -> dict:
    """The values of the defaults file, overridden by ``config`` ({name: value})."""
    raw = json.loads(DEFAULTS_FILE.read_text(encoding="utf-8"))
    values = {name: entry["value"] for name, entry in raw.items() if not name.startswith("_")}
    if config is not None:
        try:
            overrides = json.loads(Path(config).read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as error:
            raise BuildError(f"cannot read the config file {Path(config).name}: {error}") from error
        if not isinstance(overrides, dict):
            raise BuildError("the config file must hold one JSON object of {name: value}")
        unknown = sorted(set(overrides) - set(values))
        if unknown:
            raise BuildError(f"unknown config keys {unknown}; known: {sorted(values)}")
        for name, value in overrides.items():
            values[name] = value["value"] if isinstance(value, dict) and "value" in value else value
    if not (isinstance(values["spike_depth_min"], int) and isinstance(values["spike_depth_max"], int) and 1 <= values["spike_depth_min"] <= values["spike_depth_max"]):
        raise BuildError("spike_depth_min and spike_depth_max must be integers with 1 <= min <= max")
    if not 0 < float(values["het_alt_allele_fraction"]) < 1:
        raise BuildError("het_alt_allele_fraction must be between 0 and 1, both excluded")
    if values["male_x_style"] not in ("diploid", "haploid"):
        raise BuildError("male_x_style must be 'diploid' or 'haploid'")
    return values


def case_seed(seed: int, case_id: str) -> int:
    """The seed of one case: from the run's seed and the case's identifier only."""
    return int.from_bytes(hashlib.sha256(f"{seed}|{case_id}".encode("utf-8")).digest()[:8], "big")


# -------------------------------------------------------------------- plan


@dataclass
class Plan:
    path: Path
    seed: int
    template_vcf: Path
    template_ped: Path
    cases: list[dict]


def _resolve(base: Path, value: str) -> Path:
    path = Path(value)
    return path if path.is_absolute() else (base / path).resolve()


def load_plan(path: Path, *, seed: int | None, template_vcf: Path | None, template_ped: Path | None, defaults: dict) -> Plan:
    import jsonschema

    path = Path(path)
    try:
        doc = cio.read_document(path)
    except (OSError, cio.ContractError) as error:
        raise BuildError(f"cannot read the plan {path.name}: {error}") from error
    schema = json.loads(PLAN_SCHEMA.read_text(encoding="utf-8"))
    errors = [f"{e.json_path}: {e.message}" for e in sorted(jsonschema.Draft202012Validator(schema).iter_errors(doc), key=lambda e: e.json_path)]
    if errors:
        raise BuildError(f"the plan {path.name} is not valid: " + "; ".join(errors))
    ids = [case["case_id"] for case in doc["cases"]]
    twice = sorted({i for i in ids if ids.count(i) > 1})
    if twice:
        raise BuildError(f"case_id listed twice in the plan: {twice}")
    base = path.resolve().parent
    cases = []
    for case in doc["cases"]:
        case = dict(case)
        case["phenopacket"] = _resolve(base, case["phenopacket"])
        cases.append(case)
    run_seed = seed if seed is not None else doc.get("seed", defaults["seed"])
    return Plan(
        path=path,
        seed=int(run_seed),
        template_vcf=Path(template_vcf) if template_vcf else _resolve(base, doc["template_vcf"]),
        template_ped=Path(template_ped) if template_ped else _resolve(base, doc["template_ped"]),
        cases=sorted(cases, key=lambda c: c["case_id"]),
    )


# ---------------------------------------------------------------- template


@dataclass
class Template:
    name: str
    meta: list[str]
    chrom_line: str
    samples: list[str]
    contigs: dict[str, int | None]
    records: list[list[str]]
    proband: str
    father: str
    mother: str
    sexes: dict[str, str]
    pedigree_order: list[str]
    format_keys: list[str] = field(default_factory=list)
    filter_value: str = "PASS"
    id_style: str = "."
    callers: list[str] = field(default_factory=list)
    reference: str = "not stated in the template VCF"


def _open_text(path: Path):
    return gzip.open(path, "rt", encoding="utf-8") if str(path).endswith((".gz", ".bgz")) else open(path, encoding="utf-8")


def read_template(vcf: Path, ped: Path) -> Template:
    if not Path(vcf).is_file():
        raise BuildError(f"template VCF {Path(vcf).name} not found")
    if not Path(ped).is_file():
        raise BuildError(f"template PED {Path(ped).name} not found")
    pedigree_schema = cio.load_schema("pedigree")
    errors = cio.validate_file(ped, pedigree_schema)
    if errors:
        raise BuildError(f"template PED {Path(ped).name}: " + "; ".join(errors))
    people = cio.read_tsv(ped, pedigree_schema)
    children = [p for p in people if p["paternal_id"] != "0" and p["maternal_id"] != "0"]
    ids = {p["individual_id"] for p in people}
    if len(people) != 3 or len(children) != 1 or not {children[0]["paternal_id"], children[0]["maternal_id"]} <= ids:
        raise BuildError(f"template PED {Path(ped).name} must describe a trio: three individuals, one child with both parents")
    child = children[0]
    sexes = {p["individual_id"]: p["sex"] for p in people}
    if sexes[child["paternal_id"]] != "1" or sexes[child["maternal_id"]] != "2":
        raise BuildError(f"template PED {Path(ped).name}: the father must have sex 1 and the mother sex 2")

    meta, chrom_line, records = [], None, []
    with _open_text(vcf) as handle:
        for number, line in enumerate(handle):
            line = line.rstrip("\n")
            if number == 0 and not line.startswith("##fileformat="):
                raise BuildError(f"template VCF {Path(vcf).name}: the first line is not ##fileformat=")
            if line.startswith("##"):
                meta.append(line)
            elif line.startswith("#CHROM"):
                chrom_line = line
            elif line:
                if chrom_line is None:
                    raise BuildError(f"template VCF {Path(vcf).name}: a record comes before the #CHROM line")
                records.append(line.split("\t"))
    if chrom_line is None:
        raise BuildError(f"template VCF {Path(vcf).name} has no #CHROM line")
    samples = chrom_line.split("\t")[9:]
    if sorted(samples) != sorted(ids):
        raise BuildError(f"template VCF samples {samples} are not the PED individuals {sorted(ids)}")
    contigs: dict[str, int | None] = {}
    for line in meta:
        if line.startswith("##contig=<"):
            name = re.search(r"[<,]ID=([^,>]+)", line)
            length = re.search(r"[<,]length=([0-9]+)", line)
            if name:
                contigs[name[1]] = int(length[1]) if length else None
    if not contigs:
        raise BuildError(f"template VCF {Path(vcf).name} has no ##contig lines")
    bare = [c for c in contigs if cio._PRIMARY_CONTIG.match(c) and not c.startswith("chr")]
    if bare:
        raise BuildError(f"template VCF contigs must carry the chr prefix (variant-calls/0.9); found {bare[:3]}")
    if not any(line.startswith("##FORMAT=<ID=GT,") for line in meta):
        raise BuildError(f"template VCF {Path(vcf).name} declares no FORMAT GT")
    order = list(contigs)
    previous = (-1, 0)
    for record in records:
        if len(record) != 9 + len(samples):
            raise BuildError(f"template VCF record at {record[0]}:{record[1]} has {len(record)} columns, expected {9 + len(samples)}")
        if record[0] not in contigs:
            raise BuildError(f"template VCF record on {record[0]}, a contig its header does not declare")
        key = (order.index(record[0]), int(record[1]))
        if key < previous:
            raise BuildError(f"template VCF is not sorted by its contig order and position (at {record[0]}:{record[1]})")
        previous = key

    template = Template(
        name=Path(vcf).name, meta=meta, chrom_line=chrom_line, samples=samples, contigs=contigs, records=records,
        proband=child["individual_id"], father=child["paternal_id"], mother=child["maternal_id"], sexes=sexes,
        pedigree_order=[p["individual_id"] for p in people],
    )
    if records:
        formats = Counter(r[8] for r in records)
        template.format_keys = sorted(formats.items(), key=lambda kv: (-kv[1], kv[0]))[0][0].split(":")
        filters = Counter(r[6] for r in records)
        template.filter_value = sorted(filters.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
        styled = sum(r[2] == f"{r[0]}_{r[1]}_{r[3]}_{r[4]}" for r in records)
        template.id_style = "chrom_pos_ref_alt" if styled * 2 > len(records) else "."
        found = set()
        for r in records:
            for item in r[7].split(";"):
                if item.startswith("FOUND_IN="):
                    found.update(v for v in item[len("FOUND_IN="):].split(",") if v)
        template.callers = sorted(found)
    if "GT" not in template.format_keys:
        template.format_keys = ["GT"] + [k for k in template.format_keys if k != "GT"] if template.format_keys else ["GT"]
    if template.format_keys[0] != "GT":
        template.format_keys = ["GT"] + [k for k in template.format_keys if k != "GT"]
    for line in meta:
        if line.startswith("##reference="):
            template.reference = Path(line.split("=", 1)[1].replace("file://", "")).name or template.reference
    return template


# --------------------------------------------------------------- one case


@dataclass
class Prepared:
    case: dict
    phenopacket: dict
    features: list[tuple[str, str, bool]]
    hpo_release: str
    proband_sex: str
    variants: list[dict]  # parsed keys


def _vcf_contig(contig: str) -> str:
    return "chrM" if contig == "MT" else f"chr{contig}"


def prepare_case(case: dict, template: Template, defaults: dict) -> Prepared:
    """Check one case against its pattern and the template before anything is written."""
    cid = case["case_id"]
    spec = inh.PATTERNS[case["pattern"]]
    path = case["phenopacket"]
    if not Path(path).is_file():
        raise BuildError(f"{cid}: phenopacket {Path(path).name} not found")
    try:
        packet = cio.read_document(path)
    except cio.ContractError as error:
        raise BuildError(f"{cid}: phenopacket {Path(path).name} cannot be read: {error}") from error
    errors = cio.validate(packet, cio.load_schema("phenopacket"))
    if errors:
        raise BuildError(f"{cid}: phenopacket {Path(path).name} does not pass phenopacket/1.0: " + "; ".join(errors))
    features = [(f["type"]["id"], f["type"]["label"], bool(f.get("excluded", False))) for f in packet["phenotypicFeatures"]]
    seen = [f[0] for f in features]
    if len(set(seen)) != len(seen):
        raise BuildError(f"{cid}: phenopacket {Path(path).name} lists an HPO term twice")
    release = next(r["version"] for r in packet["metaData"]["resources"] if r.get("namespacePrefix") == "HP")
    sex = SEX_CODE.get(packet["subject"].get("sex", ""), template.sexes[template.proband])

    planted = spec.moi is not None
    if planted and (not case["gene_id"] or not case["gene_symbol"]):
        raise BuildError(f"{cid}: pattern {case['pattern']} plants a variant and needs gene_id and gene_symbol")
    if not planted and (case["gene_id"] or case["gene_symbol"] or case["variants"]):
        raise BuildError(f"{cid}: pattern none plants nothing; gene_id, gene_symbol and variants must be empty")
    if len(case["variants"]) != spec.n_variants:
        raise BuildError(f"{cid}: pattern {case['pattern']} plants {spec.n_variants} variant(s); the plan gives {len(case['variants'])}")
    if spec.chromosome == "X" and sex != "1" and case["pattern"] == "xr":
        raise BuildError(f"{cid}: pattern xr needs a male proband; the phenopacket (or the template) gives sex {packet['subject'].get('sex', 'unknown')}")
    if spec.chromosome == "X" and sex not in ("1", "2"):
        raise BuildError(f"{cid}: an X-linked pattern needs the proband's sex; neither the phenopacket nor the template PED gives it")

    parsed = []
    for variant in case["variants"]:
        key = variant["variant_key"]
        parts = cio.parse_variant_key(key)
        if parts is None:
            raise BuildError(f"{cid}: {key!r} is not a variant key")
        if parts["symbolic"]:
            raise BuildError(f"{cid}: {key}: only sequence alleles (CONTIG-POS-REF-ALT) can be spiked")
        problems = cio.variant_key_problems(key)
        if problems:
            raise BuildError(f"{cid}: " + "; ".join(problems))
        contig = parts["contig"]
        if spec.chromosome == "autosome" and contig not in AUTOSOMES:
            raise BuildError(f"{cid}: {key}: pattern {case['pattern']} needs an autosome (1 to 22)")
        if spec.chromosome == "X":
            if contig != "X":
                raise BuildError(f"{cid}: {key}: pattern {case['pattern']} needs chromosome X")
            for start, end in defaults["par_x_bed_grch38"]:
                if start < parts["pos"] <= end:
                    raise BuildError(f"{cid}: {key} lies in the pseudoautosomal interval {start}-{end} (BED) of chrX; X-linked genotypes do not hold there")
        chrom = _vcf_contig(contig)
        if chrom not in template.contigs:
            raise BuildError(f"{cid}: {key}: the template VCF declares no contig {chrom}")
        length = template.contigs[chrom]
        if length is not None and parts["pos"] + len(parts["ref"]) - 1 > length:
            raise BuildError(f"{cid}: {key} ends past the length of {chrom} ({length}) in the template VCF")
        clinvar = variant.get("clinvar") or NOT_CHECKED
        parsed.append({**parts, "variant_key": key, "chrom": chrom, "clinvar": clinvar})
    if len({p["variant_key"] for p in parsed}) != len(parsed):
        raise BuildError(f"{cid}: the same variant is listed twice")
    if case["pattern"] == "ar_comp_het" and parsed[0]["contig"] != parsed[1]["contig"]:
        raise BuildError(f"{cid}: the two compound heterozygous variants must lie on one contig (one gene)")
    return Prepared(case=case, phenopacket=packet, features=features, hpo_release=release, proband_sex=sex, variants=parsed)


def _ad(alleles: list[int | None], depth: int, fraction: float, rng: random.Random) -> tuple[int, int]:
    called = [a for a in alleles if a is not None]
    n_alt = sum(1 for a in called if a > 0)
    if n_alt == 0:
        return depth, 0
    if n_alt == len(called):
        return 0, depth
    alt = sum(1 for _ in range(depth) if rng.random() < fraction)
    return depth - alt, alt


def _spike_record(variant: dict, genotypes: dict[str, str], template: Template, defaults: dict, rng: random.Random) -> list[str]:
    cells = []
    for sample in template.samples:
        gt = genotypes[sample]
        depth = rng.randint(defaults["spike_depth_min"], defaults["spike_depth_max"])
        ref_reads, alt_reads = _ad(inh.parse_genotype(gt), depth, float(defaults["het_alt_allele_fraction"]), rng)
        values = []
        for key in template.format_keys:
            values.append({"GT": gt, "DP": str(depth), "AD": f"{ref_reads},{alt_reads}", "GQ": str(defaults["spike_gq"])}.get(key, "."))
        cells.append(":".join(values))
    rid = f"{variant['chrom']}_{variant['pos']}_{variant['ref']}_{variant['alt']}" if template.id_style == "chrom_pos_ref_alt" else "."
    return [variant["chrom"], str(variant["pos"]), rid, variant["ref"], variant["alt"], str(defaults["spike_qual"]), template.filter_value, ".", ":".join(template.format_keys), *cells]


def build_case(prepared: Prepared, template: Template, defaults: dict, seed: int, case_dir: Path) -> dict:
    case = prepared.case
    cid = case["case_id"]
    pattern = case["pattern"]
    spec = inh.PATTERNS[pattern]
    rng = random.Random(case_seed(seed, cid))
    roles = {"proband": template.proband, "father": template.father, "mother": template.mother}
    assignment = inh.assign_genotypes(pattern, proband_sex=prepared.proband_sex if prepared.proband_sex in ("1", "2") else "1", rng=rng, male_x_style=defaults["male_x_style"])
    genotypes = [{roles[role]: gt for role, gt in by_role.items()} for by_role in assignment.genotypes]
    affected = {roles[role] for role in assignment.affected}
    sexes = dict(template.sexes)
    sexes[template.proband] = prepared.proband_sex

    # VCF: the template's records, those overlapping a spike replaced by it.
    spikes = [_spike_record(v, g, template, defaults, rng) for v, g in zip(prepared.variants, genotypes)]
    spans = [(v["chrom"], v["pos"], v["pos"] + len(v["ref"]) - 1) for v in prepared.variants]
    kept, replaced = [], 0
    for record in template.records:
        start = int(record[1])
        end = start + len(record[3]) - 1
        if any(record[0] == chrom and start <= s_end and s_start <= end for chrom, s_start, s_end in spans):
            replaced += 1
            continue
        kept.append(record)
    order = list(template.contigs)
    merged = sorted([(order.index(r[0]), int(r[1]), 0, r) for r in kept] + [(order.index(r[0]), int(r[1]), 1, r) for r in spikes], key=lambda item: item[:3])
    case_dir.mkdir(parents=True)
    vcf_path = case_dir / VCF_NAME
    lines = template.meta + [template.chrom_line] + ["\t".join(item[3]) for item in merged]
    vcf_path.write_bytes(("\n".join(lines) + "\n").encode("utf-8"))

    # PED: the template trio as a family of its own.
    ped_rows = []
    for person in template.pedigree_order:
        ped_rows.append({
            "family_id": cid,
            "individual_id": person,
            "paternal_id": template.father if person == template.proband else "0",
            "maternal_id": template.mother if person == template.proband else "0",
            "sex": sexes[person],
            "phenotype": "2" if person in affected else "1",
        })
    cio.write_tsv(ped_rows, cio.load_schema("pedigree"), case_dir / "family.ped")

    # Phenopacket: the terms only, nothing that names the answer.
    observed = sorted((f for f in prepared.features if not f[2]), key=lambda f: f[0])
    excluded = sorted((f for f in prepared.features if f[2]), key=lambda f: f[0])
    meta = prepared.phenopacket["metaData"]
    subject = {"id": template.proband}
    if "sex" in prepared.phenopacket["subject"]:
        subject["sex"] = prepared.phenopacket["subject"]["sex"]
    packet = {
        "id": cid,
        "subject": subject,
        "phenotypicFeatures": [{"type": {"id": i, "label": label}} for i, label, _ in observed] + [{"type": {"id": i, "label": label}, "excluded": True} for i, label, _ in excluded],
        "metaData": {
            "created": meta["created"],
            "createdBy": f"{SKILL_NAME} {VERSION}",
            "resources": [r for r in meta["resources"] if r.get("namespacePrefix") == "HP"],
            "phenopacketSchemaVersion": "2.0",
        },
    }
    _write_json(case_dir / "phenopacket.json", packet)

    hpo_rows = [
        {
            "case_id": cid, "subject": "proband", "relative": None, "hpo_id": i, "hpo_label": label,
            "status": "excluded" if ex else "observed", "quote": None, "quote_start": None, "quote_end": None,
            "report_sha256": None, "hpo_release": prepared.hpo_release, "producer_skill": SKILL_NAME,
            "producer_version": VERSION, "model": None, "effort": None,
        }
        for i, label, ex in sorted(prepared.features, key=lambda f: f[0])
    ]
    cio.write_tsv(hpo_rows, cio.load_schema("hpo-terms"), case_dir / "hpo_terms.tsv")

    manifest = {
        "contract": CONTRACTS["variant-calls"],
        "case_id": cid,
        "genome_build": "GRCh38",
        "contig_style": "chr",
        "reference": {"name": template.reference, "sha256": None},
        "proband_id": template.proband,
        "pedigree": {"path": "family.ped", "sha256": cio.sha256_of(case_dir / "family.ped")},
        "files": [{
            "path": VCF_NAME,
            "sha256": cio.sha256_of(vcf_path),
            "variant_class": "snv_indel",
            "selection": "research",
            "samples": template.samples,
            "callers": sorted(set(template.callers) | ({SKILL_NAME} if spikes else set())) or [SKILL_NAME],
            "normalised": bool(defaults["template_vcf_normalised"]),
            "info_fields": [],
            "format_fields": [],
        }],
        "producer": {"skill": SKILL_NAME, "version": VERSION},
    }
    _write_json(case_dir / "variant_calls.json", manifest)

    _write_json(case_dir / "qc.json", _qc(cid, template, sexes, defaults))
    cio.write_tsv(_must_review(cid, template), cio.load_schema("must-review"), case_dir / "must_review.tsv")

    truth = {
        "contract": CONTRACTS["truth"],
        "case_id": cid,
        "seed": seed,
        "genome_build": "GRCh38",
        "planted": spec.moi is not None,
        "gene_id": case["gene_id"],
        "gene_symbol": case["gene_symbol"],
        "moi": spec.moi,
        "variants": [{"variant_key": v["variant_key"], "genotypes": {s: g[s] for s in template.samples}, "clinvar": v["clinvar"]} for v, g in zip(prepared.variants, genotypes)],
        "hpo_terms": {"observed": [{"id": i, "label": label} for i, label, _ in observed], "excluded": [{"id": i, "label": label} for i, label, _ in excluded]},
        "rna_signal": case.get("rna_signal"),
        "source": {
            "phenopacket_id": prepared.phenopacket["id"],
            "template_vcf": template.name,
            "source_paper": case.get("source_paper"),
            "gene_first_disease_report": case.get("gene_first_disease_report"),
            "note": case.get("note") or f"Synthetic case built by {SKILL_NAME} {VERSION}; pattern {pattern}.",
        },
        "producer": {"skill": SKILL_NAME, "version": VERSION},
    }
    _write_json(case_dir / "truth.json", truth)

    problems = verify_case(case_dir)
    if problems:
        raise BuildError(f"{cid}: the case written does not pass its own checks: " + "; ".join(problems))
    return {
        "case_id": cid,
        "pattern": pattern,
        "moi": spec.moi,
        "gene_id": case["gene_id"],
        "gene_symbol": case["gene_symbol"],
        "variant_keys": [v["variant_key"] for v in prepared.variants],
        "genotypes": truth["variants"] and [v["genotypes"] for v in truth["variants"]],
        "affected": sorted(affected),
        "proband_sex": SEX_WORD.get(prepared.proband_sex, "unknown"),
        "phenopacket_id": prepared.phenopacket["id"],
        "n_observed_terms": len(observed),
        "n_excluded_terms": len(excluded),
        "template_records_replaced": replaced,
        "files": sorted(p.name for p in case_dir.iterdir()),
    }


def _write_json(path: Path, doc: dict) -> None:
    path.write_bytes((json.dumps(doc, indent=2, ensure_ascii=False, allow_nan=False) + "\n").encode("utf-8"))


def _qc(cid: str, template: Template, sexes: dict[str, str], defaults: dict) -> dict:
    detail = "Synthetic case: set by construction from the pedigree, not measured from reads."
    base = {"region": None, "tool": SKILL_NAME, "tool_version": VERSION, "source_file": None}
    checks = []
    for sample in template.samples:
        sex = SEX_WORD.get(sexes[sample])
        if sex:
            checks.append({"check": "sex", "sample_ids": [sample], "status": "pass", "metric": "synthetic: sex set by construction", "value": sex, "expected": sex, **base, "detail": detail})
        else:
            checks.append({"check": "sex", "sample_ids": [sample], "status": "not_assessed", "metric": "synthetic: sex set by construction", "value": None, "expected": None, **base, "detail": "Synthetic case: the sex of this sample is unknown in the phenopacket and the template PED."})
    parents = {template.father, template.mother}
    for i, first in enumerate(template.samples):
        for second in template.samples[i + 1:]:
            related = 0.0 if {first, second} == parents else 0.5
            checks.append({"check": "relatedness", "sample_ids": [first, second], "status": "pass", "metric": "synthetic: relatedness set by construction", "value": related, "expected": related, **base, "detail": detail})
    for sample in template.samples:
        checks.append({"check": "contamination", "sample_ids": [sample], "status": "pass", "metric": "synthetic: contamination set by construction", "value": float(defaults["qc_contamination"]), "expected": None, **base, "detail": detail})
    for sample in template.samples:
        checks.append({"check": "coverage", "sample_ids": [sample], "status": "pass", "metric": "synthetic: mean coverage set by construction", "value": float(defaults["qc_mean_coverage"]), "expected": None, **{**base, "region": "total"}, "detail": detail})
    status = "pass" if all(c["status"] == "pass" for c in checks) else "incomplete"
    return {"contract": CONTRACTS["qc"], "case_id": cid, "genome_build": "GRCh38", "samples": template.samples, "overall_status": status, "checks": checks, "producer": {"skill": SKILL_NAME, "version": VERSION}}


def _must_review(cid: str, template: Template) -> list[dict]:
    rows = []
    for sample in template.samples:
        for call_type in ("repeat_expansion", "smn1_copy_number", "mitochondrial_deletion"):
            rows.append({
                "case_id": cid, "sample_id": sample, "sample_role": "proband" if sample == template.proband else "relative",
                "call_type": call_type, "status": "not_assessed", "gene_id": None, "gene_symbol": None, "locus": None,
                "genome_build": "GRCh38", "contig": None, "start": None, "end": None, "measure": None, "values": [],
                "value_intervals": [], "locus_coverage": None, "filters": [], "tool_calls": [], "catalogue_normal_max": None,
                "catalogue_pathologic_min": None, "reference_source": None, "inheritance_mode": None, "disease_label": None,
                "tool": SKILL_NAME, "tool_version": VERSION, "source_file": None,
                "detail": "Synthetic case built from a template VCF without reads: no caller ran for this call type. Not a normal result.",
            })
    return rows


# ------------------------------------------------------------------ verify


def verify_case(case_dir: Path) -> list[str]:
    """Every check a case must pass, read back from its files: each contract, the
    manifest against the PED and VCF, the QC against the PED, the spiked genotypes in the
    VCF against truth.json, and the genotypes against the inheritance mode."""
    case_dir = Path(case_dir)
    problems = []
    for name, contract in CASE_FILES.items():
        path = case_dir / name
        if not path.is_file():
            problems.append(f"{name} missing")
            continue
        problems += [f"{name}: {e}" for e in cio.validate_file(path, cio.load_schema(contract))]
    if problems:
        return problems
    problems += [f"variant_calls.json: {e}" for e in cio.check_variant_calls(case_dir / "variant_calls.json")]
    problems += [f"qc.json: {e}" for e in cio.check_qc(case_dir / "qc.json", case_dir / "family.ped")]
    truth = cio.read_document(case_dir / "truth.json")
    packet = cio.read_document(case_dir / "phenopacket.json")
    terms = {"observed": sorted(f["type"]["id"] for f in packet["phenotypicFeatures"] if not f.get("excluded")), "excluded": sorted(f["type"]["id"] for f in packet["phenotypicFeatures"] if f.get("excluded"))}
    if {k: sorted(t["id"] for t in v) for k, v in truth["hpo_terms"].items()} != terms:
        problems.append("truth.json: hpo_terms differ from the phenopacket's terms")
    rows = cio.read_tsv(case_dir / "family.ped", cio.load_schema("pedigree"))
    family = {r["individual_id"]: {"father": None if r["paternal_id"] == "0" else r["paternal_id"], "mother": None if r["maternal_id"] == "0" else r["maternal_id"], "sex": r["sex"], "affected": r["phenotype"] == "2"} for r in rows}
    with open(case_dir / VCF_NAME, encoding="utf-8") as handle:
        lines = handle.read().splitlines()
    samples = next(line for line in lines if line.startswith("#CHROM")).split("\t")[9:]
    records = [line.split("\t") for line in lines if line and not line.startswith("#")]
    found = []
    for variant in truth["variants"]:
        parts = cio.parse_variant_key(variant["variant_key"])
        hits = [r for r in records if r[0] == _vcf_contig(parts["contig"]) and r[1] == str(parts["pos"]) and r[3] == parts["ref"] and r[4] == parts["alt"]]
        if len(hits) != 1:
            problems.append(f"{VCF_NAME}: {len(hits)} records for planted variant {variant['variant_key']}, expected 1")
            continue
        index = hits[0][8].split(":").index("GT")
        gts = {s: cell.split(":")[index] for s, cell in zip(samples, hits[0][9:])}
        if gts != variant["genotypes"]:
            problems.append(f"{VCF_NAME}: genotypes of {variant['variant_key']} are {gts}; truth.json says {variant['genotypes']}")
        found.append(gts)
    if problems or not truth["planted"]:
        return problems
    pattern = _pattern_of(truth, family)
    if pattern is None:
        problems.append(f"truth.json: the genotypes fit no pattern of mode {truth['moi']} in this pedigree")
    on_x = truth["moi"] in ("XR", "XD")
    for gts in found:
        mendel = inh.mendelian_problems(gts, family, on_x=on_x)
        if mendel and pattern != "de_novo":
            problems.append(f"{VCF_NAME}: " + "; ".join(mendel))
    return problems


def _pattern_of(truth: dict, family: dict) -> str | None:
    """The pattern of mode ``truth['moi']`` whose model the planted genotypes follow."""
    genotypes = [v["genotypes"] for v in truth["variants"]]
    for name, spec in sorted(inh.PATTERNS.items()):
        if spec.moi == truth["moi"] and spec.n_variants == len(genotypes) and not inh.fit_problems(name, genotypes, family):
            return name
    return None


def verify_output(output_dir: Path) -> list[str]:
    """Problems of every case folder under ``output_dir/cases``; empty when all pass."""
    cases = Path(output_dir) / "cases"
    if not cases.is_dir():
        return [f"{Path(output_dir).name}: no cases/ folder"]
    problems = []
    for case_dir in sorted(p for p in cases.iterdir() if p.is_dir()):
        problems += [f"{case_dir.name}: {p}" for p in verify_case(case_dir)]
    return problems


# ------------------------------------------------------------------- build


def build(plan_path: Path, output_dir: Path, *, seed: int | None = None, template_vcf: Path | None = None, template_ped: Path | None = None, config: Path | None = None, argv_record: list | None = None) -> dict:
    """Build every case of the plan under ``output_dir/cases`` and write the report,
    result.json and the reproducibility bundle. Checks every case before writing any."""
    output_dir = Path(output_dir)
    defaults = load_defaults(config)
    plan = load_plan(plan_path, seed=seed, template_vcf=template_vcf, template_ped=template_ped, defaults=defaults)
    template = read_template(plan.template_vcf, plan.template_ped)
    prepared = [prepare_case(case, template, defaults) for case in plan.cases]
    cases_dir = output_dir / "cases"
    if cases_dir.exists() and any(cases_dir.iterdir()):
        raise BuildError(f"{output_dir.name}/cases already holds cases; choose an empty output folder")
    cases_dir.mkdir(parents=True, exist_ok=True)
    summaries = [build_case(p, template, defaults, plan.seed, cases_dir / p.case["case_id"]) for p in prepared]

    report = _report(plan, template, summaries)
    (output_dir / "report.md").write_bytes(report.encode("utf-8"))
    summary = {
        "n_cases": len(summaries),
        "n_planted": sum(1 for s in summaries if s["moi"]),
        "n_negative": sum(1 for s in summaries if not s["moi"]),
        "seed": plan.seed,
        "contracts": CONTRACTS,
        "provisional_contracts": sorted(v for v in CONTRACTS.values() if v.endswith("/0.9")),
    }
    data = {
        "plan": plan.path.name,
        "template_vcf": template.name,
        "template_ped": plan.template_ped.name,
        "defaults": defaults,
        "cases": summaries,
    }
    write_result_json(
        output_dir, SKILL_NAME, VERSION, summary, data,
        input_checksum=cio.sha256_of(plan.path),
        datasets=[Dataset("https://storage.googleapis.com", "deepvariant/case-study-testdata/GRCh38_PAR.bed", "2026-12-06")],
    )
    _reproducibility(output_dir, argv_record or ["--input", ReproPath(Path(plan_path).resolve()), "--output", ReproPath(output_dir, anchor="output_dir")])
    return {"summary": summary, "cases": summaries}


def _report(plan: Plan, template: Template, summaries: list[dict]) -> str:
    lines = [
        "# Synthetic case builder report",
        "",
        f"**Plan**: `{plan.path.name}` ({len(summaries)} cases)  ",
        f"**Template trio**: `{template.name}` (proband {template.proband}, father {template.father}, mother {template.mother}; {len(template.records)} records)  ",
        f"**Seed**: {plan.seed}  ",
        f"**Skill version**: {VERSION}",
        "",
        "## Cases",
        "",
        "| Case | Pattern | Mode | Gene | Planted variants | Genotypes (proband / father / mother) | Affected | Template records replaced |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for s in summaries:
        gts = " ; ".join(f"{g[template.proband]} / {g[template.father]} / {g[template.mother]}" for g in (s["genotypes"] or [])) or "none"
        gene = f"{s['gene_symbol']} ({s['gene_id']})" if s["gene_id"] else "none (negative case)"
        lines.append(f"| {s['case_id']} | {s['pattern']} | {s['moi'] or '-'} | {gene} | {', '.join(s['variant_keys']) or 'none'} | {gts} | {', '.join(s['affected'])} | {s['template_records_replaced']} |")
    lines += [
        "",
        "Each case folder under `cases/` holds `phenopacket.json`, `hpo_terms.tsv`, `family.ped`, "
        f"`{VCF_NAME}`, `variant_calls.json`, `qc.json`, `must_review.tsv` and `truth.json`. "
        "Every file passed its contract with the skill's own reader, and the spiked genotypes were read back "
        "from the VCF and checked against GENMOD 3.10.2's conditions for the case's genetic model.",
        "",
        "## Contract versions",
        "",
        "| File | Contract |",
        "|---|---|",
    ]
    for name, contract in CASE_FILES.items():
        lines.append(f"| `{name}` | `{CONTRACTS[contract]}` |")
    lines += [
        "",
        "Three of these contracts are provisional: `variant-calls/0.9`, `qc/0.9` and `must-review/0.9`. "
        "They change when real nf-core/raredisease output confirms them, and the files written here are then built again.",
        "",
        "## What is synthetic",
        "",
        "- `qc.json` states sex, relatedness, contamination and coverage set by construction, not measured: there are no reads.",
        "- `must_review.tsv` states for every sample that repeat expansions, SMN1 copy number and mitochondrial deletions were not assessed.",
        "- Spiked records carry simulated depths and allele counts and an empty INFO column; they can be told apart from template records by reading the VCF.",
        "- `truth.json` holds the answer. Give the tool under test the other files only.",
        "",
        f"*{DISCLAIMER}*",
        "",
    ]
    return "\n".join(lines)


def _reproducibility(output_dir: Path, args: list) -> None:
    write_portable_commands_sh(
        output_dir,
        ReproCommand(script_path=Path("skills") / SKILL_NAME / "synthetic_case_builder.py", args=args, comment=f"{SKILL_NAME} {VERSION}"),
        repo_root=SKILL_DIR.parents[1],
    )
    write_environment_yml(output_dir, f"clawbio-{SKILL_NAME}", ["jsonschema>=4.26.0"])
    files = sorted(p for p in output_dir.rglob("*") if p.is_file() and p.name != "checksums.sha256")
    write_checksums(files, output_dir, anchor=output_dir)


# --------------------------------------------------------------------- CLI


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Build synthetic monogenic cases with a known answer from phenopackets and a template trio VCF.")
    parser.add_argument("--input", type=Path, help="plan JSON (see SKILL.md); with --verify, an output folder of an earlier run")
    parser.add_argument("--output", type=Path, help="output folder")
    parser.add_argument("--demo", action="store_true", help="build the three bundled synthetic demo cases")
    parser.add_argument("--seed", type=int, default=None, help="seed (overrides the plan and the defaults file)")
    parser.add_argument("--template-vcf", type=Path, default=None, help="template trio VCF (overrides the plan)")
    parser.add_argument("--template-ped", type=Path, default=None, help="PED file of the template trio (overrides the plan)")
    parser.add_argument("--config", type=Path, default=None, help="JSON file of {name: value} overriding scb_defaults.json")
    parser.add_argument("--verify", action="store_true", help="check every case folder of an earlier run (--input) and write nothing")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if args.verify:
            if not args.input:
                raise BuildError("--verify needs --input <output folder of an earlier run>")
            problems = verify_output(args.input)
            for problem in problems:
                print(f"FAIL {problem}")
            n = len([p for p in (Path(args.input) / "cases").glob("*") if p.is_dir()]) if (Path(args.input) / "cases").is_dir() else 0
            print(f"verified {n} cases: {'PASS' if not problems else f'{len(problems)} problems'}")
            return 0 if not problems else 1
        if not args.output:
            raise BuildError("--output is required")
        plan = DEMO_PLAN if args.demo else args.input
        if plan is None:
            raise BuildError("give --input <plan.json> or --demo")
        record = ["--demo"] if args.demo else ["--input", ReproPath(Path(plan).resolve())]
        for flag, value in (("--seed", args.seed), ("--template-vcf", args.template_vcf), ("--template-ped", args.template_ped), ("--config", args.config)):
            if value is not None:
                record += [flag, ReproPath(Path(value).resolve()) if isinstance(value, Path) else str(value)]
        record += ["--output", ReproPath(args.output, anchor="output_dir")]
        result = build(plan, args.output, seed=args.seed, template_vcf=args.template_vcf, template_ped=args.template_ped, config=args.config, argv_record=record)
    except BuildError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    s = result["summary"]
    print(f"built {s['n_cases']} cases ({s['n_planted']} planted, {s['n_negative']} negative) with seed {s['seed']} in {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
