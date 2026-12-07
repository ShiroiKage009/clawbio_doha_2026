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
import bisect
import gzip
import hashlib
import importlib.util
import json
import random
import re
import sys
from array import array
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
bgm = _load_sibling("scb_background")
store = _load_sibling("scb_store")
refm = _load_sibling("scb_reference")
des = _load_sibling("scb_designed")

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
# The defaults a build reads; result.json of a build records these. --make-background and
# --select-real read the others and record them in their own result.json.
BUILD_DEFAULTS = (
    "seed", "spike_depth_min", "spike_depth_max", "het_alt_allele_fraction", "spike_qual", "spike_gq",
    "male_x_style", "par_x_bed_grch38", "qc_mean_coverage", "qc_contamination", "template_vcf_normalised",
)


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
    reference: Path | None = None


def _resolve(base: Path, value: str) -> Path:
    path = Path(value)
    return path if path.is_absolute() else (base / path).resolve()


def load_plan(path: Path, *, seed: int | None, template_vcf: Path | None, template_ped: Path | None, defaults: dict, reference: Path | None = None) -> Plan:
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
        reference=Path(reference) if reference else (_resolve(base, doc["reference_fasta"]) if doc.get("reference_fasta") else None),
    )


# ---------------------------------------------------------------- template


@dataclass
class Template:
    name: str
    meta: list[str]
    chrom_line: str
    samples: list[str]
    contigs: dict[str, int | None]
    lines: list[str]  # the records, as written in the template
    keys: array  # per record: contig index * 2**32 + POS, in file order
    ref_lens: array  # per record: length of REF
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
    background: dict | None = None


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

    meta, chrom_line, raw = [], None, []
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
                raw.append(line)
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
    index = {name: i for i, name in enumerate(contigs)}
    keys, ref_lens = array("q"), array("i")
    formats, filters, found = Counter(), Counter(), set()
    styled = 0
    previous = -1
    for line in raw:
        record = line.split("\t")
        if len(record) != 9 + len(samples):
            raise BuildError(f"template VCF record at {record[0]}:{record[1]} has {len(record)} columns, expected {9 + len(samples)}")
        if record[0] not in index:
            raise BuildError(f"template VCF record on {record[0]}, a contig its header does not declare")
        key = index[record[0]] * 2**32 + int(record[1])
        if key < previous:
            raise BuildError(f"template VCF is not sorted by its contig order and position (at {record[0]}:{record[1]})")
        previous = key
        keys.append(key)
        ref_lens.append(len(record[3]))
        formats[record[8]] += 1
        filters[record[6]] += 1
        styled += record[2] == f"{record[0]}_{record[1]}_{record[3]}_{record[4]}"
        if "FOUND_IN=" in record[7]:
            for item in record[7].split(";"):
                if item.startswith("FOUND_IN="):
                    found.update(v for v in item[len("FOUND_IN="):].split(",") if v)

    template = Template(
        name=Path(vcf).name, meta=meta, chrom_line=chrom_line, samples=samples, contigs=contigs, lines=raw, keys=keys, ref_lens=ref_lens,
        proband=child["individual_id"], father=child["paternal_id"], mother=child["maternal_id"], sexes=sexes,
        pedigree_order=[p["individual_id"] for p in people],
    )
    if raw:
        template.format_keys = sorted(formats.items(), key=lambda kv: (-kv[1], kv[0]))[0][0].split(":")
        template.filter_value = sorted(filters.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
        template.id_style = "chrom_pos_ref_alt" if styled * 2 > len(raw) else "."
        template.callers = sorted(found)
    if "GT" not in template.format_keys:
        template.format_keys = ["GT"] + [k for k in template.format_keys if k != "GT"] if template.format_keys else ["GT"]
    if template.format_keys[0] != "GT":
        template.format_keys = ["GT"] + [k for k in template.format_keys if k != "GT"]
    template.background = bgm.read_background_header(meta)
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
    designed: dict | None = None  # origin "designed": what the gene, HPO and gnomAD checks found


def _vcf_contig(contig: str) -> str:
    return "chrM" if contig == "MT" else f"chr{contig}"


def prepare_case(case: dict, template: Template, defaults: dict, fasta=None) -> Prepared:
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
        if fasta is not None:
            problems = refm.key_problems(key, fasta)
            if problems:
                raise BuildError(f"{cid}: " + "; ".join(problems))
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
    index = {name: i for i, name in enumerate(template.contigs)}
    widest = max(template.ref_lens, default=1)
    replaced_at: set[int] = set()
    for v in prepared.variants:
        base = index[v["chrom"]] * 2**32
        s_start, s_end = v["pos"], v["pos"] + len(v["ref"]) - 1
        lo = bisect.bisect_left(template.keys, base + max(1, s_start - widest + 1))
        hi = bisect.bisect_right(template.keys, base + s_end)
        for i in range(lo, hi):
            start = template.keys[i] - base
            if start <= s_end and s_start <= start + template.ref_lens[i] - 1:
                replaced_at.add(i)
    replaced = len(replaced_at)
    # each spike goes after every template record at or before its (contig, POS), as a
    # stable sort of template records then spikes by (contig, POS) puts it
    inserts = sorted(((bisect.bisect_right(template.keys, index[r[0]] * 2**32 + int(r[1])), index[r[0]], int(r[1]), n), r) for n, r in enumerate(spikes))
    case_dir.mkdir(parents=True)
    vcf_path = case_dir / VCF_NAME
    with open(vcf_path, "wb") as out:
        out.write(("\n".join(template.meta + [template.chrom_line]) + "\n").encode("utf-8"))
        cursor = 0

        def flush(upto: int) -> None:
            nonlocal cursor
            chunk = [template.lines[i] for i in range(cursor, upto) if i not in replaced_at] if replaced_at else template.lines[cursor:upto]
            if chunk:
                out.write(("\n".join(chunk) + "\n").encode("utf-8"))
            cursor = upto

        for (position, *_), record in inserts:
            flush(position)
            out.write(("\t".join(record) + "\n").encode("utf-8"))
        flush(len(template.lines))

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
            "note": (case.get("note") or f"Synthetic case built by {SKILL_NAME} {VERSION}; pattern {pattern}.") + _background_note(template, prepared.proband_sex)
            + (prepared.designed["note"] if prepared.designed else ""),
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
        **({"designed": {k: prepared.designed[k] for k in ("gene", "gnomad")}} if prepared.designed else {}),
    }


def _background_note(template: Template, proband_sex: str) -> str:
    """For a background made by --make-background: what in the case is simulated, and a sex
    mismatch between the background proband and the case's proband."""
    if template.background is None:
        return ""
    note = (f" Background: {template.background.get('Source')} (proband {template.proband}, real calls); the parents' "
            "background genotypes are simulated by Mendelian transmission.")
    background_sex = template.background.get("proband_sex")
    if background_sex in SEX_WORD and proband_sex in SEX_WORD and background_sex != proband_sex:
        note += (f" The background proband is {SEX_WORD[background_sex]} and this case's proband is {SEX_WORD[proband_sex]}: "
                 "the background's chrX calls are those of a " + SEX_WORD[background_sex] + ", which a sex check from genotypes would flag.")
    return note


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
    wanted = {}
    for variant in truth["variants"]:
        parts = cio.parse_variant_key(variant["variant_key"])
        wanted[(_vcf_contig(parts["contig"]), str(parts["pos"]))] = parts
    samples, hits_by_key = [], {v["variant_key"]: [] for v in truth["variants"]}
    with open(case_dir / VCF_NAME, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#CHROM"):
                samples = line.rstrip("\n").split("\t")[9:]
                continue
            if line.startswith("#") or not wanted:
                continue
            head = line.split("\t", 2)
            if (head[0], head[1] if len(head) > 1 else "") in wanted:
                record = line.rstrip("\n").split("\t")
                for variant in truth["variants"]:
                    parts = cio.parse_variant_key(variant["variant_key"])
                    if record[0] == _vcf_contig(parts["contig"]) and record[1] == str(parts["pos"]) and record[3] == parts["ref"] and record[4] == parts["alt"]:
                        hits_by_key[variant["variant_key"]].append(record)
    found = []
    for variant in truth["variants"]:
        hits = hits_by_key[variant["variant_key"]]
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


def build(plan_path: Path, output_dir: Path, *, seed: int | None = None, template_vcf: Path | None = None, template_ped: Path | None = None, config: Path | None = None, reference: Path | None = None,
          gene_annotation: Path | None = None, hpo_obo: Path | None = None, gnomad: Path | None = None, argv_record: list | None = None) -> dict:
    """Build every case of the plan under ``output_dir/cases`` and write the report,
    result.json and the reproducibility bundle. Checks every case before writing any."""
    output_dir = Path(output_dir)
    defaults = load_defaults(config)
    plan = load_plan(plan_path, seed=seed, template_vcf=template_vcf, template_ped=template_ped, defaults=defaults, reference=reference)
    fasta = _fasta(plan.reference)
    template = read_template(plan.template_vcf, plan.template_ped)
    prepared = [prepare_case(case, template, defaults, fasta) for case in plan.cases]
    designed_inputs = _check_designed(prepared, fasta, gene_annotation, hpo_obo, gnomad)
    cases_dir = output_dir / "cases"
    if cases_dir.exists() and any(cases_dir.iterdir()):
        raise BuildError(f"{output_dir.name}/cases already holds cases; choose an empty output folder")
    cases_dir.mkdir(parents=True, exist_ok=True)
    summaries = [build_case(p, template, defaults, plan.seed, cases_dir / p.case["case_id"]) for p in prepared]

    report = _report(plan, template, summaries)
    if designed_inputs:
        report = report.replace("\n## Background", "\n" + "\n".join(_designed_section(designed_inputs, summaries)) + "\n## Background", 1) \
            if "\n## Background" in report else report.rstrip("\n") + "\n\n" + "\n".join(_designed_section(designed_inputs, summaries))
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
        "defaults": {k: defaults[k] for k in BUILD_DEFAULTS},
        "cases": summaries,
    }
    if template.background is not None:
        data["background"] = {"source": template.background.get("Source"), "source_sha256": template.background.get("SourceSha256"),
                              "proband": template.proband, "proband_sex": SEX_WORD.get(template.background.get("proband_sex") or "", "unknown"),
                              "parents": "simulated by Mendelian transmission", "seed": template.background.get("Seed")}
    if fasta is not None:
        data["reference"] = {"name": fasta.path.name, "fai_sha256": cio.sha256_of(Path(str(fasta.path) + ".fai"))}
    if designed_inputs:
        data["designed"] = designed_inputs
    write_result_json(
        output_dir, SKILL_NAME, VERSION, summary, data,
        input_checksum=cio.sha256_of(plan.path),
        datasets=[Dataset("https://storage.googleapis.com", "deepvariant/case-study-testdata/GRCh38_PAR.bed", "2026-12-06")],
    )
    _reproducibility(output_dir, argv_record or ["--input", ReproPath(Path(plan_path).resolve()), "--output", ReproPath(output_dir, anchor="output_dir")])
    return {"summary": summary, "cases": summaries}


def _check_designed(prepared: list, fasta, gene_annotation: Path | None, hpo_obo: Path | None, gnomad: Path | None) -> dict | None:
    """For cases of origin "designed": the variant must lie in the named gene (GENCODE GTF), every
    HPO term must be current with its ontology name (hp.obo), and REF must have been checked
    against a reference. Fills Prepared.designed; raises BuildError listing every problem."""
    designed = [p for p in prepared if p.case.get("origin") == "designed"]
    if not designed:
        return None
    missing = [flag for flag, value in (("--gene-annotation", gene_annotation), ("--hpo-obo", hpo_obo)) if value is None]
    if missing:
        raise BuildError(f"designed cases ({', '.join(p.case['case_id'] for p in designed)}) need {' and '.join(missing)}")
    if fasta is None:
        raise BuildError("designed cases need a reference (--reference or the plan's reference_fasta): their REF must be checked against GRCh38")
    try:
        genes = des.read_genes(gene_annotation, ids={p.case["gene_id"] for p in designed if p.case["gene_id"].startswith("ENSG")},
                               symbols={p.case["gene_symbol"] for p in designed})
        onto = des.read_obo(hpo_obo)
    except des.DesignError as error:
        raise BuildError(str(error)) from error
    gtf_name = Path(gene_annotation).name
    problems = []
    for p in designed:
        cid = p.case["case_id"]
        keys = [v["variant_key"] for v in p.variants]
        gene_issues, gene = des.gene_problems(p.case["gene_id"], p.case["gene_symbol"], keys, genes)
        problems += [f"{cid}: {m}" for m in gene_issues + des.hpo_problems(p.features, onto)]
        if gene_issues:
            continue
        span = f"chr{gene.contig}:{gene.start}-{gene.end}"
        freqs = [{"variant_key": k, **(des.gnomad_af(gnomad, k) if gnomad else {"status": "not_checked", "af": None, "file": None})} for k in keys]
        hgnc = "" if p.case["gene_id"].startswith("ENSG") else f" The HGNC id {p.case['gene_id']} was not checked against the symbol."
        p.designed = {
            "gene": {"gene_id": gene.version_id, "name": gene.name, "span": span},
            "gnomad": freqs,
            "note": (f" Designed variant: chosen by the plan author, not a published variant; whether it would cause disease is not established."
                     f" It lies in {gene.name} {gene.version_id} ({span}) in {gtf_name}; HPO terms checked against hp.obo {onto.version}.{hgnc}"),
        }
    if problems:
        raise BuildError("designed cases do not pass their checks: " + "; ".join(problems))
    result = {"gene_annotation": {"name": gtf_name, "sha256": cio.sha256_of(Path(gene_annotation))},
              "hpo_obo": {"name": Path(hpo_obo).name, "version": onto.version, "sha256": cio.sha256_of(Path(hpo_obo))}}
    if gnomad:
        result["gnomad"] = {"folder": Path(gnomad).name}
    return result


def _designed_section(inputs: dict, summaries: list[dict]) -> list[str]:
    lines = ["## Designed variants", "",
             f"Chosen by the plan author in real genes; checked against {inputs['gene_annotation']['name']} (the variant lies in the gene) "
             f"and hp.obo {inputs['hpo_obo']['version']} (current terms, with their names or EXACT synonyms). They are not published variants, "
             "and nothing here says they would cause disease.", "",
             "| Case | Gene | Gene span | Variant | gnomAD AF |", "|---|---|---|---|---|"]
    for s in summaries:
        d = s.get("designed")
        if not d:
            continue
        for f in d["gnomad"]:
            af = "not checked" if f["status"] == "not_checked" else ("absent" if f["af"] is None else f"{f['af']:g}")
            lines.append(f"| {s['case_id']} | {d['gene']['name']} ({d['gene']['gene_id']}) | {d['gene']['span']} | {f['variant_key']} | {af} |")
    return lines + [""]


def _fasta(path: Path | None):
    if path is None:
        return None
    try:
        return refm.Fasta(path)
    except refm.ReferenceError as error:
        raise BuildError(str(error)) from error


def _background_section(template: Template, summaries: list[dict]) -> list[str]:
    if template.background is None:
        return []
    bsex = SEX_WORD.get(template.background.get("proband_sex") or "", "unknown")
    other = [s["case_id"] for s in summaries if s["proband_sex"] != bsex]
    lines = [
        "## Background",
        "",
        f"- Template made by `--make-background` from `{template.background.get('Source')}`: proband {template.proband} ({bsex}) with its own calls; "
        f"parents {template.father} and {template.mother} simulated by Mendelian transmission (seed {template.background.get('Seed')}), so the background "
        "holds no de novo and no parent-only variants.",
    ]
    if other:
        lines.append(f"- Cases whose proband is not {bsex}, on a {bsex} background (their chrX background calls are a {bsex}'s): {', '.join(other)}.")
    return lines + [""]


def _report(plan: Plan, template: Template, summaries: list[dict]) -> str:
    lines = [
        "# Synthetic case builder report",
        "",
        f"**Plan**: `{plan.path.name}` ({len(summaries)} cases)  ",
        f"**Template trio**: `{template.name}` (proband {template.proband}, father {template.father}, mother {template.mother}; {len(template.lines)} records)  ",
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
        *_background_section(template, summaries),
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


# ------------------------------------------------------ preparation modes


def make_background_run(single_vcf: Path, output_dir: Path, *, seed: int | None = None, config: Path | None = None, argv_record: list | None = None) -> dict:
    """--make-background: a template trio from a single-sample VCF (see scb_background)."""
    defaults = load_defaults(config)
    output_dir = Path(output_dir)
    run_seed = int(seed if seed is not None else defaults["seed"])
    try:
        summary = bgm.make_background(
            single_vcf, output_dir, seed=run_seed, par=defaults["par_x_bed_grch38"], male_x_style=defaults["male_x_style"],
            male_haploid_x_share=float(defaults["background_male_haploid_x_share"]), producer=f"{SKILL_NAME} {VERSION}",
        )
    except bgm.BackgroundError as error:
        raise BuildError(str(error)) from error
    dropped = ", ".join(f"{k} {v}" for k, v in summary["dropped"].items()) or "none"
    report = "\n".join([
        "# Synthetic case builder: background trio",
        "",
        f"**Source**: `{summary['source']}` (sha256 `{summary['source_sha256']}`), one sample, {summary['proband']}  ",
        f"**Sex read from non-PAR chrX calls**: {SEX_WORD[summary['proband_sex']]} ({summary['sex_evidence']['x_nonpar_haploid']} haploid, {summary['sex_evidence']['x_nonpar_diploid']} diploid passing calls)  ",
        f"**Seed**: {summary['seed']}  ",
        f"**Skill version**: {VERSION}",
        "",
        f"Kept {summary['records_kept']} of {summary['records_read']} records on {summary['contigs_kept'][0]} to {summary['contigs_kept'][-1]}. Dropped: {dropped}.",
        "",
        f"The proband's genotypes are the source sample's own calls, unphased. The parents ({summary['father']}, {summary['mother']}) are simulated: "
        "at each kept site one proband allele comes from each parent (a male proband's non-PAR chrX allele from the mother), chosen from a generator "
        "seeded by the run seed and the site; a parent's other allele is REF. The background therefore holds no de novo calls and no variant "
        "carried by a parent alone. It is not a real family.",
        "",
        f"Files: `{bgm.BACKGROUND_VCF}` and `{bgm.BACKGROUND_PED}` are a template trio for `--template-vcf` and `--template-ped`; `{bgm.BACKGROUND_JSON}` records the counts.",
        "",
        f"*{DISCLAIMER}*",
        "",
    ])
    (output_dir / "report.md").write_bytes(report.encode("utf-8"))
    keys = ("seed", "par_x_bed_grch38", "male_x_style", "background_male_haploid_x_share")
    write_result_json(output_dir, SKILL_NAME, VERSION, {"mode": "make-background", **{k: summary[k] for k in ("proband", "proband_sex", "records_read", "records_kept")}},
                      {"background": summary, "defaults": {k: defaults[k] for k in keys}}, input_checksum=summary["source_sha256"],
                      datasets=[Dataset("https://storage.googleapis.com", "deepvariant/case-study-testdata/GRCh38_PAR.bed", "2026-12-06")])
    _reproducibility(output_dir, argv_record or ["--make-background", "--input", ReproPath(Path(single_vcf).resolve()), "--output", ReproPath(output_dir, anchor="output_dir")])
    return summary


def select_real_run(store_root: Path, output_dir: Path, *, hpoa: Path, template_vcf: Path, template_ped: Path, reference: Path | None = None,
                    pubmed: Path | None = None, seed: int | None = None, config: Path | None = None, argv_record: list | None = None) -> dict:
    """--select-real: choose real published variants from a phenopacket-store release into a plan."""
    defaults = load_defaults(config)
    output_dir = Path(output_dir)
    run_seed = int(seed if seed is not None else defaults["seed"])
    for label, path in (("phenotype.hpoa", hpoa), ("template VCF", template_vcf), ("template PED", template_ped)):
        if path is None or not Path(path).is_file():
            raise BuildError(f"--select-real needs the {label} as a file; {Path(path).name if path else 'none'} given")
    fasta = _fasta(reference)
    pin = defaults["real_store_pin"]
    try:
        version, _ = store.read_hpoa_moi(hpoa, defaults["real_moi_terms"])
        if version != defaults["real_hpoa_version"]:
            raise BuildError(f"{Path(hpoa).name} is HPO annotation release {version}; the pinned release is {defaults['real_hpoa_version']}")
        picked, rows = store.select(
            store_root, hpoa=hpoa, moi_terms=defaults["real_moi_terms"], quotas=defaults["real_quotas"], seed=run_seed,
            min_observed=int(defaults["real_min_observed_terms"]), pin=pin, par=defaults["par_x_bed_grch38"], fasta=fasta, pubmed=pubmed,
        )
        counts = store.write_selection(
            output_dir, picked, rows, template_vcf=Path(template_vcf).resolve(), template_ped=Path(template_ped).resolve(),
            reference=Path(reference).resolve() if reference else None, seed=run_seed, about={"hpoa_version": version},
            producer=f"{SKILL_NAME} {VERSION}", pin=pin,
        )
    except (store.SelectionError, refm.ReferenceError) as error:
        raise BuildError(str(error)) from error
    lines = [
        "# Synthetic case builder: real-variant selection",
        "",
        f"**Store**: phenopacket-store {pin['release']} ({pin['url']}, commit `{pin['commit'][:12]}`, {pin['licence']}), {counts['n_records']} records read  ",
        f"**Inheritance modes**: HPO annotations {version}  ",
        f"**Reference check**: {fasta.path.name if fasta else 'none (REF not checked)'}  ",
        f"**Publication dates**: {Path(pubmed).name if pubmed else 'none given (source_paper left empty)'}  ",
        f"**Seed**: {run_seed}  ",
        f"**Skill version**: {VERSION}",
        "",
        "## Cases chosen",
        "",
        "| Case | Pattern | Gene | Variants | Allelic state | Disease | Mode | PMID | Record |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for item in picked:
        r = item["record"]
        lines.append(f"| {item['case_id']} | {item['pattern']} | {r['gene_symbol']} ({r['gene_id']}) | {', '.join(v['variant_key'] for v in r['variants'])} | "
                     f"{', '.join(v['allelic_state'] for v in r['variants'])} | {r['disease_id']} | {r['moi']} | {r['pmid']} | `{r['rel_path']}` |")
    lines += ["", "## Records left out", "", "| Status | Records |", "|---|---|"]
    lines += [f"| {k} | {v} |" for k, v in counts["statuses"].items()]
    lines += [
        "",
        "This table names the answers: keep it, and `real_plan.json`, away from the tool under test. The records are published patients, "
        "not patients of this project; each case plants the published gene, variant and HPO terms in a family whose genotypes the builder chooses.",
        "",
        f"*{DISCLAIMER}*",
        "",
    ]
    (output_dir / "report.md").write_bytes("\n".join(lines).encode("utf-8"))
    keys = ("seed", "par_x_bed_grch38", "real_store_pin", "real_hpoa_version", "real_moi_terms", "real_quotas", "real_min_observed_terms")
    inputs = {"hpoa": {"name": Path(hpoa).name, "sha256": cio.sha256_of(hpoa)}, "pubmed": {"name": Path(pubmed).name, "sha256": cio.sha256_of(pubmed)} if pubmed else None,
              "template_vcf": Path(template_vcf).name, "template_ped": Path(template_ped).name,
              "reference": {"name": fasta.path.name, "fai_sha256": cio.sha256_of(Path(str(fasta.path) + ".fai"))} if fasta else None}
    write_result_json(
        output_dir, SKILL_NAME, VERSION, {"mode": "select-real", **counts},
        {"cases": [{"case_id": i["case_id"], "pattern": i["pattern"], "gene_id": i["record"]["gene_id"], "gene_symbol": i["record"]["gene_symbol"],
                    "variant_keys": [v["variant_key"] for v in i["record"]["variants"]], "record": i["record"]["rel_path"], "pmid": i["record"]["pmid"],
                    "published": i["published"], "disease_id": i["record"]["disease_id"], "moi": i["record"]["moi"]} for i in picked],
         "inputs": inputs, "defaults": {k: defaults[k] for k in keys}},
        datasets=[Dataset("https://github.com", "monarch-initiative/phenopacket-store", pin["release"]),
                  Dataset("https://github.com", "obophenotype/human-phenotype-ontology/phenotype.hpoa", str(version))],
    )
    _reproducibility(output_dir, argv_record or ["--select-real", "--input", ReproPath(Path(store_root).resolve()), "--output", ReproPath(output_dir, anchor="output_dir")])
    return counts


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
    parser.add_argument("--reference", type=Path, default=None, help="GRCh38 FASTA with .fai: planted REF must match and keys be left-aligned (overrides the plan's reference_fasta); with --select-real, records that fail are left out")
    parser.add_argument("--make-background", action="store_true", help="make a template trio from a single-sample VCF (--input); parents simulated")
    parser.add_argument("--select-real", action="store_true", help="choose real published variants from a phenopacket-store release folder (--input) into a plan")
    parser.add_argument("--hpoa", type=Path, default=None, help="with --select-real: phenotype.hpoa of the pinned HPO release (inheritance modes)")
    parser.add_argument("--gene-annotation", type=Path, default=None, help="GENCODE GTF (gzip): a designed case's variant must lie in its gene")
    parser.add_argument("--hpo-obo", type=Path, default=None, help="hp.obo of the pinned HPO release: a designed case's terms must be current, with their names")
    parser.add_argument("--gnomad", type=Path, default=None, help="folder of gnomAD sites VCFs (bgzip + tabix, one per chromosome): AF of each designed variant, reported only")
    parser.add_argument("--pubmed", type=Path, default=None, help="with --select-real: NCBI E-utilities esummary JSON for the PMIDs (publication dates)")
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
        if args.make_background or args.select_real:
            if args.make_background and args.select_real:
                raise BuildError("give --make-background or --select-real, not both")
            if not args.input:
                raise BuildError("--make-background and --select-real need --input")
            mode = "--make-background" if args.make_background else "--select-real"
            record = [mode, "--input", ReproPath(Path(args.input).resolve())]
            for flag, value in (("--seed", args.seed), ("--config", args.config), ("--hpoa", args.hpoa), ("--pubmed", args.pubmed),
                                ("--template-vcf", args.template_vcf), ("--template-ped", args.template_ped), ("--reference", args.reference)):
                if value is not None and (args.select_real or flag in ("--seed", "--config")):
                    record += [flag, ReproPath(Path(value).resolve()) if isinstance(value, Path) else str(value)]
            record += ["--output", ReproPath(args.output, anchor="output_dir")]
            if args.make_background:
                summary = make_background_run(args.input, args.output, seed=args.seed, config=args.config, argv_record=record)
                print(f"background trio of {summary['proband']} ({SEX_WORD[summary['proband_sex']]}): {summary['records_kept']} of {summary['records_read']} records kept, in {args.output}")
            else:
                counts = select_real_run(args.input, args.output, hpoa=args.hpoa, template_vcf=args.template_vcf, template_ped=args.template_ped,
                                         reference=args.reference, pubmed=args.pubmed, seed=args.seed, config=args.config, argv_record=record)
                print(f"selected {counts['n_cases']} cases from {counts['n_records']} records into {Path(args.output) / 'real_plan.json'}")
            return 0
        plan = DEMO_PLAN if args.demo else args.input
        if plan is None:
            raise BuildError("give --input <plan.json> or --demo")
        record = ["--demo"] if args.demo else ["--input", ReproPath(Path(plan).resolve())]
        for flag, value in (("--seed", args.seed), ("--template-vcf", args.template_vcf), ("--template-ped", args.template_ped), ("--config", args.config), ("--reference", args.reference),
                            ("--gene-annotation", args.gene_annotation), ("--hpo-obo", args.hpo_obo), ("--gnomad", args.gnomad)):
            if value is not None:
                record += [flag, ReproPath(Path(value).resolve()) if isinstance(value, Path) else str(value)]
        record += ["--output", ReproPath(args.output, anchor="output_dir")]
        result = build(plan, args.output, seed=args.seed, template_vcf=args.template_vcf, template_ped=args.template_ped, config=args.config, reference=args.reference,
                       gene_annotation=args.gene_annotation, hpo_obo=args.hpo_obo, gnomad=args.gnomad, argv_record=record)
    except BuildError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    s = result["summary"]
    print(f"built {s['n_cases']} cases ({s['n_planted']} planted, {s['n_negative']} negative) with seed {s['seed']} in {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
