#!/usr/bin/env python3
"""gene-knowledge-lookup: structured, cited facts per gene from public databases.

Asks HGNC, IMPC, the Alliance of Genome Resources, Monarch, UniProt, GO, Reactome,
IntAct, MaveDB and gnomAD about each gene of a list, and writes ``gene_facts.json``
(contract gene-facts/1.0): every fact in the record's own words with its record,
release and retrieval date, and for every database what happened when it was asked.
Facts are leads, not evidence; nothing here is scored.

Only gene identifiers and HPO term identifiers leave the machine; protein changes are matched locally.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import re
import sys
from collections import Counter
from datetime import date
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
SKILL_NAME = "gene-knowledge-lookup"
VERSION = "0.1.1"
DEFAULTS_FILE = SKILL_DIR / "gkl_defaults.json"
DEMO_DIR = SKILL_DIR / "demo"
DISCLAIMER = (
    "ClawBio is a research and educational tool. It is not a medical device and does not "
    "provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
)

try:
    from clawbio.common.reproducibility import ReproCommand, ReproPath, write_checksums, write_environment_yml, write_portable_commands_sh
    from clawbio.common.report import Dataset, write_result_json
except ImportError:  # run from a checkout without the package installed
    sys.path.insert(0, str(SKILL_DIR.parents[1]))
    from clawbio.common.reproducibility import ReproCommand, ReproPath, write_checksums, write_environment_yml, write_portable_commands_sh
    from clawbio.common.report import Dataset, write_result_json


def _load_sibling(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


gc = _load_sibling("gkl_clients")
cio = _load_sibling("gkl_contract_io")


class InputError(Exception):
    """An input cannot be used; the run stops before asking any service."""


# ---------------------------------------------------------------------- inputs


def load_config(path: Path | None = None) -> dict:
    defaults = json.loads(DEFAULTS_FILE.read_text(encoding="utf-8"))
    config = {k: v["value"] for k, v in defaults.items() if not k.startswith("_")}
    if path:
        try:
            override = json.loads(Path(path).read_text(encoding="utf-8"))
        except (OSError, ValueError) as error:
            raise InputError(f"cannot read --config {Path(path).name}: {error}") from None
        unknown = sorted(set(override) - set(config))
        if unknown:
            raise InputError(f"--config names unknown settings: {', '.join(unknown)}")
        config.update(override)
    unknown_services = sorted(set(config["services"]) - set(gc.LOOKUPS))
    if unknown_services:
        raise InputError(f"unknown services in the configuration: {', '.join(unknown_services)}")
    return config


def _first_line(path: Path) -> str:
    with open(path, encoding="utf-8", newline="") as handle:
        return handle.readline().rstrip("\r\n")


def read_genes(path: Path) -> tuple[list[dict], str | None]:
    """Requests from candidates.tsv (candidates/1.0) or a plain list of genes.

    A plain list has one gene per line (symbol, HGNC identifier or Ensembl gene identifier),
    optionally followed by a protein change; '#' starts a comment."""
    path = Path(path)
    if not path.is_file():
        raise InputError(f"input {path.name} is not a file")
    if _first_line(path).startswith("#contract=candidates/"):
        schema = cio.load_schema("candidates")
        try:
            rows = cio.read_tsv(path, schema)
        except (cio.ContractError, ValueError) as error:
            raise InputError(f"{path.name} is not a candidates/1.0 file: {error}") from None
        problems = cio.validate_rows(rows, schema)
        if problems:
            raise InputError(f"{path.name} fails candidates/1.0: {'; '.join(problems[:5])}")
        cases = sorted({cio.case_key(r["case_id"]) for r in rows})
        if len(cases) > 1:
            raise InputError(f"{path.name} holds more than one case: {', '.join(c or '(none)' for c in cases)}")
        requests = [{"token": r["gene_id"], "gene_id": r["gene_id"], "gene_symbol": r["gene_symbol"], "ensembl_gene_id": r["ensembl_gene_id"], "variant_key": r["variant_key"], "hgvs_p": r["hgvs_p"], "from_candidates": True} for r in rows]
        return requests, (cases[0] or None) if cases else None
    requests = []
    for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        text = line.split("#", 1)[0].strip()
        if not text:
            continue
        parts = text.split()
        if len(parts) > 2:
            raise InputError(f"{path.name} line {number}: expected a gene and at most one protein change, got {len(parts)} fields")
        requests.append({"token": parts[0], "hgvs_p": parts[1] if len(parts) == 2 else None, "variant_key": None, "from_candidates": False})
    if not requests:
        raise InputError(f"{path.name} names no gene")
    return requests, None


_HPO_LIST = re.compile(r"^HP:[0-9]{7}(,HP:[0-9]{7})*$")


def read_hpo_ids(text: str | None) -> list[str]:
    """HPO term identifiers given on the command line, comma-separated."""
    if text is None:
        return []
    if not _HPO_LIST.match(text):
        raise InputError("--hpo-ids takes HPO identifiers separated by commas, each HP: and seven digits, e.g. HP:0001363,HP:0001159")
    return sorted(set(text.split(",")))


def read_hpo(arg: str | Path | None) -> list[str]:
    """The proband's observed HPO terms from hpo_terms.tsv (hpo-terms/1.0) or a Phenopacket."""
    if arg is None:
        return []
    path = Path(arg)
    if not path.is_file():
        raise InputError(f"--hpo {path.name} is not a file (give HPO identifiers with --hpo-ids)")
    if _first_line(path).startswith("#contract=hpo-terms/"):
        schema = cio.load_schema("hpo-terms")
        try:
            rows = cio.read_tsv(path, schema)
        except (cio.ContractError, ValueError) as error:
            raise InputError(f"{path.name} is not an hpo-terms/1.0 file: {error}") from None
        problems = cio.validate_rows(rows, schema)
        if problems:
            raise InputError(f"{path.name} fails hpo-terms/1.0: {'; '.join(problems[:5])}")
        return sorted({r["hpo_id"] for r in rows if r["subject"] == "proband" and r["status"] == "observed"})
    try:
        doc = cio.read_document(path)
    except (cio.ContractError, ValueError) as error:
        raise InputError(f"cannot read {path.name}: {error}") from None
    problems = cio.validate(doc, cio.load_schema("phenopacket"))
    if problems:
        raise InputError(f"{path.name} fails phenopacket/1.0: {'; '.join(problems[:5])}")
    return sorted({f["type"]["id"] for f in doc["phenotypicFeatures"] if not f.get("excluded")})


# ---------------------------------------------------------------------- genes


def build_genes(ctx, requests: list[dict]) -> tuple[list, list[dict]]:
    """Resolve each request through HGNC; merge requests for one gene; keep the unresolved apart."""
    genes: dict[str, gc.Gene] = {}
    unresolved = []
    for req in requests:
        token = req["token"]
        record, captured, error, absent = None, None, None, None
        try:
            record, captured = gc.resolve_gene(ctx, token)
        except gc.ResolveError as e:
            absent = str(e)
        except (gc.FetchError, gc.ParseError) as e:
            error = f"HGNC could not be asked: {e}"
        if req["from_candidates"]:
            gene_id, symbol = req["gene_id"], req["gene_symbol"]
        elif record:
            gene_id, symbol = record["hgnc_id"], record["symbol"]
        else:
            unresolved.append({"token": token, "reason": absent or error})
            continue
        gene = genes.get(gene_id)
        if gene is None:
            gene = gc.Gene(gene_id=gene_id, gene_symbol=symbol)
            if record:
                gene.hgnc_id = record["hgnc_id"]
                gene.ensembl_gene_id = req.get("ensembl_gene_id") or record["ensembl_gene_id"]
                gene.uniprot_ids = record["uniprot_ids"]
                gene.mgi_ids = record["mgd_id"]
                gene.hgnc_date = captured
            else:
                gene.hgnc_id = gene_id if gene_id.startswith("HGNC:") else None
                gene.ensembl_gene_id = req.get("ensembl_gene_id") or (gene_id if gene_id.startswith("ENSG") else None)
                gene.hgnc_error = error
                gene.hgnc_absent = absent
            genes[gene_id] = gene
        variant = (req.get("variant_key"), req.get("hgvs_p"))
        if variant != (None, None) and variant not in gene.variants:
            gene.variants.append(variant)
    ordered = sorted(genes.values(), key=lambda g: (g.gene_symbol, g.gene_id))
    for g in ordered:
        g.variants.sort(key=lambda v: (v[0] or "", v[1] or ""))
    return ordered, sorted(unresolved, key=lambda u: u["token"])


def _fact_sort_key(fact: dict) -> tuple:
    s = fact["source"]
    return (fact["category"], fact["species"] or "", s["database"], s["record_id"], fact["statement"], json.dumps(fact.get("data"), sort_keys=True, ensure_ascii=False), fact.get("variant_key") or "")


def lookup_gene(ctx, gene, config: dict) -> dict:
    lookups, facts = [], []
    for db in gc.LOOKUPS:
        if db not in config["services"]:
            lk = gc.not_queried(db, "switched off in the configuration (services)")
        else:
            try:
                lk = gc.LOOKUPS[db](ctx, gene)
            except (gc.FetchError, gc.ParseError, KeyError, TypeError, ValueError, AttributeError) as error:
                lk = gc.Lookup(db, "error", None, ctx.t.today, f"lookup failed: {type(error).__name__}: {error}")
        lookups.append(lk.as_dict())
        facts.extend(lk.facts)
    numbered = Counter()
    seen = set()
    unique = []
    for fact in sorted(facts, key=_fact_sort_key):
        key = _fact_sort_key(fact)
        if key in seen:
            continue
        seen.add(key)
        db = fact["source"]["database"].lower()
        numbered[db] += 1
        fact["fact_id"] = f"{gene.gene_id}.{db}.{numbered[db]}"
        unique.append(fact)
    return {"gene_id": gene.gene_id, "gene_symbol": gene.gene_symbol, "ensembl_gene_id": gene.ensembl_gene_id, "lookups": lookups, "facts": unique}


# ------------------------------------------------------------------------ run


def run(genes_input: Path, output_dir: Path, *, hpo: str | Path | None = None, hpo_ids: str | None = None, offline: Path | None = None, cache_dir: Path | None = None, config_path: Path | None = None, case_id: str | None = None, argv_record: list | None = None) -> dict:
    output_dir = Path(output_dir)
    if offline and cache_dir:
        raise InputError("give --offline or --cache-dir, not both")
    if offline and not Path(offline).is_dir():
        raise InputError(f"--offline {Path(offline).name} is not a folder of recorded responses")
    case_pattern = cio.load_schema("gene-facts")["properties"]["case_id"]["pattern"]
    if case_id is not None and not re.fullmatch(case_pattern, case_id):
        raise InputError(f"--case-id does not match the gene-facts/1.0 case_id pattern {case_pattern}")
    config = load_config(config_path)
    requests, file_case = read_genes(genes_input)
    if hpo is not None and hpo_ids is not None:
        raise InputError("give --hpo or --hpo-ids, not both")
    hpo_ids = read_hpo(hpo) if hpo is not None else read_hpo_ids(hpo_ids)
    if output_dir.exists() and (output_dir / "gene_facts.json").exists():
        raise InputError(f"{output_dir.name} already holds gene_facts.json; choose an empty output folder")
    transport = gc.Transport("replay" if offline else "live", replay_dir=offline, cache_dir=cache_dir, config=config)
    ctx = gc.Context(transport, config, hpo_ids)
    genes, unresolved = build_genes(ctx, requests)
    entries = [lookup_gene(ctx, g, config) for g in genes]
    captured = sorted({lk["retrieved"] for e in entries for lk in e["lookups"] if lk["retrieved"]})
    generated = captured[-1] if offline and captured else transport.today
    doc = {
        "contract": "gene-facts/1.0",
        "case_id": case_id if case_id is not None else file_case,
        "generated": generated,
        "genes": entries,
        "producer": {"skill": SKILL_NAME, "version": VERSION},
    }
    problems = cio.validate(doc, cio.load_schema("gene-facts"))
    if problems:
        raise RuntimeError(f"gene_facts.json would fail gene-facts/1.0: {problems[:5]}")
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "gene_facts.json").write_text(json.dumps(doc, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    releases = _releases(entries)
    (output_dir / "report.md").write_text(_report(doc, hpo_ids, unresolved, releases, Path(genes_input).name, offline is not None), encoding="utf-8")
    statuses = {db: dict(Counter(lk["status"] for e in entries for lk in e["lookups"] if lk["database"] == db)) for db in gc.LOOKUPS}
    summary = {
        "n_genes": len(entries),
        "n_facts": sum(len(e["facts"]) for e in entries),
        "n_unresolved": len(unresolved),
        "statuses": statuses,
        "mode": "offline replay" if offline else "live",
        "contract": "gene-facts/1.0",
    }
    data = {
        "input": Path(genes_input).name,
        "hpo_ids": hpo_ids,
        "unresolved": unresolved,
        "releases": releases,
        "genes": [{"gene_id": e["gene_id"], "gene_symbol": e["gene_symbol"], "lookups": {lk["database"]: lk["status"] for lk in e["lookups"]}, "facts_by_category": dict(Counter(f["category"] for f in e["facts"]))} for e in entries],
        "config": config,
    }
    datasets = [gc_dataset(db, rel) for db, rel in sorted(releases.items()) if rel["retrieved"]]
    write_result_json(output_dir, SKILL_NAME, VERSION, summary, data, input_checksum=cio.sha256_of(Path(genes_input)), datasets=datasets)
    _reproducibility(output_dir, argv_record or ["--input", ReproPath(Path(genes_input).resolve()), "--output", ReproPath(output_dir, anchor="output_dir")])
    return {"summary": summary, "document": doc, "unresolved": unresolved, "used_keys": sorted(transport.used)}


def gc_dataset(db: str, rel: dict):
    return Dataset(gc.NAMESPACES[db], f"{db} ({config_doc(db)})", rel["release"] or rel["retrieved"])


def config_doc(db: str) -> str:
    return {
        "HGNC": "REST fetch",
        "IMPC": "Solr genotype-phenotype and experiment cores",
        "Alliance": "API orthologs and phenotypes",
        "Monarch": "v3 association and semsim multicompare",
        "UniProt": "UniProtKB REST entry",
        "GO": "GO API bioentity function",
        "Reactome": "ContentService mapping",
        "IntAct": "PSICQUIC MITAB 2.7",
        "MaveDB": "API genes and score-set variants",
        "gnomAD": "GraphQL gene constraint",
    }[db]


def _releases(entries: list[dict]) -> dict:
    out = {}
    for db in gc.LOOKUPS:
        rel = sorted({lk["release"] for e in entries for lk in e["lookups"] if lk["database"] == db and lk["release"]})
        dates = sorted({lk["retrieved"] for e in entries for lk in e["lookups"] if lk["database"] == db and lk["retrieved"]})
        out[db] = {"release": "; ".join(rel) or None, "retrieved": dates[-1] if dates else None}
    return out


def _report(doc: dict, hpo_ids: list[str], unresolved: list[dict], releases: dict, input_name: str, offline: bool) -> str:
    dbs = list(gc.LOOKUPS)
    lines = [
        "# Gene knowledge lookup",
        "",
        f"**Input**: `{input_name}` ({len(doc['genes'])} genes)  ",
        f"**Patient HPO terms matched**: {', '.join(hpo_ids) or 'none given'}  ",
        f"**Case**: {doc['case_id'] or 'none'}  ",
        f"**Mode**: {'offline replay of recorded responses' if offline else 'live queries'}  ",
        f"**Skill version**: {VERSION}; contract `gene-facts/1.0`",
        "",
        "## What each database said",
        "",
        "`found` and `not_found` are answers. `not_queried` (no input for the query) and `error` (the query failed) are not: neither means the gene has no such fact.",
        "",
        "| Gene | " + " | ".join(dbs) + " |",
        "|---|" + "---|" * len(dbs),
    ]
    for g in doc["genes"]:
        st = {lk["database"]: lk["status"] for lk in g["lookups"]}
        lines.append(f"| {g['gene_symbol']} ({g['gene_id']}) | " + " | ".join(st.get(d, "") for d in dbs) + " |")
    lines += ["", "## Facts per gene", ""]
    for g in doc["genes"]:
        counts = Counter(f["category"] for f in g["facts"])
        lines.append(f"### {g['gene_symbol']} ({g['gene_id']})")
        lines.append("")
        lines.append(", ".join(f"{k} {v}" for k, v in sorted(counts.items())) or "no facts")
        lines.append("")
        for f in g["facts"]:
            if f["category"] in {"model_viability", "variant_assay", "phenotype_match"}:
                extra = ""
                if f["category"] == "variant_assay":
                    extra = f" score {f['data']['score']} for {f['data']['protein_change']} ({f['data']['score_set_urn']}; score direction is the score set's own)"
                if f["category"] == "phenotype_match":
                    extra = f" for {f['hpo_ids'][0]} in {f['data']['orthologue_label']} ({f['species']}), {f['data']['metric']} {round(f['data']['score'], 2)}"
                lines.append(f"- {f['category']}: \"{f['statement']}\"{extra} [{f['source']['database']} {f['source']['record_id']}]")
        for lk in g["lookups"]:
            if lk["status"] in {"error", "not_queried"}:
                lines.append(f"- {lk['database']} {lk['status']}: {lk['detail']}")
        lines.append("")
    if unresolved:
        lines += ["## Genes not resolved", "", "| Input | Reason |", "|---|---|"]
        lines += [f"| {u['token']} | {u['reason']} |" for u in unresolved]
        lines.append("")
    lines += ["## Releases and retrieval dates", "", "| Database | Release | Retrieved |", "|---|---|---|"]
    for db in dbs:
        r = releases[db]
        lines.append(f"| {db} | {r['release'] or 'not stated by the service'} | {r['retrieved'] or 'not queried'} |")
    lines += [
        "",
        "## How to read this",
        "",
        "- Facts are leads, not evidence. Each statement is the record's own text; check the record before citing it.",
        "- gnomAD constraint is context only and is not scored.",
        "- IMPC `not_found` means IMPC holds no call for the gene, not that the knockout mouse is normal.",
        "- Monarch matches are the best match of each patient term among an orthologue's phenotypes, whatever its strength.",
        "",
        f"*{DISCLAIMER}*",
        "",
    ]
    return "\n".join(lines)


def _reproducibility(output_dir: Path, args: list) -> None:
    write_portable_commands_sh(
        output_dir,
        ReproCommand(script_path=Path("skills") / SKILL_NAME / "gene_knowledge_lookup.py", args=args, comment=f"{SKILL_NAME} {VERSION}"),
        repo_root=SKILL_DIR.parents[1],
    )
    write_environment_yml(output_dir, f"clawbio-{SKILL_NAME}", ["jsonschema>=4.26.0"])
    files = sorted(p for p in output_dir.rglob("*") if p.is_file() and p.name != "checksums.sha256")
    write_checksums(files, output_dir, anchor=output_dir)


# ------------------------------------------------------------------------ CLI


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Look up structured facts per gene in IMPC, Alliance, Monarch, UniProt, GO, Reactome, IntAct, MaveDB and gnomAD.")
    p.add_argument("--input", type=Path, help="candidates.tsv (candidates/1.0) or a text file with one gene per line, optionally followed by a protein change")
    p.add_argument("--output", type=Path, help="output folder")
    p.add_argument("--demo", action="store_true", help="replay the bundled recorded responses for three genes (no network)")
    p.add_argument("--hpo", default=None, help="patient HPO terms from hpo_terms.tsv (hpo-terms/1.0) or a phenopacket JSON")
    p.add_argument("--hpo-ids", default=None, help="patient HPO terms as identifiers separated by commas, e.g. HP:0001363,HP:0001159")
    p.add_argument("--offline", type=Path, default=None, help="folder of recorded responses to replay; no network")
    p.add_argument("--cache-dir", type=Path, default=None, help="folder that keeps every live answer with its capture date and reuses it")
    p.add_argument("--config", type=Path, default=None, help="JSON file of {name: value} overriding gkl_defaults.json")
    p.add_argument("--case-id", default=None, help="case identifier written to gene_facts.json")
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if not args.output:
        print("error: --output is required", file=sys.stderr)
        return 2
    if args.demo:
        genes_input, hpo, offline = DEMO_DIR / "demo_candidates.tsv", str(DEMO_DIR / "demo_hpo_terms.tsv"), DEMO_DIR / "recorded"
        record = ["--demo"]
    else:
        if not args.input:
            print("error: give --input <genes> or --demo", file=sys.stderr)
            return 2
        genes_input, hpo, offline = args.input, args.hpo, args.offline
        record = ["--input", ReproPath(Path(args.input).resolve())]
        if args.hpo:
            record += ["--hpo", ReproPath(Path(args.hpo).resolve())]
        if args.hpo_ids:
            record += ["--hpo-ids", args.hpo_ids]
        if args.offline:
            record += ["--offline", ReproPath(Path(args.offline).resolve())]
    if args.cache_dir:
        record += ["--cache-dir", ReproPath(Path(args.cache_dir).resolve())]
    if args.config:
        record += ["--config", ReproPath(Path(args.config).resolve())]
    if args.case_id:
        record += ["--case-id", args.case_id]
    record += ["--output", ReproPath(args.output, anchor="output_dir")]
    try:
        result = run(genes_input, args.output, hpo=hpo, hpo_ids=None if args.demo else args.hpo_ids, offline=offline, cache_dir=args.cache_dir, config_path=args.config, case_id=args.case_id, argv_record=record)
    except InputError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    s = result["summary"]
    print(f"looked up {s['n_genes']} genes ({s['n_facts']} facts, {s['n_unresolved']} unresolved) in {args.output}")
    for u in result["unresolved"]:
        print(f"unresolved: {u['token']}: {u['reason']}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
