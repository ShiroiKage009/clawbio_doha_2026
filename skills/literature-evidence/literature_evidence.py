#!/usr/bin/env python3
"""literature-evidence: published and prior-knowledge evidence for candidate genes.

Two steps, both code. Retrieval asks LitVar2, PubTator3, Europe PMC and ClinVar for every
candidate and writes ``retrieval_bundle.json``: what was asked, what answered, and the
text of every document that may be quoted. Grading takes the claims an agent wrote after
reading that bundle, checks each quote against the fetched text, applies the rules of
PLAN.md 7.2 and writes ``evidence.jsonl`` (evidence-row/1.0). Reading is not done here:
without a claims file the run stops after retrieval and every line whose documents were
not read is "not assessable".

    python literature_evidence.py --input candidates.tsv --hpo-terms hpo_terms.tsv --output out/
    python literature_evidence.py --input candidates.tsv --bundle out/retrieval_bundle.json --claims claims.json --output graded/
    python literature_evidence.py --demo --output demo_out/
"""

from __future__ import annotations

import argparse
import csv
import datetime
import importlib.util
import json
import re
import sys
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
SKILL_NAME = "literature-evidence"
SCHEMA_DIR = SKILL_DIR / "schemas"
DEFAULTS_FILE = SKILL_DIR / "litev_defaults.json"
DEMO_DIR = SKILL_DIR / "demo"
RECORDED_DIR = SKILL_DIR / "recorded"
DISCLAIMER = (
    "ClawBio is a research and educational tool. It is not a medical device and does not "
    "provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
)
SERVICES = {
    "europepmc": ("https://www.ebi.ac.uk", "europepmc/webservices/rest"),
    "pubtator3": ("https://www.ncbi.nlm.nih.gov", "research/pubtator3-api"),
    "litvar2": ("https://www.ncbi.nlm.nih.gov", "research/litvar2-api"),
    "clinvar": ("https://eutils.ncbi.nlm.nih.gov", "entrez/eutils db=clinvar"),
}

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


cio = _load_sibling("litev_contract_io")
clients = _load_sibling("litev_clients")
retrieval = _load_sibling("litev_retrieval")
grading = _load_sibling("litev_grading")
VERSION = skill_version(__file__)


class InputError(Exception):
    """An input or a setting the skill refuses; the message says which."""


def load_defaults(config: Path | None, extra: Path | None = None) -> tuple[dict, dict]:
    """The values of litev_defaults.json with --config over them, and each value's source."""
    raw = json.loads(DEFAULTS_FILE.read_text(encoding="utf-8"))
    values = {name: entry["value"] for name, entry in raw.items() if not name.startswith("_")}
    sources = {name: entry["source"] for name, entry in raw.items() if not name.startswith("_")}
    for path, label in ((extra, "the demo's settings file"), (config, "--config")):
        if path is None:
            continue
        try:
            override = json.loads(Path(path).read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as error:
            raise InputError(f"cannot read {label} {Path(path).name}: {error}") from error
        unknown = sorted(set(override) - set(values))
        if unknown:
            raise InputError(f"{label} names unknown settings: {unknown}")
        for name, value in override.items():
            if value != values[name]:
                sources[name] = f"overridden by {label} ({Path(path).name}); no source given"
            values[name] = value
    return values, sources


# -------------------------------------------------------------------- inputs


def _read_contract_tsv(path: Path, name: str) -> list[dict]:
    schema = cio.load_schema(name, SCHEMA_DIR)
    try:
        rows = cio.read_tsv(path, schema)
    except (OSError, cio.ContractError) as error:
        raise InputError(f"{path.name} is not a readable {schema['x-contract']} file: {error}") from error
    problems = cio.validate_rows(rows, schema)
    if problems:
        raise InputError(f"{path.name} is not valid {schema['x-contract']}: " + "; ".join(problems[:5]))
    return rows


def _read_json(path: Path, name: str | None, what: str):
    try:
        doc = cio.read_document(path)
    except (OSError, ValueError) as error:
        raise InputError(f"cannot read {what} {path.name}: {error}") from error
    if name:
        schema = cio.load_schema(name, SCHEMA_DIR)
        problems = cio.validate(doc, schema)
        if problems:
            raise InputError(f"{path.name} is not valid {schema['x-contract']}: " + "; ".join(problems[:5]))
    return doc


def _check_cutoff(text: str | None) -> str | None:
    if text is None:
        return None
    if not re.fullmatch(r"[0-9]{4}(-[0-9]{2}(-[0-9]{2})?)?", text):
        raise InputError(f"--cutoff must be YYYY, YYYY-MM or YYYY-MM-DD, not {text!r}")
    try:
        cio.date_floor(text)
    except ValueError as error:
        raise InputError(f"--cutoff is not a date: {error}") from error
    return text


def _file_record(path: Path | None) -> dict | None:
    return {"file": path.name, "sha256": cio.sha256_of(path)} if path else None


# -------------------------------------------------------------------- outputs


def _write_tsv(path: Path, header: list[str], rows: list[list]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        for row in rows:
            writer.writerow(["" if cell is None else re.sub(r"[\t\r\n]+", " ", str(cell)) for cell in row])


def _slug(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", text)


def _is_review(doc: dict, cfg: dict) -> bool:
    reviews = {t.casefold() for t in cfg["review_pub_types"]}
    return any(t.casefold() in reviews for t in doc.get("pub_types") or [])


def _write_reading(bundle: dict, folder: Path, cfg: dict) -> list[str]:
    """One plain-text file per candidate with everything the reader needs: the patient's
    observed terms, the variants and their names, and every document with its key and
    passages. The text is the bundle's, so a quote copied from here is found by the check.
    Excluded terms are not in the bundle and not here: the reader never sees them
    (PLAN.md 5.2: no downstream skill may score an excluded term against a gene).

    Thirty publications ran to 0.4-1.2 MB of text in real runs (VALIDATION.md), more than
    one reader holds at once. So the file starts with a list of the documents, each with
    its size and first line, and a passage that names the gene or a searched variant name
    carries ``*`` in its label. The marks help the reader plan; they decide nothing."""
    folder.mkdir(parents=True, exist_ok=True)
    names = []
    for cand in bundle["candidates"]:
        out = [f"# {cand['gene_symbol']} ({cand['gene_id']}), mode {cand['moi']}, case {cand['case_id'] or '-'}", "",
               "Observed HPO terms of the patient: " + ("; ".join(f"{t['hpo_id']} {t['hpo_label']}" for t in bundle["hpo_terms"]["observed"]) or "none given"), ""]
        for variant in cand["variants"]:
            searched = [*variant["names"], *variant["search_aliases"]]
            out.append(f"Variant {variant['variant_key']}: {variant['hgvs_c'] or '-'} {variant['hgvs_p'] or '-'} {variant['rs_id'] or '-'}; "
                       f"coding change (a same_variant quote must spell it): {', '.join(n for n in variant['coding_names'] if n.startswith('c.')) or 'none known'}; "
                       f"names searched: {', '.join(searched) or 'none (not searchable)'}; "
                       f"ClinVar: {variant['clinvar']['status']}{' Variation ' + variant['clinvar']['variation_id'] if variant['clinvar'].get('variation_id') else ''}")
        if not cand["variants"]:
            out.append("The candidate names no variant.")
        if cand["failed_services"]:
            out.append(f"Services that did not answer: {', '.join(cand['failed_services'])}")
        for lookup in cand["lookups"]:
            if lookup["status"] == "not_queried":
                out.append(f"Search not asked: {lookup['service']} {lookup['purpose']}{' for ' + lookup['variant_key'] if lookup.get('variant_key') else ''} ({lookup['detail']})")
        n_leads = len(cand["fetch_order"])
        out.append(f"Leads found by the searches: {n_leads}; fetched below: {len([k for k in cand['documents'] if k.startswith('pmid:')])}; not fetched (at most "
                   f"{bundle['max_documents_per_candidate']} per candidate): {cand['leads_not_fetched']}; left out (after the cutoff, excluded or without text): {cand['leads_left_out']}")
        out.append("")
        symbol = re.compile(r"(?<![A-Za-z0-9])" + re.escape(cand["gene_symbol"]) + r"(?![A-Za-z0-9])", re.IGNORECASE)
        spellings = sorted({name for variant in cand["variants"] for name in [*variant["names"], *variant["search_aliases"]]})
        blocks, listing = [], []
        first_line = len(out) + 3 + len(cand["documents"]) + 1
        for key in cand["documents"]:
            doc = bundle["documents"][key]
            block = [f"## document {key}",
                     f"title: {doc.get('title') or '-'} | published: {doc.get('published') or 'unknown'} | type: {'; '.join(doc.get('pub_types') or []) or '-'}"
                     f"{' (a review: see restates_published in the procedure)' if _is_review(doc, cfg) else ''} | text: {doc.get('access')} | found by: {', '.join(doc.get('found_by') or []) or '-'}"]
            naming = 0
            for passage in doc["passages"]:
                named = bool(symbol.search(passage["text"])) or clients.mentions(passage["text"], spellings)
                naming += named
                block.append(f"[{passage['section']} {passage['n']}{' *' if named else ''}] {passage['text']}")
            block.append("")
            listing.append(f"{key} | {doc.get('access')} | {len(doc['passages'])} | {sum(len(p['text']) for p in doc['passages'])} | {naming} | {first_line}")
            first_line += len(block)
            blocks.extend(block)
        out += ["## documents", "key | text | passages | characters | passages naming the gene or a searched variant name (marked *) | first line", *listing, "", *blocks]
        name = f"{_slug(cand['case_id'] or 'nocase')}__{_slug(cand['gene_symbol'])}__{cand['moi']}.txt"
        (folder / name).write_text("\n".join(out) + "\n", encoding="utf-8")
        names.append(name)
    return names


def _short(text: str, n: int = 160) -> str:
    text = " ".join(str(text).split())
    return text if len(text) <= n else text[: n - 1] + "…"


def _cell(text) -> str:
    return _short(text, 400).replace("|", "\\|")


def _report(bundle: dict, result: dict, claims: dict | None, cfg: dict, sources: dict, inputs: dict, similar: dict, overridden: list[str]) -> str:
    rows, decisions = result["rows"], result["decisions"]
    counted = [r for r in rows if r["value"] != 0]
    out = ["# Literature evidence", "",
           f"literature-evidence {VERSION}. Candidates: {inputs['candidates']}. HPO terms: {inputs['hpo_terms'] or 'none given'}. Gene facts: {inputs['gene_facts'] or 'none given'}. "
           f"Retrieved {bundle['retrieved']}. Literature cutoff: {bundle['cutoff'] or 'none'}. Excluded sources: {', '.join(bundle['excluded_sources']) or 'none'}.", ""]
    if claims is None:
        out += ["**No claims file was given: the retrieved documents were not read.** Lines with documents are *not assessable*, which is not a negative result. "
                "Follow the agent procedure in SKILL.md on `retrieval_bundle.json`, then run again with `--bundle` and `--claims`.", ""]
    else:
        n = {o: sum(1 for d in decisions if d["outcome"] == o) for o in ("counted", "zero", "not_assessable", "duplicate")}
        out += [f"Claims read by {claims['producer']['model']} at effort {claims['producer']['effort']}: {len(decisions)} claims, {n['counted']} counted, {n['zero']} scored zero by the checks, "
                f"{n['not_assessable']} not assessable, {n['duplicate']} merged as the same item.", ""]
    out += ["## Evidence by candidate", ""]
    for cand in bundle["candidates"]:
        mine = [r for r in rows if (r["gene_id"], r["moi"], r["case_id"]) == (cand["gene_id"], cand["moi"], cand["case_id"])]
        out += [f"### {cand['gene_symbol']} ({cand['moi']})", "",
                f"Variants: {', '.join(v['variant_key'] for v in cand['variants']) or 'none'}. Documents retrieved: {len([k for k in cand['documents'] if not k.startswith('clinvar:')])}. "
                f"Leads found: {len(cand['fetch_order'])}; not fetched under the limit of {bundle['max_documents_per_candidate']} publications: {cand['leads_not_fetched']}; "
                f"left out (after the cutoff, excluded or without text): {cand['leads_left_out']}. "
                f"Services that failed: {', '.join(cand['failed_services']) or 'none'}. "
                f"Searches not asked: {'; '.join(sorted({l['service'] + ' ' + l['purpose'] for l in cand['lookups'] if l['status'] == 'not_queried'})) or 'none'}.", "",
                "| Line | Result | Tier | Value | Basis | Source | Published | Quote or reason |", "|---|---|---|---|---|---|---|---|"]
        for row in mine:
            if not row["assessable"]:
                state, text = "not assessable", row["not_assessable_reason"]
            elif row["value"] != 0:
                state, text = ("for" if row["value"] > 0 else "against"), "; ".join(f"\"{_short(s['quote'])}\"" for s in row["sources"])
            elif row["basis"] == ["clinvar_assertion"]:
                state, text = "label, never counted", row["rationale"]
            elif row["sources"]:
                state, text = "scored zero", row["rationale"]
            else:
                state, text = "nothing found", row["rationale"]
            source = "; ".join(f"{s['type']}:{s['id']}" for s in row["sources"]) or "-"
            published = "; ".join(s["published"] or "unknown" for s in row["sources"]) or "-"
            out.append(f"| {row['line']} | {state} | {row['tier'] or '-'} | {row['value']} | {', '.join(row['basis']) or '-'} | {source} | {published} | {_cell(text)} |")
        out.append("")
    out += ["## Searches", "", "| Candidate | Service | Purpose | Status | Hits | Query |", "|---|---|---|---|---|---|"]
    for cand in bundle["candidates"]:
        for lookup in cand["lookups"]:
            out.append(f"| {cand['gene_symbol']} | {lookup['service']} | {lookup['purpose']} | {lookup['status']} | {'' if lookup['n_hits'] is None else lookup['n_hits']} | {_cell(lookup['query'] or lookup['detail'] or '')} |")
    out.append("")
    if similar:
        out += ["## ClinVar status of similar variants", "", "| Similar variant | Status | ClinVar Variation IDs |", "|---|---|---|"]
        out += [f"| {key.replace('|', ' ')} | {value['status']} | {', '.join(value['variation_ids']) or '-'} |" for key, value in sorted(similar.items())]
        out.append("")
    out += ["## How a claim is graded", "",
            "A claim counts only when every source is a document of the candidate in the bundle and its quote is found character for character in that document's fetched text. "
            "The tier is the lower of the proposed tier and the cap below; a claim that fails a check is written with value 0 and the reason. "
            "A same-variant claim needs a quote that spells the coding change (c. notation) of the candidate's allele, with the gene named in the passage the quote stands in. "
            "The change must stand whole in that passage: a quote that holds it only as part of a longer position or allele (100A>G out of c.2100A>G or c.88+100A>G) shows another variant. "
            "A claim without a share scores zero. Claims the reader files under one item are one row with all their sources; different items are different rows.", "",
            "| Line | Kind | Cap for one item |", "|---|---|---|"]
    for line, caps in cfg["row_caps_for"].items():
        out += [f"| {line} | {kind} | {cap} |" for kind, cap in caps.items()]
    out += ["", f"Cap against: {json.dumps(cfg['row_cap_against'])} (every other line: none). Source: {sources['row_caps_for']}", "",
            f"A model row is moderate only with at least {cfg['model_full_match_min_features']} matched features of the patient or a rescue experiment; otherwise {cfg['model_partial_cap']}. "
            "The ClinVar label is recorded with value 0 and never counted. No point value of any published scoring scheme is used: tiers are ordered names, and the integrator gives them weights. "
            "Of several claims about one item, the one whose row would add most by the plan's tier table (PLAN.md 7.1: ln of the tier's odds times the value) gives the row its tier and value.", "",
            "## Limits of this run", "",
            "- The quote check shows that the words are in the source. It cannot show that the source means what the claim says; the rationale and the quote are there to be read.",
            "- Which claims are one family or one model (the item), whether a published patient is unrelated to this patient, which features a text reports and the date of a report a review restates "
            "are the reader's statements. No code checks them. That the documents were read is the reader's statement as well: a line counts as read when the claims file lists it.",
            "- A paper that writes the variant only by its protein change, an rsID or an older numbering gives no same-variant row, also when it is the report of this very variant.",
            "- Only the given gene symbol is searched in Europe PMC; PubTator3 is asked for the gene as an entity. Preprints are not searched.",
            "- LitVar2 files publications under an rsID, which can cover several alleles; its lists are leads. The names taken from the exact ClinVar record are search names and never evidence.",
            "- ClinVar is read as it is on the day of the run, also under a literature cutoff: the record of the allele when the bundle is made, the status of a similar variant when the claims are graded, "
            "which can be a later day. A source without a date is left out under a cutoff.",
            f"- At most {bundle['max_documents_per_candidate']} publications are fetched per candidate; \"nothing found\" speaks for those documents only, and each such row says how many leads were not fetched.",
            "- The patient's excluded HPO terms are not sent to any service, are not in the bundle and are not shown to the reader; they raise, lower or remove no row.", ""]
    priors = sorted(name for name, source in sources.items() if "project prior" in source)
    out += ["## Settings without a published source (project priors)", "", ", ".join(f"`{p}`" for p in priors) + ". Each is explained in `litev_defaults.json`.", ""]
    if overridden:
        out += ["Settings overridden for this run: " + ", ".join(f"`{name}` = {json.dumps(cfg[name])}" for name in overridden) + ".", ""]
    out += ["---", "", f"*{DISCLAIMER}*", ""]
    return "\n".join(out)


def _reproducibility(output_dir: Path, args: list) -> None:
    write_portable_commands_sh(output_dir, ReproCommand(script_path=Path("skills") / SKILL_NAME / "literature_evidence.py", args=args, comment=f"{SKILL_NAME} {VERSION}"), repo_root=SKILL_DIR.parents[1])
    write_environment_yml(output_dir, f"clawbio-{SKILL_NAME}", ["jsonschema>=4.26.0"])
    files = sorted(p for p in output_dir.rglob("*") if p.is_file() and p.name != "checksums.sha256")
    write_checksums(files, output_dir, anchor=output_dir)


# ----------------------------------------------------------------------- run


def run(output_dir: Path, candidates: Path, *, hpo_terms: Path | None = None, phenopacket: Path | None = None, gene_facts: Path | None = None, bundle_path: Path | None = None,
        claims_path: Path | None = None, cutoff: str | None = None, excluded: list[str] | None = None, replay_dir: Path | None = None, cache_dir: Path | None = None,
        config: Path | None = None, demo_config: Path | None = None, retrieved: str | None = None, argv_record: list | None = None) -> dict:
    cfg, sources = load_defaults(config, demo_config)
    overridden = sorted(name for name, source in sources.items() if source.startswith("overridden"))
    candidate_rows = _read_contract_tsv(candidates, "candidates")
    if not candidate_rows:
        raise InputError(f"{candidates.name} holds no candidate")
    cutoff = _check_cutoff(cutoff)
    date = retrieved or datetime.date.today().isoformat()
    transport = clients.Transport("replay" if replay_dir else "live", replay_dir=replay_dir, cache_dir=cache_dir, config=cfg, today=date)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    bundle_file = output_dir / "retrieval_bundle.json"
    inputs = {"candidates": candidates.name, "hpo_terms": None, "gene_facts": None}

    if bundle_path is not None:
        if any(x is not None for x in (hpo_terms, phenopacket, gene_facts, cutoff)) or excluded:
            raise InputError("--bundle already holds the terms, facts, cutoff and exclusions it was retrieved with; give them at retrieval, not with --bundle")
        bundle = _read_json(bundle_path, None, "--bundle")
        if not isinstance(bundle, dict) or bundle.get("bundle_version") != retrieval.BUNDLE_VERSION:
            raise InputError(f"{bundle_path.name} is not a retrieval bundle of this skill (bundle_version {retrieval.BUNDLE_VERSION})")
        if bundle["inputs"]["candidates"]["sha256"] != cio.sha256_of(candidates):
            raise InputError(f"{bundle_path.name} was retrieved for another candidates file than {candidates.name}")
        bundle_bytes = bundle_path.read_bytes()
        inputs.update(hpo_terms=(bundle["inputs"].get("hpo_terms") or {}).get("file"), gene_facts=(bundle["inputs"].get("gene_facts") or {}).get("file"))
    else:
        if hpo_terms is not None and phenopacket is not None:
            raise InputError("give --hpo-terms or --phenopacket, not both")
        if hpo_terms is not None:
            terms = retrieval.proband_terms(_read_contract_tsv(hpo_terms, "hpo-terms"))
        elif phenopacket is not None:
            terms = retrieval.terms_of_phenopacket(_read_json(phenopacket, "phenopacket", "--phenopacket"))
        else:
            terms = {"observed": [], "excluded": []}
        facts = _read_json(gene_facts, "gene-facts", "--gene-facts") if gene_facts else None
        terms_file = hpo_terms or phenopacket
        inputs.update(hpo_terms=terms_file.name if terms_file else None, gene_facts=gene_facts.name if gene_facts else None)
        try:
            bundle = retrieval.retrieve(candidate_rows, terms, facts, transport, cfg, retrieved=date, cutoff=cutoff, excluded=excluded,
                                        inputs={"candidates": _file_record(candidates), "hpo_terms": _file_record(terms_file), "gene_facts": _file_record(gene_facts)})
        except ValueError as error:
            raise InputError(f"a setting is refused: {error}") from error
        bundle_bytes = (json.dumps(bundle, indent=1, ensure_ascii=False, sort_keys=True) + "\n").encode("utf-8")
    bundle_file.write_bytes(bundle_bytes)
    bundle_sha = cio.sha256_of(bundle_file)

    claims = _read_json(claims_path, None, "--claims") if claims_path else None
    similar = {}
    if isinstance(claims, dict):
        for variant in grading.similar_variants_of(claims):
            status = retrieval.clinvar_status(transport, cfg, variant["gene_symbol"], variant.get("hgvs_p"), variant.get("hgvs_c"))
            similar[grading.similar_key(variant)] = {"status": status["status"], "variation_ids": status["variation_ids"], "detail": status["detail"]}
    try:
        result = grading.grade(bundle, claims, cfg, bundle_sha256=bundle_sha, similar_status=similar, skill_version=VERSION, schema_dir=SCHEMA_DIR)
    except grading.ClaimsError as error:
        raise InputError("the claims file is refused, nothing was graded:\n  - " + "\n  - ".join(error.problems)) from error
    rows, decisions = result["rows"], result["decisions"]

    cio.write_jsonl(rows, output_dir / "evidence.jsonl")
    _write_tsv(output_dir / "tables" / "claims.tsv", ["claim_id", "gene_symbol", "line", "item", "outcome", "proposed_tier", "tier", "value", "duplicate_of", "evidence_id", "reasons"],
               [[d["claim_id"], d["gene_symbol"], d["line"], d["item"], d["outcome"], d["proposed_tier"], d["tier"], d["value"], d["duplicate_of"], d["evidence_id"], " | ".join(d["reasons"])] for d in decisions])
    _write_tsv(output_dir / "tables" / "lookups.tsv", ["case_id", "gene_symbol", "moi", "service", "purpose", "variant_key", "status", "n_hits", "query", "detail"],
               [[c["case_id"], c["gene_symbol"], c["moi"], l["service"], l["purpose"], l.get("variant_key"), l["status"], l["n_hits"], l["query"], l["detail"]] for c in bundle["candidates"] for l in c["lookups"]])
    _write_tsv(output_dir / "tables" / "documents.tsv", ["document", "type", "published", "published_basis", "text", "licence", "n_passages", "found_by", "title"],
               [[k, d["type"], d.get("published"), d.get("published_basis"), d.get("access"), d.get("licence"), len(d["passages"]), ";".join(d.get("found_by") or []), d.get("title")] for k, d in bundle["documents"].items()])
    reading = _write_reading(bundle, output_dir / "reading", cfg)
    (output_dir / "report.md").write_bytes(_report(bundle, result, claims, cfg, sources, inputs, similar, overridden).encode("utf-8"))

    failed = sorted({s for c in bundle["candidates"] for s in c["failed_services"]})
    asked = sorted({l["service"] for c in bundle["candidates"] for l in c["lookups"] if l["status"] != "not_queried"} | ({"clinvar"} if similar else set()))
    summary = {
        "n_candidates": len(bundle["candidates"]),
        "n_documents": len(bundle["documents"]),
        "n_rows": len(rows),
        "rows": {"for": sum(1 for r in rows if r["value"] > 0), "against": sum(1 for r in rows if r["value"] < 0),
                 "nothing_found": sum(1 for r in rows if r["assessable"] and r["value"] == 0 and not r["sources"]),
                 "scored_zero": sum(1 for r in rows if r["assessable"] and r["value"] == 0 and r["sources"] and r["basis"] != ["clinvar_assertion"]),
                 "clinvar_label": sum(1 for r in rows if r["basis"] == ["clinvar_assertion"]), "not_assessable": sum(1 for r in rows if not r["assessable"])},
        "claims": {o: sum(1 for d in decisions if d["outcome"] == o) for o in ("counted", "zero", "not_assessable", "duplicate")} if claims is not None else None,
        "claims_read": claims is not None,
        "failed_services": failed,
        "searches_not_asked": sum(1 for c in bundle["candidates"] for l in c["lookups"] if l["status"] == "not_queried"),
        "leads": {"found": sum(len(c["fetch_order"]) for c in bundle["candidates"]), "not_fetched": sum(c["leads_not_fetched"] for c in bundle["candidates"]),
                  "left_out": sum(c["leads_left_out"] for c in bundle["candidates"])},
        "n_excluded_terms_not_shown": bundle["hpo_terms"]["n_excluded_not_shown"],
        "cutoff": bundle["cutoff"],
        "bundle_sha256": bundle_sha,
        "contracts": {name: cio.load_schema(name, SCHEMA_DIR)["x-contract"] for name in ("candidates", "hpo-terms", "gene-facts", "phenopacket", "evidence-row")},
    }
    data = {"inputs": inputs, "retrieved": bundle["retrieved"], "excluded_sources": bundle["excluded_sources"], "overridden_settings": {name: cfg[name] for name in overridden},
            "reading_files": reading, "claims_producer": claims["producer"] if claims is not None else None, "decisions": decisions, "similar_variants": similar,
            "recordings_used": len(set(transport.used)) if replay_dir else None}
    datasets = [Dataset(SERVICES[s][0], SERVICES[s][1], bundle["retrieved"]) for s in asked]
    write_result_json(output_dir, SKILL_NAME, VERSION, summary, data, input_checksum=cio.sha256_of(candidates), datasets=datasets)
    _reproducibility(output_dir, argv_record or ["--input", ReproPath(candidates.resolve()), "--output", ReproPath(output_dir, anchor="output_dir")])
    return summary


# ----------------------------------------------------------------------- CLI


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Retrieve published evidence for candidate genes and variants, and grade an agent's quoted claims into evidence rows.")
    parser.add_argument("--input", type=Path, help="candidates.tsv (candidates/1.0), or a folder holding candidates.tsv and, optionally, hpo_terms.tsv and gene_facts.json")
    parser.add_argument("--hpo-terms", type=Path, help="hpo_terms.tsv (hpo-terms/1.0): the proband's observed and excluded terms")
    parser.add_argument("--phenopacket", type=Path, help="phenopacket.json (phenopacket/1.0), instead of --hpo-terms")
    parser.add_argument("--gene-facts", type=Path, help="gene_facts.json (gene-facts/1.0); its facts become quotable database records")
    parser.add_argument("--cutoff", help="literature cutoff YYYY, YYYY-MM or YYYY-MM-DD: only sources certainly published before it are read")
    parser.add_argument("--exclude-source", action="append", default=[], metavar="KEY", help="leave a document out, e.g. pmid:12345; may be repeated")
    parser.add_argument("--bundle", type=Path, help="a retrieval_bundle.json of an earlier run; no retrieval is made")
    parser.add_argument("--claims", type=Path, help="claims.json written by the reading agent for that bundle (litev_claims.schema.json)")
    parser.add_argument("--replay-dir", type=Path, help="answer every request from this folder of recorded responses; no network")
    parser.add_argument("--cache-dir", type=Path, help="store live answers here and reuse them")
    parser.add_argument("--config", type=Path, help="JSON file of {name: value} overriding litev_defaults.json")
    parser.add_argument("--retrieved", help="date written as 'retrieved' (YYYY-MM-DD); default today, the demo's from the defaults file")
    parser.add_argument("--output", type=Path, help="output folder")
    parser.add_argument("--demo", action="store_true", help="run on the bundled synthetic candidates, recorded responses and recorded claims; no network, no model call")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if not args.output:
            raise InputError("--output is required")
        if args.retrieved is not None:
            try:
                datetime.date.fromisoformat(args.retrieved)
            except ValueError as error:
                raise InputError(f"--retrieved must be a date YYYY-MM-DD: {error}") from error
        record: list = []
        kwargs: dict = {"cutoff": args.cutoff, "excluded": args.exclude_source, "config": args.config, "cache_dir": args.cache_dir}
        if args.demo:
            candidates = DEMO_DIR / "candidates.tsv"
            kwargs.update(hpo_terms=DEMO_DIR / "hpo_terms.tsv", claims_path=args.claims or DEMO_DIR / "claims.json", replay_dir=RECORDED_DIR, demo_config=DEMO_DIR / "demo_config.json",
                          retrieved=args.retrieved or load_defaults(None)[0]["demo_retrieved"])
            record.append("--demo")
        else:
            if args.input is None:
                raise InputError("give --input <candidates.tsv or folder>, or --demo")
            folder = args.input if args.input.is_dir() else None
            candidates = folder / "candidates.tsv" if folder else args.input
            if not candidates.is_file():
                raise InputError(f"no candidates file at {candidates.name}")
            hpo, facts = args.hpo_terms, args.gene_facts
            if folder and args.bundle is None:
                hpo = hpo or (folder / "hpo_terms.tsv" if (folder / "hpo_terms.tsv").is_file() and args.phenopacket is None else None)
                facts = facts or (folder / "gene_facts.json" if (folder / "gene_facts.json").is_file() else None)
            kwargs.update(hpo_terms=hpo, phenopacket=args.phenopacket, gene_facts=facts, bundle_path=args.bundle, claims_path=args.claims, replay_dir=args.replay_dir,
                          retrieved=args.retrieved)
            record += ["--input", ReproPath(candidates.resolve())]
            for flag, path in (("--hpo-terms", hpo), ("--phenopacket", args.phenopacket), ("--gene-facts", facts), ("--bundle", args.bundle), ("--replay-dir", args.replay_dir)):
                if path is not None:
                    record += [flag, ReproPath(Path(path).resolve())]
        for flag, path in (("--claims", args.claims), ("--config", args.config), ("--cache-dir", args.cache_dir)):
            if path is not None:
                record += [flag, ReproPath(Path(path).resolve())]
        if args.cutoff:
            record += ["--cutoff", args.cutoff]
        for key in args.exclude_source:
            record += ["--exclude-source", key]
        record += ["--retrieved", kwargs["retrieved"] or datetime.date.today().isoformat(), "--output", ReproPath(args.output, anchor="output_dir")]
        kwargs["retrieved"] = record[record.index("--retrieved") + 1]
        summary = run(args.output, candidates, argv_record=record, **kwargs)
    except InputError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    r = summary["rows"]
    print(f"wrote {summary['n_rows']} literature rows for {summary['n_candidates']} candidates from {summary['n_documents']} documents: {r['for']} for, {r['against']} against, "
          f"{r['nothing_found']} assessed with nothing found, {r['scored_zero']} claims scored zero, {r['clinvar_label']} ClinVar labels, {r['not_assessable']} not assessable; in {args.output}")
    if not summary["claims_read"]:
        print("the documents were not read: follow the agent procedure of SKILL.md on retrieval_bundle.json, then run again with --bundle and --claims")
    if summary["leads"]["not_fetched"] or summary["searches_not_asked"]:
        print(f"{summary['leads']['not_fetched']} leads were not fetched and {summary['searches_not_asked']} searches were not asked; the rows that found nothing say so")
    if summary["failed_services"]:
        print(f"warning: these services did not answer for at least one candidate: {', '.join(summary['failed_services'])}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
