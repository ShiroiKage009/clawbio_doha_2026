"""Retrieval of literature-evidence: candidates and HPO terms in, a retrieval bundle out.

The bundle holds, for every candidate, what each service was asked and answered, and the
fetched text of every document that may be quoted. It is the only thing the reading agent
is given and the only thing a quote is checked against. Only gene symbols, variant names,
positions and HPO labels are sent to the services.

A lookup has one of three statuses. ``ok`` is an answer, also when it found nothing;
``error`` is a failed request or an unreadable payload; ``not_queried`` says the skill
had nothing to ask with. Only ``ok`` can support "looked and found nothing", and every
search that was not asked is on record under the lines it serves (``line_status``).

The bundle is what the reading agent is given. It holds the patient's observed HPO terms
and never the excluded ones (PLAN.md 5.2: no downstream skill may score an excluded term
against a gene), only how many there were.
"""

from __future__ import annotations

import datetime
import importlib.util
import re
import sys
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
BUNDLE_VERSION = "2"
RANKING_KEYS = ("variant_named", "labels", "gene_in_title", "n_searches", "pubtator3", "not_review")
_TEXT_KEYS = ("variant_named", "labels", "gene_in_title", "not_review")  # keys that read title, abstract or type
LINES = ("same_variant", "similar_variants", "same_gene_other_patients", "model_organism", "gene_function")
VARIANT_LINES = ("same_variant", "similar_variants")
ABSENT = "absent"


def _load_sibling(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


clients = _load_sibling("litev_clients")
cio = _load_sibling("litev_contract_io")


# ------------------------------------------------------------------- inputs


def proband_terms(hpo_rows: list[dict]) -> dict:
    """Observed and excluded terms of the proband, each once, sorted by identifier.
    Relatives' rows are family history and are left out."""
    out = {"observed": {}, "excluded": {}}
    for row in hpo_rows:
        if row.get("subject") == "proband" and row.get("status") in out:
            out[row["status"]].setdefault(row["hpo_id"], row["hpo_label"])
    return {status: [{"hpo_id": k, "hpo_label": v} for k, v in sorted(terms.items())] for status, terms in out.items()}


def terms_of_phenopacket(packet: dict) -> dict:
    """The same from a Phenopacket (phenopacket/1.0): excluded features are those marked so."""
    out = {"observed": {}, "excluded": {}}
    for feature in packet.get("phenotypicFeatures", []):
        kind = feature.get("type", {})
        if kind.get("id"):
            out["excluded" if feature.get("excluded") else "observed"].setdefault(kind["id"], kind.get("label") or kind["id"])
    return {status: [{"hpo_id": k, "hpo_label": v} for k, v in sorted(terms.items())] for status, terms in out.items()}


def candidate_key(case_id: str | None, gene_id: str, moi: str) -> str:
    return f"{cio.case_key(case_id) or ''}|{gene_id}|{moi}"


def group_candidates(rows: list[dict]) -> list[dict]:
    """One entry per candidate (case, gene, mode) with its variants, in a fixed order."""
    grouped: dict[str, dict] = {}
    for row in rows:
        key = candidate_key(row.get("case_id"), row["gene_id"], row["moi"])
        entry = grouped.setdefault(key, {"key": key, "case_id": cio.case_key(row.get("case_id")), "gene_id": row["gene_id"], "gene_symbol": row["gene_symbol"],
                                         "moi": row["moi"], "genome_build": row["genome_build"], "variants": []})
        if row.get("variant_key") and all(v["variant_key"] != row["variant_key"] for v in entry["variants"]):
            names = clients.variant_spellings(row.get("hgvs_c"), row.get("hgvs_p"), row.get("rs_id"))
            entry["variants"].append({"variant_key": row["variant_key"], "hgvs_c": row.get("hgvs_c"), "hgvs_p": row.get("hgvs_p"), "rs_id": row.get("rs_id"),
                                      "names": names, "coding_names": clients.coding_spellings(row.get("hgvs_c")), "search_aliases": [], "clinvar_names": None,
                                      "searchable": bool(names)})
    for entry in grouped.values():
        entry["variants"].sort(key=lambda v: v["variant_key"])
    return [grouped[key] for key in sorted(grouped)]


# ------------------------------------------------------------------ lookups


class _Run:
    """One retrieval run: the transport, the settings, and what has been learnt so far."""

    def __init__(self, transport, cfg: dict, cutoff: str | None, excluded: set[str]):
        self.transport = transport
        self.cfg = cfg
        self.cutoff = cutoff
        self.excluded = excluded
        self.meta: dict[str, dict] = {}       # pmid -> Europe PMC record
        self.meta_failed: set[str] = set()
        self.meta_absent: set[str] = set()    # asked for in a batch and not held by Europe PMC
        self.titles: dict[str, str] = {}      # pmid -> title a PubTator3 search result gave
        self.texts: dict[str, dict | None] = {}  # pmid -> parsed PubTator3 document, None when it has none
        self.documents: dict[str, dict] = {}
        self.memo: dict[tuple, tuple] = {}

    def ask(self, service: str, purpose: str, query: str, url: str, params: dict | None, parse, absent: tuple = ()):
        """One request and its parsing. Returns (lookup record, parsed or None). An HTTP
        status in ``absent`` is the service saying it does not hold the thing asked for:
        the lookup is ``ok`` and the payload is ABSENT. Any other status but 200 is an error."""
        memo_key = (url, tuple(sorted((params or {}).items())))
        if memo_key not in self.memo:
            try:
                response = self.transport.request("GET", url, params)
                if response.status in absent:
                    self.memo[memo_key] = ("ok", ABSENT)
                elif response.status != 200:
                    raise clients.FetchError(f"HTTP {response.status} from {response.url}: {response.body[:120]}")
                else:
                    self.memo[memo_key] = ("ok", parse(response.body))
            except (clients.FetchError, clients.ParseError) as error:
                self.memo[memo_key] = ("error", f"{type(error).__name__}: {error}"[:300])
        status, payload = self.memo[memo_key]
        lookup = {"service": service, "purpose": purpose, "query": query, "status": status, "n_hits": None, "detail": payload if status == "error" else None}
        return lookup, (payload if status == "ok" else None)

    def in_time(self, published: str | None) -> bool:
        """Whether a source of that date may be read under the cutoff: with a cutoff, only
        when every day the date can stand for is before it; a source without a date is not."""
        if self.cutoff is None:
            return True
        return bool(published) and cio.certainly_before(published, self.cutoff)

    def parse_epmc(self, body: str) -> dict:
        return clients.parse_epmc_search(body, self.cfg["europepmc_markup_tags"])


def _quoted(text: str) -> str | None:
    return f'"{text}"' if text and '"' not in text else None


def _epmc(run: _Run, purpose: str, clause: str, symbol: str, gene_in_abstract: bool) -> tuple[list[dict], list[str]]:
    """One Europe PMC search per sort order of the settings. Returns the lookups and the
    PMIDs, taken turn by turn from each order. The gene is asked for in title or abstract
    when ``gene_in_abstract``, anywhere in the record otherwise."""
    cfg = run.cfg
    gene = _quoted(symbol)
    if gene is None:
        return [{"service": "europepmc", "purpose": purpose, "query": "", "status": "not_queried", "n_hits": None, "detail": "the gene symbol cannot be quoted"}], []
    where = "(" + " OR ".join(f"{field}:{gene}" for field in cfg["europepmc_gene_fields"]) + ")" if gene_in_abstract else gene
    query = f"{where} AND ({clause}) AND SRC:MED"
    if run.cutoff:
        last = (cio.date_floor(run.cutoff) - datetime.timedelta(days=1)).isoformat()
        query += " AND " + cfg["europepmc_date_range_template"].format(start=cfg["europepmc_range_start"], end=last)
    lookups, found = [], []
    for sort in cfg["europepmc_sorts"]:
        params = {"query": query, "resultType": "core", "format": "json", "pageSize": str(cfg["epmc_page_size"])}
        if sort:
            params["sort"] = sort
        lookup, parsed = run.ask("europepmc", purpose, query + (f" [sort: {sort}]" if sort else ""), cfg["europepmc_base_url"] + "/search", params, run.parse_epmc)
        pmids = []
        if parsed is not None:
            lookup["n_hits"] = parsed["hit_count"]
            for record in parsed["records"]:
                run.meta.setdefault(record["pmid"], record)
                pmids.append(record["pmid"])
        lookups.append(lookup)
        found.append(pmids)
    return lookups, _round_robin(found)


def _metadata(run: _Run, pmid: str) -> tuple[dict | None, dict | None]:
    """The Europe PMC record of one PMID, asked for once. Returns (record, failed lookup)."""
    if pmid in run.meta:
        return run.meta[pmid], None
    if pmid in run.meta_absent:
        return None, None
    query = f"ext_id:{pmid} src:med"
    lookup, parsed = run.ask("europepmc", "document_metadata", query, run.cfg["europepmc_base_url"] + "/search",
                             {"query": query, "resultType": "core", "format": "json", "pageSize": str(run.cfg["epmc_page_size"])}, run.parse_epmc)
    if parsed is None:
        run.meta_failed.add(pmid)
        return None, lookup
    for record in parsed["records"]:
        run.meta.setdefault(record["pmid"], record)
    return run.meta.get(pmid), None


def _metadata_of_leads(run: _Run, pmids: list[str]) -> list[dict]:
    """Europe PMC records of the leads that have none yet, several per request, so that
    leads can be ranked by title, abstract and type before any text is fetched. Returns
    the lookups made. A PMID the service does not return is not asked for again."""
    lookups = []
    missing = [p for p in pmids if p not in run.meta and p not in run.meta_absent]
    batch = int(run.cfg["epmc_metadata_batch"])
    for start in range(0, len(missing), batch):
        chunk = missing[start:start + batch]
        query = "(" + " OR ".join(f"ext_id:{p}" for p in chunk) + ") AND src:med"
        lookup, parsed = run.ask("europepmc", "document_metadata", query, run.cfg["europepmc_base_url"] + "/search",
                                 {"query": query, "resultType": "core", "format": "json", "pageSize": str(batch)}, run.parse_epmc)
        if parsed is not None:
            lookup["n_hits"] = parsed["hit_count"]
            for record in parsed["records"]:
                run.meta.setdefault(record["pmid"], record)
            run.meta_absent.update(p for p in chunk if p not in run.meta)
        lookups.append(lookup)
    return lookups


def _text(run: _Run, pmid: str) -> tuple[dict | None, dict | None]:
    """The PubTator3 export of one PMID, asked for once. Returns (document, failed lookup)."""
    if pmid in run.texts:
        return run.texts[pmid], None
    lookup, parsed = run.ask("pubtator3", "document_text", f"pmids={pmid}&full=true", run.cfg["pubtator3_base_url"] + "/publications/export/biocjson",
                             {"pmids": pmid, "full": "true"}, clients.parse_pubtator_bioc, absent=(400, 404))
    if parsed is None:
        return None, lookup
    # PubTator3 answers HTTP 400 'Could not retrieve publications' for a PMID it does not hold
    # (seen 2026-12-06 for articles a few days old); the Europe PMC abstract is then the text
    run.texts[pmid] = None if parsed == ABSENT else next((doc for doc in parsed if doc["pmid"] == pmid), None)
    return run.texts[pmid], None


def _document(run: _Run, pmid: str, retrieved: str) -> tuple[dict | None, list[dict]]:
    """The bundle document of one publication, or None when it may not be read (excluded,
    after the cutoff, undated under a cutoff) or holds no text."""
    key = f"pmid:{pmid}"
    failures: list[dict] = []
    if key in run.excluded:
        return None, failures
    if key in run.documents:
        return run.documents[key], failures
    meta, failed = _metadata(run, pmid)
    if failed:
        failures.append(failed)
    if meta and meta.get("first_publication_date") and not run.in_time(meta["first_publication_date"]):
        return None, failures  # dated by Europe PMC on or after the cutoff: its text is not fetched
    text, failed = _text(run, pmid)
    if failed:
        failures.append(failed)
    published, basis = None, None
    if meta and meta.get("first_publication_date"):
        published, basis = meta["first_publication_date"], "Europe PMC firstPublicationDate"
    elif text and text.get("date"):
        published, basis = text["date"], "PubTator3 date"
    if not run.in_time(published):
        return None, failures
    skipped = set(run.cfg["passage_sections_skipped"])
    passages, access = [], None
    if text:
        passages = [p for p in text["passages"] if p["section"] not in skipped]
        access = "full_text" if text["full_text"] else "abstract"
    elif meta:
        parts = [("TITLE", meta.get("title")), ("ABSTRACT", meta.get("abstract"))]
        passages = [{"n": i, "section": section, "type": "europepmc", "text": body} for i, (section, body) in enumerate(parts) if body]
        access = "abstract"
    if not passages:
        return None, failures
    pmcid = (meta or {}).get("pmcid") or (text or {}).get("pmcid")
    doc = {"type": "pmid", "id": pmid, "pmcid": pmcid, "doi": (meta or {}).get("doi"), "title": (meta or {}).get("title") or passages[0]["text"][:300],
           "journal": (meta or {}).get("journal") or (text or {}).get("journal"), "pub_types": (meta or {}).get("pub_types", []),
           "published": published, "published_basis": basis, "access": access, "licence": (meta or {}).get("licence"),
           "url": run.cfg["pubmed_record_url_template"].format(id=pmid), "retrieved": retrieved, "passages": passages}
    run.documents[key] = doc
    return doc, failures


def _clinvar_variant(run: _Run, candidate: dict, variant: dict, retrieved: str) -> tuple[dict, list[dict], list[str], list[dict]]:
    """ClinVar's record of exactly this allele: (status record, lookups, document keys,
    the matching parsed records)."""
    cfg = run.cfg
    allele = clients.key_minimal(variant["variant_key"])
    field = cfg["clinvar_position_field"].get(candidate["genome_build"])
    if allele is None or field is None:
        detail = "a symbolic allele has no position and allele to match" if allele is None else f"no ClinVar position field is set for the genome build {candidate['genome_build']}"
        skipped = {"service": "clinvar", "purpose": "variant_position", "query": "", "status": "not_queried", "n_hits": None, "detail": detail}
        return {"status": "not_queried", "variation_id": None, "detail": detail}, [skipped], [], []
    contig = allele[0]
    position = int(variant["variant_key"].split("-")[1])
    positions = sorted({position, allele[1] + 1})
    lookups, ids = [], []
    for pos in positions:
        term = f"{contig}[CHR] AND {pos}[{field}]"
        lookup, parsed = run.ask("clinvar", "variant_position", term, cfg["eutils_base_url"] + "/esearch.fcgi",
                                 {"db": "clinvar", "term": term, "retmode": "json", "retmax": str(cfg["clinvar_esearch_retmax"]), "tool": cfg["eutils_tool"]}, clients.parse_esearch)
        if parsed is not None:
            lookup["n_hits"] = parsed["count"]
            if parsed["count"] > len(parsed["ids"]):
                lookup.update(status="error", detail=f"{parsed['count']} records at the position, more than one request returns")
            ids.extend(i for i in parsed["ids"] if i not in ids)
        lookups.append(lookup)
    if any(l["status"] != "ok" for l in lookups):
        return {"status": "error", "variation_id": None, "detail": "the ClinVar search failed"}, lookups, [], []
    records, failed = _clinvar_records(run, ids, lookups)
    if failed:
        return {"status": "error", "variation_id": None, "detail": "the ClinVar records could not be read"}, lookups, [], []
    matches = [r for r in records if clients.clinvar_record_is_variant(r, variant["variant_key"], candidate["genome_build"])]
    if not matches:
        return {"status": "not_found", "variation_id": None, "detail": f"{len(records)} ClinVar records at the position, none is this allele"}, lookups, [], []
    keys = []
    for record in sorted(matches, key=lambda r: int(r["variation_id"])):
        key = f"clinvar:{record['variation_id']}"
        fields = [("title", record["title"]), ("germline_classification.description", record["classification"]),
                  ("germline_classification.review_status", record["review_status"]), ("germline_classification.last_evaluated", record["last_evaluated"])]
        run.documents[key] = {"type": "clinvar", "id": record["variation_id"], "title": record["title"], "published": None, "published_basis": None, "access": "record",
                              "licence": None, "url": cfg["clinvar_record_url_template"].format(id=record["variation_id"]), "retrieved": retrieved,
                              "classification": record["classification"],
                              "passages": [{"n": i, "section": name, "type": "field", "text": value} for i, (name, value) in enumerate(fields) if value]}
        keys.append(key)
    return {"status": "found", "variation_id": matches[0]["variation_id"] if len(matches) == 1 else None, "detail": None}, lookups, keys, matches


def _clinvar_records(run: _Run, ids: list[str], lookups: list[dict]) -> tuple[list[dict], bool]:
    cfg, records, failed = run.cfg, [], False
    batch = int(cfg["clinvar_esummary_batch"])
    for start in range(0, len(ids), batch):
        chunk = ",".join(ids[start:start + batch])
        lookup, parsed = run.ask("clinvar", "records", f"id={chunk}", cfg["eutils_base_url"] + "/esummary.fcgi",
                                 {"db": "clinvar", "id": chunk, "retmode": "json", "tool": cfg["eutils_tool"]}, clients.parse_clinvar_esummary)
        if parsed is None:
            failed = True
        else:
            lookup["n_hits"] = len(parsed)
            records.extend(parsed)
        lookups.append(lookup)
    return records, failed


def clinvar_status(transport, cfg: dict, gene_symbol: str, hgvs_p: str | None, hgvs_c: str | None) -> dict:
    """Whether ClinVar holds a pathogenic or likely pathogenic record of a similar variant,
    named by its protein or coding change in ``gene_symbol``.

    ``in_clinvar`` and ``not_in_clinvar`` are answers; ``undetermined`` says the lookup
    failed or the variant has no name to look up by, and a row then cannot be counted.
    """
    run = _Run(transport, cfg, None, set())
    change = clients.protein_change(hgvs_p)
    gene = _quoted(gene_symbol)
    if gene is None or (change is None and not (isinstance(hgvs_c, str) and hgvs_c.startswith("c."))):
        return {"status": "undetermined", "detail": "no protein or coding change to look up", "variation_ids": [], "lookups": []}
    name = f"{change['ref']}{change['pos']}" if change else hgvs_c
    term = f'{gene}[GENE] AND "{name}"[VRNM]'
    lookups = []
    lookup, parsed = run.ask("clinvar", "similar_variant", term, cfg["eutils_base_url"] + "/esearch.fcgi",
                             {"db": "clinvar", "term": term, "retmode": "json", "retmax": str(cfg["clinvar_esearch_retmax"]), "tool": cfg["eutils_tool"]}, clients.parse_esearch)
    lookups.append(lookup)
    if parsed is None or parsed["count"] > len(parsed["ids"]):
        return {"status": "undetermined", "detail": lookup["detail"] or "more records than one request returns", "variation_ids": [], "lookups": lookups}
    lookup["n_hits"] = parsed["count"]
    records, failed = _clinvar_records(run, parsed["ids"], lookups)
    if failed:
        return {"status": "undetermined", "detail": "the ClinVar records could not be read", "variation_ids": [], "lookups": lookups}
    if change:
        if change["alt"] == "fs":
            same = [r for r in records if f"p.{change['ref']}{change['pos']}" in (r["title"] or "") and "fs" in (r["title"] or "")]
        else:
            three = f"(p.{change['ref']}{change['pos']}{change['alt']})"
            one = clients.AMINO_3_TO_1[change["ref"]] + str(change["pos"]) + ("*" if change["alt"] == "Ter" else clients.AMINO_3_TO_1.get(change["alt"], ""))
            same = [r for r in records if three in (r["title"] or "") or one in r["protein_changes"]]
    else:
        same = [r for r in records if r["cdna_change"] == hgvs_c]
    hits = sorted((r["variation_id"] for r in same if r["classification"] in cfg["clinvar_plp_descriptions"]), key=int)
    return {"status": "in_clinvar" if hits else "not_in_clinvar", "detail": None, "variation_ids": hits, "lookups": lookups}


def clinvar_exact(transport, cfg: dict, genome_build: str, variant_key: str, retrieved: str) -> tuple[dict, list[dict], dict]:
    """ClinVar's record of exactly one allele, outside a full retrieval: the status, the
    lookups made and the record documents."""
    run = _Run(transport, cfg, None, set())
    status, lookups, keys, _records = _clinvar_variant(run, {"genome_build": genome_build}, {"variant_key": variant_key}, retrieved)
    return status, [l for l in lookups if l["status"] != "not_queried"], {key: run.documents[key] for key in keys}


# ------------------------------------------------------------------- bundle


def _round_robin(classes: list[list[str]]) -> list[str]:
    order, seen, depth = [], set(), 0
    while any(depth < len(c) for c in classes):
        for members in classes:
            if depth < len(members) and members[depth] not in seen:
                seen.add(members[depth])
                order.append(members[depth])
        depth += 1
    return order


def _fact_documents(run: _Run, gene_facts: dict | None, candidate: dict, retrieved: str) -> tuple[list[str], dict]:
    """Documents made of the structured facts given for the gene (gene-facts/1.0): each
    fact's statement is a passage that may be quoted, under its database and record."""
    if gene_facts is None:
        return [], {"status": "not_given", "n_facts": 0}
    genes = [g for g in gene_facts.get("genes", []) if g.get("gene_id") == candidate["gene_id"]]
    if not genes:
        return [], {"status": "gene_not_in_file", "n_facts": 0}
    keys = []
    for fact in genes[0].get("facts", []):
        source = fact["source"]
        if "clinvar" in source["database"].lower():
            continue  # a database source is never ClinVar (evidence-row/1.0)
        if not run.in_time(source.get("published")):
            continue
        key = f"fact:{candidate['gene_id']}:{fact['fact_id']}"
        run.documents[key] = {"type": "database", "id": source["record_id"], "database": source["database"], "release": source.get("release"), "title": f"{source['database']} {source['record_id']}",
                              "published": source.get("published"), "published_basis": "gene_facts.json source.published" if source.get("published") else None,
                              "access": "record", "licence": None, "url": source.get("url"), "retrieved": source.get("retrieved") or retrieved,
                              "category": fact.get("category"), "species": fact.get("species"),
                              "passages": [{"n": 0, "section": f"fact {fact['fact_id']}, statement", "type": "field", "text": fact["statement"]}]}
        keys.append(key)
    return sorted(keys), {"status": "read", "n_facts": len(keys), "lookups": genes[0].get("lookups", [])}


def _skipped(service: str, purpose: str, detail: str, variant_key: str | None = None) -> dict:
    """The record of a search that was not asked, and why."""
    lookup = {"service": service, "purpose": purpose, "query": "", "status": "not_queried", "n_hits": None, "detail": detail}
    if variant_key is not None:
        lookup["variant_key"] = variant_key
    return lookup


def _add_clinvar_names(variant: dict, records: list[dict]) -> None:
    """Names the exact-allele ClinVar records give, added as search names. The coding
    change the record gives is a name of this very allele (the record was matched by
    position and allele) and joins ``coding_names``; a protein name, a dbSNP number and an
    alias are for searching only."""
    merged: dict[str, set] = {"coding": set(), "protein": set(), "rs_ids": set(), "aliases": set()}
    for record in records:
        for kind, values in clients.clinvar_names(record).items():
            merged[kind].update(values)
    names, coding = set(variant["names"]), set(variant["coding_names"])
    for cdna in merged["coding"]:
        names.update(clients.variant_spellings(cdna, None, None))
        coding.update(clients.coding_spellings(cdna))
    for protein in merged["protein"]:
        names.update(clients.variant_spellings(None, protein, None))
    names.update(merged["rs_ids"])
    variant["clinvar_names"] = {kind: sorted(values) for kind, values in merged.items()}
    variant["names"], variant["coding_names"] = sorted(names), sorted(coding)
    variant["search_aliases"] = sorted(a for a in merged["aliases"] if a not in names)
    variant["searchable"] = bool(names)


def _litvar_queries(variant: dict, symbol: str) -> list[str]:
    """What LitVar2 is asked with: every rsID known for the variant, else the protein
    substitution in one-letter code with the gene symbol. Empty when there is neither."""
    rs_ids = sorted({n for n in variant["names"] if clients._RSID.match(n)}, key=lambda r: int(r[2:]))
    if rs_ids:
        return rs_ids
    for protein in [variant["hgvs_p"], *((variant["clinvar_names"] or {}).get("protein", []))]:
        change = clients.protein_change(protein)
        if change and change["alt"] in clients.AMINO_3_TO_1:
            return [f"p.{clients.AMINO_3_TO_1[change['ref']]}{change['pos']}{clients.AMINO_3_TO_1[change['alt']]} {symbol}"]
    return []


def check_ranking_keys(cfg: dict) -> list[str]:
    keys = cfg["lead_ranking_keys"]
    if not isinstance(keys, list) or any(k not in RANKING_KEYS for k in keys) or len(set(keys)) != len(keys):
        raise ValueError(f"lead_ranking_keys must be a list of distinct names from {list(RANKING_KEYS)}, not {keys!r}")
    return keys


def _rank(run: _Run, candidate: dict, classes: dict[str, list[str]], labels: list[str], by_pubtator: set[str], keys: list[str]) -> list[str]:
    """The order in which leads are fetched as text. Within each kind of search the leads
    are sorted by the signals ``lead_ranking_keys`` names, in that order, each larger
    first, and by their place in the search answer last; then one lead is taken from each
    kind of search in turn. A lead without a Europe PMC record or PubTator3 title has no
    text signal. The signals order the fetching and decide nothing else."""
    symbol = re.compile(r"(?<![A-Za-z0-9])" + re.escape(candidate["gene_symbol"]) + r"(?![A-Za-z0-9])", re.IGNORECASE)
    names = sorted({n for v in candidate["variants"] for n in [*v["names"], *v["search_aliases"]]})
    reviews = {t.casefold() for t in run.cfg["review_pub_types"]}
    n_searches = {p: sum(p in members for members in classes.values()) for members in classes.values() for p in members}

    def signal(key: str, pmid: str) -> int:
        meta = run.meta.get(pmid) or {}
        title = meta.get("title") or run.titles.get(pmid) or ""
        text = f"{title} {meta.get('abstract') or ''}"
        if key == "variant_named":
            return int(bool(names) and clients.mentions(text, names))
        if key == "labels":
            folded = text.casefold()
            return sum(1 for label in set(labels) if label.casefold() in folded)
        if key == "gene_in_title":
            return int(bool(symbol.search(title)))
        if key == "n_searches":
            return n_searches[pmid]
        if key == "pubtator3":
            return int(pmid in by_pubtator)
        return int(not any(t.casefold() in reviews for t in meta.get("pub_types") or []))  # not_review

    ordered = [sorted(members, key=lambda p: (*(-signal(k, p) for k in keys), members.index(p))) for members in classes.values()]
    return _round_robin(ordered)


def retrieve(candidate_rows: list[dict], terms: dict, gene_facts: dict | None, transport, cfg: dict, *, retrieved: str, cutoff: str | None = None,
             excluded: list[str] | None = None, inputs: dict | None = None) -> dict:
    """Ask the four services for every candidate and return the retrieval bundle."""
    run = _Run(transport, cfg, cutoff, set(excluded or []))
    ranking = check_ranking_keys(cfg)
    labels = [t["hpo_label"] for t in terms["observed"] if _quoted(t["hpo_label"])]
    cap = int(cfg["max_documents_per_candidate"])
    out = []
    for candidate in group_candidates(candidate_rows):
        symbol = candidate["gene_symbol"]
        lookups: list[dict] = []
        classes: dict[str, list[str]] = {"variant": [], "gene_phenotype": [], "gene_models": [], "gene_function": []}
        by_pubtator: set[str] = set()

        def add(purpose: str, pmids: list[str]) -> None:
            classes[purpose].extend(p for p in pmids if p not in classes[purpose])

        # Europe PMC: gene with the patient's phenotypes, with model words, with function words
        if labels:
            found, pmids = _epmc(run, "gene_phenotype", " OR ".join(_quoted(label) for label in labels), symbol, True)
        else:
            found, pmids = [_skipped("europepmc", "gene_phenotype", "no observed HPO term was given")], []
        lookups.extend(found)
        add("gene_phenotype", pmids)
        for purpose, words in (("gene_models", cfg["model_terms"]), ("gene_function", cfg["function_terms"])):
            found, pmids = _epmc(run, purpose, " OR ".join(words), symbol, True)
            lookups.extend(found)
            add(purpose, pmids)

        # PubTator3: the gene as an entity, with each phenotype label
        lookup, entities = run.ask("pubtator3", "gene_entity", symbol, cfg["pubtator3_base_url"] + "/entity/autocomplete/",
                                   {"query": symbol, "concept": "gene", "limit": str(cfg["pubtator_autocomplete_limit"])}, clients.parse_pubtator_autocomplete)
        entity = None
        if entities is not None:
            named = [e for e in entities if e["name"] == symbol and e["biotype"] == "gene"]
            lookup["n_hits"] = len(named)
            entity = named[0]["id"] if named else None
        lookups.append(lookup)
        limit = int(cfg["pubtator_search_max_labels"])
        if entities is None:
            pass  # the service failed; that is an error on record, not a search left unasked
        elif not labels:
            lookups.append(_skipped("pubtator3", "gene_phenotype", "no observed HPO term was given"))
        elif entity is None:
            lookups.append(_skipped("pubtator3", "gene_phenotype", f"PubTator3 holds no gene entity named {symbol}, so its search by entity and phenotype was not asked"))
        else:
            for label in labels[:limit]:
                text = f"{entity} AND {label}"
                lookup, found = run.ask("pubtator3", "gene_phenotype", text, cfg["pubtator3_base_url"] + "/search/", {"text": text, "page": str(cfg["pubtator_search_page"])}, clients.parse_pubtator_search)
                if found is not None:
                    lookup["n_hits"] = found["count"]
                    add("gene_phenotype", found["pmids"])
                    by_pubtator.update(found["pmids"])
                    for pmid, title in found["titles"].items():
                        run.titles.setdefault(pmid, title)
                lookups.append(lookup)
            if len(labels) > limit:
                lookups.append(_skipped("pubtator3", "gene_phenotype", f"PubTator3 is asked for at most {limit} observed labels; {len(labels) - limit} of {len(labels)} were not asked: " + "; ".join(labels[limit:])))

        # per variant: ClinVar's record of the allele and its names, Europe PMC by every name, LitVar2
        document_keys: list[str] = []
        for variant in candidate["variants"]:
            key = variant["variant_key"]
            status, found, keys, records = _clinvar_variant(run, candidate, variant, retrieved)
            for lookup in found:
                lookup["variant_key"] = key
            lookups.extend(found)
            variant["clinvar"] = status
            variant["clinvar_documents"] = keys
            document_keys.extend(keys)
            if records and cfg["clinvar_names_as_search_names"]:
                _add_clinvar_names(variant, records)

            if not variant["searchable"]:
                detail = "neither the candidate nor an exact ClinVar record gives an HGVS name or rsID for this variant"
                variant["litvar"] = {"status": "not_queried", "id": None, "detail": detail}
                lookups.extend([_skipped("europepmc", "variant", detail, key), _skipped("litvar2", "variant", detail, key)])
                continue
            quoted = [_quoted(n) for n in [*variant["names"], *variant["search_aliases"]] if _quoted(n)]
            found, pmids = _epmc(run, "variant", " OR ".join(quoted), symbol, False)
            for lookup in found:
                lookup["variant_key"] = key
            lookups.extend(found)
            add("variant", pmids)
            queries = _litvar_queries(variant, symbol)
            if not queries:
                detail = "LitVar2 is asked by rsID or by a protein substitution; neither the candidate nor an exact ClinVar record gives one"
                variant["litvar"] = {"status": "not_queried", "id": None, "detail": detail}
                lookups.append(_skipped("litvar2", "variant", detail, key))
                continue
            variant["litvar"] = {"status": "ok", "id": None, "detail": None}
            for query in queries:
                lookup, hits = run.ask("litvar2", "variant", query, cfg["litvar2_base_url"] + "/variant/autocomplete/", {"query": query}, clients.parse_litvar_autocomplete)
                lookup["variant_key"] = key
                lookups.append(lookup)
                if hits is None:
                    variant["litvar"].update(status="error", detail=lookup["detail"])
                    continue
                mine = [h for h in hits if (h["rsid"] and h["rsid"] in variant["names"]) or (symbol in h["genes"] and h["hgvs"] and h["hgvs"] in variant["names"])]
                lookup["n_hits"] = len(mine)
                if not mine:
                    continue
                variant["litvar"]["id"] = variant["litvar"]["id"] or mine[0]["id"]
                lookup, pubs = run.ask("litvar2", "variant_publications", mine[0]["id"], cfg["litvar2_base_url"] + "/variant/get/" + clients.quote_path(mine[0]["id"]) + "/publications", None, clients.parse_litvar_publications)
                lookup["variant_key"] = key
                if pubs is not None:
                    lookup["n_hits"] = pubs["count"]
                    add("variant", sorted(pubs["pmids"], key=int)[: int(cfg["litvar_max_pmids"])])
                else:
                    variant["litvar"].update(status="error", detail=lookup["detail"])
                lookups.append(lookup)

        # rank the leads, then fetch text in that order up to the cap
        leads = sorted({p for members in classes.values() for p in members}, key=int)
        if any(k in _TEXT_KEYS for k in ranking):
            lookups.extend(_metadata_of_leads(run, leads))
        fetch_order = _rank(run, candidate, classes, labels, by_pubtator, ranking)
        n_tried = n_left_out = 0
        for pmid in fetch_order:
            if n_tried - n_left_out >= cap:
                break
            n_tried += 1
            doc, failures = _document(run, pmid, retrieved)
            lookups.extend(f for f in failures if f not in lookups)
            if doc is None:
                n_left_out += 1
            else:
                doc.setdefault("found_by", [])
                document_keys.append(f"pmid:{pmid}")
        fact_keys, facts_status = _fact_documents(run, gene_facts, candidate, retrieved)
        document_keys.extend(fact_keys)

        failed = sorted({l["service"] for l in lookups if l["status"] == "error"})
        not_asked = [{"service": l["service"], "purpose": l["purpose"], "variant_key": l.get("variant_key"), "detail": l["detail"]} for l in lookups if l["status"] == "not_queried"]
        line_status = {line: {"failed_services": [s for s in cfg["line_services"][line] if s in failed],
                              "not_asked": [a for a in not_asked if a["purpose"] in cfg["line_searches"][line]]} for line in LINES}
        out.append({**candidate, "lookups": lookups, "failed_services": failed, "line_status": line_status, "leads": dict(classes), "fetch_order": fetch_order,
                    "leads_not_fetched": len(fetch_order) - n_tried, "leads_left_out": n_left_out,
                    "documents": sorted(set(document_keys)), "gene_facts": facts_status})

    # which searches found each publication, for the reader
    for candidate in out:
        for purpose, members in candidate["leads"].items():
            for pmid in members:
                doc = run.documents.get(f"pmid:{pmid}")
                if doc is not None and f"pmid:{pmid}" in candidate["documents"]:
                    tag = f"{candidate['gene_symbol']}:{purpose}"
                    if tag not in doc["found_by"]:
                        doc["found_by"].append(tag)
    used = {key for candidate in out for key in candidate["documents"]}
    return {
        "bundle_version": BUNDLE_VERSION,
        "retrieved": retrieved,
        "cutoff": cutoff,
        "excluded_sources": sorted(run.excluded),
        "inputs": inputs or {},
        "max_documents_per_candidate": cap,
        "lead_ranking_keys": ranking,
        "hpo_terms": {"observed": terms["observed"], "n_excluded_not_shown": len(terms.get("excluded") or [])},
        "candidates": out,
        "documents": {key: run.documents[key] for key in sorted(used)},
    }
