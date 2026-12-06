"""Service clients of gene-knowledge-lookup: one transport, one parser and one lookup per database.

Every address, parameter and field name below was read from the service's own
documentation or OpenAPI description; ``gkl_defaults.json`` names the page and the date
(2026-12-06) for each service, and each client repeats it in its comment.

A lookup never turns a failure into an answer. Its status is one of the four of
gene-facts/1.0: ``found`` and ``not_found`` are answers; ``not_queried`` (no input for the
query, or the service switched off) and ``error`` (the query or its parsing failed) are not.
Parsers raise ``ParseError`` for a payload they cannot read; the lookup turns it into
``error``.
"""

from __future__ import annotations

import hashlib
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass, field
from datetime import date
from pathlib import Path
from typing import Any, Callable


class FetchError(Exception):
    """A request got no usable answer: network failure, server error, or no recording."""


class ParseError(ValueError):
    """A payload is not in the layout the service documents."""


# ----------------------------------------------------------------- transport


def request_key(method: str, url: str, params: dict | None, json_body: Any) -> str:
    """Key of one request: method, URL without query, parameters (order-free) and body."""
    canon = {
        "method": method.upper(),
        "url": url,
        "params": sorted((str(k), v if isinstance(v, str) else json.dumps(v)) for k, v in (params or {}).items()),
        "json": json_body,
    }
    return hashlib.sha256(json.dumps(canon, sort_keys=True, ensure_ascii=False).encode("utf-8")).hexdigest()[:24]


@dataclass
class Response:
    status: int
    headers: dict
    body: str
    captured: str
    url: str


def _urllib_http(method: str, full_url: str, data: bytes | None, headers: dict, timeout: float) -> tuple[int, dict, str]:
    req = urllib.request.Request(full_url, data=data, headers=headers, method=method)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return resp.status, {k.lower(): v for k, v in resp.headers.items()}, resp.read().decode("utf-8", "replace")
    except urllib.error.HTTPError as error:
        return error.code, {k.lower(): v for k, v in (error.headers or {}).items()}, error.read().decode("utf-8", "replace")


_KEEP_HEADERS = {"content-type", "x-uniprot-release", "x-uniprot-release-date", "x-total-results"}
_ANSWER_STATUSES = {200, 404}


class Transport:
    """Live HTTP with an optional cache, or replay of recorded responses.

    ``mode="live"`` asks the service; with ``cache_dir`` a stored answer (HTTP 200 or 404)
    is reused and a new one is stored, each with its capture date. ``mode="replay"`` reads
    only ``replay_dir`` and raises FetchError for a request that was never recorded.
    Recordings are JSON files holding the request, the capture date, the status, a few
    headers and the body; they are found by their request, not by file name.
    """

    def __init__(self, mode: str, *, replay_dir: Path | None = None, cache_dir: Path | None = None, config: dict, today: str | None = None, http: Callable | None = None):
        if mode not in {"live", "replay"}:
            raise ValueError(f"unknown transport mode {mode!r}")
        if mode == "replay" and replay_dir is None:
            raise ValueError("replay needs a directory of recorded responses")
        self.mode = mode
        self.config = config
        self.today = today or date.today().isoformat()
        self.http = http or _urllib_http
        self.cache_dir = Path(cache_dir) if cache_dir else None
        self.used: set[str] = set()
        self._last: dict[str, float] = {}
        self._index: dict[str, Path] = {}
        for folder in [replay_dir if mode == "replay" else None, self.cache_dir]:
            if folder and Path(folder).is_dir():
                for path in sorted(Path(folder).glob("*.json")):
                    try:
                        req = json.loads(path.read_text(encoding="utf-8"))["request"]
                        self._index.setdefault(request_key(req["method"], req["url"], req.get("params"), req.get("json")), path)
                    except (ValueError, KeyError, TypeError):
                        continue
        if self.cache_dir:
            self.cache_dir.mkdir(parents=True, exist_ok=True)

    def request(self, method: str, url: str, params: dict | None = None, json_body: Any = None, accept: str = "application/json") -> Response:
        params = dict(params or {})
        key = request_key(method, url, params, json_body)
        full_url = url + ("?" + urllib.parse.urlencode(sorted(params.items()), doseq=True) if params else "")
        if key in self._index:
            self.used.add(key)
            rec = json.loads(self._index[key].read_text(encoding="utf-8"))
            return Response(int(rec["status"]), rec.get("headers") or {}, rec["body"], rec["captured"], full_url)
        if self.mode == "replay":
            raise FetchError(f"no recorded response for {method} {full_url}")
        status, headers, body = self._live(method, url, full_url, json_body, accept)
        if status not in _ANSWER_STATUSES:
            raise FetchError(f"HTTP {status} from {full_url}: {body[:200]}")
        if self.cache_dir:
            rec = {
                "request": {"method": method.upper(), "url": url, "params": params, "json": json_body},
                "captured": self.today,
                "status": status,
                "headers": {k: v for k, v in headers.items() if k in _KEEP_HEADERS},
                "body": body,
                "trimmed": None,
                "note": None,
            }
            path = self.cache_dir / f"{key}.json"
            path.write_text(json.dumps(rec, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
            self._index[key] = path
        self.used.add(key)
        return Response(status, {k: v for k, v in headers.items() if k in _KEEP_HEADERS}, body, self.today, full_url)

    def _live(self, method: str, url: str, full_url: str, json_body: Any, accept: str) -> tuple[int, dict, str]:
        host = urllib.parse.urlsplit(url).netloc
        intervals = self.config.get("min_interval_seconds", {})
        wait = intervals.get(host, intervals.get("default", 0.0))
        headers = {"User-Agent": self.config.get("user_agent", "ClawBio"), "Accept": accept}
        data = None
        if json_body is not None:
            data = json.dumps(json_body).encode("utf-8")
            headers["Content-Type"] = "application/json"
        retries = int(self.config.get("retries", 0))
        last = ""
        for attempt in range(retries + 1):
            elapsed = time.monotonic() - self._last.get(host, 0.0)
            if elapsed < wait:
                time.sleep(wait - elapsed)
            self._last[host] = time.monotonic()
            try:
                status, got, body = self.http(method.upper(), full_url, data, headers, float(self.config.get("timeout_seconds", 60)))
            except (OSError, ValueError) as error:  # URLError, timeouts, refused connections
                last = f"network failure for {full_url}: {error}"
            else:
                if status in _ANSWER_STATUSES or (400 <= status < 500 and status != 429):
                    return status, got, body
                last = f"HTTP {status} from {full_url}: {body[:200]}"
            if attempt < retries:
                time.sleep(float(self.config.get("retry_wait_seconds", 0)) * (attempt + 1))
        raise FetchError(last)


# ------------------------------------------------------------------ helpers


def _json(text: str) -> Any:
    try:
        return json.loads(text)
    except (TypeError, ValueError) as error:
        raise ParseError(f"not JSON: {error}") from None


def _dict(obj: Any, what: str) -> dict:
    if not isinstance(obj, dict):
        raise ParseError(f"{what} is not a JSON object")
    return obj


def _list(obj: Any, what: str) -> list:
    if not isinstance(obj, list):
        raise ParseError(f"{what} is not a JSON array")
    return obj


def _str(obj: Any) -> str | None:
    return obj if isinstance(obj, str) and obj else None


def _int(obj: Any, what: str) -> int:
    if isinstance(obj, bool) or not isinstance(obj, int):
        raise ParseError(f"{what} is not an integer")
    return obj


def _strs(obj: Any) -> list[str]:
    if isinstance(obj, str):
        return [obj] if obj else []
    if isinstance(obj, list):
        return [x for x in obj if isinstance(x, str) and x]
    return []


_PROTEIN_SUB = re.compile(r"^p\.\(?([A-Z][a-z]{2})([1-9][0-9]*)([A-Z][a-z]{2}|=)\)?$")


def normalise_protein_change(text: str | None) -> str | None:
    """``p.(Arg130Gln)`` or ``p.Arg130Gln`` to ``p.Arg130Gln``; anything other than one
    amino-acid substitution written with three-letter codes gives None."""
    if not isinstance(text, str):
        return None
    m = _PROTEIN_SUB.match(text.strip())
    if not m or text.strip().count("(") != text.strip().count(")"):
        return None
    return f"p.{m.group(1)}{m.group(2)}{m.group(3)}"


# --------------------------------------------------------------- parsers: HGNC
# https://www.genenames.org/help/rest/ (read 2026-12-06): fetch/{field}/{term}, info;
# response.docs[] with hgnc_id, symbol, ensembl_gene_id, uniprot_ids, mgd_id.


def parse_hgnc(text: str) -> list[dict]:
    obj = _dict(_json(text), "HGNC answer")
    docs = _list(_dict(obj.get("response"), "HGNC response").get("docs"), "HGNC response.docs")
    out = []
    for doc in docs:
        if not isinstance(doc, dict) or not _str(doc.get("hgnc_id")) or not _str(doc.get("symbol")):
            raise ParseError("HGNC doc without hgnc_id or symbol")
        out.append({
            "hgnc_id": doc["hgnc_id"],
            "symbol": doc["symbol"],
            "ensembl_gene_id": _str(doc.get("ensembl_gene_id")),
            "uniprot_ids": _strs(doc.get("uniprot_ids")),
            "mgd_id": _strs(doc.get("mgd_id")),
            "status": _str(doc.get("status")),
        })
    return out


def parse_hgnc_info(text: str) -> str | None:
    return _str(_dict(_json(text), "HGNC info").get("lastModified"))


# --------------------------------------------------------------- parsers: IMPC
# https://www.mousephenotype.org/help/programmatic-data-access/ and
# https://www.ebi.ac.uk/mi/impc/solrdoc/ (read 2026-12-06): Solr select, wt=json,
# response.numFound and response.docs[].


def _solr(text: str) -> tuple[int, list[dict]]:
    obj = _dict(_json(text), "IMPC answer")
    resp = _dict(obj.get("response"), "IMPC response")
    n = _int(resp.get("numFound"), "IMPC numFound")
    docs = [d for d in _list(resp.get("docs"), "IMPC response.docs") if isinstance(d, dict)]
    return n, docs


def parse_impc_phenotypes(text: str) -> tuple[int, list[dict]]:
    n, docs = _solr(text)
    return n, [d for d in docs if _str(d.get("mp_term_id")) and _str(d.get("mp_term_name"))]


def parse_impc_viability(text: str) -> tuple[int, list[dict]]:
    n, docs = _solr(text)
    return n, [d for d in docs if impc_viability_outcome(d)]


def impc_viability_outcome(doc: dict) -> str | None:
    """Viability Outcome is in 'category' (IMPC_VIA_001), the IMPC_VIA_002 parameters in 'text_value'."""
    return _str(doc.get("category")) or _str(doc.get("text_value"))


def impc_viability_query(mgi_id: str, config: dict) -> str:
    params = " OR ".join(config["impc_viability_parameters"])
    return f'gene_accession_id:"{mgi_id}" AND parameter_stable_id:({params})'


# ----------------------------------------------------------- parsers: Alliance
# https://www.alliancegenome.org/openapi (read 2026-12-06): /api/releaseInfo,
# /api/gene/{id}/orthologs (response schema not described: 'type: object'; fields read
# from the real response), /api/gene/{id}/phenotypes (GenePhenotypeAnnotationDocument).


def parse_alliance_release(text: str) -> str | None:
    return _str(_dict(_json(text), "Alliance releaseInfo").get("releaseVersion"))


def parse_alliance_orthologs(text: str, species_by_taxon: dict) -> list[dict]:
    obj = _dict(_json(text), "Alliance orthologs")
    out = []
    for res in _list(obj.get("results"), "Alliance orthologs.results"):
        try:
            g = res["geneToGeneOrthologyGenerated"]
            o = g["objectGene"]
            oid = o["primaryExternalId"]
            taxon = o["taxon"]["curie"]
        except (KeyError, TypeError):
            raise ParseError("Alliance ortholog without objectGene identifier or taxon") from None
        if not isinstance(oid, str) or not isinstance(taxon, str):
            raise ParseError("Alliance ortholog identifier or taxon is not text")
        symbol = (o.get("geneSymbol") or {}).get("displayText") if isinstance(o.get("geneSymbol"), dict) else None
        conf = g.get("confidence") if isinstance(g, dict) else None
        out.append({
            "id": oid,
            "taxon": taxon,
            "species": species_by_taxon.get(taxon),
            "symbol": symbol if isinstance(symbol, str) else None,
            "confidence": conf.get("name") if isinstance(conf, dict) else None,
            "best_score": (g.get("isBestScore") or {}).get("name") if isinstance(g.get("isBestScore"), dict) else None,
        })
    return out


def parse_alliance_phenotypes(text: str) -> tuple[int, list[dict]]:
    obj = _dict(_json(text), "Alliance phenotypes")
    rows = []
    total = obj.get("total")
    if "results" not in obj and total == 0 and not isinstance(total, bool):
        # Seen on 2026-12-06: an orthologue with no annotation answers {"total":0,"returnedRecords":0,...}.
        return 0, []
    for res in _list(obj.get("results"), "Alliance phenotypes.results"):
        if not isinstance(res, dict):
            raise ParseError("Alliance phenotype result is not an object")
        statement = _str(res.get("phenotypeStatement"))
        if not statement:
            continue
        terms, providers = set(), set()
        for pa in res.get("primaryAnnotations") or []:
            if not isinstance(pa, dict):
                continue
            for term in pa.get("phenotypeTerms") or []:
                if isinstance(term, dict) and _str(term.get("curie")):
                    terms.add(term["curie"])
            dp = pa.get("dataProvider")
            if isinstance(dp, dict) and _str(dp.get("abbreviation")):
                providers.add(dp["abbreviation"])
        pubmed = sorted({x["referencedCurie"] for x in res.get("pubmedPublications") or [] if isinstance(x, dict) and _str(x.get("referencedCurie"))})
        rows.append({"statement": statement, "terms": sorted(terms), "providers": sorted(providers), "pubmed": pubmed})
    return (total if isinstance(total, int) and not isinstance(total, bool) else len(rows)), rows


# ------------------------------------------------------------ parsers: Monarch
# https://api-v3.monarchinitiative.org/openapi.json (read 2026-12-06): /version,
# /association (items[] with subject, object, object_label, object_taxon, negated; total),
# POST /semsim/multicompare (results with subject.id and similarity.subject_best_matches).


def parse_monarch_version(text: str) -> str | None:
    return _str(_dict(_json(text), "Monarch version").get("monarch_kg_version"))


def parse_monarch_associations(text: str) -> tuple[int, list[dict]]:
    obj = _dict(_json(text), "Monarch associations")
    items = []
    for it in _list(obj.get("items"), "Monarch associations.items"):
        if not isinstance(it, dict) or not _str(it.get("object")):
            raise ParseError("Monarch association without object")
        items.append(it)
    total = obj.get("total")
    return (total if isinstance(total, int) and not isinstance(total, bool) else len(items)), items


def monarch_orthologues(items: list[dict], gene_id: str, species_by_taxon: dict) -> dict[str, tuple[str, str]]:
    """Orthologues of ``gene_id`` in homology associations, read from either side.

    Monarch stores a homology pair once, with the human gene as subject or as object depending
    on the source (seen 2026-12-06: Xenbase and ZFIN rows have it as object). Returns
    {partner id: (species, label)} for the taxa in ``species_by_taxon``."""
    out: dict[str, tuple[str, str]] = {}
    for it in items:
        if it.get("subject") == gene_id:
            side = "object"
        elif it.get("object") == gene_id:
            side = "subject"
        else:
            continue
        partner = _str(it.get(side))
        species = species_by_taxon.get(it.get(f"{side}_taxon"))
        if partner and species:
            out.setdefault(partner, (species, _str(it.get(f"{side}_label")) or partner))
    return out


def parse_monarch_multicompare(text: str) -> dict[str, dict[str, dict]]:
    out: dict[str, dict[str, dict]] = {}
    for res in _list(_json(text), "Monarch multicompare"):
        if not isinstance(res, dict) or not isinstance(res.get("subject"), dict) or not _str(res["subject"].get("id")):
            raise ParseError("Monarch multicompare result without subject.id")
        sim = res.get("similarity")
        best = sim.get("subject_best_matches") if isinstance(sim, dict) else None
        matches = {}
        for hp, m in (best or {}).items() if isinstance(best, dict) else []:
            if isinstance(m, dict) and _str(m.get("match_target")) and _str(m.get("match_target_label")) and isinstance(m.get("score"), (int, float)):
                matches[hp] = {
                    "match_source_label": _str(m.get("match_source_label")),
                    "match_target": m["match_target"],
                    "match_target_label": m["match_target_label"],
                    "match_subsumer": _str(m.get("match_subsumer")),
                    "match_subsumer_label": _str(m.get("match_subsumer_label")),
                    "score": m["score"],
                }
        out[res["subject"]["id"]] = matches
        out[res["subject"]["id"]]["_set"] = {k: res.get(k) for k in ("score", "subject_to_object_score", "object_to_subject_score") if isinstance(res.get(k), (int, float))}
    return out


# ------------------------------------------------------------ parsers: UniProt
# https://www.uniprot.org/help/api_retrieve_entries, https://rest.uniprot.org/help/return_fields
# (read 2026-12-06): comments[] commentType FUNCTION with texts[].value; features[] type Domain
# with description and location.start/end.value. Release in header X-UniProt-Release.


def parse_uniprot(text: str) -> dict:
    obj = _dict(_json(text), "UniProt entry")
    if not _str(obj.get("primaryAccession")):
        raise ParseError("UniProt entry without primaryAccession")
    functions, domains = [], []
    for c in obj.get("comments") or []:
        if isinstance(c, dict) and c.get("commentType") == "FUNCTION":
            for t in c.get("texts") or []:
                if isinstance(t, dict) and _str(t.get("value")):
                    ev = [{k: e.get(k) for k in ("evidenceCode", "source", "id")} for e in t.get("evidences") or [] if isinstance(e, dict)]
                    functions.append({"text": t["value"], "evidences": ev})
    for f in obj.get("features") or []:
        if isinstance(f, dict) and f.get("type") == "Domain" and _str(f.get("description")):
            loc = f.get("location") if isinstance(f.get("location"), dict) else {}
            start = (loc.get("start") or {}).get("value") if isinstance(loc.get("start"), dict) else None
            end = (loc.get("end") or {}).get("value") if isinstance(loc.get("end"), dict) else None
            domains.append({"description": f["description"], "start": start if isinstance(start, int) else None, "end": end if isinstance(end, int) else None})
    return {"accession": obj["primaryAccession"], "functions": functions, "domains": domains}


# ----------------------------------------------------------------- parsers: GO
# https://api.geneontology.org/openapi.json (read 2026-12-06): /api/bioentity/gene/{id}/function,
# associations[] with object.id, object.label, object.category, evidence_type, reference,
# provided_by, negated. Experimental codes: https://geneontology.org/docs/guide-go-evidence-codes/


def parse_go(text: str) -> list[dict]:
    obj = _dict(_json(text), "GO answer")
    out = []
    for a in _list(obj.get("associations"), "GO associations"):
        if not isinstance(a, dict) or not isinstance(a.get("object"), dict) or not _str(a["object"].get("id")):
            raise ParseError("GO association without object.id")
        cat = a["object"].get("category")
        out.append({
            "go_id": a["object"]["id"],
            "label": _str(a["object"].get("label")),
            "aspect": cat[0] if isinstance(cat, list) and cat and isinstance(cat[0], str) else None,
            "evidence_type": _str(a.get("evidence_type")),
            "references": _strs(a.get("reference")),
            "provided_by": _strs(a.get("provided_by")),
            "negated": a.get("negated") is True,
        })
    return out


def go_experimental_terms(assocs: list[dict], codes: list[str], *, include_negated: bool) -> dict[str, dict]:
    terms: dict[str, dict] = {}
    for a in assocs:
        if a["evidence_type"] not in codes or not a["label"] or (a["negated"] and not include_negated):
            continue
        t = terms.setdefault(a["go_id"], {"label": a["label"], "aspect": a["aspect"], "evidence_codes": set(), "references": set(), "provided_by": set(), "negated": a["negated"]})
        t["evidence_codes"].add(a["evidence_type"])
        t["references"].update(a["references"])
        t["provided_by"].update(a["provided_by"])
    return {k: {**v, "evidence_codes": sorted(v["evidence_codes"]), "references": sorted(v["references"]), "provided_by": sorted(v["provided_by"])} for k, v in terms.items()}


# ----------------------------------------------------------- parsers: Reactome
# https://reactome.org/ContentService/v3/api-docs (read 2026-12-06): /data/database/version
# (text), /data/mapping/{resource}/{identifier}/pathways (404: no pathways found).


def parse_reactome_version(text: str) -> str | None:
    if not isinstance(text, str):
        raise ParseError("Reactome version is not text")
    value = text.strip()
    return value if re.fullmatch(r"[0-9]+", value) else None


def parse_reactome(text: str) -> list[dict]:
    out = []
    for p in _list(_json(text), "Reactome pathways"):
        if not isinstance(p, dict) or not _str(p.get("stId")) or not _str(p.get("displayName")):
            raise ParseError("Reactome pathway without stId or displayName")
        out.append({k: p.get(k) for k in ("stId", "stIdVersion", "displayName", "isInDisease", "isInferred", "speciesName", "releaseDate", "lastUpdatedDate")})
    return out


# ------------------------------------------------------------- parsers: IntAct
# PSICQUIC REST 1.4 (https://psicquic.github.io/PsicquicSpec_1_4_Rest.html) and MITAB 2.7
# (https://psicquic.github.io/MITAB27Format.html), read 2026-12-06. Columns used, 1-based:
# 1-2 identifiers A/B, 5-6 aliases A/B, 7 detection method, 9 publication identifiers,
# 10-11 taxids A/B, 12 interaction type, 14 interaction identifiers, 15 confidence, 36 negative.

_PAREN = re.compile(r"\(([^()]*)\)\s*$")


def _db_ids(cell: str, db: str) -> list[str]:
    return [x.split(":", 1)[1] for x in cell.split("|") if x.startswith(db + ":")]


def _alias(cell: str, kind: str) -> str | None:
    for x in cell.split("|"):
        if x.endswith(f"({kind})") and ":" in x:
            return x.split(":", 1)[1][: -len(kind) - 2]
    return None


def parse_mitab(text: str, accession: str) -> list[dict]:
    if not isinstance(text, str):
        raise ParseError("MITAB answer is not text")
    rows = []
    for line in text.split("\n"):
        if not line.strip():
            continue
        cols = line.rstrip("\r").split("\t")
        if len(cols) < 15:
            raise ParseError(f"MITAB line with {len(cols)} columns, fewer than the 15 used")
        if len(cols) >= 36 and cols[35].strip().lower() == "true":
            continue
        ids_a, ids_b = _db_ids(cols[0], "uniprotkb"), _db_ids(cols[1], "uniprotkb")
        a_mine = any(x == accession or x.startswith(accession + "-") for x in ids_a)
        b_mine = any(x == accession or x.startswith(accession + "-") for x in ids_b)
        if a_mine and (b_mine or cols[1].strip() in {"", "-"}):
            partner, alias = accession, cols[4]
        elif a_mine:
            partner, alias = (ids_b[0] if ids_b else cols[1]), cols[5]
        elif b_mine:
            partner, alias = (ids_a[0] if ids_a else cols[0]), cols[4]
        else:
            continue
        interaction_ids = _db_ids(cols[13], "intact")
        detection = _PAREN.search(cols[6])
        score = None
        for c in cols[14].split("|"):
            if c.startswith("intact-miscore:"):
                try:
                    score = float(c.split(":", 1)[1])
                except ValueError:
                    score = None
        rows.append({
            "interaction_id": interaction_ids[0] if interaction_ids else cols[13],
            "partner": partner,
            "partner_gene_name": _alias(alias, "gene name"),
            "interaction_type": cols[11],
            "detection_method": detection.group(1) if detection else cols[6],
            "pubmed": _db_ids(cols[8], "pubmed"),
            "taxid_a": cols[9],
            "taxid_b": cols[10],
            "miscore": score,
        })
    return rows


# ------------------------------------------------------------- parsers: MaveDB
# https://api.mavedb.org/openapi.json (read 2026-12-06): /genes/{symbol} (GeneResponse,
# scoreSets[]), /score-sets/{urn}/variants (LeanVariant: variantUrn, score, hgvsPro, mapped).


def parse_mavedb_gene(text: str) -> list[dict]:
    obj = _dict(_json(text), "MaveDB gene")
    out = []
    for s in _list(obj.get("scoreSets"), "MaveDB scoreSets"):
        if not isinstance(s, dict) or not _str(s.get("urn")):
            raise ParseError("MaveDB score set without urn")
        uniprot = []
        for tg in s.get("targetGenes") or []:
            for ext in (tg.get("externalIdentifiers") or []) if isinstance(tg, dict) else []:
                ident = ext.get("identifier") if isinstance(ext, dict) else None
                if isinstance(ident, dict) and ident.get("dbName") == "UniProt" and _str(ident.get("identifier")):
                    uniprot.append({"accession": ident["identifier"], "offset": ext.get("offset")})
        pubs = []
        for p in s.get("primaryPublicationIdentifiers") or []:
            if isinstance(p, dict) and _str(p.get("identifier")):
                pubs.append(f"{p.get('dbName')}:{p['identifier']}")
        lic = s.get("license")
        out.append({
            "urn": s["urn"],
            "title": _str(s.get("title")),
            "short_description": _str(s.get("shortDescription")),
            "published": _str(s.get("publishedDate")),
            "uniprot_targets": uniprot,
            "publications": pubs,
            "license": lic.get("shortName") if isinstance(lic, dict) else None,
        })
    return out


def parse_mavedb_variants(text: str) -> list[dict]:
    out = []
    for v in _list(_json(text), "MaveDB variants"):
        if not isinstance(v, dict) or not _str(v.get("variantUrn")):
            raise ParseError("MaveDB variant without variantUrn")
        out.append(v)
    return out


def mavedb_matches(variants: list[dict], score_set: dict, protein_change: str, accession: str | None) -> list[dict]:
    """Variants of a score set that are exactly ``protein_change`` on the gene's protein.

    The mapped protein HGVS, where MaveDB gives one, is the reference frame. Otherwise the
    score set's own numbering counts only when its target is the gene's UniProt accession
    with offset 0. Any other score set cannot be compared and gives nothing."""
    target_ok = accession is not None and any(t["accession"] == accession and t.get("offset") == 0 for t in score_set["uniprot_targets"])
    hits = []
    for v in variants:
        mapped = v.get("mapped") if isinstance(v.get("mapped"), dict) else {}
        mp = mapped.get("protein") if isinstance(mapped.get("protein"), dict) else None
        own = v.get("hgvsPro") if isinstance(v.get("hgvsPro"), dict) else None
        basis = None
        if mp and _str(mp.get("hgvs")):
            if mp["hgvs"].split(":")[-1] == protein_change:
                basis = f"mapped protein {mp['hgvs']}"
        elif target_ok and own and own.get("hgvs") == protein_change:
            basis = f"target numbering (UniProt {accession}, offset 0)"
        if basis and isinstance(v.get("score"), (int, float)) and not isinstance(v.get("score"), bool):
            hits.append({"variant_urn": v["variantUrn"], "score": v["score"], "hgvs": (mp or own)["hgvs"], "match_basis": basis, "clingen_allele_id": _str(v.get("clingenAlleleId"))})
    return sorted(hits, key=lambda h: h["variant_urn"])


def mavedb_lists_unconfirmed(variants: list[dict], protein_change: str) -> bool:
    """True when the score set names ``protein_change`` in its own numbering (hgvsPro).

    Used only for a set mavedb_matches gave nothing for: its numbering is not tied to the
    gene's protein, so the score is not reported, but the lookup says the set exists."""
    for v in variants:
        own = v.get("hgvsPro") if isinstance(v.get("hgvsPro"), dict) else None
        if own and own.get("hgvs") == protein_change:
            return True
    return False


# ------------------------------------------------------------- parsers: gnomAD
# GraphQL schema served by https://gnomad.broadinstitute.org/api (introspection, 2026-12-06):
# Query.gene(gene_id, reference_genome) -> Gene.gnomad_constraint (GnomadConstraint).

GNOMAD_QUERY = (
    "query GeneConstraint($gene_id: String!, $reference_genome: ReferenceGenomeId!) { "
    "gene(gene_id: $gene_id, reference_genome: $reference_genome) { gene_id symbol hgnc_id "
    "gnomad_constraint { exp_lof obs_lof oe_lof oe_lof_lower oe_lof_upper pli exp_mis obs_mis "
    "oe_mis oe_mis_lower oe_mis_upper mis_z exp_syn obs_syn oe_syn syn_z lof_z flags } } }"
)


def parse_gnomad(text: str) -> dict | None:
    """The constraint object, or None when gnomAD has the gene but no constraint. A gene
    gnomAD does not know is also None; GraphQL errors raise ParseError."""
    obj = _dict(_json(text), "gnomAD answer")
    if obj.get("errors"):
        msgs = [e.get("message") for e in obj["errors"] if isinstance(e, dict)] if isinstance(obj["errors"], list) else [str(obj["errors"])]
        raise ParseError(f"gnomAD GraphQL errors: {msgs}")
    data = _dict(obj.get("data"), "gnomAD data")
    gene = data.get("gene")
    if gene is None:
        return None
    gene = _dict(gene, "gnomAD gene")
    c = gene.get("gnomad_constraint")
    if c is None:
        return None
    return _dict(c, "gnomAD gnomad_constraint")


# -------------------------------------------------------------------- lookups


@dataclass
class Gene:
    gene_id: str
    gene_symbol: str
    ensembl_gene_id: str | None = None
    hgnc_id: str | None = None
    uniprot_ids: list[str] = field(default_factory=list)
    mgi_ids: list[str] = field(default_factory=list)
    variants: list[tuple[str | None, str | None]] = field(default_factory=list)  # (variant_key, hgvs_p)
    hgnc_error: str | None = None
    hgnc_date: str | None = None
    hgnc_absent: str | None = None


@dataclass
class Lookup:
    database: str
    status: str
    release: str | None
    retrieved: str | None
    detail: str | None
    facts: list[dict] = field(default_factory=list)

    def as_dict(self) -> dict:
        return {"database": self.database, "status": self.status, "release": self.release, "retrieved": self.retrieved, "detail": self.detail}


class Context:
    def __init__(self, transport: Transport, config: dict, hpo_ids: list[str]):
        self.t = transport
        self.config = config
        self.hpo_ids = sorted(set(hpo_ids))
        self._releases: dict[str, tuple[str | None, str | None]] = {}

    def base(self, db: str) -> str:
        return self.config["endpoints"][db]["base"]

    def record_url(self, db: str, ident: str) -> str | None:
        tmpl = self.config.get("record_urls", {}).get(db)
        return tmpl.format(id=ident) if tmpl else None

    def release(self, db: str, probe: Callable[[], tuple[str | None, str | None]]) -> tuple[str | None, str | None]:
        """(release, note) of a database, asked once per run."""
        if db not in self._releases:
            try:
                self._releases[db] = probe()
            except (FetchError, ParseError) as error:
                self._releases[db] = (None, f"release not read: {error}")
        return self._releases[db]


class _Collector:
    """Builds one lookup: remembers capture dates and failures of its requests."""

    def __init__(self, ctx: Context, db: str):
        self.ctx, self.db = ctx, db
        self.dates: list[str] = []
        self.failures: list[str] = []
        self.notes: list[str] = []

    def get(self, url: str, params: dict | None = None, json_body: Any = None, method: str = "GET", accept: str = "application/json") -> Response:
        r = self.ctx.t.request(method, url, params, json_body, accept)
        self.dates.append(r.captured)
        return r

    def result(self, facts: list[dict], *, found_detail: str | None = None, empty_detail: str) -> Lookup:
        release, note = RELEASES[self.db](self.ctx) if self.db in RELEASES else (None, None)
        notes = list(self.notes) + ([note] if note else [])
        retrieved = max(self.dates) if self.dates else None
        if self.failures:
            detail = f"{len(self.failures)} request(s) failed: " + "; ".join(self.failures[:3]) + (f" (and {len(self.failures) - 3} more)" if len(self.failures) > 3 else "")
            return Lookup(self.db, "error", release, retrieved or self.ctx.t.today, "; ".join([detail] + notes), facts)
        status = "found" if facts else "not_found"
        detail = found_detail if facts else empty_detail
        return Lookup(self.db, status, release, retrieved, "; ".join([d for d in [detail] + notes if d]) or None, facts)


def _fact(db: str, category: str, species: str | None, statement: str, data: dict, record_id: str, url: str | None, release: str | None, retrieved: str, published: str | None = None, hpo_ids: list[str] | None = None, variant_key: str | None = None) -> dict:
    fact = {
        "fact_id": "",
        "category": category,
        "species": species,
        "statement": statement,
        "data": data,
        "variant_key": variant_key,
        "hpo_ids": sorted(set(hpo_ids or [])),
        "source": {"database": db, "record_id": record_id, "url": url, "release": release, "retrieved": retrieved, "published": published},
    }
    return fact


def _partial_date(value: Any) -> str | None:
    if isinstance(value, str) and re.fullmatch(r"[0-9]{4}(-(0[1-9]|1[0-2])(-(0[1-9]|[12][0-9]|3[01]))?)?", value[:10]):
        return value[:10]
    return None


def not_queried(db: str, detail: str) -> Lookup:
    return Lookup(db, "not_queried", None, None, detail)


# --- release probes (one request per database per run)


def _release_hgnc(ctx: Context):
    return ctx.release("HGNC", lambda: (parse_hgnc_info(ctx.t.request("GET", f"{ctx.base('HGNC')}/info").body), None))


def _release_alliance(ctx: Context):
    return ctx.release("Alliance", lambda: (parse_alliance_release(ctx.t.request("GET", f"{ctx.base('Alliance')}/releaseInfo").body), None))


def _release_monarch(ctx: Context):
    return ctx.release("Monarch", lambda: (parse_monarch_version(ctx.t.request("GET", f"{ctx.base('Monarch')}/version").body), None))


def _release_reactome(ctx: Context):
    return ctx.release("Reactome", lambda: (parse_reactome_version(ctx.t.request("GET", f"{ctx.base('Reactome')}/data/database/version", accept="text/plain").body), None))


def _no_release(db: str, why: str):
    return lambda ctx: (None, why)


RELEASES: dict[str, Callable[[Context], tuple[str | None, str | None]]] = {
    "HGNC": _release_hgnc,
    "Alliance": _release_alliance,
    "Monarch": _release_monarch,
    "Reactome": _release_reactome,
    "IMPC": _no_release("IMPC", "the IMPC Solr API states no data release"),
    "GO": _no_release("GO", "the GO API states no release"),
    "IntAct": _no_release("IntAct", "PSICQUIC states its software version, not the IntAct data release"),
    "MaveDB": _no_release("MaveDB", "MaveDB states its API version, not a data release"),
    "gnomAD": _no_release("gnomAD", "the gnomAD API does not state which gnomAD version its GRCh38 constraint comes from"),
}


def _uniprot_release(ctx: Context, headers: dict) -> str | None:
    return _str(headers.get("x-uniprot-release"))


# --- the lookups


def lookup_hgnc(ctx: Context, gene: Gene) -> Lookup:
    """The HGNC record was fetched while resolving the gene (resolve_gene)."""
    release, note = _release_hgnc(ctx)
    if gene.hgnc_error:
        return Lookup("HGNC", "error", release, gene.hgnc_date or ctx.t.today, gene.hgnc_error)
    if gene.hgnc_absent:
        return Lookup("HGNC", "not_found", release, gene.hgnc_date, gene.hgnc_absent)
    detail = f"{gene.hgnc_id}; UniProt {', '.join(gene.uniprot_ids) or 'none'}; MGI {', '.join(gene.mgi_ids) or 'none'}; Ensembl {gene.ensembl_gene_id or 'none'}"
    return Lookup("HGNC", "found", release, gene.hgnc_date, detail + (f"; {note}" if note else ""))


def _needs(gene: Gene, what: str, db: str) -> Lookup | None:
    """A lookup that needs an identifier HGNC supplies: error when HGNC failed, not_queried when HGNC has none."""
    have = {"mgi": gene.mgi_ids, "uniprot": gene.uniprot_ids, "ensembl": [gene.ensembl_gene_id] if gene.ensembl_gene_id else [], "hgnc": [gene.hgnc_id] if gene.hgnc_id else []}[what]
    if have:
        return None
    label = {"mgi": "an MGI identifier", "uniprot": "a UniProt accession", "ensembl": "an Ensembl gene identifier", "hgnc": "an HGNC identifier"}[what]
    if gene.hgnc_error:
        return Lookup(db, "error", None, None, f"needs {label}, which the failed HGNC lookup should have given")
    return not_queried(db, f"HGNC lists no {label[label.index(' ') + 1:]} for this gene")


def _paged(col: _Collector, fetch: Callable[[int], tuple[int, list]], what: str) -> list:
    """Pages of size page_size until the total is reached or max_pages."""
    size, out, page = int(col.ctx.config["page_size"]), [], 0
    while True:
        total, items = fetch(page)
        out.extend(items)
        page += 1
        if len(out) >= total or not items:
            return out
        if page >= int(col.ctx.config["max_pages"]):
            col.notes.append(f"{what}: stopped after {page} pages of {size}, {len(out)} of {total} records read")
            return out


def lookup_impc(ctx: Context, gene: Gene) -> Lookup:
    """IMPC Solr cores genotype-phenotype and experiment (docs: mousephenotype.org/help/programmatic-data-access, ebi.ac.uk/mi/impc/solrdoc; read 2026-12-06)."""
    missing = _needs(gene, "mgi", "IMPC")
    if missing:
        return missing
    col = _Collector(ctx, "IMPC")
    base, size = ctx.base("IMPC"), int(ctx.config["page_size"])
    facts = []
    for mgi in gene.mgi_ids:
        try:
            docs = _paged(col, lambda page: parse_impc_phenotypes(col.get(f"{base}/genotype-phenotype/select", {"q": f'marker_accession_id:"{mgi}"', "wt": "json", "rows": str(size), "start": str(page * size), "fl": ctx.config["impc_phenotype_fields"]}).body), f"IMPC phenotypes of {mgi}")
            for d in docs:
                data = {k: d.get(k) for k in ctx.config["impc_phenotype_fields"].split(",") if d.get(k) is not None}
                data["statement_field"] = "genotype-phenotype mp_term_name"
                facts.append(_fact("IMPC", "model_phenotype", "mouse", d["mp_term_name"], data, str(d.get("doc_id") or mgi), ctx.record_url("IMPC", mgi), None, col.dates[-1]))
        except (FetchError, ParseError) as error:
            col.failures.append(f"phenotypes of {mgi}: {error}")
        try:
            docs = _paged(col, lambda page: parse_impc_viability(col.get(f"{base}/experiment/select", {"q": impc_viability_query(mgi, ctx.config), "wt": "json", "rows": str(size), "start": str(page * size), "fl": ctx.config["impc_viability_fields"]}).body), f"IMPC viability of {mgi}")
            for d in docs:
                data = {k: d.get(k) for k in ctx.config["impc_viability_fields"].split(",") if d.get(k) is not None}
                data["statement_field"] = "experiment category" if _str(d.get("category")) else "experiment text_value"
                facts.append(_fact("IMPC", "model_viability", "mouse", impc_viability_outcome(d), data, str(d.get("observation_id") or mgi), ctx.record_url("IMPC", mgi), None, col.dates[-1]))
        except (FetchError, ParseError) as error:
            col.failures.append(f"viability of {mgi}: {error}")
    return col.result(facts, empty_detail=f"IMPC holds no phenotype call and no viability record for {', '.join(gene.mgi_ids)}; not a normal phenotype")


def lookup_alliance(ctx: Context, gene: Gene) -> Lookup:
    """Alliance API /gene/{id}/orthologs and /gene/{id}/phenotypes (OpenAPI www.alliancegenome.org/openapi, read 2026-12-06)."""
    missing = _needs(gene, "hgnc", "Alliance")
    if missing:
        return missing
    col = _Collector(ctx, "Alliance")
    base, size = ctx.base("Alliance"), int(ctx.config["page_size"])
    release = _release_alliance(ctx)[0]
    try:
        orth = parse_alliance_orthologs(col.get(f"{base}/gene/{gene.hgnc_id}/orthologs", {"limit": str(size)}).body, ctx.config["species_by_taxon"])
    except (FetchError, ParseError) as error:
        col.failures.append(f"orthologues: {error}")
        return col.result([], empty_detail="")
    facts, seen = [], set()
    for o in sorted(orth, key=lambda x: x["id"]):
        if not o["species"] or o["id"] in seen:
            continue
        seen.add(o["id"])
        try:

            def fetch(page, oid=o["id"]):
                resp = col.get(f"{base}/gene/{oid}/phenotypes", {"limit": str(size), "page": str(page + 1)})
                if resp.status == 404:
                    return 0, []
                return parse_alliance_phenotypes(resp.body)

            for row in _paged(col, fetch, f"Alliance phenotypes of {o['id']}"):
                data = {"orthologue_id": o["id"], "orthologue_symbol": o["symbol"], "taxon": o["taxon"], "orthology_confidence": o["confidence"], "phenotype_terms": row["terms"], "data_providers": row["providers"], "pubmed": row["pubmed"], "statement_field": "phenotypeStatement"}
                facts.append(_fact("Alliance", "model_phenotype", o["species"], row["statement"], data, o["id"], ctx.record_url("Alliance", o["id"]), release, col.dates[-1]))
        except (FetchError, ParseError) as error:
            col.failures.append(f"phenotypes of {o['id']}: {error}")
    asked = ", ".join(sorted(seen)) or "none of the listed species"
    return col.result(facts, found_detail=f"orthologues asked: {asked}", empty_detail=f"no phenotype annotation for the orthologues ({asked})")


def lookup_monarch(ctx: Context, gene: Gene) -> Lookup:
    """Monarch v3 /association and POST /semsim/multicompare (OpenAPI api-v3.monarchinitiative.org/openapi.json, read 2026-12-06)."""
    if not ctx.hpo_ids:
        return not_queried("Monarch", "no patient HPO terms were given, so there is nothing to match")
    missing = _needs(gene, "hgnc", "Monarch")
    if missing:
        return missing
    col = _Collector(ctx, "Monarch")
    base, size = ctx.base("Monarch"), int(ctx.config["page_size"])
    release = _release_monarch(ctx)[0]
    species_map = ctx.config["species_by_taxon"]
    try:
        homol = _paged(col, lambda page: parse_monarch_associations(col.get(f"{base}/association", {"entity": gene.hgnc_id, "category": "biolink:GeneToGeneHomologyAssociation", "limit": str(size), "offset": str(page * size)}).body), "Monarch homology")
    except (FetchError, ParseError) as error:
        col.failures.append(f"orthologues: {error}")
        return col.result([], empty_detail="")
    targets = monarch_orthologues(homol, gene.hgnc_id, species_map)
    if ctx.config.get("monarch_include_human"):
        targets[gene.hgnc_id] = ("human", gene.gene_symbol)
    object_sets = []
    for oid in sorted(targets):
        try:
            items = _paged(col, lambda page, oid=oid: parse_monarch_associations(col.get(f"{base}/association", {"subject": oid, "category": "biolink:GeneToPhenotypicFeatureAssociation", "limit": str(size), "offset": str(page * size), "compact": "true"}).body), f"Monarch phenotypes of {oid}")
        except (FetchError, ParseError) as error:
            col.failures.append(f"phenotypes of {oid}: {error}")
            continue
        phen = sorted({i["object"] for i in items if i.get("negated") is not True})
        if phen:
            object_sets.append({"id": oid, "label": targets[oid][1], "phenotypes": phen})
    if not object_sets:
        return col.result([], empty_detail=f"no orthologue of the listed species has a phenotype in Monarch ({', '.join(sorted(targets)) or 'no orthologue'})")
    body = {"subjects": ctx.hpo_ids, "object_sets": object_sets, "metric": ctx.config["monarch_metric"]}
    try:
        resp = col.get(f"{base}/semsim/multicompare", json_body=body, method="POST")
        matches = parse_monarch_multicompare(resp.body)
    except (FetchError, ParseError) as error:
        col.failures.append(f"semsim multicompare: {error}")
        return col.result([], empty_detail="")
    facts = []
    for oid, per_term in sorted(matches.items()):
        if oid not in targets:
            continue
        sp, label = targets[oid]
        set_scores = per_term.get("_set", {})
        for hp in sorted(k for k in per_term if k != "_set"):
            m = per_term[hp]
            data = {"orthologue_id": oid, "orthologue_label": label, "patient_term": hp, "patient_term_label": m["match_source_label"], "match_target": m["match_target"], "match_subsumer": m["match_subsumer"], "match_subsumer_label": m["match_subsumer_label"], "score": m["score"], "metric": ctx.config["monarch_metric"], "set_scores": set_scores, "statement_field": "subject_best_matches match_target_label"}
            facts.append(_fact("Monarch", "phenotype_match", sp, m["match_target_label"], data, oid, ctx.record_url("Monarch", oid), release, resp.captured, hpo_ids=[hp]))
    return col.result(facts, found_detail=f"best matches of {len(ctx.hpo_ids)} patient terms against {len(object_sets)} orthologue phenotype sets", empty_detail="Monarch returned no best match")


def lookup_uniprot(ctx: Context, gene: Gene) -> Lookup:
    """UniProtKB REST /uniprotkb/{accession} (uniprot.org/help/api_retrieve_entries, read 2026-12-06)."""
    missing = _needs(gene, "uniprot", "UniProt")
    if missing:
        return missing
    col = _Collector(ctx, "UniProt")
    facts, release, absent = [], None, []
    for acc in gene.uniprot_ids:
        try:
            r = col.get(f"{ctx.base('UniProt')}/{acc}", {"format": "json", "fields": ctx.config["uniprot_fields"]})
            if r.status == 404:
                absent.append(acc)
                continue
            release = _uniprot_release(ctx, r.headers) or release
            parsed = parse_uniprot(r.body)
            for fn in parsed["functions"]:
                facts.append(_fact("UniProt", "protein_function", None, fn["text"], {"accession": acc, "evidences": fn["evidences"], "statement_field": "comments[FUNCTION].texts.value"}, acc, ctx.record_url("UniProt", acc), None, r.captured))
            for d in parsed["domains"]:
                facts.append(_fact("UniProt", "protein_domain", None, d["description"], {"accession": acc, "start": d["start"], "end": d["end"], "statement_field": "features[Domain].description"}, acc, ctx.record_url("UniProt", acc), None, r.captured))
        except (FetchError, ParseError) as error:
            col.failures.append(f"{acc}: {error}")
    for f in facts:
        f["source"]["release"] = release
    lk = col.result(facts, empty_detail=f"no FUNCTION comment and no Domain feature in {', '.join(gene.uniprot_ids)}" + (f"; not in UniProt: {', '.join(absent)}" if absent else ""))
    lk.release = release
    return lk


def lookup_go(ctx: Context, gene: Gene) -> Lookup:
    """GO API /bioentity/gene/{id}/function (api.geneontology.org/openapi.json, read 2026-12-06); experimental codes only."""
    missing = _needs(gene, "hgnc", "GO")
    if missing:
        return missing
    col = _Collector(ctx, "GO")
    size = int(ctx.config["page_size"])
    url = f"{ctx.base('GO')}/bioentity/gene/{gene.hgnc_id}/function"
    try:
        def fetch(page):
            items = parse_go(col.get(url, {"rows": str(size), "start": str(page * size)}).body)
            # The GO API returns no total: a full page means there may be another.
            return (page * size + len(items) + (1 if len(items) == size else 0)), items
        assoc = _paged(col, fetch, "GO annotations")
    except (FetchError, ParseError) as error:
        col.failures.append(str(error))
        return col.result([], empty_detail="")
    terms = go_experimental_terms(assoc, ctx.config["go_experimental_evidence_codes"], include_negated=bool(ctx.config["go_include_negated"]))
    facts = []
    for go_id, t in sorted(terms.items()):
        data = {"go_id": go_id, "aspect": t["aspect"], "evidence_codes": t["evidence_codes"], "references": t["references"], "provided_by": t["provided_by"], "negated": t["negated"], "statement_field": "associations.object.label"}
        facts.append(_fact("GO", "go_annotation", None, t["label"], data, go_id, f"{url}?rows={size}&start=0", None, col.dates[-1]))
    return col.result(facts, found_detail=f"{len(terms)} terms with an experimental evidence code, of {len({a['go_id'] for a in assoc})} annotated", empty_detail=f"{len(assoc)} annotations, none with an experimental evidence code")


def lookup_reactome(ctx: Context, gene: Gene) -> Lookup:
    """Reactome ContentService /data/mapping/UniProt/{acc}/pathways (OpenAPI reactome.org/ContentService/v3/api-docs, read 2026-12-06)."""
    missing = _needs(gene, "uniprot", "Reactome")
    if missing:
        return missing
    col = _Collector(ctx, "Reactome")
    release = _release_reactome(ctx)[0]
    facts, seen = [], set()
    for acc in gene.uniprot_ids:
        try:
            r = col.get(f"{ctx.base('Reactome')}/data/mapping/UniProt/{acc}/pathways", {"species": ctx.config["reactome_species"]})
            if r.status == 404:
                continue
            for p in parse_reactome(r.body):
                if p["stId"] in seen:
                    continue
                seen.add(p["stId"])
                data = {**p, "accession": acc, "statement_field": "displayName"}
                facts.append(_fact("Reactome", "pathway", None, p["displayName"], data, p["stId"], ctx.record_url("Reactome", p["stId"]), release, r.captured, published=_partial_date(p.get("releaseDate"))))
        except (FetchError, ParseError) as error:
            col.failures.append(f"{acc}: {error}")
    return col.result(facts, empty_detail=f"Reactome maps {', '.join(gene.uniprot_ids)} to no human pathway")


def lookup_intact(ctx: Context, gene: Gene) -> Lookup:
    """IntAct through PSICQUIC REST 1.4, MITAB 2.7 (psicquic.github.io, read 2026-12-06); direct interactions only."""
    missing = _needs(gene, "uniprot", "IntAct")
    if missing:
        return missing
    col = _Collector(ctx, "IntAct")
    size = int(ctx.config["page_size"])
    facts, seen = [], set()
    for acc in gene.uniprot_ids:
        miql = f'id:{acc} AND type:"{ctx.config["intact_interaction_type"]}"'
        url = f"{ctx.base('IntAct')}/query/{urllib.parse.quote(miql, safe='')}"
        try:
            def fetch(page):
                text = col.get(url, {"format": "tab27", "firstResult": str(page * size), "maxResults": str(size)}, accept="text/plain").body
                lines = [x for x in text.split("\n") if x.strip()]
                return (page * size + len(lines) + (1 if len(lines) == size else 0)), parse_mitab(text, acc)
            for row in _paged(col, fetch, f"IntAct rows of {acc}"):
                if row["interaction_id"] in seen:
                    continue
                seen.add(row["interaction_id"])
                data = {**row, "accession": acc, "statement_field": "MITAB 2.7 column 12 (interaction type)"}
                facts.append(_fact("IntAct", "interaction", None, row["interaction_type"], data, row["interaction_id"], ctx.record_url("IntAct", row["interaction_id"]), None, col.dates[-1]))
        except (FetchError, ParseError) as error:
            col.failures.append(f"{acc}: {error}")
    return col.result(facts, empty_detail=f"IntAct has no direct interaction for {', '.join(gene.uniprot_ids)}")


def lookup_mavedb(ctx: Context, gene: Gene) -> Lookup:
    """MaveDB /genes/{symbol} and /score-sets/{urn}/variants (OpenAPI api.mavedb.org/openapi.json, read 2026-12-06)."""
    changes = sorted({(vk, normalise_protein_change(hp)) for vk, hp in gene.variants if normalise_protein_change(hp)}, key=lambda x: (x[1], x[0] or ""))
    if not changes:
        given = sorted({hp for _, hp in gene.variants if hp})
        why = f"no single amino-acid substitution in three-letter HGVS among {given}" if given else "no protein change was given"
        return not_queried("MaveDB", why)
    if not gene.hgnc_id and gene.hgnc_error:
        return Lookup("MaveDB", "error", None, None, "needs the HGNC symbol and UniProt accession, which the failed HGNC lookup should have given")
    col = _Collector(ctx, "MaveDB")
    base = ctx.base("MaveDB")
    try:
        r = col.get(f"{base}/genes/{gene.gene_symbol}", {"limit": str(ctx.config["mavedb_max_score_sets"]), "offset": "0"})
        sets = [] if r.status == 404 else parse_mavedb_gene(r.body)
    except (FetchError, ParseError) as error:
        col.failures.append(f"score sets of {gene.gene_symbol}: {error}")
        return col.result([], empty_detail="")
    accession = gene.uniprot_ids[0] if gene.uniprot_ids else None
    facts: list[dict] = []
    unconfirmed: dict[str, list[str]] = {}
    for s in sorted(sets, key=lambda x: x["urn"]):
        try:
            rv = col.get(f"{base}/score-sets/{s['urn']}/variants")
            variants = parse_mavedb_variants(rv.body)
        except (FetchError, ParseError) as error:
            col.failures.append(f"{s['urn']}: {error}")
            continue
        for vk, change in changes:
            hits = mavedb_matches(variants, s, change, accession)
            if not hits and mavedb_lists_unconfirmed(variants, change):
                unconfirmed.setdefault(change, []).append(s["urn"])
            for h in hits:
                data = {"score_set_urn": s["urn"], "score_set_title": s["title"], "protein_change": change, "score": h["score"], "variant_urn": h["variant_urn"], "hgvs": h["hgvs"], "match_basis": h["match_basis"], "clingen_allele_id": h["clingen_allele_id"], "publications": s["publications"], "license": s["license"], "statement_field": "scoreSet.title"}
                facts.append(_fact("MaveDB", "variant_assay", None, s["title"] or s["urn"], data, h["variant_urn"], ctx.record_url("MaveDB", s["urn"]), None, rv.captured, published=_partial_date(s["published"]), variant_key=vk))
    asked = ", ".join(c for _, c in changes)
    n_hit = len({f["data"]["score_set_urn"] for f in facts})
    for change, urns in sorted(unconfirmed.items()):
        col.notes.append(f"{len(urns)} more score sets list {change} in their own numbering, which MaveDB does not tie to the gene's protein (no mapped HGVS, no UniProt target at offset 0); their scores are not reported: {', '.join(urns)}")
    return col.result(facts, found_detail=f"{asked} scored in {n_hit} of the {len(sets)} MaveDB score sets of {gene.gene_symbol}", empty_detail=f"{asked} has no score in the {len(sets)} MaveDB score sets of {gene.gene_symbol}")


def lookup_gnomad(ctx: Context, gene: Gene) -> Lookup:
    """gnomAD GraphQL gene.gnomad_constraint (schema by introspection of gnomad.broadinstitute.org/api, 2026-12-06). Context only."""
    missing = _needs(gene, "ensembl", "gnomAD")
    if missing:
        return missing
    col = _Collector(ctx, "gnomAD")
    body = {"query": GNOMAD_QUERY, "variables": {"gene_id": gene.ensembl_gene_id, "reference_genome": ctx.config["gnomad_reference_genome"]}}
    try:
        r = col.get(ctx.base("gnomAD"), json_body=body, method="POST")
        constraint = parse_gnomad(r.body)
    except (FetchError, ParseError) as error:
        col.failures.append(str(error))
        return col.result([], empty_detail="")
    facts = []
    if constraint is not None:
        data = {"constraint": constraint, "reference_genome": ctx.config["gnomad_reference_genome"], "context_only": ctx.config["gnomad_constraint_role"] == "context", "statement_field": "gene.gnomad_constraint, compact JSON"}
        facts.append(_fact("gnomAD", "gene_constraint", None, json.dumps(constraint, separators=(",", ":"), ensure_ascii=False), data, gene.ensembl_gene_id, ctx.record_url("gnomAD", gene.ensembl_gene_id), None, r.captured))
    return col.result(facts, found_detail="shown as context; not scored by default", empty_detail=f"gnomAD has no constraint for {gene.ensembl_gene_id} on {ctx.config['gnomad_reference_genome']}")


LOOKUPS: dict[str, Callable[[Context, Gene], Lookup]] = {
    "HGNC": lookup_hgnc,
    "IMPC": lookup_impc,
    "Alliance": lookup_alliance,
    "Monarch": lookup_monarch,
    "UniProt": lookup_uniprot,
    "GO": lookup_go,
    "Reactome": lookup_reactome,
    "IntAct": lookup_intact,
    "MaveDB": lookup_mavedb,
    "gnomAD": lookup_gnomad,
}

NAMESPACES = {
    "HGNC": "https://rest.genenames.org",
    "IMPC": "https://www.ebi.ac.uk",
    "Alliance": "https://www.alliancegenome.org",
    "Monarch": "https://api-v3.monarchinitiative.org",
    "UniProt": "https://rest.uniprot.org",
    "GO": "https://api.geneontology.org",
    "Reactome": "https://reactome.org",
    "IntAct": "https://www.ebi.ac.uk",
    "MaveDB": "https://api.mavedb.org",
    "gnomAD": "https://gnomad.broadinstitute.org",
}


# ---------------------------------------------------------- gene resolution


class ResolveError(Exception):
    pass


def resolve_gene(ctx: Context, token: str) -> tuple[dict, str]:
    """HGNC record for a symbol, an HGNC identifier or an Ensembl gene identifier.

    A symbol is looked up as an approved symbol, then as a previous symbol, then as an
    alias; a previous symbol or alias must name exactly one gene. Returns (record, capture
    date). Raises ResolveError when HGNC names no gene or several, FetchError or
    ParseError when HGNC cannot be asked."""
    base = ctx.base("HGNC")
    if re.fullmatch(r"HGNC:[1-9][0-9]*", token):
        fields = ["hgnc_id"]
    elif re.fullmatch(r"ENSG[0-9]{11}", token):
        fields = ["ensembl_gene_id"]
    else:
        fields = ["symbol", "prev_symbol", "alias_symbol"]
    for f in fields:
        r = ctx.t.request("GET", f"{base}/fetch/{f}/{urllib.parse.quote(token, safe=':')}")
        docs = parse_hgnc(r.body)
        if len(docs) == 1:
            return docs[0], r.captured
        if len(docs) > 1:
            raise ResolveError(f"HGNC {f} {token} names {len(docs)} genes: {', '.join(d['symbol'] for d in docs)}")
    raise ResolveError(f"HGNC names no gene {token} (looked up as {', '.join(fields)})")
