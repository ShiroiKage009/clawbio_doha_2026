"""Service clients of literature-evidence: one transport, and a parser per response layout.

Every address, parameter and field name was read from the service's own documentation,
OpenAPI description or a real response; ``litev_defaults.json`` names the page and the
date (2026-12-06) for each service. Nothing here decides what counts as evidence.

A failed request raises ``FetchError`` and a payload in another layout raises
``ParseError``. Callers turn both into the lookup status ``error``; neither is ever read
as "nothing found".
"""

from __future__ import annotations

import hashlib
import html
import json
import re
import time
import unicodedata
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass
from datetime import date
from pathlib import Path
from typing import Any, Callable

SERVICES = ("europepmc", "pubtator3", "litvar2", "clinvar")


class FetchError(Exception):
    """A request got no usable answer: network failure, server error, or no recording."""


class ParseError(ValueError):
    """A payload is not in the layout the service's documentation or a real response showed."""


# ----------------------------------------------------------------- transport


def request_key(method: str, url: str, params: dict | None) -> str:
    """Key of one request: method, URL without query, and parameters whatever their order."""
    canon = {"method": method.upper(), "url": url, "params": sorted((str(k), str(v)) for k, v in (params or {}).items())}
    return hashlib.sha256(json.dumps(canon, sort_keys=True, ensure_ascii=False).encode("utf-8")).hexdigest()[:24]


def quote_path(segment: str) -> str:
    """One path segment, percent-encoded as LitVar2's own examples are (litvar%40rs113488022%23%23)."""
    return urllib.parse.quote(segment, safe="")


@dataclass
class Response:
    status: int
    body: str
    captured: str
    url: str


def _urllib_http(method: str, full_url: str, headers: dict, timeout: float) -> tuple[int, str, str]:
    req = urllib.request.Request(full_url, headers=headers, method=method)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return resp.status, resp.headers.get("Content-Type", ""), resp.read().decode("utf-8", "replace")
    except urllib.error.HTTPError as error:
        return error.code, (error.headers or {}).get("Content-Type", ""), error.read().decode("utf-8", "replace")


def service_of(url: str) -> str:
    if "europepmc" in url:
        return "europepmc"
    if "pubtator3" in url:
        return "pubtator3"
    if "litvar2" in url:
        return "litvar2"
    return "clinvar"


class Transport:
    """Live HTTP with an optional cache, or replay of recorded responses.

    ``mode="live"`` asks the service; with ``cache_dir`` an answer (HTTP 200, 400 or 404:
    the service spoke, and the caller decides what a 400 or 404 means) is stored with its request and capture date, and reused. ``mode="replay"`` reads only
    ``replay_dir`` and raises FetchError for a request that was never recorded. A
    recording is found by its request, never by its file name.
    """

    ANSWERS = (200, 400, 404)

    def __init__(self, mode: str, *, replay_dir: Path | None = None, cache_dir: Path | None = None, config: dict, today: str | None = None, http: Callable | None = None):
        if mode not in {"live", "replay"}:
            raise ValueError(f"unknown transport mode {mode!r}")
        if mode == "replay" and replay_dir is None:
            raise ValueError("replay needs a folder of recorded responses")
        self.mode = mode
        self.config = config
        self.today = today or date.today().isoformat()
        self.http = http or _urllib_http
        self.cache_dir = Path(cache_dir) if cache_dir else None
        self.used: list[str] = []
        self.hosts: set[str] = set()
        self._last: dict[str, float] = {}
        self._index: dict[str, Path] = {}
        for folder in (replay_dir if mode == "replay" else None, self.cache_dir):
            if folder and Path(folder).is_dir():
                for path in sorted(Path(folder).glob("*.json")):
                    try:
                        req = json.loads(path.read_text(encoding="utf-8"))["request"]
                        self._index.setdefault(request_key(req["method"], req["url"], req.get("params")), path)
                    except (ValueError, KeyError, TypeError):
                        continue
        if self.cache_dir:
            self.cache_dir.mkdir(parents=True, exist_ok=True)

    def request(self, method: str, url: str, params: dict | None = None) -> Response:
        params = {str(k): str(v) for k, v in (params or {}).items()}
        key = request_key(method, url, params)
        full_url = url + ("?" + urllib.parse.urlencode(sorted(params.items())) if params else "")
        if key in self._index:
            rec = json.loads(self._index[key].read_text(encoding="utf-8"))
            self.used.append(self._index[key].name)
            return Response(int(rec["status"]), rec["body"], rec["captured"], full_url)
        if self.mode == "replay":
            raise FetchError(f"no recorded response for {method} {full_url}")
        status, content_type, body = self._live(method, url, full_url)
        if status not in self.ANSWERS:
            raise FetchError(f"HTTP {status} from {full_url}: {body[:200]}")
        if self.cache_dir:
            rec = {"service": service_of(url), "request": {"method": method.upper(), "url": url, "params": params}, "captured": self.today, "status": status,
                   "content_type": content_type, "licence": None, "trimmed": None, "body": body}
            path = self.cache_dir / f"{key}.json"
            path.write_text(json.dumps(rec, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
            self._index[key] = path
        return Response(status, body, self.today, full_url)

    def _live(self, method: str, url: str, full_url: str) -> tuple[int, str, str]:
        host = urllib.parse.urlsplit(url).netloc
        self.hosts.add(host)
        intervals = self.config.get("min_interval_seconds", {})
        wait = float(intervals.get(host, intervals.get("default", 0.0)))
        headers = {"User-Agent": self.config.get("user_agent", "clawbio"), "Accept": "application/json"}
        retries = int(self.config.get("retries", 0))
        last = ""
        for attempt in range(retries + 1):
            elapsed = time.monotonic() - self._last.get(host, float("-inf"))
            if elapsed < wait:
                time.sleep(wait - elapsed)
            self._last[host] = time.monotonic()
            try:
                status, content_type, body = self.http(method.upper(), full_url, headers, float(self.config.get("timeout_seconds", 60)))
            except (OSError, ValueError) as error:
                last = f"network failure for {full_url}: {error}"
            else:
                if status in self.ANSWERS or (400 <= status < 500 and status != 429):
                    return status, content_type, body
                last = f"HTTP {status} from {full_url}: {body[:200]}"
            if attempt < retries:
                time.sleep(float(self.config.get("retry_wait_seconds", 0)) * (attempt + 1))
        raise FetchError(last)


# ------------------------------------------------------------------- helpers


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


def _int(obj: Any, what: str) -> int:
    if isinstance(obj, bool):
        raise ParseError(f"{what} is not a count")
    if isinstance(obj, int):
        return obj
    if isinstance(obj, str) and obj.isdigit():
        return int(obj)
    raise ParseError(f"{what} is not a count")


def _str(obj: Any) -> str | None:
    return obj if isinstance(obj, str) and obj.strip() else None


def _id(obj: Any) -> str | None:
    """A PubMed-style identifier as a string without leading zeros, or None."""
    if isinstance(obj, bool):
        return None
    if isinstance(obj, int) and obj > 0:
        return str(obj)
    if isinstance(obj, str) and obj.isdigit() and int(obj) > 0:
        return str(int(obj))
    return None


_ISO_DAY = re.compile(r"^([0-9]{4})-(0[1-9]|1[0-2])-(0[1-9]|[12][0-9]|3[01])")


def iso_day(text: Any) -> str | None:
    """``2024-02-26`` from ``2024-02-26`` or ``2024-02-26T00:00:00Z``; None for anything else."""
    match = _ISO_DAY.match(text) if isinstance(text, str) else None
    return match.group(0) if match else None


def plain_text(obj: Any, tags: tuple | list) -> str | None:
    """Title or abstract of a Europe PMC record without its markup: the service writes
    tags as entities in a title (``&lt;i&gt;``) and as tags in an abstract (``<h4>``).

    Only a whole tag whose name is in ``tags`` is markup (``<i>``, ``</h4>``, ``<br/>``).
    Anything else between a ``<`` and a ``>`` is text and stays: ``BMI < 18 and age > 5``,
    ``(p < 0.01) ... c.884G > C``. The text is what quotes are checked against."""
    if not isinstance(obj, str):
        return None
    text = html.unescape(html.unescape(obj))
    names = [re.escape(t) for t in sorted(tags, key=len, reverse=True) if isinstance(t, str) and t]
    if names:
        text = re.sub(r"</?(?:" + "|".join(names) + r")\s*/?>", " ", text, flags=re.IGNORECASE)
    text = " ".join(text.split())
    return text or None


# ------------------------------------------------------- parsers: Europe PMC
# OpenAPI: https://www.ebi.ac.uk/europepmc/webservices/rest/v3/api-docs (read 2026-12-06).
# Response fields as a real core response showed them that day: hitCount,
# resultList.result[] with pmid, pmcid, doi, title, abstractText, firstPublicationDate,
# pubTypeList.pubType[], isOpenAccess, license, journalInfo.journal.title.


def parse_epmc_search(text: str, markup_tags: tuple | list) -> dict:
    """Records of a core search answer. ``markup_tags`` are the tag names removed from
    title and abstract (``europepmc_markup_tags`` of the defaults file)."""
    obj = _dict(_json(text), "Europe PMC answer")
    hit_count = _int(obj.get("hitCount"), "Europe PMC hitCount")
    results = _list(_dict(obj.get("resultList"), "Europe PMC resultList").get("result"), "Europe PMC resultList.result")
    records = []
    for res in results:
        res = _dict(res, "Europe PMC result")
        pmid = _id(res.get("pmid"))
        if pmid is None:
            continue
        pub_types = res.get("pubTypeList", {}).get("pubType", []) if isinstance(res.get("pubTypeList"), dict) else []
        journal = res.get("journalInfo", {}).get("journal", {}) if isinstance(res.get("journalInfo"), dict) else {}
        records.append({
            "pmid": pmid,
            "pmcid": _str(res.get("pmcid")),
            "doi": _str(res.get("doi")),
            "title": plain_text(res.get("title"), markup_tags),
            "abstract": plain_text(res.get("abstractText"), markup_tags),
            "first_publication_date": iso_day(res.get("firstPublicationDate")),
            "pub_types": [p for p in pub_types if isinstance(p, str)] if isinstance(pub_types, list) else [],
            "is_open_access": res.get("isOpenAccess") == "Y",
            "licence": _str(res.get("license")),
            "journal": _str(journal.get("title")) if isinstance(journal, dict) else None,
        })
    return {"hit_count": hit_count, "records": records}


# --------------------------------------------------------- parsers: PubTator3
# API page: https://www.ncbi.nlm.nih.gov/research/pubtator3/api (read 2026-12-06).
# Layouts as real responses showed them that day.


def parse_pubtator_autocomplete(text: str) -> list[dict]:
    out = []
    for item in _list(_json(text), "PubTator3 autocomplete answer"):
        item = _dict(item, "PubTator3 entity")
        if not _str(item.get("_id")):
            raise ParseError("PubTator3 entity without _id")
        out.append({"id": item["_id"], "name": _str(item.get("name")), "biotype": _str(item.get("biotype")), "db": _str(item.get("db")), "db_id": _str(item.get("db_id"))})
    return out


def parse_pubtator_search(text: str) -> dict:
    """Count, PMIDs and, where a result carries one, its title (``results[].title``, read
    in 79 search answers on 2026-12-06)."""
    obj = _dict(_json(text), "PubTator3 search answer")
    count = _int(obj.get("count"), "PubTator3 count")
    pmids, titles = [], {}
    for res in _list(obj.get("results"), "PubTator3 results"):
        pmid = _id(_dict(res, "PubTator3 result").get("pmid"))
        if pmid is None:
            raise ParseError("PubTator3 result without pmid")
        pmids.append(pmid)
        if _str(res.get("title")):
            titles[pmid] = res["title"]
    return {"count": count, "pmids": pmids, "titles": titles}


def parse_pubtator_bioc(text: str) -> list[dict]:
    """Documents of a biocjson export: pmid, pmcid, date and the passages with their
    section_type and type. ``full_text`` is true when a passage lies outside title and abstract."""
    docs = _list(_dict(_json(text), "PubTator3 export").get("PubTator3"), "PubTator3 export list")
    out = []
    for doc in docs:
        doc = _dict(doc, "PubTator3 document")
        pmid = _id(doc.get("pmid"))
        if pmid is None:
            raise ParseError("PubTator3 document without pmid")
        passages = []
        for index, passage in enumerate(_list(doc.get("passages"), "PubTator3 passages")):
            passage = _dict(passage, "PubTator3 passage")
            body = passage.get("text")
            if not isinstance(body, str):
                raise ParseError("PubTator3 passage without text")
            infons = passage.get("infons") if isinstance(passage.get("infons"), dict) else {}
            # a full-text passage names its section in section_type; a passage of a record with
            # title and abstract only has just type ('title', 'abstract'); seen 2026-12-06
            section = _str(infons.get("section_type")) or _str(infons.get("type")) or ("TITLE" if index == 0 else "UNKNOWN")
            if body.strip():
                passages.append({"n": index, "section": section.upper(), "type": _str(infons.get("type")) or "", "text": body})
        out.append({"pmid": pmid, "pmcid": _str(doc.get("pmcid")), "date": iso_day(doc.get("date")), "journal": _str(doc.get("journal")), "passages": passages,
                    "full_text": any(p["section"] not in {"TITLE", "ABSTRACT"} for p in passages)})
    return out


# ----------------------------------------------------------- parsers: LitVar2
# API page: https://www.ncbi.nlm.nih.gov/research/litvar2/api (read 2026-12-06).


def parse_litvar_autocomplete(text: str) -> list[dict]:
    out = []
    for item in _list(_json(text), "LitVar2 autocomplete answer"):
        item = _dict(item, "LitVar2 variant")
        if not _str(item.get("_id")):
            raise ParseError("LitVar2 variant without _id")
        genes = item.get("gene")
        out.append({"id": item["_id"], "rsid": _str(item.get("rsid")), "genes": [g for g in genes if isinstance(g, str)] if isinstance(genes, list) else [],
                    "name": _str(item.get("name")), "hgvs": _str(item.get("hgvs")), "pmids_count": item.get("pmids_count") if isinstance(item.get("pmids_count"), int) else None})
    return out


def parse_litvar_publications(text: str) -> dict:
    obj = _dict(_json(text), "LitVar2 publications answer")
    pmids = [_id(p) for p in _list(obj.get("pmids"), "LitVar2 pmids")]
    if any(p is None for p in pmids):
        raise ParseError("LitVar2 pmids holds something that is not a PMID")
    pmcids = [p for p in obj.get("pmcids", []) if isinstance(p, str)] if isinstance(obj.get("pmcids"), list) else []
    count = obj.get("pmids_count")
    return {"pmids": pmids, "pmcids": pmcids, "count": count if isinstance(count, int) and not isinstance(count, bool) else len(pmids)}


# ----------------------------------------------------------- parsers: ClinVar
# E-utilities: https://dataguide.nlm.nih.gov/eutilities/utilities.html (read 2026-12-06);
# layouts of esearch and esummary (db=clinvar, retmode=json) as real responses showed them.


def parse_esearch(text: str) -> dict:
    result = _dict(_dict(_json(text), "esearch answer").get("esearchresult"), "esearchresult")
    count = _int(result.get("count"), "esearch count")
    ids = [_id(i) for i in _list(result.get("idlist"), "esearch idlist")]
    if any(i is None for i in ids):
        raise ParseError("esearch idlist holds something that is not an identifier")
    return {"count": count, "ids": ids}


def parse_clinvar_esummary(text: str) -> list[dict]:
    result = _dict(_dict(_json(text), "esummary answer").get("result"), "esummary result")
    out = []
    for uid in _list(result.get("uids"), "esummary uids"):
        rec = _dict(result.get(uid), f"esummary record {uid}")
        variation_id = _id(rec.get("uid"))
        if variation_id is None:
            raise ParseError("ClinVar record without uid")
        germline = rec.get("germline_classification") if isinstance(rec.get("germline_classification"), dict) else {}
        sets = [s for s in rec.get("variation_set", []) if isinstance(s, dict)] if isinstance(rec.get("variation_set"), list) else []
        first = sets[0] if len(sets) == 1 else {}
        locations = {}
        for loc in first.get("variation_loc", []) if isinstance(first.get("variation_loc"), list) else []:
            if isinstance(loc, dict) and _str(loc.get("assembly_name")) and _str(loc.get("chr")) and _id(loc.get("start")):
                locations.setdefault(loc["assembly_name"], {"chr": loc["chr"], "start": int(loc["start"])})
        genes = [g.get("symbol") for g in rec.get("genes", []) if isinstance(g, dict) and _str(g.get("symbol"))] if isinstance(rec.get("genes"), list) else []
        # variation_set[].variation_xrefs[] {db_source, db_id} and variation_set[].aliases[], as the
        # esummary of Variation 12474 showed them on 2026-12-06: db_source "dbSNP", db_id without "rs"
        xrefs = first.get("variation_xrefs") if isinstance(first.get("variation_xrefs"), list) else []
        dbsnp = [f"rs{x['db_id']}" for x in xrefs if isinstance(x, dict) and x.get("db_source") == "dbSNP" and _id(x.get("db_id"))]
        aliases = [a.strip() for a in first.get("aliases", []) if _str(a)] if isinstance(first.get("aliases"), list) else []
        changes = [c.strip() for c in rec.get("protein_change", "").split(",") if c.strip()] if isinstance(rec.get("protein_change"), str) else []
        out.append({
            "variation_id": variation_id,
            "accession": _str(rec.get("accession")),
            "title": _str(rec.get("title")),
            "classification": _str(germline.get("description")),
            "review_status": _str(germline.get("review_status")),
            "last_evaluated": _str(germline.get("last_evaluated")),
            "protein_changes": changes,
            "cdna_change": _str(first.get("cdna_change")),
            "dbsnp_ids": sorted(set(dbsnp)),
            "aliases": sorted(set(aliases)),
            "spdi": _str(first.get("canonical_spdi")),
            "locations": locations,
            "genes": genes,
            "variant_type": _str(rec.get("obj_type")),
        })
    return out


# ------------------------------------------------------------ variant helpers

# Three-letter to one-letter amino-acid codes, copied from Biopython 1.88
# (Bio.Data.IUPACData.protein_letters_3to1); a test compares the two.
AMINO_3_TO_1 = {"Ala": "A", "Cys": "C", "Asp": "D", "Glu": "E", "Phe": "F", "Gly": "G", "His": "H", "Ile": "I", "Lys": "K", "Leu": "L", "Met": "M", "Asn": "N",
                "Pro": "P", "Gln": "Q", "Arg": "R", "Ser": "S", "Thr": "T", "Val": "V", "Trp": "W", "Tyr": "Y"}
# HGVS writes a stop as Ter or *, and a frameshift as fs; older papers write X for a stop.
_STOP = ("Ter", "*", "X")
_PROTEIN = re.compile(r"^p\.\(?([A-Z][a-z]{2})([1-9][0-9]*)([A-Z][a-z]{2}|\*|fs)(?:(?:Ter|\*)[0-9?]*)?\)?$")


def protein_change(text: str | None) -> dict | None:
    """``p.(Ser252Trp)`` as reference residue, position and alternative. One residue only:
    a substitution, a stop (``Ter`` or ``*``) or a frameshift (``fs``). Anything else is None."""
    if not isinstance(text, str):
        return None
    text = text.strip()
    match = _PROTEIN.match(text)
    if not match or text.count("(") != text.count(")"):
        return None
    ref, pos, alt = match.group(1), int(match.group(2)), match.group(3)
    if alt == "*":
        alt = "Ter"
    if ref not in AMINO_3_TO_1 or (alt not in AMINO_3_TO_1 and alt not in ("Ter", "fs")):
        return None
    return {"ref": ref, "pos": pos, "alt": alt}


_CDNA = re.compile(r"^c\.[0-9*+\-_]+(?:[ACGT]>[ACGT]|del[ACGT]*|dup[ACGT]*|ins[ACGT]+|delins[ACGT]+)$")
_RSID = re.compile(r"^rs[1-9][0-9]*$")


def variant_spellings(hgvs_c: str | None, hgvs_p: str | None, rs_id: str | None) -> list[str]:
    """The ways a paper may write the variant, from the names the candidate carries.
    Empty when the candidate carries no usable name: such a variant cannot be searched."""
    names: set[str] = set()
    if isinstance(hgvs_c, str) and _CDNA.match(hgvs_c.strip()):
        cdna = hgvs_c.strip()
        names.update({cdna, cdna[2:]})
    change = protein_change(hgvs_p)
    if change:
        ref3, pos, alt3 = change["ref"], change["pos"], change["alt"]
        ref1 = AMINO_3_TO_1[ref3]
        if alt3 == "fs":
            pairs = [(ref3, "fs"), (ref1, "fs")]
        elif alt3 == "Ter":
            pairs = [(ref3, stop) for stop in _STOP] + [(ref1, stop) for stop in ("*", "X")]
        else:
            pairs = [(ref3, alt3), (ref1, AMINO_3_TO_1[alt3])]
        for ref, alt in pairs:
            names.update({f"p.{ref}{pos}{alt}", f"{ref}{pos}{alt}", f"p.({ref}{pos}{alt})"})
    if isinstance(rs_id, str) and _RSID.match(rs_id.strip()):
        names.add(rs_id.strip())
    return sorted(names)


def coding_spellings(hgvs_c: str | None) -> list[str]:
    """The coding change as a paper writes it: ``c.884G>C`` and the bare ``884G>C``. Empty
    for anything that is not a coding (c.) name."""
    if isinstance(hgvs_c, str) and _CDNA.match(hgvs_c.strip()):
        cdna = hgvs_c.strip()
        return sorted({cdna, cdna[2:]})
    return []


# Where a coding change ends and a longer name begins. From the HGVS Nomenclature,
# https://hgvs-nomenclature.org/stable/ (its page versions/ says "Version 21.1 is current"),
# read 2026-12-14:
# - recommendations/general/, "Characters used": "`+` (plus) is used in nucleotide
#   numbering; `c.123+45A>G`", "`-` (hyphen-minus) is used in nucleotide numbering", "`*`
#   (asterisk) is used in nucleotide numbering", "`_` (underscore) is used to indicate a
#   range; `g.12345_12678del`", "`[ ]` (square brackets) are used for alleles". The same
#   page: "a letter prefix is mandatory to indicate the type of reference sequence used",
#   c for a coding DNA reference sequence, g, m, n, o, p and r for the other types.
# - background/numbering/: nucleotides upstream of the start codon are 'c.-1, c.-2', those
#   downstream of the stop codon 'c.*1, c.*2', those of an intron 'c.87+1' and 'c.88-1',
#   and of an intron in a UTR 'c.-85+1', 'c.*37+1'.
# - recommendations/DNA/: a substitution is position, reference, ">", alternative
#   (substitution/); a deletion or duplication is a position or a range and "del" or "dup"
#   (deletion/, duplication/); "delins" and "ins" are followed by a sequence (delins/,
#   insertion/), which may carry a repeat count in square brackets ('insN[12]', 'A[26]');
#   alleles are written 'c.[2376G>C;3103del]', 'c.[2376G>C];[3103del]' (alleles/).
# So the number that opens a coding change is part of a longer position when a digit or one
# of HGVS_POSITION_MARKS stands before it, and the edit that closes it is part of a longer
# allele when a letter or digit follows, or a repeat count follows an inserted sequence.
HGVS_POSITION_MARKS = "+-*_"
HGVS_CODING_TYPE = "c"   # of c, g, m, n, o, p, r: the only type that numbers a coding sequence


def _is_position_mark(char: str) -> bool:
    """One of HGVS_POSITION_MARKS, or a character a printed text may set for the hyphen-
    minus: any dash (Unicode general category Pd) and U+2212 MINUS SIGN, as Python's
    unicodedata gives them. Not HGVS, which writes the hyphen-minus only; a project prior."""
    return char in HGVS_POSITION_MARKS or unicodedata.category(char) == "Pd" or unicodedata.name(char, "") == "MINUS SIGN"


def _coding_occurrences(text: str, coding_names: list[str]) -> list[tuple[int, int, bool]]:
    """Every place where the characters of a coding change stand in the text, as (start,
    end, whole): ``whole`` says that they are the name itself there and not part of a
    longer position, a longer allele or a name on another reference sequence type (the
    rules above). Places are those of the change without its ``c.``, in the text as given;
    spaces around ``>`` are ignored, as in ``mentions``."""
    found: dict[tuple[int, int], bool] = {}
    for name in coding_names:
        body = name[2:] if name.startswith("c.") else name
        if not body:
            continue
        pattern = " *> *".join(re.escape(part) for part in body.split(">"))
        for match in re.finditer(f"(?=({pattern}))", text):
            start, end = match.span(1)
            found[(start, end)] = found.get((start, end), False) or _is_whole_name(text, start, end, body)
    return sorted((start, end, whole) for (start, end), whole in found.items())


def _is_whole_name(text: str, start: int, end: int, body: str) -> bool:
    after = text[end] if end < len(text) else " "
    if after.isalnum():
        return False  # more of the allele (c.100delinsAT, c.100delA), or another base or word
    if after == "[" and "ins" in body:
        return False  # a repeat count after an inserted sequence
    if start and text[start - 1] == "[":
        start -= 1    # the first allele of an allele bracket stands for what is written before the bracket
    before = text[start - 1] if start else " "
    if before.isalnum() or _is_position_mark(before):
        return False  # a longer number, or the offset, the UTR position or the range end of another position
    if before == ".":
        prefix = text[start - 2] if start >= 2 else " "
        earlier = text[start - 3] if start >= 3 else " "
        if prefix.casefold() == HGVS_CODING_TYPE:
            return not earlier.isalnum()
        return not prefix.isalnum()  # the end of a sentence before a bare name; g., n. and the others are other reference types
    return True


def coding_change_spans(text: str, coding_names: list[str]) -> list[tuple[int, int]]:
    """Where the text holds the coding change itself, as (start, end) of the change without
    its ``c.``. ``coding_names`` come from ``coding_spellings``. The bare form counts after
    ``c.`` or ``C.`` or standing alone, never after another reference prefix (``g.884G>C``
    is a genomic name), never as part of a longer position (``c.1884G>C``, ``c.-884G>C``,
    ``c.*884G>C``, ``c.12+884G>C``, ``c.12-884G>C``, the end of a range) or of a longer
    allele (``c.884delinsAT`` for ``c.884del``), and never for another base."""
    if not isinstance(text, str):
        return []
    return [(start, end) for start, end, whole in _coding_occurrences(text, coding_names) if whole]


def mentions_coding(text: str, coding_names: list[str]) -> bool:
    """True when the text holds the coding change itself (``coding_change_spans``)."""
    return bool(coding_change_spans(text, coding_names))


def _name_around(text: str, start: int, end: int, reach: int = 30) -> str:
    """The name a place of ``_coding_occurrences`` is part of, for a reason a person reads:
    the characters around it up to the next white space, without closing punctuation."""
    left = start
    while left and not text[left - 1].isspace() and start - left < reach:
        left -= 1
    right = end
    while right < len(text) and not text[right].isspace() and right - end < reach:
        right += 1
    return text[left:right].lstrip("(").rstrip(".,;:)")


def quote_holds_coding_change(quote: str, passage: str, coding_names: list[str]) -> tuple[bool, list[str]]:
    """Whether a quote holds the coding change where it stands in its passage: at one of
    the places where the passage holds the quote, the passage writes the change whole
    (``coding_change_spans``) inside the quote. The quote alone cannot show that: cut two
    characters into ``c.2100A>G`` it reads ``100A>G``. With False, the second value lists
    the longer names of the passage that the quote holds the characters of the change in
    (empty when the quote does not hold them at all, or is not in the passage)."""
    if not (isinstance(quote, str) and isinstance(passage, str) and quote):
        return False, []
    found = _coding_occurrences(passage, coding_names)
    longer: set[str] = set()
    at = passage.find(quote)
    while at != -1:
        inside = [(start, end, whole) for start, end, whole in found if at <= start and end <= at + len(quote)]
        if any(whole for _, _, whole in inside):
            return True, []
        longer.update(_name_around(passage, start, end) for start, end, _ in inside)
        at = passage.find(quote, at + 1)
    return False, sorted(longer)


_TITLE_PROTEIN = re.compile(r"\((p\.[A-Za-z0-9*?=_]+)\)\s*$")
_RS_IN_TEXT = re.compile(r"(?<![A-Za-z0-9])rs[1-9][0-9]*(?![A-Za-z0-9])")


def clinvar_names(record: dict) -> dict:
    """Names of the allele a parsed ClinVar record gives, for searching only: the coding
    change (``cdna_change``, which the service writes bare or after a transcript), the
    protein change at the end of the title (``NM_...(GENE):c.X (p.Yyy)``), dbSNP numbers
    (the record's cross-references, and any ``rs`` number an alias spells) and the aliases
    as they stand. A name here is never evidence: an rsID covers every allele at its site."""
    coding = []
    cdna = record.get("cdna_change")
    if isinstance(cdna, str):
        tail = cdna.strip().rsplit(":", 1)[-1]
        if _CDNA.match(tail):
            coding.append(tail)
    protein = []
    match = _TITLE_PROTEIN.search(record.get("title") or "")
    if match and protein_change(match.group(1)):
        protein.append(match.group(1))
    aliases = [a for a in record.get("aliases") or [] if isinstance(a, str) and a.strip()]
    rs_ids = set(r for r in record.get("dbsnp_ids") or [] if isinstance(r, str) and _RSID.match(r))
    for alias in aliases:
        rs_ids.update(_RS_IN_TEXT.findall(alias))
    return {"coding": sorted(set(coding)), "protein": sorted(set(protein)), "rs_ids": sorted(rs_ids), "aliases": sorted(set(aliases))}


def mentions(text: str, spellings: list[str]) -> bool:
    """True when the text holds one of the spellings as a whole token: not inside a longer
    word or number, so ``S252W`` is not found in ``S2520W`` or ``PS252W``. Spaces around
    ``>`` are ignored: fetched full text prints ``c.1012C > T`` for ``c.1012C>T`` (PMID
    33320377 as PubTator3 served it on 2026-12-06). Nothing else is normalised."""
    if not isinstance(text, str):
        return False
    text = re.sub(r" *> *", ">", text)
    for name in spellings:
        for match in re.finditer(re.escape(name), text):
            before = text[match.start() - 1] if match.start() else " "
            after = text[match.end()] if match.end() < len(text) else " "
            if not (before.isalnum() or after.isalnum()):
                return True
    return False


def minimal_allele(pos0: int, ref: str, alt: str) -> tuple[int, str, str]:
    """An allele without the bases its two spellings share: shared last bases are dropped
    first, then shared first bases (the start moves right by one for each)."""
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while ref and alt and ref[0] == alt[0]:
        ref, alt, pos0 = ref[1:], alt[1:], pos0 + 1
    return pos0, ref, alt


_KEY = re.compile(r"^([1-9]|1[0-9]|2[0-2]|X|Y|MT)-([1-9][0-9]*)-([ACGTN]+)-([ACGTN]+)$")
_SPDI = re.compile(r"^([A-Z]{2}_[0-9]+\.[0-9]+):([0-9]+):([ACGTN]*):([ACGTN]*)$")


def key_minimal(variant_key: str) -> tuple[str, int, str, str] | None:
    """Contig and minimal allele (0-based start) of a sequence variant key; None for a
    symbolic allele or anything that is not a key."""
    match = _KEY.match(variant_key) if isinstance(variant_key, str) else None
    if not match:
        return None
    return (match.group(1),) + minimal_allele(int(match.group(2)) - 1, match.group(3), match.group(4))


def spdi_minimal(spdi: str) -> tuple[int, str, str] | None:
    """Minimal allele (0-based start) of an SPDI expression; the sequence accession is left out."""
    match = _SPDI.match(spdi) if isinstance(spdi, str) else None
    if not match:
        return None
    return minimal_allele(int(match.group(2)), match.group(3), match.group(4))


def clinvar_record_is_variant(record: dict, variant_key: str, genome_build: str) -> bool:
    """True when a parsed ClinVar record is exactly the allele of ``variant_key``.

    The record's canonical SPDI gives the allele on GRCh38; its locations give the
    chromosome and, for GRCh37, the shift between the two builds' start positions. Another
    allele at the same position is not the variant.
    """
    wanted = key_minimal(variant_key)
    have = spdi_minimal(record.get("spdi") or "")
    grch38 = (record.get("locations") or {}).get("GRCh38")
    if wanted is None or have is None or not grch38:
        return False
    pos0, ref, alt = have
    chrom = grch38["chr"]
    if genome_build == "GRCh37":
        grch37 = record["locations"].get("GRCh37")
        if not grch37:
            return False
        chrom, pos0 = grch37["chr"], pos0 + grch37["start"] - grch38["start"]
    elif genome_build != "GRCh38":
        return False
    return wanted == (chrom, pos0, ref, alt)
