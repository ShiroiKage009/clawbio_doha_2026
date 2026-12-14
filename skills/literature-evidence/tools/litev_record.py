"""Record real responses of the four public services for the fixtures in recorded/.

    uv run python skills/literature-evidence/tools/litev_record.py \
        --candidates skills/literature-evidence/demo/candidates.tsv \
        --hpo-terms skills/literature-evidence/demo/hpo_terms.tsv \
        --config skills/literature-evidence/demo/demo_config.json \
        --extra skills/literature-evidence/tools/litev_fixture_requests.json \
        --cutoff 1996-01-01 --exclude pmid:43017432 \
        --out skills/literature-evidence/recorded

It runs the skill's own retrieval against the live services, trims every answer and runs
again on the trimmed answers until a run asks for nothing new, so that a replay of the
folder is complete. Then it deletes the recordings no replay uses.

Trimming keeps the layout the parsers read and removes bulk. Text of an article is kept
only when Europe PMC's own ``license`` field for it is in OPEN_LICENCES; of any other
article PubTator3's export keeps only the title. Each file keeps its request, capture
date and licence status. Only gene symbols, variant names, positions and HPO labels are
sent.

A Europe PMC record whose ``license`` field is not in OPEN_LICENCES does not stay in the
folder at all (user decision of 6 December 2026): ``synthesize_europepmc`` replaces it
with a synthetic row in the same layout, under a made-up identifier, and the request
for that identifier's text is answered with the recorded answer PubTator3 gave for a
PMID it did not hold. ``NOTICE.md`` is written from the recordings.

    uv run python skills/literature-evidence/tools/litev_record.py --notice-only --out skills/literature-evidence/recorded
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parents[1]
OPEN_LICENCES = {"cc by"}  # the value Europe PMC's license field held for CC BY articles on 2026-12-06
KEPT_RESULTS = 8
KEPT_PASSAGES = 80

SYNTHETIC_TITLE = "Synthetic fixture record"
SYNTHETIC_NOTE = "synthetic: see NOTICE.md"

LICENCE = {
    "europepmc": "Europe PMC's terms page was not readable (europepmc.org answered HTTP 403 on 2026-12-06). By the user's decision of 6 December 2026 a record is kept only where its own license field is 'cc by'; every other record is a synthetic row in the same layout (NOTICE.md)",
    "pubtator3": "NCBI public domain notice for the service's own data (https://ftp.ncbi.nlm.nih.gov/pub/lu/PubTator3/README.txt, read 2026-12-06). Article text belongs to its publisher or authors; it is kept only where Europe PMC's license field for the article is 'cc by', otherwise only the title",
    "litvar2": "NCBI public domain notice (https://ftp.ncbi.nlm.nih.gov/pub/lu/LitVar/README.txt, read 2026-12-06)",
    "clinvar": "NCBI policies, 'Molecular Data Usage': 'NCBI itself places no restrictions on the use or distribution of the data contained therein' (https://www.ncbi.nlm.nih.gov/home/about/policies/, read 2026-12-06)",
}


def _load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def _pick(obj: dict, names: tuple) -> dict:
    return {k: obj[k] for k in names if k in obj}


# ------------------------------------------------------------ synthetic rows


def synthetic_pmid(real_pmid: str) -> str:
    """The made-up identifier that stands for one article: nine digits starting with 99,
    far above any PMID in use, and the same for the same article in every answer, so that
    an article found by two searches is still found by two."""
    number = int(hashlib.sha256(f"clawbio-synthetic-fixture:{real_pmid}".encode("utf-8")).hexdigest(), 16) % 10**7
    return f"99{number:07d}"


def is_synthetic_pmid(pmid: str) -> bool:
    return isinstance(pmid, str) and len(pmid) == 9 and pmid.startswith("99") and pmid.isdigit()


def _synthetic_result(res: dict) -> dict:
    """A synthetic row in the layout of a trimmed core result. Of the record it replaces
    it keeps the year alone, so that an answer to a date-range query stays in its range."""
    fake = synthetic_pmid(str(res.get("pmid") or res.get("id")))
    year = str(res.get("firstPublicationDate") or "")[:4] or str(res.get("pubYear") or "")
    out = {"id": fake, "source": "MED", "pmid": fake, "title": f"{SYNTHETIC_TITLE} {fake}.", "authorString": "Synthetic A."}
    if year.isdigit():
        out.update(pubYear=str(res.get("pubYear") or year), firstPublicationDate=f"{year}-01-01")
    out.update(pubTypeList={"pubType": ["Journal Article"]}, isOpenAccess="N", journalInfo={"journal": {"title": "Synthetic fixture journal"}})
    return out


def synthesize_europepmc(body: str) -> tuple[str, int]:
    """The answer with every result whose ``license`` is not in OPEN_LICENCES replaced by
    a synthetic row, and how many were replaced. A row that is synthetic already stays."""
    try:
        obj = json.loads(body)
        results = obj["resultList"]["result"]
    except (ValueError, KeyError, TypeError):
        return body, 0
    replaced = 0
    for index, res in enumerate(results):
        if not isinstance(res, dict) or res.get("license") in OPEN_LICENCES or is_synthetic_pmid(str(res.get("pmid"))):
            continue
        results[index] = _synthetic_result(res)
        replaced += 1
    return (json.dumps(obj, ensure_ascii=False), replaced) if replaced else (body, 0)


def synthesize_folder(folder: Path) -> int:
    """Replace the records without an open licence in every Europe PMC recording, and write
    the PubTator3 answer for each synthetic identifier. Returns the number of rows replaced."""
    total, fakes = 0, set()
    for path in sorted(folder.glob("*.json")):
        rec = json.loads(path.read_text(encoding="utf-8"))
        if rec["service"] != "europepmc":
            continue
        rec["body"], replaced = synthesize_europepmc(rec["body"])
        try:
            results = json.loads(rec["body"])["resultList"]["result"]
        except (ValueError, KeyError, TypeError):
            results = []
        mine = sorted(str(r["pmid"]) for r in results if is_synthetic_pmid(str(r.get("pmid"))))
        fakes.update(mine)
        note = f"{len(mine)} of {len(results)} results are synthetic rows that stand for records whose license field is not 'cc by' ({SYNTHETIC_NOTE})" if mine else None
        if replaced or rec.get("licence") != LICENCE["europepmc"] or rec.get("note") != note:
            rec["licence"] = LICENCE["europepmc"]
            if note:
                rec["note"] = note
            else:
                rec.pop("note", None)
            path.write_text(json.dumps(rec, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
        total += replaced
    _write_absent_answers(folder, fakes)
    return total


def _write_absent_answers(folder: Path, fakes: set[str]) -> None:
    """For each synthetic identifier, the PubTator3 export answer of a PMID the service
    does not hold: a copy of a recorded real one, under the synthetic request."""
    clients = _load("litev_clients")
    template, have = None, set()
    for path in sorted(folder.glob("*.json")):
        rec = json.loads(path.read_text(encoding="utf-8"))
        if rec["service"] == "pubtator3" and "/export/" in rec["request"]["url"]:
            pmid = str((rec["request"].get("params") or {}).get("pmids"))
            have.add(pmid)
            if rec["status"] == 400 and not is_synthetic_pmid(pmid) and template is None:
                template = rec
    missing = sorted(fakes - have)
    if not missing:
        return
    if template is None:
        raise SystemExit("no recorded PubTator3 answer for a PMID it does not hold (HTTP 400) to copy for the synthetic records; add one to --extra")
    real = template["request"]["params"]["pmids"]
    for fake in missing:
        params = {**template["request"]["params"], "pmids": fake}
        rec = {**template, "request": {**template["request"], "params": params},
               "note": f"synthetic: the request names a synthetic record (NOTICE.md); the body is the answer PubTator3 gave on {template['captured']} for PMID {real}, which it did not hold"}
        (folder / f"{clients.request_key(rec['request']['method'], rec['request']['url'], params)}.json").write_text(json.dumps(rec, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")


# --------------------------------------------------------------------- notice

SERVICE_NAMES = {"europepmc": "Europe PMC", "pubtator3": "PubTator3", "litvar2": "LitVar2", "clinvar": "ClinVar"}


def notice_text(folder: Path) -> str:
    """NOTICE.md of a folder of recordings, from the recordings alone."""
    by_service: dict[str, list[dict]] = {name: [] for name in SERVICE_NAMES}
    for path in sorted(folder.glob("*.json")):
        rec = json.loads(path.read_text(encoding="utf-8"))
        by_service[rec["service"]].append(rec)
    articles, synthetic = {}, set()
    for rec in by_service["europepmc"]:
        for res in json.loads(rec["body"])["resultList"]["result"]:
            if is_synthetic_pmid(str(res.get("pmid"))):
                synthetic.add(str(res["pmid"]))
            elif res.get("license") in OPEN_LICENCES:
                articles.setdefault(str(res["pmid"]), res)
    with_text = set()
    for rec in by_service["pubtator3"]:
        if "/export/" in rec["request"]["url"] and rec["status"] == 200:
            with_text.update(str(doc["pmid"]) for doc in json.loads(rec["body"]).get("PubTator3", []) if len(doc.get("passages", [])) > 1)
    out = ["# Notice: recorded responses in this folder", "",
           "The JSON files here are trimmed copies of answers of four public services, kept as the offline",
           "fixture of `literature-evidence` (PLAN.md 9.2, fixture rules; user decisions of 6 December 2026).",
           "Each file holds its request, its capture date (`captured`), what trimming removed (`trimmed`), the",
           "licence status of its service (`licence`) and, where rows are synthetic, a `note`. This file is",
           "written by `tools/litev_record.py` from the recordings; a test compares the two.", "",
           "## Synthetic rows", "",
           "Europe PMC's own terms page could not be read (HTTP 403 on 2026-12-06). By the user's decision of",
           "6 December 2026 a Europe PMC record is kept only where the record's `license` field is `cc by`.",
           f"Every other record was replaced by a synthetic row with the same keys ({len(synthetic)} distinct rows):", "",
           "- `id` and `pmid`: a made-up nine-digit identifier starting with 99, the same for the same article in",
           "  every answer; no such PMID exists;",
           f"- `title` `{SYNTHETIC_TITLE} <identifier>.`, `authorString` `Synthetic A.`, journal `Synthetic fixture journal`,",
           "  publication type `Journal Article`; no abstract, DOI, PMCID or licence;",
           "- `pubYear` as in the record it replaces and `firstPublicationDate` on 1 January of that year, so that",
           "  an answer to a date-range query stays within its range. Nothing else of the record is kept.", "",
           "A request for the text of a synthetic identifier is answered with a copy of the answer PubTator3 gave",
           "for a PMID it did not hold (HTTP 400); each such file says so in its `note`. The step is",
           "`synthesize_folder` in `tools/litev_record.py`. Answers of the three NCBI services were not changed.", ""]
    for service, name in SERVICE_NAMES.items():
        recs = by_service[service]
        days = sorted({r["captured"] for r in recs})
        out += [f"## {name}", "", f"- Files: {len(recs)}. Captured: {', '.join(days) or 'none'}.", f"- Licence status: {LICENCE[service]}.", ""]
    out += ["## Articles whose text is kept (CC BY)", "",
            "Title and abstract as Europe PMC returned them; for the articles marked *text*, also passages of the",
            "article as PubTator3 exported them. Licence: Creative Commons Attribution (`cc by` in the Europe PMC",
            "record); the text is unchanged apart from trimming.", "",
            "| PMID | Authors | Title | Journal, year | DOI | Kept |", "|---|---|---|---|---|---|"]
    clients = _load("litev_clients")
    for pmid in sorted(articles, key=int):
        res = articles[pmid]
        journal = (res.get("journalInfo") or {}).get("journal", {}).get("title") or "-"
        title = clients.plain_text(res.get("title"), ("i", "b", "sub", "sup")) or "-"
        out.append(f"| PMID {pmid} | {res.get('authorString') or '-'} | {title.replace('|', '/')} | {journal}, {res.get('pubYear') or '-'} | {res.get('doi') or '-'} | "
                   f"{'abstract, text' if pmid in with_text else 'abstract'} |")
    out += ["", "Of every other article PubTator3's export keeps the title only, and its search answers the title,",
            "journal, date and DOI that the service lists.", ""]
    return "\n".join(out)


def trim_body(service: str, url: str, body: str, licence_of: dict, query: str = "") -> tuple[str, str]:
    """The trimmed body and a note of what was removed. An answer to a request for named
    records (``ext_id:``) keeps every record, because the skill asked for each of them."""
    try:
        obj = json.loads(body)
    except ValueError:
        return body, "not JSON; kept as received"
    if service == "europepmc":
        results = obj.get("resultList", {}).get("result", [])
        kept = []
        for res in results if "ext_id:" in query else results[:KEPT_RESULTS]:
            slim = _pick(res, ("id", "source", "pmid", "pmcid", "doi", "title", "authorString", "pubYear", "pubTypeList", "isOpenAccess", "license", "firstPublicationDate"))
            if "journalInfo" in res:
                slim["journalInfo"] = {"journal": _pick(res["journalInfo"].get("journal", {}), ("title",))}
            if res.get("license") in OPEN_LICENCES and "abstractText" in res:
                slim["abstractText"] = res["abstractText"]
            kept.append(slim)
        out = _pick(obj, ("version", "hitCount", "nextCursorMark"))
        out["resultList"] = {"result": kept}
        return json.dumps(out, ensure_ascii=False), f"first {len(kept)} of {len(results)} results; per result the fields the parser reads; abstractText only under an open licence"
    if service == "pubtator3" and "/export/" in url:
        docs = []
        for doc in obj.get("PubTator3", []):
            is_open = licence_of.get(str(doc.get("pmid"))) in OPEN_LICENCES
            passages = []
            for index, passage in enumerate(doc.get("passages", [])):
                infons = _pick(passage.get("infons", {}), ("section_type", "type"))
                if is_open or index == 0 or infons.get("section_type") == "TITLE":
                    passages.append({"infons": infons, "offset": passage.get("offset"), "text": passage.get("text"), "annotations": []})
            slim = _pick(doc, ("_id", "id", "pmid", "pmcid", "date", "journal"))
            slim["passages"] = passages[:KEPT_PASSAGES] if is_open else passages[:1]
            docs.append(slim)
        return json.dumps({"PubTator3": docs}, ensure_ascii=False), f"annotations and relations removed; at most {KEPT_PASSAGES} passages of an article under an open licence, only the title of any other"
    if service == "pubtator3" and "/search/" in url:
        results = obj.get("results", [])
        out = _pick(obj, ("count", "total_pages", "current", "page_size"))
        out["results"] = [_pick(res, ("_id", "pmid", "pmcid", "title", "journal", "date", "doi")) for res in results[:KEPT_RESULTS]]
        return json.dumps(out, ensure_ascii=False), f"first {len(out['results'])} of {len(results)} results on the page; facets and highlighted text removed"
    if service == "clinvar" and "esummary" in url:
        result = obj.get("result", {})
        out = {"uids": result.get("uids", [])}
        for uid in out["uids"]:
            rec = result.get(uid, {})
            slim = _pick(rec, ("uid", "obj_type", "accession", "accession_version", "title", "protein_change"))
            slim["variation_set"] = [
                {**_pick(vs, ("measure_id", "variation_name", "cdna_change", "aliases", "canonical_spdi", "variant_type")),
                 "variation_xrefs": [_pick(x, ("db_source", "db_id")) for x in vs.get("variation_xrefs", []) if isinstance(x, dict)],
                 "variation_loc": [_pick(loc, ("status", "assembly_name", "chr", "start", "stop")) for loc in vs.get("variation_loc", [])]}
                for vs in rec.get("variation_set", [])]
            slim["genes"] = [_pick(g, ("symbol", "geneid")) for g in rec.get("genes", [])]
            slim["germline_classification"] = _pick(rec.get("germline_classification", {}), ("description", "last_evaluated", "review_status"))
            out[uid] = slim
        return json.dumps({"header": obj.get("header", {}), "result": out}, ensure_ascii=False), "per record the fields the parser reads; trait sets, submitters and other classifications removed"
    return json.dumps(obj, ensure_ascii=False), "whole answer"


def trim_folder(folder: Path) -> int:
    """Trim every recording not yet trimmed; returns how many were."""
    licence_of: dict[str, str] = {}
    files = sorted(folder.glob("*.json"))
    for path in files:
        rec = json.loads(path.read_text(encoding="utf-8"))
        if rec["service"] == "europepmc":
            try:
                for res in json.loads(rec["body"]).get("resultList", {}).get("result", []):
                    if res.get("pmid") and res.get("license"):
                        licence_of[str(res["pmid"])] = res["license"]
            except ValueError:
                pass
    done = 0
    for path in files:
        rec = json.loads(path.read_text(encoding="utf-8"))
        if rec.get("trimmed"):
            continue
        rec["body"], rec["trimmed"] = trim_body(rec["service"], rec["request"]["url"], rec["body"], licence_of, str((rec["request"].get("params") or {}).get("query", "")))
        rec["licence"] = LICENCE[rec["service"]]
        path.write_text(json.dumps(rec, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
        done += 1
    synthesize_folder(folder)
    return done


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--candidates", type=Path)
    parser.add_argument("--hpo-terms", type=Path)
    parser.add_argument("--config", type=Path)
    parser.add_argument("--extra", type=Path, help="JSON list of further requests: {method, url, params}, {similar: {gene_symbol, hgvs_p, hgvs_c}} or {clinvar_variant: {genome_build, variant_key}}")
    parser.add_argument("--cutoff", action="append", default=[], help="also record the run with this cutoff; may be repeated")
    parser.add_argument("--exclude", action="append", default=[], metavar="KEY", help="also record the run that leaves this document out (pmid:<n>); may be repeated")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--notice-only", action="store_true", help="make no request: replace records without an open licence in --out and write its NOTICE.md")
    args = parser.parse_args(argv)
    if args.notice_only:
        replaced = synthesize_folder(args.out)
        (args.out / "NOTICE.md").write_text(notice_text(args.out), encoding="utf-8")
        print(f"{replaced} records replaced by synthetic rows; NOTICE.md written")
        return 0
    if not args.candidates or not args.hpo_terms:
        parser.error("--candidates and --hpo-terms are required unless --notice-only is given")

    clients, retrieval, cio = _load("litev_clients"), _load("litev_retrieval"), _load("litev_contract_io")
    cfg = {k: v["value"] for k, v in json.loads((SKILL_DIR / "litev_defaults.json").read_text(encoding="utf-8")).items() if not k.startswith("_")}
    if args.config:
        cfg.update(json.loads(args.config.read_text(encoding="utf-8")))
    schemas = SKILL_DIR / "schemas"
    candidates = cio.read_tsv(args.candidates, cio.load_schema("candidates", schemas))
    terms = retrieval.proband_terms(cio.read_tsv(args.hpo_terms, cio.load_schema("hpo-terms", schemas)))
    extra = json.loads(args.extra.read_text(encoding="utf-8")) if args.extra else []
    args.out.mkdir(parents=True, exist_ok=True)

    def one_pass(transport) -> None:
        for cutoff, excluded in [(None, None), *((c, None) for c in args.cutoff), *((None, [e]) for e in args.exclude)]:
            bundle = retrieval.retrieve(candidates, terms, None, transport, cfg, retrieved=transport.today, cutoff=cutoff, excluded=excluded)
            for cand in bundle["candidates"]:
                for lookup in cand["lookups"]:
                    if lookup["status"] == "error":
                        print(f"  error: {cand['gene_symbol']} {lookup['service']} {lookup['purpose']}: {lookup['detail']}", file=sys.stderr)
        for item in extra:
            try:
                if "similar" in item:
                    retrieval.clinvar_status(transport, cfg, **item["similar"])
                elif "clinvar_variant" in item:
                    retrieval.clinvar_exact(transport, cfg, item["clinvar_variant"]["genome_build"], item["clinvar_variant"]["variant_key"], transport.today)
                else:
                    transport.request(item["method"], item["url"], item.get("params"))
            except clients.FetchError as error:
                print(f"  error: {error}", file=sys.stderr)

    for round_number in range(1, 8):
        before = len(list(args.out.glob("*.json")))
        one_pass(clients.Transport("live", cache_dir=args.out, config=cfg))
        trimmed = trim_folder(args.out)
        after = len(list(args.out.glob("*.json")))
        print(f"round {round_number}: {after - before} new recordings, {trimmed} trimmed")
        if after == before:
            break
    replay = clients.Transport("replay", replay_dir=args.out, config=cfg)
    one_pass(replay)
    unused = [p for p in args.out.glob("*.json") if p.name not in set(replay.used)]
    for path in unused:
        path.unlink()
    (args.out / "NOTICE.md").write_text(notice_text(args.out), encoding="utf-8")
    print(f"{len(set(replay.used))} recordings kept, {len(unused)} unused removed, {sum(p.stat().st_size for p in args.out.glob('*.json'))} bytes; NOTICE.md written")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
