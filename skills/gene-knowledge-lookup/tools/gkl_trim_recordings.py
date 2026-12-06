#!/usr/bin/env python3
"""Trim live recordings of gene-knowledge-lookup into small offline fixtures.

Used to build ``demo/recorded/`` from a ``--cache-dir`` of real answers:

    uv run python skills/gene-knowledge-lookup/tools/gkl_trim_recordings.py SRC DEST

Each response keeps its real layout; only list elements are dropped, and the count the
service reported (``total``, ``numFound``, ``returnedRecords``) is set to the number kept
so that paging stops where the fixture stops. Every trimmed recording says what was
removed in its ``trimmed`` field. Monarch semsim multicompare answers are not copied:
their request carries the trimmed phenotype lists, so they must be captured again live
(run the skill with ``--cache-dir DEST``). Later pages of a trimmed answer are dropped.

Rows whose licence does not clearly allow redistribution are then replaced with synthetic
rows in the same layout (``synthesize_unlicensed``): Monarch homology rows whose
``primary_knowledge_source`` is ``infores:xenbase`` (licence check of 2026-12-06; see
``demo/recorded/NOTICE.md``). Each replaced orthologue gets a reserved fake identifier
(``Xenbase:XB-GENE-FAKE0001``, ...) and every Monarch request that named it is rewritten to
ask for the fake one, so replay still works. Files are named by their request key.
To apply only this step to a folder that is already trimmed:

    uv run python skills/gene-knowledge-lookup/tools/gkl_trim_recordings.py --synthesize-only SRC DEST

Raw recordings stay outside the repository.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import re
import sys
from pathlib import Path

_CLIENTS = Path(__file__).resolve().parents[1] / "gkl_clients.py"

ALLIANCE_PHENOTYPES_KEPT = 2
MONARCH_EXTRA_PHENOTYPES = 4
GO_EXPERIMENTAL_KEPT = 8
GO_OTHER_KEPT = 2
INTACT_LINES_KEPT = 6
MAVEDB_VARIANTS_KEPT = 6
# Records the known-answer tests read; trimming always keeps them.
KEEP_GO = {"GO:0008284"}
KEEP_INTACT = {"EBI-6172694"}
KEEP_MAVEDB_POSITIONS = {130}
KEEP_IMPC_TERMS = {"vertebral fusion"}
EXPERIMENTAL = {"EXP", "IDA", "IPI", "IMP", "IGI", "IEP", "HTP", "HDA", "HMP", "HGI", "HEP"}
# Upstream sources whose rows are replaced, and the reserved fake identifier prefix of each.
# Xenbase: no named licence, "Data are to be used only for purposes of research and education."
# and redistribution not addressed (xenbase.org/xenbase/static-xenbase/aboutMOD.jsp, read 2026-12-06).
FAKE_PREFIX = {"infores:xenbase": "Xenbase:XB-GENE-FAKE"}
SYNTHETIC_SOURCE = "infores:clawbio-synthetic-fixture"
SYNTHETIC_LINK = {"id": "clawbio_synthetic_fixture", "url": "https://example.org/clawbio-synthetic-fixture"}
_NULLED = ("publications", "publications_links", "has_evidence", "has_evidence_links", "original_subject", "qualifiers")
MONARCH_ASSOCIATION = "monarchinitiative.org/v3/api/association"


def _clients():
    if "gkl_clients" in sys.modules:
        return sys.modules["gkl_clients"]
    spec = importlib.util.spec_from_file_location("gkl_clients", _CLIENTS)
    module = importlib.util.module_from_spec(spec)
    sys.modules["gkl_clients"] = module
    spec.loader.exec_module(module)
    return module


def _id_pattern(ids) -> re.Pattern | None:
    ids = sorted(ids, key=len, reverse=True)
    return re.compile("(?<![0-9A-Za-z])(" + "|".join(re.escape(i) for i in ids) + ")(?![0-9A-Za-z])") if ids else None


def _note(rec: dict, text: str) -> None:
    rec["note"] = f"{rec['note']} {text}" if rec.get("note") else text


def _synthetic_row(row: dict, side: str, fake: str, n: int) -> dict:
    """``row`` with its unlicensed content replaced; same keys, same order."""
    real = row[side]
    new = dict(row)
    new[side] = fake
    new[f"{side}_label"] = fake.split(":", 1)[1].lower()
    new["id"] = f"uuid:clawbio-synthetic-fixture-{n:04d}"
    new["primary_knowledge_source"] = SYNTHETIC_SOURCE
    for key in ("file_source", "provided_by"):
        if key in new:
            new[key] = "clawbio_synthetic_fixture"
    if "provided_by_link" in new:
        new["provided_by_link"] = dict(SYNTHETIC_LINK)
    if "grouping_key" in new and isinstance(new["grouping_key"], str):
        new["grouping_key"] = new["grouping_key"].replace(real, fake)
    for key in _NULLED:
        if key in new:
            new[key] = None
    if "evidence_count" in new:
        new["evidence_count"] = 0
    return new


def synthesize_unlicensed(records: list[dict]) -> list[dict]:
    """Replace Monarch homology rows from the sources in FAKE_PREFIX with synthetic rows.

    Rows keep their keys and the human gene's side; the partner gets the next fake identifier
    (numbered in record order). Every Monarch request or body that names a replaced partner is
    rewritten to name its fake identifier. ``total`` is unchanged because rows are replaced one
    for one. Records with nothing to replace are returned unchanged."""
    everything = "".join(str(r.get("body")) + json.dumps(r["request"]) for r in records)
    # Continue numbering after any fake identifiers already present, so a rerun never reuses one.
    counters = {p: max([int(m) for m in re.findall(re.escape(p) + r"([0-9]{4})", everything)], default=0) for p in FAKE_PREFIX.values()}
    row_no = max([int(m) for m in re.findall(r"uuid:clawbio-synthetic-fixture-([0-9]{4})", everything)], default=0)
    fakes: dict[str, str] = {}
    out = []
    for rec in records:
        req, params = rec["request"], rec["request"].get("params") or {}
        if MONARCH_ASSOCIATION in req["url"] and params.get("category") == "biolink:GeneToGeneHomologyAssociation" and rec.get("status") == 200:
            obj = json.loads(rec["body"])
            entity = params.get("entity") or params.get("subject")
            replaced = 0
            for i, row in enumerate(obj.get("items") or []):
                prefix = FAKE_PREFIX.get(row.get("primary_knowledge_source"))
                if not prefix:
                    continue
                side = "subject" if row.get("object") == entity else "object"
                if row[side] not in fakes:
                    counters[prefix] += 1
                    fakes[row[side]] = f"{prefix}{counters[prefix]:04d}"
                row_no += 1
                obj["items"][i] = _synthetic_row(row, side, fakes[row[side]], row_no)
                replaced += 1
            if replaced:
                rec = dict(rec, body=_dump(obj))
                _note(rec, f"{replaced} rows whose primary_knowledge_source was {', '.join(sorted(FAKE_PREFIX))} are synthetic: replaced with rows in the same layout (partner {', '.join(FAKE_PREFIX.values())}NNNN, primary_knowledge_source {SYNTHETIC_SOURCE}) because that source's licence does not clearly allow redistribution; see NOTICE.md.")
        out.append(rec)
    pattern = _id_pattern(fakes)
    if pattern is None:
        return out
    final = []
    for rec in out:
        if "monarchinitiative.org" in rec["request"]["url"] and isinstance(rec["body"], str):
            req_text = json.dumps(rec["request"], ensure_ascii=False)
            new_req = pattern.sub(lambda m: fakes[m.group(1)], req_text)
            new_body = pattern.sub(lambda m: fakes[m.group(1)], rec["body"])
            if new_req != req_text or new_body != rec["body"]:
                rec = dict(rec, request=json.loads(new_req), body=new_body)
                if new_req != req_text:
                    _note(rec, "synthetic: the request names a synthetic orthologue that replaces an unlicensed one (see NOTICE.md); the body is the answer recorded for the orthologue it replaces.")
        final.append(rec)
    return final


def _dump(obj) -> str:
    return json.dumps(obj, ensure_ascii=False, separators=(",", ":"))


def best_match_targets(src: Path) -> dict[str, set[str]]:
    """Phenotype ids Monarch chose as best matches, per orthologue, in the untrimmed answers."""
    out: dict[str, set[str]] = {}
    for p in sorted(src.glob("*.json")):
        rec = json.loads(p.read_text(encoding="utf-8"))
        if not rec["request"]["url"].endswith("/semsim/multicompare"):
            continue
        for res in json.loads(rec["body"]):
            best = (res.get("similarity") or {}).get("subject_best_matches") or {}
            out.setdefault(res["subject"]["id"], set()).update(m["match_target"] for m in best.values())
    return out


def trim(rec: dict, targets: dict[str, set[str]]) -> dict | None:
    """The trimmed recording, or None when it is not to be copied."""
    req, url = rec["request"], rec["request"]["url"]
    params = req.get("params") or {}
    if url.endswith("/semsim/multicompare"):
        return None
    if rec["status"] != 200:
        return rec
    note = None
    if "alliancegenome.org/api/gene/" in url and url.endswith("/phenotypes"):
        if params.get("page") not in (None, "1"):
            return None
        obj = json.loads(rec["body"])
        if "results" in obj and len(obj["results"]) > ALLIANCE_PHENOTYPES_KEPT:
            n = len(obj["results"])
            obj["results"] = obj["results"][:ALLIANCE_PHENOTYPES_KEPT]
            note = f"kept the first {ALLIANCE_PHENOTYPES_KEPT} of {n} results on this page (total was {obj['total']}); total and returnedRecords set to {ALLIANCE_PHENOTYPES_KEPT}"
            obj["total"] = obj["returnedRecords"] = ALLIANCE_PHENOTYPES_KEPT
            rec["body"] = _dump(obj)
    elif "monarchinitiative.org" in url and params.get("category") == "biolink:GeneToPhenotypicFeatureAssociation":
        if params.get("offset") not in (None, "0"):
            return None
        obj = json.loads(rec["body"])
        keep = targets.get(params["subject"], set())
        items = obj["items"]
        kept = [i for i in items if i["object"] in keep]
        kept += [i for i in items if i["object"] not in keep][: MONARCH_EXTRA_PHENOTYPES]
        kept = [i for i in items if i in kept]
        if len(kept) < len(items) or obj.get("total") != len(items):
            note = f"kept the {len(keep & {i['object'] for i in items})} phenotypes Monarch chose as best matches and {MONARCH_EXTRA_PHENOTYPES} others, of {len(items)} items on this page (total was {obj.get('total')}); total set to {len(kept)}"
            obj["items"], obj["total"] = kept, len(kept)
            rec["body"] = _dump(obj)
    elif "api.geneontology.org" in url and url.endswith("/function"):
        obj = json.loads(rec["body"])
        assoc = obj["associations"]
        must = [a for a in assoc if a["object"]["id"] in KEEP_GO]
        exp = [a for a in assoc if a.get("evidence_type") in EXPERIMENTAL and a not in must][:GO_EXPERIMENTAL_KEPT]
        other = [a for a in assoc if a.get("evidence_type") not in EXPERIMENTAL and a not in must][:GO_OTHER_KEPT]
        kept = [a for a in assoc if a in must or a in exp or a in other]
        if len(kept) < len(assoc):
            note = f"kept {len(kept)} of {len(assoc)} associations: every one for {sorted(KEEP_GO)}, the first {GO_EXPERIMENTAL_KEPT} other experimental ones and the first {GO_OTHER_KEPT} others"
            obj["associations"] = kept
            if "numFound" in obj:
                obj["numFound"] = len(kept)
            rec["body"] = _dump(obj)
    elif "psicquic/intact" in url:
        lines = [x for x in rec["body"].split("\n") if x.strip()]
        kept = [x for i, x in enumerate(lines) if i < INTACT_LINES_KEPT or any(f"intact:{k}" in x for k in KEEP_INTACT)]
        if len(kept) < len(lines):
            note = f"kept {len(kept)} of {len(lines)} MITAB lines: the first {INTACT_LINES_KEPT} and those of {sorted(KEEP_INTACT)}"
            rec["body"] = "\n".join(kept) + "\n"
    elif "api.mavedb.org" in url and url.endswith("/variants"):
        variants = json.loads(rec["body"])
        kept = [v for i, v in enumerate(variants) if i < MAVEDB_VARIANTS_KEPT or ((v.get("hgvsPro") or {}).get("position") in KEEP_MAVEDB_POSITIONS)]
        if len(kept) < len(variants):
            note = f"kept {len(kept)} of {len(variants)} variants: the first {MAVEDB_VARIANTS_KEPT} and every one at protein position {sorted(KEEP_MAVEDB_POSITIONS)}"
            rec["body"] = _dump(kept)
    elif "impc/solr/genotype-phenotype" in url:
        obj = json.loads(rec["body"])
        docs = obj["response"]["docs"]
        if len(docs) > 6:
            kept = [d for i, d in enumerate(docs) if i < 5 or d.get("mp_term_name") in KEEP_IMPC_TERMS]
            note = f"kept {len(kept)} of {len(docs)} docs (numFound was {obj['response']['numFound']}); numFound set to {len(kept)}"
            obj["response"]["docs"], obj["response"]["numFound"] = kept, len(kept)
            rec["body"] = _dump(obj)
    if note:
        rec["trimmed"] = note
    return rec


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("src", type=Path, help="folder of untrimmed recordings (a --cache-dir)")
    p.add_argument("dest", type=Path, help="folder to write the trimmed recordings to")
    p.add_argument("--synthesize-only", action="store_true", help="SRC is already trimmed: only replace unlicensed rows")
    args = p.parse_args(argv)
    args.dest.mkdir(parents=True, exist_ok=True)
    targets = {} if args.synthesize_only else best_match_targets(args.src)
    records = []
    for path in sorted(args.src.glob("*.json")):
        rec = json.loads(path.read_text(encoding="utf-8"))
        rec = rec if args.synthesize_only else trim(rec, targets)
        if rec is not None:
            records.append(rec)
    records = synthesize_unlicensed(records)
    key = _clients().request_key
    for rec in records:
        req = rec["request"]
        (args.dest / f"{key(req['method'], req['url'], req.get('params'), req.get('json'))}.json").write_text(json.dumps(rec, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
    trimmed = sum(bool(r.get("trimmed")) for r in records)
    synthetic = sum("synthetic" in (r.get("note") or "") for r in records)
    print(f"{len(records)} recordings written to {args.dest}, {trimmed} trimmed, {synthetic} with synthetic content")
    return 0


if __name__ == "__main__":
    sys.exit(main())
