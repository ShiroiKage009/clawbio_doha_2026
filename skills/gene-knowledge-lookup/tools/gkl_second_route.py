#!/usr/bin/env python3
"""Level-2 second-route check of gene-knowledge-lookup (PLAN.md 9.2).

Reads a gene_facts.json written by a live run and asks each service again through a
different documented route, for the genes named on the command line:

- UniProt: the flat-file entry (``/uniprotkb/{acc}.txt``); every FUNCTION statement and Domain
  description must occur in it.
- Reactome: ``/ContentService/data/query/{stId}`` for every pathway; its displayName must equal
  the statement.
- Monarch: ``GET /v3/api/semsim/compare/{hp}/{match_target}``; the pairwise score must equal the
  multicompare best-match score.
- MaveDB: ``/api/v1/score-sets/{urn}/scores`` (CSV); the row of the variant must carry the same
  hgvs_pro and score.
- IntAct: the IntAct web service ``/intact/ws/interaction/findInteractions/{acc}``; every
  interaction of the facts must be listed. Its OpenAPI names the page-size parameter ``size``,
  but on 2026-12-06 the service ignored ``size`` (pages of 20) and honoured ``pageSize``.

Writes ``second_route.tsv`` (one line per check) and prints a summary. Raw answers are not kept.

    uv run python skills/gene-knowledge-lookup/tools/gkl_second_route.py GENE_FACTS OUT_DIR FGFR2 PTEN ...
"""

from __future__ import annotations

import csv
import io
import json
import re
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

UA = "ClawBio-gene-knowledge-lookup/0.1.1"
INTACT_PAGE = 500
INTACT_MAX_PAGES = 60


def get(url: str, accept: str = "application/json") -> str:
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": accept})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read().decode("utf-8")
        except OSError:
            if attempt == 2:
                raise
            time.sleep(3 * (attempt + 1))
    raise AssertionError("unreachable")


def _flat(text: str) -> str:
    return re.sub(r"\s+", " ", text).strip()


def _flatfile_text(lines: list[str]) -> str:
    """Join wrapped flat-file lines: a line ending in '-' continues without a space, and the
    evidence tags the JSON keeps apart ('{ECO:…}') are removed; '(PubMed:…)' is in both."""
    text = ""
    for line in lines:
        part = line[5:].strip()
        text += part if text.endswith("-") else " " + part
    text = re.sub(r"\s*\{ECO:[^{}]*\}", "", text)
    return _flat(text)


def uniprot_checks(gene: dict) -> list[tuple]:
    out = []
    by_acc: dict[str, list[dict]] = {}
    for f in gene["facts"]:
        if f["source"]["database"] == "UniProt":
            by_acc.setdefault(f["data"]["accession"], []).append(f)
    for acc, facts in sorted(by_acc.items()):
        txt = get(f"https://rest.uniprot.org/uniprotkb/{acc}.txt", "text/plain")
        cc = _flatfile_text([line for line in txt.splitlines() if line.startswith("CC   ")])
        ft = _flatfile_text([line for line in txt.splitlines() if line.startswith("FT   ")])
        for f in facts:
            hay = cc if f["category"] == "protein_function" else ft
            out.append(("UniProt", acc, f["category"], f["statement"][:60], _flat(f["statement"]) in hay))
    return out


def reactome_checks(gene: dict) -> list[tuple]:
    out = []
    for f in gene["facts"]:
        if f["source"]["database"] != "Reactome":
            continue
        rec = json.loads(get(f"https://reactome.org/ContentService/data/query/{f['source']['record_id']}"))
        out.append(("Reactome", f["source"]["record_id"], "displayName", f["statement"][:60], rec.get("displayName") == f["statement"]))
    return out


def monarch_checks(gene: dict) -> list[tuple]:
    out = []
    for f in gene["facts"]:
        if f["source"]["database"] != "Monarch":
            continue
        d = f["data"]
        url = f"https://api-v3.monarchinitiative.org/v3/api/semsim/compare/{d['patient_term']}/{d['match_target']}?metric={d['metric']}"
        rec = json.loads(get(url))
        best = (rec.get("subject_best_matches") or {}).get(d["patient_term"]) or {}
        score = best.get("score")
        ok = isinstance(score, (int, float)) and abs(score - d["score"]) < 1e-9 and best.get("match_target") == d["match_target"]
        out.append(("Monarch", d["orthologue_id"], d["patient_term"], f"{d['match_target']} {d['score']} vs {score}", ok))
    return out


def mavedb_checks(gene: dict) -> list[tuple]:
    out = []
    for f in gene["facts"]:
        if f["source"]["database"] != "MaveDB":
            continue
        d = f["data"]
        text = get(f"https://api.mavedb.org/api/v1/score-sets/{d['score_set_urn']}/scores", "text/csv")
        rows = {r["accession"]: r for r in csv.DictReader(io.StringIO(text))}
        row = rows.get(d["variant_urn"]) or {}
        # The CSV writes hgvs_pro in the score set's target numbering; a fact matched through
        # the mapped protein HGVS can carry another number (TP53 urn:mavedb:00000059-a-1: target
        # p.Arg74His mapped to NP_000537.3:p.Arg175His), so there the score is what must agree.
        try:
            same = abs(float(row.get("score")) - d["score"]) < 1e-9
            if d["match_basis"].startswith("target numbering"):
                same = same and row.get("hgvs_pro") == d["hgvs"]
        except (TypeError, ValueError):
            same = False
        out.append(("MaveDB", d["variant_urn"], d["protein_change"], f"score {d['score']} vs {row.get('score')}; CSV hgvs_pro {row.get('hgvs_pro')}; {d['match_basis']}", same))
    return out


def intact_checks(gene: dict) -> list[tuple]:
    out = []
    by_acc: dict[str, set[str]] = {}
    for f in gene["facts"]:
        if f["source"]["database"] == "IntAct":
            by_acc.setdefault(f["data"]["accession"], set()).add(f["source"]["record_id"])
    for acc, ids in sorted(by_acc.items()):
        listed: set[str] = set()
        for page in range(INTACT_MAX_PAGES):
            rec = json.loads(get(f"https://www.ebi.ac.uk/intact/ws/interaction/findInteractions/{urllib.parse.quote(acc)}?page={page}&pageSize={INTACT_PAGE}"))
            listed.update(c.get("ac") for c in rec.get("content") or [])
            if rec.get("last", True):
                break
        missing = sorted(ids - listed)
        out.append(("IntAct", acc, f"{len(ids)} direct interactions", f"{len(ids) - len(missing)} listed by the IntAct web service; missing {missing[:5]}", not missing))
    return out


def main(argv: list[str]) -> int:
    facts_path, out_dir, genes = Path(argv[0]), Path(argv[1]), set(argv[2:])
    doc = json.loads(facts_path.read_text(encoding="utf-8"))
    rows = []
    for gene in doc["genes"]:
        if gene["gene_symbol"] not in genes:
            continue
        for check in (uniprot_checks, reactome_checks, monarch_checks, mavedb_checks, intact_checks):
            try:
                rows += [(gene["gene_symbol"], *r) for r in check(gene)]
            except (OSError, ValueError, KeyError) as error:
                rows.append((gene["gene_symbol"], check.__name__, "-", "-", f"could not check: {error}", False))
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / "second_route.tsv", "w", encoding="utf-8", newline="") as h:
        w = csv.writer(h, delimiter="\t", lineterminator="\n")
        w.writerow(["gene", "database", "record", "what", "detail", "agrees"])
        w.writerows(rows)
    from collections import Counter

    tally = Counter((r[1], r[-1]) for r in rows)
    for (db, ok), n in sorted(tally.items()):
        print(f"{db}\t{'agree' if ok else 'DISAGREE'}\t{n}")
    print(f"{sum(1 for r in rows if r[-1])} of {len(rows)} checks agree")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
