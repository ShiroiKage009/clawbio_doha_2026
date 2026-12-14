#!/usr/bin/env python3
"""Level-2 validation of literature-evidence (PLAN.md 9.2, skill 4), on public cases.

Cases come from the Monarch phenopacket-store (BSD-3-Clause), one published individual per
gene, each with its source paper's PMID. Nothing of it is stored in the repository: every
file this script writes goes under the run folder given with --run.

    python litev_level2.py cases    --run RUN [--n 20] [--offset 0] [--ref COMMIT] [--not-in EARLIER_RUN]
    python litev_level2.py retrieve --run RUN [--arms default] [--cutoff-arms default]
    python litev_level2.py shuffle  --run RUN [--pairs 8 | --cases A,B,C]
    python litev_level2.py grade    --run RUN
    python litev_level2.py report   --run RUN
    python litev_level2.py survey   --run RUN

What each command does:
- cases: picks every k-th gene folder of the store at one commit, from --offset on, and of
  each the first of its first three phenopackets that has one causative sequence variant,
  one PMID and two observed HPO terms. The commit is written to cases.json; --ref pins it.
- retrieve: live retrieval per case and arm (ARMS below). With no cutoff: is the source
  paper among the leads, at which place of the fetch order, was it fetched and with which
  text. For the arms of --cutoff-arms, a second run with the cutoff at the paper's own
  date: is it absent, and is every publication in the bundle certainly older.
- shuffle: prepares the true pair and a shuffled pair for reading, for the cases that
  pairs_to_read picks from the retrieval results (or those of --cases). The shuffled pair has
  the gene and variant of the case and the observed terms of a partner that shares no
  observed term with it (partner_of). Each pair is copied to RUN/reads/<label>, a name
  that tells a reader neither the case nor the kind; the key is RUN/reads_key.json. No
  model is called here or anywhere in this script.
- grade: takes the claims files the readers wrote in RUN/reads/<label>, grades them and
  computes the literature support S of each pair (support).
- report: prints every figure VALIDATION.md gives, and "quoted" as the criterion below words it.
- survey: prints the publication types and tag names in the cached Europe PMC answers.

Only gene symbols, variant names, positions and HPO labels of published cases are sent.

Criterion "quoted", registered 14 December 2026
Registered before any held-out case was retrieved or read: the 20 held-out cases had been
drawn on 13 December 2026 and nothing else of them existed. Item 4 was completed the same
day, while the held-out retrieval ran and before any of its results was read: a pair
prepared for reading and not graded leaves the criterion not assessable.

PLAN.md 9.2, skill 4, asks: "the paper is found and quoted with no cutoff". The user decided
on 14 December 2026: "Use abstracts but make sure that this is clearly denoted as a ratio of
quotable vs unquotable evidence." From that day "quoted" is measured and judged as follows.

1. Quotable. A case is quotable when the text fetched for its source paper (default arm, no
   cutoff; full text or abstract, whichever was fetched) holds a passage that spells the
   coding change of the case's variant and names the gene: line_1_possible gives 'possible'.
   Code decides this from the retrieval bundle alone; no reader takes part. Every other
   case is unquotable, with its reason: the coding change stands in no passage that names
   the gene, the variant is named only another way, the variant is not named, or the source
   paper was not fetched.
2. Quoted. A case is quoted when its true pair was read and a same-variant row cites the
   source paper with a quote that stands in the fetched text and spells the coding change,
   in a passage that spells it and names the gene (line_1_quoted): the grader's rule for
   that line, asked of the passage as well as of the quote, whatever the row scored. A read
   whose claims file the grader refused is a read without a quote.
3. Figure. "Quoted" is the ratio quoted / quotable over the quotable cases that were read.
   It is printed with the split quotable : unquotable over all cases (by reason, full text
   and abstract apart), the same split of the cases read, the quotable cases that were not
   read (not assessed: neither quoted nor failed) and the plain count of quoted cases out
   of all cases. The ratio is not a rate over all cases and is not printed without them.
4. Pass mark. Every quotable case that was read is quoted: the ratio is 1, over at least
   one case. With no quotable case read, with a case not yet retrieved, with a pair that
   was prepared for reading and is not graded, or with a quote counted in a case that code
   calls unquotable, the criterion is not assessable: neither passed nor failed.

Where this differs from the plan's wording: the plan asks "quoted" of every case, about 20;
here an unquotable case and a case that was not read do not fail it, and are counted beside
the ratio. The mark itself is the plan's: all, with no allowance. "Quoted" is tied to the
same-variant line and to the grader's rule; the plan names no line. "Found" is not changed:
it stays the count of source papers among the fetched documents out of all cases, and a
case whose paper was not fetched is a failure of "found" on record. Which cases are read is
the rule of pairs_to_read, fixed on 6 December 2026 without regard to which are quotable;
it is not changed here.
End of the registered criterion.
"""

from __future__ import annotations

import argparse
import collections
import datetime
import hashlib
import html
import importlib.util
import json
import math
import re
import shutil
import sys
import time
import urllib.request
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parents[1]
# Layout of the store as its GitHub listing showed it on 2026-12-06:
# notebooks/<GENE>/phenopackets/PMID_<id>_<individual>.json
STORE_API = "https://api.github.com/repos/monarch-initiative/phenopacket-store"
STORE_RAW = "https://raw.githubusercontent.com/monarch-initiative/phenopacket-store"
USER_AGENT = "clawbio-literature-evidence"
LINES = ["same_variant", "similar_variants", "same_gene_other_patients", "model_organism", "gene_function"]

# PLAN.md 7.1, tier table (odds after Tavtigian 2018): supporting 2.08, moderate 4.33,
# strong 18.7, very strong 350. PLAN.md 7.2: all five literature lines together are capped
# at strong. PLAN.md 9.2, skill 4: a shuffled pair stays below one supporting line.
TIER_ODDS = {"supporting": 2.08, "moderate": 4.33, "strong": 18.7, "very_strong": 350}
LN_ODDS = {tier: math.log(odds) for tier, odds in TIER_ODDS.items()}
LITERATURE_CAP = LN_ODDS["strong"]
ONE_SUPPORTING_LINE = LN_ODDS["supporting"]

# The registered text of the criterion "quoted" is the passage of the header itself, so that
# what `report` prints and what the header says cannot drift apart.
QUOTED_CRITERION = __doc__[__doc__.index('Criterion "quoted", registered 14 December 2026'):__doc__.index("End of the registered criterion.")].rstrip()
# Number of cases whose true and shuffled pair are read (final review of 2026-12-06, 3.3).
PAIRS_TO_READ = 8

# The arms of the retrieval measurement (final review of 2026-12-06, section 3.2). Each
# is a set of overrides of litev_defaults.json; 'protein' says whether the protein name
# the store's phenopacket gives is written to candidates.tsv, as the variant annotation
# of a real case would give it. 'default' is the skill as it is.
OLD_ORDER = {"lead_ranking_keys": ["n_searches"]}
ARMS = {
    "v010": {"protein": False, "config": {**OLD_ORDER, "clinvar_names_as_search_names": False}},
    "protein": {"protein": True, "config": {**OLD_ORDER, "clinvar_names_as_search_names": False}},
    "clinvar_names": {"protein": True, "config": OLD_ORDER},
    "default": {"protein": True, "config": {}},
}


def _load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def _get(url: str) -> str:
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(request, timeout=60) as response:
        return response.read().decode("utf-8")


def _state(run: Path, **fields) -> None:
    path = run / "state.json"
    state = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
    state.update(fields, updated=datetime.datetime.now().isoformat(timespec="seconds"))
    path.write_text(json.dumps(state, indent=1) + "\n", encoding="utf-8")


def _json(path: Path, default=None):
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else default


# --------------------------------------------------------------- pure functions


def support(rows: list[dict], without_pmid: str | None = None) -> float:
    """The literature support S of one pair: the sum over rows with a value above 0 of
    value times ln(odds of the row's tier), capped at the literature cap (PLAN.md 9.2,
    skill 4; 7.1; 7.2). A row without a tier or with a value that is no finite number adds
    nothing. With ``without_pmid`` the rows that cite that publication are left out: the
    case's own report is no evidence for the case."""
    total = 0.0
    for row in rows:
        value, tier = row.get("value"), row.get("tier")
        if not isinstance(value, (int, float)) or not math.isfinite(value) or value <= 0 or tier not in LN_ODDS:
            continue
        if without_pmid and any(s.get("type") == "pmid" and s.get("id") == without_pmid for s in row.get("sources", [])):
            continue
        total += value * LN_ODDS[tier]
    return min(total, LITERATURE_CAP)


def partner_of(name: str, cases: dict[str, dict]) -> str | None:
    """The case whose phenotype is given to ``name``'s gene in a shuffled pair: going
    through the case names in sorted order from the one half the list away, the first
    case of another gene that shares no observed HPO term with ``name``; None when there
    is none. Terms are compared by identifier: a term and its parent are two terms."""
    order = sorted(cases)
    mine = {t["hpo_id"] for t in cases[name]["observed"]}
    start = order.index(name) + len(order) // 2
    for step in range(len(order)):
        other = order[(start + step) % len(order)]
        if other != name and cases[other]["gene_symbol"] != cases[name]["gene_symbol"] and not mine & {t["hpo_id"] for t in cases[other]["observed"]}:
            return other
    return None


def case_of(packet: dict, gene_folder: str, file_name: str) -> dict | None:
    """A case from one phenopacket, or None when it lacks what the test needs: one causative
    sequence variant on hg38 with a coding HGVS name, a PMID, and two observed HPO terms."""
    causative = [g for i in packet.get("interpretations", []) for g in i.get("diagnosis", {}).get("genomicInterpretations", []) if g.get("interpretationStatus") == "CAUSATIVE"]
    if len(causative) != 1:
        return None
    descriptor = causative[0].get("variantInterpretation", {}).get("variationDescriptor", {})
    vcf, gene = descriptor.get("vcfRecord") or {}, descriptor.get("geneContext") or {}
    expressions = {e.get("syntax"): e.get("value") for e in descriptor.get("expressions", [])}
    hgvs_c = expressions.get("hgvs.c")
    pmids = [r["id"].split(":")[1] for r in packet.get("metaData", {}).get("externalReferences", []) if str(r.get("id", "")).startswith("PMID:")]
    observed = [f["type"] for f in packet.get("phenotypicFeatures", []) if not f.get("excluded")]
    if vcf.get("genomeAssembly") != "hg38" or not hgvs_c or ":" not in hgvs_c or len(pmids) != 1 or len(observed) < 2 or gene.get("symbol") != gene_folder:
        return None
    if not re.fullmatch(r"[ACGT]+", str(vcf.get("ref", ""))) or not re.fullmatch(r"[ACGT]+", str(vcf.get("alt", ""))):
        return None
    transcript, coding = hgvs_c.split(":", 1)
    protein = str(expressions.get("hgvs.p") or "").split(":", 1)[-1]
    chrom = str(vcf["chrom"]).removeprefix("chr").replace("M", "MT") if str(vcf["chrom"]) in ("chrM", "M") else str(vcf["chrom"]).removeprefix("chr")
    return {"case_id": f"L2-{gene['symbol']}", "gene_symbol": gene["symbol"], "gene_id": gene["valueId"], "variant_key": f"{chrom}-{vcf['pos']}-{vcf['ref']}-{vcf['alt']}",
            "transcript": transcript, "hgvs_c": re.sub(r"\s+", "", coding), "hgvs_p": protein if re.fullmatch(r"p\.\(?[A-Za-z]{3}[0-9]+\S*", protein) else None,
            "pmid": pmids[0], "phenopacket": f"{gene_folder}/phenopackets/{file_name}",
            "observed": [{"hpo_id": t["id"], "hpo_label": t["label"]} for t in observed],
            "excluded": [{"hpo_id": f["type"]["id"], "hpo_label": f["type"]["label"]} for f in packet.get("phenotypicFeatures", []) if f.get("excluded")]}


_TAG = re.compile(r"</?([A-Za-z][A-Za-z0-9]*)\s*/?>")


def survey(cache: Path) -> dict:
    """What the cached Europe PMC search answers hold: how often each publication type
    occurs, and the names of the tags in titles and abstracts (after the entities are
    resolved, as the client does). A '<' that opens no whole tag is not counted."""
    pub_types, tags = collections.Counter(), collections.Counter()
    answers = records = 0
    for path in sorted(Path(cache).glob("*.json")):
        try:
            recording = json.loads(path.read_text(encoding="utf-8"))
            if "europepmc" not in recording["request"]["url"] or int(recording["status"]) != 200:
                continue
            results = json.loads(recording["body"])["resultList"]["result"]
        except (ValueError, KeyError, TypeError):
            continue
        answers += 1
        for result in results:
            records += 1
            pub_types.update((result.get("pubTypeList") or {}).get("pubType") or [])
            for field in ("title", "abstractText"):
                if isinstance(result.get(field), str):
                    tags.update(m.lower() for m in _TAG.findall(html.unescape(html.unescape(result[field]))))
    return {"answers": answers, "records": records, "pub_types": dict(sorted(pub_types.items())), "tags": dict(sorted(tags.items()))}


# --------------------------------------------------------------------- cases


def folders_to_try(genes: list[str], n: int, offset: int, skip: set[str]) -> list[str]:
    """Every k-th gene folder of the sorted listing from ``offset`` on, k chosen so that a
    quarter more folders than ``n`` are tried, without the folders named in ``skip`` (the
    genes of an earlier set)."""
    genes = sorted(genes)
    step = max(1, len(genes) // (n + n // 4))
    return [gene for gene in genes[offset::step] if gene not in skip]


def cmd_cases(run: Path, n: int, offset: int, ref: str | None, not_in: Path | None = None) -> None:
    folder = run / "phenopackets"
    folder.mkdir(parents=True, exist_ok=True)
    commit = json.loads(_get(f"{STORE_API}/commits/{ref or 'main'}"))["sha"]
    genes = sorted(e["name"] for e in json.loads(_get(f"{STORE_API}/contents/notebooks?ref={commit}")) if e["type"] == "dir")
    step = max(1, len(genes) // (n + n // 4))
    skip = {c["gene_symbol"] for c in json.loads((not_in / "cases.json").read_text(encoding="utf-8"))["cases"]} if not_in else set()
    cases, tried = [], []
    for gene in folders_to_try(genes, n, offset, skip):
        if len(cases) >= n:
            break
        tried.append(gene)
        try:
            files = sorted(e["name"] for e in json.loads(_get(f"{STORE_API}/contents/notebooks/{gene}/phenopackets?ref={commit}")) if e["name"].endswith(".json"))
        except Exception as error:  # a folder without phenopackets
            print(f"{gene}: no listing ({error})")
            continue
        for name in files[:3]:
            text = _get(f"{STORE_RAW}/{commit}/notebooks/{gene}/phenopackets/{name}")
            (folder / f"{gene}__{name}").write_text(text, encoding="utf-8")
            case = case_of(json.loads(text), gene, name)
            if case:
                cases.append(case)
                print(f"{case['case_id']}: {case['variant_key']} {case['hgvs_c']} {case['hgvs_p']} PMID {case['pmid']} ({len(case['observed'])} observed terms)")
                break
        time.sleep(1)
    record = {"selected": datetime.date.today().isoformat(), "store_commit": commit, "offset": offset, "genes_skipped_as_in_an_earlier_set": sorted(skip),
              "rule": f"every {step}th gene folder of {len(genes)} from offset {offset}, first of its first three phenopackets that qualifies", "tried": tried, "cases": cases}
    (run / "cases.json").write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    print(f"{len(cases)} cases from {len(tried)} gene folders at commit {commit}")


def _cases(run: Path) -> dict[str, dict]:
    """The cases of the run. A case list written before the protein name was read (the
    development set of 2026-12-06) is completed from the phenopackets saved beside it."""
    cases = {}
    for case in json.loads((run / "cases.json").read_text(encoding="utf-8"))["cases"]:
        if "hgvs_p" not in case:
            gene, _, name = case["phenopacket"].split("/")
            again = case_of(json.loads((run / "phenopackets" / f"{gene}__{name}").read_text(encoding="utf-8")), gene, name)
            case = {**case, "hgvs_p": again["hgvs_p"] if again else None}
        cases[case["case_id"]] = case
    return cases


# ------------------------------------------------------------------ retrieval


def _hpo_version(run: Path, case: dict) -> str:
    """The HPO release the store's phenopacket names for its terms."""
    gene, _, name = case["phenopacket"].split("/")
    packet = json.loads((run / "phenopackets" / f"{gene}__{name}").read_text(encoding="utf-8"))
    return next(r["version"] for r in packet["metaData"]["resources"] if r.get("namespacePrefix") == "HP")


def _write_inputs(folder: Path, case: dict, terms_of: dict, hpo_version: str, protein: bool) -> tuple[Path, Path]:
    """candidates.tsv (candidates/1.0) and a minimal phenopacket.json (phenopacket/1.0) of one pair."""
    cio = _load("litev_contract_io")
    folder.mkdir(parents=True, exist_ok=True)
    row = {"case_id": case["case_id"], "gene_id": case["gene_id"], "gene_symbol": case["gene_symbol"], "ensembl_gene_id": None, "moi": "ANY", "genome_build": "GRCh38",
           "variant_key": case["variant_key"], "proband_genotype": None, "consequence": None, "transcript_id": case["transcript"], "hgvs_c": re.sub(r"\s+", "", case["hgvs_c"]),
           "hgvs_p": case.get("hgvs_p") if protein else None, "rs_id": None, "spliceai_score": None, "spliceai_source": None}
    cio.write_tsv([row], cio.load_schema("candidates", SKILL_DIR / "schemas"), folder / "candidates.tsv")
    packet = {"id": case["case_id"], "subject": {"id": case["case_id"]},
              "phenotypicFeatures": [{"type": {"id": t["hpo_id"], "label": t["hpo_label"]}} for t in terms_of["observed"]] + [{"type": {"id": t["hpo_id"], "label": t["hpo_label"]}, "excluded": True} for t in terms_of["excluded"]],
              "metaData": {"created": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), "createdBy": "litev_level2", "phenopacketSchemaVersion": "2.0",
                           "resources": [{"id": "hp", "name": "human phenotype ontology", "url": "http://purl.obolibrary.org/obo/hp.owl", "version": hpo_version, "namespacePrefix": "HP", "iriPrefix": "http://purl.obolibrary.org/obo/HP_"}]}}
    (folder / "phenopacket.json").write_text(json.dumps(packet, indent=1) + "\n", encoding="utf-8")
    return folder / "candidates.tsv", folder / "phenopacket.json"


def _retrieve(run: Path, case: dict, kind: str, arm: str, terms_of: dict, cutoff: str | None = None) -> dict:
    skill = _load("literature_evidence")
    folder = run / "cases" / case["case_id"] / f"{kind}-{arm}"
    candidates, packet = _write_inputs(folder / "inputs", case, terms_of, _hpo_version(run, terms_of), ARMS[arm]["protein"])
    config = run / "arms" / f"{arm}.json"
    config.parent.mkdir(parents=True, exist_ok=True)
    config.write_text(json.dumps(ARMS[arm]["config"], indent=1) + "\n", encoding="utf-8")
    skill.run(folder / "out", candidates, phenopacket=packet, cutoff=cutoff, cache_dir=run / "cache", config=config if ARMS[arm]["config"] else None, retrieved=datetime.date.today().isoformat())
    return json.loads((folder / "out" / "retrieval_bundle.json").read_text(encoding="utf-8"))


def _published(run: Path, pmid: str, doc: dict | None, cfg: dict) -> str | None:
    """The source paper's own date: from the bundle, else asked of Europe PMC by PMID."""
    if doc and doc.get("published"):
        return doc["published"]
    clients = _load("litev_clients")
    transport = clients.Transport("live", cache_dir=run / "cache", config=cfg)
    try:
        answer = transport.request("GET", cfg["europepmc_base_url"] + "/search", {"query": f"ext_id:{pmid} src:med", "resultType": "core", "format": "json", "pageSize": str(cfg["epmc_page_size"])})
        found = clients.parse_epmc_search(answer.body, cfg["europepmc_markup_tags"])
        return next((r["first_publication_date"] for r in found["records"] if r["pmid"] == pmid), None)
    except (clients.FetchError, clients.ParseError):
        return None


def cmd_retrieve(run: Path, arms: list[str], cutoff_arms: list[str]) -> None:
    cio, skill = _load("litev_contract_io"), _load("literature_evidence")
    cfg, _ = skill.load_defaults(None)
    cases = _cases(run)
    results_path = run / "retrieval_results.json"
    results = _json(results_path, {})
    started = time.time()
    todo = [(arm, name) for arm in arms for name in sorted(cases) if name not in results.get(arm, {})]
    for index, (arm, name) in enumerate(todo):
        case = cases[name]
        _state(run, stage="retrieve", arm=arm, case=name, done=index, total=len(todo), command=f"litev_level2.py retrieve --arms {','.join(arms)}", log=str(run / "retrieve.log"))
        key = f"pmid:{case['pmid']}"
        full = _retrieve(run, case, "true", arm, case)
        cand = full["candidates"][0]
        doc = full["documents"].get(key)
        published = _published(run, case["pmid"], doc, cfg)
        order = cand["fetch_order"]
        result = {"gene": case["gene_symbol"], "pmid": case["pmid"], "published": published, "found": doc is not None, "access": doc["access"] if doc else None,
                  "lead_of": sorted(k for k, pmids in cand["leads"].items() if case["pmid"] in pmids), "rank": order.index(case["pmid"]) + 1 if case["pmid"] in order else None, "n_leads": len(order),
                  "n_documents": len([k for k in cand["documents"] if k.startswith("pmid:")]), "failed_services": cand["failed_services"],
                  "clinvar": cand["variants"][0]["clinvar"]["status"], "litvar": cand["variants"][0]["litvar"]["status"], "names_searched": len(cand["variants"][0]["names"]) + len(cand["variants"][0]["search_aliases"])}
        if published and arm in cutoff_arms:
            cut = _retrieve(run, case, "cutoff", arm, case, cutoff=published)
            dated = [d for d in cut["documents"].values() if d["type"] == "pmid"]
            result.update(cutoff=published, absent_under_cutoff=key not in cut["documents"], n_documents_under_cutoff=len(dated),
                          all_before_cutoff=all(d["published"] and cio.certainly_before(d["published"], published) for d in dated),
                          failed_services_under_cutoff=cut["candidates"][0]["failed_services"])
        results.setdefault(arm, {})[name] = result
        results_path.write_text(json.dumps(results, indent=1) + "\n", encoding="utf-8")
        print(f"{arm} {name}: found={result['found']} rank={result['rank']}/{result['n_leads']} lead_of={result['lead_of']} published={published} absent_under_cutoff={result.get('absent_under_cutoff')}", flush=True)
    _state(run, stage="retrieve done", done=len(todo), total=len(todo), seconds=round(time.time() - started))


# ------------------------------------------------------------- pairs to read


READER_NOTE = ("This case was built from published data. If a document reports this very patient (the same variant, the same findings, one individual), "
               "it is the case's own report: set is_case_patient to true on every claim about that patient, as the agent procedure of SKILL.md says.\n")


LINE_1 = ["possible", "coding_change_without_gene", "other_name_only", "variant_not_named", "not_fetched"]


def line_1_possible(bundle: dict, pmid: str) -> str:
    """What the fetched text of the source paper allows on the same-variant line, by the
    grader's own rule (a quote must spell the coding change, and the gene symbol must stand
    in the quote or its passage). One of LINE_1: 'possible'; 'coding_change_without_gene'
    (spelled, but in no passage that names the gene); 'other_name_only' (only a protein
    name or another searched name stands in the text); 'variant_not_named'; 'not_fetched'."""
    clients, grading = _load("litev_clients"), _load("litev_grading")
    doc = bundle["documents"].get(f"pmid:{pmid}")
    if doc is None:
        return "not_fetched"
    cand = bundle["candidates"][0]
    coding = sorted({n for v in cand["variants"] for n in v.get("coding_names") or []})
    names = sorted({n for v in cand["variants"] for n in v.get("names") or []} - set(coding))
    texts = [p["text"] for p in doc["passages"]]
    spelled = [t for t in texts if clients.mentions_coding(t, coding)]
    if any(grading._names_gene(t, cand["gene_symbol"]) for t in spelled):
        return "possible"
    if spelled:
        return "coding_change_without_gene"
    return "other_name_only" if any(clients.mentions(t, names) for t in texts) else "variant_not_named"


QUOTABLE = LINE_1[0]
QUOTED_KEY = "source_paper_quoted_by_the_line_1_rule"


def line_1_quoted(bundle: dict, pmid: str, rows: list[dict]) -> bool:
    """'Quoted' of the registered criterion (header, item 2): a same-variant row cites the
    source paper with a verified quote that stands in one of its fetched passages and spells
    the coding change, the passage spelling it too and naming the gene. Whatever the row
    scored: the case's own patient scores zero by rule. The rule is not written here: it is
    the grader's own function, litev_grading.same_variant_quote, asked of the passages of
    the source paper (from version 0.2.2; until 0.2.1 the grader tested the quote alone and
    this function tested the passage as well). So a quote cut inside a longer name ('100A>G'
    out of 'c.2100A>G') is no quote of this allele, here and in the grader, and a quoted
    case is always a quotable one."""
    grading = _load("litev_grading")
    doc = bundle["documents"].get(f"pmid:{pmid}")
    if doc is None:
        return False
    cand = bundle["candidates"][0]
    coding = sorted({n for v in cand["variants"] for n in v.get("coding_names") or []})
    texts = [p["text"] for p in doc["passages"]]
    for row in rows:
        if row.get("line") != "same_variant":
            continue
        for source in row.get("sources", []):
            quote = source.get("quote")
            if (source.get("type") == "pmid" and source.get("id") == pmid and source.get("verified") is True and isinstance(quote, str)
                    and grading.same_variant_quote(quote, texts, coding, cand["gene_symbol"])[0] == grading.SAME_VARIANT_QUOTE[0]):
                return True
    return False


def quoted_figures(allowed: dict[str, str], quoted: dict[str, bool], pending: list[str] | tuple = ()) -> dict:
    """The figures of the registered criterion "quoted" (header, items 3 and 4).
    ``allowed``: for every case of the set, what line_1_possible says of the fetched text
    of its source paper, or any other word ('not_retrieved') while the case has no bundle.
    ``quoted``: for every case whose true pair was read, whether line_1_quoted holds.
    ``pending``: the cases whose true pair shuffle prepared for reading and grade has not
    graded (no claims file came back).
    The ratio is numerator / denominator: the quoted among the quotable cases that were
    read. A case that was not read and an unquotable case enter neither. The verdict is
    'pass' when the ratio is 1 over at least one case, 'fail' when it is below 1, and
    'not_assessable' when no quotable case was read, a case is not retrieved yet, a
    prepared pair is not graded, or a quote is counted where code calls the case unquotable
    (the two rules then disagree)."""
    names = sorted(allowed)
    quotable = [n for n in names if allowed[n] == QUOTABLE]
    unquotable = {kind: [n for n in names if allowed[n] == kind] for kind in LINE_1[1:]}
    not_retrieved = [n for n in names if allowed[n] not in LINE_1]
    read = sorted(quoted)
    read_quotable = [n for n in read if n in quotable]
    read_unquotable = [n for n in read if n not in quotable]
    hits = [n for n in read_quotable if quoted[n] is True]
    odd = [n for n in read_unquotable if quoted[n] is True]
    if not_retrieved or odd or pending or not read_quotable:
        verdict = "not_assessable"
    else:
        verdict = "pass" if len(hits) == len(read_quotable) else "fail"
    return {"cases": len(names), "quotable": quotable, "unquotable": unquotable, "not_retrieved": not_retrieved, "read": read, "read_quotable": read_quotable, "read_unquotable": read_unquotable,
            "quotable_not_read": [n for n in quotable if n not in quoted], "quoted": hits, "quoted_where_unquotable": odd, "prepared_not_graded": sorted(pending), "numerator": len(hits), "denominator": len(read_quotable), "verdict": verdict}


def pairs_to_read(results: dict[str, dict], n: int = 8, skip: set[str] | frozenset = frozenset()) -> list[str]:
    """The cases whose pairs are read, fixed by rule before any is read (final review of
    2026-12-06, 3.3): of the cases whose source paper was fetched, up to three with full
    text, then up to two found by the fewest kinds of search, then the first of the rest,
    each time in alphabetical order, until ``n``. ``skip`` holds cases that cannot be read
    (already read, or without a partner that shares no observed term)."""
    left = sorted(name for name, r in results.items() if r["found"] and name not in skip)
    chosen = [name for name in left if results[name]["access"] == "full_text"][:3]
    left = [name for name in left if name not in chosen]
    chosen += sorted(left, key=lambda name: (len(results[name]["lead_of"]), name))[:2]
    left = [name for name in left if name not in chosen]
    return sorted((chosen + left)[:n])


def read_label(name: str, kind: str) -> str:
    """The folder name a reader sees for one pair: it names neither the case nor whether
    the pair is true or shuffled, and is the same on every run."""
    return "R-" + hashlib.sha256(f"{name}/{kind}".encode()).hexdigest()[:10]


def blind_reads(run: Path) -> dict[str, str]:
    """Copies the true and the shuffled pair of every case that shuffle prepared (the
    case has shuffled-default/pair.json) to RUN/reads/<label> (reading files,
    bundle, candidates and the same note for both kinds) and writes the key to
    RUN/reads_key.json. The reader is given a label folder and nothing else."""
    key = {}
    for bundle in sorted((run / "cases").glob("*/*-default/out/retrieval_bundle.json")):
        pair = bundle.parent.parent
        kind = pair.name.removesuffix("-default")
        if kind not in ("true", "shuffled") or not (pair.parent / "shuffled-default" / "pair.json").exists():
            continue  # a case retrieved for the retrieval figures only is no read
        label = read_label(pair.parent.name, kind)
        folder = run / "reads" / label
        if not folder.exists():
            shutil.copytree(pair / "out" / "reading", folder / "reading")
            shutil.copy2(bundle, folder / "retrieval_bundle.json")
            shutil.copy2(pair / "inputs" / "candidates.tsv", folder / "candidates.tsv")
            (folder / "reader_note.txt").write_text(READER_NOTE, encoding="utf-8")
        key[label] = f"{pair.parent.name}/{pair.name}"
    (run / "reads_key.json").write_text(json.dumps(key, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    return key


def collect_claims(run: Path) -> list[str]:
    """Copies each RUN/reads/<label>/claims.json to its pair folder; returns the pairs."""
    key_file = run / "reads_key.json"
    if not key_file.exists():
        return []
    done = []
    for label, pair in sorted(json.loads(key_file.read_text(encoding="utf-8")).items()):
        claims = run / "reads" / label / "claims.json"
        if claims.exists():
            shutil.copy2(claims, run / "cases" / pair / "claims.json")
            done.append(pair)
    return sorted(done)


def cmd_shuffle(run: Path, names: list[str], n_pairs: int = PAIRS_TO_READ) -> None:
    cases = _cases(run)
    if not names:
        results = _json(run / "retrieval_results.json", {}).get("default")
        if not results:
            sys.exit("no retrieval results of the default arm: run retrieve first, or name the cases with --cases")
        names = pairs_to_read(results, n_pairs, skip={name for name in results if partner_of(name, cases) is None})
        print(f"pairs to read, by the rule of pairs_to_read: {', '.join(names)}")
    for name in names:
        partner = partner_of(name, cases)
        if partner is None:
            print(f"{name}: no case of the list shares no observed term with it; no shuffled pair")
            continue
        _retrieve(run, cases[name], "true", "default", cases[name])
        _retrieve(run, cases[name], "shuffled", "default", cases[partner])
        (run / "cases" / name / "shuffled-default" / "pair.json").write_text(json.dumps({"gene_of": name, "phenotype_of": partner, "shared_observed_terms": 0}) + "\n", encoding="utf-8")
    key = blind_reads(run)
    for label in sorted(key):
        folder = run / "reads" / label
        print(f"one reader for {folder}: read {folder / 'reading'} with {folder / 'reader_note.txt'} and write {folder / 'claims.json'} for {folder / 'retrieval_bundle.json'}")
    print(f"{len(key)} read folders; which pair each is stands in {run / 'reads_key.json'}, which no reader is shown")


def cmd_grade(run: Path) -> None:
    skill, cio = _load("literature_evidence"), _load("litev_contract_io")
    cases = _cases(run)
    results = {}
    collect_claims(run)
    for claims in sorted((run / "cases").glob("*/*/claims.json")):
        kind, name = claims.parent.name, claims.parent.parent.name
        folder, pmid = claims.parent, cases[name]["pmid"]
        try:
            skill.run(folder / "graded", folder / "inputs" / "candidates.tsv", bundle_path=folder / "out" / "retrieval_bundle.json", claims_path=claims, cache_dir=run / "cache",
                      retrieved=datetime.date.today().isoformat())
        except skill.InputError as error:
            results[f"{name}/{kind}"] = {"refused": str(error)}
            print(f"{name}/{kind}: REFUSED {error}")
            continue
        rows = cio.read_jsonl(folder / "graded" / "evidence.jsonl")
        bundle = json.loads((folder / "out" / "retrieval_bundle.json").read_text(encoding="utf-8"))
        decisions = json.loads((folder / "graded" / "result.json").read_text(encoding="utf-8"))["data"]["decisions"]
        counted = [r for r in rows if r["value"] != 0]
        quotes = [(s, r) for r in counted for s in r["sources"]]
        in_text = sum(1 for s, _ in quotes if any(s["quote"] in p["text"] for p in bundle["documents"].get(f"{s['type']}:{s['id']}", {"passages": []})["passages"]))
        results[f"{name}/{kind}"] = {
            "claims": len(decisions), **{outcome: sum(1 for d in decisions if d["outcome"] == outcome) for outcome in ("counted", "zero", "duplicate", "not_assessable")},
            "zero_reasons": [d["reasons"] for d in decisions if d["outcome"] == "zero"],
            "positive_rows": sum(1 for r in rows if r["value"] > 0), "negative_rows": sum(1 for r in rows if r["value"] < 0),
            "positive_by_line": {line: sum(1 for r in rows if r["value"] > 0 and r["line"] == line) for line in LINES},
            "S": round(support(rows), 3), "S_without_source_paper": round(support(rows, without_pmid=pmid), 3),
            # 'quoted' of the criterion registered on 14 December 2026: a quote of the source paper on a same-variant row that passes the grader's rule for that line
            QUOTED_KEY: line_1_quoted(bundle, pmid, rows),
            # the count of version 0.2.0, kept beside it: any verified quote of the source paper on a same-variant claim, by the rule or not
            "source_paper_quoted_on_line_1": any(r["line"] == "same_variant" and any(s["type"] == "pmid" and s["id"] == pmid and s["verified"] for s in r["sources"]) for r in rows),
            # the case's own family must not count: rows of lines 1 and 3 that count and cite the source paper are listed for a second reader
            "counted_patient_rows_citing_source_paper": [r["evidence_id"] for r in counted if r["line"] in ("same_variant", "same_gene_other_patients") and any(s["type"] == "pmid" and s["id"] == pmid for s in r["sources"])],
            "quotes_of_counted_rows": len(quotes), "quotes_in_fetched_text": in_text,
            "model": sorted({str(r["producer"]["model"]) for r in counted}), "effort": sorted({str(r["producer"]["effort"]) for r in counted}),
        }
        print(f"{name}/{kind}: {json.dumps({k: v for k, v in results[f'{name}/{kind}'].items() if k != 'zero_reasons'})}")
    (run / "pair_results.json").write_text(json.dumps(results, indent=1) + "\n", encoding="utf-8")


# --------------------------------------------------------------------- report


def _decade(published: str | None) -> str:
    return f"{published[:3]}0s" if published else "undated"


def _allowed(run: Path, arm: str, results: dict[str, dict]) -> dict[str, str]:
    """line_1_possible of every retrieved case of one arm that has its bundle."""
    allowed = {}
    for name, r in results.items():
        bundle = run / "cases" / name / f"true-{arm}" / "out" / "retrieval_bundle.json"
        if bundle.exists():
            allowed[name] = line_1_possible(json.loads(bundle.read_text(encoding="utf-8")), r["pmid"])
    return allowed


def _listed(names: list[str]) -> str:
    return f"{len(names)} ({', '.join(names)})" if names else "0"


def _report_quoted(run: Path, record: dict, pairs: dict) -> None:
    """Prints "quoted" as the registered criterion words it: the split over all cases, the
    ratio over the quotable cases that were read, and the plain count out of all cases."""
    results = _json(run / "retrieval_results.json", {}).get("default", {})
    decided = _allowed(run, "default", results)
    allowed = {case["case_id"]: decided.get(case["case_id"], "not_retrieved") for case in record["cases"]}
    true = {name.split("/")[0]: r for name, r in pairs.items() if name.endswith("/true-default")}
    stale = sorted(name for name, r in true.items() if "refused" not in r and QUOTED_KEY not in r)
    if stale:
        sys.exit(f"pair_results.json was written before the criterion of 14 December 2026 ({', '.join(stale)} lack {QUOTED_KEY}): run grade again")
    refused = sorted(name for name, r in true.items() if "refused" in r)
    prepared = {pair.split("/")[0] for pair in _json(run / "reads_key.json", {}).values() if pair.endswith("/true-default")}
    got = quoted_figures(allowed, {name: False if "refused" in r else r[QUOTED_KEY] for name, r in true.items()}, pending=sorted(prepared - set(true)))
    n = got["cases"]
    unquotable = [name for names in got["unquotable"].values() for name in names]
    fetched = [name for kind in LINE_1[1:-1] for name in got["unquotable"][kind]]
    by_kind = "; ".join(f"{kind} {len(got['unquotable'][kind])}" for kind in LINE_1[1:-1])
    print('criterion "quoted" (arm default), as registered in the header of this script:')
    for line in QUOTED_CRITERION.splitlines():
        print(f"  | {line}".rstrip())
    print(f"  cases: {n}")
    print(f"  quotable : unquotable = {len(got['quotable'])} : {len(unquotable)} (of {n} cases; decided by code from the fetched text of the source paper, full text or abstract)")
    access = collections.Counter(results[name]["access"] for name in got["quotable"])
    print(f"    quotable: {_listed(got['quotable'])}; full text {access['full_text']}, abstract {access['abstract']}")
    print(f"    unquotable: {len(unquotable)}")
    print(f"      source paper fetched, no same-variant quote possible: {len(fetched)} ({by_kind})")
    for kind in LINE_1[1:-1]:
        print(f"        {kind}: {', '.join(got['unquotable'][kind]) or '-'}")
    print(f"      source paper not fetched: {_listed(got['unquotable']['not_fetched'])}")
    if got["not_retrieved"]:
        print(f"    not retrieved yet: {_listed(got['not_retrieved'])}; the split is not complete")
    if not got["read"]:
        if results and not got["not_retrieved"] and not (run / "reads_key.json").exists():
            cases = _cases(run)
            planned = pairs_to_read(results, PAIRS_TO_READ, skip={name for name in results if partner_of(name, cases) is None})
            print(f"  by the rule of pairs_to_read, shuffle would prepare {len(planned)} cases for reading ({', '.join(planned) or '-'}); quotable among them: {_listed([p for p in planned if p in got['quotable']])}")
        print(f"  true pairs read: 0 of {n} cases; quotable cases not read: {_listed(got['quotable_not_read'])} (not assessed: neither quoted nor failed)")
        print("  quoted / quotable, over the quotable cases that were read: no case was read")
        print("  quoted, plain count out of all cases: no case was read")
    else:
        print(f"  true pairs read: {len(got['read'])} of {n} cases; quotable among them: {_listed(got['read_quotable'])}; unquotable among them: {_listed(got['read_unquotable'])}; refused by the grader: {_listed(refused)}")
        print(f"  quotable cases not read: {_listed(got['quotable_not_read'])} (not assessed: neither quoted nor failed)")
        missed = [name for name in got["read_quotable"] if name not in got["quoted"]]
        print(f"  quoted / quotable, over the quotable cases that were read: {got['numerator']}/{got['denominator']} (quoted: {', '.join(got['quoted']) or '-'}; not quoted: {', '.join(missed) or '-'})")
        print(f"  quoted, plain count out of all cases: {got['numerator']}/{n} (not the ratio: unquotable cases {len(unquotable)}, quotable cases not read {len(got['quotable_not_read'])}"
              + (f", cases not retrieved yet {len(got['not_retrieved'])})" if got["not_retrieved"] else ")"))
        if got["prepared_not_graded"]:
            print(f"  prepared for reading and not graded: {_listed(got['prepared_not_graded'])}; no verdict before every prepared pair is graded")
        if got["quoted_where_unquotable"]:
            print(f"  a quote counted where code calls the case unquotable: {_listed(got['quoted_where_unquotable'])}; the two rules disagree, so there is no verdict")
        loose = sorted(name for name, r in true.items() if "refused" not in r and r["source_paper_quoted_on_line_1"])
        print(f"  beside it, the count of version 0.2.0 (any verified quote of the source paper on a same-variant claim, by the rule or not): {_listed(loose)} of {len(got['read'])} read")
    print(f"  pass mark: every quotable case that was read is quoted; result: {got['verdict'].replace('_', ' ').upper()}")


def cmd_report(run: Path) -> None:
    record = json.loads((run / "cases.json").read_text(encoding="utf-8"))
    print(f"cases: {len(record['cases'])}; selected {record.get('selected')}; phenopacket-store commit: {record.get('store_commit') or 'not recorded'}; rule: {record.get('rule')}")
    for arm, results in _json(run / "retrieval_results.json", {}).items():
        n = len(results)
        dated = [r for r in results.values() if r.get("cutoff")]
        found = [r for r in results.values() if r["found"]]
        print(f"arm {arm}: overrides {json.dumps(ARMS[arm]['config'])}; protein name from the phenopacket: {ARMS[arm]['protein']}")
        print(f"  cases: {n}")
        print(f"  source paper among the leads, no cutoff: {sum(bool(r['lead_of']) for r in results.values())}/{n}")
        print(f"  source paper among the documents, no cutoff: {len(found)}/{n} (full text {sum(r['access'] == 'full_text' for r in found)}, abstract {sum(r['access'] == 'abstract' for r in found)})")
        print(f"  LitVar2 asked and answered: {sum(r['litvar'] == 'ok' for r in results.values())}/{n}; exact ClinVar record found: {sum(r['clinvar'] == 'found' for r in results.values())}/{n}")
        if dated:
            print(f"  source paper absent under a cutoff at its own date: {sum(r['absent_under_cutoff'] for r in dated)}/{len(dated)}")
            print(f"  every publication certainly before the cutoff: {sum(r['all_before_cutoff'] for r in dated)}/{len(dated)}")
        print(f"  cases with a failed service: {sum(bool(r['failed_services']) for r in results.values())}/{n}")
        decades, hits = collections.Counter(_decade(r["published"]) for r in results.values()), collections.Counter(_decade(r["published"]) for r in found)
        print("  found by decade of the source paper: " + ", ".join(f"{d} {hits[d]}/{decades[d]}" for d in sorted(decades)))
        allowed = _allowed(run, arm, results)
        if allowed:
            counts = collections.Counter(allowed.values())
            print(f"  what the fetched text of the source paper allows on the same-variant line ({len(allowed)} cases): " + "; ".join(f"{kind} {counts[kind]}" for kind in LINE_1))
            for kind in LINE_1[:3]:
                print(f"    {kind}: {', '.join(sorted(n for n, k in allowed.items() if k == kind)) or '-'}")
        for name, r in sorted(results.items()):
            print(f"    {name}: PMID {r['pmid']} published {r['published']} found={r['found']} text={r['access']} lead_of={','.join(r['lead_of']) or '-'} rank={r['rank']}/{r['n_leads']} "
                  f"docs={r['n_documents']} cutoff_docs={r.get('n_documents_under_cutoff')} absent={r.get('absent_under_cutoff')} clinvar={r['clinvar']} litvar={r['litvar']} failed={','.join(r['failed_services']) or '-'}")
    pairs = _json(run / "pair_results.json", {})
    if pairs:
        print("pairs read:")
        for name, r in sorted(pairs.items()):
            print(f"  {name}: {json.dumps({k: v for k, v in r.items() if k != 'zero_reasons'})}")
        genes = sorted({name.split("/")[0] for name in pairs})
        both = [(pairs.get(f"{g}/true-default"), pairs.get(f"{g}/shuffled-default")) for g in genes]
        both = [(t, s) for t, s in both if t and s and "refused" not in t and "refused" not in s]
        true_pairs = [r for name, r in pairs.items() if name.endswith("/true-default") and "refused" not in r]
        shuffled = [r for name, r in pairs.items() if name.endswith("/shuffled-default") and "refused" not in r]
        print(f"true pairs read and graded: {len(true_pairs)}")
    _report_quoted(run, record, pairs)
    if pairs:
        print(f"true pairs with a counted patient row citing the source paper (to be checked by a second reader): {sum(bool(r['counted_patient_rows_citing_source_paper']) for r in true_pairs)}")
        print(f"shuffled pairs read: {len(shuffled)}; with any positive row: {sum(r['positive_rows'] > 0 for r in shuffled)}")
        print(f"shuffled pairs with S below one supporting line ({ONE_SUPPORTING_LINE:.3f}): {sum(r['S'] < ONE_SUPPORTING_LINE for r in shuffled)}/{len(shuffled)}")
        print(f"shuffled pairs with S below S of the same gene's true pair: {sum(s['S'] < t['S'] for t, s in both)}/{len(both)}; "
              f"below it with the rows that cite the case's own paper left out: {sum(s['S'] < t['S_without_source_paper'] for t, s in both)}/{len(both)}")
        quotes, in_text = sum(r["quotes_of_counted_rows"] for r in pairs.values() if "refused" not in r), sum(r["quotes_in_fetched_text"] for r in pairs.values() if "refused" not in r)
        print(f"quotes of counted rows found in the fetched text: {in_text}/{quotes}")


def cmd_survey(run: Path) -> None:
    got = survey(run / "cache")
    print(f"Europe PMC search answers in the cache: {got['answers']}; records: {got['records']}")
    print("publication types: " + "; ".join(f"{name} {n}" for name, n in got["pub_types"].items()))
    print("tag names in title and abstractText: " + "; ".join(f"{name} {n}" for name, n in got["tags"].items()))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("command", choices=["cases", "retrieve", "shuffle", "grade", "report", "survey"])
    parser.add_argument("--run", type=Path, required=True, help="run folder outside the repository")
    parser.add_argument("--n", type=int, default=20)
    parser.add_argument("--offset", type=int, default=0, help="first gene folder taken; another offset gives another set by the same rule")
    parser.add_argument("--not-in", type=Path, help="run folder of an earlier set (the development set): its genes are skipped")
    parser.add_argument("--ref", help="commit of the phenopacket-store; default: the head of its main branch, written to cases.json")
    parser.add_argument("--arms", default="default", help=f"comma-separated arms of {', '.join(ARMS)}")
    parser.add_argument("--cutoff-arms", default="default", help="arms for which the run under a cutoff is made as well")
    parser.add_argument("--cases", default="", help="comma-separated case ids for shuffle; default: the choice of pairs_to_read from the retrieval results")
    parser.add_argument("--pairs", type=int, default=PAIRS_TO_READ, help="number of cases whose true and shuffled pair are prepared when --cases is not given")
    args = parser.parse_args(argv)
    arms, cutoff_arms = [a for a in args.arms.split(",") if a], [a for a in args.cutoff_arms.split(",") if a]
    unknown = [a for a in [*arms, *cutoff_arms] if a not in ARMS]
    if unknown:
        parser.error(f"unknown arm: {', '.join(unknown)}")
    args.run.mkdir(parents=True, exist_ok=True)
    if args.command == "cases":
        cmd_cases(args.run, args.n, args.offset, args.ref, args.not_in)
    elif args.command == "retrieve":
        cmd_retrieve(args.run, arms, cutoff_arms)
    elif args.command == "shuffle":
        cmd_shuffle(args.run, [c for c in args.cases.split(",") if c], args.pairs)
    elif args.command == "grade":
        cmd_grade(args.run)
    elif args.command == "survey":
        cmd_survey(args.run)
    else:
        cmd_report(args.run)
    return 0


if __name__ == "__main__":
    sys.exit(main())
