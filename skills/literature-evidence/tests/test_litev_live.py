"""Live calls: one request per endpoint the skill uses, to show the layouts still parse.

Run with: RUN_LIVE_TESTS=1 uv run pytest skills/literature-evidence/tests/test_litev_live.py
(the gate other skills' live tests use, so the nightly sweep does not depend on four public
services). Also deselected by ``-m "not network"``. Only a gene symbol, an rsID, a position
and a PMID of published public records are sent. A failure here is a staleness signal
(SKILL.md, Maintenance): compare the answer with the recording of the same request in
recorded/.
"""

from __future__ import annotations

import importlib.util
import json
import os
import sys
from pathlib import Path

import pytest

SKILL_DIR = Path(__file__).resolve().parents[1]
pytestmark = [
    pytest.mark.network,
    pytest.mark.skipif(os.environ.get("RUN_LIVE_TESTS") != "1", reason="set RUN_LIVE_TESTS=1"),
]


def _load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


clients = _load("litev_clients")
retrieval = _load("litev_retrieval")
CFG = {k: v["value"] for k, v in json.loads((SKILL_DIR / "litev_defaults.json").read_text(encoding="utf-8")).items() if not k.startswith("_")}


@pytest.fixture(scope="module")
def live():
    return clients.Transport("live", config=CFG)


def test_europepmc_search_still_parses(live):
    body = live.request("GET", CFG["europepmc_base_url"] + "/search", {"query": "ext_id:7719344 src:med", "resultType": "core", "format": "json", "pageSize": "25"}).body
    (record,) = clients.parse_epmc_search(body, CFG["europepmc_markup_tags"])["records"]
    assert record["pmid"] == "7719344" and record["first_publication_date"] == "1995-02-01"


def test_europepmc_date_range_still_filters(live):
    """The range syntax is not in documentation that could be read; this is its check."""
    query = '(TITLE:"FGFR2" OR ABSTRACT:"FGFR2") AND ("Craniosynostosis") AND SRC:MED AND ' + CFG["europepmc_date_range_template"].format(start="1800-01-01", end="1995-12-31")
    found = clients.parse_epmc_search(live.request("GET", CFG["europepmc_base_url"] + "/search", {"query": query, "resultType": "core", "format": "json", "pageSize": "25"}).body, CFG["europepmc_markup_tags"])
    assert found["records"] and all(r["first_publication_date"] and r["first_publication_date"] < "1996" for r in found["records"])


def test_pubtator3_endpoints_still_parse(live):
    base = CFG["pubtator3_base_url"]
    entities = clients.parse_pubtator_autocomplete(live.request("GET", base + "/entity/autocomplete/", {"query": "FGFR2", "concept": "gene", "limit": "10"}).body)
    assert any(e["id"] == "@GENE_FGFR2" and e["name"] == "FGFR2" for e in entities)
    found = clients.parse_pubtator_search(live.request("GET", base + "/search/", {"text": "@GENE_FGFR2 AND Craniosynostosis", "page": "1"}).body)
    assert found["count"] > 0 and found["pmids"]
    (doc,) = clients.parse_pubtator_bioc(live.request("GET", base + "/publications/export/biocjson", {"pmids": "40843798", "full": "true"}).body)
    assert doc["pmid"] == "40843798" and doc["full_text"]


def test_litvar2_endpoints_still_parse(live):
    base = CFG["litvar2_base_url"]
    hits = clients.parse_litvar_autocomplete(live.request("GET", base + "/variant/autocomplete/", {"query": "rs79184941"}).body)
    assert hits and hits[0]["id"] == "litvar@rs79184941##"
    pubs = clients.parse_litvar_publications(live.request("GET", base + "/variant/get/" + clients.quote_path(hits[0]["id"]) + "/publications", None).body)
    assert "7719344" in pubs["pmids"]


def test_clinvar_lookups_still_find_the_allele(live):
    status, lookups, _documents = retrieval.clinvar_exact(live, CFG, "GRCh38", "10-121520163-G-C", "2026-12-06")
    assert status["status"] == "found" and status["variation_id"] == "13272", lookups
    assert retrieval.clinvar_status(live, CFG, "FGFR2", "p.(Ser252Phe)", None)["status"] == "in_clinvar"
