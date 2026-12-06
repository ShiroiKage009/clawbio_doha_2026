"""Tests of the recorded fixture and of the tool that builds it (tools/gkl_trim_recordings.py).

The fixture in ``demo/recorded/`` holds trimmed answers of public services (PLAN.md 9.2
fixture rules, amended 2026-12-06). A licence check of 2026-12-06 cleared every source
except Xenbase, whose terms ("Data are to be used only for purposes of research and
education."; "Commercial use is prohibited without written permission from Xenbase.",
xenbase.org/xenbase/static-xenbase/aboutMOD.jsp) do not address redistribution. Monarch
homology rows from Xenbase are therefore replaced with synthetic rows in the same layout,
and ``demo/recorded/NOTICE.md`` gives each service's licence and attribution.
"""

from __future__ import annotations

import copy
import importlib.util
import json
import re
import sys
from pathlib import Path
from urllib.parse import urlsplit

from hypothesis import given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parents[1]
RECORDED = SKILL_DIR / "demo" / "recorded"
NOTICE = RECORDED / "NOTICE.md"
MONARCH_ASSOC = "https://api-v3.monarchinitiative.org/v3/api/association"
HOMOLOGY = "biolink:GeneToGeneHomologyAssociation"


def _load(name: str, path: Path):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


gc = _load("gkl_clients", SKILL_DIR / "gkl_clients.py")
trim = _load("gkl_trim_recordings", SKILL_DIR / "tools" / "gkl_trim_recordings.py")
SPECIES_BY_TAXON = json.loads((SKILL_DIR / "gkl_defaults.json").read_text(encoding="utf-8"))["species_by_taxon"]["value"]


def recordings() -> list[tuple[Path, dict]]:
    return [(p, json.loads(p.read_text(encoding="utf-8"))) for p in sorted(RECORDED.glob("*.json"))]


def _walk(obj):
    if isinstance(obj, dict):
        yield obj
        for v in obj.values():
            yield from _walk(v)
    elif isinstance(obj, list):
        for v in obj:
            yield from _walk(v)


def _body_json(rec: dict):
    try:
        return json.loads(rec["body"])
    except (ValueError, TypeError):
        return None


def homology_recordings() -> list[dict]:
    return [r for _, r in recordings() if r["request"]["url"] == MONARCH_ASSOC and r["request"]["params"].get("category") == HOMOLOGY]


# ------------------------------------------------------------ the committed fixture


def test_no_recorded_response_holds_a_xenbase_row():
    """No recorded answer may carry a row whose primary_knowledge_source is infores:xenbase."""
    offending = []
    for path, rec in recordings():
        body = _body_json(rec)
        rows = [d for d in _walk(body) if d.get("primary_knowledge_source") == "infores:xenbase"] if body is not None else []
        if rows or '"infores:xenbase"' in str(rec["body"]):
            offending.append(path.name)
    assert offending == []


def test_monarch_requests_never_name_a_real_xenbase_gene():
    """Monarch requests about a replaced orthologue ask for its synthetic identifier."""
    for _, rec in recordings():
        if "monarchinitiative.org" not in rec["request"]["url"]:
            continue
        text = json.dumps(rec["request"]) + str(rec["body"])
        assert not re.search(r"Xenbase:XB-GENE-[0-9]", text), rec["request"]


def test_synthetic_rows_keep_the_monarch_layout_and_are_declared():
    """Each homology answer with synthetic rows keeps one key layout, its total and a note saying so."""
    synthetic = 0
    for rec in homology_recordings():
        obj = json.loads(rec["body"])
        items = obj["items"]
        assert len({tuple(i.keys()) for i in items}) == 1
        assert obj["total"] == len(items)
        mine = [i for i in items if i["primary_knowledge_source"] == trim.SYNTHETIC_SOURCE]
        if mine:
            assert "synthetic" in (rec.get("note") or "")
            assert f"{len(mine)} rows" in rec["note"]
        for row in mine:
            partner = row["subject"] if row["object"].startswith("HGNC:") else row["object"]
            assert partner.startswith(trim.FAKE_PREFIX["infores:xenbase"])
            assert row["grouping_key"] == f"{row['subject']}||{row['predicate']}|{row['object']}"
        synthetic += len(mine)
    assert synthetic == 12  # the 12 Xenbase rows counted by the licence check of 2026-12-06


def test_every_monarch_orthologue_of_a_demo_gene_has_its_phenotype_request_recorded():
    """Replay of the demo genes asks Monarch for the phenotypes of each orthologue, synthetic ones included."""
    demo_entities = {"HGNC:15999", "HGNC:3689", "HGNC:9588"}
    recorded_subjects = {r["request"]["params"].get("subject") for _, r in recordings() if r["request"]["url"] == MONARCH_ASSOC}
    fakes = 0
    for rec in homology_recordings():
        entity = rec["request"]["params"]["entity"]
        if entity not in demo_entities:
            continue
        for oid in gc.monarch_orthologues(json.loads(rec["body"])["items"], entity, SPECIES_BY_TAXON):
            assert oid in recorded_subjects, oid
            fakes += oid.startswith("Xenbase:XB-GENE-FAKE")
    assert fakes == 9  # three frog rows for each of the three demo genes


def test_recording_file_names_are_their_request_keys():
    """The transport finds recordings by request; the file name follows the request key."""
    for path, rec in recordings():
        req = rec["request"]
        assert path.stem == gc.request_key(req["method"], req["url"], req.get("params"), req.get("json"))


# ------------------------------------------------------------ the synthesis step


def _row(source: str, subject: str, obj: str = "HGNC:1", taxon: str = "NCBITaxon:8364") -> dict:
    return {
        "id": f"uuid:{subject}",
        "predicate": "biolink:orthologous_to",
        "primary_knowledge_source": source,
        "file_source": f"{source}_edges",
        "provided_by": f"{source}_edges",
        "publications": ["PUB:1"],
        "subject": subject,
        "object": obj,
        "original_subject": None,
        "evidence_count": 2,
        "grouping_key": f"{subject}||biolink:orthologous_to|{obj}",
        "subject_label": f"label-{subject}",
        "subject_namespace": subject.split(":")[0],
        "subject_taxon": taxon,
        "object_label": "HUMAN",
        "provided_by_link": {"id": f"{source}_link", "url": "https://monarch-app.monarchinitiative.org/Sources/x/"},
        "publications_links": [{"id": "PUB:1", "url": "https://identifiers.org/x/1"}],
    }


def _homology_rec(entity: str, rows: list[dict]) -> dict:
    body = {"limit": 500, "offset": 0, "total": len(rows), "items": rows, "facet_fields": [], "facet_queries": []}
    return {
        "request": {"method": "GET", "url": MONARCH_ASSOC, "params": {"entity": entity, "category": HOMOLOGY, "limit": "500", "offset": "0"}, "json": None},
        "captured": "2026-12-06", "status": 200, "headers": {"content-type": "application/json"},
        "body": json.dumps(body, separators=(",", ":")), "trimmed": None, "note": None,
    }


def _phenotype_rec(subject: str) -> dict:
    return {
        "request": {"method": "GET", "url": MONARCH_ASSOC, "params": {"subject": subject, "category": "biolink:GeneToPhenotypicFeatureAssociation", "limit": "500", "offset": "0", "compact": "true"}, "json": None},
        "captured": "2026-12-06", "status": 200, "headers": {}, "body": '{"limit":500,"offset":0,"total":0,"items":[]}', "trimmed": None, "note": None,
    }


def test_synthesis_replaces_xenbase_rows_and_rewrites_their_phenotype_requests():
    rows = [_row("infores:zfin", "ZFIN:ZDB-GENE-1"), _row("infores:xenbase", "Xenbase:XB-GENE-123"), _row("infores:xenbase", "Xenbase:XB-GENE-1234")]
    recs = [_homology_rec("HGNC:1", rows), _phenotype_rec("Xenbase:XB-GENE-123"), _phenotype_rec("ZFIN:ZDB-GENE-1")]
    out = trim.synthesize_unlicensed(copy.deepcopy(recs))
    items = json.loads(out[0]["body"])["items"]
    assert items[0] == rows[0]
    assert [i["subject"] for i in items[1:]] == ["Xenbase:XB-GENE-FAKE0001", "Xenbase:XB-GENE-FAKE0002"]
    assert all(i["primary_knowledge_source"] == trim.SYNTHETIC_SOURCE for i in items[1:])
    assert all(list(i.keys()) == list(rows[0].keys()) for i in items)
    assert all(i["publications"] is None and i["publications_links"] is None for i in items[1:])
    assert items[1]["subject_taxon"] == "NCBITaxon:8364" and items[1]["object"] == "HGNC:1"
    assert "XB-GENE-123" not in out[0]["body"]
    assert "2 rows" in out[0]["note"] and "synthetic" in out[0]["note"]
    assert out[1]["request"]["params"]["subject"] == "Xenbase:XB-GENE-FAKE0001"
    assert "synthetic" in out[1]["note"]
    assert out[2] == recs[2]


def test_synthesis_is_idempotent_and_leaves_clean_recordings_alone():
    rows = [_row("infores:panther", "HGNC:1", obj="MGI:1", taxon="NCBITaxon:10090"), _row("infores:xenbase", "Xenbase:XB-GENE-9")]
    once = trim.synthesize_unlicensed([_homology_rec("HGNC:1", rows)])
    assert trim.synthesize_unlicensed(copy.deepcopy(once)) == once
    clean = [_homology_rec("HGNC:1", rows[:1])]
    assert trim.synthesize_unlicensed(copy.deepcopy(clean)) == clean


@settings(deadline=None, max_examples=60)
@given(st.lists(st.tuples(st.sampled_from(["infores:xenbase", "infores:zfin", "infores:panther"]), st.integers(1, 40), st.booleans()), max_size=12))
def test_synthesis_never_leaves_a_xenbase_row_and_keeps_every_other_row(spec):
    """Property: rows from other sources pass unchanged, row counts and totals hold, no Xenbase row survives."""
    rows = []
    for source, n, human_is_object in spec:
        partner = {"infores:xenbase": f"Xenbase:XB-GENE-{n}", "infores:zfin": f"ZFIN:ZDB-GENE-{n}", "infores:panther": f"MGI:{n}"}[source]
        rows.append(_row(source, partner, "HGNC:7") if human_is_object else _row(source, "HGNC:7", partner))
    out = trim.synthesize_unlicensed([_homology_rec("HGNC:7", copy.deepcopy(rows))])
    obj = json.loads(out[0]["body"])
    assert len(obj["items"]) == len(rows) == obj["total"]
    assert not [i for i in obj["items"] if i["primary_knowledge_source"] == "infores:xenbase"]
    for before, after in zip(rows, obj["items"]):
        if before["primary_knowledge_source"] != "infores:xenbase":
            assert after == before
        else:
            assert list(after.keys()) == list(before.keys())
    assert not re.search(r"Xenbase:XB-GENE-[0-9]", out[0]["body"])


# ------------------------------------------------------------------ NOTICE.md


def test_notice_names_every_host_in_the_recordings():
    text = NOTICE.read_text(encoding="utf-8")
    hosts = {urlsplit(rec["request"]["url"]).hostname for _, rec in recordings()}
    assert hosts and not [h for h in sorted(hosts) if h not in text]


def test_notice_has_a_section_for_every_service_and_upstream_source():
    headings = [line[3:] for line in NOTICE.read_text(encoding="utf-8").splitlines() if line.startswith("## ") or line.startswith("### ")]
    for name in ["HGNC", "IMPC", "IntAct", "Alliance", "Monarch", "PANTHER", "ZFIN", "Alliance members", "Xenbase", "UniProt", "Gene Ontology", "Reactome", "MaveDB", "gnomAD"]:
        assert any(name in h for h in headings), name


def test_notice_states_the_capture_dates_and_releases_read_from_the_recordings():
    text = NOTICE.read_text(encoding="utf-8")
    for date in {rec["captured"] for _, rec in recordings()}:
        assert date in text
    by_url = {rec["request"]["url"]: rec for _, rec in recordings()}
    assert gc.parse_alliance_release(by_url["https://www.alliancegenome.org/api/releaseInfo"]["body"]) in text
    assert gc.parse_monarch_version(by_url["https://api-v3.monarchinitiative.org/v3/api/version"]["body"]) in text
    assert gc.parse_reactome_version(by_url["https://reactome.org/ContentService/data/database/version"]["body"]) in text
    assert gc.parse_hgnc_info(by_url["https://rest.genenames.org/info"]["body"]) in text
    for _, rec in recordings():
        if "rest.uniprot.org" in rec["request"]["url"]:
            assert rec["headers"]["x-uniprot-release"] in text


def test_notice_gives_each_recorded_mavedb_score_set_its_own_licence():
    text = NOTICE.read_text(encoding="utf-8")
    genes = next(rec for _, rec in recordings() if rec["request"]["url"].startswith("https://api.mavedb.org/api/v1/genes/"))
    sets = json.loads(genes["body"])["scoreSets"]
    variant_urns = {rec["request"]["url"].split("/score-sets/")[1].split("/")[0] for _, rec in recordings() if "/score-sets/" in rec["request"]["url"]}
    assert variant_urns <= {s["urn"] for s in sets}
    for s in sets:
        if s["urn"] in variant_urns:
            line = next((ln for ln in text.splitlines() if s["urn"] in ln), "")
            assert s["license"]["shortName"] in line and s["license"]["link"] in line
