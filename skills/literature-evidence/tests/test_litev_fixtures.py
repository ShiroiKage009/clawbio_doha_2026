"""What recorded/ may hold, and the step of tools/litev_record.py that keeps it so.

User decision of 6 December 2026 (final review F11): a Europe PMC record stays in the
fixtures only where the record's own ``license`` field is ``cc by``; every other record is
a synthetic row in the same layout. A NOTICE beside the recordings names each service's
licence, the capture dates and every article whose text is kept.

The unit tests below feed synthetic rows in the layout of a real Europe PMC core answer.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

from hypothesis import given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parents[1]
RECORDED = SKILL_DIR / "recorded"


def _load(name: str, folder: Path = SKILL_DIR):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, folder / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


record = _load("litev_record", SKILL_DIR / "tools")
clients = _load("litev_clients")
TAGS = json.loads((SKILL_DIR / "litev_defaults.json").read_text(encoding="utf-8"))["europepmc_markup_tags"]["value"]


def recordings(service: str) -> list[tuple[Path, dict]]:
    out = []
    for path in sorted(RECORDED.glob("*.json")):
        rec = json.loads(path.read_text(encoding="utf-8"))
        if rec["service"] == service:
            out.append((path, rec))
    return out


def epmc_results() -> list[tuple[str, dict]]:
    return [(path.name, res) for path, rec in recordings("europepmc") for res in json.loads(rec["body"])["resultList"]["result"]]


def real(pmid: str, licence: str | None, year: str = "2021") -> dict:
    """One result in the layout of a real core answer (fields as recorded 2026-12-06), with invented values."""
    res = {"id": pmid, "source": "MED", "pmid": pmid, "pmcid": f"PMC{pmid}", "doi": f"10.0000/invented.{pmid}", "title": f"Invented title of article {pmid}.",
           "authorString": f"Inventor{pmid} A, Other B.", "pubYear": year, "pubTypeList": {"pubType": ["Review", "Journal Article"]}, "isOpenAccess": "Y",
           "firstPublicationDate": f"{year}-06-15", "journalInfo": {"journal": {"title": f"Invented Journal {pmid}"}}, "abstractText": f"Invented abstract {pmid}."}
    if licence:
        res["license"] = licence
    return res


def body_of(results: list[dict]) -> str:
    return json.dumps({"version": "6.9", "hitCount": len(results), "resultList": {"result": results}})


# ----------------------------------------------------------- the synthesis step


def test_a_record_without_cc_by_becomes_a_synthetic_row_in_the_same_layout():
    rows = [real("31000001", "cc by"), real("31000002", "cc by-nc-nd", "1995"), real("31000003", None, "2004")]
    out, replaced = record.synthesize_europepmc(body_of(rows))
    kept, closed, unlicensed = json.loads(out)["resultList"]["result"]
    assert replaced == 2 and json.loads(out)["hitCount"] == 3
    assert kept == rows[0], "a CC BY record stays as the service gave it"
    for row, original in ((closed, rows[1]), (unlicensed, rows[2])):
        assert record.is_synthetic_pmid(row["pmid"]) and row["id"] == row["pmid"] and row["source"] == "MED"
        assert row["title"].startswith("Synthetic fixture record") and "license" not in row and "abstractText" not in row and "doi" not in row and "pmcid" not in row
        assert row["pubYear"] == original["pubYear"] and row["firstPublicationDate"] == f"{original['pubYear']}-01-01", "the year stays, so that a date-range answer stays within its range"
        for field in ("title", "authorString", "doi", "pmcid", "abstractText", "pmid"):
            assert str(original[field]) not in out, field
        assert original["journalInfo"]["journal"]["title"] not in out
    parsed = clients.parse_epmc_search(out, TAGS)
    assert [r["pmid"] for r in parsed["records"]] == [kept["pmid"], closed["pmid"], unlicensed["pmid"]], "the parser reads a synthetic row as it reads a real one"
    assert parsed["records"][1]["first_publication_date"] == "1995-01-01" and parsed["records"][1]["abstract"] is None


def test_the_same_article_gets_the_same_synthetic_identifier_in_every_answer_and_the_step_can_run_twice():
    one, _ = record.synthesize_europepmc(body_of([real("31000002", None), real("31000001", "cc by")]))
    two, _ = record.synthesize_europepmc(body_of([real("31000009", "cc by-nc"), real("31000002", None)]))
    assert json.loads(one)["resultList"]["result"][0] == json.loads(two)["resultList"]["result"][1]
    assert json.loads(one)["resultList"]["result"][0]["pmid"] != json.loads(two)["resultList"]["result"][0]["pmid"]
    again, replaced = record.synthesize_europepmc(one)
    assert (again, replaced) == (one, 0)
    assert not record.is_synthetic_pmid("7719344") and not record.is_synthetic_pmid("43017432")


@given(rows=st.lists(st.tuples(st.integers(1, 45_000_000), st.sampled_from(["cc by", "cc by-nc", "cc by-nc-nd", "cc0", None]), st.integers(1950, 2026)), max_size=8, unique_by=lambda r: r[0]))
@settings(deadline=None, max_examples=150)
def test_property_nothing_of_a_record_without_cc_by_is_left_and_no_record_is_lost(rows):
    results = [real(str(pmid), licence, str(year)) for pmid, licence, year in rows]
    out, replaced = record.synthesize_europepmc(body_of(results))
    new = json.loads(out)["resultList"]["result"]
    assert len(new) == len(results) and replaced == sum(1 for _, licence, _ in rows if licence != "cc by")
    for before, after in zip(results, new):
        if before.get("license") == "cc by":
            assert after == before
        else:
            assert record.is_synthetic_pmid(after["pmid"]) and after["pubYear"] == before["pubYear"]
            assert not {before["title"], before["authorString"], before["doi"], before["abstractText"]} & {v for v in after.values() if isinstance(v, str)}


# ------------------------------------------------------------- the folder itself


def test_every_europe_pmc_record_in_the_fixtures_is_cc_by_or_synthetic():
    results = epmc_results()
    assert results, "recorded/ holds Europe PMC answers"
    licences = {res.get("license") for _, res in results if not record.is_synthetic_pmid(str(res.get("pmid")))}
    assert licences == {"cc by"}, f"a record without a CC BY licence is in recorded/: {sorted(str(x) for x in licences)}"
    for name, res in results:
        if record.is_synthetic_pmid(str(res.get("pmid"))):
            assert res["title"].startswith("Synthetic fixture record") and "abstractText" not in res and "license" not in res, name
    assert any(record.is_synthetic_pmid(str(res.get("pmid"))) for _, res in results), "the answers still hold the rows that stand for the other records"


def test_article_text_beyond_the_title_is_kept_only_for_cc_by_articles():
    open_pmids = {str(res["pmid"]) for _, res in epmc_results() if res.get("license") == "cc by"}
    for path, rec in recordings("pubtator3"):
        if "/export/" not in rec["request"]["url"] or rec["status"] != 200:
            continue
        for doc in json.loads(rec["body"])["PubTator3"]:
            if len(doc["passages"]) > 1:
                assert str(doc["pmid"]) in open_pmids, f"{path.name}: text of PMID {doc['pmid']} is kept without a CC BY record"


def test_a_synthetic_record_is_answered_as_a_publication_pubtator3_does_not_hold():
    """A synthetic row is a lead like any other, so its text is asked for. The answer is the
    one PubTator3 gave on 2026-12-06 for a PMID it did not hold (HTTP 400), marked synthetic."""
    synthetic = [(path, rec) for path, rec in recordings("pubtator3") if record.is_synthetic_pmid(str(rec["request"].get("params", {}).get("pmids", "")))]
    assert synthetic
    for path, rec in synthetic:
        assert rec["status"] == 400 and "synthetic" in rec["note"], path.name
    real_absent = [rec for _, rec in recordings("pubtator3") if rec["status"] == 400 and not record.is_synthetic_pmid(str(rec["request"]["params"]["pmids"]))]
    assert real_absent and {rec["body"] for _, rec in synthetic} == {real_absent[0]["body"]}


def test_notice_names_each_service_the_capture_dates_and_every_article_whose_text_is_kept():
    notice = (RECORDED / "NOTICE.md").read_text(encoding="utf-8")
    for service in ("Europe PMC", "PubTator3", "LitVar2", "ClinVar"):
        assert f"## {service}" in notice, service
    captured = {rec["captured"] for path in RECORDED.glob("*.json") for rec in [json.loads(path.read_text(encoding="utf-8"))]}
    for day in captured:
        assert day in notice, day
    assert "Synthetic" in notice and "6 December 2026" in notice
    open_records = {str(res["pmid"]): res for _, res in epmc_results() if res.get("license") == "cc by"}
    assert open_records
    for pmid, res in open_records.items():
        assert f"PMID {pmid}" in notice, pmid
        if res.get("doi"):
            assert res["doi"] in notice, pmid
    assert notice == record.notice_text(RECORDED), "NOTICE.md is written by tools/litev_record.py from the recordings; run it with --notice-only after a change"
