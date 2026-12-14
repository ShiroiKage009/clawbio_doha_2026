"""Retrieval of literature-evidence: what is asked, what a bundle holds, what a failure becomes.

Tests on recorded/ replay responses captured on 2026-12-06 and 2026-12-13; Europe PMC
records without a CC BY licence are synthetic rows there (recorded/NOTICE.md). Tests with FakeService
feed synthetic rows in the layouts of those responses, to reach cases the recordings do
not hold: a service that is down, dates of every precision, a variant without a name.
"""

from __future__ import annotations

import datetime
import importlib.util
import json
import re
import sys
from pathlib import Path

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parents[1]
SCHEMAS = SKILL_DIR / "schemas"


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
cio = _load("litev_contract_io")
CFG = {k: v["value"] for k, v in json.loads((SKILL_DIR / "litev_defaults.json").read_text(encoding="utf-8")).items() if not k.startswith("_")}
DEMO_CFG = {**CFG, **json.loads((SKILL_DIR / "demo" / "demo_config.json").read_text(encoding="utf-8"))}
DEMO_CANDIDATES = cio.read_tsv(SKILL_DIR / "demo" / "candidates.tsv", cio.load_schema("candidates", SCHEMAS))
DEMO_HPO = cio.read_tsv(SKILL_DIR / "demo" / "hpo_terms.tsv", cio.load_schema("hpo-terms", SCHEMAS))
TERMS = retrieval.proband_terms(DEMO_HPO)


def replay():
    return clients.Transport("replay", replay_dir=SKILL_DIR / "recorded", config=DEMO_CFG)


def demo_bundle(**more):
    return retrieval.retrieve(DEMO_CANDIDATES, TERMS, None, replay(), DEMO_CFG, retrieved="2026-12-06", **more)


# ------------------------------------------------------- recorded real responses


def test_demo_bundle_holds_a_report_of_the_variant_and_the_first_report_is_a_lead():
    """Known answers from outside the repository. PMID 7719344 (Wilkie et al., Nat Genet
    1995, 'Apert syndrome results from localized mutations of FGFR2 and is allelic with
    Crouzon syndrome') is the report of FGFR2 c.755C>G; LitVar2 lists it for rs79184941
    (recorded 2026-12-06), so it is a lead of the variant search. Its Europe PMC record
    carries no CC BY licence and is a synthetic row in recorded/, so the order of fetching
    has no title to go by and the demo, which fetches 12 publications, does not reach it.
    PMID 43017432 (Gowans et al., Int J Genomics 2026; CC BY) names p.Ser252Trp in its
    abstract; Europe PMC dates it 2026-11-11 (recorded 2026-12-13)."""
    bundle = demo_bundle()
    fgfr2, fake5 = bundle["candidates"]
    assert (fgfr2["gene_symbol"], fake5["gene_symbol"]) == ("FGFR2", "FAKE5")
    assert all(l["status"] == "ok" for l in fgfr2["lookups"]) and fgfr2["failed_services"] == []
    assert "7719344" in fgfr2["leads"]["variant"] and "7719344" in fgfr2["fetch_order"]
    assert "pmid:43017432" in fgfr2["documents"]
    doc = bundle["documents"]["pmid:43017432"]
    assert (doc["published"], doc["published_basis"], doc["licence"]) == ("2026-11-11", "Europe PMC firstPublicationDate", "cc by")
    assert doc["passages"][0]["text"].startswith("Spectrum of FGFR2 Mutations and Plausible Phenotypic Modifiers")
    assert any("p.Ser252Trp" in p["text"] for p in doc["passages"])
    (variant,) = fgfr2["variants"]
    assert variant["litvar"]["id"] == "litvar@rs79184941##"
    assert variant["clinvar"] == {"status": "found", "variation_id": "13272", "detail": None} and variant["clinvar_documents"] == ["clinvar:13272"]
    assert len([k for k in fgfr2["documents"] if k.startswith("pmid:")]) == DEMO_CFG["max_documents_per_candidate"]
    assert fake5["documents"] == [] and fake5["variants"] == []
    asked = [l for l in fake5["lookups"] if l["status"] != "not_queried"]
    assert asked and {l["n_hits"] for l in asked} == {0}, "the reserved symbol is answered with nothing by every service that was asked"
    assert [(l["service"], l["purpose"]) for l in fake5["lookups"] if l["status"] == "not_queried"] == [("pubtator3", "gene_phenotype")], "PubTator3 knows no gene of that name, so its search by entity was not asked"
    assert set(bundle["documents"]) == set(fgfr2["documents"])


def test_a_cutoff_keeps_only_documents_certainly_published_before_it():
    """PLAN.md 9.2: 'absent when the cutoff predates it'. Under 1996-01-01 an article that
    Europe PMC dates 1995-04-01 (PMID 7730327, CC BY, recorded 2026-12-13) is in the bundle
    and every 2026 article of the uncut bundle is gone."""
    bundle = demo_bundle(cutoff="1996-01-01")
    docs = {k: d for k, d in bundle["documents"].items() if d["type"] == "pmid"}
    assert docs["pmid:7730327"]["published"] == "1995-04-01" and "pmid:43017432" not in docs
    assert docs and all(cio.certainly_before(d["published"], "1996-01-01") for d in docs.values())
    assert all("FIRST_PDATE:[1800-01-01 TO 1995-12-31]" in l["query"] for l in bundle["candidates"][0]["lookups"] if l["service"] == "europepmc" and l["purpose"] != "document_metadata")


def test_an_excluded_source_is_not_in_the_bundle():
    assert "pmid:43017432" in demo_bundle()["documents"]
    bundle = demo_bundle(excluded=["pmid:43017432"])
    assert "pmid:43017432" not in bundle["documents"] and bundle["excluded_sources"] == ["pmid:43017432"]


def test_bundle_does_not_depend_on_input_order():
    one = demo_bundle()
    two = retrieval.retrieve(list(reversed(DEMO_CANDIDATES)), retrieval.proband_terms(list(reversed(DEMO_HPO))), None, replay(), DEMO_CFG, retrieved="2026-12-06")
    assert one == two


@pytest.mark.parametrize("build,key,expected", [
    ("GRCh38", "7-117559590-ATCT-A", ("found", "7105")),     # NM_000492.3(CFTR):c.1521_1523del (p.Phe508del); ClinVar places it at 117559591
    ("GRCh37", "7-117199644-ATCT-A", ("found", "7105")),
    ("GRCh37", "10-123279677-G-C", ("found", "13272")),      # NM_000141.5(FGFR2):c.755C>G (p.Ser252Trp)
    ("GRCh38", "10-121520163-G-T", ("not_found", None)),     # five records at the position, none with this allele
    ("GRCh38", "MT-3460-G-A", ("found", "9722")),            # NC_012920.1(MT-ND1):m.3460G>A
    ("GRCh38", "2-20500-25000-N-<DEL>", ("not_queried", None)),
])
def test_clinvar_holds_exactly_the_allele_or_not(build, key, expected):
    """ClinVar records as captured on 2026-12-06 (recorded/); the Variation IDs and names
    are the records' own. A deletion is found although ClinVar's position is the first
    deleted base and the VCF key starts one base earlier."""
    status, lookups, documents = retrieval.clinvar_exact(replay(), CFG, build, key, "2026-12-06")
    assert (status["status"], status["variation_id"]) == expected
    assert sorted(documents) == ([f"clinvar:{expected[1]}"] if expected[1] else [])
    if expected[0] != "not_queried":
        assert lookups and all(l["status"] == "ok" for l in lookups)


@pytest.mark.parametrize("hgvs_p,expected,ids", [
    ("p.(Ser252Phe)", "in_clinvar", ["13279"]),       # NM_000141.5(FGFR2):c.755_756delinsTT (p.Ser252Phe), 'Likely pathogenic'
    ("p.(Pro253Arg)", "in_clinvar", ["13273"]),       # NM_000141.5(FGFR2):c.758C>G (p.Pro253Arg), 'Pathogenic/Likely pathogenic'
    ("p.(Ser252Leu)", "not_in_clinvar", []),          # held as 'Conflicting classifications of pathogenicity': no pathogenic record
    ("p.(Ser252Ala)", "not_in_clinvar", []),          # no record of this change
])
def test_clinvar_status_of_a_similar_variant(hgvs_p, expected, ids):
    """ClinVar records as captured on 2026-12-06 (recorded/)."""
    status = retrieval.clinvar_status(replay(), CFG, "FGFR2", hgvs_p, None)
    assert (status["status"], status["variation_ids"]) == (expected, ids)


def test_clinvar_status_is_undetermined_when_it_cannot_be_looked_up():
    assert retrieval.clinvar_status(replay(), CFG, "FGFR2", "p.(Gly1Ala)", None)["status"] == "undetermined", "never recorded: a failed lookup"
    assert retrieval.clinvar_status(replay(), CFG, "FGFR2", None, None)["status"] == "undetermined"
    assert retrieval.clinvar_status(replay(), CFG, "FGFR2", "p.?", "g.123A>G")["status"] == "undetermined"


# --------------------------------------------------------------- synthetic layouts


class FakeService:
    """Answers in the layouts of the four services, from a table of synthetic papers.

    ``papers`` maps a PMID to its first publication date; ``texts`` gives a paper a title,
    an abstract or publication types of its own; ``hits`` maps a word of a Europe PMC query
    to the PMIDs that search returns, in order (any other search returns every paper);
    ``clinvar_records`` are esummary records in the real layout; ``litvar_pmids`` is what
    LitVar2 lists for the variant."""

    def __init__(self, papers=None, down=(), no_text=(), clinvar_ids=(), texts=None, hits=None, clinvar_records=(), litvar_pmids=(900001,), pubtator_pmids=None, known_gene=True):
        self.papers = papers if papers is not None else {"900001": "2020-05-17", "900002": "2021-01-01"}
        self.down, self.no_text = set(down), set(no_text)
        self.texts, self.hits = texts or {}, hits or {}
        self.clinvar_records = {str(r["uid"]): r for r in clinvar_records}
        self.clinvar_ids = list(clinvar_ids) or sorted(self.clinvar_records)
        self.litvar_pmids, self.pubtator_pmids, self.known_gene = list(litvar_pmids), pubtator_pmids, known_gene
        self.calls: list[tuple[str, dict]] = []
        self.used, self.hosts = [], set()

    def _epmc_record(self, pmid: str) -> dict:
        own = self.texts.get(pmid, {})
        rec = {"id": pmid, "source": "MED", "pmid": pmid, "title": own.get("title", f"Synthetic paper {pmid}."),
               "abstractText": own.get("abstract", f"Synthetic abstract of paper {pmid} about FAKE1 and syndactyly."),
               "pubTypeList": {"pubType": own.get("pub_types", ["Journal Article"])}, "isOpenAccess": "Y", "license": "cc by"}
        if self.papers[pmid]:
            rec["firstPublicationDate"] = self.papers[pmid]
        return rec

    def request(self, method: str, url: str, params: dict | None = None):
        params = dict(params or {})
        self.calls.append((url, params))
        service = clients.service_of(url)
        if service in self.down:
            raise clients.FetchError(f"network failure for {url}: synthetic outage")
        body: object
        if service == "europepmc":
            query = params["query"]
            named = re.findall(r"ext_id:([0-9]+)", query)
            pmids = named or next((list(found) for word, found in self.hits.items() if word in query), sorted(self.papers))
            body = {"hitCount": len([p for p in pmids if p in self.papers]), "resultList": {"result": [self._epmc_record(p) for p in pmids if p in self.papers]}}
        elif "entity/autocomplete" in url:
            body = [{"_id": f"@GENE_{params['query']}", "biotype": "gene", "db_id": "999", "db": "ncbi_gene", "name": params["query"]}] if self.known_gene else []
        elif "pubtator3" in url and "/search/" in url:
            found = sorted(self.papers) if self.pubtator_pmids is None else list(self.pubtator_pmids)
            body = {"count": len(found), "total_pages": 1, "current": 1, "page_size": 10,
                    "results": [{"_id": p, "pmid": int(p), "title": self.texts.get(p, {}).get("title", f"Synthetic paper {p}.")} for p in found]}
        elif "biocjson" in url:
            pmid = params["pmids"]
            if pmid in self.no_text:
                return clients.Response(400, '{"detail":"Could not retrieve publications"}', "2026-12-06", url)
            body = {"PubTator3": [{"_id": f"{pmid}|None", "id": pmid, "pmid": int(pmid), "pmcid": None, "date": "2019-01-01T00:00:00Z", "journal": "Synth J",
                                   "passages": [{"infons": {"type": "title"}, "offset": 0, "text": f"Synthetic paper {pmid}.", "annotations": []},
                                                {"infons": {"type": "abstract"}, "offset": 30, "text": f"PubTator3 text of paper {pmid}.", "annotations": []},
                                                {"infons": {"section_type": "REF", "type": "ref"}, "offset": 90, "text": "A reference list entry.", "annotations": []}]}]}
        elif service == "litvar2" and "autocomplete" in url:
            body = [{"_id": "litvar@rs999##", "rsid": "rs999", "gene": ["FAKE1"], "name": "p.K34E", "hgvs": "p.K34E", "pmids_count": len(self.litvar_pmids)}]
        elif service == "litvar2":
            body = {"pmids": [int(p) for p in self.litvar_pmids], "pmcids": [], "pmids_count": len(self.litvar_pmids)}
        elif "esearch" in url:
            body = {"header": {}, "esearchresult": {"count": str(len(self.clinvar_ids)), "retmax": params.get("retmax"), "retstart": "0", "idlist": self.clinvar_ids}}
        else:
            ids = [i for i in params.get("id", "").split(",") if i in self.clinvar_records]
            body = {"header": {}, "result": {"uids": ids, **{i: self.clinvar_records[i] for i in ids}}}
        return clients.Response(200, json.dumps(body), "2026-12-06", url)


def clinvar_record(uid="999999903", title="NM_999999.1(FAKE1):c.100A>G (p.Lys34Glu)", dbsnp=("999",), aliases=("FAKE1, LYS34GLU",)) -> dict:
    """A synthetic esummary record of the allele 1-12345-A-G in the layout of the real
    record of Variation 12474 read on 2026-12-06: uid, title, variation_set[] with
    variation_xrefs[] {db_source, db_id}, cdna_change, aliases[], variation_loc[],
    canonical_spdi; germline_classification."""
    return {"uid": uid, "obj_type": "single nucleotide variant", "accession": f"VCV{int(uid):09d}", "title": title, "protein_change": "K34E",
            "variation_set": [{"measure_id": "1", "variation_xrefs": [{"db_source": "ClinGen", "db_id": "CA999"}, *({"db_source": "dbSNP", "db_id": d} for d in dbsnp)],
                               "variation_name": title, "cdna_change": "c.100A>G", "aliases": list(aliases),
                               "variation_loc": [{"status": "current", "assembly_name": "GRCh38", "chr": "1", "start": "12345", "stop": "12345"}],
                               "variant_type": "single nucleotide variant", "canonical_spdi": "NC_000001.11:12344:A:G"}],
            "germline_classification": {"description": "Uncertain significance", "last_evaluated": "2026/01/01 00:00", "review_status": "criteria provided, single submitter"},
            "genes": [{"symbol": "FAKE1", "geneid": "999"}]}


def candidate(**change) -> dict:
    row = {"case_id": "CASE001", "gene_id": "HGNC:99999901", "gene_symbol": "FAKE1", "ensembl_gene_id": None, "moi": "AD", "genome_build": "GRCh38", "variant_key": "1-12345-A-G",
           "proband_genotype": "0/1", "consequence": "missense_variant", "transcript_id": None, "hgvs_c": "c.100A>G", "hgvs_p": "p.(Lys34Glu)", "rs_id": "rs999", "spliceai_score": None, "spliceai_source": None}
    row.update(change)
    return row


SYNTH_TERMS = {"observed": [{"hpo_id": "HP:0001159", "hpo_label": "Syndactyly"}], "excluded": []}


def synth(service: FakeService, rows=None, **more) -> dict:
    return retrieval.retrieve(rows or [candidate()], more.pop("terms", SYNTH_TERMS), more.pop("gene_facts", None), service, CFG, retrieved="2026-12-06", **more)


@pytest.mark.parametrize("down", [["europepmc"], ["pubtator3"], ["litvar2"], ["clinvar"], ["europepmc", "pubtator3", "litvar2", "clinvar"]])
def test_a_service_that_is_down_is_a_failed_lookup_and_never_an_empty_answer(down):
    bundle = synth(FakeService(down=down))
    (cand,) = bundle["candidates"]
    assert cand["failed_services"] == sorted(down)
    errors = [l for l in cand["lookups"] if l["status"] == "error"]
    assert errors and all(l["n_hits"] is None and "synthetic outage" in l["detail"] for l in errors)
    for line, services in CFG["line_services"].items():
        assert cand["line_status"][line]["failed_services"] == [s for s in services if s in down]
        assert all(a["service"] not in down for a in cand["line_status"][line]["not_asked"]), "a service that failed was asked; it is not 'not asked'"


def test_a_publication_pubtator3_does_not_hold_is_read_from_its_europe_pmc_abstract():
    """PubTator3 answered HTTP 400 'Could not retrieve publications' for articles a few days
    old on 2026-12-06; that is one publication without text there, not a service failure."""
    bundle = synth(FakeService(no_text=["900001"]))
    (cand,) = bundle["candidates"]
    assert cand["failed_services"] == []
    doc = bundle["documents"]["pmid:900001"]
    assert [p["text"] for p in doc["passages"]] == ["Synthetic paper 900001.", "Synthetic abstract of paper 900001 about FAKE1 and syndactyly."]
    held = bundle["documents"]["pmid:900002"]
    assert [p["section"] for p in held["passages"]] == ["TITLE", "ABSTRACT"], "the reference list is not offered for quoting"
    assert held["published"] == "2021-01-01", "Europe PMC's first publication date, not the later issue date PubTator3 gives"


def test_only_gene_variant_position_and_phenotype_names_are_sent():
    service = FakeService()
    hpo_rows = [{"case_id": "CASE001", "subject": "proband", "relative": None, "hpo_id": "HP:0001159", "hpo_label": "Syndactyly", "status": "observed", "quote": "syndactyly of the left hand"},
                {"case_id": "CASE001", "subject": "relative", "relative": "mother", "hpo_id": "HP:0000252", "hpo_label": "Microcephaly", "status": "observed", "quote": "mother has a small head"},
                {"case_id": "CASE001", "subject": "proband", "relative": None, "hpo_id": "HP:0001250", "hpo_label": "Seizure", "status": "excluded", "quote": "no seizures"}]
    terms = retrieval.proband_terms(hpo_rows)
    assert terms == {"observed": [{"hpo_id": "HP:0001159", "hpo_label": "Syndactyly"}], "excluded": [{"hpo_id": "HP:0001250", "hpo_label": "Seizure"}]}
    synth(service, terms=terms)
    sent = json.dumps(service.calls)
    for private in ("CASE001", "left hand", "Microcephaly", "Seizure", "0/1", "HGNC:99999901"):
        assert private not in sent
    for public in ("FAKE1", "Syndactyly", "rs999", "c.100A>G", "12345"):
        assert public in sent


def test_a_variant_without_a_name_is_not_searched_and_says_so():
    bundle = synth(FakeService(), rows=[candidate(hgvs_c=None, hgvs_p="p.?", rs_id=None), candidate(variant_key="1-20500-25000-N-<DEL>", hgvs_c=None, hgvs_p=None, rs_id=None)])
    (cand,) = bundle["candidates"]
    assert [v["searchable"] for v in cand["variants"]] == [False, False]
    assert all(v["litvar"]["status"] == "not_queried" for v in cand["variants"])
    assert [v["clinvar"]["status"] for v in cand["variants"]] == ["not_found", "not_queried"], "the sequence allele is still looked up in ClinVar by position; the symbolic one cannot be"
    searches = [l for l in cand["lookups"] if l["purpose"] == "variant"]
    assert sorted((l["service"], l["status"]) for l in searches) == [("europepmc", "not_queried"), ("europepmc", "not_queried"), ("litvar2", "not_queried"), ("litvar2", "not_queried")], "what was not asked is on record"
    assert [(l["service"], l["status"]) for l in cand["lookups"] if l["purpose"] == "variant_position" and l["status"] == "not_queried"] == [("clinvar", "not_queried")]


def test_without_phenotype_terms_the_phenotype_search_is_not_made():
    bundle = synth(FakeService(), terms={"observed": [], "excluded": []})
    lookups = bundle["candidates"][0]["lookups"]
    assert sorted((l["service"], l["status"]) for l in lookups if l["purpose"] == "gene_phenotype") == [("europepmc", "not_queried"), ("pubtator3", "not_queried")]


def test_gene_facts_become_quotable_database_documents():
    """gene-facts/1.0: a fact's statement may be quoted under its database and record. A
    ClinVar fact is left out (evidence-row/1.0: a database source is never ClinVar), and so
    is a fact dated after the cutoff."""
    def fact(fid, database, published):
        return {"fact_id": fid, "category": "model_organism", "species": "mouse", "statement": f"Synthetic statement of fact {fid}.", "data": {}, "variant_key": None, "hpo_ids": [],
                "source": {"database": database, "record_id": f"REC:{fid}", "url": "https://example.org/rec", "release": "2026-01", "retrieved": "2026-12-01", "published": published}}

    facts = {"genes": [{"gene_id": "HGNC:99999901", "gene_symbol": "FAKE1", "facts": [fact("f1", "SyntheticMGI", "2019-03-01"), fact("f2", "ClinVar", "2019-03-01"), fact("f3", "SyntheticMGI", "2024-01-01"), fact("f4", "SyntheticMGI", None)], "lookups": []}]}
    bundle = synth(FakeService(), gene_facts=facts)
    keys = [k for k in bundle["documents"] if k.startswith("fact:")]
    assert keys == ["fact:HGNC:99999901:f1", "fact:HGNC:99999901:f3", "fact:HGNC:99999901:f4"]
    doc = bundle["documents"]["fact:HGNC:99999901:f1"]
    assert (doc["type"], doc["database"], doc["id"], doc["passages"][0]["text"]) == ("database", "SyntheticMGI", "REC:f1", "Synthetic statement of fact f1.")
    cut = synth(FakeService(), gene_facts=facts, cutoff="2020-01-01")
    assert [k for k in cut["documents"] if k.startswith("fact:")] == ["fact:HGNC:99999901:f1"], "an undated fact is not 'before the cutoff'"


_DATES = st.dates(min_value=datetime.date(1990, 1, 1), max_value=datetime.date(2026, 12, 1)).map(lambda d: d.isoformat())
_CUTOFFS = st.one_of(st.none(), _DATES, st.integers(1990, 2026).map(str), st.integers(1990, 2026).map(lambda y: f"{y}-06"))


@given(dates=st.lists(st.tuples(st.one_of(st.just(""), _DATES), st.booleans()), min_size=1, max_size=5), cutoff=_CUTOFFS)
@settings(deadline=None, max_examples=120)
def test_property_no_document_dated_on_or_after_the_cutoff_or_undated_is_kept(dates, cutoff):
    """With a cutoff, a publication is kept only when every day its date can stand for is
    before every day the cutoff can stand for (contracts/README.md, 'Dates'); a
    publication without a date is not kept. Without a cutoff every publication is kept."""
    papers = {str(900001 + i): d for i, (d, _) in enumerate(dates)}
    no_text = [str(900001 + i) for i, (_, held) in enumerate(dates) if not held]
    bundle = synth(FakeService(papers=papers, no_text=no_text), cutoff=cutoff)
    kept = {k.split(":")[1] for k in bundle["documents"] if k.startswith("pmid:")}
    for pmid, d in papers.items():
        # where Europe PMC gives no date, PubTator3's (2019-01-01 in the fake) dates the paper, if it holds it
        published = d or (None if pmid in no_text else "2019-01-01")
        if cutoff is None:
            assert pmid in kept
        else:
            assert (pmid in kept) == bool(published and cio.certainly_before(published, cutoff))


# ------------------------------------------------ what the reader is given (F2)


def test_excluded_terms_are_not_in_the_bundle():
    """PLAN.md 5.2: 'no downstream skill (4, 7 or the judge) may score an excluded term
    against a gene'. Decision of the main session on F2: the reader never sees them. The
    bundle is what the reader is given, so it holds the observed terms and only the
    number of excluded ones."""
    terms = {"observed": [{"hpo_id": "HP:0001159", "hpo_label": "Syndactyly"}], "excluded": [{"hpo_id": "HP:0001250", "hpo_label": "Seizure"}]}
    service = FakeService()
    bundle = synth(service, terms=terms)
    assert bundle["hpo_terms"] == {"observed": [{"hpo_id": "HP:0001159", "hpo_label": "Syndactyly"}], "n_excluded_not_shown": 1}
    assert "Seizure" not in json.dumps(bundle) and "HP:0001250" not in json.dumps(bundle)
    assert "Seizure" not in json.dumps(service.calls)
    assert bundle["bundle_version"] == "2"


# ----------------------------------------- searches not asked, leads not fetched (F3)


def test_a_search_that_was_not_asked_is_on_record_and_named_on_its_lines():
    """Final review F3: LitVar2 was not asked in any of the 20 level-2 cases and no row
    said so. A candidate with a coding name only gives LitVar2 nothing to ask with."""
    bundle = synth(FakeService(), rows=[candidate(hgvs_p=None, rs_id=None)])
    (cand,) = bundle["candidates"]
    (skipped,) = [l for l in cand["lookups"] if l["status"] == "not_queried"]
    assert (skipped["service"], skipped["purpose"], skipped["variant_key"]) == ("litvar2", "variant", "1-12345-A-G") and "rsID" in skipped["detail"]
    for line in ("same_variant", "similar_variants"):
        assert [(a["service"], a["purpose"], a["variant_key"]) for a in cand["line_status"][line]["not_asked"]] == [("litvar2", "variant", "1-12345-A-G")]
    for line in ("same_gene_other_patients", "model_organism", "gene_function"):
        assert cand["line_status"][line]["not_asked"] == []
    assert cand["failed_services"] == [], "not asked is not failed"


def test_labels_beyond_the_pubtator3_limit_and_an_unknown_gene_are_searches_not_asked():
    terms = {"observed": [{"hpo_id": f"HP:000000{i}", "hpo_label": f"Synthetic feature {i}"} for i in range(1, 8)], "excluded": []}
    many = synth(FakeService(), terms=terms)["candidates"][0]
    (skipped,) = [l for l in many["lookups"] if l["status"] == "not_queried"]
    assert (skipped["service"], skipped["purpose"]) == ("pubtator3", "gene_phenotype") and "2 of 7" in skipped["detail"]
    unknown = synth(FakeService(known_gene=False))["candidates"][0]
    (skipped,) = [l for l in unknown["lookups"] if l["status"] == "not_queried"]
    assert (skipped["service"], skipped["purpose"]) == ("pubtator3", "gene_phenotype") and "FAKE1" in skipped["detail"]
    assert all(unknown["line_status"][line]["not_asked"] for line in retrieval.LINES), "the phenotype search by gene entity is a search of every line"


def test_leads_beyond_the_cap_are_counted_and_not_called_read():
    """Final review F3: no row said how many leads were not fetched. Forty leads, a cap of
    three: three documents, thirty-seven leads not fetched."""
    papers = {str(900001 + i): "2020-05-17" for i in range(40)}
    bundle = retrieval.retrieve([candidate()], SYNTH_TERMS, None, FakeService(papers=papers, litvar_pmids=[900001]), {**CFG, "max_documents_per_candidate": 3}, retrieved="2026-12-06")
    (cand,) = bundle["candidates"]
    assert len([k for k in cand["documents"] if k.startswith("pmid:")]) == 3
    assert (cand["leads_not_fetched"], cand["leads_left_out"]) == (37, 0)
    assert len(cand["fetch_order"]) == 40 and len(set(cand["fetch_order"])) == 40
    assert bundle["max_documents_per_candidate"] == 3
    cut = retrieval.retrieve([candidate()], SYNTH_TERMS, None, FakeService(papers={"900001": "2020-05-17", "900002": "2024-01-01"}), CFG, retrieved="2026-12-06", cutoff="2022-01-01")
    assert (cut["candidates"][0]["leads_not_fetched"], cut["candidates"][0]["leads_left_out"]) == (0, 1), "a lead dated after the cutoff was left out, not left unread under the cap"


# ------------------------------------------------- request settings (F10)


def test_request_settings_come_from_the_defaults_file():
    """PLAN.md 5.1, 'Own tunables': the PubTator3 autocomplete limit and search page and
    the ClinVar esearch retmax were typed into the requests (final review F10)."""
    service = FakeService()
    retrieval.retrieve([candidate()], SYNTH_TERMS, None, service, {**CFG, "pubtator_autocomplete_limit": 7, "pubtator_search_page": 3, "clinvar_esearch_retmax": 55}, retrieved="2026-12-06")
    sent = {(clients.service_of(url), url.rstrip("/").rsplit("/", 1)[-1]): params for url, params in service.calls}
    assert sent[("pubtator3", "autocomplete")]["limit"] == "7"
    assert sent[("pubtator3", "search")]["page"] == "3"
    assert sent[("clinvar", "esearch.fcgi")]["retmax"] == "55"
    for name in ("pubtator_autocomplete_limit", "pubtator_search_page", "clinvar_esearch_retmax", "europepmc_markup_tags", "epmc_metadata_batch"):
        assert name in CFG, name


# --------------------------------------- names from the ClinVar record (review 3.2)


def _variant_queries(service: FakeService) -> list[str]:
    return [params["query"] for url, params in service.calls if clients.service_of(url) == "europepmc" and "c.100A>G" in params.get("query", "") and "ext_id" not in params["query"]]


def test_names_of_the_exact_clinvar_record_are_searched_and_are_not_the_coding_change():
    """Final review 3.2: the protein name in the title, the dbSNP number and the aliases of
    the exact-allele ClinVar record are search names. The candidate here carries a coding
    name only, as the 20 level-2 cases did."""
    service = FakeService(clinvar_records=[clinvar_record()])
    bundle = synth(service, rows=[candidate(hgvs_p=None, rs_id=None)])
    (variant,) = bundle["candidates"][0]["variants"]
    assert variant["clinvar"]["status"] == "found"
    assert variant["clinvar_names"] == {"coding": ["c.100A>G"], "protein": ["p.Lys34Glu"], "rs_ids": ["rs999"], "aliases": ["FAKE1, LYS34GLU"]}
    for name in ("c.100A>G", "p.Lys34Glu", "K34E", "rs999"):
        assert name in variant["names"], name
    assert variant["coding_names"] == ["100A>G", "c.100A>G"], "a protein name or an rsID never becomes the coding change"
    (query,) = set(_variant_queries(service))
    for name in ('"p.Lys34Glu"', '"K34E"', '"rs999"', '"FAKE1, LYS34GLU"'):
        assert name in query, name
    asked = [params["query"] for url, params in service.calls if clients.service_of(url) == "litvar2" and "autocomplete" in url]
    assert asked == ["rs999"], "LitVar2 is asked by the rsID the ClinVar record gives"
    assert variant["litvar"]["id"] == "litvar@rs999##" and "900001" in bundle["candidates"][0]["leads"]["variant"]
    assert not [l for l in bundle["candidates"][0]["lookups"] if l["status"] == "not_queried"]


def test_without_the_setting_only_the_candidates_own_names_are_searched():
    service = FakeService(clinvar_records=[clinvar_record()])
    bundle = retrieval.retrieve([candidate(hgvs_p=None, rs_id=None)], SYNTH_TERMS, None, service, {**CFG, "clinvar_names_as_search_names": False}, retrieved="2026-12-06")
    (variant,) = bundle["candidates"][0]["variants"]
    assert variant["names"] == ["100A>G", "c.100A>G"] and "rs999" not in " ".join(_variant_queries(service))
    assert variant["litvar"]["status"] == "not_queried"


def test_a_variant_named_only_by_clinvar_becomes_searchable():
    service = FakeService(clinvar_records=[clinvar_record()])
    bundle = synth(service, rows=[candidate(hgvs_c=None, hgvs_p=None, rs_id=None)])
    (variant,) = bundle["candidates"][0]["variants"]
    assert variant["searchable"] is True and variant["coding_names"] == ["100A>G", "c.100A>G"]
    assert _variant_queries(service)


# ------------------------------------------------------- ranking (review 3.2)

RANKED_TEXTS = {
    "900001": {"title": "A survey of everything.", "abstract": "Many genes are listed."},
    "900002": {"title": "A review of FAKE1.", "abstract": "FAKE1 is reviewed.", "pub_types": ["Review"]},
    "900003": {"title": "Another survey.", "abstract": "Nothing specific."},
    "900004": {"title": "FAKE1 variants in two children.", "abstract": "Both had syndactyly and craniosynostosis."},
}
RANKED_TERMS = {"observed": [{"hpo_id": "HP:0001159", "hpo_label": "Syndactyly"}, {"hpo_id": "HP:0001363", "hpo_label": "Craniosynostosis"}], "excluded": []}


def _ranked(keys, cap=1):
    papers = {pmid: "2020-05-17" for pmid in RANKED_TEXTS}
    service = FakeService(papers=papers, texts=RANKED_TEXTS, litvar_pmids=[], pubtator_pmids=[])
    cfg = {**CFG, "lead_ranking_keys": keys, "max_documents_per_candidate": cap}
    return retrieval.retrieve([candidate(variant_key=None, hgvs_c=None, hgvs_p=None, rs_id=None)], RANKED_TERMS, None, service, cfg, retrieved="2026-12-06")["candidates"][0]


def test_leads_are_ranked_by_what_title_and_abstract_say_of_the_patient_and_the_gene():
    """Final review 3.2: the source papers of three level-2 cases were leads at ranks 12,
    27 and 42 of their only search and were never fetched. The lead whose abstract names
    two of the patient's features and whose title names the gene is fetched first; by
    search order alone (the earlier rule) it is the last of four."""
    assert _ranked(["n_searches"])["fetch_order"] == ["900001", "900002", "900003", "900004"]
    assert _ranked(["n_searches"])["documents"] == ["pmid:900001"]
    cand = _ranked(CFG["lead_ranking_keys"])
    assert cand["fetch_order"][0] == "900004" and cand["documents"] == ["pmid:900004"]
    assert cand["fetch_order"].index("900002") > cand["fetch_order"].index("900004"), "with the gene in both titles, the review comes after the report"
    assert _ranked(["gene_in_title", "not_review"])["fetch_order"] == ["900004", "900002", "900001", "900003"]


@given(keys=st.lists(st.sampled_from(["variant_named", "labels", "gene_in_title", "n_searches", "pubtator3", "not_review"]), unique=True), cap=st.integers(1, 5))
@settings(deadline=None, max_examples=60)
def test_property_ranking_changes_the_order_of_leads_and_never_which_leads_there_are(keys, cap):
    base = _ranked(["n_searches"], cap=4)
    cand = _ranked(keys, cap=cap)
    assert sorted(cand["fetch_order"]) == sorted(base["fetch_order"])
    assert cand["leads"] == base["leads"]
    assert len(cand["documents"]) == min(cap, 4) and cand["leads_not_fetched"] == 4 - len(cand["documents"])
    assert [f"pmid:{p}" for p in cand["fetch_order"][: len(cand["documents"])]] == sorted(cand["documents"], key=lambda k: cand["fetch_order"].index(k.split(":")[1]))


def test_an_unknown_ranking_key_is_refused():
    with pytest.raises(ValueError, match="lead_ranking_keys"):
        _ranked(["popularity"])
