"""Tests of the service clients of gene-knowledge-lookup: transport, parsers and lookups.

Every known-answer test reads a real response recorded from the service itself. Each
recording (``demo/recorded/*.json``) holds the request (method, URL, parameters, body),
the capture date and, where it was trimmed, what was removed. The expected values were
read from the untrimmed responses captured on 2026-12-06 (kept outside the repository
under /data/runs/gkl-level2-prerun/), never from this code's output.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parents[1]
RECORDED = SKILL_DIR / "demo" / "recorded"


def _load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


gc = _load("gkl_clients")
DEFAULTS = json.loads((SKILL_DIR / "gkl_defaults.json").read_text(encoding="utf-8"))
CONFIG = {k: v["value"] for k, v in DEFAULTS.items() if not k.startswith("_")}


def recorded(url_part: str, **params) -> dict:
    """The one recording whose URL contains ``url_part`` and whose parameters include ``params``."""
    hits = []
    for path in sorted(RECORDED.glob("*.json")):
        rec = json.loads(path.read_text(encoding="utf-8"))
        req = rec["request"]
        if url_part in req["url"] and all(req["params"].get(k) == v for k, v in params.items()):
            hits.append(rec)
    assert len(hits) == 1, f"{len(hits)} recordings match {url_part} {params}"
    return hits[0]


# ------------------------------------------------------------------ transport


def test_request_key_ignores_parameter_order_and_changes_with_any_part():
    a = gc.request_key("GET", "https://x.org/a", {"b": "1", "a": "2"}, None)
    b = gc.request_key("GET", "https://x.org/a", {"a": "2", "b": "1"}, None)
    assert a == b
    assert a != gc.request_key("GET", "https://x.org/a", {"a": "2", "b": "3"}, None)
    assert a != gc.request_key("POST", "https://x.org/a", {"a": "2", "b": "1"}, {"q": 1})
    assert a != gc.request_key("GET", "https://x.org/b", {"a": "2", "b": "1"}, None)


def test_replay_returns_the_recorded_body_and_capture_date():
    rec = recorded("rest.genenames.org/fetch/symbol/FGFR2")
    t = gc.Transport("replay", replay_dir=RECORDED, config=CONFIG)
    r = t.request("GET", rec["request"]["url"], rec["request"]["params"])
    assert r.status == rec["status"] and r.body == rec["body"] and r.captured == rec["captured"]


def test_replay_of_an_unrecorded_request_is_a_fetch_error_not_an_empty_answer():
    t = gc.Transport("replay", replay_dir=RECORDED, config=CONFIG)
    with pytest.raises(gc.FetchError):
        t.request("GET", "https://rest.genenames.org/fetch/symbol/NO_SUCH_RECORDING")


class _FakeHTTP:
    """Stands in for the network: maps a full URL to (status, headers, body)."""

    def __init__(self, answers: dict):
        self.answers = answers
        self.calls = []

    def __call__(self, method, full_url, data, headers, timeout):
        self.calls.append(full_url)
        if full_url not in self.answers:
            raise OSError("network unreachable")
        return self.answers[full_url]


def test_cache_saves_a_live_answer_and_reuses_it_without_the_network(tmp_path):
    url = "https://example.org/api/thing"
    fake = _FakeHTTP({url: (200, {"content-type": "application/json"}, '{"a": 1}')})
    t = gc.Transport("live", cache_dir=tmp_path, config=CONFIG, today="2026-12-06", http=fake)
    assert t.request("GET", url).body == '{"a": 1}'
    t2 = gc.Transport("live", cache_dir=tmp_path, config=CONFIG, today="2026-12-07", http=_FakeHTTP({}))
    r = t2.request("GET", url)
    assert r.body == '{"a": 1}' and r.captured == "2026-12-06"
    assert len(list(tmp_path.glob("*.json"))) == 1


def test_a_server_error_is_retried_then_raised_and_never_cached(tmp_path):
    url = "https://example.org/api/down"
    fake = _FakeHTTP({url: (503, {}, "unavailable")})
    t = gc.Transport("live", cache_dir=tmp_path, config={**CONFIG, "retries": 1, "retry_wait_seconds": 0}, today="2026-12-06", http=fake)
    with pytest.raises(gc.FetchError):
        t.request("GET", url)
    assert len(fake.calls) == 2
    assert not list(tmp_path.glob("*.json"))


# ---------------------------------------------------------- known answers: HGNC


def test_hgnc_fetch_gives_the_cross_references_of_fgfr2():
    """https://rest.genenames.org/fetch/symbol/FGFR2, captured 2026-12-06."""
    docs = gc.parse_hgnc(recorded("rest.genenames.org/fetch/symbol/FGFR2")["body"])
    assert len(docs) == 1
    d = docs[0]
    assert d["hgnc_id"] == "HGNC:3689" and d["ensembl_gene_id"] == "ENSG00000066468"
    assert d["uniprot_ids"] == ["P21802"] and d["mgd_id"] == ["MGI:95523"]


def test_hgnc_info_gives_the_last_modified_stamp_as_release():
    """https://rest.genenames.org/info, captured 2026-12-06: lastModified 2026-12-04T17:49:55.446Z."""
    assert gc.parse_hgnc_info(recorded("rest.genenames.org/info")["body"]) == "2026-12-04T17:49:55.446Z"


# ---------------------------------------------------------- known answers: IMPC


def test_impc_viability_of_selenon_is_homozygous_viable():
    """IMPC experiment core, IMPC_VIA_001_001 for MGI:2151208, captured 2026-12-06:
    category 'Homozygous - Viable' (WTSI, Selenon<tm1a(KOMP)Wtsi>)."""
    rec = recorded("impc/solr/experiment/select", q=gc.impc_viability_query("MGI:2151208", CONFIG))
    n, docs = gc.parse_impc_viability(rec["body"])
    assert n == 1
    assert gc.impc_viability_outcome(docs[0]) == "Homozygous - Viable"
    assert docs[0]["allele_symbol"] == "Selenon<tm1a(KOMP)Wtsi>"


def test_impc_has_no_phenotype_call_for_fgfr2():
    """genotype-phenotype core for MGI:95523 returned numFound 0 on 2026-12-06."""
    rec = recorded("impc/solr/genotype-phenotype/select", q='marker_accession_id:"MGI:95523"')
    n, docs = gc.parse_impc_phenotypes(rec["body"])
    assert n == 0 and docs == []


def test_impc_phenotype_calls_of_selenon_carry_mp_and_mpath_terms():
    """genotype-phenotype core for MGI:2151208, 2026-12-06: MP:0004609 'vertebral fusion'
    (homozygote, parameter 'Fusion of vertebrae') and, in the same mp_term_id field, MPATH
    histopathology terms such as MPATH:639 'hydrocephalus'. The field is not MP-only."""
    rec = recorded("impc/solr/genotype-phenotype/select", q='marker_accession_id:"MGI:2151208"')
    n, docs = gc.parse_impc_phenotypes(rec["body"])
    assert n == len(docs) > 0
    terms = {(d["mp_term_id"], d["mp_term_name"]) for d in docs}
    assert ("MP:0004609", "vertebral fusion") in terms
    assert ("MPATH:639", "hydrocephalus") in terms


# ------------------------------------------------------ known answers: Alliance


def test_alliance_orthologues_of_fgfr2_by_species():
    """https://www.alliancegenome.org/api/gene/HGNC:3689/orthologs (stringent), 2026-12-06:
    nine orthologues, among them MGI:95523 Fgfr2 (mouse), FB:FBgn0010389 htl (fly),
    WB:WBGene00001184 egl-15 (worm), ZFIN:ZDB-GENE-030323-1 fgfr2 (zebrafish)."""
    orth = gc.parse_alliance_orthologs(recorded("alliancegenome.org/api/gene/HGNC:3689/orthologs")["body"], CONFIG["species_by_taxon"])
    by_id = {o["id"]: o for o in orth}
    assert len(orth) == 9
    assert by_id["MGI:95523"]["species"] == "mouse" and by_id["MGI:95523"]["symbol"] == "Fgfr2"
    assert by_id["FB:FBgn0010389"]["species"] == "fly"
    assert by_id["WB:WBGene00001184"]["species"] == "worm"
    assert by_id["ZFIN:ZDB-GENE-030323-1"]["species"] == "zebrafish"
    assert by_id["RGD:2611"]["species"] == "rat"
    assert by_id["Xenbase:XB-GENE-1018296"]["species"] == "frog"


def test_alliance_mouse_phenotype_statement_is_kept_verbatim():
    """https://www.alliancegenome.org/api/gene/MGI:95523/phenotypes, 2026-12-06: the first
    result's phenotypeStatement is 'abnormal adrenal gland development' (MP:0013310), PMID:11180951."""
    total, rows = gc.parse_alliance_phenotypes(recorded("alliancegenome.org/api/gene/MGI:95523/phenotypes")["body"])
    first = rows[0]
    assert first["statement"] == "abnormal adrenal gland development"
    assert "MP:0013310" in first["terms"] and "PMID:11180951" in first["pubmed"]
    assert first["providers"] == ["MGI"]


def test_alliance_phenotypes_with_no_annotation_have_no_results_key():
    """https://www.alliancegenome.org/api/gene/RGD:2611/phenotypes?limit=500&page=1, 2026-12-06:
    the answer for an orthologue with no phenotype is {"total":0,"returnedRecords":0,...} with no
    'results' key at all. That is an empty answer, not a malformed one."""
    rec = recorded("alliancegenome.org/api/gene/RGD:2611/phenotypes")
    assert "results" not in json.loads(rec["body"])
    assert gc.parse_alliance_phenotypes(rec["body"]) == (0, [])
    with pytest.raises(gc.ParseError):
        gc.parse_alliance_phenotypes('{"total": 3, "returnedRecords": 3}')


def test_alliance_release_is_read_from_release_info():
    """https://www.alliancegenome.org/api/releaseInfo, 2026-12-06: releaseVersion 9.2.0."""
    assert gc.parse_alliance_release(recorded("alliancegenome.org/api/releaseInfo")["body"]) == "9.2.0"


# ------------------------------------------------------- known answers: Monarch


def test_monarch_version_is_the_kg_release():
    """https://api-v3.monarchinitiative.org/v3/api/version, 2026-12-06: monarch_kg_version 2026-12-02."""
    assert gc.parse_monarch_version(recorded("monarchinitiative.org/v3/api/version")["body"]) == "2026-12-02"


def test_monarch_homology_is_read_from_both_sides_of_the_association():
    """GET .../v3/api/association?entity=HGNC:3689&category=biolink:GeneToGeneHomologyAssociation,
    2026-12-06: 15 rows. Most have FGFR2 as subject (MGI:95523, mouse, among the objects), but the
    Xenbase and one ZFIN row have FGFR2 as object. The three Xenbase rows (NCBITaxon:8355 and 8364)
    are synthetic replacements in the same layout (Xenbase:XB-GENE-FAKE...; see demo/recorded/NOTICE.md),
    so the real known answer for the object side is the ZFIN row."""
    total, items = gc.parse_monarch_associations(recorded("v3/api/association", entity="HGNC:3689")["body"])
    orth = gc.monarch_orthologues(items, "HGNC:3689", CONFIG["species_by_taxon"])
    assert orth["MGI:95523"][0] == "mouse"
    frogs = {k for k, (sp, _) in orth.items() if sp == "frog"}
    assert len(frogs) == 3 and all(k.startswith("Xenbase:XB-GENE-FAKE") for k in frogs)
    assert orth["ZFIN:ZDB-GENE-030323-1"][0] == "zebrafish"
    assert next(i for i in items if i["subject"] == "ZFIN:ZDB-GENE-030323-1")["object"] == "HGNC:3689"
    assert "HGNC:3689" not in orth
    assert not [k for k in orth if k.startswith("NCBIGene:")]  # cow, dog, chicken: not in species_by_taxon


def test_monarch_homology_of_col1a1_is_stored_with_the_human_gene_as_object_only():
    """GET .../v3/api/association?entity=HGNC:2197&category=biolink:GeneToGeneHomologyAssociation,
    2026-12-06: 7 rows, every one with COL1A1 as object (ZFIN and Xenbase sources); asked with
    subject=HGNC:2197 the same service returned total 0. No mouse row is listed. The three Xenbase
    rows are synthetic replacements that keep the real orientation (see demo/recorded/NOTICE.md)."""
    total, items = gc.parse_monarch_associations(recorded("v3/api/association", entity="HGNC:2197")["body"])
    assert total == 7 and all(i["object"] == "HGNC:2197" for i in items)
    orth = gc.monarch_orthologues(items, "HGNC:2197", CONFIG["species_by_taxon"])
    assert orth["ZFIN:ZDB-GENE-030131-9102"] == ("zebrafish", "col1a1a")
    frogs = {k for k, (sp, _) in orth.items() if sp == "frog"}
    assert len(frogs) == 3 and all(k.startswith("Xenbase:XB-GENE-FAKE") for k in frogs)
    assert "mouse" not in {sp for sp, _ in orth.values()}


def test_monarch_best_match_for_craniosynostosis_in_mouse_fgfr2():
    """POST https://api-v3.monarchinitiative.org/v3/api/semsim/multicompare, 2026-12-06, with
    subjects HP:0001363 and HP:0001159 against the Fgfr2 (MGI:95523) phenotypes: the best
    match of HP:0001363 Craniosynostosis is MP:0030350 'premature coronal suture closure'
    through UPHENO:0084646 'premature skeletal joint closure'."""
    rec = next(json.loads(p.read_text()) for p in sorted(RECORDED.glob("*.json")) if json.loads(p.read_text())["request"]["url"].endswith("semsim/multicompare") and any(o["id"] == "MGI:95523" for o in json.loads(p.read_text())["request"]["json"]["object_sets"]))
    matches = gc.parse_monarch_multicompare(rec["body"])
    m = matches["MGI:95523"]["HP:0001363"]
    assert m["match_target"] == "MP:0030350"
    assert m["match_target_label"] == "premature coronal suture closure"
    assert m["match_subsumer_label"] == "premature skeletal joint closure"
    assert m["score"] > 0


# ------------------------------------------------------- known answers: UniProt


def test_uniprot_function_and_domains_of_p21802():
    """https://rest.uniprot.org/uniprotkb/P21802?format=json&fields=..., 2026-12-06, release
    2026_04 (header X-UniProt-Release): FUNCTION begins 'Tyrosine-protein kinase that acts as a
    cell-surface receptor for fibroblast growth factors'; domain 'Ig-like C2-type 1' at 25-125."""
    rec = recorded("rest.uniprot.org/uniprotkb/P21802")
    parsed = gc.parse_uniprot(rec["body"])
    assert parsed["functions"][0]["text"].startswith("Tyrosine-protein kinase that acts as a cell-surface receptor for fibroblast growth factors")
    dom = next(d for d in parsed["domains"] if d["description"] == "Ig-like C2-type 1")
    assert (dom["start"], dom["end"]) == (25, 125)
    assert rec["headers"]["x-uniprot-release"] == "2026_04"


# ------------------------------------------------------------ known answers: GO


def test_go_keeps_experimental_annotations_only():
    """https://api.geneontology.org/api/bioentity/gene/HGNC:3689/function, 2026-12-06:
    GO:0008284 'positive regulation of cell population proliferation' is supported by IGI
    (MGI, PMID:8663044). Experimental codes from geneontology.org/docs/guide-go-evidence-codes."""
    assoc = gc.parse_go(recorded("api.geneontology.org/api/bioentity/gene/HGNC:3689/function")["body"])
    terms = gc.go_experimental_terms(assoc, CONFIG["go_experimental_evidence_codes"], include_negated=False)
    t = terms["GO:0008284"]
    assert t["label"] == "positive regulation of cell population proliferation"
    assert "IGI" in t["evidence_codes"] and "PMID:8663044" in t["references"]
    every_code = {c for t in terms.values() for c in t["evidence_codes"]}
    assert every_code <= set(CONFIG["go_experimental_evidence_codes"])


def test_go_drops_a_term_with_only_electronic_evidence():
    body = json.dumps({"associations": [{"object": {"id": "GO:0000001", "label": "x", "category": ["biological_process"]}, "negated": False, "evidence_type": "IEA", "reference": ["GO_REF:1"], "provided_by": ["UniProt"]}]})
    assert gc.go_experimental_terms(gc.parse_go(body), CONFIG["go_experimental_evidence_codes"], include_negated=False) == {}


# ------------------------------------------------------ known answers: Reactome


def test_reactome_pathways_of_p21802():
    """https://reactome.org/ContentService/data/mapping/UniProt/P21802/pathways?species=9606,
    2026-12-06 (database version 98): R-HSA-109704 'PI3K Cascade', released 2005-09-26."""
    paths = gc.parse_reactome(recorded("ContentService/data/mapping/UniProt/P21802/pathways")["body"])
    p = next(x for x in paths if x["stId"] == "R-HSA-109704")
    assert p["displayName"] == "PI3K Cascade" and p["releaseDate"] == "2005-09-26"
    assert gc.parse_reactome_version(recorded("ContentService/data/database/version")["body"]) == "98"


# --------------------------------------------------------- known answers: IntAct


def test_intact_direct_interaction_rows_of_p21802():
    """PSICQUIC IntAct, query id:P21802 AND type:"MI:0407", MITAB 2.7, 2026-12-06: interaction
    EBI-6172694 (IntAct), FGFR2 with itself, FRET (MI:0055), pubmed 22726438, miscore 0.44."""
    rows = gc.parse_mitab(recorded("psicquic/intact/webservices/current/search/query/id%3AP21802")["body"], "P21802")
    row = next(r for r in rows if r["interaction_id"] == "EBI-6172694")
    assert row["partner"] == "P21802" and row["partner_gene_name"] == "FGFR2"
    assert row["interaction_type"] == 'psi-mi:"MI:0407"(direct interaction)'
    assert row["detection_method"] == "fluorescent resonance energy transfer"
    assert row["pubmed"] == ["22726438"] and row["miscore"] == 0.44


# --------------------------------------------------------- known answers: MaveDB


def test_mavedb_score_for_pten_arg130gln():
    """https://api.mavedb.org/api/v1/score-sets/urn:mavedb:00000054-a-1/variants, 2026-12-06:
    p.Arg130Gln scores -2.04016411 (variant urn:mavedb:00000054-a-1#5362)."""
    variants = gc.parse_mavedb_variants(recorded("score-sets/urn:mavedb:00000054-a-1/variants")["body"])
    sets = gc.parse_mavedb_gene(recorded("api.mavedb.org/api/v1/genes/PTEN")["body"])
    score_set = next(s for s in sets if s["urn"] == "urn:mavedb:00000054-a-1")
    hits = gc.mavedb_matches(variants, score_set, "p.Arg130Gln", "P60484")
    assert [(h["variant_urn"], h["score"]) for h in hits] == [("urn:mavedb:00000054-a-1#5362", -2.04016411)]
    assert hits[0]["match_basis"] == "target numbering (UniProt P60484, offset 0)"


def test_mavedb_does_not_match_when_the_target_is_another_protein():
    variants = gc.parse_mavedb_variants(recorded("score-sets/urn:mavedb:00000054-a-1/variants")["body"])
    sets = gc.parse_mavedb_gene(recorded("api.mavedb.org/api/v1/genes/PTEN")["body"])
    score_set = next(s for s in sets if s["urn"] == "urn:mavedb:00000054-a-1")
    assert gc.mavedb_matches(variants, score_set, "p.Arg130Gln", "Q00000") == []
    # ...but the score set lists the change in its own numbering, which is reported as unconfirmed
    assert gc.mavedb_lists_unconfirmed(variants, "p.Arg130Gln") is True
    assert gc.mavedb_lists_unconfirmed(variants, "p.Arg9999Gln") is False


def test_mavedb_change_listed_only_in_unreferenced_numbering_is_unconfirmed_not_matched():
    """Shape of TP53 score set urn:mavedb:00001234-a-1 on 2026-12-06: no UniProt cross-reference,
    empty 'mapped', and hgvsPro p.Arg175His in its own numbering. It is not matched (the numbering
    cannot be tied to the protein) but it is counted as listing the change."""
    variants = [{"variantUrn": "urn:x#1", "score": 1.0, "hgvsPro": {"hgvs": "p.Arg175His"}, "mapped": {}}]
    score_set = {"urn": "urn:x", "uniprot_targets": []}
    assert gc.mavedb_matches(variants, score_set, "p.Arg175His", "P04637") == []
    assert gc.mavedb_lists_unconfirmed(variants, "p.Arg175His") is True


# --------------------------------------------------------- known answers: gnomAD


def test_gnomad_constraint_of_fgfr2():
    """POST https://gnomad.broadinstitute.org/api (GraphQL), gene ENSG00000066468 on GRCh38,
    2026-12-06: oe_lof_upper 0.29084463963640067, obs_lof 19."""
    rec = next(json.loads(p.read_text()) for p in sorted(RECORDED.glob("*.json")) if "gnomad.broadinstitute.org" in json.loads(p.read_text())["request"]["url"] and json.loads(p.read_text())["request"]["json"]["variables"]["gene_id"] == "ENSG00000066468")
    c = gc.parse_gnomad(rec["body"])
    assert c["oe_lof_upper"] == 0.29084463963640067 and c["obs_lof"] == 19


def test_gnomad_graphql_errors_are_a_parse_error():
    with pytest.raises(gc.ParseError):
        gc.parse_gnomad(json.dumps({"errors": [{"message": "Gene not found"}], "data": None}))


# ------------------------------------------------------------------ properties


PROTEIN = st.sampled_from(["Arg", "Gln", "Gly", "Cys", "Trp", "Ter"])


@given(PROTEIN, st.integers(1, 5000), PROTEIN, st.booleans())
def test_protein_change_normalisation_round_trips(ref, pos, alt, predicted):
    text = f"p.({ref}{pos}{alt})" if predicted else f"p.{ref}{pos}{alt}"
    assert gc.normalise_protein_change(text) == f"p.{ref}{pos}{alt}"
    assert gc.normalise_protein_change(gc.normalise_protein_change(text)) == f"p.{ref}{pos}{alt}"


@given(st.sampled_from(["", "p.?", "p.(Leu17fs)", "c.100A>G", "p.R130Q", "p.Arg130_Gly131del", None, "p.Arg0Gln"]))
def test_a_protein_change_that_is_not_one_substitution_is_none(text):
    assert gc.normalise_protein_change(text) is None


JSONISH = st.recursive(
    st.none() | st.booleans() | st.integers() | st.floats(allow_nan=True) | st.text(max_size=8),
    lambda children: st.lists(children, max_size=4) | st.dictionaries(st.text(max_size=8), children, max_size=4),
    max_leaves=12,
)

PARSERS = [
    gc.parse_hgnc, gc.parse_hgnc_info, gc.parse_impc_phenotypes, gc.parse_impc_viability,
    lambda t: gc.parse_alliance_orthologs(t, CONFIG["species_by_taxon"]), gc.parse_alliance_phenotypes,
    gc.parse_alliance_release, gc.parse_monarch_version, gc.parse_monarch_associations,
    gc.parse_monarch_multicompare, gc.parse_uniprot, gc.parse_go, gc.parse_reactome,
    gc.parse_reactome_version, lambda t: gc.parse_mitab(t, "P21802"), gc.parse_mavedb_gene,
    gc.parse_mavedb_variants, gc.parse_gnomad,
]


@settings(max_examples=60, deadline=None)
@given(JSONISH, st.integers(0, len(PARSERS) - 1))
def test_parsers_never_crash_on_partial_payloads(payload, which):
    """A parser returns a result or raises ParseError, for any JSON value, so a broken
    payload becomes a lookup with status error, never an unhandled exception."""
    try:
        PARSERS[which](json.dumps(payload))
    except gc.ParseError:
        pass


@settings(max_examples=40, deadline=None)
@given(st.text(max_size=40), st.integers(0, len(PARSERS) - 1))
def test_parsers_never_crash_on_text_that_is_not_json(text, which):
    try:
        PARSERS[which](text)
    except gc.ParseError:
        pass


@pytest.mark.parametrize("which", range(len(PARSERS)))
def test_parsers_take_an_empty_body(which):
    try:
        PARSERS[which]("")
    except gc.ParseError:
        pass


# ------------------------------------------------------------------- network


@pytest.mark.network
def test_live_hgnc_fetch_still_has_the_recorded_layout():
    t = gc.Transport("live", config=CONFIG, today="2026-12-06")
    r = t.request("GET", "https://rest.genenames.org/fetch/symbol/FGFR2", accept="application/json")
    assert gc.parse_hgnc(r.body)[0]["hgnc_id"] == "HGNC:3689"
