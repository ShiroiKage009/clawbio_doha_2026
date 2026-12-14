"""Transport, parsers and variant helpers of literature-evidence.

The parser tests read recorded/: real responses of the four public services, trimmed,
each stored with its request, capture date and licence note. No test here opens a
connection; live calls are in test_litev_live.py under the ``network`` marker.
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
RECORDED = SKILL_DIR / "recorded"


def _load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


clients = _load("litev_clients")
DEFAULTS = {k: v["value"] for k, v in json.loads((SKILL_DIR / "litev_defaults.json").read_text(encoding="utf-8")).items() if not k.startswith("_")}
EPMC = DEFAULTS["europepmc_base_url"]
PT3 = DEFAULTS["pubtator3_base_url"]
LITVAR = DEFAULTS["litvar2_base_url"]
EUTILS = DEFAULTS["eutils_base_url"]
TAGS = DEFAULTS["europepmc_markup_tags"]


def replay() -> "clients.Transport":
    return clients.Transport("replay", replay_dir=RECORDED, config=DEFAULTS)


# ------------------------------------------------------------------ transport


def test_replay_refuses_a_request_that_was_never_recorded():
    with pytest.raises(clients.FetchError, match="no recorded response"):
        replay().request("GET", EPMC + "/search", {"query": "NOT-A-RECORDED-QUERY", "format": "json"})


def test_request_key_ignores_parameter_order_and_keeps_values_apart():
    a = clients.request_key("GET", "https://x.example/a", {"q": "1", "r": "2"})
    assert a == clients.request_key("get", "https://x.example/a", {"r": "2", "q": "1"})
    assert a != clients.request_key("GET", "https://x.example/a", {"q": "2", "r": "1"})
    assert a != clients.request_key("GET", "https://x.example/b", {"q": "1", "r": "2"})


def test_live_transport_caches_answers_and_never_caches_a_server_error(tmp_path):
    calls = []

    def http(method, url, headers, timeout):
        calls.append(url)
        return (500, "text/plain", "boom") if "bad" in url else (200, "application/json", '{"ok": true}')

    cfg = dict(DEFAULTS, min_interval_seconds={"default": 0}, retries=0, retry_wait_seconds=0)
    live = clients.Transport("live", cache_dir=tmp_path, config=cfg, today="2026-12-06", http=http)
    assert live.request("GET", "https://x.example/good", {"a": "1"}).body == '{"ok": true}'
    assert live.request("GET", "https://x.example/good", {"a": "1"}).captured == "2026-12-06"
    assert len(calls) == 1, "the second identical request is answered from the cache"
    with pytest.raises(clients.FetchError, match="HTTP 500"):
        live.request("GET", "https://x.example/bad", None)
    assert len(list(tmp_path.glob("*.json"))) == 1
    again = clients.Transport("replay", replay_dir=tmp_path, config=cfg)
    assert again.request("GET", "https://x.example/good", {"a": "1"}).status == 200


def test_live_transport_turns_a_network_failure_into_fetch_error():
    def http(method, url, headers, timeout):
        raise OSError("connection refused")

    cfg = dict(DEFAULTS, min_interval_seconds={"default": 0}, retries=1, retry_wait_seconds=0)
    with pytest.raises(clients.FetchError, match="connection refused"):
        clients.Transport("live", config=cfg, http=http).request("GET", "https://x.example/a", None)


def test_every_recording_states_its_url_capture_date_and_licence():
    files = sorted(RECORDED.glob("*.json"))
    assert files, "recorded/ holds the fixtures"
    for path in files:
        rec = json.loads(path.read_text(encoding="utf-8"))
        assert rec["request"]["url"].startswith("https://"), path.name
        assert len(rec["captured"]) == 10, path.name
        assert rec["licence"], f"{path.name}: licence status missing"
        assert rec["service"] in {"europepmc", "pubtator3", "litvar2", "clinvar"}, path.name
        assert path.stat().st_size < 400_000, f"{path.name} is too large for a fixture"


# ------------------------------------------------------- parsers, real layout


def test_europepmc_search_record_of_a_real_response():
    """Europe PMC GET /search, resultType=core, captured 2026-12-13 (recorded/; the
    record is CC BY and kept as served). The expected values are the fields of the record
    itself: PMID 43017432 is Gowans et al., 'Spectrum of FGFR2 Mutations and Plausible
    Phenotypic Modifiers Contributing to the Etiology of Syndromic Craniosynostosis in
    Sub-Saharan Africans', Int J Genomics 2026, doi 10.1155/ijog/5753150
    (https://europepmc.org/article/MED/43017432). The service writes the gene in the
    title inside <i> tags, escaped."""
    body = replay().request("GET", EPMC + "/search", {"query": "ext_id:43017432 src:med", "resultType": "core", "format": "json", "pageSize": "25"}).body
    parsed = clients.parse_epmc_search(body, TAGS)
    assert parsed["hit_count"] == 1
    rec = parsed["records"][0]
    assert rec["pmid"] == "43017432"
    assert rec["first_publication_date"] == "2026-11-11"
    assert rec["title"].startswith("Spectrum of FGFR2 Mutations and Plausible Phenotypic Modifiers")
    assert rec["doi"] == "10.1155/ijog/5753150" and rec["licence"] == "cc by"
    assert "Journal Article" in rec["pub_types"]


def test_europepmc_parser_refuses_another_layout():
    for bad in ("", "not json", "[]", '{"hitCount": "x"}', '{"hitCount": 1}', '{"hitCount": 1, "resultList": {"result": {}}}'):
        with pytest.raises(clients.ParseError):
            clients.parse_epmc_search(bad, TAGS)
    assert clients.parse_epmc_search('{"hitCount": 0, "resultList": {"result": []}}', TAGS) == {"hit_count": 0, "records": []}


def test_pubtator3_entity_and_search_of_real_responses():
    """PubTator3 entity/autocomplete and search, captured 2026-12-06: the gene entity of
    FGFR2 is @GENE_FGFR2 with NCBI Gene 2263, as the response itself states."""
    t = replay()
    entities = clients.parse_pubtator_autocomplete(t.request("GET", PT3 + "/entity/autocomplete/", {"query": "FGFR2", "concept": "gene", "limit": "10"}).body)
    first = entities[0]
    assert (first["id"], first["name"], first["db"], first["db_id"]) == ("@GENE_FGFR2", "FGFR2", "ncbi_gene", "2263")
    found = clients.parse_pubtator_search(t.request("GET", PT3 + "/search/", {"text": "@GENE_FGFR2 AND Craniosynostosis", "page": "1"}).body)
    assert found["count"] >= len(found["pmids"]) > 0
    assert all(p.isdigit() for p in found["pmids"])


def test_pubtator3_bioc_export_gives_passages_with_sections():
    """PubTator3 publications/export/biocjson?pmids=...&full=true, captured 2026-12-06 and
    trimmed. PMID 40843798 (PMC12371956, licence 'cc by' in Europe PMC's record) comes as
    full text whose passages name their section in section_type; PMID 43017432 comes as
    title and abstract, whose passages have only a type."""
    t = replay()
    (doc,) = clients.parse_pubtator_bioc(t.request("GET", PT3 + "/publications/export/biocjson", {"pmids": "40843798", "full": "true"}).body)
    assert (doc["pmid"], doc["pmcid"], doc["date"], doc["full_text"]) == ("40843798", "PMC12371956", "2025-08-01", True)
    assert {"TITLE", "ABSTRACT", "INTRO", "DISCUSS"} <= {p["section"] for p in doc["passages"]}
    assert doc["passages"][0]["text"].startswith("Pilomatricoma in Syndromic Contexts")
    (short,) = clients.parse_pubtator_bioc(t.request("GET", PT3 + "/publications/export/biocjson", {"pmids": "43017432", "full": "true"}).body)
    assert [p["section"] for p in short["passages"]] == ["TITLE", "ABSTRACT"] and short["full_text"] is False
    assert clients.parse_pubtator_bioc('{"PubTator3": []}') == [], "an empty list is the service's answer for a PMID it holds no text of"
    for bad in ("", "{}", '{"PubTator3": {}}', '{"PubTator3": [{"passages": [{"text": 5}]}]}'):
        with pytest.raises(clients.ParseError):
            clients.parse_pubtator_bioc(bad)


def test_litvar2_variant_and_publications_of_real_responses():
    """LitVar2 variant/autocomplete and variant/get/{id}/publications, captured
    2026-12-06: rs79184941 is FGFR2 p.S252W, as the response itself states."""
    t = replay()
    hits = clients.parse_litvar_autocomplete(t.request("GET", LITVAR + "/variant/autocomplete/", {"query": "rs79184941"}).body)
    assert hits[0]["id"] == "litvar@rs79184941##"
    assert hits[0]["rsid"] == "rs79184941" and hits[0]["genes"] == ["FGFR2"] and hits[0]["hgvs"] == "p.S252W"
    pubs = clients.parse_litvar_publications(t.request("GET", LITVAR + "/variant/get/" + clients.quote_path("litvar@rs79184941##") + "/publications", None).body)
    assert pubs["count"] >= len(pubs["pmids"]) > 0
    assert "7719344" in pubs["pmids"], "the 1995 report of the variant is among LitVar2's publications"
    with pytest.raises(clients.ParseError):
        clients.parse_litvar_publications('{"pmids": "x"}')


def test_clinvar_record_of_a_real_response_matches_the_variant_key():
    """ClinVar esearch and esummary, captured 2026-12-06: Variation ID 13272 is
    NM_000141.5(FGFR2):c.755C>G (p.Ser252Trp), germline classification Pathogenic,
    canonical SPDI NC_000010.11:121520162:G:C (https://www.ncbi.nlm.nih.gov/clinvar/variation/13272/)."""
    t = replay()
    found = clients.parse_esearch(t.request("GET", EUTILS + "/esearch.fcgi", {"db": "clinvar", "term": "10[CHR] AND 121520163[CPOS]", "retmode": "json", "retmax": "200", "tool": DEFAULTS["eutils_tool"]}).body)
    assert "13272" in found["ids"] and found["count"] == len(found["ids"])
    records = clients.parse_clinvar_esummary(t.request("GET", EUTILS + "/esummary.fcgi", {"db": "clinvar", "id": ",".join(found["ids"]), "retmode": "json", "tool": DEFAULTS["eutils_tool"]}).body)
    by_id = {r["variation_id"]: r for r in records}
    rec = by_id["13272"]
    assert rec["title"] == "NM_000141.5(FGFR2):c.755C>G (p.Ser252Trp)"
    assert rec["classification"] == "Pathogenic"
    assert rec["spdi"] == "NC_000010.11:121520162:G:C"
    assert "S252W" in rec["protein_changes"]
    matches = [r["variation_id"] for r in records if clients.clinvar_record_is_variant(r, "10-121520163-G-C", "GRCh38")]
    assert matches == ["13272"], "the other alleles at the position (c.755C>T, the delins records) are not this variant"
    assert [r["variation_id"] for r in records if clients.clinvar_record_is_variant(r, "10-123279677-G-C", "GRCh37")] == ["13272"]
    assert not any(clients.clinvar_record_is_variant(r, "10-121520163-G-T", "GRCh38") for r in records)


def test_clinvar_deletion_record_matches_the_left_aligned_vcf_key():
    """ClinVar esummary, captured 2026-12-06: Variation ID 7105 is
    NM_000492.3(CFTR):c.1521_1523del (p.Phe508del), canonical SPDI
    NC_000007.14:117559590:TCTT:T, located at 117559591 on GRCh38 and 117199645 on GRCh37.
    In a VCF the deletion is 7-117559590-ATCT-A: left-aligned with its anchor base, the key
    form of contracts/README.md. Variation ID 634837 is a haplotype that contains the
    deletion (c.[1521_1523delCTT;3080T>C]); it is not the allele alone."""
    ids = "526022,188863,4073507,634837,7105"
    body = replay().request("GET", EUTILS + "/esummary.fcgi", {"db": "clinvar", "id": ids, "retmode": "json", "tool": DEFAULTS["eutils_tool"]}).body
    records = {r["variation_id"]: r for r in clients.parse_clinvar_esummary(body)}
    rec = records["7105"]
    assert rec["spdi"] == "NC_000007.14:117559590:TCTT:T" and rec["classification"] == "Pathogenic"
    assert rec["locations"] == {"GRCh38": {"chr": "7", "start": 117559591}, "GRCh37": {"chr": "7", "start": 117199645}}
    assert [i for i, r in records.items() if clients.clinvar_record_is_variant(r, "7-117559590-ATCT-A", "GRCh38")] == ["7105"]
    assert [i for i, r in records.items() if clients.clinvar_record_is_variant(r, "7-117199644-ATCT-A", "GRCh37")] == ["7105"]
    assert not clients.clinvar_record_is_variant(rec, "7-117559590-ATCTT-A", "GRCh38")
    assert not clients.clinvar_record_is_variant(rec, "7-117559590-ATCT-A", "hg19")


def test_amino_acid_codes_agree_with_biopython():
    """The table is Biopython's Bio.Data.IUPACData.protein_letters_3to1 (1.88), the
    IUPAC three- and one-letter codes of the twenty standard amino acids."""
    from Bio.Data.IUPACData import protein_letters_3to1

    assert clients.AMINO_3_TO_1 == dict(protein_letters_3to1)


def test_clinvar_parsers_refuse_another_layout():
    for bad in ("", "[]", '{"esearchresult": {}}', '{"esearchresult": {"count": "2", "idlist": "x"}}'):
        with pytest.raises(clients.ParseError):
            clients.parse_esearch(bad)
    for bad in ("", '{"result": []}', '{"result": {"uids": ["1"]}}'):
        with pytest.raises(clients.ParseError):
            clients.parse_clinvar_esummary(bad)
    assert clients.parse_clinvar_esummary('{"header": {}, "result": {"uids": []}}') == []


# ------------------------------------------------------------ variant helpers


def test_protein_change_reads_the_forms_candidates_carry():
    assert clients.protein_change("p.(Ser252Trp)") == {"ref": "Ser", "pos": 252, "alt": "Trp"}
    assert clients.protein_change("p.Ser252Trp") == {"ref": "Ser", "pos": 252, "alt": "Trp"}
    assert clients.protein_change("p.(Leu17fs)")["alt"] == "fs"
    assert clients.protein_change("p.Arg130Ter") == clients.protein_change("p.Arg130*")
    for not_one in (None, "", "p.?", "p.=", "Ser252Trp", "p.(Ser252_Pro253delinsPheSer)", "p.Xyz1Trp"):
        assert clients.protein_change(not_one) is None


def test_a_variant_printed_with_spaces_around_the_arrow_is_still_that_variant():
    """PubTator3 full text prints substitutions with spaces in places: the three strings are
    from PMID 33320377 (a table row, tab-separated) and PMID 31023339 (running text and a
    table) as fetched on 2026-12-06 in the level-2 run. Read strictly, two of three
    same-variant claims of the pilot scored zero (VALIDATION.md)."""
    assert clients.mentions("c.1513_1514del\tc.284 T > A\tc.1012C > T\tc.215G > A", clients.variant_spellings("c.1012C>T", None, None))
    assert clients.mentions("tations of CAPN1 [c.884G > C (p.R295P), c.1579C", clients.variant_spellings("c.884G>C", None, None))
    assert clients.mentions("3 M Mornoccan Y C.884G > C (p.R295P) Hom exon8", clients.variant_spellings("c.884G>C", None, None))
    assert not clients.mentions("c.1012C > A and c.11012C > T", clients.variant_spellings("c.1012C>T", None, None)), "another allele or position stays another variant"
    assert not clients.mentions("c.284 T > A", clients.variant_spellings("c.284T>A", None, None)), "only the spaces around the arrow are ignored"


def test_variant_spellings_and_mentions():
    names = clients.variant_spellings("c.755C>G", "p.(Ser252Trp)", "rs79184941")
    assert {"c.755C>G", "755C>G", "p.Ser252Trp", "Ser252Trp", "p.S252W", "S252W", "rs79184941"} <= set(names)
    assert clients.mentions("the common S252W mutation of FGFR2", names)
    assert clients.mentions("a c.755C>G transversion", names)
    assert not clients.mentions("the S252L and S2520W changes", names), "another allele at the residue is not this variant"
    assert not clients.mentions("p.Ser252Trp", []), "a variant without a name can be found in nothing"
    assert clients.variant_spellings(None, None, None) == []
    assert clients.variant_spellings(None, "p.?", "") == []


@given(pos=st.integers(1, 10**8), prefix=st.text("ACGT", min_size=0, max_size=4), ref=st.text("ACGT", min_size=0, max_size=4), alt=st.text("ACGT", min_size=0, max_size=4), suffix=st.text("ACGT", min_size=0, max_size=4))
def test_minimal_allele_is_the_same_for_every_padding(pos, prefix, ref, alt, suffix):
    """A VCF key keeps an anchor base and a canonical SPDI may spell the whole repeat; both
    are one allele with shared bases added on either side. Stripping them gives one form,
    whatever was added, and never turns one allele into another."""
    core = clients.minimal_allele(pos, ref, alt)
    assert clients.minimal_allele(*core) == core, "the minimal form is stable"
    p_pos, p_ref, p_alt = clients.minimal_allele(pos - len(prefix), prefix + ref + suffix, prefix + alt + suffix)
    assert len(p_ref) - len(p_alt) == len(ref) - len(alt), "the length change of the allele is kept"
    assert not (p_ref and p_alt and p_ref[-1] == p_alt[-1]), "no shared last base is left"
    assert not (p_ref and p_alt and p_ref[0] == p_alt[0]), "no shared first base is left"
    # bases added on the right only are stripped first, so they never move the allele
    assert clients.minimal_allele(core[0], core[1] + suffix, core[2] + suffix) == core


@given(unit=st.text("ACGT", min_size=1, max_size=3), copies=st.integers(2, 5), start=st.integers(100, 10**6), left=st.sampled_from("ACGT"), delete=st.booleans())
@settings(max_examples=200)
def test_vcf_key_and_expanded_spdi_of_a_repeat_change_are_one_allele(unit, copies, start, left, delete):
    """Round trip of the two spellings of one indel in a repeat: the left-aligned VCF form
    with its anchor base, and the SPDI form that spells the whole repeat tract."""
    if left == unit[-1]:
        left = next(b for b in "ACGT" if b != unit[-1])
    tract = unit * copies
    # VCF: anchor base at 1-based position `start`, the tract follows it
    vcf_key = f"1-{start}-{left + unit}-{left}" if delete else f"1-{start}-{left}-{left + unit}"
    # SPDI: 0-based position of the first tract base, the whole tract before and after
    spdi = f"NC_000001.11:{start}:{tract}:{unit * (copies - 1) if delete else unit * (copies + 1)}"
    assert clients.key_minimal(vcf_key) == ("1",) + clients.spdi_minimal(spdi)


def test_key_minimal_gives_nothing_for_a_symbolic_allele():
    assert clients.key_minimal("2-20500-25000-N-<DEL>") is None
    assert clients.key_minimal("not-a-key") is None
    assert clients.key_minimal("MT-3460-G-A") == ("MT", 3459, "G", "A")


# ------------------------------------------------- markup and comparison signs (F4)


@pytest.mark.parametrize("raw,expected", [
    ("BMI < 18 and age > 5 years", "BMI < 18 and age > 5 years"),
    ("significant (p < 0.01) for carriers of c.884G > C", "significant (p < 0.01) for carriers of c.884G > C"),
    ("CD8+ T cells (8-fold, p<0.001) and c.755C>G", "CD8+ T cells (8-fold, p<0.001) and c.755C>G"),
    ("frequency &lt; 0.01 and depth &gt; 100", "frequency < 0.01 and depth > 100"),
    ("<h4>BACKGROUND</h4>Loss of <i>Fgfr2</i> in mice", "BACKGROUND Loss of Fgfr2 in mice"),
    ("The &lt;i&gt;FGFR2&lt;/i&gt; gene and Ca<sup>2+</sup> at 37<br/>degrees", "The FGFR2 gene and Ca 2+ at 37 degrees"),
])
def test_plain_text_strips_markup_and_keeps_what_stands_between_comparison_signs(raw, expected):
    """Final review F4: the old pattern removed whatever stood between a '<' and a later
    '>', so 'BMI < 18 and age > 5 years' lost ' 18 and age ' and '(p < 0.01) ... c.884G > C'
    lost the span between the signs. The text is what quotes are checked against. Only
    the tags Europe PMC writes are markup: b, br, h4, i, sub, sup were the tags of the 531
    search answers cached on 2026-12-06 (europepmc_markup_tags)."""
    assert clients.plain_text(raw, TAGS) == expected


@given(left=st.text(alphabet="abc <>&;=/\"0123456789", max_size=30), right=st.text(alphabet="abc <>&;=/\"0123456789", max_size=30))
@settings(deadline=None, max_examples=300)
def test_property_plain_text_removes_nothing_but_whole_known_tags(left, right):
    """Whatever surrounds them, the letters and digits of the text survive: removing a tag
    of the list takes away its own characters only."""
    import re

    def kept(text):
        return re.sub(r"[^a-c0-9]", "", text or "")

    known = re.compile(r"</?(?:" + "|".join(TAGS) + r")\s*/?>", re.IGNORECASE)
    raw = left + "<i>x</i>" + right
    import html

    assert kept(clients.plain_text(raw, TAGS)) == kept(known.sub(" ", html.unescape(html.unescape(raw))))
    assert clients.plain_text(left + " < 5 and > 3 " + right, ()) is not None


def test_plain_text_of_nothing_is_nothing():
    assert clients.plain_text(None, TAGS) is None and clients.plain_text("  <i></i> ", TAGS) is None


# -------------------------------------------- names from the ClinVar record (3.2)


def test_clinvar_record_gives_its_dbsnp_number_and_aliases():
    """ClinVar esummary of Variation 12474, captured 2026-12-06 (recorded/):
    NM_003239.5(TGFB3):c.-30G>A, canonical SPDI NC_000014.9:75980922:C:T. The record's
    variation_set[0].variation_xrefs holds {db_source: dbSNP, db_id: 770828281} and its
    aliases the single entry '-36G-A, 5-PRIME UTR' (final review 3.2, point 3)."""
    status_ids = clients.parse_esearch(replay().request("GET", EUTILS + "/esearch.fcgi", {"db": "clinvar", "term": "14[CHR] AND 75980923[CPOS]", "retmode": "json",
                                                                                         "retmax": str(DEFAULTS["clinvar_esearch_retmax"]), "tool": DEFAULTS["eutils_tool"]}).body)["ids"]
    assert "12474" in status_ids
    body = replay().request("GET", EUTILS + "/esummary.fcgi", {"db": "clinvar", "id": ",".join(status_ids), "retmode": "json", "tool": DEFAULTS["eutils_tool"]}).body
    rec = {r["variation_id"]: r for r in clients.parse_clinvar_esummary(body)}["12474"]
    assert rec["title"] == "NM_003239.5(TGFB3):c.-30G>A" and rec["spdi"] == "NC_000014.9:75980922:C:T"
    assert rec["dbsnp_ids"] == ["rs770828281"]
    assert rec["aliases"] == ["-36G-A, 5-PRIME UTR"]
    assert rec["cdna_change"] == "NM_003239.5(TGFB3):c.-30G>A"
    assert clients.clinvar_names(rec) == {"coding": ["c.-30G>A"], "protein": [], "rs_ids": ["rs770828281"], "aliases": ["-36G-A, 5-PRIME UTR"]}


def test_clinvar_names_of_a_missense_record():
    """Synthetic record in the layout of the real one above; the title form
    'NM_...(GENE):c.X (p.Yyy)' and an alias that carries an rs number ('EIPR1, ARG232TRP
    (dbSNP rs1558213288)') are as ClinVar wrote them for Variations 417772 and 4856978 on
    2026-12-06."""
    rec = {"title": "NM_999999.1(FAKE1):c.100A>G (p.Lys34Glu)", "cdna_change": "c.100A>G", "dbsnp_ids": [], "aliases": ["FAKE1, LYS34GLU (dbSNP rs999)", 'a "quoted" alias']}
    assert clients.clinvar_names(rec) == {"coding": ["c.100A>G"], "protein": ["p.Lys34Glu"], "rs_ids": ["rs999"], "aliases": ["FAKE1, LYS34GLU (dbSNP rs999)", 'a "quoted" alias']}
    assert clients.clinvar_names({"title": None, "cdna_change": None, "dbsnp_ids": [], "aliases": []}) == {"coding": [], "protein": [], "rs_ids": [], "aliases": []}


# ------------------------------------------------- the coding change on line 1 (F8)


def test_mentions_coding_needs_the_nucleotide_change_itself():
    """Final review F8. Positive cases are the spellings fetched full text showed on
    2026-12-06 ('c.884G > C', 'C.884G > C'); a protein name, an rsID, a genomic name with
    the same digits and a longer position are not the coding change."""
    names = clients.coding_spellings("c.884G>C")
    assert names == ["884G>C", "c.884G>C"]
    assert clients.mentions_coding("tations of CAPN1 [c.884G > C (p.R295P), c.1579C", names)
    assert clients.mentions_coding("3 M Mornoccan Y C.884G > C (p.R295P) Hom exon8", names)
    assert clients.mentions_coding("the 884G>C transversion", names)
    for other in ("p.R295P and p.Arg295Pro", "rs756205995", "g.884G>C on the genomic reference", "c.1884G>C", "c.884G>A", "NC_000011.10:g.65187995G>C"):
        assert not clients.mentions_coding(other, names), other
    assert clients.coding_spellings("p.Arg295Pro") == [] and clients.coding_spellings(None) == []
    assert not clients.mentions_coding("c.884G>C", [])


# ------------------------------- the coding change as a whole HGVS name (version 0.2.2)

# HGVS Nomenclature, https://hgvs-nomenclature.org/stable/ (its page versions/ says "Version
# 21.1 is current"), read 2026-12-14. Each row names the page and the words or the example
# its expected value is typed from; none is computed with the code under test.
HGVS_KNOWN = [
    # candidate, text, is the candidate's coding change in the text
    # recommendations/DNA/substitution/: 'NG_012232.1(NM_004006.2):c.93+1G>T'
    ("c.93+1G>T", "NG_012232.1(NM_004006.2):c.93+1G>T", True),
    # background/numbering/: "like `c.87+1`, `c.87+2`, `c.87+3`" and "like ..., `c.88-3`, `c.88-2`, `c.88-1`": an intronic position is not the exonic position of its number
    ("c.1G>T", "the c.87+1G>T variant", False),
    ("c.1G>T", "the c.88-1G>T variant", False),
    ("c.1G>T", "the c.1G>T variant", True),
    # background/numbering/: "numbered `c.-1`, `c.-2`, `c.-3`, etc., going further upstream"; "numbered `c.*1`, `c.*2`, `c.*3`, etc., going further downstream"
    ("c.100A>G", "the c.-100A>G variant", False),
    ("c.100A>G", "the c.*100A>G variant", False),
    ("c.-100A>G", "the c.-100A>G variant", True),
    ("c.*100A>G", "the c.*100A>G variant", True),
    # background/numbering/: "`c.-85+1`, `c.-85+2`, `c.-85+3`" (introns in the 5'UTR); "`c.*37+1`, `c.*37+2`, `c.*37+3`" (introns in the 3'UTR)
    ("c.85+1G>T", "the c.-85+1G>T variant", False),
    ("c.37+1G>T", "the c.*37+1G>T variant", False),
    ("c.-30G>A", "the c.100-30G>A variant", False),
    # recommendations/general/, "Characters used": "`+` (plus) is used in nucleotide numbering; `c.123+45A>G`"
    ("c.45A>G", "the c.123+45A>G variant", False),
    ("c.123+45A>G", "the c.123+45A>G variant", True),
    # the same page: "`;` (semicolon) is used to separate variants and alleles; `g.[123456A>G;345678G>C]` or `g.[123456A>G];[345678G>C]`": alleles on a genomic reference
    ("c.123456A>G", "g.[123456A>G];[345678G>C]", False),
    # a number with more digits is another position
    ("c.100A>G", "the c.2100A>G variant", False),
    ("c.100A>G", "the 2100A>G variant", False),
    # recommendations/general/: "`_` (underscore) is used to indicate a range"; recommendations/DNA/deletion/: 'NC_000001.11:g.1234_2345del'
    ("c.2345del", "the c.1234_2345del variant", False),
    ("c.1234_2345del", "the c.1234_2345del variant", True),
    # recommendations/DNA/delins/: 'NC_000001.11:g.123delinsAC', and the form the page advises against, 'NC_000023.11:g.32386323delTinsGA'
    ("c.123del", "the c.123delinsAC variant", False),
    ("c.123del", "the c.123delTinsGA variant", False),
    # recommendations/DNA/insertion/: 'NM_004006.2:c.761_762insNNNNN' "(alternatively" 'NM_004006.2:c.761_762insN[5]' and 'A[26]': a bracket after an inserted sequence is a repeat count
    ("c.761_762insA", "the c.761_762insA[26] variant", False),
    ("c.761_762insA", "the c.761_762insAGG variant", False),
    ("c.761_762insA", "the c.761_762insA variant", True),
    # recommendations/DNA/alleles/: 'NM_004006.2:c.[2376G>C;3103del]', 'NM_004006.2:c.[2376G>C];[3103del]', 'NM_004006.2:c.2376G>C(;)3103del'
    ("c.2376G>C", "NM_004006.2:c.[2376G>C;3103del]", True),
    ("c.3103del", "NM_004006.2:c.[2376G>C;3103del]", True),
    ("c.3103del", "NM_004006.2:c.[2376G>C];[3103del]", True),
    ("c.3103del", "NM_004006.2:c.2376G>C(;)3103del", True),
    ("c.376G>C", "NM_004006.2:c.[2376G>C];[3103del]", False),
    # recommendations/DNA/alleles/, syntax: coordinate_type ".[" position_edit: an allele in a bracket is on the reference type written before the bracket
    ("c.2376G>C", "NC_000023.11:g.[2376G>C];[3103del]", False),
]


@pytest.mark.parametrize("candidate,text,expected", HGVS_KNOWN)
def test_the_coding_change_is_found_only_as_a_whole_hgvs_name(candidate, text, expected):
    """Known answers from the HGVS Nomenclature pages named in HGVS_KNOWN (read 2026-12-14):
    a position may begin with - or *, carry a + or - offset and be the end of a range, so a
    number that follows one of these characters or another digit is part of a longer
    position; an edit that goes on in letters, or an inserted sequence followed by a repeat
    count, is a longer allele."""
    names = clients.coding_spellings(candidate)
    assert names, candidate
    assert clients.mentions_coding(text, names) is expected
    assert bool(clients.coding_change_spans(text, names)) is expected


@pytest.mark.parametrize("prefix", ["g", "m", "n", "o", "p", "r"])
def test_a_name_on_another_reference_sequence_type_is_not_the_coding_change(prefix):
    """HGVS Nomenclature, recommendations/general/ (read 2026-12-14): the reference sequence
    types are c (coding DNA), g (linear genomic), m (mitochondrial DNA), n (non-coding DNA),
    o (circular genomic), p (protein) and r (RNA). Only c. numbers a coding sequence."""
    names = clients.coding_spellings("c.100A>G")
    assert not clients.mentions_coding(f"NC_000001.11:{prefix}.100A>G was found", names)
    assert clients.mentions_coding("NM_000001.1:c.100A>G was found", names)


def test_coding_change_spans_give_the_place_of_each_whole_name_in_the_text_as_it_stands():
    """The function's own contract: (start, end) of the change without its ``c.``, in the
    text as given, spaces around the arrow included ('c.1012C > T' is PMID 33320377 as
    PubTator3 served it on 2026-12-06)."""
    names = clients.coding_spellings("c.1012C>T")
    text = "c.11012C > T\tc.1012C > T\t1012C>T;c.1012C>TT"
    spans = clients.coding_change_spans(text, names)
    assert [text[a:b] for a, b in spans] == ["1012C > T", "1012C>T"]
    assert clients.coding_change_spans(None, names) == [] and clients.coding_change_spans(text, []) == []


@pytest.mark.parametrize("dash", ["‐", "‑", "‒", "–", "—", "−", "－"])
def test_a_typeset_dash_or_minus_before_the_number_is_read_as_the_hgvs_minus(dash):
    """A printed text may set the '-' of 'c.-100A>G' or 'c.88-100A>G' as another dash or as
    the minus sign. The Unicode Character Database, as Python's unicodedata gives it, puts
    HYPHEN-MINUS, HYPHEN, NON-BREAKING HYPHEN, FIGURE DASH, EN DASH, EM DASH and FULLWIDTH
    HYPHEN-MINUS in the general category Pd (dash punctuation) and names U+2212 MINUS SIGN.
    A number after one of them is taken as part of a longer position: the cost is a bare
    name set directly after a dash, which then counts for nothing. None of these characters
    stood before a candidate's coding change in the 101,522 passages of the level-2
    development bundles (looked at on 2026-12-14)."""
    import unicodedata

    assert unicodedata.category(dash) == "Pd" or unicodedata.name(dash) == "MINUS SIGN"
    names = clients.coding_spellings("c.100A>G")
    for text in (f"the c.{dash}100A>G variant", f"the c.88{dash}100A>G variant", f"the {dash}100A>G variant"):
        assert not clients.mentions_coding(text, names), text
    assert clients.mentions_coding(f"FAKE1 {dash} c.100A>G was found", names)


THE_PASSAGE ="The c.100A>G variant in FAKE1 was inherited."


def test_a_quote_holds_the_coding_change_only_where_its_passage_writes_it_whole():
    """The rule of 0.2.2, worked by hand: '100A>G variant in FAKE1' read alone holds a bare
    100A>G, but in the passage it was cut from the name is c.2100A>G, and a number with more
    digits is another position. The same words cut after the 'c.' of c.100A>G are a quote
    of that name."""
    names = clients.coding_spellings("c.100A>G")
    assert clients.quote_holds_coding_change("100A>G variant in FAKE1", "The c.2100A>G variant in FAKE1 was inherited.", names) == (False, ["c.2100A>G"])
    assert clients.quote_holds_coding_change("100A>G variant in FAKE1", THE_PASSAGE, names) == (True, [])
    assert clients.quote_holds_coding_change("The c.100A>G variant", THE_PASSAGE, names) == (True, [])
    assert clients.quote_holds_coding_change("variant in FAKE1 was inherited", THE_PASSAGE, names) == (False, [])
    assert clients.quote_holds_coding_change("not in the passage", THE_PASSAGE, names) == (False, [])
    assert clients.quote_holds_coding_change("", THE_PASSAGE, names) == (False, [])
    # the quote stands twice in the passage: once inside a longer name, once whole
    assert clients.quote_holds_coding_change("100A>G variant", "Not the c.2100A>G variant but the c.100A>G variant was inherited.", names) == (True, [])
    # an allele cut short on the right: 'c.100del' out of 'c.100delinsAT'
    assert clients.quote_holds_coding_change("carried the c.100del", "She carried the c.100delinsAT variant.", clients.coding_spellings("c.100del")) == (False, ["c.100delinsAT"])


_BASES = st.sampled_from("ACGT")
_SEQ = st.text(alphabet="ACGT", min_size=1, max_size=3)
_NUMBER = st.integers(1, 9999)


@st.composite
def shorter_and_longer(draw):
    """A coding change and a longer HGVS name that holds its characters: after a longer
    position (HGVS numbering: more digits, a leading - or *, a + or - offset, the end of a
    range), before a longer allele (letters after the edit, a repeat count after an inserted
    sequence), or on another reference sequence type."""
    kind = draw(st.sampled_from(["sub", "del", "dup", "delins", "ins"]))
    lead = draw(st.sampled_from(["", "", "-", "*"]))
    start = draw(_NUMBER)
    if kind == "ins":
        position = f"{start}_{start + 1}"
    else:
        position = f"{start}" + draw(st.sampled_from(["", "", f"+{draw(_NUMBER)}", f"-{draw(_NUMBER)}"]))
    edit = {"sub": f"{draw(_BASES)}>{draw(_BASES)}", "del": "del", "dup": "dup", "delins": f"delins{draw(_SEQ)}", "ins": f"ins{draw(_SEQ)}"}[kind]
    body = f"{lead}{position}{edit}"
    n = draw(_NUMBER)
    if lead == "":
        lefts = [str(n), "-", "*", f"{n}+", f"{n}-", f"-{n}+", f"*{n}-"] + ([f"{n}_"] if kind in ("del", "dup", "delins") else [])
    elif lead == "-":
        lefts = [str(n), f"-{n}", f"*{n}"]   # the offset of an intronic position, as c.88-3
    else:
        lefts = [f"{n}_", f"-{n}_"]         # the end of a range
    rights = {"sub": [draw(_SEQ)], "del": [f"ins{draw(_SEQ)}", draw(_SEQ)], "dup": [draw(_SEQ)], "delins": [draw(_SEQ), f"[{n}]"], "ins": [draw(_SEQ), f"[{n}]"]}[kind]
    how = draw(st.sampled_from(["left", "right", "both", "type"]))
    left = draw(st.sampled_from(lefts)) if how in ("left", "both") else ""
    right = draw(st.sampled_from(rights)) if how in ("right", "both") else ""
    prefix = draw(st.sampled_from(["g", "m", "n", "o", "r"])) if how == "type" else "c"
    return f"c.{body}", f"{prefix}.{left}{body}{right}"


FRAMES = {"alone": "{}", "sentence": "The {} variant was found.", "reference": "NM_000001.1:{}", "brackets": "({})", "table": "Family 3\t{}\tmaternal"}


def framed(name: str, frame: str) -> str:
    """The name in a frame of FRAMES, or as the one allele of an HGVS allele bracket: c.[...]."""
    return f"{name[:2]}[{name[2:]}]" if frame == "allele" else FRAMES[frame].format(name)


@given(pair=shorter_and_longer(), frame=st.sampled_from([*FRAMES, "allele"]))
@settings(deadline=None, max_examples=400)
def test_property_a_coding_change_is_never_found_inside_a_longer_name(pair, frame):
    """AGENTS.md: 'Evidence for one allele is never read from another'. Whatever longer name
    holds the characters of the candidate's coding change, the change is not found in it;
    written whole in the same frame, it is."""
    shorter, longer = pair
    names = clients.coding_spellings(shorter)
    assert names and shorter[2:] in longer
    assert clients.coding_change_spans(framed(longer, frame), names) == []
    assert not clients.mentions_coding(framed(longer, frame), names)
    assert clients.mentions_coding(framed(shorter, frame), names)
