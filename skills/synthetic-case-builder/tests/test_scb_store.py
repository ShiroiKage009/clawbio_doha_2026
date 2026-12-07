"""Tests of scb_store: reading phenopacket-store records, matching them to a pattern, and
choosing real-variant cases into a plan.

The known-answer test reads one real record, kept unchanged in
``tests/fixtures/phenopacket-store-0.1.27`` (phenopacket-store release 0.1.27, BSD-3-Clause,
captured 2026-12-06; see the NOTICE there). Every other record is synthetic: the real
record with its gene, variant, sex and terms replaced by the reserved example identifiers
of contracts/index.json. The HPO annotation rows are synthetic rows in the layout of
phenotype.hpoa of HPO release v2025-05-06, and the PubMed rows synthetic rows in the
layout of an NCBI E-utilities esummary JSON response (both read 2026-12-06).
"""

from __future__ import annotations

import copy
import importlib.util
import json
import random
import sys
from pathlib import Path

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parents[1]
STORE_FIXTURE = SKILL_DIR / "tests" / "fixtures" / "phenopacket-store-0.1.27"
REAL_RECORD = STORE_FIXTURE / "AAGAB" / "PMID_28239884_Family_1_proband.json"


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


store = _load("scb_store")
cio = _load("scb_contract_io")

PAR = [[10000, 44821], [94821, 133871], [222346, 226276], [226351, 1949345], [2132994, 2137388], [2137488, 2781479], [155701383, 156030895]]
MOI_TERMS = {"HP:0000006": "AD", "HP:0000007": "AR", "HP:0001419": "XR", "HP:0001423": "XD"}
PIN = {"release": "0.1.27", "commit": "3f3619800b2c949f8bfb457a122346c2fae7e482", "licence": "BSD-3-Clause", "url": "https://github.com/monarch-initiative/phenopacket-store/releases/tag/0.1.27"}
HPOA_HEADER = [
    '#description: "HPO annotations for rare diseases [8362: OMIM; 47: DECIPHER; 4283 ORPHANET]"',
    "#version: 2025-05-06",
    "#tracker: https://github.com/obophenotype/human-phenotype-ontology/issues",
    "#hpo-version: http://purl.obolibrary.org/obo/hp/releases/2025-05-06/hp.json",
    "database_id\tdisease_name\tqualifier\thpo_id\treference\tevidence\tonset\tfrequency\tsex\tmodifier\taspect\tbiocuration",
]
STATES = {"heterozygous": "GENO:0000135", "homozygous": "GENO:0000136", "hemizygous": "GENO:0000134"}
TERMS = [("HP:0001250", "Seizure"), ("HP:0001263", "Global developmental delay"), ("HP:0001252", "Hypotonia"), ("HP:0000252", "Microcephaly"), ("HP:0004322", "Short stature")]


def hpoa(path: Path, moi: dict[str, list[str]]) -> Path:
    rows = []
    for disease, terms in moi.items():
        rows.append(f"{disease}\tSynthetic disease\t\tHP:0001250\tPMID:999999901\tPCS\t\t1/2\t\t\tP\tHPO:synthetic[2026-12-06]")
        rows += [f"{disease}\tSynthetic disease\t\t{t}\tPMID:999999901\tPCS\t\t\t\t\tI\tHPO:synthetic[2026-12-06]" for t in terms]
    path.write_text("\n".join(HPOA_HEADER + rows) + "\n", encoding="utf-8")
    return path


def synthetic_record(record_id: str, gene: int, variants: list[tuple[str, int, str, str, str]], *, sex="FEMALE", disease="OMIM:999999", terms=TERMS[:4], excluded=(), pmid="999999901", assembly="hg38") -> dict:
    """The real record's layout with reserved identifiers: variants are (chrom, pos, ref, alt, state)."""
    doc = copy.deepcopy(json.loads(REAL_RECORD.read_text(encoding="utf-8")))
    doc["id"] = record_id
    doc["subject"]["id"] = f"{record_id} proband"
    doc["subject"]["sex"] = sex
    interpretation = doc["interpretations"][0]["diagnosis"]
    interpretation["disease"] = {"id": disease, "label": "Synthetic disease"}
    template = interpretation["genomicInterpretations"][0]
    interpretation["genomicInterpretations"] = []
    for chrom, pos, ref, alt, state in variants:
        gi = copy.deepcopy(template)
        gi["subjectOrBiosampleId"] = doc["subject"]["id"]
        vd = gi["variantInterpretation"]["variationDescriptor"]
        vd["id"] = f"{record_id}_{pos}"
        vd["geneContext"] = {"valueId": f"HGNC:9999990{gene}", "symbol": f"FAKE{gene}"}
        vd["expressions"] = []
        vd["vcfRecord"] = {"genomeAssembly": assembly, "chrom": chrom, "pos": pos, "ref": ref, "alt": alt}
        vd["allelicState"] = {"id": STATES[state], "label": state}
        interpretation["genomicInterpretations"].append(gi)
    doc["diseases"] = [{"term": {"id": disease, "label": "Synthetic disease"}}]
    doc["phenotypicFeatures"] = [{"type": {"id": i, "label": l}} for i, l in terms] + [{"type": {"id": i, "label": l}, "excluded": True} for i, l in excluded]
    doc["metaData"]["externalReferences"] = [{"id": f"PMID:{pmid}", "description": "Synthetic paper"}]
    return doc


def write_store(root: Path, records: dict[str, dict]) -> Path:
    for rel, doc in records.items():
        path = root / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(doc, indent=2), encoding="utf-8")
    return root


def esummary(path: Path, dates: dict[str, tuple[str, str]]) -> Path:
    result = {"uids": sorted(dates)}
    for pmid, (pubdate, epubdate) in dates.items():
        result[pmid] = {"uid": pmid, "pubdate": pubdate, "epubdate": epubdate, "sortpubdate": "", "source": "Synthetic J", "title": "Synthetic paper."}
    path.write_text(json.dumps({"header": {"type": "esummary", "version": "0.3"}, "result": result}), encoding="utf-8")
    return path


# ------------------------------------------------------------ known answer


def test_the_real_aagab_record_reads_as_its_published_gene_variant_and_terms():
    """Known answer: phenopacket-store 0.1.27, AAGAB/PMID_28239884_Family_1_proband.json
    (captured 2026-12-06). The record names HGNC:25662 AAGAB, the hg38 VCF record
    chr15 67231842 A>ATT, heterozygous, a female subject, OMIM:148600, PMID 28239884, HPO
    release 2025-09-01, the observed term HP:0007530 and the excluded term HP:0006482."""
    record = store.read_record(REAL_RECORD, STORE_FIXTURE)
    assert record["rel_path"] == "AAGAB/PMID_28239884_Family_1_proband.json"
    assert record["record_id"] == "PMID_28239884_Family_1_proband"
    assert (record["gene_id"], record["gene_symbol"]) == ("HGNC:25662", "AAGAB")
    assert record["variants"] == [{"variant_key": "15-67231842-A-ATT", "contig": "15", "pos": 67231842, "allelic_state": "heterozygous"}]
    assert record["sex"] == "FEMALE"
    assert record["disease_id"] == "OMIM:148600"
    assert record["pmid"] == "28239884"
    assert record["hpo_release"] == "2025-09-01"
    observed = {i for i, _, ex in record["features"] if not ex}
    excluded = {i for i, _, ex in record["features"] if ex}
    assert "HP:0007530" in observed and "HP:0006482" in excluded
    assert store.patterns_for(record, {"AD"}, PAR) == ["ad", "de_novo"]


def test_a_store_record_becomes_a_phenopacket_the_builder_accepts_with_terms_and_sex_only():
    record = store.read_record(REAL_RECORD, STORE_FIXTURE)
    packet = store.case_phenopacket(record, producer="synthetic-case-builder 0.2.0")
    assert cio.validate(packet, cio.load_schema("phenopacket")) == []
    assert packet["id"] == "PMID_28239884_Family_1_proband"
    assert packet["subject"]["sex"] == "FEMALE"
    assert "interpretations" not in packet and "diseases" not in packet
    assert [r["namespacePrefix"] for r in packet["metaData"]["resources"]] == ["HP"]
    assert len(packet["phenotypicFeatures"]) == len(record["features"])
    text = json.dumps(packet)
    assert "AAGAB" not in text and "148600" not in text and "28239884_" in text  # the id names the record, not the answer


# ------------------------------------------------------------- eligibility


@pytest.mark.parametrize(
    "variants,sex,mois,expected",
    [
        ([("chr3", 100, "C", "T", "heterozygous")], "MALE", {"AD"}, ["ad", "de_novo"]),
        ([("chr3", 100, "C", "T", "homozygous")], "MALE", {"AR"}, ["ar_hom"]),
        ([("chr3", 100, "C", "T", "heterozygous"), ("chr3", 200, "G", "A", "heterozygous")], "FEMALE", {"AR"}, ["ar_comp_het"]),
        ([("chrX", 3000000, "C", "T", "hemizygous")], "MALE", {"XR"}, ["xr"]),
        ([("chrX", 3000000, "C", "T", "hemizygous")], "MALE", {"XD"}, ["xd"]),
        ([("chrX", 3000000, "C", "T", "heterozygous")], "FEMALE", {"XD"}, ["xd"]),
    ],
)
def test_a_record_fits_the_patterns_its_allelic_states_and_the_diseases_mode_allow(tmp_path, variants, sex, mois, expected):
    write_store(tmp_path, {"FAKE1/r.json": synthetic_record("r", 1, variants, sex=sex)})
    record = store.read_record(tmp_path / "FAKE1/r.json", tmp_path)
    assert store.patterns_for(record, mois, PAR) == expected


@pytest.mark.parametrize(
    "variants,sex,mois,reason",
    [
        ([("chr3", 100, "C", "T", "heterozygous")], "MALE", {"AR"}, "pattern"),  # one het in a recessive disease
        ([("chr3", 100, "C", "T", "homozygous")], "MALE", {"AD"}, "pattern"),
        ([("chr3", 100, "C", "T", "heterozygous")], "MALE", {"AD", "AR"}, "disease_moi_ambiguous"),
        ([("chr3", 100, "C", "T", "heterozygous")], "MALE", set(), "disease_moi_unknown"),
        ([("chrX", 3000000, "C", "T", "heterozygous")], "FEMALE", {"XR"}, "pattern"),
        ([("chrX", 3000000, "C", "T", "hemizygous")], "UNKNOWN_SEX", {"XR"}, "sex_unknown_x"),
        ([("chrX", 20000, "C", "T", "hemizygous")], "MALE", {"XR"}, "par"),
        ([("chr3", 100, "C", "T", "heterozygous"), ("chr4", 200, "G", "A", "heterozygous")], "MALE", {"AR"}, "pattern"),
        ([("chr3", 100, "C", "T", "homozygous"), ("chr3", 200, "G", "A", "heterozygous")], "MALE", {"AR"}, "pattern"),
    ],
)
def test_a_record_no_pattern_fits_is_refused_with_its_reason(tmp_path, variants, sex, mois, reason):
    write_store(tmp_path, {"FAKE1/r.json": synthetic_record("r", 1, variants, sex=sex)})
    record = store.read_record(tmp_path / "FAKE1/r.json", tmp_path)
    with pytest.raises(store.Ineligible) as caught:
        store.patterns_for(record, mois, PAR)
    assert caught.value.reason == reason


def _broken(kind: str) -> dict:
    doc = synthetic_record("r", 1, [("chr3", 100, "C", "T", "heterozygous")])
    vd = doc["interpretations"][0]["diagnosis"]["genomicInterpretations"][0]["variantInterpretation"]["variationDescriptor"]
    if kind == "no_vcf_record":
        del vd["vcfRecord"]
    elif kind == "not_grch38":
        vd["vcfRecord"]["genomeAssembly"] = "hg19"
    elif kind == "no_hgnc_id":
        vd["geneContext"]["valueId"] = "NCBIGene:999999901"
    elif kind == "not_sequence_allele":
        vd["vcfRecord"]["alt"] = "<DEL>"
    elif kind == "bad_variant_key":
        vd["vcfRecord"]["ref"], vd["vcfRecord"]["alt"] = "CA", "CT"  # shares its first base
    elif kind == "not_one_interpretation":
        doc["interpretations"].append(copy.deepcopy(doc["interpretations"][0]))
    elif kind == "not_one_gene":
        second = copy.deepcopy(doc["interpretations"][0]["diagnosis"]["genomicInterpretations"][0])
        second["variantInterpretation"]["variationDescriptor"]["geneContext"] = {"valueId": "HGNC:99999902", "symbol": "FAKE2"}
        second["variantInterpretation"]["variationDescriptor"]["vcfRecord"]["pos"] = 300
        doc["interpretations"][0]["diagnosis"]["genomicInterpretations"].append(second)
    elif kind == "duplicate_term":
        doc["phenotypicFeatures"].append({"type": dict(doc["phenotypicFeatures"][0]["type"]), "excluded": True})
    elif kind == "allelic_state":
        vd["allelicState"] = {"id": "GENO:0000137", "label": "unspecified zygosity"}
    elif kind == "too_many_variants":
        gis = doc["interpretations"][0]["diagnosis"]["genomicInterpretations"]
        for pos in (300, 400):
            extra = copy.deepcopy(gis[0])
            extra["variantInterpretation"]["variationDescriptor"]["vcfRecord"]["pos"] = pos
            gis.append(extra)
    elif kind == "no_pmid":
        doc["metaData"]["externalReferences"] = []
    return doc


@pytest.mark.parametrize("kind", ["no_vcf_record", "not_grch38", "no_hgnc_id", "not_sequence_allele", "bad_variant_key", "not_one_interpretation", "not_one_gene", "duplicate_term", "allelic_state", "too_many_variants", "no_pmid"])
def test_a_record_the_builder_cannot_use_is_refused_with_its_reason(tmp_path, kind):
    write_store(tmp_path, {"FAKE1/r.json": _broken(kind)})
    with pytest.raises(store.Ineligible) as caught:
        store.read_record(tmp_path / "FAKE1/r.json", tmp_path)
    assert caught.value.reason == kind


def test_hpo_annotations_give_each_disease_its_inheritance_modes_and_the_file_its_version(tmp_path):
    path = hpoa(tmp_path / "phenotype.hpoa", {"OMIM:999999": ["HP:0000006"], "OMIM:999998": ["HP:0000007", "HP:0003745"]})
    version, moi = store.read_hpoa_moi(path, MOI_TERMS)
    assert version == "2025-05-06"
    assert moi == {"OMIM:999999": {"AD"}, "OMIM:999998": {"AR"}}  # HP:0003745 is not a mode of the four


@pytest.mark.parametrize(
    "pubdate,epubdate,expected",
    [("2017 Apr", "2017 Feb 27", "2017-02-27"), ("2019 Mar 5", "", "2019-03-05"), ("2016 Winter", "", "2016"), ("2020 Jan-Feb", "", "2020"), ("2022 Jan-Dec", "2022 Sep 16", "2022"), ("", "", None), ("2018", "2017 Dec 1", "2017-12-01")],
)
def test_a_papers_date_is_the_earlier_of_its_print_and_electronic_dates_at_the_precision_given(pubdate, epubdate, expected):
    assert store.paper_date({"pubdate": pubdate, "epubdate": epubdate}) == expected


# -------------------------------------------------------------- selection


def _synthetic_store(root: Path) -> Path:
    """Eight genes; several records per gene and pattern, as a real store has."""
    records = {}
    for gene in range(1, 9):
        for n in range(3):
            pos = 1000 * gene + 10 * n + 1
            records[f"FAKE{gene}/PMID_999999901_ad_{n}.json"] = synthetic_record(f"PMID_999999901_ad_{gene}_{n}", gene, [("chr3", pos, "C", "T", "heterozygous")], disease="OMIM:999999", sex=["MALE", "FEMALE"][n % 2])
            records[f"FAKE{gene}/PMID_999999902_hom_{n}.json"] = synthetic_record(f"PMID_999999902_hom_{gene}_{n}", gene, [("chr3", pos + 3, "G", "A", "homozygous")], disease="OMIM:999998", pmid="999999902")
            records[f"FAKE{gene}/PMID_999999902_ch_{n}.json"] = synthetic_record(f"PMID_999999902_ch_{gene}_{n}", gene, [("chr3", pos + 5, "A", "G", "heterozygous"), ("chr3", pos + 7, "T", "C", "heterozygous")], disease="OMIM:999998", pmid="999999902")
    records["FAKE1/PMID_999999903_few_terms.json"] = synthetic_record("PMID_999999903_few", 1, [("chr3", 5, "C", "T", "heterozygous")], terms=TERMS[:2], pmid="999999903")
    return write_store(root / "0.1.27", records)


def _select(tmp_path: Path, root: Path, quotas, **kwargs):
    return store.select(
        root, hpoa=hpoa(tmp_path / "phenotype.hpoa", {"OMIM:999999": ["HP:0000006"], "OMIM:999998": ["HP:0000007"]}),
        moi_terms=MOI_TERMS, quotas=quotas, seed=kwargs.pop("seed", 11), min_observed=3, pin=PIN, par=PAR, **kwargs,
    )


def test_selection_fills_each_quota_with_distinct_genes_and_records_why_every_record_was_left(tmp_path):
    root = _synthetic_store(tmp_path)
    picked, rows = _select(tmp_path, root, [["ar_comp_het", 2], ["ar_hom", 2], ["de_novo", 2], ["ad", 2]])
    assert [p["pattern"] for p in picked] == ["ar_comp_het"] * 2 + ["ar_hom"] * 2 + ["de_novo"] * 2 + ["ad"] * 2
    genes = [p["record"]["gene_id"] for p in picked]
    assert len(set(genes)) == 8
    statuses = {r["rel_path"]: r["status"] for r in rows}
    assert len(rows) == 3 * 3 * 8 + 1
    assert statuses["FAKE1/PMID_999999903_few_terms.json"] == "ineligible:few_terms"
    assert sum(s.startswith("selected:") for s in statuses.values()) == 8
    for p in picked:
        assert p["case_id"].startswith("REAL-") and len(p["case_id"]) == 13
        assert p["record"]["gene_symbol"] not in p["case_id"]


def test_selection_does_not_depend_on_the_order_the_store_lists_its_files(tmp_path):
    """Property, over shuffles of the file listing: the same records give the same cases."""
    root = _synthetic_store(tmp_path)
    files = sorted(root.rglob("*.json"))
    first, _ = _select(tmp_path, root, [["ar_hom", 2], ["ad", 3]], files=files)
    for seed in range(5):
        shuffled = files[:]
        random.Random(seed).shuffle(shuffled)
        again, _ = _select(tmp_path, root, [["ar_hom", 2], ["ad", 3]], files=shuffled)
        assert [(p["case_id"], p["pattern"], p["record"]["rel_path"]) for p in again] == [(p["case_id"], p["pattern"], p["record"]["rel_path"]) for p in first]
    other, _ = _select(tmp_path, root, [["ar_hom", 2], ["ad", 3]], files=files, seed=12)
    assert [p["record"]["rel_path"] for p in other] != [p["record"]["rel_path"] for p in first]


def test_selection_refuses_a_store_that_is_not_the_pinned_release_and_says_when_a_quota_cannot_be_met(tmp_path):
    root = _synthetic_store(tmp_path)
    renamed = root.rename(tmp_path / "0.1.26")
    with pytest.raises(store.SelectionError, match="0.1.27"):
        _select(tmp_path, renamed, [["ad", 1]])
    renamed.rename(root)
    with pytest.raises(store.SelectionError, match="xr"):
        _select(tmp_path, root, [["xr", 1]])


def test_written_selection_is_a_valid_plan_with_answer_free_phenopackets_and_dated_papers(tmp_path):
    root = _synthetic_store(tmp_path)
    pubmed = esummary(tmp_path / "esummary.json", {"999999901": ("2017 Apr", "2017 Feb 27")})
    picked, rows = _select(tmp_path, root, [["ar_hom", 1], ["ad", 2]], pubmed=pubmed)
    out = tmp_path / "selection"
    store.write_selection(out, picked, rows, template_vcf=tmp_path / "bg.vcf.gz", template_ped=tmp_path / "bg.ped", reference=None, seed=11, about={"hpoa_version": "2025-05-06"}, producer="synthetic-case-builder 0.2.0", pin=PIN)
    plan = json.loads((out / "real_plan.json").read_text())
    import jsonschema

    jsonschema.validate(plan, json.loads((SKILL_DIR / "scb_plan.schema.json").read_text()))
    assert plan["seed"] == 11 and plan["template_vcf"] == str(tmp_path / "bg.vcf.gz")
    for case in plan["cases"]:
        packet = json.loads((out / case["phenopacket"]).read_text())
        assert cio.validate(packet, cio.load_schema("phenopacket")) == []
        assert case["gene_symbol"] not in json.dumps(packet)
        assert "phenopacket-store 0.1.27" in case["note"] and "not a patient of this project" in case["note"]
        assert case["gene_first_disease_report"] is None
    ad = [c for c in plan["cases"] if c["pattern"] == "ad"]
    assert all(c["source_paper"] == {"type": "pmid", "id": "999999901", "published": "2017-02-27"} for c in ad)
    hom = [c for c in plan["cases"] if c["pattern"] == "ar_hom"]
    assert hom[0]["source_paper"] is None and "PMID 999999902" in hom[0]["note"]  # no date given, so no paper entry
    table = (out / "selection.tsv").read_text().splitlines()
    assert table[0].split("\t") == ["rel_path", "record_id", "gene_symbol", "patterns", "status"]
    assert len(table) == len(rows) + 1
    assert (out / "real_plan.json").read_bytes() == _rewrite(tmp_path, root, pubmed)


def _rewrite(tmp_path: Path, root: Path, pubmed: Path) -> bytes:
    picked, rows = _select(tmp_path, root, [["ar_hom", 1], ["ad", 2]], pubmed=pubmed)
    out = tmp_path / "selection_again"
    store.write_selection(out, picked, rows, template_vcf=tmp_path / "bg.vcf.gz", template_ped=tmp_path / "bg.ped", reference=None, seed=11, about={"hpoa_version": "2025-05-06"}, producer="synthetic-case-builder 0.2.0", pin=PIN)
    return (out / "real_plan.json").read_bytes()


@settings(deadline=None, max_examples=60)
@given(chrom=st.sampled_from([str(i) for i in range(1, 23)] + ["X"]), pos=st.integers(1, 10**8), ref=st.text("ACGT", min_size=1, max_size=4), alt=st.text("ACGT", min_size=1, max_size=4))
def test_a_vcf_record_and_its_variant_key_round_trip(chrom, pos, ref, alt):
    """Property: the key made from an hg38 vcfRecord gives back its contig, position and alleles."""
    key = store.variant_key({"chrom": f"chr{chrom}", "pos": pos, "ref": ref, "alt": alt})
    parts = cio.parse_variant_key(key)
    assert (parts["contig"], parts["pos"], parts["ref"], parts["alt"]) == (chrom, pos, ref, alt)
    assert store.variant_key({"chrom": chrom, "pos": pos, "ref": ref, "alt": alt}) == key
