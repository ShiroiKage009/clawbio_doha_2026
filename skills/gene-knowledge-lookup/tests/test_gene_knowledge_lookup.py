"""End-to-end tests of gene-knowledge-lookup on recorded responses (no network).

``gene_facts.json`` is checked with the skill's own copy of the contract reader
(``gkl_contract_io.py`` and ``schemas/``), so these tests pass with the skill folder alone.
"""

from __future__ import annotations

import hashlib
import importlib.util
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parents[1]
DEMO = SKILL_DIR / "demo"
RECORDED = DEMO / "recorded"


def _load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


gkl = _load("gene_knowledge_lookup")
cio = _load("gkl_contract_io")

DATABASES = ["HGNC", "IMPC", "Alliance", "Monarch", "UniProt", "GO", "Reactome", "IntAct", "MaveDB", "gnomAD"]
HOST_OF = {
    "HGNC": "rest.genenames.org",
    "IMPC": "www.ebi.ac.uk/mi/impc",
    "Alliance": "alliancegenome.org",
    "Monarch": "monarchinitiative.org",
    "UniProt": "rest.uniprot.org",
    "GO": "api.geneontology.org",
    "Reactome": "reactome.org/ContentService",
    "IntAct": "psicquic/intact",
    "MaveDB": "api.mavedb.org",
    "gnomAD": "gnomad.broadinstitute.org",
}
DATABASE_OF_SOURCE = {"Alliance": "Alliance", "Monarch": "Monarch"}


def _tree(folder: Path) -> dict[str, str]:
    return {p.relative_to(folder).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(folder.rglob("*")) if p.is_file() and "__pycache__" not in p.parts and ".hypothesis" not in p.parts and ".pytest_cache" not in p.parts}


def _facts(out: Path) -> dict:
    return json.loads((out / "gene_facts.json").read_text(encoding="utf-8"))


def _genes_file(tmp: Path, lines: list[str]) -> Path:
    path = tmp / f"genes_{hashlib.sha256(chr(10).join(lines).encode()).hexdigest()[:8]}.txt"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


@pytest.fixture(scope="module")
def demo_out(tmp_path_factory):
    out = tmp_path_factory.mktemp("demo")
    assert gkl.main(["--demo", "--output", str(out)]) == 0
    return out


# ------------------------------------------------------------------ demo


def test_demo_writes_gene_facts_report_result_and_bundle(demo_out):
    for name in ["gene_facts.json", "report.md", "result.json", "reproducibility/commands.sh", "reproducibility/environment.yml", "reproducibility/checksums.sha256"]:
        assert (demo_out / name).is_file(), name


def test_demo_gene_facts_pass_the_contract(demo_out):
    schema = cio.load_schema("gene-facts")
    doc = cio.read_document(demo_out / "gene_facts.json")
    assert cio.validate(doc, schema) == []
    assert doc["contract"] == "gene-facts/1.0"
    assert doc["producer"] == {"skill": "gene-knowledge-lookup", "version": "0.1.1"}


def test_demo_covers_three_genes_and_asks_every_database_for_each(demo_out):
    doc = _facts(demo_out)
    assert [g["gene_symbol"] for g in doc["genes"]] == ["FGFR2", "PTEN", "SELENON"]
    for gene in doc["genes"]:
        assert sorted(lk["database"] for lk in gene["lookups"]) == sorted(DATABASES)


def test_demo_finds_the_recorded_facts(demo_out):
    genes = {g["gene_symbol"]: g for g in _facts(demo_out)["genes"]}
    status = {s: {lk["database"]: lk["status"] for lk in g["lookups"]} for s, g in genes.items()}
    assert status["FGFR2"]["IMPC"] == "not_found"
    assert status["SELENON"]["IMPC"] == "found"
    assert status["FGFR2"]["MaveDB"] == "not_queried"
    assert status["PTEN"]["MaveDB"] == "found"
    pten_assay = [f for f in genes["PTEN"]["facts"] if f["category"] == "variant_assay"]
    assert any(f["data"]["score"] == -2.04016411 for f in pten_assay)
    fgfr2 = genes["FGFR2"]
    match = [f for f in fgfr2["facts"] if f["category"] == "phenotype_match" and f["species"] == "mouse" and f["hpo_ids"] == ["HP:0001363"]]
    assert match and match[0]["statement"] == "premature coronal suture closure"
    constraint = [f for f in fgfr2["facts"] if f["category"] == "gene_constraint"]
    assert len(constraint) == 1 and constraint[0]["data"]["context_only"] is True


def test_every_statement_is_found_verbatim_in_its_recorded_response(demo_out):
    """The contract asks for the record's own words: each statement occurs in the body of a
    recorded response (JSON strings compared after decoding)."""
    bodies = []
    for path in RECORDED.glob("*.json"):
        rec = json.loads(path.read_text(encoding="utf-8"))
        bodies.append(rec["body"])
        try:
            bodies.append(json.dumps(json.loads(rec["body"]), ensure_ascii=False))
        except ValueError:
            pass
    text = "\n".join(bodies)
    for gene in _facts(demo_out)["genes"]:
        for fact in gene["facts"]:
            if fact["category"] == "gene_constraint":
                assert json.loads(fact["statement"]) == fact["data"]["constraint"]
                continue
            assert fact["statement"] in text, (fact["fact_id"], fact["statement"][:80])


def test_every_lookup_records_release_or_retrieval_date(demo_out):
    for gene in _facts(demo_out)["genes"]:
        for lk in gene["lookups"]:
            if lk["status"] == "not_queried":
                assert lk["retrieved"] is None and lk["detail"]
            else:
                assert lk["retrieved"] == "2026-12-06"
    releases = {lk["database"]: lk["release"] for lk in _facts(demo_out)["genes"][0]["lookups"]}
    assert releases["UniProt"] == "2026_04" and releases["Reactome"] == "98"
    assert releases["Alliance"] == "9.2.0" and releases["Monarch"] == "2026-12-02"


def test_result_json_lists_a_dataset_per_service_and_no_absolute_path(demo_out):
    result = json.loads((demo_out / "result.json").read_text(encoding="utf-8"))
    names = {d["namespace"] for d in result["datasets"]}
    assert {"https://rest.genenames.org", "https://rest.uniprot.org", "https://reactome.org", "https://api.mavedb.org"} <= names
    for name in ["result.json", "report.md", "gene_facts.json"]:
        assert str(SKILL_DIR) not in (demo_out / name).read_text(encoding="utf-8")
        assert str(demo_out) not in (demo_out / name).read_text(encoding="utf-8")


def test_report_carries_the_disclaimer_and_a_lookup_table(demo_out):
    report = (demo_out / "report.md").read_text(encoding="utf-8")
    assert "ClawBio is a research and educational tool" in report
    assert "| Gene |" in report and "not_queried" in report


def test_checksums_cover_the_outputs(demo_out):
    lines = (demo_out / "reproducibility" / "checksums.sha256").read_text().splitlines()
    named = {line.split("  ", 1)[1] for line in lines}
    assert {"gene_facts.json", "report.md", "result.json"} <= named


def test_demo_writes_only_under_output(tmp_path):
    work = tmp_path / "cwd"
    work.mkdir()
    before = _tree(SKILL_DIR)
    out = tmp_path / "out"
    proc = subprocess.run([sys.executable, str(SKILL_DIR / "gene_knowledge_lookup.py"), "--demo", "--output", str(out)], cwd=work, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
    assert list(work.iterdir()) == []
    assert _tree(SKILL_DIR) == before
    assert (out / "gene_facts.json").is_file()


def test_demo_twice_gives_identical_gene_facts(tmp_path, demo_out):
    out = tmp_path / "again"
    assert gkl.main(["--demo", "--output", str(out)]) == 0
    assert (out / "gene_facts.json").read_bytes() == (demo_out / "gene_facts.json").read_bytes()


# ----------------------------------------------------------- input forms


def test_a_plain_gene_list_with_a_protein_change(tmp_path):
    genes = _genes_file(tmp_path, ["# symbols, one per line", "PTEN p.Arg130Gln", "FGFR2"])
    out = tmp_path / "out"
    assert gkl.main(["--input", str(genes), "--output", str(out), "--offline", str(RECORDED), "--hpo-ids", "HP:0001363,HP:0001159"]) == 0
    doc = _facts(out)
    assert doc["case_id"] is None
    assert [g["gene_id"] for g in doc["genes"]] == ["HGNC:3689", "HGNC:9588"]


def test_hpo_terms_from_a_phenopacket_and_from_the_tsv_agree(tmp_path):
    from_tsv = gkl.read_hpo(DEMO / "demo_hpo_terms.tsv")
    from_packet = gkl.read_hpo(DEMO / "demo_phenopacket.json")
    assert from_tsv == from_packet == ["HP:0001159", "HP:0001363"]


def test_excluded_and_relative_terms_are_not_matched(tmp_path):
    terms = gkl.read_hpo(DEMO / "demo_hpo_terms.tsv")
    assert "HP:0001250" not in terms  # excluded in the demo table
    assert "HP:0000316" not in terms  # the mother's term


def test_without_hpo_terms_monarch_is_not_queried(tmp_path):
    out = tmp_path / "out"
    genes = _genes_file(tmp_path, ["FGFR2"])
    assert gkl.main(["--input", str(genes), "--output", str(out), "--offline", str(RECORDED)]) == 0
    lk = {x["database"]: x for x in _facts(out)["genes"][0]["lookups"]}
    assert lk["Monarch"]["status"] == "not_queried" and "HPO" in lk["Monarch"]["detail"]


def test_an_unknown_symbol_is_reported_and_not_invented(tmp_path):
    out = tmp_path / "out"
    genes = _genes_file(tmp_path, ["FGFR2", "NOT_A_GENE_XYZ"])
    rc = gkl.main(["--input", str(genes), "--output", str(out), "--offline", str(RECORDED)])
    assert rc == 0
    result = json.loads((out / "result.json").read_text())
    assert result["data"]["unresolved"][0]["token"] == "NOT_A_GENE_XYZ"
    assert [g["gene_symbol"] for g in _facts(out)["genes"]] == ["FGFR2"]


def test_a_refused_input_file_stops_with_a_clear_error(tmp_path):
    bad = tmp_path / "candidates.tsv"
    bad.write_text("#contract=candidates/1.0\nnot\tthe\theader\n", encoding="utf-8")
    assert gkl.main(["--input", str(bad), "--output", str(tmp_path / "out"), "--offline", str(RECORDED)]) == 2


# ------------------------------------------------------------- properties


@settings(max_examples=6, deadline=None)
@given(st.permutations(["SELENON", "FGFR2", "PTEN p.Arg130Gln", "FGFR2"]))
def test_output_does_not_depend_on_the_order_of_the_input_genes(order):
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        reference = tmp / "ref"
        gkl.main(["--input", str(_genes_file(tmp, ["FGFR2", "PTEN p.Arg130Gln", "SELENON"])), "--output", str(reference), "--offline", str(RECORDED), "--hpo-ids", "HP:0001363,HP:0001159"])
        out = tmp / "perm"
        gkl.main(["--input", str(_genes_file(tmp, list(order))), "--output", str(out), "--offline", str(RECORDED), "--hpo-ids", "HP:0001159,HP:0001363"])
        assert (out / "gene_facts.json").read_bytes() == (reference / "gene_facts.json").read_bytes()


@settings(max_examples=12, deadline=None)
@given(st.sets(st.sampled_from([d for d in DATABASES if d != "HGNC"]), min_size=1, max_size=4))
def test_a_failed_service_is_an_error_never_a_negative_answer(failed):
    """Remove every recording of the chosen services, as if they were down: their lookups
    say 'error' (or 'not_queried' when the query had no input), never 'not_found', and they
    contribute no fact."""
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        replay = tmp / "recorded"
        replay.mkdir()
        for path in RECORDED.glob("*.json"):
            url = json.loads(path.read_text(encoding="utf-8"))["request"]["url"]
            if not any(HOST_OF[d] in url for d in failed):
                shutil.copy(path, replay / path.name)
        out = tmp / "out"
        assert gkl.main(["--input", str(DEMO / "demo_candidates.tsv"), "--output", str(out), "--offline", str(replay), "--hpo", str(DEMO / "demo_hpo_terms.tsv")]) == 0
        for gene in _facts(out)["genes"]:
            by_db = {lk["database"]: lk for lk in gene["lookups"]}
            for d in failed:
                assert by_db[d]["status"] in {"error", "not_queried"}, (gene["gene_symbol"], d, by_db[d])
                assert not [f for f in gene["facts"] if f["source"]["database"] == d]


def test_hgnc_down_leaves_the_candidate_genes_with_errors_not_absences(tmp_path):
    replay = tmp_path / "recorded"
    replay.mkdir()
    for path in RECORDED.glob("*.json"):
        if "rest.genenames.org" not in json.loads(path.read_text())["request"]["url"]:
            shutil.copy(path, replay / path.name)
    out = tmp_path / "out"
    assert gkl.main(["--input", str(DEMO / "demo_candidates.tsv"), "--output", str(out), "--offline", str(replay)]) == 0
    for gene in _facts(out)["genes"]:
        by_db = {lk["database"]: lk for lk in gene["lookups"]}
        assert by_db["HGNC"]["status"] == "error"
        for d in ["IMPC", "UniProt", "Reactome", "IntAct"]:
            assert by_db[d]["status"] == "error", (d, by_db[d])


def test_hpo_file_and_hpo_ids_together_are_refused(tmp_path):
    genes = _genes_file(tmp_path, ["FGFR2"])
    rc = gkl.main(["--input", str(genes), "--output", str(tmp_path / "out"), "--offline", str(RECORDED), "--hpo", str(DEMO / "demo_hpo_terms.tsv"), "--hpo-ids", "HP:0001363"])
    assert rc == 2


def test_malformed_hpo_ids_are_refused_before_any_query(tmp_path):
    genes = _genes_file(tmp_path, ["FGFR2"])
    assert gkl.main(["--input", str(genes), "--output", str(tmp_path / "out"), "--offline", str(RECORDED), "--hpo-ids", "HP:1363"]) == 2
    assert not (tmp_path / "out").exists()


# ---------------------------------------------------------------- snapshot


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    from inline_snapshot import snapshot

    from clawbio.common import demo_runner

    outputs = demo_runner.demo_outputs("gene-knowledge-lookup", tmp_path / "runner")
    assert outputs == snapshot({'report.md': """\
# Gene knowledge lookup

**Input**: `demo_candidates.tsv` (3 genes)  \n\
**Patient HPO terms matched**: HP:0001159, HP:0001363  \n\
**Case**: DEMO001  \n\
**Mode**: offline replay of recorded responses  \n\
**Skill version**: 0.1.1; contract `gene-facts/1.0`

## What each database said

`found` and `not_found` are answers. `not_queried` (no input for the query) and `error` (the query failed) are not: neither means the gene has no such fact.

| Gene | HGNC | IMPC | Alliance | Monarch | UniProt | GO | Reactome | IntAct | MaveDB | gnomAD |
|---|---|---|---|---|---|---|---|---|---|---|
| FGFR2 (HGNC:3689) | found | not_found | found | found | found | found | found | found | not_queried | found |
| PTEN (HGNC:9588) | found | not_found | found | found | found | found | found | found | found | found |
| SELENON (HGNC:15999) | found | found | found | found | found | found | not_found | not_found | not_queried | found |

## Facts per gene

### FGFR2 (HGNC:3689)

gene_constraint 1, go_annotation 2, interaction 6, model_phenotype 10, pathway 17, phenotype_match 10, protein_domain 4, protein_function 1

- phenotype_match: "lethal - all die during embryonic stage" for HP:0001159 in htl (fly), ancestor_information_content 2.01 [Monarch FB:FBgn0010389]
- phenotype_match: "lethal - all die during embryonic stage" for HP:0001363 in htl (fly), ancestor_information_content 2.01 [Monarch FB:FBgn0010389]
- phenotype_match: "lethal - all die during embryonic stage" for HP:0001159 in btl (fly), ancestor_information_content 2.01 [Monarch FB:FBgn0285896]
- phenotype_match: "lethal - all die during embryonic stage" for HP:0001363 in btl (fly), ancestor_information_content 2.01 [Monarch FB:FBgn0285896]
- phenotype_match: "premature coronal suture closure" for HP:0001159 in Fgfr2 (mouse), ancestor_information_content 5.2 [Monarch MGI:95523]
- phenotype_match: "premature coronal suture closure" for HP:0001363 in Fgfr2 (mouse), ancestor_information_content 13.06 [Monarch MGI:95523]
- phenotype_match: "hermaphrodite sex muscle morphology variant" for HP:0001159 in egl-15 (worm), ancestor_information_content 3.28 [Monarch WB:WBGene00001184]
- phenotype_match: "hermaphrodite sex muscle morphology variant" for HP:0001363 in egl-15 (worm), ancestor_information_content 3.28 [Monarch WB:WBGene00001184]
- phenotype_match: "ethmoid cartilage decreased length, abnormal" for HP:0001363 in fgfr2 (zebrafish), ancestor_information_content 8.44 [Monarch ZFIN:ZDB-GENE-030323-1]
- phenotype_match: "ethmoid cartilage decreased length, abnormal" for HP:0001159 in fgfr2 (zebrafish), ancestor_information_content 5.2 [Monarch ZFIN:ZDB-GENE-030323-1]
- MaveDB not_queried: no protein change was given

### PTEN (HGNC:9588)

gene_constraint 1, go_annotation 6, interaction 6, model_phenotype 12, pathway 12, phenotype_match 12, protein_domain 2, protein_function 2, variant_assay 1

- phenotype_match: "increased body size" for HP:0001159 in Pten (fly), ancestor_information_content 3.28 [Monarch FB:FBgn0026379]
- phenotype_match: "increased body size" for HP:0001363 in Pten (fly), ancestor_information_content 3.28 [Monarch FB:FBgn0026379]
- phenotype_match: "abnormal long bone morphology" for HP:0001363 in Pten (mouse), ancestor_information_content 5.2 [Monarch MGI:109583]
- phenotype_match: "abnormal long bone morphology" for HP:0001159 in Pten (mouse), ancestor_information_content 6.24 [Monarch MGI:109583]
- phenotype_match: "touch receptor cell morphology variant" for HP:0001159 in daf-18 (worm), ancestor_information_content 3.28 [Monarch WB:WBGene00000913]
- phenotype_match: "touch receptor cell morphology variant" for HP:0001363 in daf-18 (worm), ancestor_information_content 3.28 [Monarch WB:WBGene00000913]
- phenotype_match: "decreased resistance of organism to chemical entity" for HP:0001159 in TEP1 (yeast), ancestor_information_content 0.0 [Monarch SGD:S000005072]
- phenotype_match: "decreased resistance of organism to chemical entity" for HP:0001363 in TEP1 (yeast), ancestor_information_content 0.0 [Monarch SGD:S000005072]
- phenotype_match: "notochord undulate, abnormal" for HP:0001159 in ptena (zebrafish), ancestor_information_content 5.2 [Monarch ZFIN:ZDB-GENE-030131-3776]
- phenotype_match: "otolith shape, abnormal" for HP:0001363 in ptena (zebrafish), ancestor_information_content 6.35 [Monarch ZFIN:ZDB-GENE-030131-3776]
- phenotype_match: "eye neoplastic, abnormal" for HP:0001363 in ptenb (zebrafish), ancestor_information_content 5.85 [Monarch ZFIN:ZDB-GENE-030616-47]
- phenotype_match: "somite increased width, abnormal" for HP:0001159 in ptenb (zebrafish), ancestor_information_content 5.44 [Monarch ZFIN:ZDB-GENE-030616-47]
- variant_assay: "PTEN lipid phosphatase scores" score -2.04016411 for p.Arg130Gln (urn:mavedb:00000054-a-1; score direction is the score set's own) [MaveDB urn:mavedb:00000054-a-1#5362]

### SELENON (HGNC:15999)

gene_constraint 1, go_annotation 4, model_phenotype 10, model_viability 1, phenotype_match 4, protein_domain 1, protein_function 2

- model_viability: "Homozygous - Viable" [IMPC 32ea19d017392df0e2868db6b2c1dd68]
- phenotype_match: "vertebral fusion" for HP:0001363 in Selenon (mouse), ancestor_information_content 8.29 [Monarch MGI:2151208]
- phenotype_match: "vertebral fusion" for HP:0001159 in Selenon (mouse), ancestor_information_content 9.49 [Monarch MGI:2151208]
- phenotype_match: "myotome vacuolated, abnormal" for HP:0001159 in selenon (zebrafish), ancestor_information_content 5.62 [Monarch ZFIN:ZDB-GENE-030327-7]
- phenotype_match: "myotome vacuolated, abnormal" for HP:0001363 in selenon (zebrafish), ancestor_information_content 5.62 [Monarch ZFIN:ZDB-GENE-030327-7]
- MaveDB not_queried: no protein change was given

## Releases and retrieval dates

| Database | Release | Retrieved |
|---|---|---|
| HGNC | <TIMESTAMP> | 2026-12-06 |
| IMPC | not stated by the service | 2026-12-06 |
| Alliance | 9.2.0 | 2026-12-06 |
| Monarch | 2026-12-02 | 2026-12-06 |
| UniProt | 2026_04 | 2026-12-06 |
| GO | not stated by the service | 2026-12-06 |
| Reactome | 98 | 2026-12-06 |
| IntAct | not stated by the service | 2026-12-06 |
| MaveDB | not stated by the service | 2026-12-06 |
| gnomAD | not stated by the service | 2026-12-06 |

## How to read this

- Facts are leads, not evidence. Each statement is the record's own text; check the record before citing it.
- gnomAD constraint is context only and is not scored.
- IMPC `not_found` means IMPC holds no call for the gene, not that the knockout mouse is normal.
- Monarch matches are the best match of each patient term among an orthologue's phenotypes, whatever its strength.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "gene-knowledge-lookup",
  "version": "0.1.1",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "sha256:0451bf85115b87e1eb230e1dba1bf68a61dc813ff5cf9bcdd981f412d38aa0f0",
  "datasets": [
    {
      "namespace": "https://api-v3.monarchinitiative.org",
      "name": "Monarch (v3 association and semsim multicompare)",
      "version": "2026-12-02"
    },
    {
      "namespace": "https://api.geneontology.org",
      "name": "GO (GO API bioentity function)",
      "version": "2026-12-06"
    },
    {
      "namespace": "https://api.mavedb.org",
      "name": "MaveDB (API genes and score-set variants)",
      "version": "2026-12-06"
    },
    {
      "namespace": "https://gnomad.broadinstitute.org",
      "name": "gnomAD (GraphQL gene constraint)",
      "version": "2026-12-06"
    },
    {
      "namespace": "https://reactome.org",
      "name": "Reactome (ContentService mapping)",
      "version": "98"
    },
    {
      "namespace": "https://rest.genenames.org",
      "name": "HGNC (REST fetch)",
      "version": "<TIMESTAMP>"
    },
    {
      "namespace": "https://rest.uniprot.org",
      "name": "UniProt (UniProtKB REST entry)",
      "version": "2026_04"
    },
    {
      "namespace": "https://www.alliancegenome.org",
      "name": "Alliance (API orthologs and phenotypes)",
      "version": "9.2.0"
    },
    {
      "namespace": "https://www.ebi.ac.uk",
      "name": "IMPC (Solr genotype-phenotype and experiment cores)",
      "version": "2026-12-06"
    },
    {
      "namespace": "https://www.ebi.ac.uk",
      "name": "IntAct (PSICQUIC MITAB 2.7)",
      "version": "2026-12-06"
    }
  ],
  "summary": {
    "n_genes": 3,
    "n_facts": 128,
    "n_unresolved": 0,
    "statuses": {
      "HGNC": {
        "found": 3
      },
      "IMPC": {
        "not_found": 2,
        "found": 1
      },
      "Alliance": {
        "found": 3
      },
      "Monarch": {
        "found": 3
      },
      "UniProt": {
        "found": 3
      },
      "GO": {
        "found": 3
      },
      "Reactome": {
        "found": 2,
        "not_found": 1
      },
      "IntAct": {
        "found": 2,
        "not_found": 1
      },
      "MaveDB": {
        "not_queried": 2,
        "found": 1
      },
      "gnomAD": {
        "found": 3
      }
    },
    "mode": "offline replay",
    "contract": "gene-facts/1.0"
  },
  "data": {
    "input": "demo_candidates.tsv",
    "hpo_ids": [
      "HP:0001159",
      "HP:0001363"
    ],
    "unresolved": [],
    "releases": {
      "HGNC": {
        "release": "<TIMESTAMP>",
        "retrieved": "2026-12-06"
      },
      "IMPC": {
        "release": null,
        "retrieved": "2026-12-06"
      },
      "Alliance": {
        "release": "9.2.0",
        "retrieved": "2026-12-06"
      },
      "Monarch": {
        "release": "2026-12-02",
        "retrieved": "2026-12-06"
      },
      "UniProt": {
        "release": "2026_04",
        "retrieved": "2026-12-06"
      },
      "GO": {
        "release": null,
        "retrieved": "2026-12-06"
      },
      "Reactome": {
        "release": "98",
        "retrieved": "2026-12-06"
      },
      "IntAct": {
        "release": null,
        "retrieved": "2026-12-06"
      },
      "MaveDB": {
        "release": null,
        "retrieved": "2026-12-06"
      },
      "gnomAD": {
        "release": null,
        "retrieved": "2026-12-06"
      }
    },
    "genes": [
      {
        "gene_id": "HGNC:3689",
        "gene_symbol": "FGFR2",
        "lookups": {
          "HGNC": "found",
          "IMPC": "not_found",
          "Alliance": "found",
          "Monarch": "found",
          "UniProt": "found",
          "GO": "found",
          "Reactome": "found",
          "IntAct": "found",
          "MaveDB": "not_queried",
          "gnomAD": "found"
        },
        "facts_by_category": {
          "gene_constraint": 1,
          "go_annotation": 2,
          "interaction": 6,
          "model_phenotype": 10,
          "pathway": 17,
          "phenotype_match": 10,
          "protein_domain": 4,
          "protein_function": 1
        }
      },
      {
        "gene_id": "HGNC:9588",
        "gene_symbol": "PTEN",
        "lookups": {
          "HGNC": "found",
          "IMPC": "not_found",
          "Alliance": "found",
          "Monarch": "found",
          "UniProt": "found",
          "GO": "found",
          "Reactome": "found",
          "IntAct": "found",
          "MaveDB": "found",
          "gnomAD": "found"
        },
        "facts_by_category": {
          "gene_constraint": 1,
          "go_annotation": 6,
          "interaction": 6,
          "model_phenotype": 12,
          "pathway": 12,
          "phenotype_match": 12,
          "protein_domain": 2,
          "protein_function": 2,
          "variant_assay": 1
        }
      },
      {
        "gene_id": "HGNC:15999",
        "gene_symbol": "SELENON",
        "lookups": {
          "HGNC": "found",
          "IMPC": "found",
          "Alliance": "found",
          "Monarch": "found",
          "UniProt": "found",
          "GO": "found",
          "Reactome": "not_found",
          "IntAct": "not_found",
          "MaveDB": "not_queried",
          "gnomAD": "found"
        },
        "facts_by_category": {
          "gene_constraint": 1,
          "go_annotation": 4,
          "model_phenotype": 10,
          "model_viability": 1,
          "phenotype_match": 4,
          "protein_domain": 1,
          "protein_function": 2
        }
      }
    ],
    "config": {
      "services": [
        "HGNC",
        "IMPC",
        "Alliance",
        "Monarch",
        "UniProt",
        "GO",
        "Reactome",
        "IntAct",
        "MaveDB",
        "gnomAD"
      ],
      "endpoints": {
        "HGNC": {
          "base": "https://rest.genenames.org",
          "doc": "https://www.genenames.org/help/rest/",
          "read": "2026-12-06"
        },
        "IMPC": {
          "base": "https://www.ebi.ac.uk/mi/impc/solr",
          "doc": "https://www.mousephenotype.org/help/programmatic-data-access/ and https://www.ebi.ac.uk/mi/impc/solrdoc/",
          "read": "2026-12-06"
        },
        "Alliance": {
          "base": "https://www.alliancegenome.org/api",
          "doc": "https://www.alliancegenome.org/openapi (OpenAPI served by https://www.alliancegenome.org/swagger-ui/)",
          "read": "2026-12-06"
        },
        "Monarch": {
          "base": "https://api-v3.monarchinitiative.org/v3/api",
          "doc": "https://api-v3.monarchinitiative.org/openapi.json",
          "read": "2026-12-06"
        },
        "UniProt": {
          "base": "https://rest.uniprot.org/uniprotkb",
          "doc": "https://www.uniprot.org/help/api_retrieve_entries and https://rest.uniprot.org/help/return_fields",
          "read": "2026-12-06"
        },
        "GO": {
          "base": "https://api.geneontology.org/api",
          "doc": "https://api.geneontology.org/openapi.json",
          "read": "2026-12-06"
        },
        "Reactome": {
          "base": "https://reactome.org/ContentService",
          "doc": "https://reactome.org/ContentService/v3/api-docs",
          "read": "2026-12-06"
        },
        "IntAct": {
          "base": "https://www.ebi.ac.uk/Tools/webservices/psicquic/intact/webservices/current/search",
          "doc": "https://psicquic.github.io/PsicquicSpec_1_4_Rest.html, https://psicquic.github.io/MiqlReference27.html, https://psicquic.github.io/MITAB27Format.html; address from the PSICQUIC registry https://www.ebi.ac.uk/Tools/webservices/psicquic/registry/registry?action=STATUS&format=txt",
          "read": "2026-12-06"
        },
        "MaveDB": {
          "base": "https://api.mavedb.org/api/v1",
          "doc": "https://api.mavedb.org/openapi.json",
          "read": "2026-12-06"
        },
        "gnomAD": {
          "base": "https://gnomad.broadinstitute.org/api",
          "doc": "the GraphQL schema the API serves (introspection of Query, Gene and GnomadConstraint)",
          "read": "2026-12-06"
        }
      },
      "record_urls": {
        "IMPC": "https://www.mousephenotype.org/data/genes/{id}",
        "Alliance": "https://www.alliancegenome.org/gene/{id}",
        "Monarch": "https://monarchinitiative.org/{id}",
        "UniProt": "https://www.uniprot.org/uniprotkb/{id}/entry",
        "Reactome": "https://reactome.org/content/detail/{id}",
        "IntAct": "https://www.ebi.ac.uk/intact/interaction/{id}",
        "MaveDB": "https://www.mavedb.org/score-sets/{id}",
        "gnomAD": "https://gnomad.broadinstitute.org/gene/{id}"
      },
      "user_agent": "ClawBio-gene-knowledge-lookup/0.1.1",
      "timeout_seconds": 120,
      "retries": 2,
      "retry_wait_seconds": 3,
      "min_interval_seconds": {
        "rest.genenames.org": 0.1,
        "default": 0.2
      },
      "page_size": 500,
      "max_pages": 20,
      "impc_phenotype_fields": "doc_id,marker_symbol,marker_accession_id,mp_term_id,mp_term_name,zygosity,sex,life_stage_name,procedure_name,parameter_name,p_value,effect_size,allele_symbol,phenotyping_center",
      "impc_viability_fields": "observation_id,gene_accession_id,gene_symbol,allele_symbol,zygosity,sex,category,text_value,parameter_stable_id,parameter_name,procedure_name,phenotyping_center,colony_id",
      "impc_viability_parameters": [
        "IMPC_VIA_001_001",
        "IMPC_VIA_065_001",
        "IMPC_VIA_066_001",
        "IMPC_VIA_067_001"
      ],
      "species_by_taxon": {
        "NCBITaxon:10090": "mouse",
        "NCBITaxon:10116": "rat",
        "NCBITaxon:7955": "zebrafish",
        "NCBITaxon:7227": "fly",
        "NCBITaxon:6239": "worm",
        "NCBITaxon:8355": "frog",
        "NCBITaxon:8364": "frog",
        "NCBITaxon:559292": "yeast"
      },
      "monarch_metric": "ancestor_information_content",
      "monarch_include_human": false,
      "go_experimental_evidence_codes": [
        "EXP",
        "IDA",
        "IPI",
        "IMP",
        "IGI",
        "IEP",
        "HTP",
        "HDA",
        "HMP",
        "HGI",
        "HEP"
      ],
      "go_include_negated": false,
      "reactome_species": "9606",
      "intact_interaction_type": "MI:0407",
      "gnomad_reference_genome": "GRCh38",
      "gnomad_constraint_role": "context",
      "uniprot_fields": "accession,protein_name,gene_primary,cc_function,ft_domain,organism_id",
      "mavedb_max_score_sets": 100
    }
  }
}\
"""})
    # gene_facts.json is over the runner's 50 KB limit; it holds no path or clock time, so pin its hash.
    out = tmp_path / "direct"
    assert gkl.main(["--demo", "--output", str(out)]) == 0
    assert hashlib.sha256((out / "gene_facts.json").read_bytes()).hexdigest() == snapshot('e921eebe87b89e13f1f4f9dd6dd8f559204ffd90aa7ac2e249587e782b6d9e37')
