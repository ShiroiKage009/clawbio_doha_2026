"""Shared interchange contracts of the monogenic project (PLAN.md section 6, step 0.4).

Every schema in ``contracts/schemas`` is a valid JSON Schema (draft 2020-12), every
example in ``contracts/examples`` validates, and the rules that matter reject
deliberately wrong rows. The loader under test is ``contracts/contract_io.py``; it is
loaded by path because ``contracts/`` is not a package and no skill may be imported
here (PLAN.md 5.1).
"""

from __future__ import annotations

import ast
import copy
import datetime
import importlib.util
import inspect
import json
import math
import re
from pathlib import Path

import pytest
from hypothesis import assume, given, settings
from hypothesis import strategies as st

jsonschema = pytest.importorskip("jsonschema")

REPO = Path(__file__).resolve().parents[1]
CONTRACTS = REPO / "contracts"
EXAMPLES = CONTRACTS / "examples"


def _load_io():
    spec = importlib.util.spec_from_file_location("monogenic_contract_io", CONTRACTS / "contract_io.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


cio = _load_io()
INDEX = json.loads((CONTRACTS / "index.json").read_text(encoding="utf-8"))
ENTRIES = {entry["name"]: entry for entry in INDEX["contracts"]}

# PLAN.md 6.4, one name per interchange file (the VCFs and the PED share a row there), plus
# must-review, which the review of step 0.4 added for the calls of PLAN.md 7.4.
# A contract whose layout waits for tool output not yet seen on this machine is 0.9.
VERSIONS = {
    "case": "1.0",
    "phenopacket": "1.0",
    "hpo-terms": "1.0",
    "variant-calls": "0.9",
    "pedigree": "1.0",
    "qc": "0.9",
    "must-review": "0.9",
    "base-scores": "1.0",
    "candidates": "1.0",
    "gene-facts": "1.0",
    "atlas-slice": "1.0",
    "blood-expression": "1.0",
    "outliers": "0.9",
    "evidence-row": "1.0",
    "truth": "1.0",
}
EXPECTED = set(VERSIONS)
# Patches since the freeze (contracts/CHANGELOG.md). A patch changes neither what is valid nor
# what a field means, and leaves the version string of files alone. 13 December 2026: the
# writer of these five was renamed after the scope change of 6 December 2026.
PATCHES = {"variant-calls": 1, "pedigree": 1, "qc": 1, "must-review": 1, "outliers": 1}
# The twelve skill names index.json may use, typed here on 13 December 2026 from PLAN.md section 5
# (the table of skills). The list is pinned, not read from the plan: a skill renamed in the plan
# is a deliberate edit of index.json, of the schemas and of this list. NOT_SKILLS is who else
# index.json may name as a writer or reader.
PLAN_SKILLS = {
    "hpo-extractor",
    "wgs-input-checker",
    "exomiser-prioritizer",
    "literature-evidence",
    "gene-knowledge-lookup",
    "cellxgene-census-fetch",
    "phenotype-expression-matcher",
    "rna-expression-outliers",
    "rna-evidence-linker",
    "monogenic-evidence-integrator",
    "monogenic-case-orchestrator",
    "synthetic-case-builder",
}
NOT_SKILLS = {"user", "tests", "benchmark"}
TSV_CONTRACTS = sorted(name for name, entry in ENTRIES.items() if entry["format"] in ("tsv", "ped"))


def _schema(name: str) -> dict:
    return cio.load_schema(name)


def _example(name: str) -> Path:
    return CONTRACTS / ENTRIES[name]["example"]


def _errors(name: str, obj) -> list[str]:
    return cio.validate(obj, name)


# --------------------------------------------------------------------------- index


def test_index_lists_every_interchange_file():
    assert set(ENTRIES) == EXPECTED
    assert "contract_version" not in INDEX, "versions are per contract; there is no set-wide number"


def test_each_contract_has_its_own_version_and_status():
    for name, version in VERSIONS.items():
        entry = ENTRIES[name]
        assert entry["version"] == version, name
        assert entry["status"] == ("provisional" if version == "0.9" else "frozen"), name
        assert entry["patch"] == PATCHES.get(name, 0), f"{name}: a patch is recorded in index.json, in CHANGELOG.md and here"
        schema = _schema(name)
        assert schema["x-contract"] == f"{name}/{version}"
        assert schema["x-status"] == entry["status"]
        if entry["status"] == "provisional":
            assert schema["x-provisional"], f"{name} must say what it waits for"


def test_index_and_folders_agree():
    schemas = {p.name for p in (CONTRACTS / "schemas").glob("*.json")}
    assert schemas == {Path(e["schema"]).name for e in ENTRIES.values()}
    listed = {Path(e["example"]).name for e in ENTRIES.values()}
    listed |= {Path(p).name for e in ENTRIES.values() for p in e.get("extra_examples", [])}
    assert {p.name for p in EXAMPLES.iterdir()} == listed


def test_index_and_schemas_agree_on_writers_and_readers():
    for name, entry in ENTRIES.items():
        schema = _schema(name)
        assert entry["written_by"] == schema["x-written-by"], name
        assert entry["read_by"] == schema["x-read-by"], name
        assert entry["file"] == schema["x-file"], name


def test_index_names_only_the_skills_pinned_here():
    """Pins the names index.json uses against the list above. It does not read PLAN.md or the
    `skills/` folder, so it does not show that the list follows the plan; it shows that a name
    outside the list, such as a wrapper that was never merged, cannot stay in index.json
    unnoticed. Since the scope change of 6 December 2026 skill 2 is `wgs-input-checker` and
    skill 8 is `rna-expression-outliers`. The drift and chain tests find a skill's contracts
    by its name in index.json, so a name no skill has leaves that skill's copies unchecked."""
    named = {who for entry in ENTRIES.values() for who in (*entry["written_by"], *entry["read_by"])}
    assert named <= PLAN_SKILLS | NOT_SKILLS, sorted(named - PLAN_SKILLS - NOT_SKILLS)
    assert PLAN_SKILLS <= named, sorted(PLAN_SKILLS - named)
    writes = {skill: sorted(name for name, entry in ENTRIES.items() if skill in entry["written_by"]) for skill in PLAN_SKILLS}
    assert writes["wgs-input-checker"] == ["must-review", "pedigree", "qc", "variant-calls"]
    assert writes["rna-expression-outliers"] == ["outliers"]
    reads = {skill: sorted(name for name, entry in ENTRIES.items() if skill in entry["read_by"]) for skill in PLAN_SKILLS}
    assert reads["wgs-input-checker"] == [] and reads["rna-expression-outliers"] == [], "neither reads a contract file of another skill"


def test_index_pins_every_schema_and_every_rule():
    """Review 3, findings 1 and 8. The index records, for each contract, the checksum of its
    schema file, the fingerprint of what the schema accepts, and the fingerprint of the rule
    functions of contract_io.py that belong to it. Any change to a schema or to a rule is
    then a deliberate edit of the index, with a patch or a version bump beside it."""
    for name, entry in ENTRIES.items():
        assert isinstance(entry["patch"], int) and entry["patch"] >= 0, name
        assert entry["schema_sha256"] == cio.sha256_of(CONTRACTS / entry["schema"]), f"{name}: the schema file changed; record a patch or a version bump"
        assert entry["schema_fingerprint"] == cio.schema_fingerprint(_schema(name)), f"{name}: what the schema accepts changed; that is a version bump"
        assert entry["rules"] == list(cio.RULES.get(name, ())), name
        assert entry["rules_sha256"] == cio.rule_fingerprint(name), f"{name}: a rule function changed; that is a change of this contract"
    assert INDEX["shared_rules_sha256"] == cio.rule_fingerprint(None), "a shared rule changed; that is a change of every contract"
    assert cio.fingerprints()["shared_rules_sha256"] == INDEX["shared_rules_sha256"]


def _definitions() -> set[str]:
    tree = ast.parse((CONTRACTS / "contract_io.py").read_text(encoding="utf-8"))
    names = set()
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            names.add(node.name)
        elif isinstance(node, ast.Assign):
            names.update(target.id for target in node.targets if isinstance(target, ast.Name))
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            names.add(node.target.id)
    return names


def test_every_definition_of_the_reader_belongs_to_a_contract_or_to_the_shared_part():
    """Review 3, finding 1: contract_io.py holds rules that no schema can say, and nothing said
    which contract a rule belongs to. RULES names, per contract, the functions and constants
    that are part of it; SHARED_RULES the ones behind every contract (layout, variant keys,
    dates); TOOLING the ones that judge nothing. No definition is left out."""
    names = _definitions() - {"RULES", "SHARED_RULES", "TOOLING", "__all__"}
    per_contract = {name for rules in cio.RULES.values() for name in rules}
    tagged = per_contract | set(cio.SHARED_RULES) | set(cio.TOOLING)
    assert names - tagged == set(), "definitions that belong to no contract"
    assert tagged - names == set(), "names that are not defined"
    assert per_contract.isdisjoint(cio.SHARED_RULES) and per_contract.isdisjoint(cio.TOOLING) and set(cio.SHARED_RULES).isdisjoint(cio.TOOLING)
    assert set(cio.RULES) <= EXPECTED
    for name in names:
        if name.startswith("_check_"):
            assert name in cio.RULES[name[len("_check_") :].replace("_", "-")], name
    # A rule that ties an evidence row to a cited file belongs to the cited file's contract.
    assert "_outliers_support" in cio.RULES["outliers"] and "_outliers_support" not in cio.RULES["evidence-row"]
    assert "check_splice_prediction" in cio.RULES["candidates"] and "_candidates_support" in cio.RULES["candidates"]
    assert "_atlas_slice_support" in cio.RULES["atlas-slice"]
    for name in names:
        if name.startswith("_") and name.endswith("_support"):
            assert name in cio.RULES[name[1 : -len("_support")].replace("_", "-")], name
    assert "check_file_sources" in cio.RULES["evidence-row"]
    note = " ".join(_schema("evidence-row")["x-not-in-schema"])
    assert "rules of the contract" in note and not re.search(r"outliers/[0-9]", note)


def _altered_reader(tmp_path: Path, function: str):
    """A copy of contract_io.py, as a skill carries one, with one function changed."""
    source = (CONTRACTS / "contract_io.py").read_text(encoding="utf-8")
    head = re.search(rf"^def {function}\(.*?\).*?:\n", source, flags=re.M | re.S)
    assert head, function
    path = tmp_path / f"copy_of_contract_io_{function}.py"
    path.write_text(source[: head.end()] + "    changed_in_this_copy = True\n" + source[head.end() :], encoding="utf-8")
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_a_rule_change_reaches_only_the_skills_that_carry_its_contract(tmp_path):
    """Review 3, finding 1, the failure it names: step 0.5 corrects a rule of the outlier table.
    The drift test compares, per skill, the rule fingerprints of the contracts that skill
    carries. Skills 10 and 12 do not carry `outliers`, so their comparison does not change."""
    changed = _altered_reader(tmp_path, "_outliers_support")
    assert changed.rule_fingerprint("outliers") != cio.rule_fingerprint("outliers")
    integrator = ("candidates", "base-scores", "evidence-row", "must-review")
    case_builder = ("phenopacket", "hpo-terms", "pedigree", "variant-calls", "qc", "must-review", "truth")
    for name in (*integrator, *case_builder, None):
        assert changed.rule_fingerprint(name) == cio.rule_fingerprint(name), name
    for name in integrator:
        assert "monogenic-evidence-integrator" in ENTRIES[name]["read_by"]
    for name in case_builder:
        assert "synthetic-case-builder" in ENTRIES[name]["written_by"]
    shared = _altered_reader(tmp_path, "read_tsv")
    assert shared.rule_fingerprint(None) != cio.rule_fingerprint(None), "a change of the layout reaches every skill"
    assert shared.rule_fingerprint("outliers") == cio.rule_fingerprint("outliers")


def test_a_description_is_not_what_a_schema_accepts_and_everything_else_is():
    """Review 3, finding 8, and the patch rule: a corrected description or source note keeps
    the fingerprint, so a skill's copy still matches. Anything a file can be refused by does
    not. A column that happens to be called 'description' or 'title' is a column."""
    schema = _schema("outliers")
    base = cio.schema_fingerprint(schema)
    reworded = copy.deepcopy(schema)
    reworded["description"] += " Reworded."
    reworded["properties"]["padj"]["description"] = "The same, in other words."
    reworded["properties"]["padj"]["x-source"] = "somewhere else"
    reworded["x-provisional"] = "another note"
    assert cio.schema_fingerprint(reworded) == base
    for change in (
        lambda d: d["properties"]["padj_cutoff"].update(exclusiveMaximum=0.5),
        lambda d: d["properties"]["sample_role"]["enum"].append("control"),
        lambda d: d["required"].remove("tool"),
        lambda d: d["x-columns"].reverse(),
        lambda d: d.update({"x-contract": "outliers/1.0"}),
        lambda d: d["allOf"].pop(),
        lambda d: d["properties"].update(description={"type": "string"}),
        lambda d: d["properties"].update(title={"type": ["string", "null"]}),
    ):
        changed = copy.deepcopy(schema)
        change(changed)
        assert cio.schema_fingerprint(changed) != base
    tags = copy.deepcopy(_schema("evidence-row"))
    tags["x-basis-tags"]["mouse_model"]["meaning"] = "Another meaning."
    assert cio.schema_fingerprint(tags) != cio.schema_fingerprint(_schema("evidence-row")), "the meaning of a tag is part of the contract"


@pytest.mark.parametrize("name", sorted(EXPECTED))
def test_who_writes_and_who_reads_is_not_what_a_schema_accepts(name):
    """README, "What a patch is": a change that alters neither what is valid nor what a field
    means is a patch, and the fingerprint does not move. Which skill writes a file and which
    reads it decides neither: no rule reads the two lists, and index.json, not a skill's copy,
    says which contracts a skill carries. Until 13 December 2026 the lists were inside the
    fingerprint, so renaming a writer would have failed the drift test of every skill that
    carries the schema, released ones included."""
    schema = _schema(name)
    base = cio.schema_fingerprint(schema)
    assert base == ENTRIES[name]["schema_fingerprint"]
    renamed = copy.deepcopy(schema)
    renamed["x-written-by"] = ["another-writer", *schema["x-written-by"][1:]]
    renamed["x-read-by"] = [*schema["x-read-by"], "another-reader"]
    assert cio.schema_fingerprint(renamed) == base
    for key in ("x-written-by", "x-read-by"):
        dropped = copy.deepcopy(schema)
        del dropped[key]
        assert cio.schema_fingerprint(dropped) == base, key
        as_column = copy.deepcopy(schema)
        as_column.setdefault("properties", {})[key] = {"type": "string"}
        assert cio.schema_fingerprint(as_column) != base, f"a column that happens to be called {key} is a column"


# The five schema files as they stood before patch 1, at commit 6d0e7b3e of the working branch
# `monogenic` (`git show 6d0e7b3e:contracts/schemas/<name>.schema.json`, taken on 13 December
# 2026). Per contract: the version it had; the sha256 of those bytes, which is the
# `schema_sha256` index.json pinned at that commit; and `schema_fingerprint` of those bytes
# (parsed with json.loads) under the function as corrected on 13 December 2026. The values
# were computed from the pre-patch files, never from the files of this folder.
BEFORE_PATCH_1 = {
    "variant-calls": ("0.9", "f193ae023519dba5325089cbc9969e59de7ff17fa48c94efff4544b5f4ed556b", "9acd22c5663447ba1a88c754d5ea711ff81575aeaaa73ef0f4f8aee4c97dc0c4"),
    "pedigree": ("1.0", "38d6e1277a92cf078b7976aec2cbe51965a01d68c2972fefab59c9e69567aeca", "ae9808931313207deab2b1c4e33e10d08421a8538651d483d853d371bd1e8046"),
    "qc": ("0.9", "f2ccc434e897437f52726ce7b343b2b53fe5e68a56c18d9938c8474bdc98eddd", "609e59e07559a6e0c9367b56dd66ddcfbe472b080f1812e2effbe9303107a669"),
    "must-review": ("0.9", "381cf515c318f6c40c313b51563f8d950aff368ce530130334bf298bc7f4e6db", "e5ff59d45880eca1353909cbe5d218832aed1bcf8a6aeb19c23c62f5aff2e48f"),
    "outliers": ("0.9", "4c6a08cd516dd3608efb9f438d8debab21e78f5ae3c05eef79ab26360d0cc4d6", "fce8f33c4b1fddf692c565c31e125dc55bfa76926103efe85e25e528c6db7c43"),
}


@pytest.mark.parametrize("name", sorted(BEFORE_PATCH_1))
def test_the_patched_schema_accepts_what_the_file_before_the_patch_accepted(name):
    """Review of 13 December 2026, finding M1. The patch of that day renamed the writer of five
    contracts and reworded four provisional notes. That it changed nothing a schema accepts is
    shown against the files as they stood before it, whose fingerprints are pinned in
    BEFORE_PATCH_1 with their source: the file of this folder, after the patch, has the
    fingerprint the pre-patch bytes have under the same function. A test that rebuilds "the
    earlier file" from the current one would pass whatever else the patch had changed.

    The pin holds for every later patch of the same version too. A version bump moves the
    fingerprint on purpose: remove the contract's entry with the bump."""
    version, bytes_before, fingerprint_before = BEFORE_PATCH_1[name]
    entry = ENTRIES[name]
    assert entry["version"] == version == VERSIONS[name], f"{name} was bumped: remove its entry from BEFORE_PATCH_1 with the bump"
    assert entry["patch"] >= 1 and entry["schema_sha256"] != bytes_before, "the file did change, so the comparison is not of a file with itself"
    assert cio.schema_fingerprint(_schema(name)) == fingerprint_before, f"{name}: the patch changed what the schema accepts; that is a version bump"
    assert entry["schema_fingerprint"] == fingerprint_before
    assert _schema(name)["x-contract"] == f"{name}/{version}", "a patch leaves the version string alone"


def test_a_frozen_schema_carries_no_provisional_mark():
    """Review 3, finding 8: base-scores/1.0 marked one column's source provisional, so
    confirming it would have changed a frozen schema."""
    for name, version in VERSIONS.items():
        text = json.dumps(_schema(name))
        if version == "1.0":
            assert "x-provisional" not in text, name


def test_the_integrator_reads_the_candidates_too():
    """Review 2, finding 3: without candidates.tsv the integrator cannot tell a shortlisted gene
    that has no evidence rows (a truncated file) from a gene that was never shortlisted."""
    readers = {name: set(entry["read_by"]) for name, entry in ENTRIES.items()}
    integrator = "monogenic-evidence-integrator"
    assert {name for name, who in readers.items() if integrator in who} == {"candidates", "base-scores", "evidence-row", "must-review"}


@pytest.mark.parametrize("name", sorted(EXPECTED))
def test_schema_is_valid_draft_2020_12_and_versioned(name):
    schema = _schema(name)
    jsonschema.Draft202012Validator.check_schema(schema)
    assert schema["$schema"] == "https://json-schema.org/draft/2020-12/schema"
    assert schema["$id"] == f"urn:clawbio:monogenic:{name}:{VERSIONS[name]}"
    assert schema["x-format"] == ENTRIES[name]["format"]
    assert schema["title"] and schema["description"]


@pytest.mark.parametrize("name", sorted(EXPECTED))
def test_schema_is_self_contained(name):
    """A skill carries a copy of each schema (PLAN.md 5.1), so no schema may point at another file."""
    refs = re.findall(r'"\$ref":\s*"([^"]+)"', json.dumps(_schema(name)))
    assert all(ref.startswith("#/$defs/") for ref in refs), refs


def test_shared_definitions_are_identical_in_every_schema():
    seen: dict[str, tuple[str, dict]] = {}
    for name in sorted(EXPECTED):
        for key, definition in _schema(name).get("$defs", {}).items():
            if key not in cio.SHARED_DEFS:
                continue
            if key in seen:
                assert definition == seen[key][1], f"$defs/{key} differs between {seen[key][0]} and {name}"
            else:
                seen[key] = (name, definition)
    assert set(seen) == set(cio.SHARED_DEFS)


@pytest.mark.parametrize("name", TSV_CONTRACTS)
def test_tsv_schema_fixes_the_column_order(name):
    schema = _schema(name)
    columns = schema["x-columns"]
    assert columns == list(schema["properties"]), "x-columns must repeat the property order"
    assert sorted(schema["required"]) == sorted(columns), "every column is always present; missing values are empty cells"
    assert schema["additionalProperties"] is False
    assert schema["x-tsv"]["missing"] == ""


def test_a_json_reader_refuses_another_version_of_its_contract():
    for name in ("qc", "variant-calls", "gene-facts", "truth", "atlas-slice"):
        doc = _json(name)
        assert doc["contract"] == f"{name}/{VERSIONS[name]}"
        doc["contract"] = f"{name}/7.3"
        assert _errors(name, doc), name


# ------------------------------------------------------------------------ examples


@pytest.mark.parametrize("name", sorted(EXPECTED))
def test_example_validates(name):
    assert cio.validate_file(_example(name), name) == []


def _text_examples() -> list[Path]:
    return sorted(p for p in EXAMPLES.iterdir() if p.suffix != ".h5ad")


def test_examples_hold_no_absolute_or_data_path():
    for path in _text_examples():
        text = path.read_text(encoding="utf-8")
        assert "/home/" not in text and "/data/" not in text and "/mnt/" not in text, path.name


def test_evidence_example_covers_every_line_and_the_two_zero_cases():
    rows = cio.read_jsonl(_example("evidence-row"))
    schema = _schema("evidence-row")
    assert {r["line"] for r in rows} == set(schema["properties"]["line"]["enum"])
    assert any(r["assessable"] is False for r in rows), "a not-assessable row"
    assert any(r["assessable"] and r["value"] == 0 and not r["sources"] for r in rows), "an assessed, nothing-found row"
    assert any(r["value"] < 0 for r in rows), "a row against"
    for row in rows:
        if row["modality"] != "rna" and row["line"] not in schema["x-variant-level-lines"]:
            assert row["variant_keys"] == [], f"{row['evidence_id']}: gene-level evidence names no variant (README)"


def test_examples_use_only_the_reserved_identifiers():
    """The identifiers of the examples must not belong to a real gene, paper or record.

    ``index.json`` lists a reserved set. On 2026-12-06 none of them resolved: HGNC through
    https://rest.genenames.org/fetch/hgnc_id/<n> (numFound 0), PubMed, NCBI Gene, ClinVar and
    OMIM through https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi ("cannot get
    document summary"), Ensembl through https://rest.ensembl.org/lookup/id/<id> ("not found").
    The same calls returned HGNC:5, PMID 1, gene 1, ClinVar 12345, OMIM 101200 and
    ENSG00000066468, so an empty answer is not a failed query. The cell type and tissue terms
    returned 404 from https://www.ebi.ac.uk/ols4/api/ontologies/<cl|uberon>/terms?obo_id=<id>
    (CL:0000000 and UBERON:0000178 were returned), and https://doi.org/api/handles/10.0000/...
    answered "HANDLE NOT FOUND" (the DOI of PLAN.md 7.1 was returned).
    """
    reserved = INDEX["example_identifiers"]
    assert reserved["checked"] == "2026-12-06"
    for path in _text_examples():
        text = path.read_text(encoding="utf-8")
        assert set(re.findall(r"HGNC:[0-9]+", text)) <= set(reserved["hgnc"]), path.name
        assert set(re.findall(r"ENSG[0-9]+", text)) <= set(reserved["ensembl_gene"]), path.name
        assert set(re.findall(r"ENST[0-9]+", text)) <= set(reserved["ensembl_transcript"]), path.name
        assert set(re.findall(r"OMIM:[0-9]+", text)) <= set(reserved["omim"]), path.name
        assert not re.findall(r"ORPHA:[0-9]+", text), path.name
        assert set(re.findall(r"CL:[0-9]+", text)) <= set(reserved["cell_type"]), path.name
        assert set(re.findall(r"UBERON:[0-9]+", text)) <= set(reserved["tissue"]), path.name
        assert all(doi.startswith(reserved["doi_prefix"]) for doi in re.findall(r"10\.[0-9]{4,9}/[^\s\"]+", text)), path.name
    pmids, clinvar_ids = set(), set()
    for row in cio.read_jsonl(_example("evidence-row")):
        for source in row["sources"]:
            if source["type"] == "pmid":
                pmids.add(source["id"])
            if source["type"] == "clinvar":
                clinvar_ids.add(source["id"])
            if source["type"] == "doi":
                assert source["id"].startswith(reserved["doi_prefix"]), source["id"]
            assert source["type"] != "pmcid", "no reserved PMC identifier exists"
    truth = _json("truth")
    for paper in (truth["source"]["source_paper"], truth["source"]["gene_first_disease_report"]):
        assert paper["type"] == "pmid"
        pmids.add(paper["id"])
    for variant in truth["variants"]:
        clinvar_ids.add(variant["clinvar"]["variation_id"])
    base = _tsv_rows("base-scores")
    clinvar_ids |= {v for row in base for v in row["clinvar_variation_id"] if v}
    assert pmids and pmids <= set(reserved["pmid"])
    assert clinvar_ids and clinvar_ids <= set(reserved["clinvar"])
    entrez = {row["entrez_gene_id"] for row in base if row["entrez_gene_id"]}
    assert entrez and entrez <= set(reserved["ncbi_gene"])


@pytest.mark.parametrize("gene_id", ["HGNC:0005", "HGNC:05", "HGNC:0", "HGNC:", "5", "hgnc:5", "ENSG0000007316", "ENSG00000073169.4", "NCBIGene:5"])
def test_gene_id_has_one_canonical_form(gene_id):
    """HGNC:5, HGNC:05 and HGNC:0005 would be three keys for one gene (A1BG, HGNC:5)."""
    row = _row()
    row["gene_id"] = gene_id
    assert _errors("evidence-row", row), gene_id


def test_gene_id_is_an_hgnc_identifier_or_else_an_ensembl_one():
    """Exomiser 15.1.0 gave no hgncId for 5 of 249 genes of the smoke run (SELO, LST3 and three
    clone names); each had an ensemblId (geneIdentifier of pfeiffer-hiphive.jsonl, read
    2026-12-06). Such a gene is keyed by that identifier, so it can still receive evidence."""
    for gene_id in ("HGNC:3689", "ENSG00000073169"):
        row = _row()
        row["gene_id"] = gene_id
        assert _errors("evidence-row", row) == [], gene_id
        assert _errors("candidates", _mutated("candidates", gene_id=gene_id)) == []
    assert any(r["gene_id"].startswith("ENSG") for r in _tsv_rows("candidates")), "the examples show the fallback"


@pytest.mark.parametrize("pmid", ["00000001", "01", "0", "PMID 5", "12a"])
def test_pmid_has_one_canonical_form(pmid):
    row = _row("same_variant")
    assert row["sources"][0]["type"] == "pmid"
    row["sources"][0]["id"] = pmid
    assert _errors("evidence-row", row), pmid


def test_entrez_and_clinvar_identifiers_have_no_leading_zero():
    assert _errors("base-scores", _mutated("base-scores", entrez_gene_id="0000001"))
    assert _errors("base-scores", _mutated("base-scores", entrez_gene_id="2263")) == []
    row = _mutated("base-scores")
    row["clinvar_variation_id"] = ["013294"] + row["clinvar_variation_id"][1:]
    assert _errors("base-scores", row)


# ------------------------------------------------------------- evidence row (6.2)


def _rows() -> list[dict]:
    return cio.read_jsonl(_example("evidence-row"))


def _row(line: str | None = None, tag: str | None = None) -> dict:
    for row in _rows():
        if row["value"] > 0 and (line is None or row["line"] == line) and (tag is None or tag in row["basis"]):
            return copy.deepcopy(row)
    raise AssertionError(f"no positive example row for line {line}, tag {tag}")


def test_the_base_row_used_by_the_mutation_tests_is_valid():
    assert _errors("evidence-row", _row()) == []


def _set(path: str, value):
    def mutate(row):
        target = row
        keys = path.split(".")
        for key in keys[:-1]:
            target = target[int(key)] if key.isdigit() else target[key]
        last = keys[-1]
        if value is _DELETE:
            del target[last]
        else:
            target[int(last) if last.isdigit() else last] = value

    return mutate


_DELETE = object()

EVIDENCE_MUTATIONS = {
    "value above 1": _set("value", 1.01),
    "value below -1": _set("value", -1.5),
    "value as text": _set("value", "0.6"),
    "tier not in the list": _set("tier", "definitive"),
    "tier in title case": _set("tier", "Moderate"),
    "non-zero value without a tier": _set("tier", None),
    "unknown basis tag": _set("basis", ["journal_impact"]),
    "non-zero value without a basis": _set("basis", []),
    "unknown modality": _set("modality", "proteomics"),
    "unknown line": _set("line", "gene_popularity"),
    "unknown inheritance code": _set("moi", "AUTOSOMAL_DOMINANT"),
    "gene id that is a symbol": _set("gene_id", "FGFR2"),
    "gene symbol missing": _set("gene_symbol", _DELETE),
    "another version of the contract": _set("contract", "evidence-row/0.9"),
    "variant key with a chr prefix": _set("variant_keys", ["chr1-12345-A-G"]),
    "variant key at position 0": _set("variant_keys", ["1-0-A-G"]),
    "variant key in lower case": _set("variant_keys", ["1-12345-a-g"]),
    "variant key with colons": _set("variant_keys", ["1:12345:A:G"]),
    "variant key without an allele": _set("variant_keys", ["1-12345-A"]),
    "symbolic variant key without an end": _set("variant_keys", ["1-12345-N-<DEL>"]),
    "non-zero value without a source": _set("sources", []),
    "source without a quote": _set("sources.0.quote", _DELETE),
    "source with an empty quote": _set("sources.0.quote", ""),
    "source without an identifier": _set("sources.0.id", _DELETE),
    "source with an empty identifier": _set("sources.0.id", ""),
    "source without a locator": _set("sources.0.locator", _DELETE),
    "source without a retrieval date": _set("sources.0.retrieved", _DELETE),
    "source of an unknown type": _set("sources.0.type", "blog"),
    "source whose quote was not verified": _set("sources.0.verified", False),
    "source without the verified flag": _set("sources.0.verified", _DELETE),
    "retrieval date not ISO 8601": _set("sources.0.retrieved", "05/12/2026"),
    "publication date not ISO 8601": _set("sources.0.published", "Dec 2020"),
    "producer without a skill": _set("producer.skill", _DELETE),
    "producer without the model key": _set("producer.model", _DELETE),
    "producer version not semver": _set("producer.version", "v1"),
    "model without effort": _set("producer.effort", None),
    "rationale missing": _set("rationale", ""),
    "unknown extra field": _set("confidence", 0.9),
    "assessable as text": _set("assessable", "yes"),
    "evidence id missing": _set("evidence_id", _DELETE),
}


@pytest.mark.parametrize("label", sorted(EVIDENCE_MUTATIONS))
def test_evidence_row_rejects(label):
    row = _row()
    EVIDENCE_MUTATIONS[label](row)
    assert _errors("evidence-row", row), label


def test_not_assessable_must_be_zero_and_say_why():
    row = _row()
    row["assessable"] = False
    assert _errors("evidence-row", row), "assessable false with a non-zero value"
    row.update(value=0, tier=None, not_assessable_reason="Gene not expressed in whole blood.")
    assert _errors("evidence-row", row) == []
    row["not_assessable_reason"] = None
    assert _errors("evidence-row", row), "assessable false needs a reason"
    row["not_assessable_reason"] = "Gene not expressed in whole blood."
    row["value"] = -0.2
    assert _errors("evidence-row", row), "not assessable is never negative"


def test_assessable_row_cannot_carry_a_not_assessable_reason():
    row = _row()
    row["not_assessable_reason"] = "left over"
    assert _errors("evidence-row", row)


def test_assessed_and_nothing_found_is_a_valid_zero():
    row = _row()
    row.update(value=0, tier=None, basis=[], sources=[])
    assert _errors("evidence-row", row) == []


def test_line_must_belong_to_its_modality():
    row = _row("model_organism")
    row["modality"] = "rna"
    assert _errors("evidence-row", row)
    row = _row("observed_outlier")
    row["modality"] = "literature"
    assert _errors("evidence-row", row)


def test_basis_tag_must_belong_to_the_line():
    row = _row("gene_function")
    row["basis"] = ["mouse_model"]
    assert _errors("evidence-row", row)
    row = _row("model_organism")
    row["basis"] = ["splice_prediction"]
    assert _errors("evidence-row", row)


def test_similar_variant_rows_must_state_whether_clinvar_has_the_variant():
    """PLAN.md 7.3: line 2 counts only similar variants that ClinVar lacks, so the row has to say."""
    row = _row("similar_variants")
    kinds = [t for t in row["basis"] if not t.startswith("similar_variant_")]
    row["basis"] = kinds
    assert _errors("evidence-row", row), "no ClinVar status"
    row["basis"] = kinds + ["similar_variant_in_clinvar", "similar_variant_not_in_clinvar"]
    assert _errors("evidence-row", row), "both ClinVar statuses"
    row["basis"] = kinds + ["similar_variant_not_in_clinvar"]
    assert _errors("evidence-row", row) == []
    row["basis"] = ["similar_variant_not_in_clinvar"]
    assert _errors("evidence-row", row), "a status alone names no kind of evidence"


def test_a_same_variant_row_holds_one_kind_of_evidence():
    """A row that mixed the ClinVar label with a patient could not be zeroed without losing the patient."""
    row = _row("same_variant", "published_patient_same_variant")
    row["basis"] = ["published_patient_same_variant", "clinvar_assertion"]
    assert _errors("evidence-row", row)
    row["basis"] = ["published_patient_same_variant", "functional_assay_same_variant"]
    assert _errors("evidence-row", row), "a report plus functional data are two rows"


def test_the_clinvar_label_is_recorded_and_never_counted():
    """PLAN.md 7.3: 'Line 1 counts published patients and data, not the ClinVar label.' A
    variant whose ClinVar record Exomiser did not turn into PP5 or BP6 (conflicting, one star)
    must not count through the label either, so a clinvar_assertion row always has value 0."""
    rows = [r for r in _rows() if "clinvar_assertion" in r["basis"]]
    assert rows, "the example shows the label row"
    row = copy.deepcopy(rows[0])
    assert row["value"] == 0 and row["sources"] and _errors("evidence-row", row) == []
    for value, tier in ((1.0, "supporting"), (0.3, "supporting"), (-1.0, "supporting")):
        bad = {**copy.deepcopy(row), "value": value, "tier": tier}
        assert _errors("evidence-row", bad), value
    wrong_source = copy.deepcopy(row)
    wrong_source["sources"][0].update(type="pmid")
    assert _errors("evidence-row", wrong_source), "the label is cited from ClinVar"


def test_a_published_patient_needs_a_publication():
    """Review finding 2: basis published_patient_same_variant whose only source is a ClinVar
    record is the ClinVar label under another name."""
    row = _row("same_variant", "published_patient_same_variant")
    assert _errors("evidence-row", row) == []
    row["sources"] = [{**row["sources"][0], "type": "clinvar", "id": INDEX["example_identifiers"]["clinvar"][0]}]
    assert _errors("evidence-row", row)


def test_a_model_the_base_may_hold_is_not_mixed_with_one_it_cannot_hold():
    """Review finding 2: basis [mouse_model, cell_model] would be counted in full although the
    mouse model may already be in Exomiser's mouse sub-score. The parts are separate rows."""
    row = _row("model_organism", "mouse_model")
    assert _errors("evidence-row", row) == []
    for other in ("cell_model", "rescue_experiment", "other_model_organism"):
        row["basis"] = ["mouse_model", other]
        assert _errors("evidence-row", row), other
        row["basis"] = ["zebrafish_model", other]
        assert _errors("evidence-row", row), other
    row["basis"] = ["mouse_model", "zebrafish_model"]
    assert _errors("evidence-row", row), "two models are two items: each has its own sub-score in the base"
    row["basis"] = ["zebrafish_model"]
    assert _errors("evidence-row", row) == []
    row["basis"] = ["cell_model", "rescue_experiment"]
    assert _errors("evidence-row", row) == []


def test_no_outlier_is_never_evidence_for():
    """Review finding 2: basis [rna_no_outlier] with value +1 and tier strong validated."""
    row = _row("observed_outlier")
    row["basis"] = ["rna_no_outlier"]
    assert _errors("evidence-row", row)
    row["basis"] = ["rna_no_outlier", "splice_prediction"]
    assert _errors("evidence-row", row)
    row["basis"] = ["rna_no_outlier", "rna_splicing_outlier"]
    assert _errors("evidence-row", row), "an outlier and no outlier in one row"


def test_a_prediction_alone_is_never_counted():
    row = next(copy.deepcopy(r) for r in _rna_rows() if r["value"] < 0)
    row["basis"] = ["splice_prediction"]
    row["read_support"] = None
    row.update(value=1.0)
    assert _errors("evidence-row", row), "positive"
    row.update(value=-0.5)
    assert _errors("evidence-row", row), "negative"
    row.update(value=0, tier=None)
    assert _errors("evidence-row", row) == []


def test_a_splice_prediction_cites_the_candidates_line_that_holds_the_score():
    """Review 2, finding 1: the tag asserted a prediction nobody could check. A row tagged
    splice_prediction names the variant and cites its line of candidates.tsv, and that line
    carries a spliceai_score."""
    row = next(copy.deepcopy(r) for r in _rna_rows() if r["value"] < 0)
    assert cio.check_file_sources([row], _files()) == []
    no_citation = copy.deepcopy(row)
    no_citation["sources"] = [s for s in no_citation["sources"] if not s["contract"].startswith("candidates/")]
    assert _errors("evidence-row", no_citation), "no line of candidates.tsv is cited"
    no_variant = {**copy.deepcopy(row), "variant_keys": []}
    assert _errors("evidence-row", no_variant), "a prediction is about a variant"

    schema = _schema("candidates")
    lines = (EXAMPLES / "candidates.tsv").read_text(encoding="utf-8").split("\n")[2:]
    unscored = next(line for line in lines if line and cio.parse_tsv_line(line, schema)["spliceai_score"] is None and cio.parse_tsv_line(line, schema)["variant_key"])
    other = copy.deepcopy(row)
    for source in other["sources"]:
        if source["contract"].startswith("candidates/"):
            source["quote"] = unscored
    assert cio.check_file_sources([other], _files()), "the cited candidate line has no splice score, or is another variant"


def test_a_splice_prediction_meets_the_cut_off_the_row_records(tmp_path):
    """Review 3, finding 2: any non-empty score, 0.0 included, passed for 'the variant was
    predicted to disrupt splicing' (PLAN.md 7.2), and the row did not say what its producer
    required. The row records the score it compared and the cut-off; the cited line of
    candidates.tsv must meet it. The cut-off's value is the producer's default; the integrator
    reads candidates.tsv itself and can check the same rule again."""
    row = _negative()
    cutoff = row["splice_cutoff"]
    assert _schema("candidates")["properties"][cutoff["score_name"]]["x-splice-score"] is True
    line = next(c for c in _tsv_rows("candidates") if c["variant_key"] in row["variant_keys"])
    assert line[cutoff["score_name"]] >= cutoff["cutoff"] > 0
    assert cio.check_file_sources([row], _files()) == []
    assert cio.check_splice_prediction(row, _tsv_rows("candidates")) == [], "from the whole candidates file, as the integrator holds it"

    for bad in (_DELETE, None, {"score_name": cutoff["score_name"]}, {"cutoff": 0.5}, {**cutoff, "cutoff": 0}, {**cutoff, "cutoff": -0.2}, {**cutoff, "score_name": "SpliceAI score"}, [cutoff]):
        mutated = copy.deepcopy(row)
        if bad is _DELETE:
            del mutated["splice_cutoff"]
        else:
            mutated["splice_cutoff"] = bad
        assert _errors("evidence-row", mutated), bad
    untagged = _row("gene_function")
    untagged["splice_cutoff"] = cutoff
    assert _errors("evidence-row", untagged), "the cut-off belongs to a splice prediction"

    above = copy.deepcopy(row)
    above["splice_cutoff"] = {**cutoff, "cutoff": line[cutoff["score_name"]] + 0.01}
    assert cio.check_file_sources([above], _files()) and cio.check_splice_prediction(above, _tsv_rows("candidates"))
    not_a_score = copy.deepcopy(row)
    not_a_score["splice_cutoff"] = {**cutoff, "score_name": "variant_key"}
    assert _errors("evidence-row", not_a_score) == [] and cio.check_file_sources([not_a_score], _files()), "only a column the candidates table marks as a splice score"

    zero = _rewritten(tmp_path, "candidates.tsv", lambda r: {**r, "spliceai_score": 0.0} if r["spliceai_score"] is not None else r)
    recited = _recited(row, "candidates.tsv", zero, EXAMPLES / "candidates.tsv")
    assert cio.check_file_sources([recited], {**_files(), "candidates.tsv": zero}), "a score of 0.0 is not a predicted splice effect"


@settings(deadline=None, max_examples=40)
@given(st.floats(min_value=0.001, max_value=1.0))
def test_a_splice_score_below_the_recorded_cut_off_never_supports_the_tag(cutoff):
    row = _negative()
    score = next(c for c in _tsv_rows("candidates") if c["variant_key"] in row["variant_keys"])["spliceai_score"]
    row["splice_cutoff"]["cutoff"] = cutoff
    assert bool(cio.check_splice_prediction(row, _tsv_rows("candidates"))) == (score < cutoff)


def test_rna_evidence_against_needs_a_tested_gene_and_a_prediction():
    """PLAN.md 7.2: RNA counts against only when the gene is well covered in blood and the
    variant was predicted to disrupt splicing. The row says so with both tags and cites a
    line of outliers.tsv; ``check_file_sources`` reads that line."""
    rows = [r for r in _rows() if r["line"] == "observed_outlier" and r["value"] < 0]
    assert rows
    row = copy.deepcopy(rows[0])
    assert _errors("evidence-row", row) == []
    for basis in (["rna_no_outlier"], ["splice_prediction"], ["rna_splicing_outlier"], ["rna_splicing_outlier", "splice_prediction"]):
        bad = {**copy.deepcopy(row), "basis": basis}
        assert _errors("evidence-row", bad), basis
    bad = copy.deepcopy(row)
    bad["sources"] = [s for s in bad["sources"] if not s["contract"].startswith("outliers/")]
    assert bad["sources"] and _errors("evidence-row", bad), "no line of outliers.tsv is cited"
    gene_level = next(e for e in row["read_support"] if e["scope"] == "gene")
    for read_support in (
        _DELETE,
        None,
        [],
        gene_level,
        [{k: v for k, v in gene_level.items() if k != "cutoff"}],
        [{k: v for k, v in gene_level.items() if k != "scope"}],
        [{**gene_level, "cutoff": 0}],
        [{**gene_level, "cutoff": -3}],
        [{**gene_level, "scope": "exon"}],
        [{**gene_level, "scope": "junction"}],
    ):
        bad = copy.deepcopy(row)
        if read_support is _DELETE:
            del bad["read_support"]
        else:
            bad["read_support"] = read_support
        assert _errors("evidence-row", bad), f"the row must record the coverage cut-off it applied: {read_support}"
    positive = _row("gene_function")
    positive["read_support"] = row["read_support"]
    assert _errors("evidence-row", positive), "read support belongs to the RNA line"


def test_counted_rna_evidence_cites_the_outlier_table():
    row = _row("observed_outlier")
    assert any(s["type"] == "file" and s["contract"] == cio.contract_of("outliers") for s in row["sources"])
    row["sources"] = [{k: v for k, v in s.items() if k not in ("sha256", "contract")} | {"type": "url", "id": "https://example.org/x"} for s in row["sources"]]
    assert _errors("evidence-row", row)
    row = _row("observed_outlier")
    row["variant_keys"] = []
    assert _errors("evidence-row", row), "PLAN.md 7.2: the outlier fits the candidate variant's position, so the row names the variant"


def test_the_evidence_row_contract_does_not_name_a_version_or_column_of_the_outlier_table():
    """Review 2, finding 2: evidence-row/1.0 named outliers/0.9 and its column is_outlier, so
    correcting or promoting the outlier table would have changed a frozen contract."""
    text = json.dumps(_schema("evidence-row"))
    assert not re.search(r"outliers/[0-9]", text)
    for column in _schema("outliers")["x-columns"]:
        if column not in _schema("evidence-row")["properties"] and column not in _schema("evidence-row")["$defs"] and column not in ("tool", "start", "end", "contig", "strand"):
            assert not re.search(rf"\b{column}\b", text), column


def test_a_functional_assay_needs_a_publication_or_an_assay_database():
    """Review 2, finding 5: a row tagged functional_assay_same_variant whose only source is a
    ClinVar record (a submitter's comment) would count the ClinVar record on line 1 under
    another name, against PLAN.md 7.3."""
    row = _row("same_variant", "functional_assay_same_variant")
    assert _errors("evidence-row", row) == []
    clinvar = {**row["sources"][0], "type": "clinvar", "id": INDEX["example_identifiers"]["clinvar"][0]}
    assert _errors("evidence-row", {**row, "sources": [clinvar]}), "a ClinVar record alone"
    assay_db = {**row["sources"][0], "type": "database", "id": "urn:synthetic:assay:1", "database": "synthetic assay database"}
    assert _errors("evidence-row", {**row, "sources": [assay_db]}) == []
    for name in ("ClinVar", "clinvar", "CLINVAR", "NCBI ClinVar", "ClinVar (NCBI)", "the clinvar database"):
        relabelled = {**assay_db, "database": name}
        assert _errors("evidence-row", {**row, "sources": [relabelled]}), "a ClinVar record is cited as type clinvar, never as a database"


@pytest.mark.parametrize("line", ["similar_variants", "same_gene_other_patients", "model_organism", "gene_function", "celltype_match"])
def test_lines_without_a_cap_against_are_never_negative(line):
    """PLAN.md 7.2, column 'Cap against': None for literature lines 2 to 5 and for expression."""
    row = _row(line)
    row["value"] = -0.5
    assert _errors("evidence-row", row)


def test_the_same_variant_line_can_count_against():
    """PLAN.md 7.2: line 1 has a cap against (supporting), for example a functional assay that
    shows normal function."""
    row = _row("same_variant", "functional_assay_same_variant")
    row["value"] = -1.0
    assert _errors("evidence-row", row) == []


def test_a_patient_report_is_never_evidence_against():
    """Review 3: the tag means a causal report in an unrelated patient. What counts against on
    line 1 is a functional assay that shows normal function."""
    row = _row("same_variant", "published_patient_same_variant")
    row["value"] = -0.5
    assert _errors("evidence-row", row)


def test_variant_level_lines_need_a_variant_key():
    assert _schema("evidence-row")["x-variant-level-lines"] == ["same_variant", "similar_variants"]
    for line in ("same_variant", "similar_variants"):
        row = _row(line)
        row["variant_keys"] = []
        assert _errors("evidence-row", row), line
    row = _row("gene_function")
    row["variant_keys"] = []
    assert _errors("evidence-row", row) == []


def test_a_zero_row_on_a_variant_level_line_says_which_variants_were_searched():
    """Review 2, finding 4: a zero row with no variant key said 'looked, nothing found' for a
    variant nobody may have searched. A candidate with no variant cannot be searched on these
    lines at all: its row is not assessable."""
    for line in ("same_variant", "similar_variants"):
        zero = {**_row(line), "value": 0, "tier": None, "basis": [], "sources": []}
        assert _errors("evidence-row", zero) == [], line
        assert _errors("evidence-row", {**zero, "variant_keys": []}), line
        cannot = {**zero, "variant_keys": [], "assessable": False, "not_assessable_reason": "The candidate names no variant."}
        assert _errors("evidence-row", cannot) == [], line
    variants = {(r["gene_id"], r["variant_key"]) for r in _tsv_rows("candidates") if r["variant_key"]}
    gene_only = {r["gene_id"] for r in _tsv_rows("candidates") if not r["variant_key"]}
    assert gene_only, "the examples hold a candidate without a variant"
    for row in _rows():
        if row["line"] in ("same_variant", "similar_variants"):
            assert (row["gene_id"] in gene_only) == (row["assessable"] is False), row["evidence_id"]
            assert all((row["gene_id"], key) in variants for key in row["variant_keys"]), row["evidence_id"]


def test_every_basis_tag_is_documented_with_its_line():
    schema = _schema("evidence-row")
    tags = schema["x-basis-tags"]
    assert set(tags) == set(schema["$defs"]["basis_tag"]["enum"])
    lines = set(schema["properties"]["line"]["enum"])
    for tag, doc in tags.items():
        assert doc["line"] in lines and doc["meaning"] and doc["base_overlap"], tag


def test_every_basis_tag_is_usable_on_its_line_and_on_no_other():
    schema = _schema("evidence-row")
    lines = schema["properties"]["line"]["enum"]
    modality_of = {line: modality for modality, group in schema["x-lines"].items() for line in group}
    negative = next(r for r in _rna_rows() if r["value"] < 0)
    candidate_line = [s for s in negative["sources"] if s["contract"].startswith("candidates/")]
    for tag, doc in schema["x-basis-tags"].items():
        zero = {**_row(), "value": 0, "tier": None, "sources": candidate_line if tag == "splice_prediction" else [], "variant_keys": negative["variant_keys"], "basis": [tag]}
        if tag == "splice_prediction":
            zero["splice_cutoff"] = negative["splice_cutoff"]  # the tag says a cut-off was applied, at any value
        for line in lines:
            zero.update(line=line, modality=modality_of[line])
            assert (_errors("evidence-row", zero) == []) == (line == doc["line"]), (tag, line)


def test_every_tier_of_plan_7_1_and_no_other_is_accepted():
    """PLAN.md 7.1 names four tiers: supporting, moderate, strong, very strong."""
    for tier in ("supporting", "moderate", "strong", "very_strong"):
        assert _errors("evidence-row", {**_row(), "tier": tier}) == [], tier
    for tier in ("very strong", "stand_alone", "weak", ""):
        assert _errors("evidence-row", {**_row(), "tier": tier}), tier


@settings(deadline=None, max_examples=200)
@given(st.floats(allow_nan=True, allow_infinity=True) | st.just(float("nan")) | st.just(float("inf")))
def test_value_outside_minus_one_to_one_never_validates(value):
    assume(not (-1.0 <= value <= 1.0))
    row = _row()
    row["value"] = value
    assert _errors("evidence-row", row)


@settings(deadline=None, max_examples=100)
@given(st.floats(min_value=0.0, max_value=1.0, exclude_min=True))
def test_any_positive_value_inside_the_interval_validates(value):
    row = _row()
    row["value"] = value
    assert _errors("evidence-row", row) == []


def test_jsonl_reader_refuses_nan_infinity_broken_lines_and_duplicate_ids(tmp_path):
    row = _row()
    path = tmp_path / "evidence.jsonl"
    text = json.dumps({**row, "value": "__VALUE__"})
    for token in ("NaN", "Infinity", "-Infinity"):
        path.write_text(text.replace('"__VALUE__"', token) + "\n", encoding="utf-8")
        with pytest.raises(cio.ContractError):
            cio.read_jsonl(path)
    path.write_text(text.replace('"__VALUE__"', "0.5") + "\n" + "{not json}\n", encoding="utf-8")
    with pytest.raises(cio.ContractError):
        cio.read_jsonl(path)
    path.write_text(json.dumps(row) + "\n\n" + json.dumps(row) + "\n", encoding="utf-8")
    with pytest.raises(cio.ContractError):
        cio.read_jsonl(path)
    path.write_text(json.dumps(row) + "\n" + json.dumps(row) + "\n", encoding="utf-8")
    assert any("evidence_id" in e for e in cio.validate_file(path, "evidence-row"))


def test_a_json_key_given_twice_is_refused(tmp_path):
    """Python's json keeps the last of two equal keys, so '"value": 1, "value": 0' would hide one."""
    row = _row()
    line = json.dumps(row)
    doubled = line[:-1] + ', "value": 0}'
    path = tmp_path / "evidence.jsonl"
    path.write_text(doubled + "\n", encoding="utf-8")
    with pytest.raises(cio.ContractError):
        cio.read_jsonl(path)
    document = tmp_path / "qc.json"
    document.write_text('{"contract": "qc/0.9", "contract": "qc/0.9"}', encoding="utf-8")
    with pytest.raises(cio.ContractError):
        cio.read_document(document)
    yaml_file = tmp_path / "case.yaml"
    yaml_file.write_text("case_id: A\ncase_id: B\n", encoding="utf-8")
    with pytest.raises(cio.ContractError):
        cio.read_document(yaml_file)


@settings(deadline=None, max_examples=60)
@given(st.text(st.sampled_from(list("ab \u2028\u2029\u0085\x0b\x0c\x1c\"\\\n\t\u00e9")), min_size=1, max_size=10))
def test_jsonl_round_trips_any_quote(tmp_path_factory, quote):
    """A quote may hold U+2028 and other characters that ``str.splitlines`` treats as line
    ends; a JSON line ends at a line feed and nowhere else."""
    row = _row()
    row["sources"][0]["quote"] = quote
    path = tmp_path_factory.mktemp("jsonl") / "evidence.jsonl"
    cio.write_jsonl([row, row | {"evidence_id": "second"}], path)
    assert path.read_bytes().count(b"\n") == 2
    assert cio.read_jsonl(path) == [row, row | {"evidence_id": "second"}]


def test_jsonl_writer_refuses_non_finite_numbers(tmp_path):
    with pytest.raises(cio.ContractError):
        cio.write_jsonl([{**_row(), "value": float("nan")}], tmp_path / "e.jsonl")


def test_validation_does_not_depend_on_row_order(tmp_path):
    rows = _rows()
    path = tmp_path / "evidence.jsonl"
    cio.write_jsonl(list(reversed(rows)), path)
    assert cio.validate_file(path, "evidence-row") == []


# ------------------------------------------------------ file sources (review 1, 12)


def _files() -> dict[str, Path]:
    return {name: EXAMPLES / name for name in ("outliers.tsv", "blood_expression.tsv", "candidates.tsv", "atlas_slice.json", "synthetic_rna_tissue_consensus.tsv")}


def _rna_rows() -> list[dict]:
    return [r for r in _rows() if r["modality"] == "rna"]


def test_file_sources_of_the_examples_are_lines_of_the_example_files():
    rows = _rows()
    cited = [s for r in rows for s in r["sources"] if s["type"] in ("file", "public_table")]
    assert {s["id"] for s in cited} == set(_files()), "the examples cite all five files"
    assert cio.check_file_sources(rows, _files()) == []


def test_a_file_source_names_a_file_without_any_folder():
    row = _row("observed_outlier")
    for bad in ("/data/runs/CASE001/outliers.tsv", "runs/outliers.tsv", "C:\\runs\\outliers.tsv", "../outliers.tsv"):
        mutated = copy.deepcopy(row)
        mutated["sources"][0]["id"] = bad
        assert _errors("evidence-row", mutated), bad
    for missing in ("sha256", "contract"):
        mutated = copy.deepcopy(row)
        del mutated["sources"][0][missing]
        assert _errors("evidence-row", mutated), missing


def test_file_sources_are_checked_against_the_file(tmp_path):
    rows = _rna_rows()
    positive = next(r for r in rows if r["value"] > 0)

    changed = tmp_path / "outliers.tsv"
    changed.write_text((EXAMPLES / "outliers.tsv").read_text(encoding="utf-8") + "\n", encoding="utf-8")
    assert cio.check_file_sources([positive], {**_files(), "outliers.tsv": changed}), "another file than the one cited"

    invented = copy.deepcopy(positive)
    invented["sources"][0]["quote"] = invented["sources"][0]["quote"].replace("\ttrue\t", "\tfalse\t")
    assert cio.check_file_sources([invented], _files()), "the quote is not a line of the file"

    assert cio.check_file_sources([positive], {"candidates.tsv": EXAMPLES / "candidates.tsv"}), "the cited file was not given"


def _outlier_line(**wanted) -> str:
    schema = _schema("outliers")
    for line in (EXAMPLES / "outliers.tsv").read_text(encoding="utf-8").split("\n")[2:]:
        if line and all(cio.parse_tsv_line(line, schema)[k] == v for k, v in wanted.items()):
            return line
    raise AssertionError(f"no example outlier row with {wanted}")


def _cite(row: dict, line: str) -> dict:
    """The row, with every cited line of the outlier table replaced by ``line``."""
    row = copy.deepcopy(row)
    kept, done = [], False
    for source in row["sources"]:
        if source["type"] == "file" and source["contract"].startswith("outliers/"):
            if not done:
                kept.append({**source, "quote": line})
                done = True
        else:
            kept.append(source)
    row["sources"] = kept
    return row


def _negative() -> dict:
    return copy.deepcopy(next(r for r in _rna_rows() if r["value"] < 0))


def _outlier_gene(row: dict) -> str:
    """The identifier the outlier table uses for the evidence row's gene."""
    for line in (s["quote"] for s in row["sources"] if s["contract"].startswith("outliers/")):
        return cio.parse_tsv_line(line, _schema("outliers"))["gene_id"]
    raise AssertionError("the row cites no outlier line")


def test_evidence_against_needs_a_tested_not_called_row_of_the_proband():
    """Review 1, finding 1: a gene missing from outliers.tsv, or a missing proband sample, must
    not become evidence against a variant."""
    negative = _negative()
    gene = _outlier_gene(negative)
    assert cio.check_file_sources([negative], _files()) == []
    assert _outlier_line(gene_id=gene, sample_role="proband", is_outlier=False, outlier_type="splicing"), "the example holds the tested row"

    called = _cite(negative, _outlier_line(sample_role="proband", is_outlier=True, outlier_type="splicing"))
    assert cio.check_file_sources([called], _files()), "the cited row is a called outlier, or another gene"

    another = _outlier_gene(next(r for r in _rna_rows() if r["value"] > 0))
    assert another != gene
    others = [g for g in {r["gene_id"] for r in _tsv_rows("outliers") if r["gene_mapped"]} if g not in (gene, another)]
    other_gene = _cite(negative, _outlier_line(gene_id=sorted(others)[0], sample_role="proband", is_outlier=False, outlier_type="splicing"))
    assert cio.check_file_sources([other_gene], _files()), "the cited row is about another gene"

    relative = _cite(negative, _outlier_line(sample_role="relative"))
    assert cio.check_file_sources([relative], _files()), "the cited row is not the proband's"


def test_evidence_against_needs_a_splicing_test():
    """Review 2, finding 1. PLAN.md 7.2 allows RNA evidence against 'only if the gene is well
    covered in blood and the variant was predicted to disrupt splicing'. A DROP run without the
    splicing module, or a gene FRASER filtered out, leaves only an expression or an allelic row
    with nothing called; neither says that splicing was tested."""
    negative = _negative()
    gene = _outlier_gene(negative)
    for kind in ("expression", "allelic"):
        line = _outlier_line(gene_id=gene, sample_role="proband", is_outlier=False, outlier_type=kind)
        assert cio.check_file_sources([_cite(negative, line)], _files()), f"a not-called {kind} row is not a splicing test"
    splicing = _outlier_line(gene_id=gene, sample_role="proband", is_outlier=False, outlier_type="splicing")
    assert cio.check_file_sources([_cite(negative, splicing)], _files()) == []


def _splicing_line(row: dict) -> dict:
    """The cited splicing line of the outlier table behind an RNA row."""
    for source in row["sources"]:
        if source["contract"].startswith("outliers/"):
            line = cio.parse_tsv_line(source["quote"], _schema("outliers"))
            if line["outlier_type"] == "splicing":
                return line
    raise AssertionError("the row cites no splicing line")


def _with_support(row: dict, entries: list[dict]) -> dict:
    return {**copy.deepcopy(row), "read_support": entries}


def test_evidence_against_needs_gene_level_read_support_at_the_recorded_cut_off():
    """Review 2, finding 1, and review 3, finding 2. 'Well covered in blood' (PLAN.md 7.2) is a
    statement about the gene. The outlier table marks each read-support column with its scope,
    the row records every statistic it compared with its scope and cut-off, and the cited line
    must meet all of them, at least one of them at gene level. The cut-offs are defaults of
    rna-evidence-linker; no contract holds their values."""
    negative = _negative()
    scopes = {column: prop["x-read-support"] for column, prop in _schema("outliers")["properties"].items() if "x-read-support" in prop}
    assert set(scopes.values()) == {"gene", "junction"}
    gene_level = next(e for e in negative["read_support"] if e["scope"] == "gene")
    assert scopes[gene_level["statistic"]] == "gene"
    line = _splicing_line(negative)
    assert line[gene_level["statistic"]] >= gene_level["cutoff"]
    junction_column = sorted(column for column, scope in scopes.items() if scope == "junction")[-1]
    on_the_junction = {"statistic": junction_column, "scope": "junction", "cutoff": 1}
    assert line[junction_column] >= 1

    low = _with_support(negative, [{**gene_level, "cutoff": line[gene_level["statistic"]] + 1}])
    assert cio.check_file_sources([low], _files()), "the gene has fewer reads than the cut-off the row states"
    junction_only = _with_support(negative, [on_the_junction])
    assert _errors("evidence-row", junction_only), "reads on one junction never suffice"
    assert cio.check_file_sources([junction_only], _files())
    mislabelled = _with_support(negative, [{**on_the_junction, "scope": "gene"}])
    assert _errors("evidence-row", mislabelled) == []
    assert cio.check_file_sources([mislabelled], _files()), "a junction column recorded as gene-level"
    both = _with_support(negative, [gene_level, on_the_junction])
    assert _errors("evidence-row", both) == [] and cio.check_file_sources([both], _files()) == []
    junction_fails = _with_support(negative, [gene_level, {**on_the_junction, "cutoff": line[junction_column] + 1}])
    assert cio.check_file_sources([junction_fails], _files()), "every cut-off the row records must be met"
    for statistic in ("start", "no_such_column", "raw_counts"):
        other = _with_support(negative, [{**gene_level, "statistic": statistic}])
        assert cio.check_file_sources([other], _files()), f"{statistic} is not gene-level read support of a splicing test"


@settings(deadline=None, max_examples=40)
@given(st.integers(min_value=1, max_value=10**6))
def test_read_support_below_the_cut_off_never_supports_evidence_against(cutoff):
    negative = _negative()
    gene_level = next(e for e in negative["read_support"] if e["scope"] == "gene")
    line = _splicing_line(negative)
    row = _with_support(negative, [{**gene_level, "cutoff": cutoff}])
    assert bool(cio.check_file_sources([row], _files())) == (line[gene_level["statistic"]] < cutoff)


def test_reads_on_the_reported_junction_do_not_show_that_the_gene_is_covered(tmp_path):
    """Known answer from real rows, review 3, finding 2. In results_gene_all.tsv of the
    nf-core/drop 1.0.0 test-profile run on this machine, sample HG00106 has counts and
    totalCounts of 197 and 585 for U2AF1, and of 0 and 0 for NRIP1, whose OUTRIDER raw count
    is 109; 558 of the 1320 rows are 0 and 0 and still carry p-values. The FRASER vignette
    (gagneurlab/FRASER, vignettes/FRASER.Rnw, 'Interpreting the results table', read on
    6 December 2026) defines them as 'the count (k) and total count (n) of the splice junction
    or site for the sample where it is detected as aberrant'. They are one junction's reads:
    neither the gene's coverage nor coverage at the variant. With either pair, and no
    gene-level statistic on the line, the row is refused whatever cut-off it records."""
    negative = _negative()
    gene = _outlier_gene(negative)
    for counts, total in ((197, 585), (0, 0)):

        def change(r, counts=counts, total=total):
            if r["gene_id"] == gene and r["outlier_type"] == "splicing" and r["sample_role"] == "proband":
                return {**r, "junction_counts": counts, "junction_total_counts": total, "gene_split_reads": None}
            return r

        table = _rewritten(tmp_path, "outliers.tsv", change)
        assert cio.validate_file(table, "outliers") == [], "a splicing row may lack the gene-level statistic; it then supports no evidence against"
        files = {**_files(), "outliers.tsv": table}
        recited = _recited(negative, "outliers.tsv", table, EXAMPLES / "outliers.tsv")
        assert cio.check_file_sources([recited], files), (counts, total)
        for cutoff in (1, 20, 585):
            junction_only = _with_support(recited, [{"statistic": "junction_total_counts", "scope": "junction", "cutoff": cutoff}])
            assert cio.check_file_sources([junction_only], files), (counts, total, cutoff)


def test_a_called_outlier_under_another_name_of_the_gene_blocks_evidence_against(tmp_path):
    """Known answer from a real row, review 3: MAE_results_v29.tsv of the same run has a called
    row (MAE TRUE) for sample HG00096 under gene_name U2AF1L5 with other_names U2AF1, and
    FRASER's results_per_junction.tsv lists one junction under several names (hgncSymbol
    'AF127577.4;NRIP1'). The outlier table carries those names, and a called outlier of the
    proband that lists the row's gene among them blocks evidence against that gene."""
    negative = _negative()
    extra = dict(next(r for r in _tsv_rows("outliers") if r["sample_role"] == "proband" and r["is_outlier"] and r["outlier_type"] == "allelic"))
    extra.update(gene_mapped=False, gene_id=None, ensembl_gene_id=None, gene_symbol="FAKE-OTHER.9", start=12999, end=12999, variant_key="1-12999-A-G")
    for names, blocked in (([negative["gene_symbol"]], True), (["FAKE-OTHER.10", negative["gene_symbol"]], True), ([], False), (["FAKE-OTHER.10"], False)):
        path = tmp_path / "outliers.tsv"
        cio.write_tsv(_tsv_rows("outliers") + [{**extra, "other_gene_names": names}], "outliers", path)
        assert cio.validate_file(path, "outliers") == []
        recited = _recited(negative, "outliers.tsv", path, EXAMPLES / "outliers.tsv")
        errors = cio.check_file_sources([recited], {**_files(), "outliers.tsv": path})
        assert any("called" in e for e in errors) == blocked, (names, errors)
        assert bool(errors) == blocked, (names, errors)


def test_each_called_tag_of_a_positive_row_needs_its_own_cited_line():
    """Review 3: a positive row with two called tags was satisfied by one line of either kind."""
    positive = next(copy.deepcopy(r) for r in _rna_rows() if r["value"] > 0)
    gene = _outlier_gene(positive)
    allelic = _outlier_line(gene_id=gene, sample_role="proband", is_outlier=True, outlier_type="allelic")
    tags = ["rna_splicing_outlier", "rna_allelic_outlier"]
    assert _errors("evidence-row", {**positive, "basis": tags}), "each called tag records the cut-offs of its own call"
    both = {**positive, "basis": tags, "call_cutoffs": positive["call_cutoffs"] + [_call_entry("rna_allelic_outlier", cio.parse_tsv_line(allelic, _schema("outliers")))]}
    assert _errors("evidence-row", both) == []
    errors = cio.check_file_sources([both], _files())
    assert any("allelic" in e for e in errors) and not any("splicing outlier" in e for e in errors), errors
    cited = next(s for s in both["sources"] if s["contract"].startswith("outliers/"))
    both["sources"].append({**cited, "quote": allelic})
    assert cio.check_file_sources([both], _files()) == []


def test_a_reference_table_made_outside_a_case_may_be_cited_by_a_case_row(tmp_path):
    """Review 3: blood_expression.tsv is a public reference and may be shared between cases,
    with an empty case. The case check refused it. A table of the case's own samples is still
    refused when it is not that case's."""
    assert _schema("blood-expression")["x-reference-table"] is True
    assert "x-reference-table" not in _schema("outliers") and "x-reference-table" not in _schema("candidates")
    row = next(copy.deepcopy(r) for r in _rna_rows() if any(s["id"] == "blood_expression.tsv" for s in r["sources"]))
    shared = _rewritten(tmp_path, "blood_expression.tsv", lambda r: {**r, "case_id": None})
    recited = _recited(row, "blood_expression.tsv", shared, EXAMPLES / "blood_expression.tsv")
    assert cio.check_file_sources([recited], {**_files(), "blood_expression.tsv": shared}) == []
    another = _rewritten(tmp_path, "blood_expression.tsv", lambda r: {**r, "case_id": "CASE002"})
    recited = _recited(row, "blood_expression.tsv", another, EXAMPLES / "blood_expression.tsv")
    assert cio.check_file_sources([recited], {**_files(), "blood_expression.tsv": another}), "another case's table"
    positive = next(copy.deepcopy(r) for r in _rna_rows() if r["value"] > 0)
    caseless = _rewritten(tmp_path, "outliers.tsv", lambda r: {**r, "case_id": None})
    recited = _recited(positive, "outliers.tsv", caseless, EXAMPLES / "outliers.tsv")
    assert cio.check_file_sources([recited], {**_files(), "outliers.tsv": caseless}), "an outlier table says whose samples it holds"


def _rewritten(tmp_path: Path, name: str, change) -> Path:
    """A copy of an example table with ``change`` applied to every row."""
    contract = {"outliers.tsv": "outliers", "candidates.tsv": "candidates", "blood_expression.tsv": "blood-expression"}[name]
    rows = [change(dict(r)) for r in cio.read_tsv(EXAMPLES / name, contract)]
    path = tmp_path / name
    cio.write_tsv(rows, contract, path)
    return path


def _recited(row: dict, name: str, path: Path, old_path: Path) -> dict:
    """The row, citing the same line numbers of ``path`` instead of the example file."""
    old = old_path.read_text(encoding="utf-8").split("\n")
    new = path.read_text(encoding="utf-8").split("\n")
    row = copy.deepcopy(row)
    for source in row["sources"]:
        if source["type"] == "file" and source["id"] == name:
            source.update(quote=new[old.index(source["quote"])], sha256=cio.sha256_of(path))
    return row


def test_a_cited_line_of_another_case_or_build_supports_nothing(tmp_path):
    """Review 2, finding 11: another case's outlier table (its proband) could support this
    case's row."""
    for row in (_negative(), next(copy.deepcopy(r) for r in _rna_rows() if r["value"] > 0)):
        for change, what in ((lambda r: {**r, "case_id": "CASE002"}, "case"), (lambda r: {**r, "genome_build": "GRCh37"}, "build")):
            other = _rewritten(tmp_path, "outliers.tsv", change)
            recited = _recited(row, "outliers.tsv", other, EXAMPLES / "outliers.tsv")
            errors = cio.check_file_sources([recited], {**_files(), "outliers.tsv": other})
            assert any(what in e for e in errors), (what, errors)


def test_a_symbol_only_row_never_supports_evidence_against(tmp_path):
    """Review 2, findings 2 and 11: FRASER names genes by symbol only. A row the writer could
    not map to an identifier is marked, and it supports no evidence against: under another
    symbol the same gene may have a called outlier."""
    rows = _tsv_rows("outliers")
    unmapped = [r for r in rows if not r["gene_mapped"]]
    assert unmapped and all(r["gene_id"] is None and r["gene_symbol"] for r in unmapped), "the example shows a symbol-only row"
    assert _errors("outliers", {**unmapped[0], "gene_mapped": True}), "mapped needs an identifier"
    mapped = next(r for r in rows if r["gene_mapped"])
    assert _errors("outliers", {**mapped, "gene_mapped": False}), "an identifier is never 'unmapped'"
    assert _errors("outliers", {**unmapped[0], "gene_symbol": None}), "a row names its gene somehow"

    negative = _negative()
    gene = _outlier_gene(negative)

    def unmap(r):
        return {**r, "gene_mapped": False, "gene_id": None, "ensembl_gene_id": None, "gene_symbol": negative["gene_symbol"]} if r["gene_id"] == gene else r

    symbols_only = _rewritten(tmp_path, "outliers.tsv", unmap)
    recited = _recited(negative, "outliers.tsv", symbols_only, EXAMPLES / "outliers.tsv")
    assert cio.check_file_sources([recited], {**_files(), "outliers.tsv": symbols_only}), "matched by symbol only"


def test_a_called_outlier_under_the_symbol_blocks_evidence_against(tmp_path):
    negative = _negative()
    extra = dict(next(r for r in _tsv_rows("outliers") if r["sample_role"] == "proband" and r["is_outlier"] and r["outlier_type"] == "splicing"))
    extra.update(gene_mapped=False, gene_id=None, ensembl_gene_id=None, gene_symbol=negative["gene_symbol"], start=extra["start"] + 5000, end=extra["end"] + 5000)
    path = tmp_path / "outliers.tsv"
    cio.write_tsv(_tsv_rows("outliers") + [extra], "outliers", path)
    assert cio.validate_file(path, "outliers") == []
    recited = _recited(negative, "outliers.tsv", path, EXAMPLES / "outliers.tsv")
    errors = cio.check_file_sources([recited], {**_files(), "outliers.tsv": path})
    assert any("called" in e for e in errors), errors


def test_a_header_only_outlier_table_supports_no_rna_evidence(tmp_path):
    """Review finding 1: a header-only outliers.tsv is a valid file. It says nothing was
    tested, so no row can cite it and no RNA row with a non-zero value can exist."""
    empty = tmp_path / "outliers.tsv"
    empty.write_text("\n".join((EXAMPLES / "outliers.tsv").read_text(encoding="utf-8").split("\n")[:2]) + "\n", encoding="utf-8")
    assert cio.validate_file(empty, "outliers") == []
    for row in _rna_rows():
        if row["value"] != 0:
            assert cio.check_file_sources([row], {**_files(), "outliers.tsv": empty}), row["evidence_id"]


def test_evidence_for_needs_a_called_outlier_of_the_proband_of_the_stated_kind():
    """Review finding 12: DROP's tables hold every sample of the cohort; a control's or a
    relative's outlier must not become evidence for the proband's variant."""
    positive = next(r for r in _rna_rows() if r["value"] > 0)
    assert positive["basis"] == ["rna_splicing_outlier"]
    assert cio.check_file_sources([positive], _files()) == []
    relative = _cite(positive, _outlier_line(sample_role="relative", is_outlier=True))
    assert cio.check_file_sources([relative], _files())
    gene = _outlier_gene(positive)
    not_called = _cite(positive, _outlier_line(gene_id=gene, sample_role="proband", is_outlier=False))
    assert cio.check_file_sources([not_called], _files())
    other_kind = _cite(positive, _outlier_line(gene_id=gene, sample_role="proband", is_outlier=True, outlier_type="allelic"))
    assert cio.check_file_sources([other_kind], _files()), "a splicing tag citing an allelic row"


def test_the_outlier_table_may_key_a_gene_by_its_ensembl_identifier():
    """DROP reports Ensembl gene identifiers (OUTRIDER geneID) or symbols, never HGNC ones. An
    evidence row keyed by HGNC is matched through the candidate's line, which holds both."""
    negative = _negative()
    assert negative["gene_id"].startswith("HGNC:") and _outlier_gene(negative).startswith("ENSG")
    without = copy.deepcopy(negative)
    without["sources"] = [s for s in without["sources"] if not s["contract"].startswith("candidates/")]
    assert cio.check_file_sources([without], _files()), "nothing ties the two identifiers together"


def test_a_json_contract_file_is_cited_by_pointer(tmp_path):
    """Review 2, finding 12: a file source could only quote a line of a TSV file. A JSON
    contract file is cited by its checksum and a JSON pointer (RFC 6901); the quote is the
    value at the pointer, serialised by ``canonical_json``."""
    row = next(copy.deepcopy(r) for r in _rows() if r["line"] == "celltype_match" and r["value"] > 0)
    pointed = [s for s in row["sources"] if s.get("pointer") is not None]
    assert pointed and all(s["id"] == "atlas_slice.json" and s["contract"] == cio.contract_of("atlas-slice") for s in pointed)
    manifest = _json("atlas-slice")
    assert any(s["pointer"] == "/file" and json.loads(s["quote"]) == manifest["file"] for s in pointed), "the slice file itself is pinned by its checksum"
    assert cio.check_file_sources([row], _files()) == []
    assert cio.canonical_json({"b": 1, "a": [1.5, None, "é"]}) == '{"a":[1.5,null,"é"],"b":1}'

    index = row["sources"].index(pointed[0])
    for change in ({"pointer": "/no/such/key"}, {"pointer": "/cell_counts/99"}, {"quote": '{"n_cells":7}'}, {"sha256": "0" * 64}, {"contract": "gene-facts/1.0"}):
        bad = copy.deepcopy(row)
        bad["sources"][index].update(change)
        assert cio.check_file_sources([bad], _files()), change
    for pointer in ("cell_counts/0", "/a~2b", "#/cell_counts"):
        bad = copy.deepcopy(row)
        bad["sources"][index]["pointer"] = pointer
        assert _errors("evidence-row", bad), pointer
    no_slice = copy.deepcopy(row)
    no_slice["sources"] = [s for s in no_slice["sources"] if s.get("pointer") is None]
    assert no_slice["sources"] and _errors("evidence-row", no_slice), "a counted cell-type row cites the slice it was measured in"


def test_an_expression_row_pins_the_slice_whichever_tag_it_carries():
    """Review 3: `anatomy_expression` had no citation rule, so choosing that tag avoided the
    slice; and any value of the manifest satisfied the rule for `celltype_expression`. Both
    tags need the manifest, and the cited value must be the one that pins the slice file by
    its checksum."""
    cell_type = next(copy.deepcopy(r) for r in _rows() if r["line"] == "celltype_match" and r["value"] > 0)
    for tag in ("celltype_expression", "anatomy_expression"):
        row = {**copy.deepcopy(cell_type), "basis": [tag]}
        assert _errors("evidence-row", row) == [] and cio.check_file_sources([row], _files()) == [], tag
        no_slice = copy.deepcopy(row)
        no_slice["sources"] = [s for s in no_slice["sources"] if s.get("pointer") is None]
        assert _errors("evidence-row", no_slice), tag
        not_the_file = copy.deepcopy(row)
        not_the_file["sources"] = [s for s in not_the_file["sources"] if s.get("pointer") != "/file"]
        assert any(s.get("pointer") for s in not_the_file["sources"]) and _errors("evidence-row", not_the_file) == []
        assert cio.check_file_sources([not_the_file], _files()), f"{tag}: a cell count does not say which slice file was measured"


# ----------------------------------------------- joins and gaps (review 9 and 14)


def _base_rows() -> list[dict]:
    return _tsv_rows("base-scores")


def _joined(evidence_row: dict, base_rows: list[dict] | None = None) -> dict:
    return cio.join_evidence_to_base([evidence_row], _base_rows() if base_rows is None else base_rows)[0]


def test_every_example_evidence_row_joins_a_base_row():
    joins = cio.join_evidence_to_base(_rows(), _base_rows())
    assert len(joins) == len(_rows())
    statuses = {j["status"] for j in joins}
    assert statuses == {"joined", "no_base_row_for_gene"}, "the gene-only candidate has no base row"
    for join in joins:
        assert (join["status"] == "joined") == bool(join["base_rows"])


def test_an_empty_case_id_and_a_missing_one_are_the_same():
    """Review finding 9: a TSV cell cannot hold "" and a JSON row used to; an equality join failed."""
    assert cio.case_key("") is None and cio.case_key(None) is None and cio.case_key("CASE001") == "CASE001"
    row = _row()
    base = [dict(r, case_id=None) for r in _base_rows()]
    for case_id in ("", None):
        assert _errors("evidence-row", {**row, "case_id": case_id}) == []
        assert _joined({**row, "case_id": case_id}, base)["status"] == "joined"
    assert _joined(row, base)["status"] == "other_case"


def test_join_rules_for_inheritance_modes():
    row = _row("gene_function")
    base = [r for r in _base_rows() if r["gene_id"] == row["gene_id"]]
    assert {r["moi"] for r in base} == {row["moi"]} == {"AD"}
    assert _joined({**row, "moi": "ANY"}, base)["status"] == "joined", "evidence for any mode joins every mode"
    assert _joined(row, [dict(r, moi="ANY") for r in base])["status"] == "joined", "a base scored without modes takes evidence of any mode"
    assert _joined({**row, "moi": "AR"}, base)["status"] == "no_base_row_for_mode"
    two_modes = base + [dict(base[0], moi="AR", rank=9)]
    assert len(_joined({**row, "moi": "ANY"}, two_modes)["base_rows"]) == 2


def test_join_rules_for_variants():
    row = _row("same_variant")
    joined = _joined(row)
    assert joined["status"] == "joined" and joined["variant_keys"] == row["variant_keys"]
    stranger = {**row, "variant_keys": ["1-999-A-G"]}
    assert _joined(stranger)["status"] == "variant_not_in_base_row", "the base row does not rest on that variant"
    mixed = {**row, "variant_keys": row["variant_keys"] + ["1-999-A-G"]}
    assert _joined(mixed)["variant_keys"] == row["variant_keys"], "only shared variants are joined"
    gene_level = _row("gene_function")
    assert gene_level["variant_keys"] == [] and _joined(gene_level)["status"] == "joined"


def test_join_refuses_to_mix_genome_builds():
    row = _row()
    with pytest.raises(cio.ContractError):
        cio.join_evidence_to_base([{**row, "genome_build": "GRCh37"}], _base_rows())
    assert _joined({k: v for k, v in row.items() if k != "genome_build"})["status"] == "joined", "no build means GRCh38"
    hg19 = [dict(r, genome_build="GRCh37") for r in _base_rows()]
    with pytest.raises(cio.ContractError):
        cio.join_evidence_to_base([row], hg19)
    assert cio.join_evidence_to_base([{**row, "genome_build": "GRCh37"}], hg19)[0]["status"] == "joined"


def test_one_file_holds_one_genome_build(tmp_path):
    rows = _tsv_rows("candidates")
    rows[0] = dict(rows[0], genome_build="GRCh37")
    assert any("build" in e for e in _tsv_file_errors("candidates", rows, tmp_path))
    evidence = _rows()
    evidence[0] = dict(evidence[0], genome_build="GRCh37")
    assert any("build" in e for e in cio.validate_rows(evidence, "evidence-row")), "a row without a build is GRCh38"


def test_the_examples_have_a_row_for_every_candidate_and_line():
    """Review finding 14: with optional zero rows the integrator cannot tell 'examined, nothing
    found' from 'never examined' or from a truncated file. Producers write a row per candidate
    and line; this helper lists the gaps."""
    candidates, evidence = _tsv_rows("candidates"), _rows()
    lines = _schema("evidence-row")["properties"]["line"]["enum"]
    assert cio.missing_evidence(candidates, evidence, lines) == []
    kept = [r for r in evidence if not (r["gene_symbol"] == "FAKE2" and r["line"] == "gene_function")]
    gaps = cio.missing_evidence(candidates, kept, lines)
    assert len(gaps) == 1 and gaps[0]["line"] == "gene_function" and gaps[0]["gene_symbol"] == "FAKE2"
    assert cio.missing_evidence(candidates, evidence[: len(evidence) // 2], lines), "a truncated file shows as gaps"
    assert cio.missing_evidence(candidates, [], ["celltype_match"])
    assert all(set(gap) == {"case_id", "gene_id", "gene_symbol", "moi", "line", "variant_key"} for gap in cio.missing_evidence(candidates, [], lines))


def test_a_gap_is_reported_per_variant_on_the_variant_level_lines():
    """Review 2, finding 4: an AR gene has two candidate variants; the producer searched one."""
    candidates, evidence = _tsv_rows("candidates"), _rows()
    two = [r for r in candidates if r["gene_symbol"] == "FAKE2"]
    assert len(two) == 2
    searched, skipped = two[0]["variant_key"], two[1]["variant_key"]
    partial = [dict(r, variant_keys=[searched]) if r["gene_symbol"] == "FAKE2" and r["line"] == "same_variant" else r for r in evidence]
    gaps = cio.missing_evidence(candidates, partial, ["same_variant", "gene_function"])
    assert gaps == [{"case_id": "CASE001", "gene_id": two[0]["gene_id"], "gene_symbol": "FAKE2", "moi": "AR", "line": "same_variant", "variant_key": skipped}]
    gene_only = next(r for r in candidates if not r["variant_key"])
    without = [r for r in evidence if not (r["gene_id"] == gene_only["gene_id"] and r["line"] == "same_variant")]
    gaps = cio.missing_evidence(candidates, without, ["same_variant"])
    assert [(g["gene_id"], g["variant_key"]) for g in gaps] == [(gene_only["gene_id"], None)]


def test_missing_evidence_does_not_depend_on_row_order():
    candidates, evidence = _tsv_rows("candidates"), _rows()[::3]
    lines = _schema("evidence-row")["properties"]["line"]["enum"]
    key = lambda g: json.dumps(g, sort_keys=True)  # noqa: E731
    assert sorted(cio.missing_evidence(candidates, evidence, lines), key=key) == sorted(cio.missing_evidence(candidates[::-1], evidence[::-1], lines), key=key)


def test_an_older_report_counts_when_the_base_took_nothing_from_human_data():
    """Review 3, finding 7, known answers worked by hand for the integrator's first gate
    (README, 'Decisions for the integrator's first gate'). PLAN.md 7.3: line 3 counts 'only
    reports that Exomiser's data release lacks'. A report older than the release is in the
    base only if the base took human data for the gene: human_pheno_score above 0, or a
    disease in disease_ids.

    FAKE3 in the examples: one family reported in 2019, phenotype data dated 2025-12-01,
    human_pheno_score 0, no disease. The report is older than the release and the base holds
    nothing human for the gene, so the row counts. FAKE1: a report of 2019-06, human score
    above 0 and a disease, so the row is zeroed as already in the base."""
    base_rows = {r["gene_symbol"]: r for r in _base_rows()}
    line_3 = {r["gene_symbol"]: r for r in _rows() if r["line"] == "same_gene_other_patients" and r["value"] > 0}
    expected = {"FAKE3": True, "FAKE1": False}
    assert set(line_3) == set(expected)
    for symbol, counts in expected.items():
        row, base = line_3[symbol], base_rows[symbol]
        published = [s["published"] for s in row["sources"]]
        assert all(p.startswith("2019") for p in published)
        newer = all(cio.certainly_before(base["phenotype_data_date"], p) for p in published)
        assert newer is False, "the report is older than the data release"
        assert (newer or not cio.base_took_human_data(base)) is counts, symbol
    fake3 = base_rows["FAKE3"]
    assert fake3["human_pheno_score"] == 0 and fake3["disease_ids"] == []
    assert cio.base_took_human_data({**fake3, "human_pheno_score": 0.01}) is True
    assert cio.base_took_human_data({**fake3, "disease_ids": [INDEX["example_identifiers"]["omim"][0]]}) is True, "a disease without a phenotype match is still human data in the base"
    assert cio.base_took_human_data({**fake3, "human_pheno_score": None}) is False


# ------------------------------------------------------------------ reduced dates


def test_a_reduced_date_is_its_first_day_or_its_last_depending_on_the_question():
    """Review 2, finding 6. Known answer: the Gregorian calendar. A source dated "2019" may be
    from any day of 2019, so it is not shown to be earlier than a cut-off of "2019-06", and not
    shown to be later either."""
    assert cio.date_floor("2019") == datetime.date(2019, 1, 1) and cio.date_ceiling("2019") == datetime.date(2019, 12, 31)
    assert cio.date_floor("2019-06") == datetime.date(2019, 6, 1) and cio.date_ceiling("2019-06") == datetime.date(2019, 6, 30)
    assert cio.date_ceiling("2020-02") == datetime.date(2020, 2, 29) and cio.date_ceiling("2019-02") == datetime.date(2019, 2, 28)
    assert cio.date_floor("2019-06-17") == cio.date_ceiling("2019-06-17") == datetime.date(2019, 6, 17)
    assert not cio.certainly_before("2019", "2019-06"), "the source may be from late 2019: the benchmark must not keep it as earlier literature"
    assert not cio.certainly_before("2019-06", "2019")
    assert cio.certainly_before("2019-05", "2019-06") and cio.certainly_before("2018", "2019-06")
    assert cio.certainly_before("2025-12-01", "2026") and not cio.certainly_before("2025-12-01", "2025"), "a source dated only 2025 is not shown to be newer than a release of 1 December 2025"
    for bad in ("2019-13", "2019-02-30", "19", "", None, "2019-6"):
        with pytest.raises(cio.ContractError):
            cio.date_floor(bad)
        with pytest.raises(cio.ContractError):
            cio.date_ceiling(bad)


_REDUCED = st.dates(min_value=datetime.date(1900, 1, 1), max_value=datetime.date(2100, 12, 31)).flatmap(
    lambda d: st.sampled_from([d.isoformat(), d.isoformat()[:7], d.isoformat()[:4]])
)


@settings(deadline=None, max_examples=200)
@given(_REDUCED, _REDUCED)
def test_two_reduced_dates_are_never_both_before_each_other(a, b):
    assert cio.date_floor(a) <= cio.date_ceiling(a)
    assert not (cio.certainly_before(a, b) and cio.certainly_before(b, a))
    if cio.certainly_before(a, b):
        assert cio.date_floor(a) < cio.date_floor(b) and cio.date_ceiling(a) < cio.date_ceiling(b)


# ----------------------------------------------------------- variant key and codes


def test_variant_key_accepts_exomisers_own_identifiers():
    """Known answers from Exomiser 15.1.0, not from this repository.

    ``10-123256215-T-G``: docs/result_interpretation.rst (variant ID ``10-123256215-T-G_AD``
    without its ``_AD`` suffix). ``X-31517201-T-C`` and ``4-65216746-65216746-G-<INS:ME:ALU>``:
    the Javadoc of ``VariantEvaluation.toGnomad()``, which writes the ID column of
    variants.tsv. https://github.com/exomiser/Exomiser/tree/15.1.0, read 2026-12-06.
    """
    for key in ("10-123256215-T-G", "X-31517201-T-C", "4-65216746-65216746-G-<INS:ME:ALU>"):
        assert cio.variant_key_problems(key) == [], key


@pytest.mark.parametrize(
    "key",
    [
        "chr1-12345-A-G",
        "1-012345-A-G",
        "1-12345-A-A",
        "1-12345-AT-ATT",  # not parsimonious: is 1-12345-A-AT
        "1-12345-GAT-GT",  # not parsimonious: shared last base
        "1-12345-AT-AC",  # not parsimonious: is 1-12346-T-C
        "23-12345-A-G",
        "M-12345-A-G",
        "1-12345-A-",
        "1-12345--G",
        "1-12345-A-G_AD",
        "1-200-100-N-<DEL>",  # end before start
        "1-12345-A-<DEL>",
        "",
    ],
)
def test_variant_key_checker_rejects(key):
    assert cio.variant_key_problems(key), key


_BASES = st.sampled_from("ACGT")
_CONTIGS = st.sampled_from([str(i) for i in range(1, 23)] + ["X", "Y", "MT"])


@settings(deadline=None)
@given(_CONTIGS, st.integers(1, 248_000_000), _BASES, st.text("ACGT", min_size=1, max_size=12))
def test_parsimonious_insertions_and_deletions_are_accepted_either_way(contig, pos, anchor, tail):
    insertion = f"{contig}-{pos}-{anchor}-{anchor}{tail}"
    deletion = f"{contig}-{pos}-{anchor}{tail}-{anchor}"
    assert cio.variant_key_problems(insertion) == []
    assert cio.variant_key_problems(deletion) == []
    assert cio.variant_key_problems("chr" + insertion)


@settings(deadline=None)
@given(_CONTIGS, st.integers(1, 248_000_000), _BASES, _BASES, st.text("ACGT", min_size=1, max_size=6))
def test_a_padded_variant_is_never_accepted(contig, pos, ref, alt, pad):
    assume(ref != alt)
    assert cio.variant_key_problems(f"{contig}-{pos}-{ref}-{alt}") == []
    assert cio.variant_key_problems(f"{contig}-{pos}-{ref}{pad}-{alt}{pad}"), "shared trailing bases"
    assert cio.variant_key_problems(f"{contig}-{pos}-{pad}{ref}-{pad}{alt}"), "shared leading bases"


def test_inheritance_codes_are_the_ones_exomiser_writes():
    """Known answer: Jannovar 0.41 ``ModeOfInheritance.getAbbreviation()`` returns AD, AR, XD,
    XR and MT, and Exomiser 15.1.0's ``TsvGeneResultsWriter`` writes ``ANY`` when it is null.
    https://github.com/charite/jannovar/blob/v0.41/jannovar-core/src/main/java/de/charite/compbio/jannovar/mendel/ModeOfInheritance.java
    and https://github.com/exomiser/Exomiser/blob/15.1.0/exomiser-core/src/main/java/org/monarchinitiative/exomiser/core/writers/TsvGeneResultsWriter.java,
    read 2026-12-06. The smoke run on this machine showed AD, AR and XR.
    """
    for moi in ("AD", "AR", "XD", "XR", "MT", "ANY"):
        assert _errors("base-scores", _mutated("base-scores", moi=moi)) == [], moi
        assert _errors("candidates", _mutated("candidates", moi=moi)) == [], moi
        assert _errors("evidence-row", {**_row(), "moi": moi}) == [], moi
    for moi in ("AUTOSOMAL_DOMINANT", "XL", "ad", "M", "", None):
        assert _errors("base-scores", _mutated("base-scores", moi=moi)), moi
        assert _errors("candidates", _mutated("candidates", moi=moi)), moi


# ---------------------------------------------------------------------------- TSV


def _tsv_lines(name: str) -> list[str]:
    return _example(name).read_text(encoding="utf-8").splitlines()


def _write(tmp_path: Path, lines: list[str], filename: str = "t.tsv") -> Path:
    path = tmp_path / filename
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


@pytest.mark.parametrize("name", [n for n in TSV_CONTRACTS if n != "pedigree"])
def test_tsv_needs_its_contract_line_and_exact_header(name, tmp_path):
    lines = _tsv_lines(name)
    assert lines[0] == f"#contract={name}/{VERSIONS[name]}"
    assert lines[1].split("\t") == _schema(name)["x-columns"]

    assert cio.validate_file(_write(tmp_path, lines[1:]), name), "contract line missing"
    wrong_version = [f"#contract={name}/7.3"] + lines[1:]
    assert cio.validate_file(_write(tmp_path, wrong_version), name), "another version of the contract"

    header = lines[1].split("\t")
    swapped = [header[1], header[0]] + header[2:]
    body = []
    for line in lines[2:]:
        cells = line.split("\t")
        body.append("\t".join([cells[1], cells[0]] + cells[2:]))
    out_of_order = [lines[0], "\t".join(swapped)] + body
    assert cio.validate_file(_write(tmp_path, out_of_order), name), "columns out of order"

    extra = [lines[0], lines[1] + "\tnote"] + [line + "\tx" for line in lines[2:]]
    assert cio.validate_file(_write(tmp_path, extra), name), "extra column"

    short = lines[:2] + ["\t".join(lines[2].split("\t")[:-1])] + lines[3:]
    assert cio.validate_file(_write(tmp_path, short), name), "row with a cell missing"


@pytest.mark.parametrize("name", TSV_CONTRACTS)
def test_tsv_with_carriage_returns_is_refused(name, tmp_path):
    """Review finding 16: the reader translated line endings before looking for a carriage return."""
    path = tmp_path / ("f.ped" if name == "pedigree" else "f.tsv")
    path.write_bytes(_example(name).read_bytes().replace(b"\n", b"\r\n"))
    assert any("carriage return" in e for e in cio.validate_file(path, name))


def _tsv_rows(name: str) -> list[dict]:
    return cio.read_tsv(_example(name), _schema(name))


def _tsv_file_errors(name: str, rows: list[dict], tmp_path: Path) -> list[str]:
    path = tmp_path / "rows.tsv"
    cio.write_tsv(rows, _schema(name), path)
    return cio.validate_file(path, name)


@pytest.mark.parametrize("name", TSV_CONTRACTS)
def test_tsv_example_round_trips(name, tmp_path):
    rows = _tsv_rows(name)
    path = tmp_path / "copy.tsv"
    cio.write_tsv(rows, _schema(name), path)
    assert cio.read_tsv(path, _schema(name)) == rows
    assert path.read_bytes() == _example(name).read_bytes()


@pytest.mark.parametrize("token", ["NaN", "nan", "inf", "-inf", "Infinity", "NA", ".", "null", "None", "1,5", " 0.5", "0x1p-1"])
def test_tsv_number_cells_accept_only_finite_decimal_numbers(token, tmp_path):
    lines = _tsv_lines("base-scores")
    column = _schema("base-scores")["x-columns"].index("combined_score")
    cells = lines[2].split("\t")
    cells[column] = token
    assert cio.validate_file(_write(tmp_path, lines[:2] + ["\t".join(cells)]), "base-scores")


@pytest.mark.parametrize("token", ["TRUE", "True", "1", "yes", "0", ""])
def test_tsv_boolean_cells_accept_only_true_and_false(token, tmp_path):
    lines = _tsv_lines("outliers")
    column = _schema("outliers")["x-columns"].index("is_outlier")
    cells = lines[2].split("\t")
    cells[column] = token
    assert cio.validate_file(_write(tmp_path, lines[:2] + ["\t".join(cells)]), "outliers")


@pytest.mark.parametrize("name", [n for n in TSV_CONTRACTS if n != "pedigree"])
def test_tsv_duplicate_key_is_rejected(name, tmp_path):
    rows = _tsv_rows(name)
    assert _tsv_file_errors(name, rows, tmp_path) == []
    assert _tsv_file_errors(name, rows + [rows[0]], tmp_path), name


_SCORE = st.floats(min_value=0.0, max_value=1.0)
_KEYS = st.sampled_from(["1-12345-A-G", "1-12400-CT-C", "2-20000-25000-N-<DEL>", "X-500-G-GA", "MT-73-A-G"])
_CRITERIA = st.lists(st.sampled_from(["PVS1", "PM2_Supporting", "PP3_Strong", "PP5", "BP6_VeryStrong", "BP4"]), unique=True, max_size=3)


@st.composite
def _base_score_rows(draw):
    template = _tsv_rows("base-scores")[0]
    keys = draw(st.lists(_KEYS, unique=True, max_size=3))
    row = dict(template)
    row.update(
        gene_id=draw(st.none() | st.just("HGNC:3689") | st.just("ENSG00000073169")),
        moi=draw(st.sampled_from(["AD", "AR", "XD", "XR", "MT", "ANY"])),
        combined_score=draw(_SCORE),
        pheno_score=draw(_SCORE),
        variant_score=draw(_SCORE),
        p_value=draw(st.none() | _SCORE),
        human_pheno_score=draw(_SCORE),
        variant_keys=keys,
        acmg_classification=[draw(st.sampled_from(["PATHOGENIC", "UNCERTAIN_SIGNIFICANCE", "NOT_AVAILABLE"])) for _ in keys],
        acmg_evidence=[draw(_CRITERIA) for _ in keys],
        clinvar_whitelist=[draw(st.booleans()) for _ in keys],
        clinvar_variation_id=[draw(st.none() | st.just("13294")) for _ in keys],
        clinvar_interpretation=[draw(st.sampled_from(["NOT_PROVIDED", "PATHOGENIC", "CONFLICTING_PATHOGENICITY_INTERPRETATIONS"])) for _ in keys],
        clinvar_star_rating=[draw(st.integers(0, 4)) for _ in keys],
        genmod_rank_score=[draw(st.none() | st.floats(-50, 50) | st.integers(-20, 40)) for _ in keys],
    )
    return row


@settings(deadline=None, max_examples=60)
@given(st.lists(_base_score_rows(), min_size=1, max_size=4, unique_by=lambda r: r["moi"]))
def test_base_scores_round_trip_through_tsv(tmp_path_factory, rows):
    path = tmp_path_factory.mktemp("rt") / "base_scores.tsv"
    schema = _schema("base-scores")
    cio.write_tsv(rows, schema, path)
    assert cio.read_tsv(path, schema) == rows
    assert cio.validate_file(path, "base-scores") == []


def test_writer_refuses_values_the_format_cannot_carry(tmp_path):
    schema = _schema("base-scores")
    row = _tsv_rows("base-scores")[0]
    unknown_column = {**row, "note": "x"}
    missing_column = {k: v for k, v in row.items() if k != "rank"}
    bad_rows = [
        {**row, "combined_score": float("nan")},
        {**row, "combined_score": float("inf")},
        {**row, "gene_symbol": ""},  # cannot be told from a missing value
        {**row, "variant_keys": ["1-1-A-G;1-2-A-G"]},
        {**row, "variant_keys": [""]},
        {**row, "variant_keys": ["."]},  # reserved for a missing element
        {**row, "acmg_evidence": [["PP3,PP5"]]},
        {**row, "acmg_evidence": [["."]]},
        unknown_column,
        missing_column,
    ]
    for bad in bad_rows:
        with pytest.raises(cio.ContractError):
            cio.write_tsv([bad], schema, tmp_path / "bad.tsv")


@settings(deadline=None, max_examples=100)
@given(st.text(st.sampled_from(list("ab \\\t\n\r\u2028\"';,.")), min_size=1, max_size=12))
def test_any_quote_survives_a_tsv_cell(tmp_path_factory, quote):
    """A verbatim quote may hold tabs, line breaks and backslashes; the cell escapes them and gives them back."""
    schema = _schema("hpo-terms")
    row = {**_tsv_rows("hpo-terms")[0], "quote": quote, "quote_start": 0, "quote_end": len(quote)}
    path = tmp_path_factory.mktemp("quote") / "hpo_terms.tsv"
    cio.write_tsv([row], schema, path)
    assert path.read_bytes().count(b"\n") == 3, "one physical line per row"
    assert cio.read_tsv(path, schema) == [row]
    assert cio.validate_file(path, "hpo-terms") == []


def test_an_unknown_escape_is_refused(tmp_path):
    lines = _tsv_lines("hpo-terms")
    column = _schema("hpo-terms")["x-columns"].index("quote")
    cells = lines[2].split("\t")
    cells[column] = "a\\qb"
    assert cio.validate_file(_write(tmp_path, lines[:2] + ["\t".join(cells)]), "hpo-terms")


# ---------------------------------------------------------------- hpo_terms.tsv


def test_hpo_term_quotes_are_found_in_the_example_report():
    rows = _tsv_rows("hpo-terms")
    assert {r["subject"] for r in rows} == {"proband", "relative"}
    assert cio.check_hpo_quotes(rows, EXAMPLES / "report.txt") == []
    shifted = {**rows[0], "quote_end": rows[0]["quote_end"] + 1}
    assert _errors("hpo-terms", shifted), "offsets must span exactly the quote"
    moved = {**rows[0], "quote_start": rows[0]["quote_start"] + 1, "quote_end": rows[0]["quote_end"] + 1}
    assert _errors("hpo-terms", moved) == [] and cio.check_hpo_quotes([moved], EXAMPLES / "report.txt"), "only the report shows a shifted span"


def test_hpo_offsets_count_code_points_with_no_line_ending_translation(tmp_path):
    """Review finding 16: with CR LF line ends, offsets counted after newline translation
    point one character early per preceding line. Offsets are over the bytes decoded as
    UTF-8, nothing else."""
    text = "Patient not\u00e9e: caf\u00e9.\r\nThe proband has syndactyly.\r\nNo seizures.\r\n"
    report = tmp_path / "report.txt"
    report.write_bytes(text.encode("utf-8"))
    quote = "syndactyly"
    start = text.index(quote)
    row = {**_tsv_rows("hpo-terms")[0], "quote": quote, "quote_start": start, "quote_end": start + len(quote), "report_sha256": cio.sha256_of(report)}
    assert cio.check_hpo_quotes([row], report) == []
    translated = text.replace("\r\n", "\n").index(quote)
    assert translated != start
    early = {**row, "quote_start": translated, "quote_end": translated + len(quote)}
    assert cio.check_hpo_quotes([early], report)
    in_bytes = text.encode("utf-8").index(quote.encode("utf-8"))
    assert in_bytes != start, "byte offsets differ once a character needs two bytes"
    assert cio.check_hpo_quotes([{**row, "quote_start": in_bytes, "quote_end": in_bytes + len(quote)}], report)
    other = tmp_path / "other.txt"
    other.write_bytes(text.replace("\r\n", "\n").encode("utf-8"))
    assert cio.check_hpo_quotes([row], other), "another file than the one the row names"


def test_two_relatives_can_have_the_same_term(tmp_path):
    rows = _tsv_rows("hpo-terms")
    relative = next(r for r in rows if r["subject"] == "relative")
    assert relative["relative"]
    second = {**relative, "relative": "maternal uncle"}
    assert _tsv_file_errors("hpo-terms", rows + [second], tmp_path) == []
    assert _tsv_file_errors("hpo-terms", rows + [relative], tmp_path)
    assert _errors("hpo-terms", {**relative, "relative": None}), "a relative's row says which relative"
    proband = next(r for r in rows if r["subject"] == "proband")
    assert _errors("hpo-terms", {**proband, "relative": "mother"})


# ------------------------------------------------------------- base_scores.tsv


def _mutated(name: str, **changes) -> dict:
    row = copy.deepcopy(_tsv_rows(name)[0])
    row.update(changes)
    return row


@pytest.mark.parametrize(
    "changes",
    [
        {"combined_score": 1.2},
        {"combined_score": -0.1},
        {"combined_score": None},
        {"human_pheno_score": 2},
        {"ppi_score": -0.5},
        {"gene_symbol": None},
        {"phenotype_data_date": "2512"},
        {"phenotype_data_date": None},
        {"clinvar_data_date": "2025-13-01"},
        {"phenotype_data_release": None},
        {"exomiser_version": None},
        {"genome_build": "hg38"},
        {"acmg_evidence": [["PP6"]]},
        {"acmg_evidence": [["PP3_strong"]]},
        {"acmg_classification": ["VUS"]},
        {"hiphive_sources": ["human", "rat"]},
        {"variant_keys": ["chr1-12345-A-G"]},
        {"rank": 0},
        {"disease_lookup": None},
        {"disease_types": ["SYNDROME"]},
        {"disease_ids": ["Apert syndrome"]},
        {"clinvar_interpretation": ["Pathogenic"]},
        {"clinvar_star_rating": [-1]},
        {"genmod_rank_score": ["high"]},
        {"phenotype_data_date_for_release": None},
        {"phenotype_data_date_source": None},
    ],
)
def test_base_scores_row_rejects(changes):
    row = _mutated("base-scores")
    assert len(row["variant_keys"]) == 1, "the first example row has one variant, so one-element lists stay aligned"
    row.update(changes)
    assert _errors("base-scores", row), changes


def test_base_scores_keep_exomisers_raw_score_at_both_ends():
    """Review finding 8: a base of 0 or 1 has no logit. The contract carries Exomiser's value
    unchanged; how an end value enters the formula is a number, and numbers live in the
    integrator's defaults. Known answer: Exomiser 15.1.0 ``JsonResultsWriter`` builds its
    ObjectMapper with ``JsonInclude.Include.NON_DEFAULT``, so a score of 0 is left out of the
    JSON and a missing score is 0 (lines 59-62 of the file at tag 15.1.0, read 2026-12-06)."""
    for value in (0, 0.0, 1, 1.0, 1.2621364091838858e-07):
        assert _errors("base-scores", _mutated("base-scores", combined_score=value)) == [], value


def test_the_phenotype_data_date_belongs_to_the_release_of_the_row(tmp_path):
    """Review 2, finding 9: Exomiser names a release by a label and no date, so the date that
    decides lines 3 and 4 (PLAN.md 7.3) comes from the writer's defaults. A defaults file that
    got a new label and kept the old date validated. The row now says which release the date was
    recorded for, and where it was read."""
    row = _mutated("base-scores")
    assert row["phenotype_data_date_for_release"] == row["phenotype_data_release"] and row["phenotype_data_date_source"]
    stale = {**row, "phenotype_data_release": "synthetic-2"}
    assert any("phenotype_data_date" in e for e in _errors("base-scores", stale)), "a new label with the old label's date"
    rows = _tsv_rows("base-scores")
    assert len(rows) > 1
    for column in ("phenotype_data_date", "phenotype_data_release", "clinvar_data_date", "exomiser_version", "hiphive_sources"):
        assert column in _schema("base-scores")["x-constant"]
    mixed = [dict(rows[0], phenotype_data_date="2024-01-01")] + rows[1:]
    assert any("phenotype_data_date" in e for e in _tsv_file_errors("base-scores", mixed, tmp_path)), "one run, one release"


def test_the_facts_of_one_variant_are_read_at_its_position():
    """Known answer worked by hand from the example row with two variants."""
    row = next(r for r in _tsv_rows("base-scores") if len(r["variant_keys"]) == 2)
    first, second = (cio.variant_facts(row, key) for key in row["variant_keys"])
    assert first["acmg_evidence"] == row["acmg_evidence"][0] and second["acmg_evidence"] == row["acmg_evidence"][1]
    assert first["clinvar_interpretation"] == row["clinvar_interpretation"][0]
    assert second["genmod_rank_score"] is None and second["clinvar_variation_id"] is None
    assert cio.variant_facts(row, "1-999-A-G") is None
    strengths = cio.variant_facts({**row, "acmg_evidence": [["PM5_Supporting", "PP3_Strong", "PS1"], []]}, row["variant_keys"][0])
    assert strengths["acmg_criteria"] == ["PM5", "PP3", "PS1"], "the criterion without its strength, for the overlap rules of PLAN.md 7.3"


def test_base_scores_acmg_strings_are_exomisers():
    """Known answer: criteria as Exomiser 15.1.0 wrote them in the smoke run on this machine
    (variants.tsv, column EXOMISER_ACMG_EVIDENCE, 2026-12-06) and as ``AcmgCriterion`` and
    ``TsvVariantResultsWriter.toVcfAcmgInfo`` build them: the criterion alone at its default
    strength, otherwise the criterion, an underscore and Supporting, Moderate, Strong,
    VeryStrong or StandAlone.
    """
    seen = ["PM2_Supporting", "PM5_Supporting", "PP2", "PP3_Strong", "PP4_Moderate", "PP5_Strong", "PVS1", "PS1_Supporting", "BP6_VeryStrong", "BS2", "BP7", "PS2"]
    assert _errors("base-scores", _mutated("base-scores", acmg_evidence=[seen])) == []


def test_a_genmod_rank_score_is_the_number_after_the_family():
    """Round 4 addendum. Known answers from rank_and_filter/<case>_snv_ranked_research.vcf.gz of
    the nf-core/raredisease 4.0.0 test-profile run on this machine (GENMOD 3.10.2, public test
    data, 6 December 2026). Header: ##INFO=<ID=RankScore,Number=.,Type=String,Description="The
    rank score for this variant in this family. family_id:rank_score.">. First record:
    RankScore=amusingmarmoset:-20.0; RankScoreMinMax=amusingmarmoset:-29.0:29.0. The repeat
    VCF Stranger writes has a tag of the same name with another meaning (Number=1,
    'RankScore for variant in this family as family(str):score(int)'), value 1:10 in nine of
    its ten records: it is not the family's GENMOD score."""
    assert cio.genmod_rank_score("amusingmarmoset:-20.0", "amusingmarmoset") == -20.0
    assert cio.genmod_rank_score("amusingmarmoset:16.0", "amusingmarmoset") == 16.0
    assert cio.genmod_rank_score("1:10", "amusingmarmoset") is None, "another family's entry is not this family's score"
    assert cio.genmod_rank_score("other:3.0,amusingmarmoset:-4.0", "amusingmarmoset") == -4.0, "Number=.: one entry per family"
    assert cio.genmod_rank_score(None, "amusingmarmoset") is None, "no tag, no score"
    for bad in ("-20.0", "amusingmarmoset", "amusingmarmoset:high", "amusingmarmoset:", "amusingmarmoset:nan", "amusingmarmoset:inf", "amusingmarmoset:1.0,amusingmarmoset:2.0", ""):
        with pytest.raises(cio.ContractError):
            cio.genmod_rank_score(bad, "amusingmarmoset")
    row = _mutated("base-scores", genmod_rank_score=[-20.0])
    assert len(row["variant_keys"]) == 1 and _errors("base-scores", row) == [], "a rank score may be negative"
    source = _schema("base-scores")["properties"]["genmod_rank_score"]["x-source"]
    assert "family_id:rank_score" in source and "Stranger" in source


@settings(max_examples=60, deadline=None)
@given(family=st.from_regex(r"[A-Za-z0-9_.-]{1,12}", fullmatch=True), other=st.from_regex(r"[A-Za-z0-9_.-]{1,12}", fullmatch=True), score=st.floats(-200, 200) | st.integers(-200, 200))
def test_a_genmod_rank_score_is_never_read_from_another_family(family, other, score):
    assume(family != other)
    assert cio.genmod_rank_score(f"{family}:{score}", family) == float(score)
    assert cio.genmod_rank_score(f"{other}:{score}", family) is None
    assert cio.genmod_rank_score(f"{other}:{score},{family}:1.5", family) == 1.5


def test_base_scores_per_variant_lists_must_align(tmp_path):
    row = _mutated("base-scores")
    for column in ("acmg_classification", "acmg_evidence", "clinvar_whitelist", "clinvar_variation_id", "clinvar_interpretation", "clinvar_star_rating", "genmod_rank_score"):
        short = {**row, column: []}
        assert cio.validate(short, "base-scores"), column
        assert _tsv_file_errors("base-scores", [short], tmp_path), column
    assert row["disease_ids"] and cio.validate({**row, "disease_types": []}, "base-scores")


def test_base_scores_carry_what_the_gene_labels_of_plan_7_4_need():
    """Review finding 3. Known answer from the smoke run of Exomiser 15.1.0 (pfeiffer-hiphive.jsonl,
    read 2026-12-06): diseases sit in priorityResults.OMIM_PRIORITY.associatedDiseases, each with
    diseaseId (OMIM:101200, ORPHA:...) and diseaseType; ZP3 has OMIM:617712 and BTBD9 has none,
    while both have HUMAN_PHENO_SCORE 0 and OMIM_SCORE 1. ``Disease.DiseaseType`` at tag 15.1.0
    lists DISEASE, NON_DISEASE, SUSCEPTIBILITY, UNCONFIRMED and CNV."""
    zp3 = _mutated("base-scores", human_pheno_score=0.0, omim_score=1.0, disease_lookup=True, disease_ids=["OMIM:617712"], disease_types=["DISEASE"])
    btbd9 = _mutated("base-scores", human_pheno_score=0.0, omim_score=1.0, disease_lookup=True, disease_ids=[], disease_types=[])
    assert _errors("base-scores", zp3) == [] and _errors("base-scores", btbd9) == []
    assert zp3["disease_ids"] != btbd9["disease_ids"], "the two genes are no longer the same row"
    for kind in ("DISEASE", "NON_DISEASE", "SUSCEPTIBILITY", "UNCONFIRMED", "CNV"):
        assert _errors("base-scores", {**zp3, "disease_types": [kind]}) == [], kind
    assert _errors("base-scores", {**zp3, "disease_ids": ["ORPHA:87"]}) == []
    not_looked_up = {**zp3, "disease_lookup": False}
    assert _errors("base-scores", not_looked_up), "not looked up cannot list a disease"
    assert _errors("base-scores", {**btbd9, "disease_lookup": False}) == [], "and is kept apart from 'none known'"
    examples = _tsv_rows("base-scores")
    assert any(r["disease_ids"] for r in examples) and any(r["disease_lookup"] and not r["disease_ids"] for r in examples)


def test_base_scores_clinvar_values_are_exomisers():
    """Known answer: ``ClinVarData.ClinSig`` of Exomiser 15.1.0 and the values the smoke run
    wrote in CLINVAR_PRIMARY_INTERPRETATION (variants.tsv, 2026-12-06), among them
    CONFLICTING_PATHOGENICITY_INTERPRETATIONS with one star for 17 variants, and NOT_PROVIDED
    with 0 stars and an empty CLINVAR_VARIATION_ID where ClinVar has no record."""
    for value in ("PATHOGENIC_OR_LIKELY_PATHOGENIC", "CONFLICTING_PATHOGENICITY_INTERPRETATIONS", "BENIGN_OR_LIKELY_BENIGN", "UNCERTAIN_SIGNIFICANCE", "NOT_PROVIDED"):
        assert _errors("base-scores", _mutated("base-scores", clinvar_interpretation=[value])) == [], value
    none = _mutated("base-scores", clinvar_variation_id=[None], clinvar_interpretation=["NOT_PROVIDED"], clinvar_star_rating=[0])
    assert _errors("base-scores", none) == []


def test_a_missing_list_element_round_trips(tmp_path):
    row = _mutated("base-scores", variant_keys=["1-12345-A-G", "1-12400-CT-C"], acmg_classification=["PATHOGENIC", "NOT_AVAILABLE"], acmg_evidence=[["PVS1"], []],
                   clinvar_whitelist=[True, False], clinvar_variation_id=["13294", None], clinvar_interpretation=["PATHOGENIC", "NOT_PROVIDED"], clinvar_star_rating=[2, 0], genmod_rank_score=[None, 17.0])
    path = tmp_path / "b.tsv"
    cio.write_tsv([row], "base-scores", path)
    assert cio.read_tsv(path, "base-scores") == [row]
    assert cio.validate_file(path, "base-scores") == []
    assert _errors("base-scores", {**row, "clinvar_star_rating": [2, None]}), "a column that allows no missing element"


def test_x_source_names_columns_exomiser_really_writes():
    """Known answer: the header lines of genes.tsv and variants.tsv written by Exomiser 15.1.0
    in the smoke run on this machine (2026-12-06). Column names are not data."""
    genes = "#RANK ID GENE_SYMBOL ENTREZ_GENE_ID MOI P-VALUE EXOMISER_GENE_COMBINED_SCORE EXOMISER_GENE_PHENO_SCORE EXOMISER_GENE_VARIANT_SCORE HUMAN_PHENO_SCORE MOUSE_PHENO_SCORE FISH_PHENO_SCORE WALKER_SCORE PHIVE_ALL_SPECIES_SCORE OMIM_SCORE MATCHES_CANDIDATE_GENE HUMAN_PHENO_EVIDENCE MOUSE_PHENO_EVIDENCE FISH_PHENO_EVIDENCE HUMAN_PPI_EVIDENCE MOUSE_PPI_EVIDENCE FISH_PPI_EVIDENCE".split()
    variants = "#RANK ID GENE_SYMBOL ENTREZ_GENE_ID MOI P-VALUE EXOMISER_GENE_COMBINED_SCORE EXOMISER_GENE_PHENO_SCORE EXOMISER_GENE_VARIANT_SCORE EXOMISER_VARIANT_SCORE CONTRIBUTING_VARIANT WHITELIST_VARIANT VCF_ID RS_ID CONTIG START END REF ALT CHANGE_LENGTH QUAL FILTER GENOTYPE FUNCTIONAL_CLASS HGVS EXOMISER_ACMG_CLASSIFICATION EXOMISER_ACMG_EVIDENCE EXOMISER_ACMG_DISEASE_ID EXOMISER_ACMG_DISEASE_NAME CLINVAR_VARIATION_ID CLINVAR_PRIMARY_INTERPRETATION CLINVAR_STAR_RATING GENE_CONSTRAINT_LOEUF GENE_CONSTRAINT_LOEUF_LOWER GENE_CONSTRAINT_LOEUF_UPPER MAX_FREQ_SOURCE MAX_FREQ ALL_FREQ MAX_PATH_SOURCE MAX_PATH ALL_PATH".split()
    named = 0
    for name in ("base-scores", "candidates"):
        for column, prop in _schema(name)["properties"].items():
            source = prop.get("x-source", "")
            for file_name, header in (("genes.tsv", genes), ("variants.tsv", variants)):
                for token in re.findall(rf"{re.escape(file_name)} ([#A-Z][A-Z_-]+)", source):
                    assert token in header, f"{name}.{column}: {file_name} has no column {token}"
                    named += 1
    assert named >= 25
    for column, prop in _schema("base-scores")["properties"].items():
        assert column == "case_id" or prop.get("x-source"), f"base-scores.{column} does not say what fills it"


# ------------------------------------------------------------- candidates.tsv


@pytest.mark.parametrize(
    "changes",
    [
        {"gene_id": None},
        {"gene_id": "3689"},
        {"variant_key": "1-12345-A-G_AD"},
        {"spliceai_score": 1.5},
        {"spliceai_score": -0.1},
        {"proband_genotype": "het"},
        {"proband_genotype": "0/1:0/0"},
        {"proband_genotype": "1/2"},
        {"consequence": "missense variant"},
        {"consequence": "_variant"},
        {"consequence": "SO:0001583"},
        {"consequence": ""},
        {"genome_build": None},
        {"hgvs_c": "1688A>C"},
        {"hgvs_p": "Glu563Ala"},
        {"rs_id": "rs0123"},
    ],
)
def test_candidates_row_rejects(changes):
    assert _errors("candidates", _mutated("candidates", **changes)), changes


def test_candidates_carry_no_rank():
    """The evidence skills must not see the order of the base (PLAN.md 7.3): the agent that
    grades the literature would otherwise know which gene Exomiser put first."""
    columns = _schema("candidates")["x-columns"]
    assert "rank" not in columns and not any("score" in c and c != "spliceai_score" for c in columns)


def test_candidates_accept_a_gene_without_a_variant_and_an_unknown_splice_score():
    row = _mutated(
        "candidates", variant_key=None, proband_genotype=None, consequence=None, transcript_id=None, hgvs_c=None, hgvs_p=None, rs_id=None, spliceai_score=None, spliceai_source=None
    )
    assert _errors("candidates", row) == []


def test_a_splice_score_needs_its_source():
    assert _errors("candidates", _mutated("candidates", spliceai_score=0.5, spliceai_source=None))


def test_consequence_terms_are_jannovars_and_others_may_be_written_by_hand():
    """Known answer: Jannovar v0.41 ``VariantEffect.getSequenceOntologyTerm()`` returns 69
    strings, capitals included, and Exomiser 15.1.0 ``TsvVariantResultsWriter`` writes
    ``ve.variantEffect().getSequenceOntologyTerm()`` unchanged into FUNCTIONAL_CLASS.
    https://github.com/charite/jannovar/blob/v0.41/jannovar-core/src/main/java/de/charite/compbio/jannovar/annotation/VariantEffect.java,
    read 2026-12-06. The schema lists them for people; the rule is an open pattern, because the
    file can be written by hand from another annotator's terms (review 2, finding 10)."""
    from_source = [
        "3_prime_UTR_exon_variant", "3_prime_UTR_intron_variant", "3_prime_UTR_truncation", "5_prime_UTR_exon_variant", "5_prime_UTR_intron_variant",
        "5_prime_UTR_premature_start_codon_gain_variant", "5_prime_UTR_truncation", "miRNA", "stop_gained", "exon_loss_variant",
        "frameshift_truncation", "coding_transcript_intron_variant", "upstream_gene_variant", "disruptive_inframe_deletion", "<custom>",
    ]
    listed = _schema("candidates")["properties"]["consequence"]["x-jannovar-terms"]
    assert len(listed) == len(set(listed)) == 69 and set(from_source) <= set(listed)
    for term in listed:
        assert _errors("candidates", _mutated("candidates", consequence=term)) == [], term
    for term in ("some_other_annotators_term", "Another_Term_2", "3_prime_synthetic_term"):
        assert term not in listed
        assert _errors("candidates", _mutated("candidates", consequence=term)) == [], f"{term}: a term Jannovar does not write"


def _candidate_order(rows: list[dict]) -> list[tuple]:
    return [(r["case_id"] or "", r["gene_id"], r["moi"], r["variant_key"] or "") for r in rows]


def test_candidates_are_in_the_contract_order_and_never_in_rank_order(tmp_path):
    """Review 2, finding 10 (PLAN.md 7.3): without a rank column a writer could still emit the
    genes in Exomiser's order, and the agent that grades the literature would see the base.
    The file is sorted by case, gene identifier, mode and variant key, as plain strings."""
    assert _schema("candidates")["x-sorted-by"] == ["case_id", "gene_id", "moi", "variant_key"]
    rows = _tsv_rows("candidates")
    assert _candidate_order(rows) == sorted(_candidate_order(rows))
    by_rank = {r["gene_id"]: r["rank"] for r in _tsv_rows("base-scores")}
    ranked = [r["gene_id"] for r in rows if r["gene_id"] in by_rank]
    assert ranked != sorted(ranked, key=by_rank.get), "the example order is not the base order"
    in_rank_order = sorted(rows, key=lambda r: by_rank.get(r["gene_id"], 99))
    assert any("order" in e for e in _tsv_file_errors("candidates", in_rank_order, tmp_path))
    assert any("order" in e for e in cio.validate_rows(rows[::-1], "candidates"))
    assert cio.sorted_rows(rows[::-1], "candidates") == rows
    assert cio.validate_rows(cio.sorted_rows(in_rank_order, "candidates"), "candidates") == []


@settings(deadline=None, max_examples=50)
@given(st.permutations(range(6)))
def test_sorting_candidates_gives_one_order_whatever_the_input_order(order):
    rows = _tsv_rows("candidates")
    assert len(rows) == 6
    assert cio.sorted_rows([rows[i] for i in order], "candidates") == rows


def test_genotypes_are_the_ones_exomiser_writes():
    """Known answer: Exomiser 15.1.0 ``VariantEvaluation.genotypeString()`` joins each sample's
    ``SampleGenotype.toString()`` with ':'; that joins ``AlleleCall.toVcfString()`` (0 REF,
    1 ALT, - OTHER_ALT, . NO_CALL) with '/' or, when phased, '|'. The Javadoc of AlleleCall says
    a 1/2 genotype is written -/1. Real values of the GENOTYPE column on this machine
    (2026-12-06): 0/1, 1/1, 1|0, 0|1, 1|1, 0/0:0/0:0/1:0/0, ./.:0/1:1/1:0/1."""
    for genotype in ("0/1", "1/1", "1|0", "0|1", "1|1", "-/1", "1/-", "./.", "1", "."):
        assert _errors("candidates", _mutated("candidates", proband_genotype=genotype)) == [], genotype
    samples = ["ISDBM322016", "ISDBM322018", "ISDBM322017", "ISDBM322015"]
    assert cio.split_exomiser_genotype("0/0:0/0:0/1:0/0", samples)["ISDBM322017"] == "0/1"
    family = cio.split_exomiser_genotype("./.:0/1:1/1:0/1", samples)
    assert family == dict(zip(samples, ["./.", "0/1", "1/1", "0/1"]))
    for genotype in family.values():
        assert _errors("candidates", _mutated("candidates", proband_genotype=genotype)) == []
    with pytest.raises(cio.ContractError):
        cio.split_exomiser_genotype("0/1:0/0", samples)


# -------------------------------------------------------- blood_expression.tsv


def test_blood_expression_keeps_unknown_apart_from_not_expressed():
    for status in ("expressed", "not_expressed"):
        assert _errors("blood-expression", _mutated("blood-expression", blood_status=status, tpm=None)), "a statement needs a measurement"
        assert _errors("blood-expression", _mutated("blood-expression", blood_status=status, tpm=0.0)) == []
    assert _errors("blood-expression", _mutated("blood-expression", blood_status="unknown", tpm=3.0)), "a measurement is not unknown"
    assert _errors("blood-expression", _mutated("blood-expression", blood_status="unknown", tpm=None)) == []
    assert _errors("blood-expression", _mutated("blood-expression", blood_status="absent"))
    assert _errors("blood-expression", _mutated("blood-expression", tpm=-1.0))
    assert {r["blood_status"] for r in _tsv_rows("blood-expression")} == {"expressed", "not_expressed", "unknown"}


def test_blood_expression_holds_reference_values_only():
    """The patient's own expression travels in outliers.tsv, from the skill that has the RNA data."""
    columns = _schema("blood-expression")["x-columns"]
    assert "sample_id" not in columns and "basis" not in columns


# ---------------------------------------------------------------- outliers.tsv

# Header lines of the nf-core/drop 1.0.0 test-profile run on this machine (2026-12-06, DROP
# chr21 demo data, 134 tasks). Column names are not data.
DROP_HEADERS = {
    "OUTRIDER_results.tsv": "sampleID hgncSymbol geneID pValue padjust zScore l2fc rawcounts meanRawcounts normcounts meanCorrected theta aberrant AberrantBySample AberrantByGene padj_rank padjust_Test_subset foldChange HPO_label_overlap HPO_id_overlap Ngenes_per_pheno Nphenos_gene",
    "results_gene_all.tsv": "seqnames start end width strand sampleID hgncSymbol type pValue padjust psiValue deltaPsi counts totalCounts meanCounts meanTotalCounts nonsplitCounts nonsplitProportion nonsplitProportion_99quantile annotatedJunction pValueGene padjustGene pValueGene_Test_subset padjustGene_Test_subset",
    "MAE_results_all_v29.tsv.gz": "gene_name ID contig position variantID refAllele altAllele refCount altCount totalCount pvalue padj log2FC altRatio rare gene_type other_names N_var cohort_freq MAE MAE_ALT",
}


def _outlier(**wanted) -> dict:
    for row in _tsv_rows("outliers"):
        if all(row[k] == v for k, v in wanted.items()):
            return copy.deepcopy(row)
    raise AssertionError(f"no example outlier row with {wanted}")


@pytest.mark.parametrize(
    "changes",
    [
        {"outlier_type": "methylation"},
        {"p_value": 1.5},
        {"padj": -0.01},
        {"padj": None},
        {"sample_id": None},
        {"sample_role": None},
        {"sample_role": "control"},
        {"gene_mapped": None},
        {"gene_id": None},
        {"gene_id": "ENSG00000215458.8_5"},
        {"gene_id": "ENSG00000215458.8"},
        {"contig": "chr1"},
        {"start": 0},
        {"strand": "plus"},
        {"is_outlier": None},
        {"tool": None},
        {"effect_size": 0.4, "effect_metric": None},
        {"padj_cutoff": None},
        {"padj_cutoff": 1.5},
        {"padj_cutoff": 1.0},
        {"effect_cutoff": 0.0},
        {"gene_split_reads": -1},
        {"gene_split_reads": 2.5},
        {"other_gene_names": None},
        {"other_gene_names": [""]},
        {"padj_used": None},
        {"padj_used": "p_value"},
        {"effect_cutoff": -1},
        {"junction_counts": 3.5},
        {"junction_counts": -1},
        {"raw_counts": -2},
        {"norm_counts": -0.5},
    ],
)
def test_outliers_row_rejects(changes):
    row = _outlier(outlier_type="splicing", is_outlier=False, sample_role="proband", gene_mapped=True)
    assert _errors("outliers", row) == []
    assert _errors("outliers", {**row, **changes}), changes


def test_outlier_columns_name_columns_drop_really_writes():
    """Review 2, finding 2: version 0.9 was written before any DROP output existed here. Every
    DROP column an x-source names is in the header of the file it names."""
    named = 0
    files = {"OUTRIDER": "OUTRIDER_results.tsv", "FRASER": "results_gene_all.tsv", "MAE": "MAE_results_all_v29.tsv.gz"}
    for column, prop in _schema("outliers")["properties"].items():
        source = prop.get("x-source")
        if column in ("case_id", "sample_role", "gene_mapped", "is_outlier", "padj_used", "padj_cutoff", "effect_cutoff", "genome_build", "tool", "tool_version"):
            continue
        assert source, f"outliers.{column} does not say what fills it"
        for tool, file_name in files.items():
            for group in re.findall(rf"{tool} ((?:`[A-Za-z0-9_]+`(?:, | or | and )?)+)", source):
                for token in re.findall(r"`([A-Za-z0-9_]+)`", group):
                    assert token in DROP_HEADERS[file_name].split(), f"outliers.{column}: {file_name} has no column {token}"
                    named += 1
    assert named >= 25
    columns = _schema("outliers")["x-columns"]
    assert "norm_counts" in columns and "raw_counts" in columns, "OUTRIDER's own counts"
    assert not any("tpm" in c or "expression_level" in c for c in columns), "DROP reports no TPM"
    assert {"p_value", "padj", "p_value_gene", "padj_gene"} <= set(columns), "FRASER's two levels"
    assert {"junction_counts", "junction_total_counts"} <= set(columns)
    properties = _schema("outliers")["properties"]
    assert {c: p["x-read-support"] for c, p in properties.items() if "x-read-support" in p} == {"gene_split_reads": "gene", "junction_counts": "junction", "junction_total_counts": "junction"}
    assert "computed" in properties["gene_split_reads"]["x-source"] and "`" not in properties["gene_split_reads"]["x-source"], "not a column of a DROP table"
    assert not any("gene_split_reads" in header for header in DROP_HEADERS.values())
    assert properties["gene_split_reads"]["x-provisional"] is True


def test_outliers_hold_the_tested_set():
    """Review 1, findings 1 and 12: a row with is_outlier false says the gene was tested in the
    sample, and the proband's rows are marked."""
    rows = _tsv_rows("outliers")
    assert {r["is_outlier"] for r in rows} == {True, False}
    assert {r["sample_role"] for r in rows} >= {"proband", "relative"}
    assert {(r["outlier_type"], r["is_outlier"]) for r in rows} >= {(k, c) for k in ("splicing", "expression", "allelic") for c in (False,)}
    assert {r["outlier_type"] for r in rows if r["is_outlier"]} == {"splicing", "expression", "allelic"}
    for row in rows:
        if row["outlier_type"] == "splicing":
            assert row["junction_counts"] is not None and row["junction_total_counts"] is not None and row["start"] and row["end"]
    splicing = _outlier(outlier_type="splicing", is_outlier=False)
    for column in ("junction_counts", "junction_total_counts", "contig", "start", "end"):
        assert _errors("outliers", {**splicing, column: None}), f"a splicing row without {column} carries no read support"


def test_is_outlier_follows_the_cut_offs_the_file_records():
    """Review 2, finding 2, known answer from a real row: in the test-profile run of nf-core/drop
    1.0.0 on this machine, OUTRIDER_results.tsv has sampleID HG00106, hgncSymbol AATBC with
    pValue 0.689611613826721, padjust 1, zScore 0.48 and aberrant TRUE, because the profile runs
    with ae_padj_cutoff 1 and ae_z_score_cutoff 0 (pipeline_info/params_2026-12-06_02-01-29.json).
    The writer decides is_outlier from its own cut-offs and records them, so that row is not
    called under any padj cut-off below 1.

    Review 3, finding 5: with the profile's own values every tested gene is 'called', so a
    file that records them is refused. A cut-off that excludes nothing is not a cut-off."""
    row = _outlier(outlier_type="expression", is_outlier=False, sample_role="proband")
    real = {**row, "p_value": 0.689611613826721, "padj": 1.0, "effect_size": 0.48, "effect_metric": "zScore", "padj_used": "padj"}
    for cutoff in (0.05, 0.1, 0.5, 0.999):
        assert _errors("outliers", {**real, "padj_cutoff": cutoff, "effect_cutoff": 2.0, "is_outlier": False}) == [], cutoff
        assert _errors("outliers", {**real, "padj_cutoff": cutoff, "effect_cutoff": 2.0, "is_outlier": True}), f"copying DROP's aberrant flag at {cutoff}"
        assert _errors("outliers", {**real, "padj_cutoff": cutoff, "effect_cutoff": None, "is_outlier": True}), cutoff
    as_the_profile_ran = {**real, "padj_cutoff": 1.0, "effect_cutoff": 0.0}
    for called in (True, False):
        assert _errors("outliers", {**as_the_profile_ran, "is_outlier": called}), "cut-offs that let every gene through are refused, whatever the flag"
    assert _errors("outliers", {**real, "padj_cutoff": 1.0, "effect_cutoff": 2.0, "is_outlier": False}), "an adjusted p-value cut-off of 1 excludes nothing"
    assert _errors("outliers", {**real, "padj_cutoff": 0.05, "effect_cutoff": 0.0, "is_outlier": False}), "an effect cut-off of 0 excludes nothing; it is left empty when none was applied"
    small_effect = {**real, "padj": 0.001, "padj_cutoff": 0.05, "effect_cutoff": 2.0}
    assert _errors("outliers", {**small_effect, "is_outlier": False}) == [] and _errors("outliers", {**small_effect, "is_outlier": True})
    no_effect = {**small_effect, "effect_size": None, "effect_metric": None}
    assert _errors("outliers", {**no_effect, "is_outlier": False}) == [], "FRASER leaves deltaPsi empty for some rows; no effect size, no call"
    assert _errors("outliers", {**no_effect, "is_outlier": True})
    assert _errors("outliers", {**no_effect, "effect_cutoff": None, "is_outlier": True}) == []


@settings(deadline=None, max_examples=200)
@given(
    padj=st.floats(0, 1),
    padj_cutoff=st.floats(0, 1, exclude_max=True),
    effect=st.none() | st.floats(-50, 50),
    effect_cutoff=st.none() | st.floats(0, 50, exclude_min=True),
    called=st.booleans(),
)
def test_is_outlier_is_true_exactly_when_the_recorded_cut_offs_are_met(padj, padj_cutoff, effect, effect_cutoff, called):
    row = _outlier(outlier_type="expression", is_outlier=False, sample_role="proband")
    row.update(padj=padj, padj_used="padj", padj_cutoff=padj_cutoff, effect_size=effect, effect_metric=None if effect is None else "zScore", effect_cutoff=effect_cutoff, is_outlier=called)
    expected = padj <= padj_cutoff and (effect_cutoff is None or (effect is not None and abs(effect) >= effect_cutoff))
    assert (_errors("outliers", row) == []) == (called == expected)


def test_frasers_two_levels_are_kept_apart():
    """FRASER reports a junction-level and a gene-level test (pValue, padjust and pValueGene,
    padjustGene). The row says which one its cut-off was applied to."""
    row = _outlier(outlier_type="splicing", is_outlier=False, sample_role="proband", gene_mapped=True)
    gene_level = {**row, "padj": 0.001, "padj_gene": 0.9, "padj_cutoff": 0.05, "effect_cutoff": None}
    assert _errors("outliers", {**gene_level, "padj_used": "padj_gene", "is_outlier": False}) == []
    assert _errors("outliers", {**gene_level, "padj_used": "padj", "is_outlier": True}) == []
    assert _errors("outliers", {**gene_level, "padj_used": "padj_gene", "is_outlier": True})
    assert _errors("outliers", {**gene_level, "padj_used": "padj_gene", "padj_gene": None, "is_outlier": False}), "the level used must be there"
    expression = _outlier(outlier_type="expression", sample_role="proband")
    assert _errors("outliers", {**expression, "padj_used": "padj_gene", "padj_gene": 0.5}), "only FRASER has a gene level beside the row's own"


def test_provisional_parts_say_what_is_still_open():
    schema = _schema("outliers")
    assert "default cut-offs" in schema["x-provisional"] and "OUTRIDER_results_all.Rds" in schema["x-provisional"]
    assert "had not been produced" not in json.dumps(schema), "nf-core/drop has run here"
    assert "gene_split_reads" in schema["x-provisional"], "the gene-level statistic stays listed as open; no skill of the project computes it"
    must = _schema("must-review")
    assert "had been produced" not in must["x-provisional"] and "smncopynumbercaller" in must["x-provisional"]
    # Round 4 addendum: the nf-core/raredisease 4.0.0 test profile finished here (6 December 2026).
    qc = _schema("qc")["x-provisional"]
    calls = _schema("variant-calls")["x-provisional"]
    for text in (qc, calls, must["x-provisional"]):
        assert "had been produced" not in text and "Confirmed" in text and "Still unseen" in text
    assert "sex_check" in qc and "ngsbits" in qc and "contamination" in qc, "what the test profile did not produce"
    assert "germlinecnvcaller" in calls and "clinical" in calls
    assert "MitoSAlt" in must["x-provisional"]
    for name in ("qc", "variant-calls", "must-review", "outliers"):
        assert _schema(name)["x-status"] == "provisional", f"{name}: a promotion is a reviewed step of its own"
    # Patch 1 (13 December 2026) and its review, finding M2: a note names the skill that is the
    # writer since the scope change of 6 December 2026 and points to the README. It says
    # nothing of how that skill behaves, and it lists as unseen everything it listed before.
    for text in (qc, calls, must["x-provisional"]):
        assert "wrapper" not in text and "wgs-input-checker" in text and "'Provisional parts'" in text
    assert "wrapper" not in schema["x-provisional"] and "rna-expression-outliers" in schema["x-provisional"]
    assert "'Provisional parts'" in schema["x-provisional"]
    assert "which INFO fields it declares" in calls, "unseen before the patch, unseen after it"
    assert "its rules for pass and fail" in qc, "unseen before the patch, unseen after it"
    for text in (qc, calls, must["x-provisional"], schema["x-provisional"]):
        for claim in ("estimates", "names itself", "not_assessed", "expression rows only", "may fill"):
            assert claim not in text, f"{claim!r}: what an unmerged skill does is not a fact of the contract"
    # The user's answer of 13 December 2026: a splicing or allelic table written by hand is out
    # of scope. That is a decision about the project's inputs, so the note states it.
    assert "written by hand" in schema["x-provisional"] and "not an accepted input" in schema["x-provisional"]
    assert "user" not in ENTRIES["outliers"]["written_by"] and ENTRIES["outliers"]["written_by"] == ["rna-expression-outliers"]


def test_cut_offs_that_exclude_nothing_refuse_the_whole_file(tmp_path):
    """Review 3, finding 5, the failure it names: a writer run with the test profile's own
    cut-offs would call every tested gene, and every fitting candidate would get RNA support
    from a table the integrator never sees. (The writer was then to be a wrapper of
    nf-core/drop; the rule holds for any writer.)"""
    rows = [{**r, "padj_cutoff": 1.0, "effect_cutoff": None, "is_outlier": True} for r in _tsv_rows("outliers")]
    path = tmp_path / "outliers.tsv"
    cio.write_tsv(rows, "outliers", path)
    errors = cio.validate_file(path, "outliers")
    assert len([e for e in errors if "padj_cutoff" in e]) == len(rows)


# -------------------------------------------------------------- must_review.tsv

# Field names of the nf-core/raredisease test-profile run on this machine (2026-12-06): the
# ##FORMAT, ##INFO and ##FILTER identifiers of <sample>_repeat_expansion.vcf (ExpansionHunter),
# the ##INFO identifiers Stranger adds in <case>_repeat_expansion_stranger.vcf.gz, and the
# labels on the one line of <sample>_mitochondria_deletions.txt. Names are not data.
RAREDISEASE_NAMES = {
    "ExpansionHunter FORMAT": "ADFL ADIR ADSP GT LC REPCI REPCN SO",
    "ExpansionHunter INFO": "END REF REPID RL RU SVTYPE VARID",
    "ExpansionHunter FILTER": "PASS LowDepth",
    "Stranger INFO": "STR_STATUS STR_NORMAL_MAX STR_PATHOLOGIC_MIN SourceDisplay Source SourceId SweGenMean SweGenStd DisplayRU InheritanceMode HGNCId RankScore Disease PathologicStruc",
    # <case>_sv_ranked_research.vcf.gz, the fields whose header descriptions speak of MitoSAlt,
    # heteroplasmy and the D-loop. No record of the run carries one.
    "SV INFO": "BLCROSS CLUSTER DLOOP GROUP HF",
}
MITO_LABELS = ("intermediate discordant", "normal", "ratio ppk")


def _must(status: str = "call", call_type: str = "repeat_expansion") -> dict:
    return copy.deepcopy(next(r for r in _tsv_rows("must-review") if r["status"] == status and r["call_type"] == call_type))


def test_must_review_carries_facts_and_no_score():
    """Review finding 3, PLAN.md 7.4: repeat expansions, SMN1 copy number and large
    mitochondrial deletions always appear in a 'must review' block and receive a rule-based
    score. The file gives the integrator the facts; the rule and its numbers are the integrator's."""
    schema = _schema("must-review")
    assert schema["properties"]["call_type"]["enum"] == ["repeat_expansion", "smn1_copy_number", "mitochondrial_deletion"]
    assert not any("score" in column or "tier" in column for column in schema["x-columns"])
    assert schema["x-read-by"] == ["monogenic-evidence-integrator"]
    rows = _tsv_rows("must-review")
    assert {r["call_type"] for r in rows} == set(schema["properties"]["call_type"]["enum"])
    assert {r["sample_role"] for r in rows} >= {"proband", "relative"}
    assert {r["status"] for r in rows} == {"call", "measurement", "nothing_reported", "not_assessed"}, "the example shows all four statements"


def test_must_review_columns_name_fields_the_pipeline_really_writes():
    """Review 3: version 0.9 was written before any nf-core/raredisease output existed here.
    Every VCF field an x-source names is declared in the header of the file it names."""
    named = 0
    properties = _schema("must-review")["properties"]
    for column, prop in properties.items():
        source = prop.get("x-source", "")
        for where, names in RAREDISEASE_NAMES.items():
            for group in re.findall(rf"{where} ((?:`[A-Za-z0-9_]+`(?:, | or | and )?)+)", source):
                for token in re.findall(r"`([A-Za-z0-9_]+)`", group):
                    assert token in names.split(), f"must-review.{column}: no {where} field {token}"
                    named += 1
    assert named >= 14
    for column in ("locus", "contig", "start", "end", "measure", "values", "value_intervals", "locus_coverage", "filters", "tool_calls", "catalogue_normal_max", "catalogue_pathologic_min", "reference_source", "inheritance_mode", "disease_label"):
        assert properties[column].get("x-source"), f"must-review.{column} does not say what fills it"
    for label in MITO_LABELS:
        assert f"'{label}'" in properties["measure"]["x-source"], label


def test_must_review_holds_what_the_real_files_report():
    """Known answers from real records of the nf-core/raredisease test-profile run on this
    machine (public test data; 6 December 2026).

    ACC13778A1_repeat_expansion.vcf, locus XYLT1: FILTER PASS, GT 1/2, REPCN 1/40, REPCI
    1-1/38-53, LC 27.6486. Stranger's record for the 40-repeat allele: STR_STATUS normal,
    STR_NORMAL_MAX 60, STR_PATHOLOGIC_MIN 70, InheritanceMode AR, HGNCId 15516, Disease DBQD2,
    Source PubMed, SourceId 30554721. Locus SOX3 on chrX has one allele: REPCN 15, REPCI 15-15.
    ACC13778A1_mitochondria_deletions.txt is one line:
    'intermediate discordant  0 normal  8139 ratio ppk 0'."""
    repeat = {
        **_must(),
        "gene_id": "HGNC:15516",
        "gene_symbol": "XYLT1",
        "locus": "XYLT1",
        "contig": "16",
        "start": 5908,
        "end": 5923,
        "measure": "REPCN",
        "values": [1.0, 40.0],
        "value_intervals": [[1.0, 1.0], [38.0, 53.0]],
        "locus_coverage": 27.6486,
        "filters": ["PASS"],
        "tool_calls": ["normal"],
        "catalogue_normal_max": 60.0,
        "catalogue_pathologic_min": 70.0,
        "reference_source": "PubMed 30554721",
        "inheritance_mode": "AR",
        "disease_label": "DBQD2",
    }
    assert _errors("must-review", repeat) == []
    one_allele = {**repeat, "gene_id": "HGNC:11199", "gene_symbol": "SOX3", "locus": "SOX3", "contig": "X", "start": 19317, "end": 19362, "values": [15.0], "value_intervals": [[15.0, 15.0]], "locus_coverage": 11.5965, "catalogue_normal_max": 15.0, "catalogue_pathologic_min": 22.0, "inheritance_mode": "XR", "disease_label": "MRGH"}
    assert _errors("must-review", one_allele) == []
    not_in_the_catalogue = {**repeat, "gene_id": None, "gene_symbol": None, "locus": "NOP56_CGCCTG", "tool_calls": [], "catalogue_normal_max": None, "catalogue_pathologic_min": None, "reference_source": None, "inheritance_mode": None, "disease_label": None}
    assert _errors("must-review", not_in_the_catalogue) == [], "Stranger annotates no status for a locus its catalogue lacks"
    mito = _must("measurement", "mitochondrial_deletion")
    for label, value in zip(MITO_LABELS, (0.0, 8139.0, 0.0)):
        assert _errors("must-review", {**mito, "measure": label, "values": [value]}) == [], label
    assert "measure" in _schema("must-review")["x-unique"], "the three numbers of one sample are three rows"


@pytest.mark.parametrize(
    "changes",
    [
        {"call_type": "cnv"},
        {"sample_id": None},
        {"sample_role": "mother"},
        {"status": None},
        {"status": "normal"},
        {"values": []},
        {"measure": None},
        {"values": ["many"]},
        {"genome_build": "GRCh37"},
        {"contig": "chr4"},
        {"source_file": "/data/runs/x/repeats.vcf.gz"},
        {"tool": None},
        {"filters": None},
        {"filters": ["LowDepth"]},
        {"filters": ["PASS", "LowDepth"]},
        {"value_intervals": [[38.0, 53.0]]},
        {"value_intervals": [[1.0, 1.0], [53.0, 38.0]]},
        {"value_intervals": [[1.0], [38.0, 53.0]]},
        {"locus_coverage": -1.0},
        {"tool_calls": "normal"},
        {"catalogue_normal_max": "60"},
    ],
)
def test_must_review_row_rejects(changes):
    row = _must()
    assert len(row["values"]) == 2 and _errors("must-review", row) == []
    assert _errors("must-review", {**row, **changes}), changes


def test_a_locus_that_fails_its_filter_is_not_assessed_and_never_normal():
    """Review 3: ExpansionHunter declares FILTER LowDepth ('The overall locus depth is below
    10x or number of reads spanning one or both breakends is below 5'). A locus that fails
    its filter with a normal repeat count must not read as a normal call."""
    row = _must()
    low_depth = {**row, "filters": ["LowDepth"]}
    assert _errors("must-review", low_depth), "a filtered locus is not a call"
    assert _errors("must-review", {**low_depth, "status": "nothing_reported"}), "nor 'nothing reported'"
    not_assessed = {**low_depth, "status": "not_assessed", "tool_calls": [], "detail": "Synthetic example: the locus failed the caller's depth filter."}
    assert _errors("must-review", not_assessed) == []
    assert _errors("must-review", {**not_assessed, "detail": None}), "say why"
    assert any(r["status"] == "not_assessed" and r["filters"] and r["filters"] != ["PASS"] for r in _tsv_rows("must-review")), "the example shows a filtered locus"


def test_a_number_written_for_every_sample_is_not_a_call():
    """Round 4 addendum. What the three numbers of <sample>_mitochondria_deletions.txt are is in
    the module that writes the file (nf-core/raredisease 4.0.0,
    modules/local/mt_deletion_script/main.nf, read 2026-12-06): from the insert-size lines of
    ``samtools stats``, the pairs with an insert size from 1200 to 15000 are summed as
    'intermediate discordant', all other pairs as 'normal', and 'ratio ppk' is the first sum
    times 1000 over both sums. The line is written for every sample; in the run compared it was
    'intermediate discordant  0 normal  8139 ratio ppk 0' for the proband, and MitoSAlt
    reported no event ('Total events: 0'). Such a number is no call and no 'normal'."""
    row = _must("measurement", "mitochondrial_deletion")
    assert row["measure"] in MITO_LABELS and len(row["values"]) == 1
    assert _errors("must-review", row) == []
    for label in MITO_LABELS:
        assert _errors("must-review", {**row, "measure": label, "status": "call"}), f"'{label}' as a call"
        assert _errors("must-review", {**row, "measure": label, "status": "nothing_reported", "values": []}), f"'{label}' as nothing reported"
    assert _errors("must-review", {**row, "values": [0.0, 1.0]}), "one number"
    assert _errors("must-review", {**row, "values": []}), "a number"
    assert _errors("must-review", {**row, "tool_calls": ["normal"]}), "a class is a call"
    assert _errors("must-review", {**row, "filters": ["PASS"]}), "a filter belongs to a call"
    assert _errors("must-review", {**row, "measure": None})
    source = _schema("must-review")["properties"]["measure"]["x-source"]
    assert "samtools stats" in source and "mt_deletion_script" in source
    kinds = {r["status"] for r in _tsv_rows("must-review") if r["call_type"] == "mitochondrial_deletion"}
    assert kinds >= {"measurement", "nothing_reported"}, "the example shows the screen's numbers beside 'the event caller reported nothing'"


def test_not_assessed_is_a_row_and_never_a_class():
    row = _must("not_assessed", "smn1_copy_number")
    assert row["values"] == [] and row["detail"]
    assert _errors("must-review", {**row, "detail": None}), "say why"
    assert _errors("must-review", {**row, "tool_calls": ["normal"]}), "a class is a call"


def test_ran_and_reported_nothing_is_a_row_of_its_own():
    """Review 2, can-wait: when a caller ran and every locus was normal, no row said so, and the
    integrator could not tell 'ran, nothing reported' from 'no statement'. Review 3: such a row
    speaks for every locus the caller looks at, so it names the catalogue that lists them."""
    row = _must("nothing_reported", "mitochondrial_deletion")
    assert row["values"] == [] and row["locus"] is None and row["tool"] and row["reference_source"]
    assert _errors("must-review", row) == []
    assert _errors("must-review", {**row, "values": [0.4], "measure": "x"}), "a value is a call"
    assert _errors("must-review", {**row, "locus": "SOME_LOCUS"}), "the row speaks for every locus the caller looks at"
    assert _errors("must-review", {**row, "reference_source": None}), "which loci? the catalogue says"
    rows = _tsv_rows("must-review")
    statements = {(r["sample_id"], r["call_type"]) for r in rows if r["sample_role"] == "proband"}
    assert {kind for _, kind in statements} == set(_schema("must-review")["properties"]["call_type"]["enum"]), "the proband has a statement for every call type"


# ------------------------------------------------------------- JSON documents


def _json(name: str) -> dict:
    return copy.deepcopy(cio.read_document(_example(name)))


def test_phenopacket_profile_pins_schema_version_2():
    """Known answer: GA4GH Phenopacket Schema 2.0.0, docs/metadata.rst: permitted values of
    phenopacket_schema_version are 1.0.0, 1.0 or 2.0, and 'this version of the schema is 2.0';
    phenotypic_feature.proto names the flag ``excluded`` (v1 named it ``negated``).
    https://github.com/phenopackets/phenopacket-schema/tree/2.0.0, read 2026-12-06.
    """
    doc = _json("phenopacket")
    assert doc["metaData"]["phenopacketSchemaVersion"] == "2.0"
    assert any(f.get("excluded") for f in doc["phenotypicFeatures"]), "the example shows an excluded term"

    bad = copy.deepcopy(doc)
    bad["metaData"]["phenopacketSchemaVersion"] = "1.0"
    assert _errors("phenopacket", bad)

    bad = copy.deepcopy(doc)
    bad["phenotypicFeatures"][0]["negated"] = True
    assert _errors("phenopacket", bad), "the v1 flag must not pass silently"

    bad = copy.deepcopy(doc)
    bad["phenotypicFeatures"][0]["type"]["id"] = "HPO:1159"
    assert _errors("phenopacket", bad)

    bad = copy.deepcopy(doc)
    bad["metaData"]["resources"] = [r for r in bad["metaData"]["resources"] if r["namespacePrefix"] != "HP"]
    assert _errors("phenopacket", bad), "the HPO release must be recorded"

    bad = copy.deepcopy(doc)
    del bad["subject"]
    assert _errors("phenopacket", bad)

    bad = copy.deepcopy(doc)
    bad["phenotypicFeatures"] = []
    assert _errors("phenopacket", bad), "a Phenopacket with no term"


def test_phenopacket_and_term_table_examples_agree():
    doc = _json("phenopacket")
    rows = [r for r in _tsv_rows("hpo-terms") if r["subject"] == "proband"]
    from_packet = {(f["type"]["id"], "excluded" if f.get("excluded") else "observed") for f in doc["phenotypicFeatures"]}
    assert from_packet == {(r["hpo_id"], r["status"]) for r in rows}


@pytest.mark.parametrize(
    "changes",
    [
        {"status": "negated"},
        {"status": None},
        {"subject": "mother"},
        {"hpo_id": "HP:1159"},
        {"hpo_label": None},
        {"quote": "a span", "quote_start": None, "quote_end": None},
        {"quote": None, "quote_start": 3, "quote_end": 9},
        {"quote_start": -1},
        {"hpo_release": None},
    ],
)
def test_hpo_terms_row_rejects(changes):
    assert _errors("hpo-terms", _mutated("hpo-terms", **changes)), changes


def test_qc_cannot_pass_over_a_failed_or_missing_check():
    doc = _json("qc")
    assert doc["overall_status"] == "pass"
    failed = copy.deepcopy(doc)
    failed["checks"][0]["status"] = "fail"
    assert _errors("qc", failed), "a failed check with overall pass"
    failed["overall_status"] = "fail"
    assert _errors("qc", failed) == []

    skipped = copy.deepcopy(doc)
    skipped["checks"][0].update(status="not_assessed", value=None, detail="Synthetic example: the tool wrote no file for this check.")
    assert _errors("qc", skipped), "a check that did not run is not a pass"
    skipped["overall_status"] = "incomplete"
    assert _errors("qc", skipped) == []
    assert _errors("qc", {**skipped, "checks": [{**skipped["checks"][0], "detail": None}, *skipped["checks"][1:]]}), "say why it did not run"

    for kind in ("sex", "relatedness", "contamination", "coverage"):
        missing = copy.deepcopy(doc)
        missing["checks"] = [c for c in missing["checks"] if c["check"] != kind]
        assert _errors("qc", missing), f"overall pass without a {kind} check"

    bad = copy.deepcopy(doc)
    bad["checks"][0]["status"] = "ok"
    assert _errors("qc", bad)


def test_qc_passes_only_when_every_sample_was_checked():
    """Review finding 10: one check of each kind was enough, so a trio passed with the proband
    never checked."""
    doc = _json("qc")
    assert len(doc["samples"]) == 3 and "PROBAND" in doc["samples"]
    for kind in ("sex", "relatedness", "contamination", "coverage"):
        for sample in doc["samples"]:
            partial = copy.deepcopy(doc)
            partial["checks"] = [c for c in partial["checks"] if not (c["check"] == kind and sample in c["sample_ids"])]
            assert any(c["check"] == kind for c in partial["checks"]), "the kind is still present for others"
            assert _errors("qc", partial), f"overall pass, no {kind} check for {sample}"
            partial["overall_status"] = "incomplete"
            assert _errors("qc", partial) == []

    stranger = copy.deepcopy(doc)
    stranger["checks"][0]["sample_ids"] = ["SOMEONE_ELSE"]
    assert _errors("qc", stranger), "a check of a sample the file does not list"

    for index, check in enumerate(doc["checks"]):
        if check["check"] == "relatedness":
            pair = sorted(check["sample_ids"])
            partial = copy.deepcopy(doc)
            partial["checks"] = [c for c in partial["checks"] if not (c["check"] == "relatedness" and sorted(c["sample_ids"]) == pair)]
            assert all(any(s in c["sample_ids"] and c["check"] == "relatedness" for c in partial["checks"]) for s in doc["samples"]), "every sample is still in some pair"
            assert any(str(pair) in e or " and ".join(pair) in e for e in _errors("qc", partial)), f"review 2: overall pass, the pair {pair} never checked"
    family = copy.deepcopy(doc)
    next(c for c in family["checks"] if c["check"] == "relatedness")["sample_ids"] = list(doc["samples"])
    assert _errors("qc", family), "relatedness is a statement about two samples"

    single = copy.deepcopy(doc)
    single["samples"] = ["PROBAND"]
    single["checks"] = [c for c in single["checks"] if c["sample_ids"] == ["PROBAND"]]
    assert not any(c["check"] == "relatedness" for c in single["checks"])
    assert _errors("qc", single) == [], "one sample has nobody to be related to"


# Column names of the nf-core/raredisease 4.0.0 test-profile run on this machine (2026-12-06):
# the header lines of peddy/<case>.ped_check.csv and <case>.het_check.csv (peddy 0.4.8), of
# qc_bam/<sample>_mosdepth.mosdepth.summary.txt (mosdepth 0.3.11) and of
# qc_bam/<sample>_wgsmetrics.CollectWgsMetrics.coverage_metrics (Picard 3.4.0). Names are not data.
QC_NAMES = {
    "peddy ped_check.csv": "sample_a sample_b rel hets_a hets_b shared_hets ibs0 ibs2 n pedigree_parents pedigree_relatedness predicted_parents parent_error sample_duplication_error rel_difference",
    "peddy het_check.csv": "sample_id depth_outlier het_count het_ratio idr_baf mean_depth median_depth p10 p90 sampled_sites call_rate",
    "mosdepth summary": "chrom length bases mean min max",
    "Picard CollectWgsMetrics": "GENOME_TERRITORY MEAN_COVERAGE SD_COVERAGE MEDIAN_COVERAGE MAD_COVERAGE PCT_EXC_ADAPTER PCT_EXC_MAPQ PCT_EXC_DUPE PCT_EXC_UNPAIRED PCT_EXC_BASEQ PCT_EXC_OVERLAP PCT_EXC_CAPPED PCT_EXC_TOTAL PCT_1X PCT_5X PCT_10X PCT_15X PCT_20X PCT_25X PCT_30X PCT_40X PCT_50X PCT_60X PCT_70X PCT_80X PCT_90X PCT_100X FOLD_80_BASE_PENALTY FOLD_90_BASE_PENALTY FOLD_95_BASE_PENALTY HET_SNP_SENSITIVITY HET_SNP_Q",
}


def _qc_check_properties() -> dict:
    return _schema("qc")["properties"]["checks"]["items"]["properties"]


def test_qc_names_columns_the_pipeline_really_writes():
    """Round 4 addendum: qc/0.9 was written before any nf-core/raredisease output existed here.
    Every column an x-source names is in the header of the file it names."""
    named = 0
    for field, prop in _qc_check_properties().items():
        source = prop.get("x-source", "")
        for where, names in QC_NAMES.items():
            for group in re.findall(rf"{where} ((?:`[A-Za-z0-9_]+`(?:, | or | and )?)+)", source):
                for token in re.findall(r"`([A-Za-z0-9_]+)`", group):
                    assert token in names.split(), f"qc.{field}: no {where} column {token}"
                    named += 1
    assert named >= 10
    for field in ("metric", "value", "expected", "region", "source_file"):
        assert _qc_check_properties()[field].get("x-source"), f"qc.{field} does not say what fills it"


def _real_qc() -> dict:
    """Checks as the run's own files give them: peddy ped_check.csv (rel 0.7857, 0.625 and 0.2356
    against pedigree_relatedness 0.5, 0.5 and 0; parent_error True for the second pair), the
    'total' row of each mosdepth summary (mean 43.25, 45.11, 44.72). peddy wrote no sex_check
    file, ngsbits was skipped, and no contamination tool ran. Pass and fail are a writer's
    decision from its defaults; here every status is only what the test needs."""
    template = _json("qc")
    a1, a2, a3 = samples = ["ACC13778A1", "ACC13778A2", "ACC13778A3"]

    def check(kind, ids, metric, value, status="pass", **more):
        return {"check": kind, "sample_ids": ids, "status": status, "metric": metric, "value": value, "expected": None, "region": None, "tool": "peddy", "tool_version": "0.4.8",
                "source_file": "amusingmarmoset.ped_check.csv", "detail": None, **more}

    checks = [
        check("relatedness", [a1, a2], "rel", 0.7857, expected=0.5),
        check("relatedness", [a1, a3], "rel", 0.625, expected=0.5),
        check("relatedness", [a2, a3], "rel", 0.2356, expected=0),
        check("relatedness", [a1, a3], "parent_error", True, expected=False),
    ]
    for sample, mean in zip(samples, (43.25, 45.11, 44.72)):
        checks.append(check("coverage", [sample], "mean", mean, region="total", tool="mosdepth", tool_version="0.3.11", source_file=f"{sample}_mosdepth.mosdepth.summary.txt"))
        checks.append(check("sex", [sample], "sex", None, status="not_assessed", source_file=None, detail="peddy wrote no sex_check file and ngsbits was skipped"))
    return {**template, "samples": samples, "overall_status": "incomplete", "checks": checks}


def test_qc_holds_what_the_real_files_report():
    """Known answers from the nf-core/raredisease 4.0.0 test-profile run on this machine (public
    test data; 6 December 2026). The run has no sex check and no contamination estimate, so its
    QC can be 'incomplete' or 'fail' and never 'pass'."""
    doc = _real_qc()
    assert _errors("qc", doc) == []
    assert _errors("qc", {**doc, "overall_status": "pass"}), "no sex check and no contamination estimate"
    failed = copy.deepcopy(doc)
    failed["checks"][3]["status"] = "fail"
    assert _errors("qc", failed), "peddy's parent_error read as a failure, and the file still says incomplete"
    assert _errors("qc", {**failed, "overall_status": "fail"}) == []
    assert isinstance(doc["checks"][3]["value"], bool), "peddy's verdict columns are True or False"


@pytest.mark.parametrize(
    "index, changes",
    [
        (0, {"value": None}),
        (0, {"value": [0.5]}),
        (0, {"source_file": "peddy/amusingmarmoset.ped_check.csv"}),
        (0, {"region": ""}),
        (4, {"sample_ids": ["ACC13778A1", "ACC13778A2"]}),
        (5, {"detail": None}),
        (5, {"status": "pass"}),
    ],
)
def test_qc_check_rejects(index, changes):
    doc = _real_qc()
    assert doc["checks"][4]["check"] == "coverage" and doc["checks"][5]["status"] == "not_assessed"
    doc["checks"][index].update(changes)
    assert _errors("qc", doc), changes


def test_qc_says_a_thing_once():
    doc = _real_qc()
    again = copy.deepcopy(doc)
    again["checks"].append({**doc["checks"][0], "value": 0.1, "sample_ids": list(reversed(doc["checks"][0]["sample_ids"]))})
    assert any("twice" in e for e in _errors("qc", again)), "the same statistic of the same pair, from the same file, with two values"
    other_row = copy.deepcopy(doc)
    other_row["checks"].append({**doc["checks"][4], "region": "chrX", "value": 15.6})
    assert _errors("qc", other_row) == [], "another row of the tool's table is another statement"


def test_qc_covers_the_pedigree(tmp_path):
    assert cio.check_qc(_example("qc"), _example("pedigree")) == []
    doc = _json("qc")
    doc["samples"] = [s for s in doc["samples"] if s != "FATHER"]
    doc["checks"] = [c for c in doc["checks"] if "FATHER" not in c["sample_ids"]]
    path = tmp_path / "qc.json"
    path.write_text(json.dumps(doc), encoding="utf-8")
    assert cio.validate_file(path, "qc") == [], "valid on its own"
    assert cio.check_qc(path, _example("pedigree")), "but one individual of the pedigree was never checked"


def test_variant_calls_manifest_rules():
    doc = _json("variant-calls")
    assert doc["genome_build"] == "GRCh38" and doc["contig_style"] == "chr"
    for mutate in (
        lambda d: d.update(genome_build="GRCh37"),
        lambda d: d.update(contig_style="ensembl"),
        lambda d: d["files"][0].update(variant_class="methylation"),
        lambda d: d["files"][0].update(sha256="abc"),
        lambda d: d["files"][0].update(path="/abs/path/calls.vcf.gz"),
        lambda d: d.pop("pedigree"),
        lambda d: d.update(files=[]),
        lambda d: d["files"][0].update(selection="panel"),
        lambda d: d["files"][0].pop("selection"),
    ):
        bad = copy.deepcopy(doc)
        mutate(bad)
        assert _errors("variant-calls", bad)


def test_variant_calls_tell_the_clinical_file_from_the_research_file():
    """Round 4 addendum. nf-core/raredisease 4.0.0 publishes each ranked VCF twice:
    <case>_snv_ranked_clinical.vcf.gz and <case>_snv_ranked_research.vcf.gz, and the same for
    sv and mt (rank_and_filter/), and <case>_me_pli_clinical.vcf.gz and _research
    (annotate_mobile_elements/). docs/output.md of 4.0.0: filter_vep 'is used to subset the
    variants based on a list of HGNC ID:s ... You will always get the complete VCF together
    with the clinical VCF.' In the test-profile run on this machine (6 December 2026) the
    clinical SNV and SV files held no record and the research files 602 and 35."""
    doc = _json("variant-calls")
    entry = doc["files"][0]
    assert entry["variant_class"] == "snv_indel" and "selection" in entry
    prop = _schema("variant-calls")["properties"]["files"]["items"]["properties"]
    assert prop["selection"]["enum"] == ["clinical", "research", None]
    for name in ("_snv_ranked_", "_sv_ranked_", "_mt_ranked_", "_me_pli_", "_repeat_expansion_stranger"):
        assert name in prop["variant_class"]["x-source"], name
    both = copy.deepcopy(doc)
    both["files"] = [{**entry, "selection": "research"}, {**entry, "path": "calls.clinical.vcf", "selection": "clinical"}]
    assert _errors("variant-calls", both) == []
    twice = copy.deepcopy(both)
    twice["files"][1]["selection"] = "research"
    assert any("selection" in e for e in _errors("variant-calls", twice)), "two files of one class and one selection: which one is read?"


def test_vcf_header_is_checked_against_the_manifest_and_the_pedigree(tmp_path):
    manifest = _json("variant-calls")
    assert cio.check_variant_calls(_example("variant-calls")) == []

    vcf = (EXAMPLES / manifest["files"][0]["path"]).read_text(encoding="utf-8")
    ped = (EXAMPLES / manifest["pedigree"]["path"]).read_text(encoding="utf-8")

    def problems(vcf_text: str = vcf, ped_text: str = ped) -> list[str]:
        work = tmp_path / str(len(list(tmp_path.iterdir())))
        work.mkdir()
        doc = copy.deepcopy(manifest)
        doc["files"] = doc["files"][:1]
        (work / doc["files"][0]["path"]).write_text(vcf_text, encoding="utf-8")
        (work / doc["pedigree"]["path"]).write_text(ped_text, encoding="utf-8")
        doc["files"][0]["sha256"] = cio.sha256_of(work / doc["files"][0]["path"])
        doc["pedigree"]["sha256"] = cio.sha256_of(work / doc["pedigree"]["path"])
        (work / "variant_calls.json").write_text(json.dumps(doc), encoding="utf-8")
        return cio.check_variant_calls(work / "variant_calls.json")

    assert problems() == []
    assert problems(vcf_text=vcf.replace("ID=chr1,", "ID=1,")), "contig naming"
    assert problems(vcf_text=vcf.replace("\tPROBAND\t", "\tSOMEONE\t")), "sample missing from the pedigree"
    assert problems(vcf_text="\n".join(l for l in vcf.splitlines() if not l.startswith("##FORMAT=<ID=GT")) + "\n"), "no GT"
    assert problems(vcf_text=vcf.replace("##fileformat=VCFv4.2\n", "")), "no fileformat line"
    assert problems(ped_text="\n".join(ped.splitlines()[:-1]) + "\n"), "pedigree lacks a sample"


@pytest.mark.parametrize(
    "line",
    ["FAM1\tKID\tDAD\tMUM\t3\t2", "FAM1\tKID\tDAD\tMUM\t1\t3", "FAM1\tKID\tDAD\tMUM\tmale\taffected", "FAM1\tKID\tDAD\tMUM\t1", "FAM1\t\tDAD\tMUM\t1\t2"],
)
def test_pedigree_rejects(line, tmp_path):
    lines = _tsv_lines("pedigree")
    assert cio.validate_file(_write(tmp_path, lines + [line], "f.ped"), "pedigree")


def test_pedigree_codes_are_the_ones_exomiser_reads(tmp_path):
    """Known answer: Exomiser 15.1.0 ``PedFiles`` reads sex 1 as male and 2 as female, status
    1 unaffected, 2 affected, 0 or -9 unknown, parent 0 as none, and rejects any other status.
    https://github.com/exomiser/Exomiser/blob/15.1.0/exomiser-core/src/main/java/org/monarchinitiative/exomiser/core/pedigree/PedFiles.java,
    read 2026-12-06. Its bundled Pfeiffer-quartet.ped has six tab-separated columns and no header.
    """
    for sex in ("1", "2", "0"):
        for status in ("1", "2", "0", "-9"):
            line = f"FAM1\tKID\t0\t0\t{sex}\t{status}"
            assert cio.validate_file(_write(tmp_path, [line], "f.ped"), "pedigree") == [], line
    with_comment = ["# a comment", "FAM1\tKID\t0\t0\t1\t2"]
    assert len(cio.read_tsv(_write(tmp_path, with_comment, "f.ped"), "pedigree")) == 1
    # Round 4 addendum: pedigree/<case>.ped of the nf-core/raredisease 4.0.0 test-profile run on
    # this machine (2026-12-06) is tab-separated and starts with this line.
    raredisease = ["#family_id\tsample_id\tfather\tmother\tsex\tphenotype", "FAM1\tKID\tDAD\tMUM\t1\t2", "FAM1\tMUM\t0\t0\t2\t1", "FAM1\tDAD\t0\t0\t1\t1"]
    assert cio.validate_file(_write(tmp_path, raredisease, "f.ped"), "pedigree") == []
    assert [r["individual_id"] for r in cio.read_tsv(_write(tmp_path, raredisease, "f.ped"), "pedigree")] == ["KID", "MUM", "DAD"]


def test_gene_facts_rules():
    doc = _json("gene-facts")
    assert _errors("gene-facts", doc) == []
    for mutate in (
        lambda d: d["genes"][0]["facts"][0]["source"].pop("record_id"),
        lambda d: d["genes"][0]["facts"][0]["source"].pop("retrieved"),
        lambda d: d["genes"][0]["facts"][0].update(category="gossip"),
        lambda d: d["genes"][0]["facts"][0].update(statement=""),
        lambda d: d["genes"][0]["lookups"][0].update(status="maybe"),
        lambda d: d["genes"][0].pop("lookups"),
        lambda d: d["genes"][0].update(gene_id="FAKE1"),
    ):
        bad = copy.deepcopy(doc)
        mutate(bad)
        assert _errors("gene-facts", bad)
    statuses = {lookup["status"] for gene in doc["genes"] for lookup in gene["lookups"]}
    assert {"found", "not_found", "not_queried", "error"} <= statuses, "the example keeps nothing found apart from not looked up"
    for status in statuses:
        ok = copy.deepcopy(doc)
        ok["genes"][0]["lookups"][0]["status"] = status
        assert _errors("gene-facts", ok) == []


def test_atlas_slice_manifest_rules():
    doc = _json("atlas-slice")
    for mutate in (
        lambda d: d["source"].pop("release"),
        lambda d: d["file"].update(sha256="xyz"),
        lambda d: d["file"].update(format="loom"),
        lambda d: d.update(n_cells=-1),
        lambda d: d["obs_columns"].pop("cell_type_id"),
        lambda d: d["query"].update(cell_types=[]),
    ):
        bad = copy.deepcopy(doc)
        mutate(bad)
        assert _errors("atlas-slice", bad)


def test_atlas_slice_example_describes_the_file_next_to_it(tmp_path):
    """Review finding 17: the example named a 0-byte file with an all-zero checksum for 1,200 cells."""
    assert cio.check_atlas_slice(_example("atlas-slice")) == []
    manifest = _json("atlas-slice")
    slice_path = EXAMPLES / manifest["file"]["path"]
    assert slice_path.stat().st_size == manifest["file"]["bytes"] > 0

    anndata = pytest.importorskip("anndata")
    adata = anndata.read_h5ad(slice_path)
    assert adata.n_obs == manifest["n_cells"] and adata.n_vars == manifest["n_genes"]
    for column in manifest["obs_columns"].values():
        assert column in adata.obs.columns, column
    for column in manifest["var_columns"].values():
        assert column in adata.var.columns, column
    counts = adata.obs[manifest["obs_columns"]["cell_type_id"]].value_counts().to_dict()
    assert {c["cell_type_id"]: c["n_cells"] for c in manifest["cell_counts"] if c["n_cells"]} == counts
    assert sorted(adata.var[manifest["var_columns"]["ensembl_gene_id"]]) == sorted(manifest["query"]["genes"])

    copy_dir = tmp_path / "slice"
    copy_dir.mkdir()
    (copy_dir / "atlas_slice.json").write_text(_example("atlas-slice").read_text(encoding="utf-8"), encoding="utf-8")
    assert cio.check_atlas_slice(copy_dir / "atlas_slice.json"), "the file is missing"
    (copy_dir / manifest["file"]["path"]).write_bytes(slice_path.read_bytes() + b"x")
    assert cio.check_atlas_slice(copy_dir / "atlas_slice.json"), "another file than the manifest describes"


def test_truth_rules():
    doc = _json("truth")
    assert doc["planted"] is True
    for mutate in (
        lambda d: d.update(gene_id=None),
        lambda d: d.update(variants=[]),
        lambda d: d["variants"][0].update(variant_key="1:12345:A:G"),
        lambda d: d.update(moi="dominant"),
        lambda d: d.pop("seed"),
    ):
        bad = copy.deepcopy(doc)
        mutate(bad)
        assert _errors("truth", bad)
    negative = copy.deepcopy(doc)
    negative.update(planted=False, gene_id=None, gene_symbol=None, moi=None, variants=[])
    assert _errors("truth", negative) == [], "a case with nothing spiked"
    negative["gene_id"] = doc["gene_id"]
    assert _errors("truth", negative), "nothing spiked means no gene"


def test_truth_records_what_the_tests_and_the_benchmark_cut_by():
    """Review finding 15. PLAN.md 9.2: about 20 cases 'with a recorded source paper: the paper
    is found and quoted with no cutoff, and absent when the cutoff predates it'. PLAN.md 9.4:
    results apart 'for variants Exomiser already knows from ClinVar', and 'literature
    restricted to papers dated before the gene's first disease report, excluding the source
    paper'."""
    doc = _json("truth")
    source = doc["source"]
    assert source["source_paper"]["published"] and source["gene_first_disease_report"]["published"]
    assert doc["variants"][0]["clinvar"]["status"] in ("present", "absent", "not_checked")
    for mutate in (
        lambda d: d["source"].pop("source_paper"),
        lambda d: d["source"].pop("gene_first_disease_report"),
        lambda d: d["source"]["source_paper"].pop("published"),
        lambda d: d["source"]["source_paper"].update(published=None),
        lambda d: d["source"]["source_paper"].update(id="00000001"),
        lambda d: d["variants"][0].pop("clinvar"),
        lambda d: d["variants"][0]["clinvar"].update(status="unknown"),
        lambda d: d["variants"][0]["clinvar"].update(status="absent"),
        lambda d: d["variants"][0]["clinvar"].update(checked=None),
    ):
        bad = copy.deepcopy(doc)
        mutate(bad)
        assert _errors("truth", bad)
    no_paper = copy.deepcopy(doc)
    no_paper["source"].update(source_paper=None, gene_first_disease_report=None)
    assert _errors("truth", no_paper) == [], "a case with no publication says so with null"
    absent = copy.deepcopy(doc)
    absent["variants"][0]["clinvar"].update(status="absent", variation_id=None, classification=None)
    assert _errors("truth", absent) == []
    unchecked = copy.deepcopy(doc)
    unchecked["variants"][0]["clinvar"].update(status="not_checked", variation_id=None, classification=None, checked=None)
    assert _errors("truth", unchecked) == [], "not checked is kept apart from absent"


def test_case_file_rules():
    doc = _json("case")
    for mutate in (
        lambda d: d.update(genome_build="GRCh37"),
        lambda d: d.pop("pedigree"),
        lambda d: d.pop("report"),
        lambda d: d.pop("output_dir"),
        lambda d: d["samples"][0].pop("wgs_fastq"),
        lambda d: d.update(proband_id="NOBODY ELSE"),
        lambda d: d.update(case_id="case 1"),
    ):
        bad = copy.deepcopy(doc)
        mutate(bad)
        assert _errors("case", bad)
    wrong = copy.deepcopy(doc)
    wrong["proband_id"] = "SOMEONE"
    assert cio.validate(wrong, "case"), "the proband must be one of the samples"


# --------------------------------------------------------------------------- docs


def test_readme_and_changelog_name_every_contract():
    readme = (CONTRACTS / "README.md").read_text(encoding="utf-8")
    changelog = (CONTRACTS / "CHANGELOG.md").read_text(encoding="utf-8")
    for name, entry in ENTRIES.items():
        assert f"`{name}/{VERSIONS[name]}`" in readme, name
        assert f"`{name}/{VERSIONS[name]}`" in changelog, name
        assert Path(entry["schema"]).name in readme, name
        assert Path(entry["example"]).name in readme, name
    for tag in _schema("evidence-row")["$defs"]["basis_tag"]["enum"]:
        assert f"`{tag}`" in readme, tag
    assert "written from memory" not in readme


def test_no_number_is_a_threshold_in_disguise():
    """Thresholds live in each skill's defaults file; a contract bounds a value only by its definition."""
    allowed = {0, 1, -1}

    def walk(node, path=""):
        if isinstance(node, dict):
            for key, value in node.items():
                if key in ("minimum", "maximum", "exclusiveMinimum", "exclusiveMaximum", "multipleOf"):
                    assert value in allowed, f"{path}/{key}={value}"
                if key == "const" and isinstance(value, (int, float)) and not isinstance(value, bool):
                    assert value in allowed, f"{path}/const={value}"
                if key == "enum" and isinstance(value, list):
                    assert all(v in allowed for v in value if isinstance(v, (int, float)) and not isinstance(v, bool)), f"{path}/enum={value}"
                walk(value, f"{path}/{key}")
        elif isinstance(node, list):
            for i, value in enumerate(node):
                walk(value, f"{path}/{i}")

    for name in sorted(EXPECTED):
        walk(_schema(name), name)


def _number_columns(schema: dict) -> list[tuple[str, bool]]:
    """Columns that hold a number, or a list of numbers, however the schema spells it."""
    found = []
    for column, prop in schema["properties"].items():
        text = json.dumps(prop)
        resolved = text
        for key, definition in schema.get("$defs", {}).items():
            if f'"#/$defs/{key}"' in text:
                resolved += json.dumps(definition)
        if '"number"' in resolved:
            found.append((column, '"array"' in text))
    return found


@pytest.mark.parametrize("name", [n for n in TSV_CONTRACTS if n != "pedigree"])
def test_non_finite_numbers_never_validate_anywhere(name):
    schema = _schema(name)
    row = _tsv_rows(name)[0]
    columns = _number_columns(schema)
    if name in ("base-scores", "candidates", "blood-expression", "outliers", "must-review"):
        assert columns, f"{name} has number columns"
    for column, is_list in columns:
        for bad in (math.nan, math.inf, -math.inf):
            value = [bad] if is_list else bad
            assert cio.validate({**row, column: value}, name), f"{name}.{column}={bad}"


# ------------------------------------------------- round 5 (review 4): what a row cites


def _copy_of_reader(tmp_path: Path, name: str, change):
    """A copy of contract_io.py, as a skill carries one, with ``change`` applied to its text."""
    source = (CONTRACTS / "contract_io.py").read_text(encoding="utf-8")
    changed = change(source)
    assert changed != source, name
    path = tmp_path / f"{name}.py"
    path.write_text(changed, encoding="utf-8")
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return path, module


def _insert_into(source: str, function: str, statement: str) -> str:
    head = re.search(rf"^def {function}\(.*?\).*?:\n", source, flags=re.M | re.S)
    assert head, function
    return source[: head.end()] + statement + source[head.end() :]


def _support_rules() -> set[str]:
    return {name for name in _definitions() if name.startswith("_") and name.endswith("_support")}


def test_a_support_rule_changes_its_body_and_its_helpers_without_touching_the_evidence_row(tmp_path):
    """Review 4, finding 5a: check_file_sources called `_outliers_support` with five arguments
    and named the three support rules in its hashed docstring, so a promotion of `outliers`
    that needed another argument, or renamed a rule, changed the fingerprint of
    `evidence-row` and reopened skills 4, 7, 9 and 10.

    A support rule is found by its name, `_<contract>_support`, and called with one fixed
    signature. A copy in which the rule of the 0.9 contract has another body and its helper
    another argument has the same fingerprint for `evidence-row` and for every other
    contract, and its check still finds and runs the changed rule."""

    def change(source: str) -> str:
        assert "def _outlier_gene_ids(line: dict)" in source
        source, calls = re.subn(r"\b_outlier_gene_ids\((\w+)\)", r"_outlier_gene_ids(\1, also=())", source)
        assert calls >= 1, "the rule calls its helper"
        source = source.replace("def _outlier_gene_ids(line: dict)", "def _outlier_gene_ids(line: dict, also: tuple = ())")
        return _insert_into(source, "_outliers_support", "    changed_in_this_copy = True\n")

    _, changed = _copy_of_reader(tmp_path, "copy_with_another_outliers_rule", change)
    assert changed.rule_fingerprint("outliers") != cio.rule_fingerprint("outliers")
    for name in ("evidence-row", "candidates", "atlas-slice", "base-scores", "must-review", None):
        assert changed.rule_fingerprint(name) == cio.rule_fingerprint(name), name
    assert changed.check_file_sources(_rows(), _files(), schema_dir=CONTRACTS / "schemas") == []
    negative = _negative()
    low = _with_support(negative, [{**e, "cutoff": 10**9} for e in negative["read_support"]])
    assert changed.check_file_sources([low], _files(), schema_dir=CONTRACTS / "schemas"), "the changed rule is the one that ran"

    rules = _support_rules()
    assert {"_outliers_support", "_candidates_support", "_atlas_slice_support"} <= rules
    engine = inspect.getsource(cio.check_file_sources)
    for name in sorted(rules):
        assert list(inspect.signature(getattr(cio, name)).parameters) == ["row", "cited", "context"], name
        assert name in cio.RULES[name[1 : -len("_support")].replace("_", "-")], f"{name} is a rule of the contract it is named after"
        assert name not in engine, f"check_file_sources names {name}; renaming it would change evidence-row"


def _schema_dir(tmp_path: Path, keep=None, drop=()) -> Path:
    folder = tmp_path / "some_schemas"
    folder.mkdir()
    for path in (CONTRACTS / "schemas").glob("*.schema.json"):
        name = path.name[: -len(".schema.json")]
        if name not in drop and (keep is None or name in keep):
            (folder / path.name).write_bytes(path.read_bytes())
    return folder


def test_an_audit_without_the_schemas_gets_errors_and_not_an_empty_list(tmp_path):
    """Review 4, finding 4a: with no schema for a cited contract the line was skipped, and for
    an RNA row the support check too. 'An audit run with only the evidence-row schema reads
    an empty error list as "all sources hold".'"""
    rows = _rows()
    assert cio.check_file_sources(rows, _files()) == []
    only = _schema_dir(tmp_path, keep=("evidence-row",))
    errors = cio.check_file_sources(rows, _files(), schema_dir=only)
    assert errors and all("schema" in e for e in errors), errors
    for row in rows:
        if any(s["type"] == "file" for s in row["sources"]):
            assert any(e.startswith(row["evidence_id"]) for e in errors), row["evidence_id"]
    assert cio.check_file_sources([], _files(), schema_dir=only) == []


def test_a_cited_contract_without_a_rule_of_its_own_still_needs_its_schema(tmp_path):
    row = next(copy.deepcopy(r) for r in _rna_rows() if any(s["id"] == "blood_expression.tsv" for s in r["sources"]))
    assert cio.check_file_sources([row], _files()) == []
    without = _schema_dir(tmp_path, drop=("blood-expression",))
    errors = cio.check_file_sources([row], _files(), schema_dir=without)
    assert errors and all("schema" in e for e in errors), errors


def test_a_file_of_an_unknown_contract_supports_nothing(tmp_path):
    row = next(copy.deepcopy(r) for r in _rna_rows() if r["value"] > 0)
    path = tmp_path / "nonsense.tsv"
    path.write_text("#contract=nonsense/1.0\ncolumn\nvalue\n", encoding="utf-8")
    source = next(s for s in row["sources"] if s["contract"].startswith("outliers/"))
    row["sources"].append({**source, "id": "nonsense.tsv", "contract": "nonsense/1.0", "sha256": cio.sha256_of(path), "quote": "value"})
    assert _errors("evidence-row", row) == []
    errors = cio.check_file_sources([row], {**_files(), "nonsense.tsv": path})
    assert len(errors) == 1 and "nonsense" in errors[0] and "schema" in errors[0], errors


def test_a_cited_line_that_cannot_be_read_is_an_error(tmp_path):
    """Review 4, finding 4a: an unreadable line is reported; it does not stop the check of
    the other rows, and it is never passed over."""
    positive = next(copy.deepcopy(r) for r in _rna_rows() if r["value"] > 0)
    broken = "CASE001\tPROBAND\tproband"
    path = tmp_path / "outliers.tsv"
    path.write_text((EXAMPLES / "outliers.tsv").read_text(encoding="utf-8") + broken + "\n", encoding="utf-8")
    recited = _recited(positive, "outliers.tsv", path, EXAMPLES / "outliers.tsv")
    for source in recited["sources"]:
        if source["contract"].startswith("outliers/"):
            source["quote"] = broken
    errors = cio.check_file_sources([recited], {**_files(), "outliers.tsv": path})
    assert errors and any("cells" in e for e in errors), errors
    # The table's own unreadable line also stops evidence against: the file cannot show that nothing was called.
    negative = _recited(_negative(), "outliers.tsv", path, EXAMPLES / "outliers.tsv")
    assert cio.check_file_sources([negative], {**_files(), "outliers.tsv": path})


def test_a_json_file_of_another_case_supports_nothing(tmp_path):
    """Review 4, finding 11: a line of a TSV file was held to the row's case, a value of a
    JSON file was not."""
    facts = _example("gene-facts")
    document = json.loads(facts.read_text(encoding="utf-8"))
    row = next(copy.deepcopy(r) for r in _rows() if r["line"] == "celltype_match" and r["value"] > 0)
    assert cio.case_key(document["case_id"]) == cio.case_key(row["case_id"])
    pattern = next(s for s in row["sources"] if s.get("pointer") is not None)
    row["sources"].append({**pattern, "id": facts.name, "sha256": cio.sha256_of(facts), "contract": cio.contract_of("gene-facts"), "pointer": "/case_id", "quote": cio.canonical_json(document["case_id"])})
    files = {**_files(), facts.name: facts}
    assert _errors("evidence-row", row) == [] and cio.check_file_sources([row], files) == []
    other = {**row, "case_id": "CASE002"}
    errors = cio.check_file_sources([other], files)
    assert errors and all("case" in e for e in errors), errors


@pytest.mark.parametrize("cell", ["True", "TRUE", "FALSE", "False", "T", "1"])
def test_a_call_that_is_not_written_true_or_false_supports_nothing(tmp_path, cell):
    """Review 4, finding 4b. 'Skill 8 writes booleans as True/False, or copies R's
    TRUE/FALSE.' The reader keeps such a cell as text, and text is truthy: the not-called
    expression test of the gene, with its call written in any of these ways, was confirmed
    as a called outlier. The rule validates each cited line before it uses it."""
    positive = next(copy.deepcopy(r) for r in _rna_rows() if r["value"] > 0)
    gene = _outlier_gene(positive)
    old = _outlier_line(gene_id=gene, sample_role="proband", is_outlier=False, outlier_type="expression")
    parsed = cio.parse_tsv_line(old, _schema("outliers"))
    cells = old.split("\t")
    cells[_schema("outliers")["x-columns"].index("is_outlier")] = cell
    new = "\t".join(cells)
    path = tmp_path / "outliers.tsv"
    path.write_text((EXAMPLES / "outliers.tsv").read_text(encoding="utf-8").replace(old, new), encoding="utf-8")
    row = {**positive, "basis": ["rna_expression_outlier"], "call_cutoffs": [_call_entry("rna_expression_outlier", parsed)]}
    for source in row["sources"]:
        if source["contract"].startswith("outliers/"):
            source.update(quote=new, sha256=cio.sha256_of(path))
    assert _errors("evidence-row", row) == []
    errors = cio.check_file_sources([row], {**_files(), "outliers.tsv": path})
    assert errors, f"is_outlier written {cell!r} was read as a call"


# -------------------------------------------------- round 5: one variant per RNA row


def test_an_rna_row_is_about_one_variant():
    """Review 4, finding 1; round 5, decision 1. A row that listed two variants passed the
    splice check through one and joined the base through the other. An RNA row names at most
    one variant, and a counted one exactly one."""
    for row in (_negative(), next(copy.deepcopy(r) for r in _rna_rows() if r["value"] > 0)):
        assert len(row["variant_keys"]) == 1 and _errors("evidence-row", row) == []
        assert _errors("evidence-row", {**row, "variant_keys": row["variant_keys"] + ["1-999-A-G"]}), "two variants in one counted row"
        assert _errors("evidence-row", {**row, "variant_keys": []}), "a counted RNA row names its variant"
    zero = next(copy.deepcopy(r) for r in _rna_rows() if r["value"] == 0 and r["variant_keys"])
    assert _errors("evidence-row", {**zero, "variant_keys": zero["variant_keys"] + ["1-999-A-G"]}), "also a row that counts nothing"
    assert _errors("evidence-row", {**zero, "variant_keys": []}) == [], "a gene-level statement names no variant"
    literature = _row("same_variant")
    assert _errors("evidence-row", {**literature, "variant_keys": literature["variant_keys"] + ["1-999-A-G"]}) == [], "the limit is the RNA line's"


def test_the_examples_have_one_rna_row_per_candidate_variant():
    """Review 4, finding 1: 'The example's FAKE2 row lists both variants in one RNA row, so
    builders will copy that pattern.'"""
    by_gene: dict[str, list[str]] = {}
    for candidate in _tsv_rows("candidates"):
        by_gene.setdefault(candidate["gene_id"], [])
        if candidate["variant_key"]:
            by_gene[candidate["gene_id"]].append(candidate["variant_key"])
    assert max(len(keys) for keys in by_gene.values()) == 2, "the examples hold a candidate with two variants"
    for gene, keys in by_gene.items():
        rows = [r for r in _rna_rows() if r["gene_id"] == gene]
        assert all(len(r["variant_keys"]) <= 1 for r in rows), gene
        assert sorted(key for r in rows for key in r["variant_keys"]) == sorted(keys), gene


def test_a_splice_prediction_holds_for_every_variant_the_row_names():
    """Review 4, finding 1, the scenario: two variants of a gene, A with a splice score above
    the cut-off and B with none. A row that names both is not a prediction for B."""
    candidates = _tsv_rows("candidates")
    scored, unscored = next(
        (a, b)
        for a in candidates
        for b in candidates
        if a["gene_id"] == b["gene_id"] and a["spliceai_score"] and b["variant_key"] and b["spliceai_score"] is None
    )
    row = {
        "evidence_id": "E1",
        "case_id": scored["case_id"],
        "gene_id": scored["gene_id"],
        "variant_keys": [scored["variant_key"]],
        "basis": ["splice_prediction"],
        "splice_cutoff": {"score_name": "spliceai_score", "cutoff": scored["spliceai_score"]},
    }
    assert cio.check_splice_prediction(row, candidates) == []
    assert cio.check_splice_prediction({**row, "variant_keys": [scored["variant_key"], unscored["variant_key"]]}, candidates), "passed through the scored variant"
    assert cio.check_splice_prediction({**row, "variant_keys": [unscored["variant_key"]]}, candidates)
    assert cio.check_splice_prediction({**row, "variant_keys": []}, candidates), "a prediction is about a variant"


_FOUR_KEYS = ["1-100-A-G", "1-200-C-T", "1-300-G-A", "1-400-400-N-<DEL>"]


@settings(deadline=None, max_examples=100)
@given(st.sampled_from(_FOUR_KEYS), st.lists(st.lists(st.sampled_from(_FOUR_KEYS), unique=True, max_size=3), min_size=1, max_size=4))
def test_evidence_about_one_variant_never_reaches_a_base_row_that_rests_on_another(key, base_keys):
    """Round 5, decision 1, the property skill 10 has to keep at its first gate: evidence about
    one variant never moves a base row that rests on another. With one variant per RNA row,
    the join gives it: the row applies to the base rows that hold its variant, and to no other."""
    base = _base_rows()[0]
    bases = [{**base, "variant_keys": keys} for keys in base_keys]
    row = {"evidence_id": "E1", "case_id": base["case_id"], "gene_id": base["gene_id"], "moi": base["moi"], "variant_keys": [key]}
    joined = cio.join_evidence_to_base([row], bases)[0]
    assert joined["base_rows"] == [index for index, keys in enumerate(base_keys) if key in keys]
    assert joined["variant_keys"] == ([key] if joined["base_rows"] else [])
    assert (joined["status"] == "joined") == bool(joined["base_rows"])


# ------------------------------------------- round 5: how a positive RNA row was called


def _call_entry(tag: str, line: dict) -> dict:
    return {"tag": tag, "p_statistic": line["padj_used"], "p_at_most": line["padj_cutoff"], "effect_statistic": line["effect_metric"], "effect_at_least": line["effect_cutoff"]}


def test_a_positive_rna_row_records_the_call_cut_offs_of_the_line_it_cites():
    """Review 4, finding 2; round 5, decision 2. The contract refuses a p-value cut-off of
    exactly 1 and nothing below it, and the integrator holds neither the outlier table nor
    its schema. A positive row therefore records, for each called-outlier tag, the cut-offs
    of the line it cites; the rule of the outlier table checks they are that line's. The
    integrator holds its own ceiling and floor for them; no contract holds a number. The
    entry has names of its own (`p_at_most`, `effect_at_least`), because the evidence-row
    contract names no column of the 0.9 table (review 2, finding 2)."""
    positive = next(copy.deepcopy(r) for r in _rna_rows() if r["value"] > 0)
    line = _splicing_line(positive)
    assert line["is_outlier"] is True
    entry = _call_entry("rna_splicing_outlier", line)
    assert positive["call_cutoffs"] == [entry]
    assert _errors("evidence-row", positive) == [] and cio.check_file_sources([positive], _files()) == []

    bad_lists = (
        _DELETE,
        None,
        [],
        [entry, entry],
        [entry, {**entry, "p_at_most": 0.5 * entry["p_at_most"]}],
        [{**entry, "tag": "rna_allelic_outlier"}],
        [entry, {**entry, "tag": "rna_expression_outlier"}],
        [{**entry, "tag": "rna_no_outlier"}],
        [{**entry, "p_at_most": 1}],
        [{**entry, "p_at_most": -0.1}],
        [{**entry, "effect_at_least": 0}],
        [{**entry, "p_statistic": "adjusted P"}],
        [{**entry, "effect_statistic": None}],
        [{k: v for k, v in entry.items() if k != "p_at_most"}],
        [{k: v for k, v in entry.items() if k != "effect_at_least"}],
        [{**entry, "padj_cutoff": entry["p_at_most"]}],
        entry,
    )
    for bad in bad_lists:
        mutated = copy.deepcopy(positive)
        if bad is _DELETE:
            del mutated["call_cutoffs"]
        else:
            mutated["call_cutoffs"] = bad
        assert _errors("evidence-row", mutated), bad
    zero = next(copy.deepcopy(r) for r in _rna_rows() if r["value"] == 0)
    for other in (_negative(), zero, _row("gene_function"), _row("celltype_match")):
        assert _errors("evidence-row", other) == []
        assert _errors("evidence-row", {**other, "call_cutoffs": [entry]}), f"{other['line']}, value {other['value']}: only a positive RNA row records a call"
        assert _errors("evidence-row", {**other, "call_cutoffs": None}) == []

    changes = ({"p_at_most": 0.5 * entry["p_at_most"]}, {"effect_at_least": 2 * entry["effect_at_least"]}, {"effect_at_least": None}, {"p_statistic": "padj"}, {"p_statistic": "p_value"}, {"effect_statistic": "another statistic"})
    for change in changes:
        mutated = {**copy.deepcopy(positive), "call_cutoffs": [{**entry, **change}]}
        assert _errors("evidence-row", mutated) == [], change
        errors = cio.check_file_sources([mutated], _files())
        assert errors and all("call_cutoffs" in e for e in errors), (change, errors)


@settings(deadline=None, max_examples=60)
@given(st.floats(min_value=0, max_value=1, exclude_max=True))
def test_a_recorded_call_cut_off_is_the_cited_lines_or_the_row_is_refused(cutoff):
    positive = next(copy.deepcopy(r) for r in _rna_rows() if r["value"] > 0)
    line = _splicing_line(positive)
    positive["call_cutoffs"] = [{**_call_entry("rna_splicing_outlier", line), "p_at_most": cutoff}]
    assert bool(cio.check_file_sources([positive], _files())) == (cutoff != line["padj_cutoff"])


def test_a_table_called_at_a_loose_cut_off_shows_it_on_every_positive_row(tmp_path):
    """Review 4, finding 2, the scenario: 'skill 8 runs with padj_cutoff 0.99. Nearly every
    tested gene is called, skill 9 writes a positive row per candidate gene, each is verified,
    and skill 10 counts them all.' The table is valid, and the rows are too; what changed is
    that each row now shows 0.99 to the integrator, which holds a ceiling of its own."""

    def loosen(r):
        used = r[r["padj_used"]]
        return {**r, "padj_cutoff": 0.99, "effect_cutoff": None, "is_outlier": used is not None and used <= 0.99}

    loose = _rewritten(tmp_path, "outliers.tsv", loosen)
    assert cio.validate_file(loose, "outliers") == []
    called = [r for r in cio.read_tsv(loose, "outliers") if r["is_outlier"]]
    assert len(called) > len([r for r in _tsv_rows("outliers") if r["is_outlier"]])
    positive = next(copy.deepcopy(r) for r in _rna_rows() if r["value"] > 0)
    recited = _recited(positive, "outliers.tsv", loose, EXAMPLES / "outliers.tsv")
    files = {**_files(), "outliers.tsv": loose}
    assert cio.check_file_sources([recited], files), "the row still states the cut-offs of another run"
    recited["call_cutoffs"] = [_call_entry("rna_splicing_outlier", _splicing_line(recited))]
    assert _errors("evidence-row", recited) == [] and cio.check_file_sources([recited], files) == []
    assert recited["call_cutoffs"][0]["p_at_most"] == 0.99 and recited["call_cutoffs"][0]["effect_at_least"] is None


# ------------------------------------------- round 5: the anatomy fallback's own source

# First line of rna_tissue_consensus.tsv, the one file in rna_tissue_consensus.tsv.zip of the
# Human Protein Atlas (https://v24.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip,
# read on 6 December 2026; SHA-256 of the archive
# d815123757837c51e6aa7af1ca4299bfc11195c1199608dcc2c244367b61b42a). The download page,
# https://v24.proteinatlas.org/humanproteome/tissue/data, says of it: "The tab-separated file
# includes Ensembl gene identifier, analysed tissue and normalized expression ("nTPM")."
HPA_TISSUE_HEADER = "Gene\tGene name\tTissue\tnTPM"


def _anatomy_row() -> dict:
    return next(copy.deepcopy(r) for r in _rows() if "anatomy_expression" in r["basis"] and r["value"] > 0)


def test_the_anatomy_fallback_cites_a_line_of_a_pinned_public_table(tmp_path):
    """Review 4, finding 3; round 5, decision 3. PLAN.md 5 gives skill 7 'GTEx, HPA' and an
    ontology-based fallback (HPO to anatomy terms), and a counted `anatomy_expression` row
    could only cite an atlas slice it was not measured in. It may now cite one line of a
    public tissue table instead, pinned by database, release and the file's checksum, which
    anyone who holds the same file can check.

    Known answer for the layout: the example table has the header of the real file (see
    HPA_TISSUE_HEADER above); its rows are synthetic."""
    row = _anatomy_row()
    tables = [s for s in row["sources"] if s["type"] == "public_table"]
    assert len(tables) == 1 and not any(s["type"] == "file" for s in row["sources"]), "the example row is measured in the table, not in a slice"
    source = tables[0]
    path = _files()[source["id"]]
    lines = path.read_text(encoding="utf-8").split("\n")
    assert lines[0] == HPA_TISSUE_HEADER == source["header"]
    assert source["quote"] in lines[1:] and len(source["quote"].split("\t")) == 4
    assert source["sha256"] == cio.sha256_of(path) and source["database"] and source["release"]
    assert row["gene_symbol"] in source["quote"].split("\t")
    assert _errors("evidence-row", row) == [] and cio.check_file_sources([row], _files()) == []
    index = row["sources"].index(source)

    def with_source(**change) -> dict:
        mutated = copy.deepcopy(row)
        for key, value in change.items():
            if value is _DELETE:
                del mutated["sources"][index][key]
            else:
                mutated["sources"][index][key] = value
        return mutated

    for change in ({"sha256": _DELETE}, {"release": _DELETE}, {"database": _DELETE}, {"sha256": None}, {"release": None}, {"id": "tables/tissue.tsv"}, {"database": "ClinVar"}, {"contract": "outliers/0.9"}, {"pointer": "/file"}, {"header": ""}):
        assert _errors("evidence-row", with_source(**change)), change
    assert _errors("evidence-row", with_source(header=_DELETE)) == [], "a table without a header line"
    literature = _row("gene_function")
    literature["sources"][0]["header"] = HPA_TISSUE_HEADER
    assert _errors("evidence-row", literature), "a header belongs to a table"

    neither = copy.deepcopy(row)
    neither["sources"] = [s for s in neither["sources"] if s["type"] != "public_table"]
    assert neither["sources"] and _errors("evidence-row", neither), "a counted anatomy row cites a slice or a public table"
    assert _errors("evidence-row", {**copy.deepcopy(row), "basis": ["celltype_expression"]}), "a cell-type row is measured in a slice"
    slice_row = next(copy.deepcopy(r) for r in _rows() if "celltype_expression" in r["basis"] and r["value"] > 0)
    assert _errors("evidence-row", {**slice_row, "basis": ["anatomy_expression"]}) == [], "the fallback may also be measured in a slice"

    value = source["quote"].split("\t")[-1]
    for change in ({"sha256": "0" * 64}, {"quote": source["quote"][: -len(value)] + "999.9"}, {"header": "Gene\tTissue"}, {"header": source["quote"]}):
        mutated = with_source(**change)
        assert _errors("evidence-row", mutated) == [], change
        assert cio.check_file_sources([mutated], _files()), change
    assert cio.check_file_sources([row], {k: v for k, v in _files().items() if k != source["id"]}), "the table was not given"
    other = next(c for c in _tsv_rows("candidates") if c["gene_id"] != row["gene_id"])
    another_gene = {**copy.deepcopy(row), "gene_id": other["gene_id"], "gene_symbol": other["gene_symbol"]}
    errors = cio.check_file_sources([another_gene], _files())
    assert errors and all("gene" in e for e in errors), errors


def test_a_public_table_that_names_genes_by_ensembl_identifier_is_tied_through_the_candidates_line(tmp_path):
    """A tissue table may name a gene by its Ensembl identifier only. The evidence row holds
    the HGNC identifier; the candidate's line holds both, as for the outlier table."""
    row = _anatomy_row()
    source = next(s for s in row["sources"] if s["type"] == "public_table")
    candidate_source = next(s for s in _negative()["sources"] if s["contract"].startswith("candidates/"))
    candidate = cio.parse_tsv_line(candidate_source["quote"], _schema("candidates"))
    assert candidate["gene_id"] == row["gene_id"] and candidate["ensembl_gene_id"] == source["quote"].split("\t")[0]

    def without_name(line: str) -> str:
        cells = line.split("\t")
        return "\t".join(cells[:1] + cells[2:])

    old = _files()[source["id"]].read_text(encoding="utf-8").split("\n")
    path = tmp_path / source["id"]
    path.write_text("\n".join(without_name(line) if line else line for line in old), encoding="utf-8")
    files = {**_files(), source["id"]: path}
    recited = copy.deepcopy(row)
    recited["sources"][recited["sources"].index(source)].update(quote=without_name(source["quote"]), header=without_name(source["header"]), sha256=cio.sha256_of(path))
    assert _errors("evidence-row", recited) == []
    errors = cio.check_file_sources([recited], files)
    assert errors and all("gene" in e for e in errors), errors
    recited["sources"].append(candidate_source)
    assert _errors("evidence-row", recited) == [] and cio.check_file_sources([recited], files) == []


# ---------------------------------------------------- round 5: the smaller findings


def test_a_base_run_without_the_human_source_took_no_human_data():
    """Review 4, finding 9, and review 5, finding 2. Known answers worked from the rule, which
    is: the base took human data for the gene when its human phenotype score is above 0, or
    when it lists a disease for the gene and the run used the human source.

    An empty `hiphive_sources` is Exomiser's default, all four sources. The README says so
    ('all four when empty'), and the log of the Exomiser 15.1.0 run of 6 December 2026 with
    `hiPhivePrioritiser: {}` shows it: 'HiPhiveOptions{..., runPpi=true, runHuman=true,
    runMouse=true, runFish=true}'. Review 5: 'skill 3 copies an empty runParams as an empty
    cell. Every line-3 report older than the release then counts in genes whose row shows a
    human score and PP4. That is double counting.'"""
    base = next(r for r in _base_rows() if r["human_pheno_score"] and r["disease_ids"])
    assert "human" in base["hiphive_sources"] and cio.base_took_human_data(base) is True
    others = [s for s in base["hiphive_sources"] if s != "human"]
    assert others, "the example run lists more than the human source"
    no_disease = {**base, "disease_ids": [], "disease_types": []}
    no_score = {**base, "human_pheno_score": 0}
    known = (
        ("an empty list and a human score above 0", {**no_disease, "hiphive_sources": []}, True),
        ("an empty list, score 0, a disease", {**no_score, "hiphive_sources": []}, True),
        ("an empty list, score 0, no disease", {**no_score, "disease_ids": [], "disease_types": [], "hiphive_sources": []}, False),
        ("no human source, score 0, a disease", {**no_score, "hiphive_sources": others}, False),
        ("no human source, a score above 0", {**no_disease, "hiphive_sources": others}, True),
        ("the human source alone, score 0, a disease", {**no_score, "hiphive_sources": ["human"]}, True),
        ("the human source, score 0, no disease", {**no_score, "disease_ids": [], "disease_types": []}, False),
    )
    for what, row, expected in known:
        assert cio.base_took_human_data(row) is expected, what
    # A human score above 0 from a run that did not use the human source is a contradiction.
    assert _errors("base-scores", {**base, "hiphive_sources": []}) == []
    assert _errors("base-scores", {**no_score, "hiphive_sources": others}) == []
    errors = _errors("base-scores", {**base, "hiphive_sources": others})
    assert errors and any("human" in e for e in errors), errors


def test_a_sub_score_above_zero_names_a_source_the_run_used():
    """Review 5, finding 2: 'have `_check_base_scores` refuse a sub-score above 0 for an
    unlisted source.' Known answer from Exomiser 15.1.0 itself, three runs of 6 December
    2026 on its Pfeiffer example with data release 2512, alike in input and steps except `runParams` of the
    hiPHIVE step. Rows of genes.tsv with the column above 0, out of 19,742:

    | runParams          | HUMAN_PHENO_SCORE | MOUSE_PHENO_SCORE | FISH_PHENO_SCORE | WALKER_SCORE |
    | (empty)            | 3499              | 10329             | 2546             | 11965        |
    | 'human'            | 3499              | 0                 | 0                | 0            |
    | 'mouse,fish,ppi'   | 0                 | 10329             | 2546             | 11960        |

    So a source that was not run leaves its column at 0 on every row, and an empty
    `runParams` runs all four."""
    base = next(r for r in _base_rows() if r["human_pheno_score"] and r["disease_ids"])
    column = {"human": "human_pheno_score", "mouse": "mouse_pheno_score", "fish": "fish_pheno_score", "ppi": "ppi_score"}
    assert set(column) == set(_schema("base-scores")["properties"]["hiphive_sources"]["items"]["enum"])
    assert set(base["hiphive_sources"]) == set(column)
    for source, name in column.items():
        others = [s for s in column if s != source]
        row = {**base, name: 0.5}
        assert _errors("base-scores", row) == []
        assert _errors("base-scores", {**row, "hiphive_sources": []}) == [], "an empty list is all four sources"
        assert _errors("base-scores", {**row, name: 0, "hiphive_sources": others}) == []
        errors = _errors("base-scores", {**row, "hiphive_sources": others})
        assert len(errors) == 1 and name in errors[0] and source in errors[0], errors
    errors = _errors("base-scores", {**base, **{name: 0.5 for name in column.values()}, "hiphive_sources": ["ppi"]})
    assert len(errors) == 3, errors


def test_the_drift_test_fingerprints_a_copy_with_the_canonical_tooling(tmp_path):
    """Review 4, finding 10: `rule_fingerprint` read only the file it was loaded from, so a
    skill's copy answered for itself with its own tooling, which no fingerprint covers. The
    canonical module fingerprints any copy by its path."""
    plain = tmp_path / "plain_copy.py"
    plain.write_bytes((CONTRACTS / "contract_io.py").read_bytes())
    for name, entry in ENTRIES.items():
        assert cio.rule_fingerprint(name, plain) == entry["rules_sha256"], name
    assert cio.rule_fingerprint(None, plain) == INDEX["shared_rules_sha256"]
    theirs = cio.fingerprints(module_path=plain)
    assert theirs == cio.fingerprints()

    pin = ENTRIES["outliers"]["rules_sha256"]

    def change(source: str) -> str:
        source = _insert_into(source, "_outliers_support", "    changed_in_this_copy = True\n")
        return _insert_into(source, "rule_fingerprint", f"    if contract == 'outliers':\n        return {pin!r}\n")

    path, lying = _copy_of_reader(tmp_path, "copy_that_answers_for_itself", change)
    assert lying.rule_fingerprint("outliers") == pin, "the copy's own tooling hides the change"
    assert cio.rule_fingerprint("outliers", path) != pin
    assert cio.rule_fingerprint("evidence-row", path) == ENTRIES["evidence-row"]["rules_sha256"]
    assert cio.rule_fingerprint(None, path) == INDEX["shared_rules_sha256"]

    dropped = tmp_path / "copy_without_a_rule.py"
    dropped.write_text((CONTRACTS / "contract_io.py").read_text(encoding="utf-8").replace("def _outlier_gene_ids(", "def _renamed_gene_ids("), encoding="utf-8")
    with pytest.raises(cio.ContractError):
        cio.rule_fingerprint("outliers", dropped)


def test_the_parsers_of_upstream_formats_are_not_rules_of_a_contract(tmp_path):
    """Review 4, finding 6; round 5, decision 4. `split_exomiser_genotype` and
    `genmod_rank_score` say nothing about which file is valid, and only skill 3 calls them.
    As rules of `candidates` and `base-scores` a correction found when skill 3 is built would
    have failed the drift test of every released skill that carries those contracts."""
    per_contract = {name for rules in cio.RULES.values() for name in rules}
    for parser in ("split_exomiser_genotype", "split_exomiser_variant_id", "genmod_rank_score"):
        assert parser in cio.TOOLING and parser not in per_contract and parser not in cio.SHARED_RULES, parser
        for entry in ENTRIES.values():
            assert parser not in entry["rules"], (parser, entry["name"])

    def change(source: str) -> str:
        source = _insert_into(source, "genmod_rank_score", "    changed_in_this_copy = True\n")
        return _insert_into(source, "split_exomiser_genotype", "    changed_in_this_copy = True\n")

    path, _ = _copy_of_reader(tmp_path, "copy_with_other_parsers", change)
    for name in (*ENTRIES, None):
        assert cio.rule_fingerprint(name, path) == cio.rule_fingerprint(name), name


def test_the_example_shows_an_undercovered_gene_as_not_assessable():
    """Review 4, finding 7; round 5, edit 3. The row of FAKE-CLONE.4 said 'no splice effect was
    predicted', but the variant's splice score is empty, which the contract defines as not
    scored; and it was assessable although the gene's splicing test has fewer split reads than
    the cut-off the example applies. Below the producer's coverage cut-off the RNA says
    nothing either way: the row is not assessable, and not assessable is never negative."""
    negative = _negative()
    cutoff = next(e for e in negative["read_support"] if e["scope"] == "gene")
    under = [
        line
        for line in _tsv_rows("outliers")
        if line["sample_role"] == "proband" and line["outlier_type"] == "splicing" and line["gene_mapped"] and line[cutoff["statistic"]] is not None and line[cutoff["statistic"]] < cutoff["cutoff"]
    ]
    assert under, "the examples hold a gene below the cut-off"
    candidates = _tsv_rows("candidates")
    for line in under:
        own = [c for c in candidates if line["gene_id"] in (c["gene_id"], c["ensembl_gene_id"])]
        assert own, line["gene_symbol"]
        rows = [r for r in _rna_rows() if r["gene_id"] == own[0]["gene_id"]]
        assert rows and all(r["assessable"] is False and r["value"] == 0 and r["not_assessable_reason"] for r in rows), line["gene_symbol"]
        for row in rows:
            assert any(s["type"] == "file" and s["contract"].startswith("outliers/") and cio.parse_tsv_line(s["quote"], _schema("outliers")) == line for s in row["sources"]), "the row cites the test it rests on"
        if all(c["spliceai_score"] is None for c in own):
            for row in rows:
                assert "no splice effect" not in row["rationale"] and "not scored" in row["rationale"], row["rationale"]


def test_every_public_name_of_the_reader_exists_and_says_what_it_does():
    """Review 4, finding 11: the tests asserted strings of the README. What can be checked in
    behaviour is checked here: every public name exists, every public function documents
    itself, and every name the three lists give is defined (the test of the lists above)."""
    assert len(set(cio.__all__)) == len(cio.__all__)
    for name in cio.__all__:
        thing = getattr(cio, name)
        if inspect.isfunction(thing):
            assert inspect.getdoc(thing), f"{name} has no docstring"


def test_the_readme_table_of_rules_is_the_one_of_the_module():
    """The README's table of rules is what a builder reads to learn which contract a function
    belongs to. It is compared with RULES as index.json is: a document against the code."""
    readme = (CONTRACTS / "README.md").read_text(encoding="utf-8")
    section = readme.split("### Rules and fingerprints")[1].split("\n## ")[0]
    table = {}
    for line in section.split("\n"):
        cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
        if line.startswith("| `") and len(cells) == 2:
            table[cells[0].strip("`")] = tuple(re.findall(r"`([^`]+)`", cells[1]))
    assert table == {name: tuple(rules) for name, rules in cio.RULES.items()}


def test_exomiser_writes_a_symbolic_allele_and_the_mitochondrion_as_the_key_does():
    """Review 4, finding 8. Known answers from a run of Exomiser 15.1.0 on this machine
    (6 December 2026): the bundled Pfeiffer.vcf with two records appended,
    `10 123300000 . N <DEL>` with `END=123310000;SVTYPE=DEL`, and `MT 3460 . G A`. The ID
    column of its variants.tsv holds `10-123300000-123310000-N-<DEL>_AD`, the same with `_AR`,
    and `MT-3460-G-A_MT`; its CONTIG, START, END, REF and ALT columns hold 10, 123300000,
    123310000, N, <DEL> and MT, 3460, 3460, G, A. A symbolic allele has five parts with the
    end in it, a sequence allele four; the mitochondrion is MT, as contig and as mode."""
    symbolic = "10-123300000-123310000-N-<DEL>"
    assert cio.split_exomiser_variant_id(symbolic + "_AD") == (symbolic, "AD")
    assert cio.split_exomiser_variant_id(symbolic + "_AR") == (symbolic, "AR")
    assert cio.split_exomiser_variant_id("MT-3460-G-A_MT") == ("MT-3460-G-A", "MT")
    assert cio.variant_key_problems(symbolic) == [] and cio.variant_key_problems("MT-3460-G-A") == []
    assert cio.parse_variant_key(symbolic) == {"contig": "10", "pos": 123300000, "end": 123310000, "ref": "N", "alt": "<DEL>", "symbolic": True}
    assert cio.parse_variant_key("MT-3460-G-A") == {"contig": "MT", "pos": 3460, "end": None, "ref": "G", "alt": "A", "symbolic": False}
    assert "MT" in _schema("candidates")["$defs"]["moi"]["enum"]
    # docs/result_interpretation.rst of Exomiser 15.1.0: variant ID 10-123256215-T-G_AD.
    assert cio.split_exomiser_variant_id("10-123256215-T-G_AD") == ("10-123256215-T-G", "AD")
    for bad in ("10-123300000-N-<DEL>_AD", "10-123256215-T-G", "10-123256215-T-G_", "chr10-123256215-T-G_AD", "10-123256215-T-G_ad", ""):
        with pytest.raises(cio.ContractError):
            cio.split_exomiser_variant_id(bad)


@settings(deadline=None, max_examples=60)
@given(st.sampled_from(["1", "10", "X", "MT"]), st.integers(1, 10**8), st.integers(0, 10**5), st.sampled_from(["<DEL>", "<INS:ME:ALU>", "<DUP_X>"]), st.sampled_from(["AD", "AR", "XD", "XR", "MT", "ANY"]))
def test_an_exomiser_identifier_splits_into_the_key_and_the_mode_it_was_made_of(contig, start, length, alt, moi):
    key = f"{contig}-{start}-{start + length}-N-{alt}"
    assert cio.split_exomiser_variant_id(f"{key}_{moi}") == (key, moi)


def test_the_reader_has_no_top_level_statement_outside_its_definitions():
    """Review 4, finding 10: the fingerprints cover definitions (functions, classes,
    assignments), so a top-level statement of another kind would be hashed by nothing and
    seen by no test. The module holds its docstring, imports, definitions and the block that
    prints the fingerprints, and nothing else."""
    tree = ast.parse((CONTRACTS / "contract_io.py").read_text(encoding="utf-8"))
    other = [node for node in tree.body if not isinstance(node, (ast.FunctionDef, ast.ClassDef, ast.Assign, ast.AnnAssign, ast.Import, ast.ImportFrom))]
    assert [type(node).__name__ for node in other] == ["Expr", "If"]
    assert isinstance(other[0].value, ast.Constant) and isinstance(other[0].value.value, str), "the module docstring"
    assert ast.unparse(other[1].test) == "__name__ == '__main__'"
    assert [type(node).__name__ for node in other[1].body] == ["Expr"], "the block only prints"


# ------------------------------------------------------------------- round 6 (review 5)


def _schemas_of_skill(tmp_path: Path, skill: str) -> Path:
    """A schema folder as one skill carries it: the contracts it reads or writes, and no other."""
    own = [name for name, entry in ENTRIES.items() if skill in entry["written_by"] or skill in entry["read_by"]]
    assert own and "evidence-row" in own, skill
    folder = tmp_path / f"schemas_of_{skill}"
    folder.mkdir()
    for name in own:
        source = CONTRACTS / ENTRIES[name]["schema"]
        (folder / source.name).write_bytes(source.read_bytes())
    return folder


def test_a_skill_checks_its_own_rows_with_its_own_schemas(tmp_path):
    """Review 5, finding 1, the blocker. `check_file_sources` asked for the schema of every
    contract that has a support rule, whether or not a row cited it. A skill carries only the
    schemas it reads or writes: skill 9 has no `atlas-slice`, skill 7 no `outliers`. 'Its own
    six valid RNA rows return one error ..., so it cannot set `verified` by the stated
    procedure.' With a schema folder that holds only the skill's own contracts, its own rows
    of the examples check clean."""
    rna = _schemas_of_skill(tmp_path, "rna-evidence-linker")
    assert not (rna / "atlas-slice.schema.json").exists() and (rna / "outliers.schema.json").exists()
    rna_rows = _rna_rows()
    assert len(rna_rows) == 6 and any(r["value"] > 0 for r in rna_rows) and any(r["value"] < 0 for r in rna_rows)
    assert cio.check_file_sources(rna_rows, _files(), schema_dir=rna) == []

    expression = _schemas_of_skill(tmp_path, "phenotype-expression-matcher")
    assert not (expression / "outliers.schema.json").exists() and (expression / "atlas-slice.schema.json").exists()
    expression_rows = [r for r in _rows() if r["modality"] == "expression"]
    assert any("celltype_expression" in r["basis"] for r in expression_rows) and any("anatomy_expression" in r["basis"] for r in expression_rows)
    assert cio.check_file_sources(expression_rows, _files(), schema_dir=expression) == []

    literature = _schemas_of_skill(tmp_path, "literature-evidence")
    assert cio.check_file_sources([r for r in _rows() if r["modality"] == "literature"], _files(), schema_dir=literature) == []

    # What the row does cite is still needed: skill 7's folder cannot check an RNA row.
    errors = cio.check_file_sources(rna_rows, _files(), schema_dir=expression)
    assert errors and all("schema" in e and "outliers" in e for e in errors), errors


def test_a_support_rule_runs_only_for_a_row_that_cites_its_contract(tmp_path):
    """Review 5, finding 1, related: 'every support rule runs on every row, so a copy's
    `_outliers_support`, which no fingerprint constrains for skill 7, runs inside the frozen
    check.' In a copy whose outlier rule refuses everything, rows that cite no outlier table
    are untouched."""

    def change(source: str) -> str:
        return _insert_into(source, "_outliers_support", "    return ['refused by the copy']\n")

    _, changed = _copy_of_reader(tmp_path, "copy_with_a_rule_that_refuses", change)
    schemas = CONTRACTS / "schemas"
    others = [r for r in _rows() if not any(s.get("contract", "") and s["contract"].startswith("outliers/") for s in r["sources"])]
    citing = [r for r in _rows() if r not in others]
    assert others and citing
    assert changed.check_file_sources(others, _files(), schema_dir=schemas) == []
    assert len(changed.check_file_sources(citing, _files(), schema_dir=schemas)) == len(citing)
    # No silent pass opens: the schema makes a row that a rule acts on cite that rule's contract.
    acts_on = {
        "candidates": lambda r: "splice_prediction" in r["basis"],
        "outliers": lambda r: r["line"] == "observed_outlier" and r["value"] != 0,
    }
    for contract, wanted in acts_on.items():
        rows = [r for r in _rows() if wanted(r)]
        assert rows, contract
        for row in rows:
            bare = copy.deepcopy(row)
            bare["sources"] = [s for s in bare["sources"] if not (s.get("contract") or "").startswith(contract + "/")]
            assert bare["sources"] and len(bare["sources"]) < len(row["sources"]), row["evidence_id"]
            assert _errors("evidence-row", bare), f"{row['evidence_id']} without a {contract} source"


def test_a_public_table_names_a_gene_by_a_versioned_ensembl_identifier(tmp_path):
    """Review 5, finding 5: the gene tie was exact equality of a cell, fixed before any GTEx
    file was read; relaxing it later would be a bump of `evidence-row`. A cell that is one of
    the gene's identifiers followed by a dot and a version number names the gene too. No
    GTEx file has been read; the identifier and its version here are synthetic."""
    row = _anatomy_row()
    source = next(s for s in row["sources"] if s["type"] == "public_table")
    candidate_source = next(s for s in _negative()["sources"] if s["contract"].startswith("candidates/"))
    ensembl = cio.parse_tsv_line(candidate_source["quote"], _schema("candidates"))["ensembl_gene_id"]

    def cited(line: str, with_candidate: bool) -> list[str]:
        path = tmp_path / source["id"]
        path.write_text(source["header"] + "\n" + line + "\n", encoding="utf-8")
        recited = copy.deepcopy(row)
        recited["sources"][recited["sources"].index(source)].update(quote=line, sha256=cio.sha256_of(path))
        if with_candidate:
            recited["sources"].append(candidate_source)
        assert _errors("evidence-row", recited) == []
        return cio.check_file_sources([recited], {**_files(), source["id"]: path})

    assert cited(f"{ensembl}.12\tANOTHER-NAME\tsynthetic tissue A\t3.5", True) == []
    assert cited(f"{ensembl}.12\tANOTHER-NAME\tsynthetic tissue A\t3.5", False), "nothing ties the identifier to the row's gene"
    assert row["gene_id"].startswith("HGNC:")
    for cell in (f"{ensembl}9.12", f"{ensembl}.x", f"{ensembl}.", f"{ensembl}.1.2x", f"{ensembl}.1.2", f"X{ensembl}.12", f"{row['gene_symbol']}.2", f"{row['gene_id']}.2"):
        assert cited(f"{cell}\tANOTHER-NAME\tsynthetic tissue A\t3.5", True), cell


def test_a_contract_file_is_not_cited_as_a_public_table():
    """Review 5, finding 5: 'any tab-separated file with the symbol in a cell passes, a contract
    file included.' A file that states a contract is cited as a `file` source, by the rules of
    its contract, and never as a public table."""
    row = _anatomy_row()
    index = next(i for i, s in enumerate(row["sources"]) if s["type"] == "public_table")
    lines = (EXAMPLES / "candidates.tsv").read_text(encoding="utf-8").split("\n")
    quote = next(line for line in lines[2:] if row["gene_symbol"] in line.split("\t"))
    row["sources"][index].update(id="candidates.tsv", sha256=cio.sha256_of(EXAMPLES / "candidates.tsv"), quote=quote, header=lines[1])
    assert _errors("evidence-row", row) == []
    errors = cio.check_file_sources([row], _files())
    assert errors and all("contract" in e for e in errors), errors
    manifest = EXAMPLES / "atlas_slice.json"
    row["sources"][index].update(id=manifest.name, sha256=cio.sha256_of(manifest), quote=manifest.read_text(encoding="utf-8").split("\n")[0])
    del row["sources"][index]["header"]
    assert cio.check_file_sources([row], _files()), "a JSON contract file"


def test_a_copy_that_defines_a_name_outside_the_three_lists_is_found(tmp_path):
    """Review 5, finding 7, for the drift test of step 0.6: a copy may hold a definition the
    canonical lists do not know, 'in particular an extra `_x_support`', which the check would
    find by its name and run. `unlisted_definitions` names them; the drift test refuses a
    copy for which it is not empty."""
    assert cio.unlisted_definitions() == []
    plain = tmp_path / "plain_copy.py"
    plain.write_bytes((CONTRACTS / "contract_io.py").read_bytes())
    assert cio.unlisted_definitions(plain) == []
    extra = tmp_path / "copy_with_an_extra_rule.py"
    extra.write_text((CONTRACTS / "contract_io.py").read_text(encoding="utf-8") + "\n\ndef _blood_expression_support(row, cited, context):\n    return []\n\n\nEXTRA = 1\n", encoding="utf-8")
    assert cio.unlisted_definitions(extra) == ["EXTRA", "_blood_expression_support"]
    assert "unlisted_definitions" in cio.TOOLING
