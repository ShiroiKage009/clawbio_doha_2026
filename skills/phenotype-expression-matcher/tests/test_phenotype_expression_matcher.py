"""phenotype-expression-matcher end to end, on the synthetic demo and on small variations
of it written by the tests."""

from __future__ import annotations

import hashlib
import importlib.util
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from inline_snapshot import snapshot

SKILL_DIR = Path(__file__).resolve().parent.parent
DEMO = SKILL_DIR / "demo"
SCHEMAS = SKILL_DIR / "schemas"
DISCLAIMER = "ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses."


def _load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


pem = _load("phenotype_expression_matcher")
cio = _load("pem_contract_io")

CELL_TYPES = [("CL:9999999", "synthetic cell type A"), ("CL:9999998", "synthetic cell type B"), ("CL:9999997", "synthetic cell type C"), ("CL:9999996", "synthetic cell type D")]


def write_slice(folder: Path, detected: dict[str, list[int]], *, cells: int = 25, presence: dict | bool | None = True, cell_types=CELL_TYPES, symbols: dict | None = None) -> Path:
    """A synthetic slice in the layout of the demo's: ``detected[gene][i]`` cells of cell
    type i have a count above zero. ``presence`` None leaves the presence matrix out."""
    import anndata as ad
    import numpy as np
    import pandas as pd

    genes = sorted(detected)
    obs, columns = [], {gene: [] for gene in genes}
    for index, (cell_type, label) in enumerate(cell_types):
        for cell in range(cells):
            obs.append({"dataset_id": "synthetic-dataset-1", "donor_id": "synthetic-donor-1", "cell_type": label, "cell_type_ontology_term_id": cell_type,
                        "tissue_general": "synthetic tissue", "tissue_general_ontology_term_id": "UBERON:9999999"})
            for gene in genes:
                columns[gene].append(2.0 if cell < detected[gene][index] else 0.0)
    frame = pd.DataFrame(obs, index=[f"cell{n}" for n in range(len(obs))])
    var = pd.DataFrame({"feature_id": genes, "feature_name": [(symbols or {}).get(gene, "FAKE" + gene[-1]) for gene in genes]}, index=genes)
    uns = {}
    if presence is not None:
        table = pd.DataFrame(True, index=["synthetic-dataset-1"], columns=genes)
        for gene, value in (presence.items() if isinstance(presence, dict) else []):
            table[gene] = value
        uns["feature_presence"] = table
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / "atlas_slice.h5ad"
    ad.AnnData(X=np.array([columns[gene] for gene in genes], dtype=np.float32).T, obs=frame, var=var, uns=uns).write_h5ad(path)
    manifest = json.loads((DEMO / "atlas" / "atlas_slice.json").read_text())
    manifest["query"]["cell_types"] = [{"id": c, "label": label} for c, label in cell_types]
    manifest["query"]["genes"] = genes
    manifest["file"] = {"path": path.name, "format": "h5ad", "sha256": hashlib.sha256(path.read_bytes()).hexdigest(), "bytes": path.stat().st_size}
    manifest["n_cells"], manifest["n_genes"] = len(obs), len(genes)
    manifest["cell_counts"] = [{"cell_type_id": c, "n_cells": cells} for c, _ in cell_types]
    (folder / "atlas_slice.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return folder / "atlas_slice.json"


def run(out: Path, *extra: str, atlas: Path | None = DEMO / "atlas" / "atlas_slice.json", hpo: Path = DEMO / "hpo_terms.tsv", candidates: Path = DEMO / "candidates.tsv", refs: Path = DEMO / "refs") -> int:
    argv = ["--candidates", str(candidates), "--hpo-terms", str(hpo), "--refs", str(refs), "--retrieved", "2026-12-06", "--output", str(out), *extra]
    if atlas is not None:
        argv += ["--atlas", str(atlas)]
    return pem.main(argv)


def rows_of(out: Path) -> dict[str, dict]:
    return {row["gene_symbol"]: row for row in cio.read_jsonl(out / "evidence.jsonl")}


def brief(out: Path) -> dict:
    return {symbol: (row["value"], row["tier"], row["basis"], row["assessable"]) for symbol, row in rows_of(out).items()}


DEMO_EXPECTED = {
    "FAKE-CLONE.4": (0, None, [], False),
    "FAKE1": (1.0, "supporting", ["celltype_expression"], True),
    "FAKE2": (0.5, "supporting", ["celltype_expression"], True),
    "FAKE3": (0.5, "supporting", ["anatomy_expression"], True),
    "FAKE5": (0, None, [], True),
    "FAKE6": (0.25, "supporting", ["anatomy_expression"], True),
}


@pytest.fixture(scope="module")
def demo_out(tmp_path_factory) -> Path:
    out = tmp_path_factory.mktemp("demo") / "out"
    assert pem.main(["--demo", "--output", str(out)]) == 0
    return out


# ------------------------------------------------------------------- demo


def test_demo_writes_every_output(demo_out):
    for name in ("report.md", "result.json", "evidence.jsonl", "blood_expression.tsv", "atlas_query.json", "tables/expression_matches.tsv", "tables/phenotype_links.tsv",
                 "reproducibility/commands.sh", "reproducibility/environment.yml", "reproducibility/checksums.sha256"):
        assert (demo_out / name).is_file(), name
    assert DISCLAIMER in (demo_out / "report.md").read_text(encoding="utf-8")


def test_demo_rows_are_the_expected_ones(demo_out):
    """Worked by hand from demo/build_demo.py with the cut-offs of pem_defaults.json (four-fold,
    detection in a tenth of the cells, 1 TPM): FAKE1 is detected in 20 of 25 cells of the type
    linked to syndactyly and in at most 2 of 25 elsewhere (0.8 >= 4 x 0.08: enriched); FAKE2 in
    20 of 25 against 8, 2 and 3 of 25 (0.8 < 4 x 0.32, but 0.8 >= 4 x 0.173: enhanced); FAKE3
    is flat in the slice, and through the anatomy route has 40.2 TPM in tissue A against at
    most 8.1 outside (enriched there); FAKE6 was measured by no dataset of the slice and has
    12.4 TPM in A against a highest 4.0 and an average 1.5 outside (enhanced). Tissue A is the
    focus of the anatomy route: craniosynostosis and brachycephaly both point to it, and only
    one phenotype points to B (craniosynostosis) or C (strabismus), so A alone is scored and
    B and C are set aside (1 of 1 + 4 compared tissues, within the cap of 0.3). FAKE5 is high
    only in the cell type of an excluded phenotype and in tissue C (30 TPM), where one
    phenotype of three points: nothing; FAKE-CLONE.4 is in neither source."""
    assert brief(demo_out) == DEMO_EXPECTED
    assert len(cio.read_jsonl(demo_out / "evidence.jsonl")) == 6


def test_demo_rows_pass_the_contract(demo_out):
    rows = cio.read_jsonl(demo_out / "evidence.jsonl")
    schema = cio.load_schema("evidence-row", SCHEMAS)
    assert cio.validate_rows(rows, schema) == []
    files = {"candidates.tsv": DEMO / "candidates.tsv", "atlas_slice.json": DEMO / "atlas" / "atlas_slice.json", "gene_median_tpm.gct": DEMO / "refs" / "gene_median_tpm.gct"}
    assert cio.check_file_sources(rows, files, SCHEMAS) == []
    candidates = cio.read_tsv(DEMO / "candidates.tsv", cio.load_schema("candidates", SCHEMAS))
    assert cio.missing_evidence(candidates, rows, ["celltype_match"], SCHEMAS) == []
    for row in rows:
        assert row["modality"] == "expression" and row["line"] == "celltype_match" and row["variant_keys"] == []
        assert row["producer"] == {"skill": "phenotype-expression-matcher", "version": pem.VERSION, "model": None, "effort": None}
        assert row["value"] >= 0 and (row["tier"] == "supporting") == (row["value"] > 0)
        assert all(source["verified"] is True for source in row["sources"])
        assert (row["sources"] == []) == (row["value"] == 0)
        assert ("not_assessable_reason" in row) == (row["assessable"] is False)


def test_demo_sources_say_where_each_number_came_from(demo_out):
    rows = rows_of(demo_out)
    cell = rows["FAKE1"]["sources"]
    assert [(s["type"], s["id"], s.get("pointer")) for s in cell] == [
        ("database", "HP:0001159|CL:9999999", None),
        ("database", "SyntheticAtlasOne|Synthetic_cells_A|CL:9999999", None),
        ("file", "atlas_slice.json", "/file"),
        ("file", "atlas_slice.json", "/cell_counts/0"),
        ("file", "candidates.tsv", None),
    ]
    assert cell[0]["quote"] == "SyntheticAtlasOne,1,HP:0001159,Synthetic_cells_A,x,0.01,0.01,1.5,8e-06,8e-06,0.0004,0.01,1.5,0.0004,2,1.1"
    assert cell[0]["database"] == "synthetic HPO-to-cell-type table" and cell[0]["release"] == "synthetic-1"
    tissue = rows["FAKE3"]["sources"]
    assert [(s["type"], s["id"]) for s in tissue] == [
        ("database", "HP:0000248|UBERON:9999991"),
        ("database", "Synthetic_Tissue_A|UBERON:9999991"),
        ("public_table", "gene_median_tpm.gct"),
        ("file", "candidates.tsv"),
    ]
    assert tissue[0]["quote"] == "intersection_of: RO:0000052 UBERON:9999991"
    assert tissue[2]["quote"].split("\t")[:3] == ["ENSG99999999903.2", "FAKE3", "40.2"] and tissue[2]["header"].startswith("Name\tDescription\t")
    assert tissue[2]["sha256"] == hashlib.sha256((DEMO / "refs" / "gene_median_tpm.gct").read_bytes()).hexdigest()
    assert rows["FAKE-CLONE.4"]["not_assessable_reason"]


def test_demo_blood_table_passes_its_contract(demo_out):
    schema = cio.load_schema("blood-expression", SCHEMAS)
    rows = cio.read_tsv(demo_out / "blood_expression.tsv", schema)
    assert cio.validate_rows(rows, schema) == []
    assert {row["gene_symbol"]: (row["blood_status"], row["tpm"]) for row in rows} == {
        "FAKE-CLONE.4": ("unknown", None), "FAKE1": ("expressed", 12.5), "FAKE2": ("not_expressed", 0.4), "FAKE3": ("expressed", 8.1),
        "FAKE5": ("expressed", 3.0), "FAKE6": ("not_expressed", 0.0)}
    assert {row["source_release"] for row in rows} == {"synthetic-1"} and {row["retrieved"] for row in rows} == {"2026-12-06"}
    assert len(rows) == 6  # one line per gene: FAKE2 has two candidate lines


def test_demo_query_is_in_the_layout_the_census_skill_reads(demo_out):
    query = json.loads((demo_out / "atlas_query.json").read_text())
    assert set(query) == {"organism", "cell_types", "tissues", "genes", "primary_only"}
    assert query["cell_types"][0] == {"id": "CL:9999999", "label": "synthetic cell type A"}
    assert {c["id"] for c in query["cell_types"]} == {"CL:9999999", "CL:9999996", "CL:9999997", "CL:9999998"}
    assert query["genes"] == ["ENSG99999999901", "ENSG99999999902", "ENSG99999999903", "ENSG99999999904", "ENSG99999999906"]


def test_outputs_hold_no_absolute_path_and_the_bundle_verifies(demo_out):
    for name in ("report.md", "result.json", "evidence.jsonl", "blood_expression.tsv", "tables/expression_matches.tsv", "tables/phenotype_links.tsv"):
        text = (demo_out / name).read_text(encoding="utf-8")
        assert str(SKILL_DIR.parent.parent) not in text and str(demo_out) not in text, name
    proc = subprocess.run(["sha256sum", "-c", "reproducibility/checksums.sha256"], cwd=demo_out, capture_output=True, text=True)
    assert proc.returncode == 0, proc.stdout[-500:]


def test_two_runs_write_the_same_bytes(demo_out, tmp_path):
    assert pem.main(["--demo", "--output", str(tmp_path / "again")]) == 0
    for name in ("evidence.jsonl", "blood_expression.tsv", "tables/expression_matches.tsv", "tables/phenotype_links.tsv", "atlas_query.json", "report.md"):
        assert (tmp_path / "again" / name).read_bytes() == (demo_out / name).read_bytes(), name


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    from clawbio.common import demo_runner

    assert demo_runner.demo_outputs("phenotype-expression-matcher", tmp_path) == snapshot({'atlas_query.json': """\
{
  "organism": "Homo sapiens",
  "cell_types": [
    {
      "id": "CL:9999999",
      "label": "synthetic cell type A"
    },
    {
      "id": "CL:9999996",
      "label": "synthetic cell type D"
    },
    {
      "id": "CL:9999997",
      "label": "synthetic cell type C"
    },
    {
      "id": "CL:9999998",
      "label": "synthetic cell type B"
    }
  ],
  "tissues": [],
  "genes": [
    "ENSG99999999901",
    "ENSG99999999902",
    "ENSG99999999903",
    "ENSG99999999904",
    "ENSG99999999906"
  ],
  "primary_only": true
}
""", 'blood_expression.tsv': """\
#contract=blood-expression/1.0
case_id	gene_id	gene_symbol	ensembl_gene_id	blood_status	tpm	source	source_release	retrieved
CASE001	ENSG99999999904	FAKE-CLONE.4	ENSG99999999904	unknown		synthetic tissue expression table, column Whole_Blood of gene_median_tpm.gct	synthetic-1	2026-12-06
CASE001	HGNC:99999901	FAKE1	ENSG99999999901	expressed	12.5	synthetic tissue expression table, column Whole_Blood of gene_median_tpm.gct	synthetic-1	2026-12-06
CASE001	HGNC:99999902	FAKE2	ENSG99999999902	not_expressed	0.4	synthetic tissue expression table, column Whole_Blood of gene_median_tpm.gct	synthetic-1	2026-12-06
CASE001	HGNC:99999903	FAKE3	ENSG99999999903	expressed	8.1	synthetic tissue expression table, column Whole_Blood of gene_median_tpm.gct	synthetic-1	2026-12-06
CASE001	HGNC:99999905	FAKE5		expressed	3.0	synthetic tissue expression table, column Whole_Blood of gene_median_tpm.gct	synthetic-1	2026-12-06
CASE001	HGNC:99999906	FAKE6	ENSG99999999906	not_expressed	0.0	synthetic tissue expression table, column Whole_Blood of gene_median_tpm.gct	synthetic-1	2026-12-06
""", 'evidence.jsonl': """\
{"contract": "evidence-row/1.0", "evidence_id": "CASE001.phenotype-expression-matcher.9b83b29abf711908", "case_id": "CASE001", "gene_id": "ENSG99999999904", "gene_symbol": "FAKE-CLONE.4", "moi": "AD", "genome_build": "GRCh38", "variant_keys": [], "modality": "expression", "line": "celltype_match", "basis": [], "value": 0, "tier": null, "assessable": false, "rationale": "The expression of FAKE-CLONE.4 in cell types or tissues linked to the observed phenotypes could not be evaluated.", "sources": [], "producer": {"skill": "phenotype-expression-matcher", "version": "0.2.0", "model": null, "effort": null}, "not_assessable_reason": "Cell-type route: the gene is not in the slice. Anatomy route: the gene is not in the tissue table."}
{"contract": "evidence-row/1.0", "evidence_id": "CASE001.phenotype-expression-matcher.731cc5a202611abc", "case_id": "CASE001", "gene_id": "HGNC:99999901", "gene_symbol": "FAKE1", "moi": "AD", "genome_build": "GRCh38", "variant_keys": [], "modality": "expression", "line": "celltype_match", "basis": ["celltype_expression"], "value": 1.0, "tier": "supporting", "assessable": true, "rationale": "FAKE1 has counts in 20 of 25 cells (80.0%) of synthetic cell type A (CL:9999999), a cell type the HPO-to-cell-type table links to Syndactyly (HP:0001159): at least 4-fold the share in every one of the 3 cell types of the slice that no observed phenotype is linked to (highest 8.0%).", "sources": [{"type": "database", "id": "HP:0001159|CL:9999999", "database": "synthetic HPO-to-cell-type table", "release": "synthetic-1", "published": null, "quote": "SyntheticAtlasOne,1,HP:0001159,Synthetic_cells_A,x,0.01,0.01,1.5,8e-06,8e-06,0.0004,0.01,1.5,0.0004,2,1.1", "locator": "row of HP:0001159 and Synthetic_cells_A (SyntheticAtlasOne), q 0.0004, estimate 0.01", "retrieved": "2026-12-06", "verified": true}, {"type": "database", "id": "SyntheticAtlasOne|Synthetic_cells_A|CL:9999999", "database": "synthetic cell-type name map", "release": "synthetic-1", "published": null, "quote": "SyntheticAtlasOne\\tSynthetic_cells_A\\tCL:9999999\\tsynthetic cell type A", "locator": "row of the cell-type name map: Synthetic_cells_A is synthetic cell type A", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "atlas_slice.json", "sha256": "b7367bcddab57b3270a170388945e3097e02568162a90f17830aff08849e1e2e", "contract": "atlas-slice/1.0", "published": null, "quote": "{\\"bytes\\":86304,\\"format\\":\\"h5ad\\",\\"path\\":\\"atlas_slice.h5ad\\",\\"sha256\\":\\"3860dafbe6a0d218a0afb724adffb8b1caf1884853bbc9e2fe16941035eb3ea1\\"}", "locator": "the slice the expression was measured in, by checksum", "retrieved": "2026-12-06", "verified": true, "pointer": "/file"}, {"type": "file", "id": "atlas_slice.json", "sha256": "b7367bcddab57b3270a170388945e3097e02568162a90f17830aff08849e1e2e", "contract": "atlas-slice/1.0", "published": null, "quote": "{\\"cell_type_id\\":\\"CL:9999999\\",\\"n_cells\\":25}", "locator": "cells of synthetic cell type A in the slice", "retrieved": "2026-12-06", "verified": true, "pointer": "/cell_counts/0"}, {"type": "file", "id": "candidates.tsv", "sha256": "c1f76272d2eb8f8cf2ffef1b9931de2ad8a916e4aaf58ad938015f02aeeb6191", "contract": "candidates/1.0", "published": null, "quote": "CASE001\\tHGNC:99999901\\tFAKE1\\tENSG99999999901\\tAD\\tGRCh38\\t1-12345-A-G\\t0/1\\tmissense_variant\\tENST99999999901.1\\tc.100A>G\\tp.(Lys34Glu)\\t\\t\\t", "locator": "FAKE1, ENSG99999999901", "retrieved": "2026-12-06", "verified": true}], "producer": {"skill": "phenotype-expression-matcher", "version": "0.2.0", "model": null, "effort": null}}
{"contract": "evidence-row/1.0", "evidence_id": "CASE001.phenotype-expression-matcher.1f9f347e12fc763d", "case_id": "CASE001", "gene_id": "HGNC:99999902", "gene_symbol": "FAKE2", "moi": "AR", "genome_build": "GRCh38", "variant_keys": [], "modality": "expression", "line": "celltype_match", "basis": ["celltype_expression"], "value": 0.5, "tier": "supporting", "assessable": true, "rationale": "FAKE2 has counts in 20 of 25 cells (80.0%) of synthetic cell type A (CL:9999999), a cell type the HPO-to-cell-type table links to Syndactyly (HP:0001159): at least 4-fold the average share (17.3%) in the 3 cell types of the slice that no observed phenotype is linked to, though not every one of them (highest 32.0%).", "sources": [{"type": "database", "id": "HP:0001159|CL:9999999", "database": "synthetic HPO-to-cell-type table", "release": "synthetic-1", "published": null, "quote": "SyntheticAtlasOne,1,HP:0001159,Synthetic_cells_A,x,0.01,0.01,1.5,8e-06,8e-06,0.0004,0.01,1.5,0.0004,2,1.1", "locator": "row of HP:0001159 and Synthetic_cells_A (SyntheticAtlasOne), q 0.0004, estimate 0.01", "retrieved": "2026-12-06", "verified": true}, {"type": "database", "id": "SyntheticAtlasOne|Synthetic_cells_A|CL:9999999", "database": "synthetic cell-type name map", "release": "synthetic-1", "published": null, "quote": "SyntheticAtlasOne\\tSynthetic_cells_A\\tCL:9999999\\tsynthetic cell type A", "locator": "row of the cell-type name map: Synthetic_cells_A is synthetic cell type A", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "atlas_slice.json", "sha256": "b7367bcddab57b3270a170388945e3097e02568162a90f17830aff08849e1e2e", "contract": "atlas-slice/1.0", "published": null, "quote": "{\\"bytes\\":86304,\\"format\\":\\"h5ad\\",\\"path\\":\\"atlas_slice.h5ad\\",\\"sha256\\":\\"3860dafbe6a0d218a0afb724adffb8b1caf1884853bbc9e2fe16941035eb3ea1\\"}", "locator": "the slice the expression was measured in, by checksum", "retrieved": "2026-12-06", "verified": true, "pointer": "/file"}, {"type": "file", "id": "atlas_slice.json", "sha256": "b7367bcddab57b3270a170388945e3097e02568162a90f17830aff08849e1e2e", "contract": "atlas-slice/1.0", "published": null, "quote": "{\\"cell_type_id\\":\\"CL:9999999\\",\\"n_cells\\":25}", "locator": "cells of synthetic cell type A in the slice", "retrieved": "2026-12-06", "verified": true, "pointer": "/cell_counts/0"}, {"type": "file", "id": "candidates.tsv", "sha256": "c1f76272d2eb8f8cf2ffef1b9931de2ad8a916e4aaf58ad938015f02aeeb6191", "contract": "candidates/1.0", "published": null, "quote": "CASE001\\tHGNC:99999902\\tFAKE2\\tENSG99999999902\\tAR\\tGRCh38\\t2-20000-C-T\\t0/1\\tmissense_variant\\tENST99999999902.1\\tc.200C>T\\tp.(Pro67Leu)\\t\\t\\t", "locator": "FAKE2, ENSG99999999902", "retrieved": "2026-12-06", "verified": true}], "producer": {"skill": "phenotype-expression-matcher", "version": "0.2.0", "model": null, "effort": null}}
{"contract": "evidence-row/1.0", "evidence_id": "CASE001.phenotype-expression-matcher.71b9421d02793314", "case_id": "CASE001", "gene_id": "HGNC:99999903", "gene_symbol": "FAKE3", "moi": "AD", "genome_build": "GRCh38", "variant_keys": [], "modality": "expression", "line": "celltype_match", "basis": ["anatomy_expression"], "value": 0.5, "tier": "supporting", "assessable": true, "rationale": "Through the anatomy fallback: FAKE3 has a median of 40.2 TPM in Synthetic - Tissue A (Synthetic_Tissue_A), a tissue the ontologies link to Brachycephaly (HP:0000248): at least 4-fold every one of the 4 tissues the ontologies do not link to the phenotypes (highest 8.1). The gene was scored in the tissue that the most observed phenotypes are linked to (2 of 3 with a linked tissue); 2 other tissues linked to an observed phenotype were neither scored nor compared with.", "sources": [{"type": "database", "id": "HP:0000248|UBERON:9999991", "database": "synthetic HPO anatomy links", "release": "2026-09-01", "published": null, "quote": "intersection_of: RO:0000052 UBERON:9999991", "locator": "logical definition of HP:0000248 (Brachycephaly)", "retrieved": "2026-12-06", "verified": true}, {"type": "database", "id": "Synthetic_Tissue_A|UBERON:9999991", "database": "synthetic tissue list", "release": "synthetic-1", "published": null, "quote": "UBERON:9999991", "locator": "data[tissueSiteDetailId=Synthetic_Tissue_A].ontologyId", "retrieved": "2026-12-06", "verified": true}, {"type": "public_table", "id": "gene_median_tpm.gct", "sha256": "2bdefc326cb2f1295ec682555a5ce9648fb5e6167427f68bdf97e947790bf6a3", "database": "synthetic tissue expression table", "release": "synthetic-1", "header": "Name\\tDescription\\tSynthetic_Tissue_A\\tSynthetic_Tissue_A_Subsite\\tSynthetic_Tissue_B\\tSynthetic_Tissue_C\\tSynthetic_Tissue_D\\tSynthetic_Tissue_E\\tSynthetic_Tissue_F\\tWhole_Blood\\tCells_Synthetic_line", "published": null, "quote": "ENSG99999999903.2\\tFAKE3\\t40.2\\t55\\t2.1\\t5\\t4.4\\t3.2\\t1.7\\t8.1\\t60.3", "locator": "value of FAKE3 in Synthetic_Tissue_A: 40.2", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "candidates.tsv", "sha256": "c1f76272d2eb8f8cf2ffef1b9931de2ad8a916e4aaf58ad938015f02aeeb6191", "contract": "candidates/1.0", "published": null, "quote": "CASE001\\tHGNC:99999903\\tFAKE3\\tENSG99999999903\\tAD\\tGRCh38\\t3-30000-G-A\\t0/1\\tmissense_variant\\tENST99999999903.1\\tc.300G>A\\tp.(Arg100His)\\t\\t\\t", "locator": "FAKE3, ENSG99999999903", "retrieved": "2026-12-06", "verified": true}], "producer": {"skill": "phenotype-expression-matcher", "version": "0.2.0", "model": null, "effort": null}}
{"contract": "evidence-row/1.0", "evidence_id": "CASE001.phenotype-expression-matcher.0dff8a9419209359", "case_id": "CASE001", "gene_id": "HGNC:99999905", "gene_symbol": "FAKE5", "moi": "AD", "genome_build": "GRCh38", "variant_keys": [], "modality": "expression", "line": "celltype_match", "basis": [], "value": 0, "tier": null, "assessable": true, "rationale": "Assessed, nothing found: FAKE5 is not enriched in the cell types or tissues the observed phenotypes point to most (cell-type route none: below the detection level in every scored cell type; anatomy route none: not the fold over the unlinked tissues).", "sources": [], "producer": {"skill": "phenotype-expression-matcher", "version": "0.2.0", "model": null, "effort": null}}
{"contract": "evidence-row/1.0", "evidence_id": "CASE001.phenotype-expression-matcher.1ddb3d31770bb5fc", "case_id": "CASE001", "gene_id": "HGNC:99999906", "gene_symbol": "FAKE6", "moi": "AD", "genome_build": "GRCh38", "variant_keys": [], "modality": "expression", "line": "celltype_match", "basis": ["anatomy_expression"], "value": 0.25, "tier": "supporting", "assessable": true, "rationale": "Through the anatomy fallback: FAKE6 has a median of 12.4 TPM in Synthetic - Tissue A (Synthetic_Tissue_A), a tissue the ontologies link to Brachycephaly (HP:0000248): at least 4-fold the average (1.5) of the 4 tissues the ontologies do not link to the phenotypes, though not every one of them (highest 4). The gene was scored in the tissue that the most observed phenotypes are linked to (2 of 3 with a linked tissue); 2 other tissues linked to an observed phenotype were neither scored nor compared with.", "sources": [{"type": "database", "id": "HP:0000248|UBERON:9999991", "database": "synthetic HPO anatomy links", "release": "2026-09-01", "published": null, "quote": "intersection_of: RO:0000052 UBERON:9999991", "locator": "logical definition of HP:0000248 (Brachycephaly)", "retrieved": "2026-12-06", "verified": true}, {"type": "database", "id": "Synthetic_Tissue_A|UBERON:9999991", "database": "synthetic tissue list", "release": "synthetic-1", "published": null, "quote": "UBERON:9999991", "locator": "data[tissueSiteDetailId=Synthetic_Tissue_A].ontologyId", "retrieved": "2026-12-06", "verified": true}, {"type": "public_table", "id": "gene_median_tpm.gct", "sha256": "2bdefc326cb2f1295ec682555a5ce9648fb5e6167427f68bdf97e947790bf6a3", "database": "synthetic tissue expression table", "release": "synthetic-1", "header": "Name\\tDescription\\tSynthetic_Tissue_A\\tSynthetic_Tissue_A_Subsite\\tSynthetic_Tissue_B\\tSynthetic_Tissue_C\\tSynthetic_Tissue_D\\tSynthetic_Tissue_E\\tSynthetic_Tissue_F\\tWhole_Blood\\tCells_Synthetic_line", "published": null, "quote": "ENSG99999999906.5\\tFAKE6\\t12.4\\t0\\t0.8\\t8.1\\t4\\t1.1\\t0.9\\t0\\t15.5", "locator": "value of FAKE6 in Synthetic_Tissue_A: 12.4", "retrieved": "2026-12-06", "verified": true}, {"type": "file", "id": "candidates.tsv", "sha256": "c1f76272d2eb8f8cf2ffef1b9931de2ad8a916e4aaf58ad938015f02aeeb6191", "contract": "candidates/1.0", "published": null, "quote": "CASE001\\tHGNC:99999906\\tFAKE6\\tENSG99999999906\\tAD\\tGRCh38\\t6-60000-A-T\\t0/1\\tmissense_variant\\tENST99999999902.2\\tc.600A>T\\tp.(Lys200Asn)\\t\\t\\t", "locator": "FAKE6, ENSG99999999906", "retrieved": "2026-12-06", "verified": true}], "producer": {"skill": "phenotype-expression-matcher", "version": "0.2.0", "model": null, "effort": null}}
""", 'report.md': """\
# Phenotype expression matcher report

**Inputs**: `candidates.tsv` (candidates/1.0), `hpo_terms.tsv` (hpo-terms/1.0), atlas slice `atlas_slice.json` (b7367bcddab5, synthetic atlas in the layout of CZ CELLxGENE Census synthetic-release, 105 cells)  \n\
**Reference bundle**: `refs` (synthetic)  \n\
**Skill version**: 0.2.0  \n\
**Rows written**: 6 on the expression line (`evidence.jsonl`, evidence-row/1.0); 6 lines in `blood_expression.tsv` (blood-expression/1.0)

| Outcome | Rows | Value | Meaning |
|---|---|---|---|
| cell type, enriched | 1 | 1 | Detected in a phenotype-linked cell type at 4-fold every cell type no phenotype is linked to |
| cell type, enhanced | 1 | 0.5 | The same against the average of those cell types |
| anatomy fallback, enriched | 1 | 0.5 | Expressed in a tissue linked by ontology, 4-fold every unlinked tissue |
| anatomy fallback, enhanced | 1 | 0.25 | The same against the average unlinked tissue |
| assessed, nothing | 1 | 0 | Measured, and not enriched where the phenotypes point |
| not assessable | 1 | 0 | Could not be evaluated; this is not evidence against the gene |

Every value above 0 has tier `supporting`; no value is negative. One gene and inheritance mode has one row: the better of the two routes, never both.

## Rows

| Gene | Mode | Outcome | Value | Cell-type route | Anatomy route | Blood |
|---|---|---|---|---|---|---|
| FAKE-CLONE.4 (ENSG99999999904) | AD | not assessable | 0 | not_assessable: the gene is not in the slice | not_assessable: the gene is not in the tissue table | unknown |
| FAKE1 (HGNC:99999901) | AD | celltype enriched | 1 | enriched (synthetic cell type A, 80.0% of cells) | none: not the fold over the unlinked tissues (Synthetic_Tissue_A, 3.1 TPM) | expressed |
| FAKE2 (HGNC:99999902) | AR | celltype enhanced | 0.5 | enhanced (synthetic cell type A, 80.0% of cells) | none: below the detection level in every scored tissue (Synthetic_Tissue_A, 0.6 TPM) | not expressed |
| FAKE3 (HGNC:99999903) | AD | anatomy enriched | 0.5 | none: not the fold over the unlinked cell types (synthetic cell type A, 48.0% of cells) | enriched (Synthetic_Tissue_A, 40.2 TPM) | expressed |
| FAKE5 (HGNC:99999905) | AD | assessed nothing | 0 | none: below the detection level in every scored cell type (synthetic cell type A, 4.0% of cells) | none: not the fold over the unlinked tissues (Synthetic_Tissue_A, 3.3 TPM) | expressed |
| FAKE6 (HGNC:99999906) | AD | anatomy enhanced | 0.25 | not_assessable: the slice has no unit for the gene among the cell types the most phenotypes are linked to (CL:9999999: no dataset of these cells measured the gene) | enhanced (Synthetic_Tissue_A, 12.4 TPM) | not expressed |

## Phenotypes and what they are linked to

| Case | Phenotype | In the cell-type table | Linked cell types (in a slice) | Anatomy link | Tissues |
|---|---|---|---|---|---|
| CASE001 | Brachycephaly (HP:0000248) | not in table | - | linked by its own anatomy term (HP:0000248|UBERON:9999991) | Synthetic_Tissue_A |
| CASE001 | Strabismus (HP:0000486) | not in table | - | linked by a parent 1 level up (HP:0000478|UBERON:9999993) | Synthetic_Tissue_C |
| CASE001 | Syndactyly (HP:0001159) | linked | CL:9999999 * | too general | - |
| CASE001 | Craniosynostosis (HP:0001363) | tested no link | - | linked by its own anatomy term (HP:0001363|UBERON:9999999) | Synthetic_Tissue_A, Synthetic_Tissue_B |

A star marks a linked cell type that is a unit in a given slice. Excluded phenotypes and relatives' phenotypes are never scored: CASE001: 1 excluded, 1 of relatives left out.

## Blood expression

`blood_expression.tsv`: 3 genes expressed, 2 not expressed, 1 unknown, at 1 TPM in column `Whole_Blood` of `gene_median_tpm.gct`. This is a public reference, not the patient's RNA.

## Cut-offs applied

- A phenotype is linked to a cell type by a row of the table with `q` below 0.05 and `estimate` above 0 (Schilder 2026, FDR < 0.05; a coefficient that is not positive says the phenotype's genes are not more specific to the cell type, and is no link). 6 rows of the table have `q` below 0.05; 5 of them are links, 1 has a coefficient that is not positive.
- Enriched: the best scored unit is at least 4-fold the highest unlinked unit; enhanced: 4-fold their average (Human Protein Atlas definitions, applied to the phenotype-linked group; the transfer is a project prior).
- Scored units: with one phenotype, every unit linked to it. With several, only the units the most observed phenotypes are linked to (every unit of a tie), counted over every linked unit, in a slice or not; the other linked units are neither scored nor compared with. The unlinked units are those no observed phenotype is linked to. A route is not assessable when none of the units to score was measured (for cell types: fetch the slice of `atlas_query.json`), or when they are more than 0.3 of the units compared, scored and unlinked together (project prior).
- Cell-type route: share of cells with a count above zero, among cells whose dataset measured the gene; a cell type needs 20 such cells, the best linked one a share of at least 0.1, and at least 3 unlinked cell types must be measured (project priors).
- Anatomy route: median TPM per tissue; the best linked tissue needs at least 1 TPM (HPA detection level), and at least 3 unlinked tissues. A phenotype reaches tissues through its own anatomy term or that of a parent at most 4 levels up; an anatomy term covering more than 0.3 of the 7 tissues is passed over (project priors).
- Sources and the reasoning for every number: `pem_defaults.json` and SKILL.md of the skill.

## Reference files

| Role | File | Source | Release | Fetched | SHA-256 |
|---|---|---|---|---|---|
| phenotype celltype | `phenomix_results.csv` | synthetic HPO-to-cell-type table | synthetic-1 | 2026-12-06 | `6efcbcc26fb202e5` |
| celltype map | `celltype_maps.tsv` | synthetic cell-type name map | synthetic-1 | 2026-12-06 | `444ddbbec399ae9a` |
| hpo | `hp-base.obo` | synthetic HPO anatomy links | 2026-09-01 | 2026-12-06 | `47b86b23f17e9f2c` |
| anatomy | `uberon-basic.obo` | synthetic anatomy ontology | synthetic-1 | 2026-12-06 | `8e717300dd098cdd` |
| tissue expression | `gene_median_tpm.gct` | synthetic tissue expression table | synthetic-1 | 2026-12-06 | `2bdefc326cb2f129` |
| tissue map | `tissueSiteDetail.json` | synthetic tissue list | synthetic-1 | 2026-12-06 | `b6021acaef94216f` |

## Limits

- The cell-type table was built to find therapy targets, not to diagnose, and about 39% of its associations replicated between its two atlases (Schilder 2026): this line has the smallest weight of all.
- A source pins the slice and quotes the phenotype link and the tissue value; the share of cells with a count is in `tables/expression_matches.tsv`, which is not a contract file.
- For a gene already annotated to the observed phenotypes, this line is not independent of a phenotype-based score of the gene (for example Exomiser's human phenotype score): the table's links were fitted on HPO's gene annotations weighted by GenCC evidence (Schilder 2026, Methods), so such a gene helped to define the cell types it is then found in. An integrator has to decide how the two count together; this skill does not know the base.
- With several phenotypes a gene is scored only where the most of them point. A gene that explains a minority of the phenotypes gets nothing from this line, and a case whose phenotypes point too widely, or to cell types the slice does not hold, is not assessable. On held-out annotation cases of 5 to 20 phenotypes (level 2 of version 0.2.0, 2026-12-14) a gene annotated to none of the phenotypes scored above 0 in 5.3% of its assessable rows through the tissues and in 2.0% through the cell types, the disease gene in 19.3% and 11.9% (VALIDATION.md of the skill, part E).
- Cell types are matched by identical Cell Ontology identifier: a slice of a narrower or broader cell type than the table's is not used.
- The table's cell-type names lose their stage prefix (Adult, Fetus, HESC) before they are mapped, as in the source's own map: a link found in fetal cells is matched against cells of whatever stage the slice holds.
- Shares of cells with a count ignore how much is expressed and differ between assays; tissue medians hide a cell type that is rare in the tissue.
- A not-assessable row and a row of value 0 say nothing against the gene.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "phenotype-expression-matcher",
  "version": "0.2.0",
  "completed_at": "<TIMESTAMP>",
  "input_checksum": "sha256:c1f76272d2eb8f8cf2ffef1b9931de2ad8a916e4aaf58ad938015f02aeeb6191",
  "datasets": [
    {
      "namespace": "clawbio",
      "name": "skills/phenotype-expression-matcher/demo/refs/celltype_maps.tsv",
      "version": "synthetic-1"
    },
    {
      "namespace": "clawbio",
      "name": "skills/phenotype-expression-matcher/demo/refs/gene_median_tpm.gct",
      "version": "synthetic-1"
    },
    {
      "namespace": "clawbio",
      "name": "skills/phenotype-expression-matcher/demo/refs/hp-base.obo",
      "version": "2026-09-01"
    },
    {
      "namespace": "clawbio",
      "name": "skills/phenotype-expression-matcher/demo/refs/phenomix_results.csv",
      "version": "synthetic-1"
    },
    {
      "namespace": "clawbio",
      "name": "skills/phenotype-expression-matcher/demo/refs/tissueSiteDetail.json",
      "version": "synthetic-1"
    },
    {
      "namespace": "clawbio",
      "name": "skills/phenotype-expression-matcher/demo/refs/uberon-basic.obo",
      "version": "synthetic-1"
    }
  ],
  "summary": {
    "n_rows": 6,
    "n_candidate_lines": 7,
    "outcomes": {
      "celltype_enriched": 1,
      "celltype_enhanced": 1,
      "anatomy_enriched": 1,
      "anatomy_enhanced": 1,
      "assessed_nothing": 1,
      "not_assessable": 1
    },
    "blood": {
      "expressed": 3,
      "not_expressed": 2,
      "unknown": 1
    },
    "n_slices": 1,
    "atlas_query_written": true,
    "contracts": {
      "candidates": "candidates/1.0",
      "hpo-terms": "hpo-terms/1.0",
      "phenopacket": "phenopacket/1.0",
      "atlas": "atlas-slice/1.0",
      "evidence": "evidence-row/1.0",
      "blood": "blood-expression/1.0"
    },
    "warnings": []
  },
  "data": {
    "inputs": {
      "candidates": "candidates.tsv",
      "phenotypes": "hpo_terms.tsv",
      "phenotype_contract": "hpo-terms",
      "atlas": [
        "atlas/atlas_slice.json"
      ],
      "refs": "refs"
    },
    "retrieved": "2026-12-06",
    "defaults": {
      "demo_retrieved": "2026-12-06",
      "refs_dir": "/data/refs/phenotype-expression-matcher",
      "refs_manifest": "pem_refs.json",
      "link_columns": [
        "ctd",
        "model_id",
        "hpo_id",
        "CellType",
        "term",
        "estimate",
        "std.error",
        "statistic",
        "p",
        "model_p",
        "model_q",
        "model_estimate",
        "model_statistic",
        "q",
        "annotLevel",
        "fold_change"
      ],
      "link_q_column": "q",
      "link_q_max": 0.05,
      "link_estimate_column": "estimate",
      "link_estimate_above": 0,
      "celltype_prefixes": [
        "Adult",
        "Fetus",
        "HESC"
      ],
      "min_cells_per_celltype": 20,
      "min_detection_fraction": 0.1,
      "tissue_expressed_min_tpm": 1,
      "blood_expressed_min_tpm": 1,
      "blood_tissue_id": "Whole_Blood",
      "enrichment_fold": 4,
      "min_background": 3,
      "max_focus_share": 0.3,
      "values": {
        "celltype_expression": {
          "enriched": 1.0,
          "enhanced": 0.5
        },
        "anatomy_expression": {
          "enriched": 0.5,
          "enhanced": 0.25
        }
      },
      "tier": "supporting",
      "anatomy_relations": [
        "RO:0000052",
        "RO:0002314"
      ],
      "anatomy_part_relations": [
        "part_of"
      ],
      "anatomy_max_climb": 4,
      "anatomy_max_tissue_share": 0.3,
      "query_background_celltypes": 6,
      "query_organism": "Homo sapiens"
    },
    "rows": [
      {
        "evidence_id": "CASE001.phenotype-expression-matcher.9b83b29abf711908",
        "case_id": "CASE001",
        "gene_id": "ENSG99999999904",
        "gene_symbol": "FAKE-CLONE.4",
        "moi": "AD",
        "outcome": "not_assessable",
        "value": 0,
        "tier": "",
        "celltype_state": "not_assessable: the gene is not in the slice",
        "celltype_slice": "",
        "celltype_best": "",
        "celltype_best_label": "",
        "celltype_fraction": null,
        "celltype_max_unlinked": null,
        "celltype_mean_unlinked": null,
        "celltype_n_linked": null,
        "celltype_n_unlinked": null,
        "celltype_focus": [],
        "celltype_support": null,
        "celltype_n_phenotypes": null,
        "celltype_n_set_aside": null,
        "celltype_tau": null,
        "celltype_terms": [],
        "anatomy_state": "not_assessable: the gene is not in the tissue table",
        "anatomy_best": "",
        "anatomy_tpm": null,
        "anatomy_max_unlinked": null,
        "anatomy_mean_unlinked": null,
        "anatomy_n_linked": null,
        "anatomy_n_unlinked": null,
        "anatomy_focus": [],
        "anatomy_support": null,
        "anatomy_n_phenotypes": null,
        "anatomy_n_set_aside": null,
        "anatomy_set_aside": [],
        "anatomy_tau": null,
        "anatomy_terms": [
          "HP:0000248",
          "HP:0000486",
          "HP:0001159",
          "HP:0001363"
        ],
        "blood_status": "unknown"
      },
      {
        "evidence_id": "CASE001.phenotype-expression-matcher.731cc5a202611abc",
        "case_id": "CASE001",
        "gene_id": "HGNC:99999901",
        "gene_symbol": "FAKE1",
        "moi": "AD",
        "outcome": "celltype_enriched",
        "value": 1.0,
        "tier": "supporting",
        "celltype_state": "enriched",
        "celltype_slice": "b7367bcddab5",
        "celltype_best": "CL:9999999",
        "celltype_best_label": "synthetic cell type A",
        "celltype_fraction": 0.8,
        "celltype_max_unlinked": 0.08,
        "celltype_mean_unlinked": 0.05333333333333334,
        "celltype_n_linked": 1,
        "celltype_n_unlinked": 3,
        "celltype_focus": [
          "CL:9999999"
        ],
        "celltype_support": 1,
        "celltype_n_phenotypes": 1,
        "celltype_n_set_aside": 0,
        "celltype_tau": 0.9333333333333332,
        "celltype_terms": [
          "HP:0001159"
        ],
        "anatomy_state": "none: not the fold over the unlinked tissues",
        "anatomy_best": "Synthetic_Tissue_A",
        "anatomy_tpm": 3.1,
        "anatomy_max_unlinked": 12.5,
        "anatomy_mean_unlinked": 6.025,
        "anatomy_n_linked": 1,
        "anatomy_n_unlinked": 4,
        "anatomy_focus": [
          "Synthetic_Tissue_A"
        ],
        "anatomy_support": 2,
        "anatomy_n_phenotypes": 3,
        "anatomy_n_set_aside": 2,
        "anatomy_set_aside": [],
        "anatomy_tau": 0.7106666666666667,
        "anatomy_terms": [
          "HP:0000248",
          "HP:0000486",
          "HP:0001363"
        ],
        "blood_status": "expressed"
      },
      {
        "evidence_id": "CASE001.phenotype-expression-matcher.1f9f347e12fc763d",
        "case_id": "CASE001",
        "gene_id": "HGNC:99999902",
        "gene_symbol": "FAKE2",
        "moi": "AR",
        "outcome": "celltype_enhanced",
        "value": 0.5,
        "tier": "supporting",
        "celltype_state": "enhanced",
        "celltype_slice": "b7367bcddab5",
        "celltype_best": "CL:9999999",
        "celltype_best_label": "synthetic cell type A",
        "celltype_fraction": 0.8,
        "celltype_max_unlinked": 0.32,
        "celltype_mean_unlinked": 0.17333333333333334,
        "celltype_n_linked": 1,
        "celltype_n_unlinked": 3,
        "celltype_focus": [
          "CL:9999999"
        ],
        "celltype_support": 1,
        "celltype_n_phenotypes": 1,
        "celltype_n_set_aside": 0,
        "celltype_tau": 0.7833333333333333,
        "celltype_terms": [
          "HP:0001159"
        ],
        "anatomy_state": "none: below the detection level in every scored tissue",
        "anatomy_best": "Synthetic_Tissue_A",
        "anatomy_tpm": 0.6,
        "anatomy_max_unlinked": 1.3,
        "anatomy_mean_unlinked": 0.7250000000000001,
        "anatomy_n_linked": 1,
        "anatomy_n_unlinked": 4,
        "anatomy_focus": [
          "Synthetic_Tissue_A"
        ],
        "anatomy_support": 2,
        "anatomy_n_phenotypes": 3,
        "anatomy_n_set_aside": 2,
        "anatomy_set_aside": [],
        "anatomy_tau": 0.5128205128205129,
        "anatomy_terms": [
          "HP:0000248",
          "HP:0000486",
          "HP:0001363"
        ],
        "blood_status": "not_expressed"
      },
      {
        "evidence_id": "CASE001.phenotype-expression-matcher.71b9421d02793314",
        "case_id": "CASE001",
        "gene_id": "HGNC:99999903",
        "gene_symbol": "FAKE3",
        "moi": "AD",
        "outcome": "anatomy_enriched",
        "value": 0.5,
        "tier": "supporting",
        "celltype_state": "none: not the fold over the unlinked cell types",
        "celltype_slice": "b7367bcddab5",
        "celltype_best": "CL:9999999",
        "celltype_best_label": "synthetic cell type A",
        "celltype_fraction": 0.48,
        "celltype_max_unlinked": 0.52,
        "celltype_mean_unlinked": 0.49333333333333335,
        "celltype_n_linked": 1,
        "celltype_n_unlinked": 3,
        "celltype_focus": [
          "CL:9999999"
        ],
        "celltype_support": 1,
        "celltype_n_phenotypes": 1,
        "celltype_n_set_aside": 0,
        "celltype_tau": 0.07692307692307698,
        "celltype_terms": [
          "HP:0001159"
        ],
        "anatomy_state": "enriched",
        "anatomy_best": "Synthetic_Tissue_A",
        "anatomy_tpm": 40.2,
        "anatomy_max_unlinked": 8.1,
        "anatomy_mean_unlinked": 4.35,
        "anatomy_n_linked": 1,
        "anatomy_n_unlinked": 4,
        "anatomy_focus": [
          "Synthetic_Tissue_A"
        ],
        "anatomy_support": 2,
        "anatomy_n_phenotypes": 3,
        "anatomy_n_set_aside": 2,
        "anatomy_set_aside": [],
        "anatomy_tau": 0.8984245439469319,
        "anatomy_terms": [
          "HP:0000248",
          "HP:0000486",
          "HP:0001363"
        ],
        "blood_status": "expressed"
      },
      {
        "evidence_id": "CASE001.phenotype-expression-matcher.0dff8a9419209359",
        "case_id": "CASE001",
        "gene_id": "HGNC:99999905",
        "gene_symbol": "FAKE5",
        "moi": "AD",
        "outcome": "assessed_nothing",
        "value": 0,
        "tier": "",
        "celltype_state": "none: below the detection level in every scored cell type",
        "celltype_slice": "b7367bcddab5",
        "celltype_best": "CL:9999999",
        "celltype_best_label": "synthetic cell type A",
        "celltype_fraction": 0.04,
        "celltype_max_unlinked": 0.8,
        "celltype_mean_unlinked": 0.29333333333333333,
        "celltype_n_linked": 1,
        "celltype_n_unlinked": 3,
        "celltype_focus": [
          "CL:9999999"
        ],
        "celltype_support": 1,
        "celltype_n_phenotypes": 1,
        "celltype_n_set_aside": 0,
        "celltype_tau": 0.9499999999999998,
        "celltype_terms": [
          "HP:0001159"
        ],
        "anatomy_state": "none: not the fold over the unlinked tissues",
        "anatomy_best": "Synthetic_Tissue_A",
        "anatomy_tpm": 3.3,
        "anatomy_max_unlinked": 3.6,
        "anatomy_mean_unlinked": 3.125,
        "anatomy_n_linked": 1,
        "anatomy_n_unlinked": 4,
        "anatomy_focus": [
          "Synthetic_Tissue_A"
        ],
        "anatomy_support": 2,
        "anatomy_n_phenotypes": 3,
        "anatomy_n_set_aside": 2,
        "anatomy_set_aside": [],
        "anatomy_tau": 0.8961111111111112,
        "anatomy_terms": [
          "HP:0000248",
          "HP:0000486",
          "HP:0001363"
        ],
        "blood_status": "expressed"
      },
      {
        "evidence_id": "CASE001.phenotype-expression-matcher.1ddb3d31770bb5fc",
        "case_id": "CASE001",
        "gene_id": "HGNC:99999906",
        "gene_symbol": "FAKE6",
        "moi": "AD",
        "outcome": "anatomy_enhanced",
        "value": 0.25,
        "tier": "supporting",
        "celltype_state": "not_assessable: the slice has no unit for the gene among the cell types the most phenotypes are linked to (CL:9999999: no dataset of these cells measured the gene)",
        "celltype_slice": "",
        "celltype_best": "",
        "celltype_best_label": "",
        "celltype_fraction": null,
        "celltype_max_unlinked": null,
        "celltype_mean_unlinked": null,
        "celltype_n_linked": null,
        "celltype_n_unlinked": null,
        "celltype_focus": [],
        "celltype_support": null,
        "celltype_n_phenotypes": null,
        "celltype_n_set_aside": null,
        "celltype_tau": null,
        "celltype_terms": [],
        "anatomy_state": "enhanced",
        "anatomy_best": "Synthetic_Tissue_A",
        "anatomy_tpm": 12.4,
        "anatomy_max_unlinked": 4.0,
        "anatomy_mean_unlinked": 1.5,
        "anatomy_n_linked": 1,
        "anatomy_n_unlinked": 4,
        "anatomy_focus": [
          "Synthetic_Tissue_A"
        ],
        "anatomy_support": 2,
        "anatomy_n_phenotypes": 3,
        "anatomy_n_set_aside": 2,
        "anatomy_set_aside": [],
        "anatomy_tau": 0.799731182795699,
        "anatomy_terms": [
          "HP:0000248",
          "HP:0000486",
          "HP:0001159",
          "HP:0001363"
        ],
        "blood_status": "not_expressed"
      }
    ],
    "phenotype_links": [
      {
        "case_id": "CASE001",
        "hpo_id": "HP:0000248",
        "hpo_label": "Brachycephaly",
        "table_state": "not_in_table",
        "cell_types": [],
        "cell_types_in_slices": [],
        "anatomy_status": "linked",
        "anatomy_level": 0,
        "anatomy_via": [
          "HP:0000248|UBERON:9999991"
        ],
        "tissues": [
          "Synthetic_Tissue_A"
        ]
      },
      {
        "case_id": "CASE001",
        "hpo_id": "HP:0000486",
        "hpo_label": "Strabismus",
        "table_state": "not_in_table",
        "cell_types": [],
        "cell_types_in_slices": [],
        "anatomy_status": "linked",
        "anatomy_level": 1,
        "anatomy_via": [
          "HP:0000478|UBERON:9999993"
        ],
        "tissues": [
          "Synthetic_Tissue_C"
        ]
      },
      {
        "case_id": "CASE001",
        "hpo_id": "HP:0001159",
        "hpo_label": "Syndactyly",
        "table_state": "linked",
        "cell_types": [
          "CL:9999999"
        ],
        "cell_types_in_slices": [
          "CL:9999999"
        ],
        "anatomy_status": "too_general",
        "anatomy_level": 1,
        "anatomy_via": [],
        "tissues": []
      },
      {
        "case_id": "CASE001",
        "hpo_id": "HP:0001363",
        "hpo_label": "Craniosynostosis",
        "table_state": "tested_no_link",
        "cell_types": [],
        "cell_types_in_slices": [],
        "anatomy_status": "linked",
        "anatomy_level": 0,
        "anatomy_via": [
          "HP:0001363|UBERON:9999999"
        ],
        "tissues": [
          "Synthetic_Tissue_A",
          "Synthetic_Tissue_B"
        ]
      }
    ],
    "references": [
      {
        "role": "phenotype_celltype",
        "file": "phenomix_results.csv",
        "database": "synthetic HPO-to-cell-type table",
        "release": "synthetic-1",
        "retrieved": "2026-12-06",
        "sha256": "6efcbcc26fb202e52caa8129c1624b1452c2a19079d259f9680bb0291296e21b",
        "url": null
      },
      {
        "role": "celltype_map",
        "file": "celltype_maps.tsv",
        "database": "synthetic cell-type name map",
        "release": "synthetic-1",
        "retrieved": "2026-12-06",
        "sha256": "444ddbbec399ae9a48b5b36443b2ad401f9d9cf3cb71c3b0d7ec28aaf4db3da6",
        "url": null
      },
      {
        "role": "hpo",
        "file": "hp-base.obo",
        "database": "synthetic HPO anatomy links",
        "release": "2026-09-01",
        "retrieved": "2026-12-06",
        "sha256": "47b86b23f17e9f2c4dbcb9d78b82868560e1fb8be0f2ffdf4ca6eaa04df3e4b5",
        "url": null
      },
      {
        "role": "anatomy",
        "file": "uberon-basic.obo",
        "database": "synthetic anatomy ontology",
        "release": "synthetic-1",
        "retrieved": "2026-12-06",
        "sha256": "8e717300dd098cdd0b07096066bfe49c2c7e3b49362340bfa26ccbd873cbb51b",
        "url": null
      },
      {
        "role": "tissue_expression",
        "file": "gene_median_tpm.gct",
        "database": "synthetic tissue expression table",
        "release": "synthetic-1",
        "retrieved": "2026-12-06",
        "sha256": "2bdefc326cb2f1295ec682555a5ce9648fb5e6167427f68bdf97e947790bf6a3",
        "url": null
      },
      {
        "role": "tissue_map",
        "file": "tissueSiteDetail.json",
        "database": "synthetic tissue list",
        "release": "synthetic-1",
        "retrieved": "2026-12-06",
        "sha256": "b6021acaef94216f81e3c33ad0e93cc6e0f103b1b610e2b65c06a70d3d16a781",
        "url": null
      }
    ],
    "reference_table": {
      "n_link_rows": 9,
      "n_significant": 6,
      "n_links": 5,
      "n_significant_not_positive": 1,
      "n_unusable_estimate": 0,
      "n_unusable_q": 0,
      "n_tested_phenotypes": 4,
      "n_tissues_with_anatomy": 7,
      "synthetic": true
    },
    "slices": [
      {
        "manifest": "atlas_slice.json",
        "sha256": "b7367bcddab57b3270a170388945e3097e02568162a90f17830aff08849e1e2e",
        "source": {
          "name": "synthetic atlas in the layout of CZ CELLxGENE Census",
          "release": "synthetic-release",
          "schema_version": null,
          "retrieved": "2026-12-06"
        },
        "n_cells": 105,
        "presence_matrix": true
      }
    ]
  }
}\
""", 'tables/expression_matches.tsv': """\
evidence_id	case_id	gene_id	gene_symbol	moi	outcome	value	tier	celltype_state	celltype_slice	celltype_best	celltype_best_label	celltype_fraction	celltype_max_unlinked	celltype_mean_unlinked	celltype_n_linked	celltype_n_unlinked	celltype_focus	celltype_support	celltype_n_phenotypes	celltype_n_set_aside	celltype_tau	celltype_terms	anatomy_state	anatomy_best	anatomy_tpm	anatomy_max_unlinked	anatomy_mean_unlinked	anatomy_n_linked	anatomy_n_unlinked	anatomy_focus	anatomy_support	anatomy_n_phenotypes	anatomy_n_set_aside	anatomy_set_aside	anatomy_tau	anatomy_terms	blood_status
CASE001.phenotype-expression-matcher.9b83b29abf711908	CASE001	ENSG99999999904	FAKE-CLONE.4	AD	not_assessable	0		not_assessable: the gene is not in the slice															not_assessable: the gene is not in the tissue table													HP:0000248;HP:0000486;HP:0001159;HP:0001363	unknown
CASE001.phenotype-expression-matcher.731cc5a202611abc	CASE001	HGNC:99999901	FAKE1	AD	celltype_enriched	1	supporting	enriched	b7367bcddab5	CL:9999999	synthetic cell type A	0.8	0.08	0.0533333	1	3	CL:9999999	1	1	0	0.933333	HP:0001159	none: not the fold over the unlinked tissues	Synthetic_Tissue_A	3.1	12.5	6.025	1	4	Synthetic_Tissue_A	2	3	2		0.710667	HP:0000248;HP:0000486;HP:0001363	expressed
CASE001.phenotype-expression-matcher.1f9f347e12fc763d	CASE001	HGNC:99999902	FAKE2	AR	celltype_enhanced	0.5	supporting	enhanced	b7367bcddab5	CL:9999999	synthetic cell type A	0.8	0.32	0.173333	1	3	CL:9999999	1	1	0	0.783333	HP:0001159	none: below the detection level in every scored tissue	Synthetic_Tissue_A	0.6	1.3	0.725	1	4	Synthetic_Tissue_A	2	3	2		0.512821	HP:0000248;HP:0000486;HP:0001363	not_expressed
CASE001.phenotype-expression-matcher.71b9421d02793314	CASE001	HGNC:99999903	FAKE3	AD	anatomy_enriched	0.5	supporting	none: not the fold over the unlinked cell types	b7367bcddab5	CL:9999999	synthetic cell type A	0.48	0.52	0.493333	1	3	CL:9999999	1	1	0	0.0769231	HP:0001159	enriched	Synthetic_Tissue_A	40.2	8.1	4.35	1	4	Synthetic_Tissue_A	2	3	2		0.898425	HP:0000248;HP:0000486;HP:0001363	expressed
CASE001.phenotype-expression-matcher.0dff8a9419209359	CASE001	HGNC:99999905	FAKE5	AD	assessed_nothing	0		none: below the detection level in every scored cell type	b7367bcddab5	CL:9999999	synthetic cell type A	0.04	0.8	0.293333	1	3	CL:9999999	1	1	0	0.95	HP:0001159	none: not the fold over the unlinked tissues	Synthetic_Tissue_A	3.3	3.6	3.125	1	4	Synthetic_Tissue_A	2	3	2		0.896111	HP:0000248;HP:0000486;HP:0001363	expressed
CASE001.phenotype-expression-matcher.1ddb3d31770bb5fc	CASE001	HGNC:99999906	FAKE6	AD	anatomy_enhanced	0.25	supporting	not_assessable: the slice has no unit for the gene among the cell types the most phenotypes are linked to (CL:9999999: no dataset of these cells measured the gene)															enhanced	Synthetic_Tissue_A	12.4	4	1.5	1	4	Synthetic_Tissue_A	2	3	2		0.799731	HP:0000248;HP:0000486;HP:0001159;HP:0001363	not_expressed
""", 'tables/phenotype_links.tsv': """\
case_id	hpo_id	hpo_label	table_state	cell_types	cell_types_in_slices	anatomy_status	anatomy_level	anatomy_via	tissues
CASE001	HP:0000248	Brachycephaly	not_in_table			linked	0	HP:0000248|UBERON:9999991	Synthetic_Tissue_A
CASE001	HP:0000486	Strabismus	not_in_table			linked	1	HP:0000478|UBERON:9999993	Synthetic_Tissue_C
CASE001	HP:0001159	Syndactyly	linked	CL:9999999	CL:9999999	too_general	1		
CASE001	HP:0001363	Craniosynostosis	tested_no_link			linked	0	HP:0001363|UBERON:9999999	Synthetic_Tissue_A;Synthetic_Tissue_B
"""})


# ------------------------------------------- without the atlas-slice source


def test_without_a_slice_the_anatomy_route_still_answers(tmp_path):
    """BUILD_STATUS gate: the skill works with the atlas-slice source removed. Every phenotype
    then goes through the anatomy route; nothing cites a slice."""
    assert run(tmp_path / "out", atlas=None) == 0
    assert brief(tmp_path / "out") == {**DEMO_EXPECTED, "FAKE1": (0, None, [], True), "FAKE2": (0, None, [], True)}
    rows = cio.read_jsonl(tmp_path / "out" / "evidence.jsonl")
    assert cio.validate_rows(rows, cio.load_schema("evidence-row", SCHEMAS)) == []
    assert not any(source.get("contract", "").startswith("atlas-slice/") for row in rows for source in row["sources"] if source["type"] == "file")
    assert "no atlas slice" in (tmp_path / "out" / "report.md").read_text().lower()


def test_a_counted_cell_type_row_without_its_slice_source_breaks_the_contract(demo_out):
    """evidence-row/1.0: a celltype_expression row with a non-zero value cites the atlas slice
    manifest, and check_file_sources wants its /file entry."""
    row = rows_of(demo_out)["FAKE1"]
    schema = cio.load_schema("evidence-row", SCHEMAS)
    assert cio.validate(row, schema) == []
    stripped = {**row, "sources": [s for s in row["sources"] if s.get("contract") != "atlas-slice/1.0"]}
    assert cio.validate(stripped, schema) != []
    counts_only = {**row, "sources": [s for s in row["sources"] if s.get("pointer") != "/file"]}
    files = {"candidates.tsv": DEMO / "candidates.tsv", "atlas_slice.json": DEMO / "atlas" / "atlas_slice.json"}
    assert any("/file" in problem for problem in cio.check_file_sources([counts_only], files, SCHEMAS))


# ------------------------------------------------------------- phenotypes


def _hpo_variant(tmp_path: Path, edit) -> Path:
    lines = (DEMO / "hpo_terms.tsv").read_text().split("\n")
    path = tmp_path / "hpo_terms.tsv"
    path.write_text("\n".join(lines[:2] + edit(lines[2:-1])) + "\n")
    return path


def test_an_excluded_phenotype_is_never_scored(tmp_path):
    """PLAN.md 5.2: excluded terms are never scored against a gene. With syndactyly excluded
    and seizure observed, FAKE1 loses its support and FAKE5, high in the cell type linked to
    seizure, gains it; a relative's seizure alone (the demo) gives FAKE5 nothing."""
    def swap(lines):
        out = []
        for line in lines:
            cells = line.split("\t")
            if cells[1] == "proband" and cells[3] == "HP:0001159":
                cells[5] = "excluded"
            elif cells[1] == "proband" and cells[3] == "HP:0001250":
                cells[5] = "observed"
            out.append("\t".join(cells))
        return out

    assert run(tmp_path / "out", hpo=_hpo_variant(tmp_path, swap)) == 0
    found = brief(tmp_path / "out")
    assert found["FAKE5"] == (1.0, "supporting", ["celltype_expression"], True)
    assert found["FAKE1"][0] == 0 and found["FAKE1"][3] is True


def test_the_order_of_the_phenotype_lines_does_not_matter(demo_out, tmp_path):
    assert run(tmp_path / "out", hpo=_hpo_variant(tmp_path, lambda lines: lines[::-1])) == 0
    assert (tmp_path / "out" / "evidence.jsonl").read_bytes() == (demo_out / "evidence.jsonl").read_bytes()


def test_no_observed_phenotype_makes_every_gene_not_assessable(tmp_path):
    hpo = _hpo_variant(tmp_path, lambda lines: [line for line in lines if "\texcluded\t" in line or "\trelative\t" in line])
    assert run(tmp_path / "out", hpo=hpo) == 0
    rows = rows_of(tmp_path / "out")
    assert all(row["assessable"] is False and row["value"] == 0 and "observed" in row["not_assessable_reason"] for row in rows.values())
    # the blood table does not depend on the phenotypes
    assert len(cio.read_tsv(tmp_path / "out" / "blood_expression.tsv", cio.load_schema("blood-expression", SCHEMAS))) == 6


def test_a_phenopacket_gives_the_same_rows_as_the_table(demo_out, tmp_path):
    resource = {"id": "hp", "name": "human phenotype ontology", "url": "http://purl.obolibrary.org/obo/hp.owl", "version": "2026-09-01", "namespacePrefix": "HP",
                "iriPrefix": "http://purl.obolibrary.org/obo/HP_"}
    packet = {"id": "CASE001", "subject": {"id": "PROBAND"},
              "metaData": {"created": "2026-12-06T00:00:00Z", "createdBy": "synthetic", "resources": [resource], "phenopacketSchemaVersion": "2.0"},
              "phenotypicFeatures": [{"type": {"id": "HP:0001159", "label": "Syndactyly"}}, {"type": {"id": "HP:0001363", "label": "Craniosynostosis"}},
                                     {"type": {"id": "HP:0000486", "label": "Strabismus"}}, {"type": {"id": "HP:0001250", "label": "Seizure"}, "excluded": True},
                                     {"type": {"id": "HP:0000248", "label": "Brachycephaly"}}]}
    assert cio.validate(packet, cio.load_schema("phenopacket", SCHEMAS)) == []
    path = tmp_path / "phenopacket.json"
    path.write_text(json.dumps(packet))
    argv = ["--candidates", str(DEMO / "candidates.tsv"), "--phenopacket", str(path), "--refs", str(DEMO / "refs"), "--atlas", str(DEMO / "atlas"), "--retrieved", "2026-12-06", "--output", str(tmp_path / "out")]
    assert pem.main(argv) == 0
    assert brief(tmp_path / "out") == DEMO_EXPECTED


# ----------------------------------------------------------------- slices

FLAT = {"ENSG99999999901": [20, 1, 1, 2], "ENSG99999999902": [20, 8, 2, 3], "ENSG99999999903": [12, 12, 13, 12]}


def test_a_slice_with_too_few_other_cell_types_is_not_read_as_specific(tmp_path):
    """Two cell types cannot show specificity: the cell-type route is not assessable, and
    syndactyly, which only that route could answer here, adds nothing."""
    manifest = write_slice(tmp_path / "slice", {gene: counts[:2] for gene, counts in FLAT.items()}, cell_types=CELL_TYPES[:2])
    assert run(tmp_path / "out", atlas=manifest) == 0
    assert brief(tmp_path / "out")["FAKE1"] == (0, None, [], True)
    table = (tmp_path / "out" / "tables" / "expression_matches.tsv").read_text()
    assert "outside the linked" in table


def test_too_few_cells_of_a_type_do_not_count(tmp_path):
    manifest = write_slice(tmp_path / "slice", {gene: [min(n, 19) for n in counts] for gene, counts in FLAT.items()}, cells=19)
    assert run(tmp_path / "out", atlas=manifest) == 0
    assert brief(tmp_path / "out")["FAKE1"] == (0, None, [], True)


def test_without_a_presence_matrix_a_zero_is_not_read_as_measured(tmp_path):
    """A slice without the presence matrix cannot tell 'no count' from 'not measured': a cell
    type with no count for the gene is left out, so FAKE1, with counts in type A only, has
    nothing to be compared with and is not assessable on the cell-type route."""
    only_a = {"ENSG99999999901": [20, 0, 0, 0]}
    with_presence = write_slice(tmp_path / "known", only_a)
    assert run(tmp_path / "out1", atlas=with_presence) == 0
    assert brief(tmp_path / "out1")["FAKE1"] == (1.0, "supporting", ["celltype_expression"], True)
    without = write_slice(tmp_path / "unknown", only_a, presence=None)
    assert run(tmp_path / "out2", atlas=without) == 0
    assert brief(tmp_path / "out2")["FAKE1"] == (0, None, [], True)


def test_a_gene_no_dataset_measured_falls_back_to_the_tissues(tmp_path):
    manifest = write_slice(tmp_path / "slice", {"ENSG99999999903": [25, 0, 0, 0]}, presence={"ENSG99999999903": False})
    assert run(tmp_path / "out", atlas=manifest) == 0
    assert brief(tmp_path / "out")["FAKE3"] == (0.5, "supporting", ["anatomy_expression"], True)


def test_two_slices_count_once_and_the_better_one_is_cited(tmp_path):
    weak = write_slice(tmp_path / "weak", {"ENSG99999999901": [20, 8, 2, 3]})
    strong = write_slice(tmp_path / "strong", {"ENSG99999999901": [20, 1, 1, 2]})
    assert run(tmp_path / "out", "--atlas", str(strong), atlas=weak) == 0
    row = rows_of(tmp_path / "out")["FAKE1"]
    assert row["value"] == 1.0 and len(cio.read_jsonl(tmp_path / "out" / "evidence.jsonl")) == 6
    cited = {s["sha256"] for s in row["sources"] if s.get("contract") == "atlas-slice/1.0"}
    assert cited == {hashlib.sha256(strong.read_bytes()).hexdigest()}


def test_a_slice_that_does_not_match_its_manifest_is_refused(tmp_path, capsys):
    shutil.copytree(DEMO / "atlas", tmp_path / "atlas")
    with (tmp_path / "atlas" / "atlas_slice.h5ad").open("ab") as handle:
        handle.write(b"\0")
    assert run(tmp_path / "out", atlas=tmp_path / "atlas" / "atlas_slice.json") == 2
    assert "atlas_slice" in capsys.readouterr().err and not (tmp_path / "out" / "evidence.jsonl").exists()


def test_a_symbol_on_two_genes_of_the_slice_is_not_used(tmp_path):
    """FAKE5 has no Ensembl identifier in the candidates table and is found by its symbol; two
    genes of a slice under that symbol are not a match."""
    counts = {"ENSG99999999905": [20, 1, 1, 1], "ENSG99999999907": [20, 1, 1, 1]}
    manifest = write_slice(tmp_path / "slice", counts, symbols={"ENSG99999999905": "FAKE5", "ENSG99999999907": "FAKE5"})
    assert run(tmp_path / "out", atlas=manifest) == 0
    assert brief(tmp_path / "out")["FAKE5"] == (0, None, [], True)
    single = write_slice(tmp_path / "single", {"ENSG99999999905": [20, 1, 1, 1]}, symbols={"ENSG99999999905": "FAKE5"})
    assert run(tmp_path / "out2", atlas=single) == 0
    assert brief(tmp_path / "out2")["FAKE5"] == (1.0, "supporting", ["celltype_expression"], True)


def test_a_symbol_on_two_lines_of_the_tissue_table_is_unknown_in_blood_and_not_assessable(tmp_path):
    """The demo tissue table holds FAKE3 twice, as GTEx holds a gene of the pseudoautosomal
    region (its second line ends in _PAR_Y). With its Ensembl identifier the candidate finds
    one line (blood: expressed, 8.1 TPM, the demo's row). Found by symbol alone, two lines
    are not a match: the blood status is unknown, never a guess between the two, and the
    anatomy route is not assessable. Level 2, part D, draws no such gene (VALIDATION.md)."""
    text = (DEMO / "candidates.tsv").read_text(encoding="utf-8")
    assert text.count("\tFAKE3\tENSG99999999903\t") == 1
    candidates = tmp_path / "candidates.tsv"
    candidates.write_text(text.replace("\tFAKE3\tENSG99999999903\t", "\tFAKE3\t\t"), encoding="utf-8")
    assert run(tmp_path / "out", atlas=None, candidates=candidates) == 0
    blood = {row["gene_symbol"]: (row["blood_status"], row["tpm"]) for row in cio.read_tsv(tmp_path / "out" / "blood_expression.tsv", cio.load_schema("blood-expression", SCHEMAS))}
    assert blood["FAKE3"] == ("unknown", None) and blood["FAKE1"] == ("expressed", 12.5)
    assert brief(tmp_path / "out")["FAKE3"] == (0, None, [], False)
    table = (tmp_path / "out" / "tables" / "expression_matches.tsv").read_text(encoding="utf-8")
    assert "the tissue table has more than one line for the gene" in next(line for line in table.split("\n") if "\tFAKE3\t" in line)


# ------------------------------------------------------------------ refusals


def test_refusals_exit_2_and_write_nothing(tmp_path, capsys):
    assert run(tmp_path / "a", refs=tmp_path / "no-refs") == 2
    assert "pem_prepare_refs" in capsys.readouterr().err
    assert pem.main(["--output", str(tmp_path / "b")]) == 2
    assert pem.main(["--demo"]) == 2
    assert run(tmp_path / "c", "--retrieved", "yesterday") == 2
    config = tmp_path / "config.json"
    config.write_text(json.dumps({"no_such_setting": 1}))
    assert run(tmp_path / "d", "--config", str(config)) == 2
    for name in "abcd":
        assert not (tmp_path / name / "evidence.jsonl").exists()


def test_an_output_folder_with_evidence_is_not_overwritten(demo_out, capsys):
    assert pem.main(["--demo", "--output", str(demo_out)]) == 2
    assert "already holds" in capsys.readouterr().err


def test_candidates_out_of_contract_are_refused(tmp_path, capsys):
    lines = (DEMO / "candidates.tsv").read_text().split("\n")
    path = tmp_path / "candidates.tsv"
    path.write_text("\n".join(lines[:2] + lines[2:-1][::-1]) + "\n")
    assert run(tmp_path / "out", candidates=path) == 2
    assert "candidates/1.0" in capsys.readouterr().err


def test_config_can_move_a_cut_off_and_the_report_says_so(tmp_path):
    config = tmp_path / "config.json"
    config.write_text(json.dumps({"enrichment_fold": 2}))
    assert run(tmp_path / "out", "--config", str(config)) == 0
    assert brief(tmp_path / "out")["FAKE2"] == (1.0, "supporting", ["celltype_expression"], True)
    assert "2-fold" in (tmp_path / "out" / "report.md").read_text()


# ------------------------------------------- the direction of an association


def refs_variant(folder: Path, edits: dict) -> Path:
    """A copy of the demo bundle with some files rewritten (name to a function of the text)
    and the manifest's checksums brought up to date."""
    shutil.copytree(DEMO / "refs", folder)
    manifest = json.loads((folder / "pem_refs.json").read_text(encoding="utf-8"))
    for name, edit in edits.items():
        text = edit((folder / name).read_text(encoding="utf-8"))
        (folder / name).write_bytes(text.encode("utf-8"))
        entry = next(entry for entry in manifest["files"].values() if entry["path"] == name)
        entry["sha256"], entry["bytes"] = hashlib.sha256(text.encode("utf-8")).hexdigest(), len(text.encode("utf-8"))
    (folder / "pem_refs.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return folder


NEGATIVE_ROW = "SyntheticAtlasOne,9,HP:0001363,Synthetic_cells_B,x,-0.09,0.01,-9.5,8e-05,8e-05,0.004,-0.09,-9.5,0.004,2,0.2"


def test_a_significant_row_with_a_negative_coefficient_links_nothing(tmp_path):
    """The demo table holds one row with q 0.004 and a negative coefficient: craniosynostosis
    (observed) with cell type B, where FAKE5 alone is detected. A negative coefficient says
    the phenotype's genes are less specific to the cell type; it is no link (pem_defaults.json,
    link_estimate_above; the source's own filter keeps no such row, tests/test_pem_refs.py).
    The same file with the sign turned gives FAKE5 full support, so the sign is what decides.
    min_background is 2 and max_focus_share 0.5 in both runs, because the demo slice has only
    four cell types with enough cells: with the turned row, syndactyly points to A and
    craniosynostosis to B, both are scored (a tie), and two are left unlinked."""
    assert NEGATIVE_ROW in (DEMO / "refs" / "phenomix_results.csv").read_text().split("\n")
    config = tmp_path / "config.json"
    config.write_text(json.dumps({"min_background": 2, "max_focus_share": 0.5}))
    assert run(tmp_path / "negative", "--config", str(config)) == 0
    assert brief(tmp_path / "negative")["FAKE5"] == (0, None, [], True)
    links = (tmp_path / "negative" / "tables" / "phenotype_links.tsv").read_text()
    assert "HP:0001363\tCraniosynostosis\ttested_no_link\t\t\t" in links
    turned = refs_variant(tmp_path / "refs", {"phenomix_results.csv": lambda text: text.replace(NEGATIVE_ROW, NEGATIVE_ROW.replace("-0.09", "0.09").replace("-9.5", "9.5"))})
    assert run(tmp_path / "positive", "--config", str(config), refs=turned) == 0
    assert brief(tmp_path / "positive")["FAKE5"] == (1.0, "supporting", ["celltype_expression"], True)
    assert "HP:0001363\tCraniosynostosis\tlinked\tCL:9999998\tCL:9999998\t" in (tmp_path / "positive" / "tables" / "phenotype_links.tsv").read_text()


def test_no_row_cites_a_line_with_a_negative_coefficient(demo_out):
    quoted = [source for row in cio.read_jsonl(demo_out / "evidence.jsonl") for source in row["sources"] if source.get("database") == "synthetic HPO-to-cell-type table"]
    assert quoted
    for source in quoted:
        assert float(source["quote"].split(",")[5]) > 0     # the estimate column of the quoted line
        assert "estimate " in source["locator"]


def test_result_counts_links_and_significant_rows_apart(demo_out):
    data = json.loads((demo_out / "result.json").read_text(encoding="utf-8"))["data"]
    table = data["reference_table"]
    assert (table["n_link_rows"], table["n_significant"], table["n_links"], table["n_significant_not_positive"]) == (9, 6, 5, 1)
    assert data["defaults"]["link_estimate_above"] == 0 and data["defaults"]["link_estimate_column"] == "estimate"
    # the pins of the bundle builder and the endpoint of the validation are not settings of a run
    assert "reference_sources" not in data["defaults"] and "level2_blood_endpoint" not in data["defaults"]
    report = (demo_out / "report.md").read_text(encoding="utf-8")
    assert "below 0.05 and `estimate` above 0" in report
    assert "6 rows of the table have `q` below 0.05; 5 of them are links, 1 has a coefficient that is not positive" in report


def test_a_setting_that_would_take_negative_associations_for_links_is_refused(tmp_path, capsys):
    for n, override in enumerate(({"link_estimate_above": -0.1}, {"link_estimate_above": float("nan")}, {"link_estimate_column": "no_such_column"})):
        config = tmp_path / f"config{n}.json"
        config.write_text(json.dumps(override))
        assert run(tmp_path / f"out{n}", "--config", str(config)) == 2
        assert "link_estimate" in capsys.readouterr().err
        assert not (tmp_path / f"out{n}" / "evidence.jsonl").exists()


# ------------------- tissues of phenotypes the cell-type route answered


def test_tissues_of_a_phenotype_answered_through_cell_types_are_no_background(tmp_path):
    """SKILL.md, Algorithm: the background is 'the measured units no observed phenotype is
    linked to'. Seizure (observed here) is answered on the cell-type route for FAKE3 and is
    linked by ontology to tissue D; craniosynostosis, strabismus and brachycephaly go to the
    anatomy route (tissues A and B, C, A: the focus is A). FAKE3 has 40.2 TPM in A and, in
    this variant of the table, 30 in D. D is linked to an observed phenotype, so it is no
    background: the others are E 3.2, F 1.7 and whole blood 8.1, and 40.2 >= 4 x 8.1 = 32.4:
    enriched (0.5). Reading D as background, as 0.1.0 did, 40.2 < 4 x 30 and
    40.2 < 4 x (30 + 3.2 + 1.7 + 8.1) / 4 = 43: nothing. The slice has seven cell types so
    that the two scored on the cell-type route (A for syndactyly, B for seizure: a tie) are
    2 of 7 compared, within the cap of 0.3."""
    hpo = _hpo_variant(tmp_path, lambda lines: [line.replace("\texcluded\t", "\tobserved\t") if "\tproband\t" in line else line for line in lines])
    seven = CELL_TYPES + [("CL:9999995", "synthetic cell type E"), ("CL:9999994", "synthetic cell type F"), ("CL:9999993", "synthetic cell type G")]
    manifest = write_slice(tmp_path / "slice", {"ENSG99999999903": [12, 12, 13, 12, 12, 12, 12]}, cell_types=seven)
    line = "ENSG99999999903.2\tFAKE3\t40.2\t55\t2.1\t5\t4.4\t3.2\t1.7\t8.1\t60.3"
    bundle = refs_variant(tmp_path / "refs", {"gene_median_tpm.gct": lambda text: text.replace(line, line.replace("\t4.4\t", "\t30\t"))})
    assert line.replace("\t4.4\t", "\t30\t") in (bundle / "gene_median_tpm.gct").read_text()
    assert run(tmp_path / "out", atlas=manifest, hpo=hpo, refs=bundle) == 0
    row = rows_of(tmp_path / "out")["FAKE3"]
    assert (row["value"], row["tier"], row["basis"], row["assessable"]) == (0.5, "supporting", ["anatomy_expression"], True)
    assert "every one of the 3 tissues" in row["rationale"]
    header, *lines = (tmp_path / "out" / "tables" / "expression_matches.tsv").read_text().split("\n")
    record = dict(zip(header.split("\t"), next(line for line in lines if "\tFAKE3\t" in line).split("\t")))
    assert record["celltype_terms"] == "HP:0001159;HP:0001250" and record["anatomy_terms"] == "HP:0000248;HP:0000486;HP:0001363"
    assert (record["anatomy_n_linked"], record["anatomy_n_unlinked"], record["anatomy_max_unlinked"]) == ("1", "3", "8.1")
    assert (record["celltype_focus"], record["celltype_support"], record["celltype_n_phenotypes"], record["celltype_n_set_aside"]) == ("CL:9999998;CL:9999999", "1", "2", "0")
    # set aside on the anatomy route: D by the cell-type route, B and C by the focus
    assert (record["anatomy_focus"], record["anatomy_support"], record["anatomy_n_phenotypes"], record["anatomy_n_set_aside"], record["anatomy_set_aside"]) == (
        "Synthetic_Tissue_A", "2", "3", "3", "Synthetic_Tissue_D")


# ------------------------------------------------ many phenotypes: the focus


def _record(out: Path, symbol: str) -> dict:
    header, *lines = (out / "tables" / "expression_matches.tsv").read_text(encoding="utf-8").split("\n")
    return dict(zip(header.split("\t"), next(line for line in lines if f"\t{symbol}\t" in line).split("\t")))


def _without(*terms: str):
    return lambda lines: [line for line in lines if line.split("\t")[3] not in terms or line.split("\t")[1] != "proband"]


def test_a_gene_high_where_one_phenotype_of_three_points_gets_nothing(demo_out, tmp_path):
    """SKILL.md, Algorithm, 'Many phenotypes'. On the anatomy route of the demo, tissue A is
    linked to two phenotypes (craniosynostosis, brachycephaly) and tissues B and C to one
    each. FAKE5 has 30 TPM in C and about 3 everywhere else. Scored in A only: 3.3 against
    the unlinked D 3.1, E 2.8, F 3.6 and blood 3.0, nothing. With strabismus as the only
    phenotype of that route (its tissue: C), the same gene is scored as in 0.1.1:
    30 >= 4 x 3.6 over the six tissues linked to no phenotype, enriched, 0.5. Pooling the
    tissues of every phenotype, as 0.1.1 did, would have scored the demo case too."""
    record = _record(demo_out, "FAKE5")
    assert record["outcome"] == "assessed_nothing" and record["anatomy_state"] == "none: not the fold over the unlinked tissues"
    assert (record["anatomy_best"], record["anatomy_tpm"], record["anatomy_focus"], record["anatomy_support"], record["anatomy_n_phenotypes"]) == ("Synthetic_Tissue_A", "3.3", "Synthetic_Tissue_A", "2", "3")
    assert (record["anatomy_n_linked"], record["anatomy_n_unlinked"], record["anatomy_n_set_aside"], record["anatomy_max_unlinked"]) == ("1", "4", "2", "3.6")
    hpo = _hpo_variant(tmp_path, _without("HP:0001363", "HP:0000248"))
    assert run(tmp_path / "one", hpo=hpo) == 0
    assert brief(tmp_path / "one")["FAKE5"] == (0.5, "supporting", ["anatomy_expression"], True)
    one = _record(tmp_path / "one", "FAKE5")
    assert (one["anatomy_best"], one["anatomy_focus"], one["anatomy_support"], one["anatomy_n_phenotypes"], one["anatomy_n_unlinked"], one["anatomy_n_set_aside"]) == (
        "Synthetic_Tissue_C", "Synthetic_Tissue_C", "1", "1", "6", "0")
    assert "scored in" not in rows_of(tmp_path / "one")["FAKE5"]["rationale"]


def test_the_rationale_says_what_the_gene_was_scored_in(demo_out):
    rows = rows_of(demo_out)
    assert rows["FAKE3"]["rationale"].endswith(
        "The gene was scored in the tissue that the most observed phenotypes are linked to (2 of 3 with a linked tissue); "
        "2 other tissues linked to an observed phenotype were neither scored nor compared with.")
    # one phenotype of the case has a linked cell type in the slice: nothing to add
    assert "scored in" not in rows["FAKE1"]["rationale"]


def test_phenotypes_that_agree_on_no_tissue_are_not_assessable_beyond_the_cap(tmp_path):
    """Without brachycephaly, craniosynostosis (A, B) and strabismus (C) agree on nothing:
    the three tissues share the focus and are 3 of the 7 compared, above max_focus_share
    (0.3). The anatomy route is then not assessable, which is not evidence against: FAKE3 and
    FAKE6 lose their value, FAKE6 (in no slice) is not assessable at all, and no row is
    negative. With the cap raised to 0.5 the three tissues are scored together, as in 0.1.1."""
    hpo = _hpo_variant(tmp_path, _without("HP:0000248"))
    assert run(tmp_path / "out", hpo=hpo) == 0
    found = brief(tmp_path / "out")
    assert found["FAKE3"] == (0, None, [], True) and found["FAKE6"] == (0, None, [], False) and found["FAKE1"] == DEMO_EXPECTED["FAKE1"]
    assert all(row["value"] >= 0 for row in rows_of(tmp_path / "out").values())
    record = _record(tmp_path / "out", "FAKE6")
    assert record["anatomy_state"] == "not_assessable: the tissues the phenotypes point to most are more than 0.3 of the tissues compared"
    assert "more than 0.3 of the tissues compared" in rows_of(tmp_path / "out")["FAKE6"]["not_assessable_reason"]
    config = tmp_path / "config.json"
    config.write_text(json.dumps({"max_focus_share": 0.5}))
    assert run(tmp_path / "wide", "--config", str(config), hpo=hpo) == 0
    assert brief(tmp_path / "wide")["FAKE3"] == DEMO_EXPECTED["FAKE3"] and brief(tmp_path / "wide")["FAKE5"] == (0.5, "supporting", ["anatomy_expression"], True)
    assert "more than 0.5 of the units compared" in (tmp_path / "wide" / "report.md").read_text()


def test_the_query_names_the_scored_cell_types_and_none_a_minority_points_to(tmp_path):
    """atlas_query.json asks for what a run can use: the cell types the most phenotypes are
    linked to, and cell types no observed phenotype is linked to. Here two more rows of the
    table link strabismus to cell types A and D: A has two phenotypes (with syndactyly), D
    one. D is neither scored nor background, so it is not asked for; the demo's own query
    (one phenotype with a link, to A) names A and the three others."""
    more = ("SyntheticAtlasOne,10,HP:0000486,Synthetic_cells_A,x,0.1,0.01,10.5,2e-05,2e-05,0.001,0.1,10.5,0.001,2,1.9\n"
            "SyntheticAtlasOne,11,HP:0000486,Synthetic_cells_D,x,0.11,0.01,11.5,2e-05,2e-05,0.001,0.11,11.5,0.001,2,1.9\n")
    bundle = refs_variant(tmp_path / "refs", {"phenomix_results.csv": lambda text: text + more})
    assert run(tmp_path / "out", refs=bundle) == 0
    query = json.loads((tmp_path / "out" / "atlas_query.json").read_text())
    assert [c["id"] for c in query["cell_types"]] == ["CL:9999999", "CL:9999997", "CL:9999998"]
    record = _record(tmp_path / "out", "FAKE1")
    # in the demo slice D is set aside, which leaves two cell types to compare with: too few
    assert record["celltype_state"] == "not_assessable: fewer than 3 measured cell types outside the linked ones"
    assert rows_of(tmp_path / "out")["FAKE1"]["value"] == 0


def test_a_slice_without_the_cell_types_most_phenotypes_point_to_is_not_assessable(tmp_path):
    """SKILL.md, Algorithm, 'Many phenotypes': the focus is counted over every cell type the
    table links, in a slice or not. Here two more rows link strabismus and brachycephaly to
    cell type D, so D has two phenotypes and A (syndactyly) one. A slice of A, B, C and two
    more cell types, without D: the cell-type route is not assessable, and FAKE1, in 20 of 25
    cells of A, gets nothing from it: A is where one phenotype of three points. This is not
    evidence against the gene. The query names D. With D in the slice, the gene is scored in
    D, where it has no count: assessed, nothing."""
    more = ("SyntheticAtlasOne,10,HP:0000486,Synthetic_cells_D,x,0.1,0.01,10.5,2e-05,2e-05,0.001,0.1,10.5,0.001,2,1.9\n"
            "SyntheticAtlasOne,11,HP:0000248,Synthetic_cells_D,x,0.11,0.01,11.5,2e-05,2e-05,0.001,0.11,11.5,0.001,2,1.9\n")
    bundle = refs_variant(tmp_path / "refs", {"phenomix_results.csv": lambda text: text + more})
    others = [("CL:9999995", "synthetic cell type E"), ("CL:9999994", "synthetic cell type F")]
    counts = {"ENSG99999999901": [20, 1, 1, 0, 0]}
    without = write_slice(tmp_path / "without", counts, cell_types=CELL_TYPES[:3] + others)
    assert run(tmp_path / "out", atlas=without, refs=bundle) == 0
    row = rows_of(tmp_path / "out")["FAKE1"]
    assert (row["value"], row["assessable"]) == (0, True) and row["basis"] == []        # the anatomy route still assessed it
    record = _record(tmp_path / "out", "FAKE1")
    assert record["celltype_state"] == "not_assessable: the slice has no unit for the gene among the cell types the most phenotypes are linked to (CL:9999996)"
    assert all(r["value"] >= 0 for r in rows_of(tmp_path / "out").values())
    assert [c["id"] for c in json.loads((tmp_path / "out" / "atlas_query.json").read_text())["cell_types"]][0] == "CL:9999996"
    with_d = write_slice(tmp_path / "with", {"ENSG99999999901": [20, 1, 1, 0, 0, 0]}, cell_types=CELL_TYPES + others)
    assert run(tmp_path / "out2", atlas=with_d, refs=bundle) == 0
    record = _record(tmp_path / "out2", "FAKE1")
    assert record["celltype_state"] == "none: below the detection level in every scored cell type"
    assert (record["celltype_focus"], record["celltype_support"], record["celltype_n_phenotypes"], record["celltype_n_linked"], record["celltype_n_unlinked"], record["celltype_n_set_aside"]) == (
        "CL:9999996", "2", "3", "1", "4", "1")


def test_the_cell_type_route_answers_every_phenotype_the_table_links_when_it_is_assessable(tmp_path):
    """SKILL.md, 'Which route answers which phenotype'. The focus is counted over every
    phenotype the table links, so when the cell-type route is assessable for a gene it has
    answered all of them, also one whose cell types the slice does not hold. Here a further
    row links strabismus to cell type D, and the slice has no D: syndactyly (A) and
    strabismus (D) tie, A is scored. Strabismus is not handed to the fallback for a second
    reading: its tissue C is set aside there, and the fallback answers for craniosynostosis
    and brachycephaly, which the table does not link. FAKE5 (30 TPM in C) stays at nothing."""
    more = "SyntheticAtlasOne,10,HP:0000486,Synthetic_cells_D,x,0.1,0.01,10.5,2e-05,2e-05,0.001,0.1,10.5,0.001,2,1.9\n"
    bundle = refs_variant(tmp_path / "refs", {"phenomix_results.csv": lambda text: text + more})
    five = CELL_TYPES[:3] + [("CL:9999995", "synthetic cell type E"), ("CL:9999994", "synthetic cell type F")]
    manifest = write_slice(tmp_path / "slice", {"ENSG99999999901": [20, 1, 1, 0, 0], "ENSG99999999905": [1, 1, 1, 1, 1]}, cell_types=five, symbols={"ENSG99999999905": "FAKE5"})
    assert run(tmp_path / "out", atlas=manifest, refs=bundle) == 0
    record = _record(tmp_path / "out", "FAKE1")
    assert (record["outcome"], record["celltype_focus"], record["celltype_n_linked"], record["celltype_support"], record["celltype_n_phenotypes"]) == (
        "celltype_enriched", "CL:9999996;CL:9999999", "1", "1", "2")
    assert record["celltype_terms"] == "HP:0000486;HP:0001159" and record["anatomy_terms"] == "HP:0000248;HP:0001363"
    assert record["anatomy_set_aside"] == "Synthetic_Tissue_C"
    assert brief(tmp_path / "out")["FAKE5"] == (0, None, [], True)
    # a gene the cell-type route cannot assess (FAKE6 is in no slice) keeps every phenotype on the fallback
    other = _record(tmp_path / "out", "FAKE6")
    assert other["celltype_terms"] == "" and other["anatomy_terms"] == "HP:0000248;HP:0000486;HP:0001159;HP:0001363" and other["anatomy_set_aside"] == ""


def test_a_share_that_is_no_share_is_refused(tmp_path, capsys):
    for n, value in enumerate((0, 1.5, float("nan"), "0.3", True)):
        config = tmp_path / f"config{n}.json"
        config.write_text(json.dumps({"max_focus_share": value}))
        assert run(tmp_path / f"out{n}", "--config", str(config)) == 2
        assert "max_focus_share" in capsys.readouterr().err
        assert not (tmp_path / f"out{n}" / "evidence.jsonl").exists()


# ------------------------------------------------- the example in SKILL.md


def test_the_example_output_in_skill_md_is_the_demo_report(demo_out):
    """The Example Output block shows the report as the code writes it: every table line and
    the line of counts are lines of a fresh demo report."""
    text = (SKILL_DIR / "SKILL.md").read_text(encoding="utf-8")
    block = text.split("## Example Output", 1)[1].split("```", 2)[1]
    shown = [line for line in block.split("\n") if line.startswith("| FAKE") or line.startswith("**Rows written**")]
    assert len(shown) == 7
    report = (demo_out / "report.md").read_text(encoding="utf-8").split("\n")
    for line in shown:
        assert line in report, line
