#!/usr/bin/env python3
"""Rebuild the synthetic demo of phenotype-expression-matcher.

Everything written here is invented: genes FAKE1 to FAKE6, cell types CL:9999995 to
CL:9999999 and anatomy terms UBERON:9999990 to UBERON:9999999 do not exist (none resolved
at www.ebi.ac.uk/ols4 on 2026-12-06). The HPO identifiers and names are real terms of the
contract examples; every link from them to a cell type, an anatomy term or a tissue is
synthetic. Only the layouts are real:

- ``refs/phenomix_results.csv``: the column line of ``phenomix_results.tsv.gz`` of
  MSTExplorer release v0.1.10 (comma-separated despite its name), read 2026-12-06;
- ``refs/celltype_maps.tsv``: the four columns of MSTExplorer's ``celltype_maps`` data frame;
- ``refs/hp-base.obo`` and ``refs/uberon-basic.obo``: OBO 1.2 stanzas with the tags the
  real files use (``is_a``, ``alt_id``, ``intersection_of: RO:0000052 UBERON:...``,
  ``relationship: part_of``);
- ``refs/gene_median_tpm.gct``: GCT 1.2 as GTEx ships its median TPM table (``#1.2``, a
  line of row and column counts, ``Name``, ``Description`` and one column per tissue);
- ``refs/tissueSiteDetail.json``: the ``data`` and ``paging_info`` keys and the record
  fields of the GTEx Portal API ``dataset/tissueSiteDetail``;
- ``atlas/``: an ``atlas-slice/1.0`` manifest and an ``.h5ad`` with the obs, var and uns
  entries cellxgene-census-fetch writes.

Run it only to change the demo; the tests read the committed files. The ``.h5ad`` is not
byte-identical between runs of this script, so the manifest and every snapshot change
with it.

    uv run python skills/phenotype-expression-matcher/demo/build_demo.py [--keep-atlas]

``--keep-atlas`` rewrites the text files only and leaves ``atlas/`` as it is.
"""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

DEMO = Path(__file__).resolve().parent
REFS = DEMO / "refs"
ATLAS = DEMO / "atlas"
DATE = "2026-12-06"
# The writer the synthetic slice manifest names: the atlas fetcher and its release whose
# layout the demo slice copies. Not this skill's own version, which is read from SKILL.md.
SLICE_WRITER = ("cellxgene-census-fetch", "0.1.0")
REPORT_SHA = hashlib.sha256(b"synthetic report of the phenotype-expression-matcher demo").hexdigest()

GENES = [  # symbol, gene_id, ensembl id
    ("FAKE1", "HGNC:99999901", "ENSG99999999901"),
    ("FAKE2", "HGNC:99999902", "ENSG99999999902"),
    ("FAKE3", "HGNC:99999903", "ENSG99999999903"),
    ("FAKE-CLONE.4", "ENSG99999999904", "ENSG99999999904"),
    ("FAKE5", "HGNC:99999905", "ENSG99999999905"),
    ("FAKE6", "HGNC:99999906", "ENSG99999999906"),
]

CELL_TYPES = [  # id, label, cells
    ("CL:9999999", "synthetic cell type A", 25),
    ("CL:9999998", "synthetic cell type B", 25),
    ("CL:9999997", "synthetic cell type C", 25),
    ("CL:9999996", "synthetic cell type D", 25),
    ("CL:9999995", "synthetic cell type E", 5),
]
# Cells with a count above zero, of 25 (5 for type E), per gene in the slice.
DETECTED = {
    "ENSG99999999901": [20, 1, 1, 2, 0],   # in A only: enriched
    "ENSG99999999902": [20, 8, 2, 3, 5],   # highest in A, B not far: enhanced
    "ENSG99999999903": [12, 12, 13, 12, 2],  # everywhere: nothing
    "ENSG99999999905": [1, 20, 1, 1, 0],   # in B, which only an excluded phenotype is linked to
    "ENSG99999999906": [0, 0, 0, 0, 0],    # no dataset of the slice measured it
}


def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(text.encode("utf-8"))


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def candidates() -> None:
    header = "case_id\tgene_id\tgene_symbol\tensembl_gene_id\tmoi\tgenome_build\tvariant_key\tproband_genotype\tconsequence\ttranscript_id\thgvs_c\thgvs_p\trs_id\tspliceai_score\tspliceai_source"
    rows = [
        "CASE001\tENSG99999999904\tFAKE-CLONE.4\tENSG99999999904\tAD\tGRCh38\t4-40000-CT-C\t0/1\tframeshift_truncation\tENST99999999904.1\tc.50del\tp.(Leu17fs)\t\t\t",
        "CASE001\tHGNC:99999901\tFAKE1\tENSG99999999901\tAD\tGRCh38\t1-12345-A-G\t0/1\tmissense_variant\tENST99999999901.1\tc.100A>G\tp.(Lys34Glu)\t\t\t",
        "CASE001\tHGNC:99999902\tFAKE2\tENSG99999999902\tAR\tGRCh38\t2-20000-C-T\t0/1\tmissense_variant\tENST99999999902.1\tc.200C>T\tp.(Pro67Leu)\t\t\t",
        "CASE001\tHGNC:99999902\tFAKE2\tENSG99999999902\tAR\tGRCh38\t2-20500-G-A\t0/1\tstop_gained\tENST99999999902.1\tc.300G>A\tp.(Trp100Ter)\t\t\t",
        "CASE001\tHGNC:99999903\tFAKE3\tENSG99999999903\tAD\tGRCh38\t3-30000-G-A\t0/1\tmissense_variant\tENST99999999903.1\tc.300G>A\tp.(Arg100His)\t\t\t",
        "CASE001\tHGNC:99999905\tFAKE5\t\tAD\tGRCh38\t5-50000-T-C\t0/1\tmissense_variant\tENST99999999901.2\tc.500T>C\tp.(Leu167Pro)\t\t\t",
        "CASE001\tHGNC:99999906\tFAKE6\tENSG99999999906\tAD\tGRCh38\t6-60000-A-T\t0/1\tmissense_variant\tENST99999999902.2\tc.600A>T\tp.(Lys200Asn)\t\t\t",
    ]
    _write(DEMO / "candidates.tsv", "#contract=candidates/1.0\n" + header + "\n" + "\n".join(rows) + "\n")


def hpo_terms() -> None:
    header = "case_id\tsubject\trelative\thpo_id\thpo_label\tstatus\tquote\tquote_start\tquote_end\treport_sha256\thpo_release\tproducer_skill\tproducer_version\tmodel\teffort"
    terms = [
        ("proband", "", "HP:0001159", "Syndactyly", "observed", "syndactyly of the left hand", 80, 107),
        ("proband", "", "HP:0001363", "Craniosynostosis", "observed", "craniosynostosis", 112, 128),
        ("proband", "", "HP:0000486", "Strabismus", "observed", "Strabismus was noted at 2 years", 130, 161),
        ("proband", "", "HP:0001250", "Seizure", "excluded", "no history of seizures", 172, 194),
        ("relative", "mother", "HP:0001250", "Seizure", "observed", "her mother had seizures", 200, 223),
        # Added for 0.2.0: a second phenotype that points to tissue A, so that the case has a
        # focus (two of its phenotypes agree on A; strabismus alone points to C). Identifier
        # and name read from hp-base.obo of the HPO release v2025-05-06 on 2026-12-14.
        ("proband", "", "HP:0000248", "Brachycephaly", "observed", "brachycephaly", 229, 242),
    ]
    rows = [f"CASE001\t{s}\t{r}\t{i}\t{label}\t{status}\t{quote}\t{a}\t{b}\t{REPORT_SHA}\t2026-09-01\thpo-extractor\t0.3.0\t\t" for s, r, i, label, status, quote, a, b in terms]
    _write(DEMO / "hpo_terms.tsv", "#contract=hpo-terms/1.0\n" + header + "\n" + "\n".join(rows) + "\n")


def links_table() -> None:
    header = "ctd,model_id,hpo_id,CellType,term,estimate,std.error,statistic,p,model_p,model_q,model_estimate,model_statistic,q,annotLevel,fold_change"
    rows = [  # ctd, hpo, CellType, q, sign of the coefficient
        ("SyntheticAtlasOne", "HP:0001159", "Synthetic_cells_A", "0.0004", ""),
        ("SyntheticAtlasOne", "HP:0001159", "Synthetic_cells_C", "0.61", ""),
        ("SyntheticAtlasTwo", "HP:0001159", "Adult_Synthetic_cell_A", "0.012", ""),
        ("SyntheticAtlasOne", "HP:0001363", "Synthetic_cells_A", "0.48", ""),
        ("SyntheticAtlasOne", "HP:0001363", "Synthetic_cells_C", "0.93", ""),
        ("SyntheticAtlasOne", "HP:0001250", "Synthetic_cells_B", "0.0001", ""),
        ("SyntheticAtlasTwo", "HP:0001250", "Fetus_Synthetic_cell_B", "0.002", ""),
        ("SyntheticAtlasOne", "HP:0000252", "Synthetic_cells_D", "0.003", ""),
        # A significant row with a negative coefficient: the genes of craniosynostosis are less
        # specific to cell type B than other genes. It is no link (pem_defaults.json,
        # link_estimate_above), so FAKE5, high in B only, gets nothing from it.
        ("SyntheticAtlasOne", "HP:0001363", "Synthetic_cells_B", "0.004", "-"),
    ]
    lines = [header]
    for n, (ctd, hpo, cell, q, sign) in enumerate(rows, start=1):
        fold = "0.2" if sign else f"1.{n}"
        lines.append(f"{ctd},{n},{hpo},{cell},x,{sign}0.0{n},0.01,{sign}{n}.5,{float(q) / 50:g},{float(q) / 50:g},{q},{sign}0.0{n},{sign}{n}.5,{q},2,{fold}")
    _write(REFS / "phenomix_results.csv", "\n".join(lines) + "\n")
    maps = [
        ("SyntheticAtlasOne", "Synthetic_cells_A", "CL:9999999", "synthetic cell type A"),
        ("SyntheticAtlasOne", "Synthetic_cells_B", "CL:9999998", "synthetic cell type B"),
        ("SyntheticAtlasOne", "Synthetic_cells_C", "CL:9999997", "synthetic cell type C"),
        ("SyntheticAtlasOne", "Synthetic_cells_D", "CL:9999996", "synthetic cell type D"),
        ("SyntheticAtlasTwo", "Synthetic_cell_A", "CL:9999999", "synthetic cell type A"),
        ("SyntheticAtlasTwo", "Synthetic_cell_B", "CL:9999998", "synthetic cell type B"),
    ]
    _write(REFS / "celltype_maps.tsv", "ctd\tauthor_celltype\tcl_id\tcl_name\n" + "".join("\t".join(m) + "\n" for m in maps))


def ontologies() -> None:
    hp = """format-version: 1.2
data-version: hp/releases/2026-09-01/hp-base.owl
remark: Synthetic file for the demo of phenotype-expression-matcher. The identifiers and names are HPO's; every anatomy link below is invented.
ontology: hp/hp-base

[Term]
id: HP:0000001
name: All

[Term]
id: HP:0000118
name: Phenotypic abnormality
is_a: HP:0000001 ! All
intersection_of: PATO:0000001
intersection_of: RO:0000052 UBERON:9999990

[Term]
id: HP:0000248
name: Brachycephaly
is_a: HP:0000118 ! Phenotypic abnormality
intersection_of: PATO:0000001
intersection_of: RO:0000052 UBERON:9999991

[Term]
id: HP:0000478
name: Abnormality of the eye
is_a: HP:0000118 ! Phenotypic abnormality
intersection_of: PATO:0000001
intersection_of: RO:0000052 UBERON:9999993

[Term]
id: HP:0000486
name: Strabismus
alt_id: HP:0000487
is_a: HP:0000478 ! Abnormality of the eye

[Term]
id: HP:0000487
name: obsolete Congenital strabismus
is_obsolete: true
replaced_by: HP:0000486

[Term]
id: HP:0001159
name: Syndactyly
is_a: HP:0000118 ! Phenotypic abnormality

[Term]
id: HP:0001250
name: Seizure
is_a: HP:0000118 ! Phenotypic abnormality
intersection_of: PATO:0000001
intersection_of: RO:0000052 UBERON:9999994

[Term]
id: HP:0001363
name: Craniosynostosis
is_a: HP:0000118 ! Phenotypic abnormality
intersection_of: PATO:0000001
intersection_of: RO:0002314 UBERON:9999999
intersection_of: RO:0002503 UBERON:9999994

[Typedef]
id: has_part
name: has part
xref: BFO:0000051
"""
    _write(REFS / "hp-base.obo", hp)
    terms = [
        ("UBERON:9999990", "synthetic body", [], []),
        ("UBERON:9999999", "synthetic organ one", ["UBERON:9999990"], []),
        ("UBERON:9999991", "synthetic tissue A site", ["UBERON:9999999"], []),
        ("UBERON:9999992", "synthetic tissue B site", [], ["UBERON:9999999"]),
        ("UBERON:9999993", "synthetic tissue C site", ["UBERON:9999990"], []),
        ("UBERON:9999994", "synthetic tissue D site", ["UBERON:9999990"], []),
        ("UBERON:9999995", "synthetic tissue E site", ["UBERON:9999990"], []),
        ("UBERON:9999996", "synthetic tissue F site", ["UBERON:9999990"], []),
        ("UBERON:9999997", "synthetic blood", ["UBERON:9999990"], []),
    ]
    names = {identifier: name for identifier, name, _, _ in terms}
    out = ["format-version: 1.2", "data-version: uberon/releases/synthetic-1/uberon-basic.owl",
           "remark: Synthetic file for the demo of phenotype-expression-matcher. No term below exists in Uberon.", "ontology: uberon/uberon-basic", ""]
    for identifier, name, is_a, part_of in terms:
        out += ["[Term]", f"id: {identifier}", f"name: {name}"]
        out += [f"is_a: {parent} ! {names[parent]}" for parent in is_a]
        out += [f"relationship: part_of {parent} ! {names[parent]}" for parent in part_of]
        out.append("")
    out += ["[Typedef]", "id: part_of", "name: part of", "xref: BFO:0000050", "is_transitive: true", ""]
    _write(REFS / "uberon-basic.obo", "\n".join(out))


TISSUES = [  # tissueSiteDetailId, tissueSiteDetail, tissueSite, ontologyId
    ("Synthetic_Tissue_A", "Synthetic - Tissue A", "Synthetic", "UBERON:9999991"),
    ("Synthetic_Tissue_B", "Synthetic - Tissue B", "Synthetic", "UBERON:9999992"),
    ("Synthetic_Tissue_C", "Synthetic - Tissue C", "Synthetic", "UBERON:9999993"),
    ("Synthetic_Tissue_D", "Synthetic - Tissue D", "Synthetic", "UBERON:9999994"),
    ("Synthetic_Tissue_E", "Synthetic - Tissue E", "Synthetic", "UBERON:9999995"),
    ("Synthetic_Tissue_F", "Synthetic - Tissue F", "Synthetic", "UBERON:9999996"),
    ("Whole_Blood", "Whole Blood", "Blood", "UBERON:9999997"),
    ("Cells_Synthetic_line", "Cells - Synthetic line", "Synthetic", "EFO:9999999"),
]
# Median TPM per gene in the columns below; Synthetic_Tissue_A_Subsite has no record in the tissue file.
GCT_COLUMNS = ["Synthetic_Tissue_A", "Synthetic_Tissue_A_Subsite", "Synthetic_Tissue_B", "Synthetic_Tissue_C", "Synthetic_Tissue_D",
               "Synthetic_Tissue_E", "Synthetic_Tissue_F", "Whole_Blood", "Cells_Synthetic_line"]
TPM = [
    ("ENSG99999999901.3", "FAKE1", [3.1, 90.5, 2.2, 4.8, 3.9, 5.0, 2.7, 12.5, 30.1]),
    ("ENSG99999999902.11", "FAKE2", [0.6, 0.2, 0.9, 0.7, 0.4, 1.3, 0.8, 0.4, 0]),
    ("ENSG99999999903.2", "FAKE3", [40.2, 55, 2.1, 5.0, 4.4, 3.2, 1.7, 8.1, 60.3]),
    ("ENSG99999999903.2_PAR_Y", "FAKE3", [0, 0, 0, 0, 0, 0, 0, 0, 0]),
    # FAKE5 is high in tissue C only (30 TPM since 0.2.0): one phenotype of the case points
    # there, two point to tissue A, so it gets nothing; the pooled links of 0.1.1 scored it.
    ("ENSG99999999905.1", "FAKE5", [3.3, 3.0, 2.9, 30, 3.1, 2.8, 3.6, 3.0, 3.2]),
    ("ENSG99999999906.5", "FAKE6", [12.4, 0, 0.8, 8.1, 4.0, 1.1, 0.9, 0, 15.5]),
    ("ENSG99999999908.1", "FAKE8", [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]),
]


def tissue_tables() -> None:
    lines = ["#1.2", f"{len(TPM)}\t{len(GCT_COLUMNS)}", "Name\tDescription\t" + "\t".join(GCT_COLUMNS)]
    lines += [f"{name}\t{symbol}\t" + "\t".join(f"{value:g}" for value in values) for name, symbol, values in TPM]
    _write(REFS / "gene_median_tpm.gct", "\n".join(lines) + "\n")
    data = [{"tissueSiteDetailId": a, "datasetId": "synthetic_v1", "tissueSite": c, "tissueSiteDetail": b, "ontologyId": d,
             "ontologyIri": "http://purl.obolibrary.org/obo/" + d.replace(":", "_")} for a, b, c, d in TISSUES]
    document = {"data": data, "paging_info": {"numberOfPages": 1, "page": 0, "maxItemsPerPage": 250, "totalNumberOfItems": len(data)}}
    _write(REFS / "tissueSiteDetail.json", json.dumps(document, separators=(",", ":")))


def refs_manifest() -> None:
    def entry(name: str, database: str, release: str, url: str | None, note: str) -> dict:
        path = REFS / name
        return {"path": name, "sha256": _sha(path), "bytes": path.stat().st_size, "database": database, "release": release, "url": url,
                "published": None, "retrieved": DATE, "note": note}

    manifest = {
        "layout": "pem-refs/1",
        "synthetic": True,
        "note": "Synthetic reference bundle of the demo. No file here holds a row of the source it imitates.",
        "files": {
            "phenotype_celltype": entry("phenomix_results.csv", "synthetic HPO-to-cell-type table", "synthetic-1", None, "layout of phenomix_results.tsv.gz, MSTExplorer release v0.1.10"),
            "celltype_map": entry("celltype_maps.tsv", "synthetic cell-type name map", "synthetic-1", None, "columns of MSTExplorer's celltype_maps data frame"),
            "hpo": entry("hp-base.obo", "synthetic HPO anatomy links", "2026-09-01", None, "layout of hp-base.obo"),
            "anatomy": entry("uberon-basic.obo", "synthetic anatomy ontology", "synthetic-1", None, "layout of uberon-basic.obo"),
            "tissue_expression": entry("gene_median_tpm.gct", "synthetic tissue expression table", "synthetic-1", None, "layout of the GTEx gene median TPM table (GCT 1.2)"),
            "tissue_map": entry("tissueSiteDetail.json", "synthetic tissue list", "synthetic-1", None, "layout of the GTEx Portal API dataset/tissueSiteDetail"),
        },
    }
    _write(REFS / "pem_refs.json", json.dumps(manifest, indent=2) + "\n")


def atlas() -> None:
    genes = [g for g in GENES if g[2] in DETECTED]
    obs_rows, columns = [], {g[2]: [] for g in genes}
    for index, (cell_type, label, n) in enumerate(CELL_TYPES):
        for cell in range(n):
            dataset = "synthetic-dataset-1" if cell % 2 == 0 else "synthetic-dataset-2"
            obs_rows.append({"dataset_id": dataset, "donor_id": f"synthetic-donor-{cell % 3 + 1}", "assay": "synthetic assay", "assay_ontology_term_id": "EFO:9999999",
                             "cell_type": label, "cell_type_ontology_term_id": cell_type, "tissue": "synthetic tissue", "tissue_ontology_term_id": "UBERON:9999999",
                             "tissue_general": "synthetic tissue", "tissue_general_ontology_term_id": "UBERON:9999999", "disease": "normal",
                             "disease_ontology_term_id": "PATO:0000461", "development_stage_ontology_term_id": "unknown", "sex": "unknown",
                             "is_primary_data": True, "suspension_type": "cell"})
            for gene in columns:
                columns[gene].append(float(1 + (cell % 4)) if cell < DETECTED[gene][index] else 0.0)
    matrix = sp.csr_matrix(np.array([columns[g[2]] for g in genes], dtype=np.float32).T)
    obs = pd.DataFrame(obs_rows, index=[f"cell{n}" for n in range(1, len(obs_rows) + 1)])
    obs["nnz"] = np.asarray((matrix > 0).sum(axis=1)).ravel()
    obs["n_measured_vars"] = len(genes) - 1
    var = pd.DataFrame({"feature_id": [g[2] for g in genes], "feature_name": [g[0] for g in genes], "feature_length": [1000 + 100 * n for n in range(len(genes))]},
                       index=[g[2] for g in genes])
    var["nnz"] = np.asarray((matrix > 0).sum(axis=0)).ravel()
    presence = pd.DataFrame(True, index=["synthetic-dataset-1", "synthetic-dataset-2"], columns=[g[2] for g in genes])
    presence["ENSG99999999906"] = False
    var["n_measured_obs"] = [len(obs_rows) if presence[g[2]].all() else 0 for g in genes]
    data = ad.AnnData(X=matrix, obs=obs, var=var, uns={"census_version": "synthetic-release", "feature_presence": presence})
    ATLAS.mkdir(parents=True, exist_ok=True)
    path = ATLAS / "atlas_slice.h5ad"
    data.write_h5ad(path)
    manifest = {
        "contract": "atlas-slice/1.0",
        "source": {"name": "synthetic atlas in the layout of CZ CELLxGENE Census", "release": "synthetic-release", "schema_version": None, "retrieved": DATE},
        "organism": "Homo sapiens",
        "query": {"cell_types": [{"id": c, "label": label} for c, label, _ in CELL_TYPES], "tissues": [], "genes": sorted(g[2] for g in genes), "filter": None},
        "file": {"path": path.name, "format": "h5ad", "sha256": _sha(path), "bytes": path.stat().st_size},
        "n_cells": len(obs_rows),
        "n_genes": len(genes),
        "matrix": "raw_counts",
        "obs_columns": {"cell_type_id": "cell_type_ontology_term_id", "cell_type_label": "cell_type", "tissue_id": "tissue_general_ontology_term_id",
                        "tissue_label": "tissue_general", "dataset_id": "dataset_id", "donor_id": "donor_id"},
        "var_columns": {"ensembl_gene_id": "feature_id", "gene_symbol": "feature_name"},
        "cell_counts": [{"cell_type_id": c, "n_cells": n} for c, _, n in CELL_TYPES],
        "producer": dict(zip(("skill", "version"), SLICE_WRITER)),
    }
    _write(ATLAS / "atlas_slice.json", json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    candidates()
    hpo_terms()
    links_table()
    ontologies()
    tissue_tables()
    refs_manifest()
    if "--keep-atlas" not in sys.argv[1:]:   # the .h5ad is not byte-identical between runs: keep it when only the text files change
        atlas()
    print(f"demo rebuilt in {DEMO}")
