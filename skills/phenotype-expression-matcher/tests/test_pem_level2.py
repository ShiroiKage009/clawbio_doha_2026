"""validation/pem_level2.py: its statistics, its annotation reader, its slice plan, and one
offline run of every part on the synthetic demo bundle. The level-2 result itself comes
from real public files outside the repository (VALIDATION.md); nothing here reads them."""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parent.parent
DEMO = SKILL_DIR / "demo"
# The column line of genes_to_phenotype.txt, HPO release v2025-05-06 (read from the release
# asset on 2026-12-06).
ANNOTATION_HEADER = "ncbi_gene_id\tgene_symbol\thpo_id\thpo_name\tfrequency\tdisease_id"


def _load():
    name = "pem_level2"
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / "validation" / "pem_level2.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


l2 = _load()


def annotations(path: Path, pairs: list[tuple[str, str]]) -> Path:
    lines = [ANNOTATION_HEADER] + [f"{n + 1}\t{gene}\t{term}\tname of {term}\t-\tOMIM:000000" for n, (gene, term) in enumerate(pairs)]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


# ------------------------------------------------------------------ sign test


def test_sign_test_known_answers():
    """Upper tail of Binomial(n, 1/2), by its definition: for 8 of 10 it is
    (C(10,8) + C(10,9) + C(10,10)) / 2**10 = (45 + 10 + 1) / 1024."""
    assert l2.sign_test(8, 2) == 56 / 1024
    assert l2.sign_test(5, 0) == 1 / 32
    assert l2.sign_test(0, 5) == 1.0
    assert l2.sign_test(0, 0) == 1.0


def test_sign_test_agrees_with_scipy():
    """scipy.stats.binomtest(k, n, 0.5, alternative='greater') is an implementation from
    outside the repository of the same exact test."""
    stats = pytest.importorskip("scipy.stats")
    for plus, minus in ((8, 2), (30, 12), (3, 9), (1, 0), (17, 17)):
        assert l2.sign_test(plus, minus) == pytest.approx(stats.binomtest(plus, plus + minus, 0.5, alternative="greater").pvalue, rel=1e-12)


@given(st.integers(0, 60), st.integers(0, 60))
def test_sign_test_is_a_probability_and_more_wins_never_raise_it(plus, minus):
    p = l2.sign_test(plus, minus)
    assert 0 < p <= 1
    assert l2.sign_test(plus + 1, minus) <= p
    assert l2.sign_test(plus, minus + 1) >= p


@given(st.integers(1, 60), st.integers(0, 60))
def test_sign_test_tails_add_up(plus, minus):
    """P(X >= a) + P(X <= a - 1) = 1, and by symmetry P(X <= a - 1) = P(X >= b + 1)."""
    assert l2.sign_test(plus, minus) + l2.sign_test(minus + 1, plus - 1) == pytest.approx(1.0, abs=1e-12)


# ----------------------------------------------------------------- annotations


def test_read_annotations_reads_the_real_column_line(tmp_path):
    path = annotations(tmp_path / "g2p.txt", [("FAKE1", "HP:0001159"), ("FAKE2", "HP:0001159"), ("FAKE1", "HP:0001250")])
    assert l2.read_annotations(path) == {"HP:0001159": {"FAKE1", "FAKE2"}, "HP:0001250": {"FAKE1"}}


def test_read_annotations_refuses_another_table(tmp_path):
    path = tmp_path / "other.txt"
    path.write_text("gene_symbol\thpo_id\nFAKE1\tHP:0001159\n", encoding="utf-8")
    with pytest.raises(SystemExit, match="not a genes_to_phenotype"):
        l2.read_annotations(path)


@given(st.lists(st.tuples(st.sampled_from(["FAKE1", "FAKE2", "FAKE5"]), st.sampled_from(["HP:0001159", "HP:0001250", "HP:0001363"])), max_size=12), st.randoms(use_true_random=False))
@settings(deadline=None, max_examples=40)
def test_read_annotations_does_not_depend_on_line_order(tmp_path_factory, pairs, rng):
    folder = tmp_path_factory.mktemp("g2p")
    first = l2.read_annotations(annotations(folder / "a.txt", pairs))
    shuffled = list(pairs)
    rng.shuffle(shuffled)
    assert l2.read_annotations(annotations(folder / "b.txt", shuffled)) == first


# -------------------------------------------------------------------- compare


def _pair(term: str) -> dict:
    return {"gene": "FAKE1", "true": {"hpo_id": term}, "shuffled": {"hpo_id": "HP:0009999"}}


def _scored(values: list[tuple]) -> dict:
    """values: per pair (true value, shuffled value); None is a row that is not assessable."""
    out = {}
    for n, (true, shuffled) in enumerate(values):
        for prefix, value in (("T", true), ("S", shuffled)):
            out[f"{prefix}{n:05d}"] = {"assessable": value is not None, "value": value or 0, "celltype_assessable": value is not None, "celltype_value": value or 0, "outcome": "x"}
    return out


def test_compare_counts_pairs_and_phenotypes():
    """Two phenotypes. HP:1 has pairs (1, 0), (0.5, 0), (0, 0.5): two for, one against, mean
    difference +1/3, so the phenotype is for. HP:2 has (0, 0) and one pair that is not
    assessable: nothing either way."""
    pairs = [_pair("HP:1"), _pair("HP:1"), _pair("HP:1"), _pair("HP:2"), _pair("HP:2")]
    result = l2.compare(pairs, _scored([(1, 0), (0.5, 0), (0, 0.5), (0, 0), (None, 1)]), "row")
    assert (result["pairs"], result["both_assessable"], result["true_higher"], result["shuffled_higher"], result["equal"]) == (5, 4, 2, 1, 1)
    assert (result["phenotypes"], result["phenotypes_true_higher"], result["phenotypes_shuffled_higher"], result["phenotypes_equal"]) == (2, 1, 0, 1)
    assert result["sign_test_p_pairs"] == l2.sign_test(2, 1)
    assert result["sign_test_p_phenotypes"] == l2.sign_test(1, 0) == 0.5
    assert result["result"] == "FAIL"  # one phenotype cannot reach 0.05


def test_compare_passes_only_with_enough_phenotypes_for():
    pairs = [_pair(f"HP:{n}") for n in range(6)]
    assert l2.compare(pairs, _scored([(1, 0)] * 6), "row")["result"] == "PASS"       # 6 of 6: p = 1/64
    assert l2.compare(pairs, _scored([(1, 0)] * 4 + [(0, 0)] * 2), "row")["result"] == "FAIL"  # 4 of 4: p = 1/16
    assert l2.compare(pairs, _scored([(0, 1)] * 6), "row")["result"] == "FAIL"


values = st.sampled_from([None, 0, 0.25, 0.5, 1.0])


@given(st.lists(st.tuples(values, values, st.sampled_from(["HP:1", "HP:2", "HP:3"])), min_size=1, max_size=15))
def test_compare_never_counts_a_row_that_was_not_assessable_and_is_antisymmetric(rows):
    pairs = [_pair(term) for _, _, term in rows]
    forward = l2.compare(pairs, _scored([(a, b) for a, b, _ in rows]), "row")
    backward = l2.compare(pairs, _scored([(b, a) for a, b, _ in rows]), "row")
    usable = [(a, b) for a, b, _ in rows if a is not None and b is not None]
    assert forward["both_assessable"] == len(usable)
    assert forward["true_higher"] == sum(1 for a, b in usable if a > b) == backward["shuffled_higher"]
    assert forward["phenotypes_true_higher"] == backward["phenotypes_shuffled_higher"]
    assert forward["true_higher"] + forward["shuffled_higher"] + forward["equal"] == len(usable)
    if forward["result"] == "PASS":
        assert backward["result"] == "FAIL"


def test_compare_reads_the_cell_type_route_when_asked():
    pairs = [_pair("HP:1")]
    scored = _scored([(1, 0)])
    scored["T00000"].update(celltype_assessable=False)
    assert l2.compare(pairs, scored, "row")["both_assessable"] == 1
    assert l2.compare(pairs, scored, "celltype")["both_assessable"] == 0


# ---------------------------------------------------- on the synthetic bundle


@pytest.fixture
def small(monkeypatch):
    """The demo bundle has five usable genes and a handful of phenotypes: the sizes of the
    real run do not fit it."""
    monkeypatch.setattr(l2, "MIN_GENES", 1)
    monkeypatch.setattr(l2, "SLICE_MIN_CELLS", 10)
    monkeypatch.setattr(l2, "SLICE_MAX_CELLS", 30)
    monkeypatch.setattr(l2, "BLOOD_GENES", 4)
    return l2


def estimate_result(counts: dict[str, int]) -> dict:
    """The part of an estimate-only result.json of the atlas fetcher that the plan reads, in
    the layout of a real one (Census 2025-11-08, run of 2026-12-13): the release's counts
    per cell type are under data.release.cell_types, and data.cell_counts is empty because
    nothing was fetched. Total counts are set above the unique ones, as repeats make them."""
    return {"summary": {"status": "estimate"},
            "data": {"release": {"census_version": "synthetic-release",
                                 "cell_types": {cl: {"label": "x", "total_cell_count": 3 * n, "unique_cell_count": n} for cl, n in counts.items()}},
                     "cell_counts": []}}


G2P = [("FAKE1", "HP:0001159"), ("FAKE2", "HP:0001159"), ("FAKE5", "HP:0001250"), ("FAKE6", "HP:0001250"), ("FAKE8", "HP:0001250"),
       ("FAKE1", "HP:0000486"), ("FAKE6", "HP:0001363"), ("FAKE5", "HP:0000252"), ("FAKE3", "HP:0001159")]


def test_world_keeps_only_genes_with_one_line_of_the_tissue_table(tmp_path):
    world = l2.World(DEMO / "refs", annotations(tmp_path / "g2p.txt", G2P), l2.pem.load_defaults(None))
    assert sorted(world.ensembl) == ["FAKE1", "FAKE2", "FAKE5", "FAKE6", "FAKE8"]  # FAKE3 has two lines
    assert world.genes_of("HP:0001159") == ["FAKE1", "FAKE2"]
    assert world.related("FAKE1", "HP:0000478")          # annotated to Strabismus, a child
    assert not world.related("FAKE2", "HP:0001250")


def test_plan_slice_takes_cell_types_by_release_count_alone(tmp_path, small):
    world = l2.World(DEMO / "refs", annotations(tmp_path / "g2p.txt", G2P), l2.pem.load_defaults(None))
    estimate = tmp_path / "result.json"
    counts = {"CL:9999999": 25, "CL:9999998": 21, "CL:9999997": 5, "CL:9999996": 400}
    estimate.write_text(json.dumps(estimate_result(counts)), encoding="utf-8")
    import random

    query_path = l2.plan_slice(world, tmp_path / "plan", estimate, random.Random(1))
    query = json.loads(query_path.read_text(encoding="utf-8"))
    assert sorted(query) == ["cell_types", "genes", "organism", "primary_only", "tissues"]
    assert [entry["id"] for entry in query["cell_types"]] == ["CL:9999998", "CL:9999999"]   # 5 is too few, 400 too many
    plan = json.loads((tmp_path / "plan" / "slice_plan.json").read_text(encoding="utf-8"))
    assert plan["release_primary_cells"] == {"CL:9999998": 21, "CL:9999999": 25}   # unique cells, not the total with repeats
    assert plan["release"] == "synthetic-release"
    assert sorted({pair["gene"] for pair in plan["pairs"]}) == sorted(world.symbol_of[g] for g in query["genes"])
    assert all(pair["true"]["cl_id"] != pair["shuffled"]["cl_id"] for pair in plan["pairs"])


def test_plan_slice_refuses_an_estimate_in_which_no_cell_type_fits(tmp_path, small):
    import random

    world = l2.World(DEMO / "refs", annotations(tmp_path / "g2p.txt", G2P), l2.pem.load_defaults(None))
    estimate = tmp_path / "result.json"
    estimate.write_text(json.dumps(estimate_result({"CL:9999999": 400, "CL:0000000": 20})), encoding="utf-8")
    with pytest.raises(SystemExit, match="no cell type of the table"):
        l2.plan_slice(world, tmp_path / "plan", estimate, random.Random(1))
    assert not (tmp_path / "plan" / "slice_query.json").exists()
    estimate.write_text(json.dumps({"data": {"cell_counts": []}}), encoding="utf-8")
    with pytest.raises(SystemExit, match="not the result of an estimate"):
        l2.plan_slice(world, tmp_path / "plan", estimate, random.Random(1))


def test_every_part_runs_offline_on_the_synthetic_bundle(tmp_path, small, monkeypatch):
    import random

    monkeypatch.chdir(tmp_path)
    g2p = annotations(tmp_path / "g2p.txt", G2P)
    world = l2.World(DEMO / "refs", g2p, l2.pem.load_defaults(None))
    estimate = tmp_path / "estimate.json"
    estimate.write_text(json.dumps(estimate_result({"CL:9999999": 21, "CL:9999998": 21, "CL:9999996": 21})), encoding="utf-8")
    l2.plan_slice(world, tmp_path / "plan", estimate, random.Random(l2.SEED))
    # A saved answer of the tissue service for part D, in the layout of the real one
    # (data[].gencodeId, .median, .tissueSiteDetailId, .unit), with the demo table's values.
    blood = {"ENSG99999999901.3": 12.5, "ENSG99999999902.11": 0.4, "ENSG99999999905.1": 3, "ENSG99999999906.5": 0, "ENSG99999999908.1": 1}
    response = tmp_path / "blood.json"
    response.write_text(json.dumps({"data": [{"gencodeId": name, "median": value, "tissueSiteDetailId": "Whole_Blood", "unit": "TPM"} for name, value in blood.items()]}), encoding="utf-8")
    out = tmp_path / "out"
    code = l2.main(["--refs", str(DEMO / "refs"), "--annotations", str(g2p), "--output", str(out), "--slice", str(DEMO / "atlas"), "--slice-plan", str(tmp_path / "plan" / "slice_plan.json"),
                    "--blood-response", str(response), "--retrieved", "2026-12-06"])
    summary = json.loads((out / "level2_summary.json").read_text(encoding="utf-8"))
    assert sorted(summary["parts"]) == ["A_table", "B1_pairs_anatomy", "B2_pairs_celltype", "C_fallback", "D_blood"]
    assert summary["parts"]["A_table"]["result"] == "FAIL"            # a synthetic table is not the published one
    assert summary["parts"]["D_blood"]["result"] == "PASS"
    assert summary["parts"]["D_blood"]["genes"] == 4
    assert all(part["result"] in ("PASS", "FAIL") for part in summary["parts"].values())
    assert summary["result"] == "FAIL" and code == 1
    assert summary["parts"]["B2_pairs_celltype"]["slices"][0]["release"] == "synthetic-release"
    assert summary["parts"]["B2_pairs_celltype"]["pairs"] > 0 and summary["parts"]["B1_pairs_anatomy"]["pairs"] > 0
    assert summary["parts"]["B2_pairs_celltype"]["both_assessable"] > 0   # the cell-type route did answer on the demo slice
    b2 = summary["parts"]["B2_pairs_celltype"]
    assert sum(entry["pairs"] for entry in b2["by_true_cell_type"].values()) == b2["pairs"]
    assert sum(entry["true_higher"] for entry in b2["by_true_cell_type"].values()) == b2["true_higher"]
    # where the cells come from: the demo slice has 105 cells of two datasets and one assay (demo/build_demo.py)
    assert sorted(b2["slices"][0]["cells_by_dataset"]) == ["synthetic-dataset-1", "synthetic-dataset-2"]
    assert sum(b2["slices"][0]["cells_by_dataset"].values()) == b2["slices"][0]["n_cells"] == 105
    assert b2["slices"][0]["cells_by_assay"] == {"synthetic assay": 105}
    assert sorted(p.name for p in tmp_path.iterdir()) == ["blood.json", "estimate.json", "g2p.txt", "out", "plan"]


def test_a_blood_flag_that_disagrees_fails_part_d(tmp_path, small, monkeypatch):
    import random

    monkeypatch.setattr(l2, "BLOOD_GENES", 5)
    world = l2.World(DEMO / "refs", annotations(tmp_path / "g2p.txt", G2P), l2.pem.load_defaults(None))
    blood = {"ENSG99999999901.3": 12.5, "ENSG99999999902.11": 4.0, "ENSG99999999905.1": 3, "ENSG99999999906.5": 0, "ENSG99999999908.1": 1}
    response = tmp_path / "blood.json"
    response.write_text(json.dumps({"data": [{"gencodeId": name, "median": value, "tissueSiteDetailId": "Whole_Blood", "unit": "TPM"} for name, value in blood.items()]}), encoding="utf-8")
    result = l2.part_blood(world, tmp_path / "out", random.Random(1), response, False)
    assert result["result"] == "FAIL"
    assert [entry["gene"] for entry in result["flag_disagreements"]] == ["FAKE2"]
    assert [entry["gene"] for entry in result["median_disagreements"]] == ["FAKE2"]


def test_part_d_without_a_second_answer_is_not_run(tmp_path, small):
    import random

    world = l2.World(DEMO / "refs", annotations(tmp_path / "g2p.txt", G2P), l2.pem.load_defaults(None))
    assert l2.part_blood(world, tmp_path / "out", random.Random(1), None, False)["result"] == "NOT RUN"


def test_slice_composition_counts_cells_by_dataset_and_assay(tmp_path):
    """Layout of a real slice (Census 2025-11-08, 2026-12-13): obs has a dataset_id column,
    which the manifest names, and an 'assay' column, which it does not."""
    import anndata as ad
    import numpy as np
    import pandas as pd

    obs = pd.DataFrame({"dataset_id": ["d1", "d1", "d2"], "assay": ["a", "b", "b"], "cell_type_ontology_term_id": ["CL:1", "CL:1", "CL:2"]}, index=["c1", "c2", "c3"])
    ad.AnnData(X=np.zeros((3, 1), dtype="float32"), obs=obs, var=pd.DataFrame(index=["g"])).write_h5ad(tmp_path / "s.h5ad")
    manifest = {"file": {"path": "s.h5ad"}, "obs_columns": {"dataset_id": "dataset_id", "cell_type_id": "cell_type_ontology_term_id"}}
    assert l2.slice_composition(tmp_path / "atlas_slice.json", manifest) == {
        "cells_by_dataset": {"d1": 2, "d2": 1}, "cells_by_assay": {"a": 1, "b": 2},
        "cells_by_cell_type_and_assay": {"CL:1": {"a": 1, "b": 1}, "CL:2": {"b": 1}}}
