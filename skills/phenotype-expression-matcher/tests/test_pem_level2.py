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


def annotations(path: Path, pairs: list[tuple]) -> Path:
    """Lines of (gene, term) or (gene, term, disease)."""
    lines = [ANNOTATION_HEADER] + [f"{n + 1}\t{pair[0]}\t{pair[1]}\tname of {pair[1]}\t-\t{pair[2] if len(pair) > 2 else 'OMIM:000000'}" for n, pair in enumerate(pairs)]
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
    monkeypatch.setattr(l2, "MULTI_MIN_TERMS", 2)
    monkeypatch.setattr(l2, "MULTI_MAX_TERMS", 3)
    monkeypatch.setattr(l2, "MULTI_SIZE_CLASSES", ((2, 2), (3, 3)))
    monkeypatch.setattr(l2, "MULTI_SHUFFLED", 2)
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
# The same genes with diseases, for the cases of part E: each disease gives its gene two or
# three phenotypic abnormalities of the demo's HPO file. HP:0000007 is not in that file (in
# the real one it is a mode of inheritance, which no case observes).
G2P_DISEASES = [("FAKE1", "HP:0001159", "OMIM:000001"), ("FAKE1", "HP:0000486", "OMIM:000001"), ("FAKE1", "HP:0000007", "OMIM:000001"),
                ("FAKE5", "HP:0001250", "OMIM:000002"), ("FAKE5", "HP:0001363", "OMIM:000002"),
                ("FAKE6", "HP:0001363", "OMIM:000003"), ("FAKE6", "HP:0000486", "OMIM:000003"), ("FAKE6", "HP:0001250", "OMIM:000003"),
                ("FAKE2", "HP:0001159", "OMIM:000004"), ("FAKE2", "HP:0001363", "OMIM:000004"),
                ("FAKE8", "HP:0001250", "OMIM:000005"), ("FAKE8", "HP:0000478", "OMIM:000005"),
                ("FAKE8", "HP:0001159", "OMIM:000006"),                      # one phenotype: too few for a case
                ("FAKE3", "HP:0001159", "OMIM:000007"), ("FAKE3", "HP:0001250", "OMIM:000007")]   # FAKE3 has two lines of the tissue table: not usable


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
    g2p = annotations(tmp_path / "g2p.txt", G2P + G2P_DISEASES)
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
    argv = ["--refs", str(DEMO / "refs"), "--annotations", str(g2p), "--output", str(out), "--slice", str(DEMO / "atlas"), "--slice-plan", str(tmp_path / "plan" / "slice_plan.json"),
            "--blood-response", str(response), "--release-counts", str(estimate), "--retrieved", "2026-12-06", "--pool", "development", "--multi-slice", str(DEMO / "atlas")]
    # five usable genes do not fill two pools: here every gene is of the development pool and none was a case of 0.1.1
    monkeypatch.setattr(l2, "pool_of", lambda symbol: "development")
    monkeypatch.setattr(l2, "prior_true_genes", lambda world: set())
    code = l2.main(argv)
    summary = json.loads((out / "level2_summary.json").read_text(encoding="utf-8"))
    assert sorted(summary["parts"]) == ["A_table", "B1_pairs_anatomy", "B2_pairs_celltype", "C_fallback", "D_blood", "E1_multi_anatomy", "E2_multi_celltype", "E3_multi_own_query"]
    # what was run, and on which code (finding 5 of the final review of 0.1.0)
    provenance = summary["provenance"]
    assert provenance["command"][-len(argv):] == argv and provenance["command"][0].endswith("pem_level2.py")
    assert provenance["commit"] is None or len(provenance["commit"]) == 40
    assert provenance["commit"] is None or isinstance(provenance["skill_folder_clean"], bool)
    assert {"pem_defaults.json", "pem_refs.py", "pem_rules.py", "phenotype_expression_matcher.py", "validation/pem_level2.py"} <= set(provenance["code_sha256"])
    assert provenance["started"] <= provenance["finished"]
    # part A by direction: the demo table has six rows below 0.05, one with a negative coefficient
    a = summary["parts"]["A_table"]
    assert a["found_by_direction"] == {"significant_rows_not_positive": 1, "phenotypes_with_such_a_row": 1, "links": 5}
    assert a["expected_by_direction"] == l2.DIRECTION and a["review_example_is_a_link"] is False
    # part E: cases of two or three phenotypes here (5 to 20 in the real run)
    assert summary["pool"] == "development" and summary["criteria"]["multi_chance_tolerance"] == l2.MULTI_CHANCE_TOLERANCE
    for name in ("E1_multi_anatomy", "E2_multi_celltype", "E3_multi_own_query"):
        part = summary["parts"][name]
        assert part["cases"] > 0 and part["result"] in ("PASS", "FAIL")
        assert set(part["criteria"]) == {"true_above_one_shuffled", "odds_at_least_claimed", "chance_near_one_phenotype"}
        assert sum(entry["cases"] for entry in part["by_number_of_phenotypes"].values()) == part["cases"]
        assert (part["pool"], part["seed"]) == ("development", l2.MULTI_SEEDS["development"])
        # the reference arm: the same cases with one phenotype each; it reports and judges nothing
        reference = part["one_phenotype_reference"]
        assert "result" not in reference and "criteria" not in reference
        assert part["chance"]["reference_shuffled_assessable"] == reference["shuffled_assessable"]
        assert part["chance"]["reference_shuffled_above_zero"] == reference["shuffled_above_zero"]
    e1 = summary["parts"]["E1_multi_anatomy"]
    assert e1["one_phenotype_reference"]["cases"] == e1["cases"] and e1["one_phenotype_reference"]["shuffled_rows"] == e1["shuffled_rows"]
    saved = json.loads((out / "multi_anatomy" / "cases.json").read_text(encoding="utf-8"))
    cut = json.loads((out / "multi_anatomy_one" / "cases.json").read_text(encoding="utf-8"))
    assert [(c["case"], c["gene"], c["shuffled"]) for c in cut] == [(c["case"], c["gene"], c["shuffled"]) for c in saved]
    assert all(len(c["terms"]) == 1 and c["terms"][0] in s["terms"] for c, s in zip(cut, saved)) and any(len(s["terms"]) > 1 for s in saved)
    assert e1["own_query"]["limit_cells"] is None            # the synthetic estimate names no limit
    assert e1["own_query"]["cases"] == e1["cases"]
    assert summary["parts"]["E3_multi_own_query"]["subsets"] >= 1
    assert not list(out.rglob("multi_own_query*/*/atlas_slice.h5ad"))                          # the parts of the slice are scored and removed
    assert list(out.rglob("multi_own_query/*/atlas_slice.json"))
    assert summary["anatomy_coverage_climb_50"]["phenotypic_abnormalities"] == summary["anatomy_coverage"]["phenotypic_abnormalities"]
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


# ------------------------------------------------ part A: direction of a row


def test_the_full_table_is_counted_by_q_alone_and_by_direction(tmp_path):
    """The paper's counts are of q alone (46,514 rows of either sign); the skill's links are
    the rows with a positive coefficient. The demo table: nine rows, six below 0.05, one of
    them negative (craniosynostosis with cell type B)."""
    import gzip

    packed = tmp_path / "phenomix_results.tsv.gz"
    packed.write_bytes(gzip.compress((DEMO / "refs" / "phenomix_results.csv").read_bytes()))
    found = l2.count_full_table(packed, l2.pem.load_defaults(None))
    assert {key: found[key] for key in l2.PAPER} == {"association_tests": 9, "significant_rows": 6, "phenotypes_tested": 4, "phenotypes_with_a_link": 4, "cell_types": 5}
    assert found["by_direction"] == {"significant_rows_not_positive": 1, "phenotypes_with_such_a_row": 1, "links": 5}


def test_the_top_of_the_table_holds_no_phenotype_through_a_negative_row(tmp_path, small):
    """Cell type B's lowest-q rows: seizure (positive) and craniosynostosis (negative, q 0.004).
    Only the first is a top phenotype of B."""
    world = l2.World(DEMO / "refs", annotations(tmp_path / "g2p.txt", G2P + G2P_DISEASES), l2.pem.load_defaults(None))
    picked = l2.top_phenotypes(world, None, 5)
    assert ("HP:0001363", "CL:9999998") not in {(p["hpo_id"], p["cl_id"]) for p in picked}
    assert ("HP:0001250", "CL:9999998") in {(p["hpo_id"], p["cl_id"]) for p in picked}
    assert "HP:0001363" not in {p["hpo_id"] for p in picked}


# ------------------------------------------- part E: cases of many phenotypes


def test_read_disease_annotations_groups_terms_by_disease_and_gene(tmp_path):
    path = annotations(tmp_path / "g2p.txt", G2P_DISEASES)
    found = l2.read_disease_annotations(path)
    assert found[("OMIM:000001", "FAKE1")] == {"HP:0001159", "HP:0000486", "HP:0000007"}
    assert found[("OMIM:000006", "FAKE8")] == {"HP:0001159"} and len(found) == 7


def _world(tmp_path):
    return l2.World(DEMO / "refs", annotations(tmp_path / "g2p.txt", G2P_DISEASES), l2.pem.load_defaults(None))


def test_cases_take_observable_phenotypes_of_one_disease_and_unrelated_genes(tmp_path, small):
    """Worked by hand on G2P_DISEASES with the demo's HPO file (HP:0000478 is the parent of
    HP:0000486). FAKE1 (syndactyly, strabismus): FAKE5 has neither; FAKE2 has syndactyly,
    FAKE6 strabismus and FAKE8 its parent term, so they are related. FAKE2 (syndactyly,
    craniosynostosis): FAKE1 and FAKE8 have syndactyly (a gene's annotations count whatever
    their disease), FAKE5 and FAKE6 craniosynostosis: no unrelated gene, so no case."""
    import random

    world = _world(tmp_path)
    cases = l2.make_cases(world, random.Random(3), 10, 2)
    by_gene = {case["gene"]: case for case in cases}
    assert set(by_gene) <= {"FAKE1", "FAKE5", "FAKE6", "FAKE8"} and "FAKE3" not in by_gene and "FAKE2" not in by_gene
    assert by_gene["FAKE1"]["shuffled"] == ["FAKE5"] and by_gene["FAKE1"]["disease"] == "OMIM:000001"
    assert [term["hpo_id"] for term in by_gene["FAKE1"]["terms"]] == ["HP:0000486", "HP:0001159"]     # the mode of inheritance is no observation
    assert [case["case"] for case in cases] == [f"M{n:04d}" for n in range(len(cases))]
    for case in cases:
        terms = [term["hpo_id"] for term in case["terms"]]
        assert l2.MULTI_MIN_TERMS <= len(terms) <= l2.MULTI_MAX_TERMS and len(set(terms)) == len(terms)
        assert set(terms) <= world.by_disease[(case["disease"], case["gene"])]
        assert 1 <= len(case["shuffled"]) <= 2 and case["gene"] not in case["shuffled"]
        assert not any(world.related(other, term) for other in case["shuffled"] for term in terms)


@given(st.integers(0, 10_000), st.randoms(use_true_random=False))
@settings(deadline=None, max_examples=25)
def test_property_cases_depend_on_the_seed_not_on_the_order_of_the_annotation_lines(tmp_path_factory, seed, rng):
    import random

    folder = tmp_path_factory.mktemp("cases")
    lines = list(G2P_DISEASES)
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(l2, "MULTI_MIN_TERMS", 2)
        patch.setattr(l2, "MULTI_MAX_TERMS", 3)
        first = l2.make_cases(l2.World(DEMO / "refs", annotations(folder / "a.txt", lines), l2.pem.load_defaults(None)), random.Random(seed), 10, 2)
        rng.shuffle(lines)
        again = l2.make_cases(l2.World(DEMO / "refs", annotations(folder / "b.txt", lines), l2.pem.load_defaults(None)), random.Random(seed), 10, 2)
        allowed = l2.make_cases(l2.World(DEMO / "refs", annotations(folder / "a.txt", lines), l2.pem.load_defaults(None)), random.Random(seed), 10, 2, allowed={"FAKE1", "FAKE5"})
    assert first == again
    assert all({case["gene"], *case["shuffled"]} <= {"FAKE1", "FAKE5"} for case in allowed)


def _multi(values: dict) -> tuple[list, dict]:
    """values: case to (number of phenotypes, true value, [shuffled values]); None is a row
    that is not assessable."""
    cases, scored = [], {}
    for case, (n_terms, true, shuffled) in values.items():
        cases.append({"case": case, "gene": "T", "terms": [{"hpo_id": f"HP:{n}"} for n in range(n_terms)], "shuffled": [f"S{n}" for n in range(len(shuffled))]})
        for symbol, value in [("T", true)] + [(f"S{n}", v) for n, v in enumerate(shuffled)]:
            scored[(case, symbol)] = {"assessable": value is not None, "value": value or 0, "celltype_assessable": value is not None, "celltype_value": value or 0,
                                      "outcome": "x" if value else "assessed_nothing"}
    return cases, scored


def test_summarise_multi_known_answer(small, monkeypatch):
    """Worked by hand from the criteria in the header of the script (part E for 0.2.0).
    Seven cases; the disease gene against ONE shuffled gene, the first of the case's list:
    c1 1 against 0: higher; c2 0.5 against 0: higher; c3 0 against 0.5: lower; c4 0 against
    0: equal; c5 the disease gene not assessable: not compared; c6 its one shuffled gene not
    assessable: not compared; c7 the first shuffled gene not assessable: not compared,
    though the second is. Sign test of 2 against 1: (C(3,2) + C(3,3)) / 8 = 0.5: (i) fails.
    Above zero: disease genes 3 of 6 assessable (c1, c2, c6 of c1, c2, c3, c4, c6, c7);
    shuffled 2 of 8 assessable (c1 two, c2 one, c3 two, c4 one, c5 one, c7 one), of 11 rows.
    Ratio (3 / 6) / (2 / 8) = 2. The rows above zero claim 2.08 to the power of their mean
    value, (1 + 0.5 + 0.25) / 3: PLAN.md 7.1 adds ln(tier odds) x value, with 2.08 for the
    supporting tier (Tavtigian 2018). That is 2.08 ** 0.5833 = 1.53, below 2: (ii) holds.
    (iii) with a reference of 2 rows above zero in 10 assessable: 2 / 8 = 0.25 against
    1.5 x 0.2 = 0.3: holds. With 1 in 10: 0.25 against 0.15: fails. With none in 10: only
    an arm with no shuffled row above zero would hold."""
    monkeypatch.setattr(l2, "MULTI_SIZE_CLASSES", ((2, 2), (3, 3)))
    assert l2.MULTI_CHANCE_TOLERANCE == 1.5 and l2.SUPPORTING_ODDS == 2.08
    cases, scored = _multi({"c1": (2, 1, [0, 0]), "c2": (2, 0.5, [0]), "c3": (3, 0, [0.5, 0]), "c4": (3, 0, [0, None]), "c5": (3, None, [0]), "c6": (2, 0.25, [None]),
                            "c7": (3, 0, [None, 0.5])})
    result = l2.summarise_multi(cases, scored, "row", {"shuffled_assessable": 10, "shuffled_above_zero": 2})
    assert (result["cases"], result["cases_compared"], result["true_higher"], result["shuffled_higher"], result["equal"]) == (7, 4, 2, 1, 1)
    assert result["sign_test_p_cases"] == 0.5
    assert (result["true_assessable"], result["true_above_zero"], result["shuffled_rows"], result["shuffled_assessable"], result["shuffled_above_zero"]) == (6, 3, 11, 8, 2)
    assert result["odds_ratio_of_a_value_above_zero"] == pytest.approx(2.0)
    assert result["claimed_odds"] == pytest.approx(1.533, abs=0.001)
    assert result["by_value"]["0.5"] == {"true_rows": 1, "shuffled_rows": 2, "claimed_odds": pytest.approx(2.08 ** 0.5), "ratio": pytest.approx((1 / 6) / (2 / 8))}
    assert result["by_value"]["1"]["ratio"] is None and result["by_value"]["1"]["claimed_odds"] == 2.08
    assert result["by_number_of_phenotypes"]["2"] == {"cases": 3, "true_assessable": 3, "true_above_zero": 3, "shuffled_assessable": 3, "shuffled_above_zero": 0}
    assert result["by_number_of_phenotypes"]["3"] == {"cases": 4, "true_assessable": 3, "true_above_zero": 0, "shuffled_assessable": 5, "shuffled_above_zero": 2}
    assert result["criteria"] == {"true_above_one_shuffled": False, "odds_at_least_claimed": True, "chance_near_one_phenotype": True} and result["result"] == "FAIL"
    assert result["chance"] == {"tolerance": 1.5, "share_shuffled_above_zero": 0.25, "reference_shuffled_assessable": 10, "reference_shuffled_above_zero": 2,
                                "reference_share_shuffled_above_zero": 0.2, "ratio_to_the_reference": pytest.approx(1.25)}
    assert l2.summarise_multi(cases, scored, "row", {"shuffled_assessable": 10, "shuffled_above_zero": 1})["criteria"]["chance_near_one_phenotype"] is False
    none = l2.summarise_multi(cases, scored, "row", {"shuffled_assessable": 10, "shuffled_above_zero": 0})
    assert none["criteria"]["chance_near_one_phenotype"] is False and none["chance"]["ratio_to_the_reference"] is None
    # without a reference, (iii) is not judged: that is the reference arm itself
    alone = l2.summarise_multi(cases, scored, "row")
    assert set(alone["criteria"]) == {"true_above_one_shuffled", "odds_at_least_claimed"} and alone["chance"] is None


def test_summarise_multi_passes_only_on_every_criterion():
    """Six cases all for (sign test 1/64) with no shuffled gene above zero: (i) and (ii)
    hold. The same with every shuffled gene above zero too, lower than the true gene: the
    true gene is still higher in every case, but a value above zero is then no likelier for a
    true gene than for any other (ratio 1, below the 2.08 that rows of value 1 claim): fail.
    (iii): an arm with no shuffled row above zero holds against any reference that has
    assessable rows, and fails against one that has none."""
    cases, scored = _multi({f"c{n}": (5, 1, [0, 0]) for n in range(6)})
    passed = l2.summarise_multi(cases, scored, "row", {"shuffled_assessable": 12, "shuffled_above_zero": 0})
    assert passed["result"] == "PASS" and passed["odds_ratio_of_a_value_above_zero"] is None and passed["shuffled_above_zero"] == 0
    assert l2.summarise_multi(cases, scored, "row", {"shuffled_assessable": 0, "shuffled_above_zero": 0})["result"] == "FAIL"
    cases, scored = _multi({f"c{n}": (5, 1, [0.5, 0.5]) for n in range(6)})
    crowded = l2.summarise_multi(cases, scored, "row", {"shuffled_assessable": 12, "shuffled_above_zero": 12})
    assert crowded["criteria"] == {"true_above_one_shuffled": True, "odds_at_least_claimed": False, "chance_near_one_phenotype": True} and crowded["result"] == "FAIL"
    assert crowded["odds_ratio_of_a_value_above_zero"] == 1.0
    # chance three times the reference, with the other two criteria met: fail on (iii) alone
    cases, scored = _multi({**{f"c{n}": (5, 1, [0, 0]) for n in range(12)}, "c12": (5, 1, [0, 0.5]), "c13": (5, 1, [0, 0.5]), "c14": (5, 1, [0, 0.5])})
    many = l2.summarise_multi(cases, scored, "row", {"shuffled_assessable": 30, "shuffled_above_zero": 1})
    assert many["criteria"] == {"true_above_one_shuffled": True, "odds_at_least_claimed": True, "chance_near_one_phenotype": False} and many["result"] == "FAIL"
    assert many["chance"]["ratio_to_the_reference"] == pytest.approx(3.0)
    cases, scored = _multi({f"c{n}": (5, 0, [0, 0]) for n in range(6)})
    assert l2.summarise_multi(cases, scored, "row", {"shuffled_assessable": 12, "shuffled_above_zero": 0})["result"] == "FAIL"       # nothing above zero anywhere supports nothing


@given(st.lists(st.sampled_from([0, 0.25, 0.5, 1.0]), min_size=1, max_size=40), st.randoms(use_true_random=False))
def test_property_a_gene_no_better_than_a_shuffled_one_wins_and_loses_alike(values, rng):
    """Criterion (i) is symmetric: when the disease gene and its one shuffled gene change
    places in every case, 'higher' and 'lower' change places and 'equal' stays. A gene drawn
    like a shuffled one is therefore as likely to be higher as lower, which the criterion of
    2026-12-13 (one gene against the mean of five) was not."""
    pairs = [(value, rng.choice([0, 0, 0, 0.25, 0.5, 1.0])) for value in values]
    cases, scored = _multi({f"c{n}": (5, true, [other]) for n, (true, other) in enumerate(pairs)})
    swapped_cases, swapped = _multi({f"c{n}": (5, other, [true]) for n, (true, other) in enumerate(pairs)})
    first, second = l2.summarise_multi(cases, scored, "row"), l2.summarise_multi(swapped_cases, swapped, "row")
    assert (first["true_higher"], first["shuffled_higher"], first["equal"]) == (second["shuffled_higher"], second["true_higher"], second["equal"])
    assert not (first["criteria"]["true_above_one_shuffled"] and second["criteria"]["true_above_one_shuffled"])


def test_one_phenotype_cases_keep_the_genes_and_one_term_drawn_by_the_seed():
    cases = [{"case": f"M{n:04d}", "gene": f"G{n}", "disease": "OMIM:1", "terms": [{"hpo_id": f"HP:{k:07d}", "label": "x"} for k in range(1, 8)], "shuffled": ["A", "B"]} for n in range(30)]
    cut = l2.one_phenotype_cases(cases, 7)
    assert [(c["case"], c["gene"], c["disease"], c["shuffled"]) for c in cut] == [(c["case"], c["gene"], c["disease"], c["shuffled"]) for c in cases]
    assert all(len(c["terms"]) == 1 and c["terms"][0] in s["terms"] for c, s in zip(cut, cases))
    assert cut == l2.one_phenotype_cases(cases[::-1], 7)[::-1]            # by the seed and the case alone
    assert len({c["terms"][0]["hpo_id"] for c in cut}) > 1 and cut != l2.one_phenotype_cases(cases, 8)
    assert len(cases[0]["terms"]) == 7                                    # the cases given are not changed


multi_values = st.sampled_from([None, 0, 0.25, 0.5, 1.0])


@given(st.lists(st.tuples(st.integers(5, 20), multi_values, st.lists(multi_values, min_size=1, max_size=4)), min_size=1, max_size=12))
def test_property_summarise_multi_never_counts_a_row_that_was_not_assessable(rows):
    cases, scored = _multi({f"c{n}": row for n, row in enumerate(rows)})
    result = l2.summarise_multi(cases, scored, "row")
    assert result["true_assessable"] == sum(1 for _, true, _ in rows if true is not None)
    assert result["shuffled_assessable"] == sum(1 for _, _, shuffled in rows for value in shuffled if value is not None)
    assert result["true_above_zero"] == sum(1 for _, true, _ in rows if true)
    assert result["shuffled_above_zero"] == sum(1 for _, _, shuffled in rows for value in shuffled if value)
    assert result["cases_compared"] == sum(1 for _, true, shuffled in rows if true is not None and shuffled[0] is not None)
    assert result["true_higher"] + result["shuffled_higher"] + result["equal"] == result["cases_compared"]
    assert sum(entry["cases"] for entry in result["by_number_of_phenotypes"].values()) == len(rows)
    if result["result"] == "PASS":
        assert result["true_above_zero"] > 0 and result["true_higher"] > result["shuffled_higher"]
    # (iii) never holds for an arm with a larger share above zero than 1.5 times its reference's
    judged = l2.summarise_multi(cases, scored, "row", {"shuffled_assessable": 20, "shuffled_above_zero": 2})
    if judged["criteria"]["chance_near_one_phenotype"]:
        assert judged["shuffled_assessable"] > 0 and judged["shuffled_above_zero"] / judged["shuffled_assessable"] <= 1.5 * 0.1 + 1e-12


def test_own_query_types_are_the_scored_ones_and_a_background_that_grows_with_them(tmp_path, small):
    """pem.atlas_query names the cell types the most phenotypes are linked to and then the
    first others in identifier order that none is linked to: at least
    query_background_celltypes, and as many as keep the scored ones within max_focus_share.
    The query is made over the cell types of the table (here CL:9999996 to CL:9999999), as
    the skill makes it, and E3 keeps what the slice holds of it. Syndactyly is linked to
    CL:9999999. One scored cell type at a share of 0.3 needs ceil(1 x 0.7 / 0.3) = 3 others,
    more than the 2 asked for: CL:9999996, CL:9999997 and CL:9999998. At a share of 0.5 one
    other would do, and the 2 asked for are named. Seizure is linked to CL:9999998: with
    syndactyly, two scored cell types (a tie) need ceil(2 x 0.7 / 0.3) = 5 others, and the
    table has two. CL:9999995 is in the slice and not in the table: no query names it. A
    slice without the scored cell type gives the case nothing to be scored on."""
    world = _world(tmp_path)
    world.cfg = {**world.cfg, "query_background_celltypes": 2}
    universe = {"CL:9999995": "e", "CL:9999996": "d", "CL:9999997": "c", "CL:9999998": "b", "CL:9999999": "a"}
    assert world.cfg["max_focus_share"] == 0.3 and sorted(world.references.cl_names) == ["CL:9999996", "CL:9999997", "CL:9999998", "CL:9999999"]
    assert l2.own_query_types([{"hpo_id": "HP:0001159"}, {"hpo_id": "HP:0000486"}], universe, world) == ["CL:9999996", "CL:9999997", "CL:9999998", "CL:9999999"]
    assert l2.own_query_types([{"hpo_id": "HP:0001159"}, {"hpo_id": "HP:0001250"}], universe, world) == ["CL:9999996", "CL:9999997", "CL:9999998", "CL:9999999"]
    assert l2.own_query_types([{"hpo_id": "HP:0000486"}], universe, world) == []          # nothing linked: the skill writes no query
    without_a = {cl: label for cl, label in universe.items() if cl != "CL:9999999"}
    assert l2.own_query_types([{"hpo_id": "HP:0001159"}, {"hpo_id": "HP:0000486"}], without_a, world) == []
    # of a tie, the part the slice holds is scored, as the skill scores the measured part of a focus
    assert l2.own_query_types([{"hpo_id": "HP:0001159"}, {"hpo_id": "HP:0001250"}], without_a, world) == ["CL:9999996", "CL:9999997", "CL:9999998"]
    assert l2.own_query_types([{"hpo_id": "HP:0001159"}], {"CL:9999997": "c", "CL:9999999": "a"}, world) == ["CL:9999997", "CL:9999999"]
    world.cfg = {**world.cfg, "max_focus_share": 0.5}
    assert l2.own_query_types([{"hpo_id": "HP:0001159"}], universe, world) == ["CL:9999996", "CL:9999997", "CL:9999999"]


def test_cases_that_name_the_same_cell_types_share_one_part_of_the_slice(tmp_path, small, monkeypatch):
    """E3 scores each case on the part of the slice its own query names. Two cases whose
    phenotypes name the same cell types are scored on one part, written once; a case whose
    query names no scored cell type that the slice holds is left out and counted."""
    world = _world(tmp_path)
    manifest = DEMO / "atlas" / "atlas_slice.json"
    universe = {entry["cell_type_id"]: "" for entry in json.loads(manifest.read_text(encoding="utf-8"))["cell_counts"]}
    term = lambda identifier: {"hpo_id": identifier, "label": world.references.hpo[identifier]["name"]}
    cases = [{"case": "M0000", "gene": "FAKE1", "disease": "OMIM:1", "terms": [term("HP:0001159"), term("HP:0000486")], "shuffled": ["FAKE5"]},
             {"case": "M0001", "gene": "FAKE2", "disease": "OMIM:2", "terms": [term("HP:0001159")], "shuffled": ["FAKE6"]},
             {"case": "M0002", "gene": "FAKE5", "disease": "OMIM:3", "terms": [term("HP:0000486")], "shuffled": ["FAKE1"]}]
    written = []
    real = l2.subset_slice
    monkeypatch.setattr(l2, "subset_slice", lambda path, keep, folder: written.append(sorted(keep)) or real(path, keep, folder))
    own_cases, scored, sizes = l2.score_own_queries(tmp_path / "own", cases, universe, manifest, world, "2026-12-06")
    assert [case["case"] for case in own_cases] == ["M0000", "M0001"] and len(written) == 1
    assert sizes["cases_drawn"] == 3 and sizes["cases_without_a_scored_cell_type_in_the_slice"] == 1 and sizes["subsets"] == 1
    assert written == [["CL:9999996", "CL:9999997", "CL:9999998", "CL:9999999"]]
    assert set(scored) == {("M0000", "FAKE1"), ("M0000", "FAKE5"), ("M0001", "FAKE2"), ("M0001", "FAKE6")}
    assert scored[("M0000", "FAKE1")]["celltype_state"] == "enriched" and scored[("M0001", "FAKE2")]["celltype_state"] == "enhanced"
    assert not list((tmp_path / "own").rglob("*.h5ad")) and len(list((tmp_path / "own").rglob("atlas_slice.json"))) == 1


def test_the_parts_of_e3_score_the_same_with_one_worker_and_with_several(tmp_path, small):
    """--workers only spreads the parts of the slice over processes: the cases kept, every
    scored record and the sizes are those of one process. With a share of 0.5 and two cell
    types asked for as background, syndactyly names CL:9999999 with CL:9999996 and
    CL:9999997, and seizure CL:9999998 with the same two: two parts."""
    world = _world(tmp_path)
    world.cfg = {**world.cfg, "query_background_celltypes": 2, "max_focus_share": 0.5, "min_background": 2}
    manifest = DEMO / "atlas" / "atlas_slice.json"
    universe = {entry["cell_type_id"]: "" for entry in json.loads(manifest.read_text(encoding="utf-8"))["cell_counts"]}
    term = lambda identifier: {"hpo_id": identifier, "label": world.references.hpo[identifier]["name"]}
    cases = [{"case": "M0000", "gene": "FAKE1", "disease": "OMIM:1", "terms": [term("HP:0001159"), term("HP:0000486")], "shuffled": ["FAKE5"]},
             {"case": "M0001", "gene": "FAKE5", "disease": "OMIM:2", "terms": [term("HP:0001250")], "shuffled": ["FAKE1"]},
             {"case": "M0002", "gene": "FAKE2", "disease": "OMIM:3", "terms": [term("HP:0001159")], "shuffled": ["FAKE6"]}]
    one = l2.score_own_queries(tmp_path / "one", cases, universe, manifest, world, "2026-12-06")
    several = l2.score_own_queries(tmp_path / "several", cases, universe, manifest, world, "2026-12-06", workers=3)
    assert one[2]["subsets"] == 2 and one == several
    assert one[1][("M0000", "FAKE1")]["celltype_state"] == "enriched" and one[1][("M0001", "FAKE5")]["celltype_state"] == "enriched"
    assert sorted(p.name for p in (tmp_path / "one").iterdir()) == sorted(p.name for p in (tmp_path / "several").iterdir())
    assert not list((tmp_path / "several").rglob("*.h5ad"))


def test_subset_slice_is_a_valid_slice_of_the_kept_cell_types(tmp_path):
    """What a fetch of fewer cell types of the same release would hold: every cell of the kept
    types, the same genes and the same presence matrix. The manifest passes the contract and
    names the new file by size and checksum."""
    manifest_path = l2.subset_slice(DEMO / "atlas" / "atlas_slice.json", {"CL:9999999", "CL:9999997", "CL:0000000"}, tmp_path / "subset")
    assert l2.cio.check_atlas_slice(manifest_path, l2.pem.SCHEMA_DIR) == []
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert manifest["n_cells"] == 50 and [entry["cell_type_id"] for entry in manifest["cell_counts"]] == ["CL:9999999", "CL:9999997"]
    assert [entry["id"] for entry in manifest["query"]["cell_types"]] == ["CL:9999999", "CL:9999997"]
    genes = [{"key": "g1", "ensembl": "ENSG99999999901", "symbol": "FAKE1"}, {"key": "g6", "ensembl": "ENSG99999999906", "symbol": "FAKE6"}]
    whole = l2.pem.atlas.measure(DEMO / "atlas" / "atlas_slice.json", json.loads((DEMO / "atlas" / "atlas_slice.json").read_text()), genes, 20)
    part = l2.pem.atlas.measure(manifest_path, manifest, genes, 20)
    assert part["genes"]["g1"]["units"] == {cl: whole["genes"]["g1"]["units"][cl] for cl in ("CL:9999997", "CL:9999999")}
    assert part["genes"]["g6"]["units"] == {} and part["presence_known"] is True       # no dataset measured FAKE6: still known, not zero


def test_part_e_without_a_slice_runs_the_anatomy_arm_only(tmp_path, small, monkeypatch):
    g2p = annotations(tmp_path / "g2p.txt", G2P + G2P_DISEASES)
    monkeypatch.setattr(l2, "pool_of", lambda symbol: "heldout")
    monkeypatch.setattr(l2, "prior_true_genes", lambda world: set())
    argv = ["--refs", str(DEMO / "refs"), "--annotations", str(g2p), "--output", str(tmp_path / "out"), "--parts", "multi", "--retrieved", "2026-12-06"]
    code = l2.main([*argv, "--pool", "heldout"])
    summary = json.loads((tmp_path / "out" / "level2_summary.json").read_text(encoding="utf-8"))
    assert sorted(summary["parts"]) == ["E1_multi_anatomy"] and code in (0, 1)
    assert "own_query" not in summary["parts"]["E1_multi_anatomy"]                         # no release counts were given
    assert summary["parts"]["E1_multi_anatomy"]["route"].startswith("anatomy fallback")
    assert (summary["pool"], summary["parts"]["E1_multi_anatomy"]["seed"]) == ("heldout", l2.MULTI_SEEDS["heldout"])
    # part E draws from a pool: without one it does not run
    with pytest.raises(SystemExit):
        l2.main(argv)


def test_the_cases_of_a_pool_hold_no_gene_of_the_other_pool_nor_a_prior_one(tmp_path, small, monkeypatch):
    """Header, part E for 0.2.0: the disease gene and the shuffled genes of a case are of the
    case's pool, and no disease gene of a 0.1.1 case is a gene of any case."""
    g2p = annotations(tmp_path / "g2p.txt", G2P + G2P_DISEASES)
    monkeypatch.setattr(l2, "pool_of", lambda symbol: "development" if symbol in ("FAKE1", "FAKE5", "FAKE6") else "heldout")
    monkeypatch.setattr(l2, "prior_true_genes", lambda world: {"FAKE6"})
    l2.main(["--refs", str(DEMO / "refs"), "--annotations", str(g2p), "--output", str(tmp_path / "out"), "--parts", "multi", "--retrieved", "2026-12-06", "--pool", "development"])
    cases = json.loads((tmp_path / "out" / "multi_anatomy" / "cases.json").read_text(encoding="utf-8"))
    assert cases and {symbol for case in cases for symbol in (case["gene"], *case["shuffled"])} <= {"FAKE1", "FAKE5"}


def test_a_slice_of_another_pool_is_refused_for_part_e(tmp_path, small, monkeypatch):
    g2p = annotations(tmp_path / "g2p.txt", G2P + G2P_DISEASES)
    monkeypatch.setattr(l2, "pool_of", lambda symbol: "development" if symbol == "FAKE1" else "heldout")
    monkeypatch.setattr(l2, "prior_true_genes", lambda world: set())
    with pytest.raises(SystemExit, match="not of the heldout pool"):
        l2.main(["--refs", str(DEMO / "refs"), "--annotations", str(g2p), "--output", str(tmp_path / "out"), "--parts", "multi", "--retrieved", "2026-12-06", "--pool", "heldout",
                 "--multi-slice", str(DEMO / "atlas")])


# ---------------------- part E of 0.2.0: the two pools and the slice of the cell-type arms


def test_pool_of_splits_by_the_symbol_alone():
    """Worked outside the code: the pool is the parity of the first byte of
    SHA-256('pem-level2-0.2.0:' + symbol), even for development. Computed with
    `printf 'pem-level2-0.2.0:FAKE1' | sha256sum` (coreutils) on 2026-12-14: FAKE1 0b...,
    FAKE2 8b..., FAKE5 85..., FAKE6 3b..., FAKE8 a6...: four odd bytes and one even."""
    assert l2.MULTI_POOL_SALT == "pem-level2-0.2.0"
    assert [l2.pool_of(symbol) for symbol in ("FAKE1", "FAKE2", "FAKE5", "FAKE6", "FAKE8")] == ["heldout", "heldout", "heldout", "heldout", "development"]


@given(st.lists(st.text(alphabet="ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789", min_size=1, max_size=8), min_size=1, max_size=30, unique=True), st.randoms(use_true_random=False))
def test_property_the_pools_are_disjoint_and_do_not_depend_on_order(symbols, rng):
    first = {symbol: l2.pool_of(symbol) for symbol in symbols}
    shuffled = list(symbols)
    rng.shuffle(shuffled)
    assert {symbol: l2.pool_of(symbol) for symbol in shuffled} == first
    assert set(first.values()) <= set(l2.MULTI_SEEDS) == {"development", "heldout"}


def test_the_seeds_of_part_e_are_new():
    """A fresh run on new cases under another seed (decision of 2026-12-14): neither pool is
    drawn with the seed of the 0.1.1 run, and the two differ."""
    seeds = set(l2.MULTI_SEEDS.values())
    assert len(seeds) == 2 and l2.PRIOR_SEED == 20261213 and l2.PRIOR_SEED not in seeds and l2.SEED == l2.PRIOR_SEED


def test_multi_pool_leaves_out_the_other_pool_and_the_prior_true_genes(tmp_path, small, monkeypatch):
    world = _world(tmp_path)
    monkeypatch.setattr(l2, "pool_of", lambda symbol: "heldout" if symbol in ("FAKE5", "FAKE6") else "development")
    assert l2.multi_pool(world, "development", set()) == {"FAKE1", "FAKE2", "FAKE8"}
    assert l2.multi_pool(world, "heldout", {"FAKE6"}) == {"FAKE5"}
    with pytest.raises(SystemExit, match="pool"):
        l2.multi_pool(world, "other", set())


def test_prior_true_genes_are_the_cases_of_the_prior_seed(tmp_path, small):
    """The 0.1.1 run drew its part E1 cases with make_cases(world, Random(20261213),
    MULTI_CASES, MULTI_SHUFFLED) and no pool: the same call gives the same genes."""
    import random

    world = _world(tmp_path)
    assert l2.prior_true_genes(world) == {case["gene"] for case in l2.make_cases(world, random.Random(20261213), l2.MULTI_CASES, l2.MULTI_SHUFFLED)}
    assert l2.prior_true_genes(world)


def test_choose_slice_celltypes_known_answer(monkeypatch):
    """Worked by hand from the rule in the header ('Slices of the cell-type arms'). Focus:
    cases per cell are c 1/10, b 4/100, a 10/500; d is not in the release. Within 550 cells:
    c (10), b (110), and a would make 610: left out. Within 610: all three. Background: of 10
    cases, e is named by 6 and f by 5, both at least half; g by 4; f has no cell in the
    release."""
    focus_cases, cells = {"a": 10, "b": 4, "c": 1, "d": 3, "z": 0}, {"a": 500, "b": 100, "c": 10, "d": 0, "e": 7, "f": 0, "g": 9, "z": 5}
    background_cases = {"e": 6, "f": 5, "g": 4}
    monkeypatch.setattr(l2, "MULTI_SLICE_FOCUS_CELLS", 550)
    assert l2.choose_slice_celltypes(focus_cases, background_cases, 10, cells) == (["b", "c"], ["e"])
    monkeypatch.setattr(l2, "MULTI_SLICE_FOCUS_CELLS", 610)
    assert l2.choose_slice_celltypes(focus_cases, background_cases, 10, cells) == (["a", "b", "c"], ["e"])
    assert l2.choose_slice_celltypes(focus_cases, {"e": 5, "g": 4}, 10, {**cells, "f": 3}) == (["a", "b", "c"], ["e"])
    assert l2.choose_slice_celltypes({}, {}, 0, cells) == ([], [])


@given(st.dictionaries(st.sampled_from("abcdefgh"), st.integers(0, 20), max_size=8), st.dictionaries(st.sampled_from("abcdefgh"), st.integers(0, 2000), max_size=8), st.randoms(use_true_random=False))
def test_property_the_focus_cell_types_of_a_slice_fit_the_budget_whatever_the_order(focus_cases, cells, rng):
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(l2, "MULTI_SLICE_FOCUS_CELLS", 1000)
        focus, background = l2.choose_slice_celltypes(focus_cases, focus_cases, 20, cells)
        items, sizes = list(focus_cases.items()), list(cells.items())
        rng.shuffle(items)
        rng.shuffle(sizes)
        assert l2.choose_slice_celltypes(dict(items), dict(items), 20, dict(sizes)) == (focus, background)
    assert sum(cells[cl] for cl in focus) <= 1000 and all(focus_cases[cl] > 0 and cells[cl] > 0 for cl in focus)
    assert all(focus_cases[cl] >= 10 and cells[cl] > 0 for cl in background)


def test_plan_multi_slice_takes_its_cell_types_from_the_development_cases_and_its_genes_from_the_pool(tmp_path, small, monkeypatch):
    """The slice of the cell-type arms. Cell types: from the development cases' own queries,
    the same for both pools, so that no held-out case is drawn to plan a slice. Genes: drawn
    from one pool, without the genes of the B2 pairs and without the prior true genes."""
    world = _world(tmp_path)
    monkeypatch.setattr(l2, "pool_of", lambda symbol: "development" if symbol in ("FAKE1", "FAKE5", "FAKE6") else "heldout")
    monkeypatch.setattr(l2, "prior_true_genes", lambda world: {"FAKE8"})
    b2_plan = tmp_path / "slice_plan.json"
    b2_plan.write_text(json.dumps({"release": "synthetic-release", "release_primary_cells": {"CL:9999998": 21}, "expected_cells": 21, "pairs": [{"gene": "FAKE6", "true": {}, "shuffled": {}}]}),
                       encoding="utf-8")
    estimate = tmp_path / "estimate.json"
    estimate.write_text(json.dumps(estimate_result({"CL:9999999": 25, "CL:9999998": 21, "CL:9999997": 40, "CL:9999996": 10})), encoding="utf-8")
    query_path = l2.plan_multi_slice(world, tmp_path / "plan", b2_plan, estimate, "development")
    query = json.loads(query_path.read_text(encoding="utf-8"))
    assert query_path.name == "multi_slice_query.json" and sorted(query) == ["cell_types", "genes", "organism", "primary_only", "tissues"]
    plan = json.loads((tmp_path / "plan" / "multi_slice_plan.json").read_text(encoding="utf-8"))
    # the development cases here are those of FAKE1 and FAKE5 (FAKE6 has no unrelated gene in its pool): syndactyly points to cell type A, seizure to B
    assert plan["development_cases"]["drawn"] >= 1 and plan["development_cases"]["with_a_query"] >= 1
    assert plan["focus_cell_types"] and set(plan["focus_cell_types"]) <= {"CL:9999998", "CL:9999999"}
    assert [entry["id"] for entry in query["cell_types"]] == plan["cell_types"] == sorted(set(plan["focus_cell_types"]) | set(plan["background_cell_types"]))
    assert plan["expected_cells"] == sum(plan["cell_types_of_the_development_queries"][cl]["primary_cells"] for cl in plan["cell_types"])
    assert plan["focus_cells"] <= l2.MULTI_SLICE_FOCUS_CELLS == plan["focus_cells_limit"]
    assert plan["development_cases"]["part_of_the_focus_in_the_slice"] == plan["development_cases"]["with_a_query"]
    for cl in plan["focus_cell_types"]:
        assert plan["cell_types_of_the_development_queries"][cl]["development_cases_with_it_in_the_focus"] > 0
    # development genes with a disease of two or more terms: FAKE1, FAKE5, FAKE6; FAKE6 is a B2 gene
    assert sorted(world.symbol_of[gene] for gene in query["genes"]) == ["FAKE1", "FAKE5"] and query["genes"] == sorted(query["genes"])
    assert plan["pool"] == "development" and plan["seed"] == l2.MULTI_SEEDS["development"] and plan["genes"] == ["FAKE1", "FAKE5"]
    assert plan["left_out"] == {"genes_of_the_b2_pairs": 1, "prior_true_genes": 1} and plan["release"] == "synthetic-release"
    # the held-out slice: the same cell types, the genes of the other pool (FAKE2; FAKE8 was a prior true gene)
    held = json.loads(l2.plan_multi_slice(world, tmp_path / "held", b2_plan, estimate, "heldout").read_text(encoding="utf-8"))
    assert held["cell_types"] == query["cell_types"] and [world.symbol_of[gene] for gene in held["genes"]] == ["FAKE2"]
    monkeypatch.setattr(l2, "MULTI_SLICE_GENES", 1)
    again = json.loads(l2.plan_multi_slice(world, tmp_path / "plan2", b2_plan, estimate, "development").read_text(encoding="utf-8"))
    assert len(again["genes"]) == 1 and set(world.symbol_of[gene] for gene in again["genes"]) <= {"FAKE1", "FAKE5"}
