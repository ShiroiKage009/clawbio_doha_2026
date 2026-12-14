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
            "--blood-response", str(response), "--release-counts", str(estimate), "--retrieved", "2026-12-06"]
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
    for name in ("E1_multi_anatomy", "E2_multi_celltype", "E3_multi_own_query"):
        part = summary["parts"][name]
        assert part["cases"] > 0 and part["result"] in ("PASS", "FAIL")
        assert set(part["criteria"]) == {"true_above_shuffled", "odds_at_least_claimed"}
        assert sum(entry["cases"] for entry in part["by_number_of_phenotypes"].values()) == part["cases"]
    assert summary["parts"]["E1_multi_anatomy"]["own_query"]["limit_cells"] is None            # the synthetic estimate names no limit
    assert summary["parts"]["E1_multi_anatomy"]["own_query"]["cases"] == summary["parts"]["E1_multi_anatomy"]["cases"]
    assert summary["parts"]["E3_multi_own_query"]["subsets"] >= 1
    assert not list(out.rglob("multi_own_query/*/atlas_slice.h5ad"))                           # the subsets are scored and removed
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
    """Worked by hand. Six cases; the true gene against the mean of its assessable shuffled
    genes: c1 1 against (0 + 0) / 2: for; c2 0.5 against 0: for; c3 0 against (0.5 + 0) / 2:
    against; c4 0 against 0: equal; c5 true not assessable: not counted; c6 no shuffled gene
    assessable: not counted. Sign test of 2 against 1: (C(3,2) + C(3,3)) / 8 = 0.5.
    Above zero: true 3 of 5 assessable (c1, c2 and c6, of c1, c2, c3, c4, c6); shuffled 1 of 7
    assessable (c1 two, c2 one, c3 two, c4 one, c5 one). Ratio (3 / 5) / (1 / 7) = 4.2. The
    rows above zero claim 2.08 to the power of their mean value, (1 + 0.5 + 0.25) / 3: PLAN.md
    7.1 adds ln(tier odds) x value, with 2.08 for the supporting tier (Tavtigian 2018). That
    is 2.08 ** 0.5833 = 1.53, below 4.2: the second criterion holds. The sign test fails, so
    the arm fails."""
    monkeypatch.setattr(l2, "MULTI_SIZE_CLASSES", ((2, 2), (3, 3)))
    cases, scored = _multi({"c1": (2, 1, [0, 0]), "c2": (2, 0.5, [0]), "c3": (3, 0, [0.5, 0]), "c4": (3, 0, [0, None]), "c5": (3, None, [0]), "c6": (2, 0.25, [None])})
    result = l2.summarise_multi(cases, scored, "row")
    assert (result["cases"], result["cases_compared"], result["true_higher"], result["shuffled_higher"], result["equal"]) == (6, 4, 2, 1, 1)
    assert result["sign_test_p_cases"] == 0.5
    assert (result["true_assessable"], result["true_above_zero"], result["shuffled_rows"], result["shuffled_assessable"], result["shuffled_above_zero"]) == (5, 3, 9, 7, 1)
    assert result["odds_ratio_of_a_value_above_zero"] == pytest.approx((3 / 5) / (1 / 7))
    assert result["claimed_odds"] == pytest.approx(1.533, abs=0.001)
    assert result["by_value"]["0.5"] == {"true_rows": 1, "shuffled_rows": 1, "claimed_odds": pytest.approx(2.08 ** 0.5), "ratio": pytest.approx((1 / 5) / (1 / 7))}
    assert result["by_value"]["1"]["ratio"] is None and result["by_value"]["1"]["claimed_odds"] == 2.08
    assert result["by_number_of_phenotypes"]["2"] == {"cases": 3, "true_assessable": 3, "true_above_zero": 3, "shuffled_assessable": 3, "shuffled_above_zero": 0}
    assert result["by_number_of_phenotypes"]["3"] == {"cases": 3, "true_assessable": 2, "true_above_zero": 0, "shuffled_assessable": 4, "shuffled_above_zero": 1}
    assert result["criteria"] == {"true_above_shuffled": False, "odds_at_least_claimed": True} and result["result"] == "FAIL"


def test_summarise_multi_passes_only_on_both_criteria():
    """Six cases all for (sign test 1/64) with no shuffled gene above zero: pass. The same
    with every shuffled gene above zero too, lower than the true gene: the true gene is still
    higher in every case, but a value above zero is then no likelier for a true gene than for
    any other (ratio 1, below the 2.08 that rows of value 1 claim): fail."""
    cases, scored = _multi({f"c{n}": (5, 1, [0, 0]) for n in range(6)})
    passed = l2.summarise_multi(cases, scored, "row")
    assert passed["result"] == "PASS" and passed["odds_ratio_of_a_value_above_zero"] is None and passed["shuffled_above_zero"] == 0
    cases, scored = _multi({f"c{n}": (5, 1, [0.5, 0.5]) for n in range(6)})
    crowded = l2.summarise_multi(cases, scored, "row")
    assert crowded["criteria"] == {"true_above_shuffled": True, "odds_at_least_claimed": False} and crowded["result"] == "FAIL"
    assert crowded["odds_ratio_of_a_value_above_zero"] == 1.0
    cases, scored = _multi({f"c{n}": (5, 0, [0, 0]) for n in range(6)})
    assert l2.summarise_multi(cases, scored, "row")["result"] == "FAIL"       # nothing above zero anywhere supports nothing


multi_values = st.sampled_from([None, 0, 0.25, 0.5, 1.0])


@given(st.lists(st.tuples(st.integers(5, 20), multi_values, st.lists(multi_values, min_size=1, max_size=4)), min_size=1, max_size=12))
def test_property_summarise_multi_never_counts_a_row_that_was_not_assessable(rows):
    cases, scored = _multi({f"c{n}": row for n, row in enumerate(rows)})
    result = l2.summarise_multi(cases, scored, "row")
    assert result["true_assessable"] == sum(1 for _, true, _ in rows if true is not None)
    assert result["shuffled_assessable"] == sum(1 for _, _, shuffled in rows for value in shuffled if value is not None)
    assert result["true_above_zero"] == sum(1 for _, true, _ in rows if true)
    assert result["shuffled_above_zero"] == sum(1 for _, _, shuffled in rows for value in shuffled if value)
    assert result["cases_compared"] == sum(1 for _, true, shuffled in rows if true is not None and any(value is not None for value in shuffled))
    assert result["true_higher"] + result["shuffled_higher"] + result["equal"] == result["cases_compared"]
    assert sum(entry["cases"] for entry in result["by_number_of_phenotypes"].values()) == len(rows)
    if result["result"] == "PASS":
        assert result["true_above_zero"] > 0 and result["true_higher"] > result["shuffled_higher"]


def test_own_query_types_are_the_linked_ones_and_the_first_others_by_identifier(tmp_path, small):
    """pem.atlas_query names the linked cell types and then the first
    query_background_celltypes others in identifier order. Within the cell types a slice
    holds: syndactyly is linked to CL:9999999; of the other four the first two by identifier
    are CL:9999995 and CL:9999996."""
    world = _world(tmp_path)
    world.cfg = {**world.cfg, "query_background_celltypes": 2}
    universe = {"CL:9999995": "e", "CL:9999996": "d", "CL:9999997": "c", "CL:9999998": "b", "CL:9999999": "a"}
    assert l2.own_query_types([{"hpo_id": "HP:0001159"}, {"hpo_id": "HP:0000486"}], universe, world) == ["CL:9999995", "CL:9999996", "CL:9999999"]
    assert l2.own_query_types([{"hpo_id": "HP:0000486"}], universe, world) == []          # nothing linked: the skill writes no query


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


def test_part_e_without_a_slice_runs_the_anatomy_arm_only(tmp_path, small):
    g2p = annotations(tmp_path / "g2p.txt", G2P + G2P_DISEASES)
    code = l2.main(["--refs", str(DEMO / "refs"), "--annotations", str(g2p), "--output", str(tmp_path / "out"), "--parts", "multi", "--retrieved", "2026-12-06"])
    summary = json.loads((tmp_path / "out" / "level2_summary.json").read_text(encoding="utf-8"))
    assert sorted(summary["parts"]) == ["E1_multi_anatomy"] and code in (0, 1)
    assert "own_query" not in summary["parts"]["E1_multi_anatomy"]                         # no release counts were given
    assert summary["parts"]["E1_multi_anatomy"]["route"].startswith("anatomy fallback")
