"""validation/pem_level2_posthoc.py: descriptive statistics on the saved cases of part E of a
finished level-2 run. Fixtures are hand-made cases in the layout of ``cases.json``; nothing
here reads a real run."""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest
from hypothesis import given
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parent.parent
VALUES = {"celltype_expression": {"enriched": 1.0, "enhanced": 0.5}, "anatomy_expression": {"enriched": 0.5, "enhanced": 0.25}}


def _load():
    name = "pem_level2_posthoc"
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / "validation" / "pem_level2_posthoc.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


post = _load()


def row(value) -> dict:
    """A scored gene as cases.json holds it; None is a row that was not assessable."""
    if value is None:
        return {"value": 0, "outcome": "not_assessable", "celltype_state": "not_assessable: no atlas slice was given", "anatomy_state": "not_assessable: the gene is not in the tissue table"}
    outcome = {0: "assessed_nothing", 0.25: "anatomy_enhanced", 0.5: "anatomy_enriched", 1: "celltype_enriched"}[value]
    return {"value": value, "outcome": outcome, "celltype_state": "enriched" if value == 1 else "none: not the fold over the unlinked cell types", "anatomy_state": "x"}


def case(name: str, true, shuffled: list) -> dict:
    symbols = [f"S{n}" for n in range(len(shuffled))]
    return {"case": name, "gene": "T", "terms": [{"hpo_id": "HP:1"}] * 5, "shuffled": symbols, "true": row(true), "shuffled_rows": {symbol: row(v) for symbol, v in zip(symbols, shuffled)}}


FOUR = [case("c1", 1, [0, 0]), case("c2", 0, [0.5, 0]), case("c3", 0, [0, 0]), case("c4", None, [0.5, 0])]


def test_known_answer_on_four_cases():
    """Worked by hand.
    Registered criterion (true gene against the mean of its assessable shuffled genes): c1 1
    against 0, higher; c2 0 against 0.25, lower; c3 equal; c4 has no assessable true gene.
    Against the first shuffled gene alone: c1 1 > 0; c2 0 < 0.5; c3 equal; c4 left out;
    sign test of 1 against 1: (C(2,1) + C(2,2)) / 4 = 0.75.
    Every pair: c1 two higher; c2 one lower, one equal; c3 two equal: 6 pairs, 2 / 1 / 3.
    Any gene in the true gene's place, against the mean of the other assessable genes of its
    case: c1 T higher, S0 and S1 lower (0 against 0.5); c2 T lower, S0 higher (0.5 against
    0), S1 lower (0 against 0.25); c3 three equal; c4 S0 higher, S1 lower: 11 candidates,
    3 higher, 5 lower, 3 equal."""
    found = post.describe(FOUR, "row", VALUES)
    assert found["registered"] == {"cases_compared": 3, "true_higher": 1, "shuffled_higher": 1, "equal": 1}
    assert found["first_shuffled_gene"] == {"cases_compared": 3, "true_higher": 1, "shuffled_higher": 1, "equal": 1, "sign_test_p": 0.75}
    assert found["every_pair"] == {"pairs": 6, "true_higher": 2, "shuffled_higher": 1, "equal": 3}
    assert found["any_gene_in_the_true_genes_place"] == {"candidates": 11, "higher": 3, "lower": 5, "equal": 3}
    assert found["above_zero"] == {"true_assessable": 3, "true_above_zero": 1, "shuffled_assessable": 8, "shuffled_above_zero": 2}


def test_the_cell_type_route_is_read_from_its_own_state():
    """On the cell-type route a row counts by the state of that route alone: enriched 1,
    enhanced 0.5, none 0; a row the anatomy route answered is 'none' or not assessable there."""
    cases = [case("c1", 1, [0.5, None])]
    assert post.route_value(cases[0]["true"], "celltype", VALUES) == (True, 1.0)
    assert post.route_value(cases[0]["shuffled_rows"]["S0"], "celltype", VALUES) == (True, 0)        # 0.5 came through the tissues
    assert post.route_value(cases[0]["shuffled_rows"]["S0"], "row", VALUES) == (True, 0.5)
    assert post.route_value(cases[0]["shuffled_rows"]["S1"], "celltype", VALUES) == (False, 0)
    assert post.route_value({"value": 0.5, "outcome": "celltype_enhanced", "celltype_state": "enhanced", "anatomy_state": "x"}, "celltype", VALUES) == (True, 0.5)


def test_sparse_values_make_the_registered_comparison_lopsided_without_any_signal():
    """Why the post hoc reading exists. Six genes, exactly one of them above zero, and the
    'true' gene is each of the six in turn: nothing tells it from the others. The registered
    comparison (a gene against the mean of the other five) then calls the true gene lower in
    five cases of six, while the comparison with one fixed other gene is balanced (one
    higher, one lower, four equal)."""
    cases = []
    for n in range(6):
        values = [0.0] * 6
        values[n] = 0.5
        cases.append(case(f"c{n}", values[0], values[1:]))
    found = post.describe(cases, "row", VALUES)
    assert found["registered"] == {"cases_compared": 6, "true_higher": 1, "shuffled_higher": 5, "equal": 0}
    assert found["first_shuffled_gene"]["true_higher"] == found["first_shuffled_gene"]["shuffled_higher"] == 1
    assert found["any_gene_in_the_true_genes_place"] == {"candidates": 36, "higher": 6, "lower": 30, "equal": 0}


values = st.sampled_from([None, 0, 0.25, 0.5, 1])


@given(st.lists(st.tuples(values, st.lists(values, min_size=1, max_size=5)), min_size=1, max_size=10))
def test_property_counts_add_up_and_no_row_that_was_not_assessable_is_counted(rows):
    cases = [case(f"c{n}", true, shuffled) for n, (true, shuffled) in enumerate(rows)]
    found = post.describe(cases, "row", VALUES)
    compared = sum(1 for true, shuffled in rows if true is not None and any(v is not None for v in shuffled))
    assert found["registered"]["cases_compared"] == compared == sum(found["registered"][key] for key in ("true_higher", "shuffled_higher", "equal"))
    first = found["first_shuffled_gene"]
    assert first["cases_compared"] == sum(1 for true, shuffled in rows if true is not None and shuffled[0] is not None)
    assert first["true_higher"] == sum(1 for true, shuffled in rows if true is not None and shuffled[0] is not None and true > shuffled[0])
    assert found["every_pair"]["pairs"] == sum(1 for true, shuffled in rows if true is not None for v in shuffled if v is not None)
    assert found["above_zero"]["shuffled_above_zero"] == sum(1 for _, shuffled in rows for v in shuffled if v)
    assert 0 < first["sign_test_p"] <= 1
    # turning every case round (the first shuffled gene as the true one) turns the comparison round
    swapped = [case(f"c{n}", shuffled[0], [true, *shuffled[1:]]) for n, (true, shuffled) in enumerate(rows)]
    again = post.describe(swapped, "row", VALUES)["first_shuffled_gene"]
    assert (again["true_higher"], again["shuffled_higher"]) == (first["shuffled_higher"], first["true_higher"])


def test_main_reads_a_run_folder_and_checks_itself_against_the_summary(tmp_path):
    run = tmp_path / "out"
    (run / "multi_anatomy").mkdir(parents=True)
    (run / "multi_anatomy" / "cases.json").write_text(json.dumps(FOUR), encoding="utf-8")
    summary = {"defaults": {"values": VALUES}, "provenance": {"commit": "0" * 40},
               "parts": {"E1_multi_anatomy": {"cases_compared": 3, "true_higher": 1, "shuffled_higher": 1, "equal": 1}}}
    (run / "level2_summary.json").write_text(json.dumps(summary), encoding="utf-8")
    assert post.main(["--run", str(run)]) == 0
    written = json.loads((run / "level2_posthoc.json").read_text(encoding="utf-8"))
    assert sorted(written["parts"]) == ["E1_multi_anatomy"] and written["run_commit"] == "0" * 40
    assert written["parts"]["E1_multi_anatomy"]["first_shuffled_gene"]["sign_test_p"] == 0.75
    assert "post hoc" in written["note"]
    # a summary whose registered counts differ from what the cases give is refused
    summary["parts"]["E1_multi_anatomy"]["true_higher"] = 2
    (run / "level2_summary.json").write_text(json.dumps(summary), encoding="utf-8")
    with pytest.raises(SystemExit, match="E1_multi_anatomy"):
        post.main(["--run", str(run), "--output", str(tmp_path / "again.json")])
    assert not (tmp_path / "again.json").exists()
