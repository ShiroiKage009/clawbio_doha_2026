"""The rules of phenotype-expression-matcher: the fold rule, the value mapping, the cell-type
name map and the phenotype-to-tissue link. No file of the skill's demo is needed here."""

from __future__ import annotations

import importlib.util
import math
import sys
from pathlib import Path

import pytest
from hypothesis import example, given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parent.parent


def _load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


rules = _load("pem_rules")

KW = {"fold": 4, "floor": 1, "min_background": 3}
ORDER = {"not_assessable": -1, "none": 0, "enhanced": 1, "enriched": 2}


def outcome(units, linked, **kw):
    return rules.classify(units, linked, **{**KW, **kw})["outcome"]


# ------------------------------------------------------------ the fold rule


def test_known_answer_hpa_four_fold_definitions():
    """Human Protein Atlas, "The human tissue specific proteome", definitions of specificity
    (https://v24.proteinatlas.org/humanproteome/tissue/tissue+specific, read 2026-12-06):
    'Tissue enriched: At least four-fold higher mRNA level in a particular tissue/cell type
    compared to any other tissues/cell types.' and 'Tissue enhanced: At least four-fold higher
    mRNA level in a particular tissue/cell type compared to the average level in all other
    tissues/cell types.' The same page counts a gene as detected at 'nTPM≥1'.

    Worked from those sentences, not from the code: 40 against a highest other of 10 is
    exactly four-fold over any other, so enriched; 39.9 is not, but the others average
    (10 + 1 + 1) / 3 = 4, and 39.9 >= 16, so enhanced; with others 10, 10, 10 the average is
    10 and 39.9 < 40, so neither; 0.9 is below the detection level whatever the others are.
    With one linked unit, 'all other tissues' are exactly the units outside the linked group."""
    assert outcome({"a": 40, "b": 10, "c": 1, "d": 1}, {"a"}) == "enriched"
    assert outcome({"a": 39.9, "b": 10, "c": 1, "d": 1}, {"a"}) == "enhanced"
    assert outcome({"a": 39.9, "b": 10, "c": 10, "d": 10}, {"a"}) == "none"
    assert outcome({"a": 0.9, "b": 0, "c": 0, "d": 0}, {"a"}) == "none"


def test_enriched_compares_with_units_outside_the_linked_group_only():
    """HPA 'Group enriched': 'At least four-fold higher average mRNA level in a group of 2-5
    tissues ... compared to any other tissues' (same page): a second linked unit that is
    also high does not stand against the first."""
    result = rules.classify({"a": 40, "b": 38, "c": 2, "d": 1, "e": 3}, {"a", "b"}, **KW)
    assert result["outcome"] == "enriched" and result["best"] == "a" and result["max_unlinked"] == 3
    # the same numbers with b outside the group: b stands against a
    assert outcome({"a": 40, "b": 38, "c": 2, "d": 1, "e": 3}, {"a"}) == "none"


def test_enhanced_averages_the_units_outside_the_linked_group():
    """The skill's adaptation of 'enhanced' to a group: the best linked unit against the
    average of the units no phenotype is linked to (SKILL.md, Algorithm)."""
    result = rules.classify({"a": 20, "b": 6, "c": 6, "d": 0, "e": 0, "f": 0}, {"a", "b"}, **KW)
    assert result["outcome"] == "enhanced"
    assert result["mean_unlinked"] == pytest.approx(1.5) and result["n_linked"] == 2 and result["n_unlinked"] == 4


def test_not_assessable_cases_say_why():
    assert rules.classify({}, {"a"}, **KW)["outcome"] == "not_assessable"
    assert "no linked" in rules.classify({"b": 5, "c": 5, "d": 5}, {"a"}, **KW)["reason"]
    few = rules.classify({"a": 50, "b": 1, "c": 1}, {"a"}, **KW)
    assert few["outcome"] == "not_assessable" and "outside" in few["reason"]
    assert rules.classify({"a": 50, "b": 1, "c": 1}, set(), **KW)["outcome"] == "not_assessable"


def test_every_unit_linked_is_not_assessable():
    """With nothing outside the linked group there is nothing to be specific against."""
    assert outcome({"a": 50, "b": 1, "c": 1, "d": 1}, {"a", "b", "c", "d"}) == "not_assessable"


def test_ties_pick_the_same_best_unit_whatever_the_order():
    one = rules.classify({"b": 8, "a": 8, "c": 0, "d": 0, "e": 0}, {"a", "b"}, **KW)
    two = rules.classify({"a": 8, "e": 0, "d": 0, "c": 0, "b": 8}, {"b", "a"}, **KW)
    assert one == two and one["best"] == "a"


values = st.one_of(st.floats(min_value=0, max_value=1e4, allow_nan=False), st.just(float("nan")), st.just(float("inf")), st.just(-1.0))
unit_names = st.sampled_from("abcdefgh")
unit_maps = st.dictionaries(unit_names, values, max_size=8)
finite_maps = st.dictionaries(unit_names, st.floats(min_value=0, max_value=1e4, allow_nan=False), min_size=1, max_size=8)


@given(unit_maps, st.sets(unit_names))
@example({"a": float("nan"), "b": 0.0, "c": 0.0, "d": 0.0}, {"a"})
@example({"a": float("inf"), "b": 0.0, "c": 0.0, "d": 0.0}, {"a"})
@example({"a": 50.0, "b": float("nan"), "c": float("nan"), "d": float("nan")}, {"a"})
def test_property_missing_or_non_finite_never_gives_a_confident_result(units, linked):
    """NaN, infinity, a negative number and an empty input are 'not measured': a positive
    outcome needs a finite linked value at or above the floor and enough finite others."""
    result = rules.classify(units, linked, **KW)
    usable = {k: v for k, v in units.items() if math.isfinite(v) and v >= 0}
    if result["outcome"] in ("enriched", "enhanced"):
        assert result["best"] in linked and result["best"] in usable
        assert usable[result["best"]] >= KW["floor"]
        assert len(set(usable) - linked) >= KW["min_background"]
        assert math.isfinite(result["best_value"]) and math.isfinite(result["mean_unlinked"])
    if not (set(usable) & linked):
        assert result["outcome"] == "not_assessable"


@given(finite_maps, st.sets(unit_names, min_size=1), unit_names, st.floats(min_value=0, max_value=1e4, allow_nan=False))
def test_property_more_expression_in_a_linked_unit_never_lowers_the_outcome(units, linked, unit, more):
    before = rules.classify(units, linked, **KW)
    if unit not in units or unit not in linked or before["outcome"] == "not_assessable":
        return
    raised = dict(units, **{unit: units[unit] + more})
    assert ORDER[rules.classify(raised, linked, **KW)["outcome"]] >= ORDER[before["outcome"]]


@given(finite_maps, st.sets(unit_names, min_size=1), unit_names, st.floats(min_value=0, max_value=1e4, allow_nan=False))
def test_property_more_expression_outside_the_linked_units_never_raises_the_outcome(units, linked, unit, more):
    before = rules.classify(units, linked, **KW)
    if unit not in units or unit in linked:
        return
    raised = dict(units, **{unit: units[unit] + more})
    assert ORDER[rules.classify(raised, linked, **KW)["outcome"]] <= ORDER[before["outcome"]]


@given(finite_maps, st.sets(unit_names, min_size=1), unit_names)
@example({"a": 4.0, "b": 2.5, "c": 2.5, "d": 0.0, "e": 0.0, "f": 0.0, "g": 0.0}, {"a"}, "d")
def test_property_one_more_phenotype_link_never_takes_enriched_away(units, linked, extra):
    """A further linked unit can only add a candidate for the best unit and take a unit out of
    the group the best one must exceed, as long as enough unlinked units remain. 'Enhanced'
    has no such guarantee: the pinned example moves units without expression into the linked
    group, the average outside rises, and enhanced becomes none (SKILL.md, Gotchas)."""
    before = rules.classify(units, linked, **KW)
    after = rules.classify(units, linked | {extra}, **KW)
    if after["outcome"] == "not_assessable":
        return
    if before["outcome"] == "enriched":
        assert after["outcome"] == "enriched"


def test_one_more_link_can_turn_enhanced_into_none():
    units = {"a": 4.0, "b": 2.5, "c": 2.5, "d": 0.0, "e": 0.0, "f": 0.0, "g": 0.0}
    assert outcome(units, {"a"}) == "enhanced"
    assert outcome(units, {"a", "d", "e", "f"}) == "none"


@given(finite_maps, st.sets(unit_names), st.randoms(use_true_random=False))
def test_property_outcome_does_not_depend_on_input_order(units, linked, rng):
    items = list(units.items())
    rng.shuffle(items)
    assert rules.classify(dict(items), set(sorted(linked, reverse=True)), **KW) == rules.classify(units, linked, **KW)


# --------------------------------- units of phenotypes another route answered


def test_units_of_phenotypes_answered_elsewhere_are_neither_linked_nor_background():
    """SKILL.md, Algorithm: the background is 'the measured units no observed phenotype is
    linked to'. A tissue linked to a phenotype the cell-type route answered is linked to an
    observed phenotype, so it is no background of the anatomy route; that route does not
    answer for it either. Worked by hand: a = 40 is linked, d = 30 belongs to a phenotype
    answered elsewhere. Without d the others are 2, 2 and 2, and 40 >= 4 x 2: enriched. With
    d read as background, 40 < 4 x 30, and the average outside is (30 + 2 + 2 + 2) / 4 = 9
    with 40 >= 4 x 9: only enhanced."""
    units = {"a": 40, "d": 30, "e": 2, "f": 2, "g": 2}
    assert outcome(units, {"a"}) == "enhanced"                       # d read as background: the defect
    compared = rules.comparison_units(units, {"a"}, {"d"})
    assert compared == {"a": 40, "e": 2, "f": 2, "g": 2}
    result = rules.classify(compared, {"a"}, **KW)
    assert result["outcome"] == "enriched" and result["n_unlinked"] == 3
    # a unit linked on this route stays, whatever else it is linked to
    assert rules.comparison_units(units, {"a", "d"}, {"d", "a"}) == units


@given(finite_maps, st.sets(unit_names), st.sets(unit_names), unit_names, st.floats(min_value=0, max_value=1e4, allow_nan=False))
def test_property_a_unit_set_aside_never_moves_the_result(units, linked, set_aside, unit, other_value):
    """Evidence about one phenotype's units is never read as background of another route:
    whatever a set-aside unit holds, the decision is the same, and it is never the best
    unit nor counted among the unlinked ones."""
    compared = rules.comparison_units(units, linked, set_aside)
    assert set(compared) == {name for name in units if name in linked or name not in set_aside}
    result = rules.classify(compared, linked, **KW)
    if unit in set_aside and unit not in linked:
        assert rules.classify(rules.comparison_units(dict(units, **{unit: other_value}), linked, set_aside), linked, **KW) == result
        assert result["best"] != unit
    assert result["n_unlinked"] == len([name for name in units if name not in linked and name not in set_aside])


# ------------------------------------------------------- value, tau, names

VALUES = {"celltype_expression": {"enriched": 1.0, "enhanced": 0.5}, "anatomy_expression": {"enriched": 0.5, "enhanced": 0.25}}


def test_value_mapping_is_zero_unless_enriched_or_enhanced():
    assert rules.value_of("enriched", "celltype_expression", VALUES) == 1.0
    assert rules.value_of("enhanced", "anatomy_expression", VALUES) == 0.25
    assert rules.value_of("none", "celltype_expression", VALUES) == 0
    assert rules.value_of("not_assessable", "anatomy_expression", VALUES) == 0


@given(st.sampled_from(sorted(ORDER)), st.sampled_from(sorted(VALUES)))
def test_property_value_is_never_negative_and_follows_the_outcome(name, route):
    value = rules.value_of(name, route, VALUES)
    assert 0 <= value <= 1
    assert (value > 0) == (name in ("enriched", "enhanced"))


def test_tau_known_values():
    """tau = sum(1 - x_i / x_max) / (n - 1): 0 for equal expression everywhere, 1 for
    expression in one unit only (the formula as the celltype-specificity-profiler skill of
    this repository documents it; worked by hand here)."""
    assert rules.tau([5, 5, 5, 5]) == 0
    assert rules.tau([0, 0, 9, 0]) == 1
    assert rules.tau([10, 5, 0]) == pytest.approx((0 + 0.5 + 1) / 2)
    assert rules.tau([3]) is None and rules.tau([0, 0, 0]) is None and rules.tau([1, float("nan")]) is None


def test_known_answer_author_celltype_prefixes():
    """MSTExplorer R/map_celltype.R at commit a2560ebab468364f07be518c75eb23a62df84f4d (read
    2026-12-06): 'rm_prefixes=c("Adult","Fetus","HESC")', applied as
    'gsub(paste(paste0("^",rm_prefixes,"_"),collapse = "|"),"",CellType,ignore.case = TRUE)':
    the prefix is removed once, at the start, whatever its case; nothing else changes."""
    prefixes = ["Adult", "Fetus", "HESC"]
    assert rules.author_celltype("Adult_AT2_cell", prefixes) == "AT2_cell"
    assert rules.author_celltype("Fetus_Mesenchymal_progenitor", prefixes) == "Mesenchymal_progenitor"
    assert rules.author_celltype("adult_B_cell_(Plasmocyte)", prefixes) == "B_cell_(Plasmocyte)"
    assert rules.author_celltype("Lymphoid_cells", prefixes) == "Lymphoid_cells"
    assert rules.author_celltype("Fetal_Adult_cell", prefixes) == "Fetal_Adult_cell"
    assert rules.author_celltype("Adult_Adult_cell", prefixes) == "Adult_cell"


def test_blood_status_at_the_detection_level():
    """HPA version 24 counts a gene as detected at 'nTPM≥1' (page cited above): exactly 1 is
    expressed, anything below is not, and no number is unknown."""
    assert rules.blood_status(1, 1) == "expressed" and rules.blood_status(12.5, 1) == "expressed"
    assert rules.blood_status(0.99, 1) == "not_expressed" and rules.blood_status(0, 1) == "not_expressed"
    assert rules.blood_status(None, 1) == "unknown"


@given(st.one_of(values, st.none(), st.just("3.2"), st.booleans()), st.floats(min_value=0.01, max_value=100))
def test_property_blood_status_is_unknown_for_anything_but_a_usable_number(tpm, cut):
    status = rules.blood_status(tpm, cut)
    usable = isinstance(tpm, float) and math.isfinite(tpm) and tpm >= 0
    assert (status == "unknown") == (not usable)
    if usable:
        assert status == ("expressed" if tpm >= cut else "not_expressed")


# ------------------------------------------------------- phenotype to tissue

HPO = {
    "HP:1": {"name": "root", "is_a": [], "anatomy": [("RO:0000052", "U:all")]},
    "HP:2": {"name": "organ abnormality", "is_a": ["HP:1"], "anatomy": [("RO:0000052", "U:organ")]},
    "HP:3": {"name": "specific finding", "is_a": ["HP:2"], "anatomy": []},
    "HP:4": {"name": "deep finding", "is_a": ["HP:3"], "anatomy": []},
    "HP:5": {"name": "towards only", "is_a": ["HP:1"], "anatomy": [("RO:0002503", "U:organ")]},
    "HP:6": {"name": "organ without tissue", "is_a": ["HP:2"], "anatomy": [("RO:0002314", "U:empty")]},
}
BELOW = {"U:all": {"U:all", "U:organ", "U:part", "U:x", "U:y", "U:z", "U:empty"}, "U:organ": {"U:organ", "U:part"}, "U:empty": {"U:empty"}}
TISSUES = {"U:organ": ["T_organ"], "U:part": ["T_part"], "U:x": ["T_x"], "U:y": ["T_y"], "U:z": ["T_z", "T_z2"]}
ANATOMY = {"relations": ["RO:0000052", "RO:0002314"], "max_climb": 4, "max_tissue_share": 0.4}


def link(term, **kw):
    return rules.anatomy_link(term, HPO, BELOW, TISSUES, n_tissues=6, **{**ANATOMY, **kw})


def test_anatomy_link_takes_the_terms_own_anatomy_and_what_lies_below_it():
    found = link("HP:2")
    assert found["status"] == "linked" and found["level"] == 0
    assert found["tissues"] == ["T_organ", "T_part"]
    assert found["via"] == [{"hpo_id": "HP:2", "relation": "RO:0000052", "anatomy_id": "U:organ", "tissues": ["T_organ", "T_part"]}]


def test_anatomy_link_climbs_to_the_nearest_ancestor_with_tissues():
    assert link("HP:3")["level"] == 1 and link("HP:4")["level"] == 2
    assert link("HP:4", max_climb=1)["status"] == "none"
    # an own anatomy term without any tissue does not stop the climb
    assert link("HP:6")["level"] == 1 and link("HP:6")["tissues"] == ["T_organ", "T_part"]


def test_anatomy_link_refuses_an_anatomy_term_that_covers_too_many_tissues():
    found = link("HP:1")
    assert found["status"] == "too_general" and found["tissues"] == []
    assert link("HP:2", max_tissue_share=0.2)["status"] == "too_general"


def test_anatomy_link_ignores_relations_that_are_not_listed_and_unknown_terms():
    assert link("HP:5")["status"] == "too_general"  # only through its parent HP:1
    assert link("HP:5", relations=["RO:0000052", "RO:0002314", "RO:0002503"])["tissues"] == ["T_organ", "T_part"]
    assert link("HP:404") == {"status": "unknown_term", "level": None, "tissues": [], "via": []}


@given(st.sampled_from(sorted(HPO)), st.integers(min_value=0, max_value=5), st.integers(min_value=0, max_value=3))
def test_property_a_higher_climb_limit_never_loses_a_link(term, climb, more):
    low, high = link(term, max_climb=climb), link(term, max_climb=climb + more)
    if low["status"] == "linked":
        assert high == low
