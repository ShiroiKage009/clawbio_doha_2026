"""validation/pem_design_dev.py: the variants compared on the development cases. Offline, on
small examples worked by hand and on the synthetic bundle."""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest
from hypothesis import given
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parent.parent
DEMO = SKILL_DIR / "demo"
ANNOTATION_HEADER = "ncbi_gene_id\tgene_symbol\thpo_id\thpo_name\tfrequency\tdisease_id"


def _load():
    name = "pem_design_dev"
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / "validation" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


dev = _load()
l2, rules = dev.l2, dev.rules
KW = {"fold": 4, "floor": 1, "min_background": 3, "share": 0.3}
UNITS = "abcdefghijkl"
MEASURED = set(UNITS)
# p1 and p2 agree on a; p2 also points to b; p3 points to c, d and e
LINKS = {"p1": {"a"}, "p2": {"a", "b"}, "p3": {"c", "d", "e"}}
REST = set("fghijkl")


def test_the_variants_name_the_units_they_say_they_do():
    """Worked by hand on LINKS over twelve units, with a share of 0.3. Linked to a phenotype:
    a, b, c, d, e; linked to none: the seven others."""
    plans = {name: plan(LINKS, MEASURED, 0.3) for name, plan in dev.VARIANTS.items()}
    assert plans["union"] == [(set("abcde"), REST)]
    assert plans["union_capped"] == []                                       # 5 of 12 compared is above 0.3
    assert plans["each_own_background"] == [({"a"}, MEASURED - {"a"}), ({"a", "b"}, MEASURED - {"a", "b"}), (set("cde"), MEASURED - set("cde"))]
    assert plans["each_unlinked"] == [({"a"}, REST), ({"a", "b"}, REST), (set("cde"), REST)]
    # fewest units first: p1 (a), then p2 (a, b): 2 of 9; p3 would make 5 of 12
    assert plans["specific_first"] == [({"a", "b"}, REST)]
    # votes: a 1 + 1/2, b 1/2, c, d and e 1/3 each
    assert plans["split_vote"] == [({"a"}, REST)]
    # phenotypes linked to each unit: a 2, the others 1
    assert plans["focus_no_cap"] == [({"a"}, REST)]
    assert plans["focus"] == plans["focus_measured"] == [({"a"}, REST)]
    assert plans["focus_own_background"] == [({"a"}, MEASURED - {"a"})]
    # phenotypes that agree on nothing: every linked unit is scored, and 5 of 12 is too many
    apart = {"p1": {"a"}, "p2": {"b"}, "p3": {"c", "d", "e"}}
    assert dev.plan_focus(apart, MEASURED, 0.3) == [] and dev.plan_focus_no_cap(apart, MEASURED, 0.3) == [(set("abcde"), REST)]
    assert dev.plan_split_vote(apart, MEASURED, 0.3) == [({"a", "b"}, REST)]
    assert dev.plan_specific_first({"p3": set("cde")}, set("cdefghi"), 0.3) == []    # 3 of 7
    # two phenotypes point to z, which was not measured: the focus is z and nothing is scored;
    # read on the measured units alone, a would be scored for its one phenotype. Neither
    # compares with a: it is linked. The variants of 0.1.1 see the link to a only.
    absent = {"p1": {"a"}, "p2": {"z"}, "p3": {"z"}}
    assert dev.plan_focus(absent, MEASURED, 0.3) == [] and dev.plan_focus_no_cap(absent, MEASURED, 0.3) == [] and dev.plan_focus_own_background(absent, MEASURED, 0.3) == []
    assert dev.plan_focus_measured(absent, MEASURED, 0.3) == dev.plan_union(absent, MEASURED, 0.3) == [({"a"}, MEASURED - {"a"})]
    assert all(plan({"p": {"z"}}, MEASURED, 0.3) == [] for plan in dev.VARIANTS.values())
    # weighted by how few units a phenotype is linked to, over every linked unit: on LINKS a has 1 + 1/2
    assert plans["focus_weighted"] == [({"a"}, REST)]
    # p1 and p2 point to a, b, c and d (1/4 each, twice: 1/2), p3 to e alone (1): by count the
    # focus is the four, by weight it is e; with z for e, nothing measured is scored
    wide = {"p1": set("abcd"), "p2": set("abcd"), "p3": {"e"}}
    assert dev.plan_focus_no_cap(wide, MEASURED, 0.3) == [(set("abcd"), REST)] and dev.plan_focus_weighted(wide, MEASURED, 0.3) == [({"e"}, REST)]
    assert dev.plan_focus_weighted({**wide, "p3": {"z"}}, MEASURED, 0.3) == []


def test_a_gene_high_where_one_phenotype_points_scores_by_union_and_not_by_focus():
    units = {unit: 1.0 for unit in UNITS} | {"d": 40.0}
    found = {name: dev.outcome(units, LINKS, plan, **KW) for name, plan in dev.VARIANTS.items()}
    assert found["union"] == found["each_unlinked"] == found["each_own_background"] == "enriched"
    assert found["focus"] == found["focus_weighted"] == found["focus_measured"] == found["focus_no_cap"] == found["split_vote"] == found["specific_first"] == found["focus_own_background"] == "none"
    assert found["union_capped"] == "not_assessable"
    # high where two phenotypes point: every variant that is assessable sees it
    units = {unit: 1.0 for unit in UNITS} | {"a": 40.0}
    assert {name: dev.outcome(units, LINKS, plan, **KW) for name, plan in dev.VARIANTS.items()} == {name: "not_assessable" if name == "union_capped" else "enriched" for name in dev.VARIANTS}
    # a gene with no usable measure in a linked unit, or no phenotype with a link, is not assessable
    assert dev.outcome({"x": 5.0, "y": 1.0, "z": 1.0, "w": 1.0}, LINKS, dev.plan_focus, **KW) == "not_assessable"
    assert dev.outcome(units, {}, dev.plan_union, **KW) == "not_assessable"


values = st.one_of(st.none(), st.floats(0, 100, allow_nan=False), st.just(float("nan")))
link_sets = st.dictionaries(st.sampled_from(["p1", "p2", "p3", "p4"]), st.sets(st.sampled_from(UNITS + "xy"), max_size=5), max_size=4)


@given(st.dictionaries(st.sampled_from(UNITS), values, max_size=12), link_sets)
def test_property_the_focus_variant_is_the_rule_of_the_skill(units, links):
    """The comparison must not drift from what the skill does: its ``focus`` variant gives
    the outcome of pem_rules.classify_focus on every input."""
    expected = rules.classify_focus(units, links, fold=4, floor=1, min_background=3, max_focus_share=0.3)["outcome"]
    assert dev.outcome(units, links, dev.plan_focus, **KW) == expected


@given(st.dictionaries(st.sampled_from(UNITS), values, max_size=12), st.sets(st.sampled_from(UNITS + "xy"), max_size=5))
def test_property_with_one_phenotype_the_variants_differ_only_by_the_share(units, linked):
    """One phenotype: there is one set of linked units, so every variant scores it against
    the same background; those with a share give up beyond it and agree with the others
    below it."""
    found = {name: dev.outcome(units, {"p": linked}, plan, **KW) for name, plan in dev.VARIANTS.items()}
    assert len({found[name] for name in ("union", "each_own_background", "each_unlinked", "focus_no_cap")}) == 1
    assert len({found[name] for name in ("union_capped", "specific_first", "split_vote", "focus", "focus_measured", "focus_own_background")}) == 1
    assert found["focus"] in (found["union"], "not_assessable")
    assert found["union"] == rules.classify(units, linked, fold=4, floor=1, min_background=3)["outcome"]


def test_tally_known_answer():
    """Worked by hand. c1: disease gene enriched, shuffled none and not assessable: higher.
    c2: none against enhanced (the first shuffled gene) and none: lower. c3: the disease
    gene not assessable: not compared; its shuffled genes still count. Disease genes above
    nothing: 1 of 2 assessable; shuffled: 1 of 4 assessable; ratio (1/2) / (1/4) = 2."""
    cases = [{"case": "c1", "gene": "T", "terms": [{}] * 5, "shuffled": ["S1", "S2"]}, {"case": "c2", "gene": "T", "terms": [{}] * 5, "shuffled": ["S1", "S2"]},
             {"case": "c3", "gene": "T", "terms": [{}] * 12, "shuffled": ["S1"]}]
    outcomes = {("c1", "T"): "enriched", ("c1", "S1"): "none", ("c1", "S2"): "not_assessable", ("c2", "T"): "none", ("c2", "S1"): "enhanced", ("c2", "S2"): "none",
                ("c3", "T"): "not_assessable", ("c3", "S1"): "none"}
    found = dev.tally(cases, outcomes)
    assert (found["cases"], found["true_assessable"], found["true_above_zero"], found["shuffled_assessable"], found["shuffled_above_zero"]) == (3, 2, 1, 4, 1)
    assert (found["true_higher"], found["shuffled_higher"], found["equal"]) == (1, 1, 0) and found["sign_test_p"] == 0.75
    assert found["ratio"] == pytest.approx(2.0)
    assert found["by_number_of_phenotypes"] == {"10-14": {"true_assessable": 0, "true_above_zero": 0, "shuffled_assessable": 1, "shuffled_above_zero": 0},
                                                "5-9": {"true_assessable": 2, "true_above_zero": 1, "shuffled_assessable": 3, "shuffled_above_zero": 1}}


G2P_DISEASES = [("FAKE1", "HP:0001159", "OMIM:000001"), ("FAKE1", "HP:0000486", "OMIM:000001"), ("FAKE5", "HP:0001250", "OMIM:000002"), ("FAKE5", "HP:0001363", "OMIM:000002"),
                ("FAKE6", "HP:0001363", "OMIM:000003"), ("FAKE6", "HP:0000486", "OMIM:000003"), ("FAKE6", "HP:0001250", "OMIM:000003"),
                ("FAKE2", "HP:0001159", "OMIM:000004"), ("FAKE2", "HP:0001363", "OMIM:000004"), ("FAKE8", "HP:0001250", "OMIM:000005"), ("FAKE8", "HP:0000478", "OMIM:000005")]


def test_the_comparison_runs_offline_and_its_focus_variant_counts_what_part_e_counts(tmp_path):
    """On the synthetic bundle, with every gene in the development pool: the comparison draws
    the cases of part E1 and of part E2, and its ``focus`` variant and its reference count
    what pem_level2.py counts through the skill's own code path on the same cases."""
    g2p = tmp_path / "g2p.txt"
    g2p.write_text(ANNOTATION_HEADER + "\n" + "".join(f"1\t{gene}\t{term}\tx\t-\t{disease}\n" for gene, term, disease in G2P_DISEASES), encoding="utf-8")
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(l2, "MULTI_MIN_TERMS", 2)
        patch.setattr(l2, "MULTI_MAX_TERMS", 3)
        patch.setattr(l2, "MULTI_SIZE_CLASSES", ((2, 2), (3, 3)))
        patch.setattr(l2, "MULTI_SHUFFLED", 2)
        patch.setattr(l2, "pool_of", lambda symbol: "development")
        patch.setattr(l2, "prior_true_genes", lambda world: set())
        argv = ["--refs", str(DEMO / "refs"), "--annotations", str(g2p)]
        assert dev.main([*argv, "--output", str(tmp_path / "design"), "--multi-slice", str(DEMO / "atlas")]) == 0
        l2.main([*argv, "--output", str(tmp_path / "level2"), "--parts", "multi", "--pool", "development", "--multi-slice", str(DEMO / "atlas"), "--retrieved", "2026-12-06"])
        # the held-out pool is not read here: a slice with a gene outside the development pool is refused
        patch.setattr(l2, "pool_of", lambda symbol: "heldout" if symbol == "FAKE1" else "development")
        with pytest.raises(SystemExit, match="development"):
            dev.main([*argv, "--output", str(tmp_path / "refused"), "--multi-slice", str(DEMO / "atlas")])
    design = json.loads((tmp_path / "design" / "design_dev.json").read_text(encoding="utf-8"))
    level2 = json.loads((tmp_path / "level2" / "level2_summary.json").read_text(encoding="utf-8"))["parts"]
    assert design["pool"] == "development" and set(design["routes"]) == {"anatomy", "celltype"}
    keys = ("cases", "true_assessable", "true_above_zero", "shuffled_assessable", "shuffled_above_zero", "true_higher", "shuffled_higher", "equal")
    for route, part in (("anatomy", "E1_multi_anatomy"), ("celltype", "E2_multi_celltype")):
        variants = design["routes"][route]["variants"]
        assert set(variants) == set(dev.VARIANTS) | {"one_phenotype"}
        assert {key: variants["focus"][key] for key in keys} == {key: level2[part][key] for key in keys}, route
        assert {key: variants["one_phenotype"][key] for key in keys} == {key: level2[part]["one_phenotype_reference"][key] for key in keys}, route
        assert variants["focus"]["cases"] > 0
