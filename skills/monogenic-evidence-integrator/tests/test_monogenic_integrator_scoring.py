"""Scoring tests of monogenic-evidence-integrator: PLAN.md 7.1 to 7.4 and the gate-1
decisions of contracts/README.md ("Decisions for the integrator's first gate").

Known-answer tests take their expected values from PLAN.md and the contracts README,
never from the code under test. Property tests use Hypothesis.
"""

from __future__ import annotations

import ast
import copy
import importlib.util
import itertools
import math
import os
import random
import sys
from pathlib import Path

import pytest
import yaml
from hypothesis import HealthCheck, assume, example, given, settings
from hypothesis import strategies as st

_HERE = Path(__file__).resolve().parent


def _load(name: str, path: Path):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


kit = _load("monogenic_integrator_testkit", _HERE / "monogenic_integrator_testkit.py")
scoring = kit.scoring
cio = kit.cio

A, B, C = kit.VARIANT_A, kit.VARIANT_B, kit.VARIANT_C
G1 = kit.GENES[1][0]
G2 = kit.GENES[2][0]
DEFAULTS = scoring.load_defaults()
# ln(350) x 1/8, 1/4, 1/2 and 1: the ln column of PLAN.md 7.1 (Tavtigian 2018), written out
# here and never taken from the code under test.
LN = {"supporting": math.log(350) / 8, "moderate": math.log(350) / 4, "strong": math.log(350) / 2, "very_strong": math.log(350)}
TOL = 1e-9
# Examples per property: 40 in the ordinary suite. MONOGENIC_INTEGRATOR_EXAMPLES raises
# the number for a long run (VALIDATION.md records one of several thousand).
EXAMPLES = int(os.environ.get("MONOGENIC_INTEGRATOR_EXAMPLES", "40"))
PROPERTY = settings(deadline=None, max_examples=EXAMPLES, suppress_health_check=[HealthCheck.too_slow, HealthCheck.data_too_large])


def logit(p: float) -> float:
    return math.log(p) - math.log1p(-p)


def delta(result: dict, gene_id: str = G1, moi: str = "AD") -> float:
    """What the evidence added to the logit of one base row."""
    mode = next(m for m in result["modes"] if m["gene_id"] == gene_id and m["moi"] == moi)
    return logit(mode["score"]) - logit(mode["base"])


def one(line: str, **kw) -> dict:
    """Integrate one evidence row on a base of 0.5 with one variant."""
    return kit.run([kit.base_row()], [kit.evidence_row("e1", line, **kw)])


# ------------------------------------------------------------------ the test kit


def test_the_testkit_rows_are_valid():
    base = [kit.base_row(), kit.base_row(gene=2, moi="AR", variants=(A, B))]
    rows = kit.full_coverage(base) + [kit.evidence_row(f"x.{line}", line) for line in kit.LINES]
    rows += [kit.evidence_row("neg", "observed_outlier", value=-0.5), kit.not_assessable_row("na", "observed_outlier")]
    assert cio.validate_rows(base, cio.load_schema("base-scores")) == []
    assert cio.validate_rows(kit.candidate_rows(base), cio.load_schema("candidates")) == []
    assert cio.validate_rows(rows, cio.load_schema("evidence-row")) == []
    assert cio.validate_rows([kit.must_review_row()], cio.load_schema("must-review")) == []
    assert cio.missing_evidence(kit.candidate_rows(base), kit.full_coverage(base), list(kit.LINES)) == []


# --------------------------------------------------------------------- defaults


def test_a_value_the_plan_fixes_is_not_called_a_project_prior():
    """Final review, item 6. The splice floor is the plan's own threshold, PLAN.md 5.2,
    note on skill 9: 'A splicing candidate is a variant with SpliceAI of 0.2 or more'."""
    sources = DEFAULTS["sources"]
    splice = sources["rna_against.splice_score_floors"]
    assert not splice.startswith("project prior") and "PLAN.md 5.2" in splice and "0.2 or more" in splice
    assert DEFAULTS["rna_against"]["splice_score_floors"] == {"spliceai_score": 0.2}


def test_the_phenotype_match_threshold_is_exomiser_s_own_for_pp4_at_supporting_strength():
    """Round 2, item 7. Known answer from outside the repository: the bytecode of
    Acmg2015EvidenceAssigner.assignPP4 in exomiser-core-15.1.0.jar, read on this machine
    on 2026-12-06 with

        javap -p -c -constants -classpath <exomiser-cli-15.1.0>/lib/exomiser-core-15.1.0.jar \
            org.monarchinitiative.exomiser.core.analysis.acmg.Acmg2015EvidenceAssigner

    It holds 'dload_3; ldc2_w 0.5099999904632568d; dcmpl; iflt 94' before the PP4
    SUPPORTING branch: the branch is skipped when the score is below the constant, so PP4
    is assigned when the score is at or above it (>=). The constant is the float 0.51
    widened to a double. The value is sourced; applying it to the gene's human phenotype
    score, without the restriction to the disease models of the mode that PP4 has, is the
    project's choice and stays labelled a project prior."""
    assert DEFAULTS["labels"]["human_pheno_match_min"] == 0.51
    source = DEFAULTS["sources"]["labels.human_pheno_match_min"]
    assert "assignPP4" in source and "javap -p -c -constants" in source and "exomiser-core-15.1.0.jar" in source
    assert ">=" in source and "0.5099999904632568" in source
    # Still listed among the project priors of every report, for how it is applied.
    assert source.startswith("project prior in how the threshold is applied") and "Not calibrated" in source
    assert "SYNE1" in source and "COL4A1" in source


@pytest.mark.parametrize(
    "human, criteria, label",
    [
        # Rows of Exomiser's own Pfeiffer example, run on this machine (smoke run of 15.1.0,
        # pfeiffer-hiphive.genes.tsv, HUMAN_PHENO_SCORE, and pfeiffer-hiphive.variants.tsv,
        # EXOMISER_ACMG_EVIDENCE; read 2026-12-06).
        (0.8599, ["PP4_Moderate"], "known_disease_gene"),  # FGFR2, AD: PP4_Moderate
        (0.5141, ["PP3_Moderate", "PP4"], "known_disease_gene"),  # COL4A1, AD: PP4
        (0.5119, ["PM2_Supporting", "PM4"], "known_disease_gene"),  # SYNE1, AD: no PP4 written
        (0.4585, [], "known_gene_new_phenotype"),  # CRX, AD: no PP4
        # The boundary itself: at or above (>=), as in Exomiser's assignPP4.
        (0.51, [], "known_disease_gene"),
        (0.5099, [], "known_gene_new_phenotype"),
        (0.5099, ["PP4"], "known_disease_gene"),
    ],
)
def test_the_label_at_the_boundary_of_the_phenotype_match(human, criteria, label):
    """SYNE1 is the row that moved: its gene-level human score, 0.5119, is above
    Exomiser's own threshold, yet PP4 is not written on its AD row. At the earlier
    threshold of 0.6 it read 'known gene, new phenotype' although the phenotype is not
    new; at 0.51 it reads 'known disease gene', as COL4A1 at 0.5141 does."""
    row = kit.base_row(disease_ids=["OMIM:999999"], disease_types=["DISEASE"], human_pheno_score=human, acmg_evidence=[criteria])
    gene = kit.run([row], [])["genes"][0]
    assert gene["label"] == label
    if not any(name.startswith("PP4") for name in criteria):
        assert ("at or above 0.51" in gene["label_reason"]) == (label == "known_disease_gene")
        assert ("below 0.51" in gene["label_reason"]) == (label == "known_gene_new_phenotype")


def _leaves(node, path=""):
    if isinstance(node, dict):
        for key, value in node.items():
            yield from _leaves(value, f"{path}.{key}" if path else str(key))
    else:
        yield path, node


def test_every_default_cites_the_plan_or_is_labelled_project_prior():
    raw = yaml.safe_load(scoring.DEFAULTS_PATH.read_text(encoding="utf-8"))
    sources = raw.pop("sources")
    assert sources, "the defaults file has no sources"
    for path, _ in _leaves(raw):
        covering = [key for key in sources if path == key or path.startswith(key + ".")]
        assert covering, f"{path} has no source"
        text = sources[max(covering, key=len)]
        assert "PLAN.md 7" in text or "PLAN.md 5.2" in text or "project prior" in text, f"{path}: {text!r}"
    for key in sources:
        assert any(path == key or path.startswith(key + ".") for path, _ in _leaves(raw)), f"source for {key}, which is no key of the file"


def test_tier_weights_are_the_powers_of_350_of_the_plan():
    """PLAN.md 7.1, table of tier odds (Tavtigian 2018,
    https://doi.org/10.1038/gim.2017.210): ln(odds) 0.732, 1.464, 2.929 and 5.858 for
    supporting, moderate, strong and very strong. These are ln(350) x 1/8, 1/4, 1/2 and 1:
    the tiers are 350^(1/8), 350^(1/4), 350^(1/2) and 350. The odds column of the same
    table (2.08, 4.33, 18.7, 350) is those powers rounded. The weights come from the
    exponents, never from the logarithm of a rounded odds: ln 4.33 is 1.4656, not 1.464."""
    assert DEFAULTS["tier_scale"] == {"odds": 350, "exponents": {"supporting": 0.125, "moderate": 0.25, "strong": 0.5, "very_strong": 1}}
    ln = scoring.tier_ln_odds(DEFAULTS)
    for tier, printed in {"supporting": 0.732, "moderate": 1.464, "strong": 2.929, "very_strong": 5.858}.items():
        assert round(ln[tier], 3) == printed, tier
    odds = scoring.tier_odds(DEFAULTS)
    assert (round(odds["supporting"], 2), round(odds["moderate"], 2), round(odds["strong"], 1), odds["very_strong"]) == (2.08, 4.33, 18.7, 350)
    assert DEFAULTS["total_cap_for"] == "very_strong"


def test_two_items_of_one_tier_weigh_one_item_of_the_next():
    """The published scale is built of square roots (Tavtigian 2018: 350^(1/8), 350^(1/4),
    350^(1/2), 350), so two supporting weigh one moderate, two moderate one strong and two
    strong one very strong. The logarithm of the rounded odds broke this: 2 x ln 4.33 is
    2.931 and ln 18.7 is 2.929."""
    ln = scoring.tier_ln_odds(DEFAULTS)
    assert 2 * ln["supporting"] == pytest.approx(ln["moderate"], abs=1e-12)
    assert 2 * ln["moderate"] == pytest.approx(ln["strong"], abs=1e-12)
    assert 2 * ln["strong"] == pytest.approx(ln["very_strong"], abs=1e-12)
    assert ln["very_strong"] == pytest.approx(math.log(350), abs=1e-12)


def test_the_old_table_of_rounded_odds_is_no_longer_a_key():
    assert "tier_odds" not in DEFAULTS


def test_the_code_holds_no_tunable_number():
    """PLAN.md 5.1: nothing tunable is hard-coded. No Python file of the skill other than
    the contract copy holds a non-integer number, or an integer beyond small counts."""
    allowed = {0, 1, 2}
    for path in sorted(kit.SKILL_DIR.glob("*.py")):
        if "contract_io" in path.name:
            continue
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)) and not isinstance(node.value, bool):
                assert node.value in allowed or (isinstance(node.value, int) and path.name != "monogenic_integrator_scoring.py"), f"{path.name}, line {node.lineno}: the number {node.value!r}"


def test_a_config_overrides_one_value_and_is_recorded(tmp_path):
    override = tmp_path / "config.yaml"
    override.write_text("base_bounds:\n  margin_log_odds: 2\nrna_call:\n  effect_floors:\n    rna_splicing_outlier:\n      synthetic_statistic: 0.2\n", encoding="utf-8")
    config = scoring.load_defaults(override)
    assert config["base_bounds"] == {"margin_log_odds": 2}
    assert config["rna_call"]["effect_floors"]["rna_splicing_outlier"]["synthetic_statistic"] == 0.2
    assert config["rna_call"]["effect_floors"]["rna_splicing_outlier"]["deltaPsi"] == DEFAULTS["rna_call"]["effect_floors"]["rna_splicing_outlier"]["deltaPsi"]
    assert config["rna_call"]["effect_floors"]["rna_allelic_outlier"] == DEFAULTS["rna_call"]["effect_floors"]["rna_allelic_outlier"]
    assert config["overridden"] == ["base_bounds.margin_log_odds", "rna_call.effect_floors.rna_splicing_outlier.synthetic_statistic"]
    assert config["override_sources"] == {"base_bounds.margin_log_odds": None, "rna_call.effect_floors.rna_splicing_outlier.synthetic_statistic": None}
    override.write_text("base_bounds:\n  margin_log_odds: 2\nlabels:\n  human_pheno_match_min: 0.7\nsources:\n  base_bounds: synthetic source of the test\n", encoding="utf-8")
    config = scoring.load_defaults(override)
    assert config["override_sources"] == {"base_bounds.margin_log_odds": "synthetic source of the test", "labels.human_pheno_match_min": None}
    assert scoring.load_defaults()["override_sources"] == {}
    assert DEFAULTS["overridden"] == []


@pytest.mark.parametrize(
    "text",
    [
        "no_such_key: 1\n",
        "base_bounds:\n  lowest: 0.1\n",
        "base_clamp:\n  low: 0.0001\n",
        "tier_odds:\n  moderate: 4.33\n",
        "tier_scale:\n  exponents:\n    moderate: .nan\n",
        "tier_scale:\n  exponents:\n    moderate: .inf\n",
        "tier_scale:\n  exponents:\n    moderate: 0.6\n",
        "tier_scale:\n  exponents:\n    supporting: 0\n",
        "tier_scale:\n  exponents:\n    decisive: 2\n",
        "tier_scale:\n  odds: 1\n",
        "tier_scale:\n  odds: .inf\n",
        "rna_observations:\n  exhaustive_max_rows: -1\n",
        "rna_observations:\n  exhaustive_max_rows: 2.5\n",
        "rna_observations:\n  exhaustive_max_rows: true\n",
        "rna_observations:\n  exhaustive_rows: 4\n",
        "base_bounds:\n  margin_log_odds: 0\n",
        "base_bounds:\n  margin_log_odds: -1\n",
        "base_bounds:\n  margin_log_odds: .nan\n",
        "total_cap_for: enormous\n",
        "row_combination: max\n",
        "lines:\n  same_variant:\n    cap_for_by_count: [strong, moderate]\n",
        "lines:\n  same_variant:\n    cap_for_by_count: []\n",
        "lines:\n  similar_variants:\n    row_cap_by_tag:\n      mouse_model: moderate\n",
        "rna_call:\n  p_ceilings:\n    padj: 1\n",
        # The layout before the ceilings were keyed by kind of call.
        "rna_call:\n  p_ceilings:\n    padj: 0.1\n    padj_gene: 0.1\n",
        "rna_call:\n  p_ceilings:\n    rna_splicing_outlier:\n      padj: 1\n",
        "rna_call:\n  p_ceilings:\n    rna_new_outlier:\n      padj: 0.05\n",
        "rna_call:\n  p_ceilings:\n    rna_expression_outlier: 0.05\n",
        "rna_call:\n  effect_floors:\n    rna_splicing_outlier:\n      deltaPsi: 0\n",
        "rna_call:\n  effect_floors:\n    deltaPsi: 0.1\n",
        "rna_call:\n  effect_floors:\n    rna_new_outlier:\n      deltaPsi: 0.1\n",
        "rna_call:\n  effect_cutoff_not_required: [zScore, l2fc]\n",
        "rna_call:\n  effect_cutoff_not_required:\n    rna_new_outlier: [zScore]\n",
        "rna_call:\n  effect_cutoff_not_required:\n    rna_splicing_outlier: zScore\n",
        "rna_against:\n  read_support_floors:\n    gene:\n      gene_split_reads: -5\n",
        "rna_against:\n  read_support_floors:\n    gene_split_reads: 20\n",
        "rna_against:\n  read_support_floors:\n    exon:\n      exon_reads: 20\n",
        "rna_against:\n  splice_score_floors:\n    spliceai_score: true\n",
        "overlap:\n  disease_lookup_off: maybe\n",
        "overlap:\n  date_rule:\n    mouse_model: rat\n",
        "labels:\n  counted_disease_types: [ILLNESS]\n",
        "labels:\n  human_pheno_match_min: .nan\n",
        "must_review:\n  repeat_expansion:\n    scores:\n      normal_range: 2\n",
        "- a\n- list\n",
    ],
)
def test_a_config_that_is_not_a_valid_set_of_defaults_is_refused(tmp_path, text):
    override = tmp_path / "config.yaml"
    override.write_text(text, encoding="utf-8")
    with pytest.raises(scoring.ConfigError):
        scoring.load_defaults(override)


# -------------------------------------------------- known answers: PLAN.md 7.1


@pytest.mark.parametrize(
    "base, line, tier, expected",
    [
        (0.50, "same_variant", "moderate", 0.81),
        (0.50, "observed_outlier", "strong", 0.95),
        (0.20, "observed_outlier", "strong", 0.82),
    ],
)
def test_the_hand_worked_examples_of_the_plan(base, line, tier, expected):
    """PLAN.md 7.1: 'For scale: a base of 0.50 becomes 0.81 with one moderate line and
    0.95 with one strong line; a base of 0.20 becomes 0.82 with one strong line.' One row
    at full value on one line, no other line contributing, rounded as the plan rounds."""
    result = kit.run([kit.base_row(score=base)], [kit.evidence_row("e1", line, value=1.0, tier=tier)])
    assert round(kit.gene_scores(result)[G1], 2) == expected


@pytest.mark.parametrize(
    "tiers, combined_odds, posterior",
    [
        (("strong", "moderate"), 81, 0.900),
        (("strong", "moderate", "moderate"), 350, 0.975),
    ],
)
def test_the_published_combinations_of_tavtigian_2018(tiers, combined_odds, posterior):
    """Tavtigian 2018 (https://doi.org/10.1038/gim.2017.210; PMC6336098, read 2026-12-06),
    Table 1, prior probability 0.10 and very strong odds 350: 'Likely Path (ii)', one
    moderate and one strong, has combined odds 81 and posterior 0.900; 'Path (ii)', two
    strong, has combined odds 350 and posterior 0.975. Here the strong item is the RNA line
    and the rest is line 1, where two moderate items are one strong (PLAN.md 7.2)."""
    rows = [kit.evidence_row("e1", "observed_outlier", value=1.0, tier=tiers[0])]
    rows += [kit.evidence_row(f"e{n}", "same_variant", value=1.0, tier=tier, sources=[kit.source(identifier=f"99999990{n}")]) for n, tier in enumerate(tiers[1:], start=2)]
    result = kit.run([kit.base_row(score=0.10)], rows)
    assert round(math.exp(delta(result))) == combined_odds
    assert round(kit.gene_scores(result)[G1], 3) == posterior


def test_the_formula_by_hand_on_the_example_case():
    """PLAN.md 7.1 and 7.2 applied by hand to the contract example rows, with the tier
    weights as fractions of ln 350 = 5.857933 (supporting 1/8, moderate 1/4, strong 1/2):

    FAKE3, base 0.0522: one family on line 3 (supporting x 0.5, counted because the base
    took no human data: contracts/README.md, 'An older report in a gene the base holds
    nothing human for'), RNA against (moderate x -0.5), expression (supporting x 0.4):
    0.5/8 - 0.5/4 + 0.4/8 = -0.0125 of ln 350 = -0.073224. logit(0.0522) = -2.899056, so
    the logit is -2.972280 and the score 0.04869.

    FAKE1, base 0.9131, RNA row not counted (its effect statistic has no default): line 1
    (1.0 + 0.8) x moderate, line 2 0.8 x moderate, line 3 zeroed, lines 4 and 5
    0.6 x moderate + 0.4 x supporting with the mouse model zeroed; the literature sum,
    0.85 of ln 350, is capped at strong, 1/2; expression 0.7 x supporting = 0.0875.
    0.5875 x 5.857933 = 3.441536; logit(0.9131) = 2.352089; logit 5.793625;
    exp(-5.793625) = 0.003047, score 1 / 1.003047 = 0.99696.

    FAKE2 has no counted row and keeps 0.4127. FAKE-CLONE.4 has a base of 0."""
    base, candidates, evidence, _ = kit.examples()
    result = kit.run(base, evidence, candidates=candidates)
    scores = {gene["gene_symbol"]: gene["score"] for gene in result["genes"]}
    assert scores["FAKE3"] == pytest.approx(0.04869, abs=5e-6)
    assert scores["FAKE1"] == pytest.approx(0.99696, abs=5e-6)
    assert scores["FAKE2"] == pytest.approx(0.4127, abs=1e-9)
    assert 0 <= scores["FAKE-CLONE.4"] < 1e-300
    assert [gene["gene_symbol"] for gene in result["genes"]] == ["FAKE1", "FAKE2", "FAKE3", "FAKE-CLONE.4"]
    assert [gene["rank"] for gene in result["genes"]] == [1, 2, 3, 4]


def test_the_example_case_with_its_rna_row_counted_reaches_the_total_cap():
    """As above with the example's synthetic effect statistic named by a config: FAKE1's
    RNA row (strong x 1.0) counts. 1/2 + 1/2 + 0.0875 of ln 350 is over the total cap of
    PLAN.md 7.1, ln 350: logit 2.352089 + 5.857933 = 8.210022, score 0.99973."""
    base, candidates, evidence, _ = kit.examples()
    config = scoring.load_defaults(kit.EXAMPLES / "demo_config.yaml")
    result = kit.run(base, evidence, candidates=candidates, config=config)
    fake1 = next(mode for mode in result["modes"] if mode["gene_symbol"] == "FAKE1")
    assert fake1["score"] == pytest.approx(0.99973, abs=5e-6)
    assert fake1["total_capped"] is True
    assert logit(fake1["score"]) - logit(fake1["base"]) == pytest.approx(LN["very_strong"])
    assert fake1["score_logit"] - fake1["base_logit"] == pytest.approx(LN["very_strong"])


def test_the_two_known_answers_of_the_contracts_readme_on_line_3():
    """contracts/README.md, 'An older report in a gene the base holds nothing human for':
    'FAKE3 has one family reported in 2019, a human score of 0 and no disease, and its row
    counts; FAKE1 has a report of 2019, a human score above 0 and a disease, and its row
    is zeroed.'"""
    base, candidates, evidence, _ = kit.examples()
    result = kit.run(base, evidence, candidates=candidates)
    by_id = {entry["evidence_id"]: entry for entry in result["trail"]}
    assert by_id["CASE001.literature-evidence.016"]["decision"] == "counted"
    assert by_id["CASE001.literature-evidence.005"]["decision"] == "zeroed"
    assert by_id["CASE001.literature-evidence.005"]["reason"] == "not_newer_than_release"


# ----------------------------------------------------------- caps: PLAN.md 7.2


def test_line_1_is_capped_at_moderate_for_one_item_and_strong_for_two():
    """PLAN.md 7.2, line 1: 'Moderate; strong with two independent lines (two reports, or
    a report plus functional data)'."""
    report = kit.evidence_row("e1", "same_variant", tier="very_strong")
    assert delta(kit.run([kit.base_row()], [report])) == pytest.approx(LN["moderate"])
    second = kit.evidence_row("e2", "same_variant", tier="very_strong", sources=[kit.source(identifier="999999902")])
    assert delta(kit.run([kit.base_row()], [report, second])) == pytest.approx(LN["strong"])
    assay = kit.evidence_row("e3", "same_variant", tier="very_strong", basis=["functional_assay_same_variant"])
    assert delta(kit.run([kit.base_row()], [report, assay])) == pytest.approx(LN["strong"])


def test_one_row_never_gives_more_than_one_item_may():
    """A second item at a tenth of full support adds its own term and does not unlock the
    first item's excess: each row is capped at the single-item cap."""
    report = kit.evidence_row("e1", "same_variant", tier="very_strong")
    weak = kit.evidence_row("e2", "same_variant", tier="supporting", value=0.1, sources=[kit.source(identifier="999999902")])
    assert delta(kit.run([kit.base_row()], [report, weak])) == pytest.approx(LN["moderate"] + 0.1 * LN["supporting"])


def test_line_1_against_is_capped_at_supporting():
    """PLAN.md 7.2, line 1, cap against: supporting. Only a functional assay can count
    against (contracts/README.md)."""
    assay = kit.evidence_row("e1", "same_variant", value=-1.0, tier="very_strong", basis=["functional_assay_same_variant"])
    assert delta(kit.run([kit.base_row()], [assay])) == pytest.approx(-LN["supporting"])


def test_line_3_is_supporting_with_one_family_and_moderate_with_two():
    """PLAN.md 7.2, line 3: 'Moderate with two unrelated families; supporting with one'."""
    first = kit.evidence_row("e1", "same_gene_other_patients", tier="strong")
    assert delta(kit.run([kit.base_row()], [first])) == pytest.approx(LN["supporting"])
    second = kit.evidence_row("e2", "same_gene_other_patients", tier="strong", sources=[kit.source(identifier="999999902")])
    two = delta(kit.run([kit.base_row()], [first, second]))
    assert two == pytest.approx(2 * LN["supporting"])
    assert two <= LN["moderate"] + TOL
    third = kit.evidence_row("e3", "same_gene_other_patients", tier="strong", sources=[kit.source(identifier="999999903")])
    assert delta(kit.run([kit.base_row()], [first, second, third])) == pytest.approx(LN["moderate"])


@pytest.mark.parametrize(
    "kinds, cap",
    [
        (["same_amino_acid_change"], "moderate"),
        (["same_residue_variant"], "moderate"),
        (["same_splice_site_variant"], "moderate"),
        (["variant_cluster"], "supporting"),
        (["same_domain_variant"], "supporting"),
        (["paralogue_equivalent_variant"], "supporting"),
        (["same_domain_variant", "same_residue_variant"], "moderate"),
    ],
)
def test_line_2_is_moderate_and_supporting_for_domain_cluster_and_paralogue(kinds, cap):
    """PLAN.md 7.2, line 2: 'Moderate; supporting for the same domain, cluster or
    paralogue-equivalent position'."""
    row = kit.evidence_row("e1", "similar_variants", tier="very_strong", basis=kinds + ["similar_variant_not_in_clinvar"])
    assert delta(kit.run([kit.base_row()], [row])) == pytest.approx(LN[cap])


def test_two_domain_level_rows_stay_at_supporting():
    rows = [
        kit.evidence_row(f"e{i}", "similar_variants", tier="strong", basis=["same_domain_variant", "similar_variant_not_in_clinvar"], sources=[kit.source(identifier=f"99999990{i}")])
        for i in (1, 2)
    ]
    assert delta(kit.run([kit.base_row()], rows)) == pytest.approx(LN["supporting"])


@pytest.mark.parametrize(
    "tags, cap",
    [(["rescue_experiment"], "moderate"), (["other_model_organism"], "moderate"), (["cell_model"], "supporting"), (["cell_model", "rescue_experiment"], "moderate"), (["mouse_model"], "moderate")],
)
def test_line_4_is_moderate_and_supporting_for_a_cell_model_only(tags, cap):
    """PLAN.md 7.2, line 4: 'Moderate; supporting for a partial match or a cell-level
    model only'. The source is newer than the data release, so a mouse model counts."""
    row = kit.evidence_row("e1", "model_organism", tier="very_strong", basis=tags)
    assert delta(kit.run([kit.base_row()], [row])) == pytest.approx(LN[cap])


def test_line_5_and_expression_are_capped_at_supporting():
    """PLAN.md 7.2: line 5, supporting; expression, cell-type match, supporting."""
    assert delta(one("gene_function", tier="strong")) == pytest.approx(LN["supporting"])
    assert delta(one("celltype_match", tier="strong")) == pytest.approx(LN["supporting"])


def test_lines_4_and_5_together_are_capped_at_moderate():
    """PLAN.md 7.2: 'Lines 4 and 5 together: moderate.'"""
    rows = [kit.evidence_row("e1", "model_organism", tier="strong"), kit.evidence_row("e2", "gene_function", tier="strong")]
    assert delta(kit.run([kit.base_row()], rows)) == pytest.approx(LN["moderate"])


def test_the_literature_modality_is_capped_at_strong():
    """PLAN.md 7.2: 'All five lines together: strong.'"""
    rows = [kit.evidence_row(f"e.{line}", line, tier="very_strong") for line in kit.LINES if line not in ("observed_outlier", "celltype_match")]
    rows.append(kit.evidence_row("e.second", "same_variant", tier="very_strong", sources=[kit.source(identifier="999999902")]))
    result = kit.run([kit.base_row()], rows)
    assert delta(result) == pytest.approx(LN["strong"])
    assert result["modes"][0]["d"]["literature"] == pytest.approx(LN["strong"])


def test_the_rna_line_is_strong_for_and_moderate_against():
    """PLAN.md 7.2, RNA: cap for strong; cap against moderate."""
    assert delta(one("observed_outlier", tier="very_strong")) == pytest.approx(LN["strong"])
    against = kit.evidence_row("e1", "observed_outlier", value=-1.0, tier="very_strong")
    result = kit.run([kit.base_row()], [against], candidates=kit.candidate_rows([kit.base_row()], {A: 0.9}))
    assert delta(result) == pytest.approx(-LN["moderate"])


def test_the_three_modalities_together_are_capped_at_ln_350():
    """PLAN.md 7.1: min(D_rna + D_literature + D_expression, ln 350)."""
    rows = [
        kit.evidence_row("e1", "same_variant", tier="strong"),
        kit.evidence_row("e2", "same_variant", tier="strong", sources=[kit.source(identifier="999999902")]),
        kit.evidence_row("e3", "observed_outlier", tier="strong"),
        kit.evidence_row("e4", "celltype_match", tier="supporting"),
    ]
    result = kit.run([kit.base_row()], rows)
    mode = result["modes"][0]
    assert mode["d"]["rna"] + mode["d"]["literature"] + mode["d"]["expression"] > LN["very_strong"]
    assert delta(result) == pytest.approx(LN["very_strong"])
    assert mode["total_capped"] is True


def test_value_scales_the_tier():
    """PLAN.md 7.1: ln(tier odds) x value."""
    assert delta(one("same_variant", tier="moderate", value=0.5)) == pytest.approx(0.5 * LN["moderate"])
    assert delta(one("same_variant", tier="supporting", value=0.25)) == pytest.approx(0.25 * LN["supporting"])


def test_the_gene_score_is_its_best_mode():
    """PLAN.md 7.1: 'the gene's score is its best mode'."""
    base = [kit.base_row(moi="AD", score=0.3, variants=(A,)), kit.base_row(moi="AR", score=0.4, variants=(A, B))]
    result = kit.run(base, [kit.evidence_row("e1", "gene_function", moi="AD")])
    scores = kit.mode_scores(result)
    assert scores[(G1, "AR")] == pytest.approx(0.4)
    assert scores[(G1, "AD")] > 0.4
    gene = result["genes"][0]
    assert (gene["best_moi"], gene["score"]) == ("AD", scores[(G1, "AD")])


# --------------------------------------- what the base already counts: PLAN.md 7.3


def test_a_similar_variant_that_clinvar_holds_is_zeroed():
    """PLAN.md 7.3: 'Line 2 counts only similar variants that ClinVar lacks.'"""
    row = kit.evidence_row("e1", "similar_variants", basis=["same_residue_variant", "similar_variant_in_clinvar"])
    result = kit.run([kit.base_row()], [row])
    assert delta(result) == 0
    assert kit.decisions(result)[("e1", "AD")] == "zeroed"


@pytest.mark.parametrize("criterion", ["PS1", "PM5", "PM1", "PM5_Supporting", "PS1_Moderate"])
def test_the_base_s_own_criteria_overrule_the_producer_s_status_tag(criterion):
    """contracts/README.md, walk-through: 'Zero a row, whatever its status tag, when the
    base holds PS1, PM5 or PM1 for one of the row's joined variants.'"""
    base = kit.base_row(variants=(A, B), acmg_evidence=[[criterion], []])
    on_a = kit.evidence_row("e1", "similar_variants", variants=[A])
    on_b = kit.evidence_row("e2", "similar_variants", variants=[B])
    result = kit.run([base], [on_a, on_b])
    assert kit.decisions(result) == {("e1", "AD"): "zeroed", ("e2", "AD"): "counted"}
    assert kit.reasons(result)["e1"] == {"base_holds_criterion"}


def test_other_criteria_of_the_base_do_not_zero_line_2():
    base = kit.base_row(acmg_evidence=[["PM2_Supporting", "PP3_Strong", "PP4", "PP5"]])
    assert kit.decisions(kit.run([base], [kit.evidence_row("e1", "similar_variants")]))[("e1", "AD")] == "counted"


KNOWN = {"human_pheno_score": 0.7, "disease_ids": ["OMIM:999999"], "disease_types": ["DISEASE"]}


@pytest.mark.parametrize(
    "published, expected",
    [
        ("2026-06-01", "counted"),
        ("2025-12-02", "counted"),
        ("2025-12-01", "zeroed"),
        ("2025-12", "zeroed"),
        ("2025", "zeroed"),
        ("2026", "counted"),
        ("2019-03", "zeroed"),
        (None, "zeroed"),
    ],
)
def test_line_3_counts_only_reports_newer_than_the_release(published, expected):
    """PLAN.md 7.3: 'a report or model published after the data release counts as new'.
    contracts/README.md: no date cannot show that a source is new, and a reduced date is
    compared by its first day. The release date of the test base is 2025-12-01."""
    row = kit.evidence_row("e1", "same_gene_other_patients", sources=[kit.source(published=published)])
    result = kit.run([kit.base_row(**KNOWN)], [row])
    assert kit.decisions(result)[("e1", "AD")] == expected


def test_the_earliest_of_several_sources_decides():
    """contracts/README.md: 'Of several sources for one item the earliest decides whether
    the base can already hold it.'"""
    sources = [kit.source(published="2026-06-01"), kit.source(identifier="999999902", published="2019")]
    row = kit.evidence_row("e1", "same_gene_other_patients", sources=sources)
    assert kit.decisions(kit.run([kit.base_row(**KNOWN)], [row]))[("e1", "AD")] == "zeroed"


@pytest.mark.parametrize(
    "base_fields, expected",
    [
        ({}, "counted"),
        ({"disease_ids": ["OMIM:999999"], "disease_types": ["DISEASE"]}, "zeroed"),
        ({"human_pheno_score": 0.2}, "zeroed"),
        ({"disease_ids": ["OMIM:999999"], "disease_types": ["DISEASE"], "hiphive_sources": []}, "zeroed"),
        ({"disease_ids": ["OMIM:999999"], "disease_types": ["DISEASE"], "hiphive_sources": ["mouse", "fish", "ppi"]}, "counted"),
    ],
)
def test_an_older_report_counts_where_the_base_took_no_human_data(base_fields, expected):
    """contracts/README.md, 'An older report in a gene the base holds nothing human for':
    zeroed only when the base took human data for the gene (a human score above 0, or a
    disease and a run that used the human source; an empty source list is all four)."""
    row = kit.evidence_row("e1", "same_gene_other_patients", sources=[kit.source(published="2019")])
    assert kit.decisions(kit.run([kit.base_row(**base_fields)], [row]))[("e1", "AD")] == expected


@pytest.mark.parametrize("sources_used", [[], ["human", "mouse", "fish", "ppi"]])
def test_with_disease_lookup_off_the_gene_is_not_looked_up(sources_used):
    """Gate item of BUILD_STATUS.md: with disease lookup off and a human score of 0 the
    gene is 'not looked up', never 'no disease' (contracts/README.md, 'Missing values').
    An older report cannot be shown to be new and is zeroed; the gene gets no label."""
    base = kit.base_row(disease_lookup=False, hiphive_sources=sources_used)
    row = kit.evidence_row("e1", "same_gene_other_patients", sources=[kit.source(published="2019")])
    result = kit.run([base], [row])
    assert kit.decisions(result)[("e1", "AD")] == "zeroed"
    assert kit.reasons(result)["e1"] == {"disease_not_looked_up"}
    assert result["genes"][0]["label"] is None
    newer = kit.evidence_row("e1", "same_gene_other_patients", sources=[kit.source(published="2026-06-01")])
    assert kit.decisions(kit.run([base], [newer]))[("e1", "AD")] == "counted"


def test_with_disease_lookup_off_a_run_without_the_human_source_holds_no_report():
    base = kit.base_row(disease_lookup=False, hiphive_sources=["mouse", "fish", "ppi"])
    row = kit.evidence_row("e1", "same_gene_other_patients", sources=[kit.source(published="2019")])
    assert kit.decisions(kit.run([base], [row]))[("e1", "AD")] == "counted"


def test_the_reading_of_disease_lookup_off_is_a_default(tmp_path):
    override = tmp_path / "config.yaml"
    override.write_text("overlap:\n  disease_lookup_off: no_disease\n", encoding="utf-8")
    row = kit.evidence_row("e1", "same_gene_other_patients", sources=[kit.source(published="2019")])
    result = kit.run([kit.base_row(disease_lookup=False)], [row], config=scoring.load_defaults(override))
    assert kit.decisions(result)[("e1", "AD")] == "counted"


@pytest.mark.parametrize(
    "tag, published, hiphive, expected",
    [
        ("mouse_model", "2019", ["human", "mouse", "fish", "ppi"], "zeroed"),
        ("mouse_model", "2019", [], "zeroed"),
        ("mouse_model", "2026-06-01", ["human", "mouse", "fish", "ppi"], "counted"),
        ("mouse_model", "2019", ["human", "fish", "ppi"], "counted"),
        ("zebrafish_model", "2019", ["human", "mouse", "fish", "ppi"], "zeroed"),
        ("zebrafish_model", "2019", ["human", "mouse", "ppi"], "counted"),
        ("zebrafish_model", None, [], "zeroed"),
        ("other_model_organism", "2019", [], "counted"),
        ("cell_model", "2019", [], "counted"),
        ("rescue_experiment", None, [], "counted"),
    ],
)
def test_line_4_counts_other_species_cell_models_rescues_and_new_models(tag, published, hiphive, expected):
    """PLAN.md 7.3: 'Line 4 counts only other species, cell models, rescue experiments, and
    models absent from the data release.' contracts/README.md, walk-through: a mouse or
    zebrafish row counts when every source is newer than the release, or when
    hiphive_sources names sources and that species is not among them."""
    row = kit.evidence_row("e1", "model_organism", basis=[tag], sources=[kit.source(published=published)])
    assert kit.decisions(kit.run([kit.base_row(hiphive_sources=hiphive)], [row]))[("e1", "AD")] == expected


@pytest.mark.parametrize(
    "tags, expected",
    [(["interactome_proximity"], "zeroed"), (["direct_function"], "counted"), (["direct_interaction"], "counted"), (["interactome_proximity", "direct_interaction"], "counted")],
)
def test_line_5_counts_only_direct_function_or_interaction(tags, expected):
    """PLAN.md 7.3: 'Line 5 counts only direct, experimentally shown function or
    interaction.' contracts/README.md: zero rows whose only tag is interactome_proximity."""
    row = kit.evidence_row("e1", "gene_function", basis=tags)
    assert kit.decisions(kit.run([kit.base_row()], [row]))[("e1", "AD")] == expected


def test_the_clinvar_label_is_shown_and_never_counted():
    """PLAN.md 7.3: 'Line 1 counts published patients and data, not the ClinVar label.'"""
    label = kit.evidence_row("e1", "same_variant", value=0, basis=["clinvar_assertion"], sources=[kit.source("clinvar", "999999901", "2024-05-01")])
    result = kit.run([kit.base_row()], [label])
    assert delta(result) == 0
    entry = result["trail"][0]
    assert (entry["decision"], entry["reason"]) == ("no_support", "clinvar_label_never_counted")


# -------------------------------------------- RNA rows: cut-offs the rows record


SPLICING, EXPRESSION, ALLELIC = "rna_splicing_outlier", "rna_expression_outlier", "rna_allelic_outlier"


def _call(tag: str = SPLICING, **entry) -> dict:
    """A positive RNA row resting on one call of the given kind; by default a splicing
    call at padj <= 0.05 and |deltaPsi| >= 0.3."""
    row = kit.evidence_row("e1", "observed_outlier", tier="strong", basis=[tag])
    row["call_cutoffs"][0].update(entry)
    return row


@pytest.mark.parametrize(
    "tag, entry, decision, reason",
    [
        (SPLICING, {}, "counted", "counted"),
        (SPLICING, {"p_statistic": "padj_gene", "p_at_most": 0.1}, "counted", "counted"),
        (SPLICING, {"p_at_most": 0.2}, "not_counted", "p_cutoff_above_ceiling"),
        (SPLICING, {"p_at_most": 0.99}, "not_counted", "p_cutoff_above_ceiling"),
        (SPLICING, {"p_statistic": "p_new"}, "not_counted", "no_default_for_statistic"),
        (SPLICING, {"effect_at_least": 0.05}, "not_counted", "effect_cutoff_below_floor"),
        (SPLICING, {"effect_at_least": None}, "not_counted", "effect_cutoff_missing"),
        (ALLELIC, {"effect_statistic": "altRatio", "effect_at_least": 0.8}, "counted", "counted"),
        (ALLELIC, {"effect_statistic": "altRatio", "effect_at_least": 0.6}, "not_counted", "effect_cutoff_below_floor"),
        (ALLELIC, {"effect_statistic": "altRatio", "effect_at_least": None}, "not_counted", "effect_cutoff_missing"),
        (EXPRESSION, {"effect_statistic": "zScore", "effect_at_least": None}, "counted", "counted"),
        (EXPRESSION, {"effect_statistic": "zScore", "effect_at_least": 0.01}, "counted", "counted"),
        (EXPRESSION, {"effect_statistic": "l2fc", "effect_at_least": None}, "counted", "counted"),
        (SPLICING, {"effect_statistic": "synthetic change in splicing ratio"}, "not_counted", "no_default_for_statistic"),
        (SPLICING, {"effect_statistic": "deltapsi"}, "not_counted", "no_default_for_statistic"),
        (SPLICING, {"effect_statistic": None, "effect_at_least": None}, "not_counted", "effect_statistic_missing"),
        # A statistic counts for the kind of call it belongs to and for no other (final
        # review, item 3, case B): the exemption of an expression statistic from an effect
        # cut-off must not let a splicing or allelic call through without one.
        (SPLICING, {"effect_statistic": "zScore", "effect_at_least": None}, "not_counted", "no_default_for_statistic"),
        (SPLICING, {"effect_statistic": "zScore", "effect_at_least": 3.0}, "not_counted", "no_default_for_statistic"),
        (SPLICING, {"effect_statistic": "l2fc", "effect_at_least": None}, "not_counted", "no_default_for_statistic"),
        (ALLELIC, {"effect_statistic": "zScore", "effect_at_least": None}, "not_counted", "no_default_for_statistic"),
        (SPLICING, {"effect_statistic": "altRatio", "effect_at_least": 0.8}, "not_counted", "no_default_for_statistic"),
        (ALLELIC, {"effect_statistic": "deltaPsi", "effect_at_least": 0.3}, "not_counted", "no_default_for_statistic"),
        (EXPRESSION, {"effect_statistic": "deltaPsi", "effect_at_least": 0.3}, "not_counted", "no_default_for_statistic"),
        # The ceiling is that of the kind of call (re-check of 6 December 2026, finding 7):
        # an expression call at padj 0.1, with no effect cut-off required, counted up to
        # strong under a ceiling shared with splicing calls.
        (SPLICING, {"p_at_most": 0.1}, "counted", "counted"),
        (EXPRESSION, {"effect_statistic": "zScore", "effect_at_least": None, "p_at_most": 0.05}, "counted", "counted"),
        (EXPRESSION, {"effect_statistic": "zScore", "effect_at_least": None, "p_at_most": 0.1}, "not_counted", "p_cutoff_above_ceiling"),
        (EXPRESSION, {"effect_statistic": "zScore", "effect_at_least": None, "p_at_most": 0.06}, "not_counted", "p_cutoff_above_ceiling"),
        (ALLELIC, {"effect_statistic": "altRatio", "effect_at_least": 0.8, "p_at_most": 0.05}, "counted", "counted"),
        (ALLELIC, {"effect_statistic": "altRatio", "effect_at_least": 0.8, "p_at_most": 0.1}, "not_counted", "p_cutoff_above_ceiling"),
        # padj_gene is FRASER's gene-level test: a p statistic of splicing calls only.
        (EXPRESSION, {"effect_statistic": "zScore", "effect_at_least": None, "p_statistic": "padj_gene"}, "not_counted", "no_default_for_statistic"),
        (ALLELIC, {"effect_statistic": "altRatio", "effect_at_least": 0.8, "p_statistic": "padj_gene"}, "not_counted", "no_default_for_statistic"),
    ],
)
def test_a_positive_rna_row_is_held_to_the_integrator_s_ceiling_and_floor(tag, entry, decision, reason):
    """contracts/README.md, 'The cut-offs a positive RNA row records' and 'A statistic
    skill 10 has no default for': a row above the ceiling or below the floor, or on a
    statistic the defaults do not name for that kind of call, is reported and not counted.
    The statistics of each kind are those of 'effect_metric' in the README's table of
    outliers.tsv: OUTRIDER zScore or l2fc (expression), FRASER deltaPsi (splicing), MAE
    altRatio (allelic)."""
    result = kit.run([kit.base_row()], [_call(tag, **entry)])
    trail = result["trail"][0]
    assert (trail["decision"], trail["reason"]) == (decision, reason)
    assert (delta(result) > 0) == (decision == "counted")


def test_the_floors_are_keyed_by_the_kind_of_call_and_by_the_scope_of_the_statistic():
    """The names in the defaults are those of the contract: the call tags of the evidence
    row schema, the read-support scopes of its read_support entries, and the columns
    outliers.tsv takes its statistics from (contracts/README.md, table of outliers.tsv:
    'OUTRIDER zScore or l2fc, FRASER deltaPsi, MAE log2FC or altRatio'; 'gene_split_reads
    is the gene-level statistic'; contracts/schemas/outliers.schema.json marks
    gene_split_reads with x-read-support 'gene' and junction_counts and
    junction_total_counts with 'junction', read 2026-12-06)."""
    call, against = DEFAULTS["rna_call"], DEFAULTS["rna_against"]
    assert sorted(call["effect_floors"]) == sorted(scoring.CALL_TAGS) == sorted(call["effect_cutoff_not_required"]) == sorted(call["p_ceilings"])
    assert sorted(call["effect_floors"][SPLICING]) == ["deltaPsi"] and sorted(call["effect_floors"][ALLELIC]) == ["altRatio"]
    assert call["effect_floors"][EXPRESSION] == {}
    assert call["effect_cutoff_not_required"] == {EXPRESSION: ["zScore", "l2fc"], SPLICING: [], ALLELIC: []}
    assert sorted(against["read_support_floors"]) == sorted(scoring.READ_SCOPES) == ["gene", "junction"]
    assert sorted(against["read_support_floors"]["gene"]) == ["gene_split_reads"]
    assert sorted(against["read_support_floors"]["junction"]) == ["junction_counts", "junction_total_counts"]


def test_the_p_value_ceilings_are_the_pipeline_s_defaults_for_each_kind_of_call():
    """Known answer from outside the repository: the parameter schema of nf-core/drop 1.0.0
    (nextflow_schema.json of the release, read on this machine 2026-12-06) gives the
    defaults ae_padj_cutoff 0.05 (expression), as_padj_cutoff 0.1 (splicing) and
    mae_padj_cutoff 0.05 (allelic). contracts/README.md, 'The cut-offs a positive RNA row
    records': the ceilings are 'keyed by the kind of call (tag) and the statistic named in
    p_statistic'. padj_gene is 'FRASER pValueGene, padjustGene' in the README's table of
    outliers.tsv, so only splicing calls have a ceiling on it."""
    ceilings = DEFAULTS["rna_call"]["p_ceilings"]
    assert ceilings == {SPLICING: {"padj": 0.1, "padj_gene": 0.1}, EXPRESSION: {"padj": 0.05}, ALLELIC: {"padj": 0.05}}
    source = DEFAULTS["sources"]["rna_call.p_ceilings"]
    assert source.startswith("project prior") and all(name in source for name in ("as_padj_cutoff", "ae_padj_cutoff", "mae_padj_cutoff"))


def test_a_ceiling_can_be_changed_for_one_kind_of_call_only(tmp_path):
    override = tmp_path / "config.yaml"
    override.write_text("rna_call:\n  p_ceilings:\n    rna_expression_outlier:\n      padj: 0.1\nsources:\n  rna_call.p_ceilings: test\n", encoding="utf-8")
    config = scoring.load_defaults(override)
    assert config["rna_call"]["p_ceilings"][SPLICING] == {"padj": 0.1, "padj_gene": 0.1} and config["rna_call"]["p_ceilings"][ALLELIC] == {"padj": 0.05}
    row = _call(EXPRESSION, effect_statistic="zScore", effect_at_least=None, p_at_most=0.1)
    assert kit.decisions(kit.run([kit.base_row()], [row], config=config))[("e1", "AD")] == "counted"
    row = _call(ALLELIC, effect_statistic="altRatio", effect_at_least=0.8, p_at_most=0.1)
    assert kit.decisions(kit.run([kit.base_row()], [row], config=config))[("e1", "AD")] == "not_counted"


def test_an_exemption_from_an_effect_cut_off_can_be_given_to_one_kind_of_call_only(tmp_path):
    """A user who wants splicing calls on a new statistic counted names it for that kind."""
    override = tmp_path / "config.yaml"
    override.write_text("rna_call:\n  effect_cutoff_not_required:\n    rna_splicing_outlier: [zScore]\n", encoding="utf-8")
    config = scoring.load_defaults(override)
    row = _call(SPLICING, effect_statistic="zScore", effect_at_least=None)
    assert kit.decisions(kit.run([kit.base_row()], [row], config=config))[("e1", "AD")] == "counted"
    row = _call(ALLELIC, effect_statistic="zScore", effect_at_least=None)
    assert kit.decisions(kit.run([kit.base_row()], [row], config=config))[("e1", "AD")] == "not_counted"


def test_an_entry_without_an_effect_statistic_counts_only_under_a_named_exemption(tmp_path):
    """Gate item of BUILD_STATUS.md, 'handle a null effect_statistic'. contracts/README.md:
    the entry is below every floor 'unless skill 10's gate decides an exemption keyed on
    what the entry does name, its tag and p_statistic'. The default grants none."""
    row = _call(effect_statistic=None, effect_at_least=None)
    assert DEFAULTS["rna_call"]["effect_statistic_not_required"] == []
    override = tmp_path / "config.yaml"
    override.write_text("rna_call:\n  effect_statistic_not_required:\n    - {tag: rna_splicing_outlier, p_statistic: padj}\n", encoding="utf-8")
    assert kit.decisions(kit.run([kit.base_row()], [row], config=scoring.load_defaults(override)))[("e1", "AD")] == "counted"
    override.write_text("rna_call:\n  effect_statistic_not_required:\n    - {tag: rna_expression_outlier, p_statistic: padj}\n", encoding="utf-8")
    assert kit.decisions(kit.run([kit.base_row()], [row], config=scoring.load_defaults(override)))[("e1", "AD")] == "not_counted"


def test_every_entry_of_a_row_with_two_calls_must_pass():
    row = kit.evidence_row("e1", "observed_outlier", tier="strong", basis=["rna_splicing_outlier", "rna_expression_outlier"], sources=[kit.outlier_source("L1"), kit.outlier_source("L2")])
    assert [entry["tag"] for entry in row["call_cutoffs"]] == [SPLICING, EXPRESSION]
    row["call_cutoffs"][1].update(effect_statistic="zScore", effect_at_least=None)
    assert kit.decisions(kit.run([kit.base_row()], [row]))[("e1", "AD")] == "counted"
    row["call_cutoffs"][1]["p_at_most"] = 0.5
    assert kit.decisions(kit.run([kit.base_row()], [row]))[("e1", "AD")] == "not_counted"


def _against(spliceai: float | None = 0.9, **over) -> tuple[list[dict], list[dict], list[dict]]:
    base = [kit.base_row()]
    row = kit.evidence_row("e1", "observed_outlier", value=-0.5, tier="moderate")
    row.update(over)
    return base, [row], kit.candidate_rows(base, {A: spliceai} if spliceai is not None else None)


@pytest.mark.parametrize(
    "spliceai, over, decision, reason",
    [
        (0.9, {}, "counted", "counted"),
        (0.5, {}, "counted", "counted"),
        (0.4, {}, "not_counted", "splice_prediction_not_confirmed"),
        (None, {}, "not_counted", "splice_prediction_not_confirmed"),
        (0.9, {"splice_cutoff": {"score_name": "spliceai_score", "cutoff": 0.1}}, "not_counted", "splice_cutoff_below_floor"),
        (0.9, {"splice_cutoff": {"score_name": "spliceai_score", "cutoff": 0.2}}, "counted", "counted"),
        (0.9, {"splice_cutoff": {"score_name": "other_score", "cutoff": 0.5}}, "not_counted", "no_default_for_statistic"),
        (0.9, {"read_support": [{"statistic": "gene_split_reads", "scope": "gene", "cutoff": 5}]}, "not_counted", "read_support_below_floor"),
        (0.9, {"read_support": [{"statistic": "gene_split_reads", "scope": "gene", "cutoff": 20}]}, "counted", "counted"),
        (0.9, {"read_support": [{"statistic": "gene_reads_new", "scope": "gene", "cutoff": 500}]}, "not_counted", "no_default_for_statistic"),
        (0.9, {"read_support": [{"statistic": "gene_split_reads", "scope": "gene", "cutoff": 100}, {"statistic": "junction_total_counts", "scope": "junction", "cutoff": 0.5}]}, "not_counted", "read_support_below_floor"),
        (0.9, {"read_support": [{"statistic": "gene_split_reads", "scope": "gene", "cutoff": 100}, {"statistic": "junction_total_counts", "scope": "junction", "cutoff": 20}]}, "counted", "counted"),
        # A floor belongs to a statistic at its scope (final review, item 3, case A). A
        # junction count called gene-level meets no gene-level floor, and a row whose
        # entries are all at junction level does not show that the gene is covered
        # (contracts/README.md, 'Well covered': 'At least one entry is at gene level').
        (0.9, {"read_support": [{"statistic": "junction_counts", "scope": "gene", "cutoff": 1}]}, "not_counted", "no_default_for_statistic"),
        (0.9, {"read_support": [{"statistic": "junction_total_counts", "scope": "gene", "cutoff": 500}]}, "not_counted", "no_default_for_statistic"),
        (0.9, {"read_support": [{"statistic": "gene_split_reads", "scope": "gene", "cutoff": 100}, {"statistic": "gene_split_reads", "scope": "junction", "cutoff": 100}]}, "not_counted", "no_default_for_statistic"),
    ],
)
def test_a_row_of_rna_evidence_against_is_held_to_the_integrator_s_floors(spliceai, over, decision, reason):
    """contracts/README.md, 'The cut-offs a row of evidence against records': skill 10
    checks splice_cutoff against candidates.tsv again and applies its own floor to each
    cut-off in read_support and to splice_cutoff. 'A row below a floor is reported and not
    counted against the gene.' The splice floor is PLAN.md 5.2's 0.2."""
    base, rows, candidates = _against(spliceai, **over)
    result = kit.run(base, rows, candidates=candidates)
    trail = result["trail"][0]
    assert (trail["decision"], trail["reason"]) == (decision, reason)
    assert (delta(result) < 0) == (decision == "counted")


@pytest.mark.parametrize(
    "entries",
    [
        [{"statistic": "junction_counts", "scope": "junction", "cutoff": 20}],
        [{"statistic": "junction_counts", "scope": "junction", "cutoff": 20}, {"statistic": "junction_total_counts", "scope": "junction", "cutoff": 50}],
        [{"statistic": "gene_split_reads", "scope": "junction", "cutoff": 100}],
        [],
    ],
)
def test_a_row_against_without_a_gene_level_entry_never_counts(entries):
    """contracts/README.md, 'Well covered': 'At least one entry is at gene level ... Entries
    on the junction columns may be added and never suffice.' The contract refuses such a
    row, and the integrator's own check says the same of a row that reached it."""
    base, rows, candidates = _against(0.9, read_support=entries)
    with pytest.raises(scoring.IntegrationRefused):
        kit.run(base, rows, candidates=candidates)
    reasons = [reason for reason, _ in scoring.row_problems(rows[0], candidates, DEFAULTS)]
    assert "read_support_not_gene_level" in reasons


@pytest.mark.parametrize(
    "line, over, cap",
    [
        ("observed_outlier", {"value": -1.0, "tier": "very_strong"}, -LN["moderate"]),
        ("observed_outlier", {"value": -0.5, "tier": "moderate"}, -LN["moderate"]),
        ("same_variant", {"value": -1.0, "tier": "strong", "basis": ["functional_assay_same_variant"]}, -LN["supporting"]),
        ("observed_outlier", {"value": 1.0, "tier": "very_strong"}, LN["strong"]),
        ("same_variant", {"value": 1.0, "tier": "very_strong"}, LN["moderate"]),
    ],
)
def test_the_row_cap_in_the_trail_is_the_cap_that_applied_to_the_row(line, over, cap):
    """Final review, item 5. A row against is capped by the line's cap against (PLAN.md
    7.2: RNA 'Moderate' against, functional evidence against the same variant
    'supporting'), not by the cap for. The contract refuses a negative value on a line
    that takes no evidence against."""
    base = [kit.base_row()]
    result = kit.run(base, [kit.evidence_row("e1", line, **over)], candidates=kit.candidate_rows(base, {A: 0.9}))
    entry = result["trail"][0]
    assert entry["decision"] == "counted"
    assert entry["row_cap"] == pytest.approx(cap, abs=TOL)
    uncapped = LN[over["tier"]] * over["value"]
    assert entry["term_uncapped"] == pytest.approx(uncapped)
    assert entry["term"] == pytest.approx(max(uncapped, cap) if over["value"] < 0 else min(uncapped, cap), abs=TOL)


# ------------------------------ RNA rows for and against that cite one outlier table
#
# A row against is supported only when the table it cites 'holds no called outlier of the
# proband in that gene' (contracts/README.md, 'What skill 9 writes', row 'Negative'; the
# guard is _outliers_support of the contract reader). A row for cites a called outlier of
# the gene. So a row for and a row against of one gene that cite the same table cannot
# both be valid. Choice of this skill (final review, item 4): the row against is not
# counted, both rows are marked in the trail, and the run warns. The two are never netted.


def _pair(positive: dict | None = None, negative: dict | None = None, *, base: list[dict] | None = None) -> dict:
    base = [kit.base_row()] if base is None else base
    positive = kit.evidence_row("e1", "observed_outlier", tier="strong", value=0.5) if positive is None else positive
    negative = kit.evidence_row("e2", "observed_outlier", tier="moderate", value=-1.0, sources=[kit.outlier_source("synthetic outlier line 2"), kit.candidates_source()]) if negative is None else negative
    return kit.run(base, [positive, negative], candidates=kit.candidate_rows(base, {A: 0.9, B: 0.9}))


def _by_id(result: dict) -> dict[str, dict]:
    return {entry["evidence_id"]: entry for entry in result["trail"]}


def test_rna_rows_for_and_against_on_one_table_are_not_netted():
    result = _pair()
    trail = _by_id(result)
    assert (trail["e2"]["decision"], trail["e2"]["reason"]) == ("not_counted", "rna_call_in_same_table")
    assert trail["e1"]["decision"] == "counted"
    assert trail["e2"]["conflicts_with"] == ["e1"] and trail["e1"]["conflicts_with"] == ["e2"]
    assert "e2" in trail["e1"]["detail"] and "e1" in trail["e2"]["detail"]
    # The row for alone: half of strong. Netted, it would be 0.5 x strong - moderate = 0.
    assert delta(result) == pytest.approx(0.5 * LN["strong"])
    warning = [message for message in result["warnings"] if "e1" in message and "e2" in message]
    assert len(warning) == 1 and "same outlier table" in warning[0] and "FAKE1" in warning[0]
    assert result["summary"]["rna_rows_in_conflict"] == 2


def test_rows_for_and_against_on_two_tables_are_both_counted():
    """Two tables, two runs: nothing ties the rows, and PLAN.md 7.2 sums the line."""
    negative = kit.evidence_row("e2", "observed_outlier", tier="moderate", value=-1.0)
    assert negative["sources"][0]["sha256"] != kit.HEX
    result = _pair(negative=negative)
    trail = _by_id(result)
    assert (trail["e1"]["decision"], trail["e2"]["decision"]) == ("counted", "counted")
    assert trail["e1"]["conflicts_with"] == [] == trail["e2"]["conflicts_with"]
    assert delta(result) == pytest.approx(0.5 * LN["strong"] - LN["moderate"])
    assert result["summary"]["rna_rows_in_conflict"] == 0 and result["warnings"] == []


def test_one_table_under_two_file_names_is_still_one_table():
    """The checksum says which table a row cites, not the name the producer gave the file."""
    negative = kit.evidence_row("e2", "observed_outlier", tier="moderate", value=-1.0, sources=[kit.outlier_source("synthetic outlier line 2", identifier="copy_of_outliers.tsv"), kit.candidates_source()])
    trail = _by_id(_pair(negative=negative))
    assert (trail["e2"]["decision"], trail["e2"]["reason"]) == ("not_counted", "rna_call_in_same_table")


def test_the_conflict_is_of_the_gene_whatever_the_mode_or_the_variant():
    """The contract's guard is on the gene: a called outlier fitting variant B, written for
    the AR mode, contradicts a row against variant A written for the AD mode."""
    base = _compound()
    positive = kit.evidence_row("e1", "observed_outlier", tier="strong", value=0.5, moi="AR", variants=[B])
    negative = kit.evidence_row("e2", "observed_outlier", tier="moderate", value=-1.0, moi="AD", variants=[A], sources=[kit.outlier_source("synthetic outlier line 2"), kit.candidates_source()])
    result = _pair(positive, negative, base=base)
    assert {entry["decision"] for entry in result["trail"] if entry["evidence_id"] == "e2"} == {"not_counted"}
    assert delta(result, moi="AD") == 0 and delta(result, moi="AR") == pytest.approx(0.5 * LN["strong"])


def test_rows_of_two_genes_on_one_table_do_not_conflict():
    base = [kit.base_row(), kit.base_row(gene=2)]
    negative = kit.evidence_row("e2", "observed_outlier", gene=2, tier="moderate", value=-1.0, sources=[kit.outlier_source("synthetic outlier line 2"), kit.candidates_source()])
    result = _pair(negative=negative, base=base)
    assert {entry["evidence_id"]: entry["decision"] for entry in result["trail"]} == {"e1": "counted", "e2": "counted"}
    assert result["summary"]["rna_rows_in_conflict"] == 0


def test_a_call_that_is_not_counted_still_stands_against_the_row_against():
    """A call made at a cut-off above the integrator's ceiling is not counted for the gene,
    but the table still holds a called outlier of it, which is all the contract asks."""
    positive = _call(p_at_most=0.5)
    trail = _by_id(_pair(positive=positive))
    assert (trail["e1"]["decision"], trail["e1"]["reason"]) == ("not_counted", "p_cutoff_above_ceiling")
    assert (trail["e2"]["decision"], trail["e2"]["reason"]) == ("not_counted", "rna_call_in_same_table")


def test_a_row_against_that_fails_a_check_of_its_own_keeps_that_reason_and_the_mark():
    negative = kit.evidence_row("e2", "observed_outlier", tier="moderate", value=-1.0, sources=[kit.outlier_source("synthetic outlier line 2"), kit.candidates_source()], splice_cutoff={"score_name": "spliceai_score", "cutoff": 0.1})
    trail = _by_id(_pair(negative=negative))
    assert (trail["e2"]["decision"], trail["e2"]["reason"]) == ("not_counted", "splice_cutoff_below_floor")
    assert trail["e2"]["conflicts_with"] == ["e1"] and "same outlier table" in trail["e2"]["detail"]


@pytest.mark.parametrize("other", [{"value": 0, "tier": None}, {"assessable": False}])
def test_a_row_that_says_nothing_conflicts_with_nothing(other):
    """Only a row for (a called outlier) and a row against (nothing called) contradict each
    other. A row with value 0, or one that is not assessable, makes neither claim."""
    silent = kit.evidence_row("e1", "observed_outlier", value=0, sources=[kit.outlier_source()]) if "value" in other else kit.not_assessable_row("e1", "observed_outlier", sources=[kit.outlier_source()])
    trail = _by_id(_pair(positive=silent))
    assert trail["e2"]["decision"] == "counted" and trail["e2"]["conflicts_with"] == []


# ----------------------------------------- RNA rows: one observation, several rows
#
# Rule (coordinator's decision of 6 December 2026, which replaces the closure sets and the
# 'same value and tier' check of contracts/README.md, 'One observation, several rows'):
# on each base row and for each sign, the RNA rows that count are the heaviest set of rows
# in which no two cite the same line of the outlier table. The weight of a row is what it
# would add on its own: tier weight x |value|, capped at what one row may give. Rows left
# out have the decision 'covered' (final review, item 5: a row that adds nothing is not
# 'counted'), the reason same_observation_counted_once, and name the rows that cover the
# lines they share. Nothing is refused.


def _compound() -> list[dict]:
    return [kit.base_row(moi="AR", variants=(A, B)), kit.base_row(moi="AD", variants=(A,), score=0.3)]


def _rna(name: str, lines: list[str] | None = None, *, variant: str = A, tier: str = "supporting", value: float = 1.0, table: dict | None = None) -> dict:
    """One RNA row of the AR mode citing the named lines of an outlier table. A row against
    cites the second table unless ``table`` says otherwise: on the table of a row for it
    would not be valid, and is not counted."""
    table = (kit.OTHER_TABLE if value < 0 else {}) if table is None else table
    sources = None if lines is None else [kit.outlier_source(line, **table) for line in lines] + ([kit.candidates_source()] if value < 0 else [])
    return kit.evidence_row(name, "observed_outlier", moi="AR", variants=[variant], tier=tier, value=value, sources=sources)


def _on_ar(result: dict) -> dict[str, dict]:
    return {entry["evidence_id"]: entry for entry in result["trail"] if entry["base_moi"] == "AR"}


def test_one_observation_written_per_variant_is_counted_once():
    """contracts/README.md, 'One observation, several rows': counted RNA rows that share a
    cited line of the outlier table are one observation, counted once per base row."""
    first = _rna("e1", variant=A, tier="moderate", value=0.5)
    second = _rna("e2", variant=B, tier="moderate", value=0.5)
    alone = kit.run(_compound(), [first])
    both = kit.run(_compound(), [first, second])
    assert delta(alone, moi="AR") == pytest.approx(0.5 * LN["moderate"])
    assert delta(both, moi="AR") == pytest.approx(0.5 * LN["moderate"])
    assert _on_ar(both)["e1"]["covered_by"] == []
    assert _on_ar(both)["e2"]["covered_by"] == ["e1"]


def test_one_observation_of_evidence_against_is_counted_once():
    base = _compound()
    candidates = kit.candidate_rows(base, {A: 0.9, B: 0.9})
    first = _rna("e1", variant=A, tier="moderate", value=-0.5)
    second = _rna("e2", variant=B, tier="moderate", value=-0.5)
    alone = kit.run(base, [first], candidates=candidates)
    both = kit.run(base, [first, second], candidates=candidates)
    assert delta(both, moi="AR") == pytest.approx(delta(alone, moi="AR")) == pytest.approx(-0.5 * LN["moderate"])


@pytest.mark.parametrize(
    "change, heavier, term",
    [
        ({"value": 1.0}, "e2", 1.0 * LN["moderate"]),
        ({"tier": "strong"}, "e2", 0.5 * LN["strong"]),
        ({"tier": "supporting"}, "e1", 0.5 * LN["moderate"]),
        ({"value": 0.25}, "e1", 0.5 * LN["moderate"]),
        ({"sources": [kit.outlier_source(), kit.outlier_source("synthetic outlier line 2")]}, "e1", 0.5 * LN["moderate"]),
    ],
)
def test_of_two_rows_that_share_a_line_the_heavier_is_counted(change, heavier, term):
    """Two rows that cite one line cannot both count. The heavier one does; of two equal
    rows, the one with the smallest evidence_id. The other is 'covered', adds nothing
    and names the row that covers the line. Rows graded differently are not refused."""
    first = _rna("e1", variant=A, tier="moderate", value=0.5)
    second = _rna("e2", variant=B, tier="moderate", value=0.5)
    second.update(copy.deepcopy(change))
    result = kit.run(_compound(), [first, second])
    assert delta(result, moi="AR") == pytest.approx(term)
    on_ar = _on_ar(result)
    other = "e1" if heavier == "e2" else "e2"
    assert (on_ar[heavier]["decision"], on_ar[heavier]["reason"]) == ("counted", "counted")
    assert on_ar[heavier]["term"] == pytest.approx(term)
    assert (on_ar[other]["decision"], on_ar[other]["reason"], on_ar[other]["term"]) == ("covered", "same_observation_counted_once", 0)
    mode = next(mode for mode in result["modes"] if mode["moi"] == "AR")
    assert (mode["decisions"]["counted"], mode["decisions"]["covered"], mode["lines"]["observed_outlier"]["n_counted"]) == (1, 1, 1)
    assert result["summary"]["evidence_rows_by_outcome"]["counted"] + result["summary"]["evidence_rows_by_outcome"]["covered"] == 2
    assert on_ar[other]["covered_by"] == [heavier]
    assert heavier in on_ar[other]["detail"]


def test_rows_of_equal_weight_are_told_apart_by_their_identifier():
    """Ties are broken deterministically: the row with the smallest evidence_id carries
    the term, whatever the order of the file."""
    rows = [_rna(name, variant=variant, tier="moderate", value=0.5) for name, variant in (("e2", A), ("e1", B), ("e3", A))]
    for order in (rows, rows[::-1]):
        result = kit.run(_compound(), order)
        terms = {name: entry["term"] for name, entry in _on_ar(result).items()}
        assert terms == {"e1": pytest.approx(0.5 * LN["moderate"]), "e2": 0, "e3": 0}


def test_only_rows_counted_on_the_base_row_compete_for_a_line():
    """A heavier row that fails its own check, or that does not join the base row, takes
    nothing from a row that shares its line."""
    first = _rna("e1", variant=B, tier="moderate", value=0.5)
    failing = _rna("e2", variant=A, tier="strong", value=1.0)
    failing["call_cutoffs"][0]["p_at_most"] = 0.5
    result = kit.run(_compound(), [first, failing])
    assert delta(result, moi="AR") == pytest.approx(0.5 * LN["moderate"])
    assert kit.decisions(result)[("e2", "AR")] == "not_counted"
    # e2 is about variant A; a base row that holds only B and C never sees it.
    base = [kit.base_row(moi="AR", variants=(B, C))]
    heavier = _rna("e2", variant=A, tier="strong", value=1.0)
    alone = kit.run(base, [first])
    both = kit.run(base, [first, heavier])
    assert delta(both, moi="AR") == pytest.approx(delta(alone, moi="AR")) == pytest.approx(0.5 * LN["moderate"])
    assert kit.decisions(both)[("e2", None)] == "not_joined"


def test_a_heavier_row_of_evidence_against_is_the_one_counted():
    base = _compound()
    candidates = kit.candidate_rows(base, {A: 0.9, B: 0.9})
    first = _rna("e1", variant=A, tier="moderate", value=-0.25)
    second = _rna("e2", variant=B, tier="moderate", value=-0.75)
    result = kit.run(base, [first, second], candidates=candidates)
    assert delta(result, moi="AR") == pytest.approx(-0.75 * LN["moderate"])
    assert kit.reasons(result)["e1"] == {"same_observation_counted_once"}


def test_a_row_for_and_a_row_against_on_one_line_are_both_counted():
    """The two signs are packed apart and their contributions summed: a line cited by a
    row for and by a row against takes nothing from either, and no set is refused."""
    base = _compound()
    candidates = kit.candidate_rows(base, {A: 0.9, B: 0.9})
    positive = _rna("e1", variant=A, tier="moderate", value=1.0)
    negative = _rna("e2", variant=B, tier="moderate", value=-0.5)
    apart = _rna("e3", ["synthetic outlier line 3"], variant=A, tier="supporting", value=1.0)
    result = kit.run(base, [positive, negative, apart], candidates=candidates)
    assert delta(result, moi="AR") == pytest.approx(LN["moderate"] - 0.5 * LN["moderate"] + LN["supporting"])
    assert {name: (entry["decision"], entry["reason"]) for name, entry in _on_ar(result).items()} == {name: ("counted", "counted") for name in ("e1", "e2", "e3")}
    assert "rna_sets" not in result and "rna_observation_sets_refused" not in result["summary"]


def test_a_chain_of_shared_lines_counts_the_heaviest_rows_that_share_no_line():
    """e1 cites L1, e2 cites L1 and L2, e3 cites L2. The two outer rows share no line and
    count together; the middle row counts alone when it outweighs them. With equal weights
    the larger set is kept. The row or rows left out name what covers their lines."""

    def run(middle: tuple[str, float]) -> dict:
        rows = [_rna("e1", ["L1"], tier="moderate", value=0.5), _rna("e2", ["L1", "L2"], tier=middle[0], value=middle[1]), _rna("e3", ["L2"], variant=B, tier="moderate", value=0.5)]
        return kit.run(_compound(), rows)

    outer = run(("moderate", 0.5))
    assert delta(outer, moi="AR") == pytest.approx(LN["moderate"])
    assert _on_ar(outer)["e2"]["covered_by"] == ["e1", "e3"]
    assert "e1" in _on_ar(outer)["e2"]["detail"] and "e3" in _on_ar(outer)["e2"]["detail"]
    tie = run(("strong", 0.5))
    assert delta(tie, moi="AR") == pytest.approx(LN["moderate"])
    assert _on_ar(tie)["e2"]["reason"] == "same_observation_counted_once"
    inner = run(("strong", 1.0))
    assert delta(inner, moi="AR") == pytest.approx(LN["strong"])
    assert (_on_ar(inner)["e1"]["covered_by"], _on_ar(inner)["e3"]["covered_by"]) == (["e2"], ["e2"])


@pytest.mark.parametrize("tier, expected", [("supporting", 2.0), ("moderate", 2.0), ("strong", 4.0)])
def test_a_row_that_cites_the_lines_of_two_observations_never_lowers_them(tier, expected):
    """The case that was a limit of the closure sets: two rows on two lines are two
    observations and add up; a third row that cites both lines can replace them only when
    it weighs more. Expected values in units of the supporting weight."""
    rows = [_rna("e1", ["L1"]), _rna("e2", ["L2"], variant=B)]
    apart = kit.run(_compound(), rows)
    bridged = kit.run(_compound(), rows + [_rna("e3", ["L1", "L2"], tier=tier)])
    assert delta(apart, moi="AR") == pytest.approx(2 * LN["supporting"])
    assert delta(bridged, moi="AR") == pytest.approx(expected * LN["supporting"])
    assert delta(bridged, moi="AR") >= delta(apart, moi="AR") - TOL


@pytest.mark.parametrize("tier, expected", [("supporting", 1.0), ("moderate", 2.0)])
def test_a_row_for_that_shares_a_line_with_a_row_for_leaves_the_rows_against_as_they_were(tier, expected):
    """The signs are packed apart. A row for that shares a line with another row for
    competes with that row only; the row against, on its own table, stays as it was."""
    base = _compound()
    candidates = kit.candidate_rows(base, {A: 0.9, B: 0.9})
    rows = [_rna("e1", ["L1"]), _rna("e2", ["L2"], variant=B, tier="supporting", value=-1.0)]
    before = kit.run(base, rows, candidates=candidates)
    after = kit.run(base, rows + [_rna("e3", ["L1", "L2"], tier=tier)], candidates=candidates)
    assert delta(before, moi="AR") == pytest.approx(0, abs=TOL)
    assert delta(after, moi="AR") == pytest.approx((expected - 1.0) * LN["supporting"], abs=TOL)
    assert _on_ar(after)["e2"]["reason"] == "counted"


def test_a_row_over_its_cap_does_not_displace_rows_that_give_more():
    """The weight of a row is what it adds on its own, after its cap. A very strong row at
    full value (5.858 uncapped, 2.929 as one RNA row may give) cites the lines of two rows
    that give 0.7 x strong each, 4.101 together. Weighed uncapped it would displace them
    and, with evidence against present, lower the score: 2.929 - 1.464 where the two rows
    gave min(4.101 - 1.464, strong) = 2.636. Weighed as counted, the two rows stay."""
    base = _compound()
    candidates = kit.candidate_rows(base, {A: 0.9, B: 0.9})
    rows = [_rna("e1", ["L1"], tier="strong", value=0.7), _rna("e2", ["L2"], variant=B, tier="strong", value=0.7), _rna("e4", ["L3"], tier="moderate", value=-1.0)]
    before = kit.run(base, rows, candidates=candidates)
    after = kit.run(base, rows + [_rna("e3", ["L1", "L2"], tier="very_strong", value=1.0)], candidates=candidates)
    assert delta(before, moi="AR") == pytest.approx(1.4 * LN["strong"] - LN["moderate"])
    assert delta(after, moi="AR") == pytest.approx(delta(before, moi="AR"))
    assert _on_ar(after)["e3"]["covered_by"] == ["e1", "e2"]


def test_a_line_is_the_same_only_when_file_checksum_and_quote_agree():
    """contracts/README.md: 'a line is the same when the sources agree in id, sha256 and
    quote'."""
    first = _rna("e1", variant=A, tier="supporting", value=0.5)
    for other in ({"sha256": "b" * 64}, {"id": "other_outliers.tsv"}, {"quote": "synthetic outlier line 2"}):
        source = {**kit.outlier_source(), **other}
        second = kit.evidence_row("e2", "observed_outlier", moi="AR", variants=[B], tier="supporting", value=0.5, sources=[source])
        result = kit.run(_compound(), [first, second])
        assert kit.reasons(result)["e1"] == kit.reasons(result)["e2"] == {"counted"}
        assert delta(result, moi="AR") == pytest.approx(LN["supporting"])


def test_a_row_with_value_0_is_outside_the_rule():
    """contracts/README.md: 'a row with value 0 is outside the rule, so the not-assessable
    row of a candidate's other variant may cite a line a counted row cites'."""
    first = _rna("e1", variant=A, tier="moderate", value=0.5)
    other = kit.not_assessable_row("e2", "observed_outlier", moi="AR", variants=[B], sources=[kit.outlier_source()])
    result = kit.run(_compound(), [first, other])
    assert delta(result, moi="AR") == pytest.approx(0.5 * LN["moderate"])
    assert _on_ar(result)["e1"]["reason"] == "counted"
    assert _on_ar(result)["e2"]["covered_by"] == []


def test_the_bound_of_the_exhaustive_search_is_a_default_with_its_source():
    bound = DEFAULTS["rna_observations"]["exhaustive_max_rows"]
    assert isinstance(bound, int) and bound >= 2
    assert DEFAULTS["sources"]["rna_observations.exhaustive_max_rows"].startswith("project prior")


def test_above_the_bound_rows_are_chosen_greedily_and_the_run_says_so():
    """Above the bound the search is not exhaustive: rows are taken by falling weight, of
    equal rows the smallest evidence_id first, each when it shares no line with a row
    already taken. Here the greedy choice (the one heavy row, 3 units) is not the heaviest
    (the two outer rows, 4 units), and the run reports that it fell back."""
    rows = [_rna("e1", ["L1"], value=0.5), _rna("e2", ["L1", "L2"], value=0.75), _rna("e3", ["L2"], variant=B, value=0.5)]
    exhaustive = kit.run(_compound(), rows)
    assert delta(exhaustive, moi="AR") == pytest.approx(LN["supporting"])
    assert exhaustive["summary"]["rna_packings_greedy"] == 0
    config = copy.deepcopy(DEFAULTS)
    config["rna_observations"]["exhaustive_max_rows"] = 2
    greedy = kit.run(_compound(), rows, config=config)
    assert delta(greedy, moi="AR") == pytest.approx(0.75 * LN["supporting"])
    assert _on_ar(greedy)["e1"]["covered_by"] == _on_ar(greedy)["e3"]["covered_by"] == ["e2"]
    assert greedy["summary"]["rna_packings_greedy"] == 1
    assert next(mode for mode in greedy["modes"] if mode["moi"] == "AR")["rna_greedy"] == ["for"]
    assert any("greedily" in warning for warning in greedy["warnings"])


PACK_ROWS = st.lists(st.tuples(st.sampled_from([0.0, 0.25, 0.5, 0.5, 1.0, 1.5, 2.0]), st.frozensets(st.sampled_from(["L1", "L2", "L3", "L4"]), max_size=3)), max_size=7)


def _packing_rows(drawn: list[tuple[float, frozenset]]) -> list[tuple[str, float, frozenset]]:
    return [(f"r{index}", weight, lines) for index, (weight, lines) in enumerate(drawn)]


def _shares_no_line(rows: list[tuple[str, float, frozenset]]) -> bool:
    return all(not a[2] & b[2] for a, b in itertools.combinations(rows, 2))


@settings(deadline=None)
@given(drawn=PACK_ROWS, seed=st.integers(0, 1000))
def test_the_packing_is_the_heaviest_one_and_does_not_depend_on_order(drawn, seed):
    """Checked against every subset: the chosen rows share no line, no subset that shares
    no line weighs more, every row left out shares a line with a chosen one, and the choice
    is the same whatever the order of the rows."""
    rows = _packing_rows(drawn)
    chosen, greedy = scoring.pack_rows(rows, DEFAULTS["rna_observations"]["exhaustive_max_rows"])
    picked = [row for row in rows if row[0] in chosen]
    assert greedy is False and _shares_no_line(picked)
    heaviest = max(math.fsum(row[1] for row in subset) for size in range(len(rows) + 1) for subset in itertools.combinations(rows, size) if _shares_no_line(list(subset)))
    assert math.fsum(row[1] for row in picked) == heaviest
    for row in rows:
        assert row[0] in chosen or any(row[2] & other[2] for other in picked)
    shuffled = rows[:]
    random.Random(seed).shuffle(shuffled)
    assert scoring.pack_rows(shuffled, DEFAULTS["rna_observations"]["exhaustive_max_rows"]) == (chosen, greedy)


@settings(deadline=None)
@given(drawn=PACK_ROWS, extra=st.tuples(st.sampled_from([0.0, 0.5, 1.0, 2.0]), st.frozensets(st.sampled_from(["L1", "L2", "L3", "L4"]), max_size=3)))
def test_a_row_added_to_a_packing_never_lowers_its_weight(drawn, extra):
    rows = _packing_rows(drawn)
    bound = DEFAULTS["rna_observations"]["exhaustive_max_rows"]
    weight = lambda table: math.fsum(row[1] for row in table if row[0] in scoring.pack_rows(table, bound)[0])  # noqa: E731
    assert weight(rows + [("added", *extra)]) >= weight(rows)


@settings(deadline=None)
@given(drawn=PACK_ROWS, seed=st.integers(0, 1000))
def test_the_greedy_fallback_shares_no_line_leaves_out_no_free_row_and_ignores_order(drawn, seed):
    rows = _packing_rows(drawn)
    chosen, greedy = scoring.pack_rows(rows, 0)
    picked = [row for row in rows if row[0] in chosen]
    assert _shares_no_line(picked)
    assert greedy is any(a[2] & b[2] for a, b in itertools.combinations(rows, 2))
    for row in rows:
        assert row[0] in chosen or any(row[2] & other[2] for other in picked)
    shuffled = rows[:]
    random.Random(seed).shuffle(shuffled)
    assert scoring.pack_rows(shuffled, 0) == (chosen, greedy)


# ------------------------------------------------------------- joins and gaps


def test_rows_that_join_nothing_are_reported_and_not_scored():
    """contracts/README.md, 'Joining evidence to the base': other_case,
    no_base_row_for_gene, no_base_row_for_mode, variant_not_in_base_row."""
    rows = [
        kit.evidence_row("other_case", "gene_function", case_id="CASE002"),
        kit.evidence_row("other_gene", "gene_function", gene=3),
        kit.evidence_row("other_mode", "gene_function", moi="AR"),
        kit.evidence_row("other_variant", "same_variant", variants=[B]),
    ]
    result = kit.run([kit.base_row()], rows)
    assert delta(result) == 0
    assert {entry["evidence_id"]: (entry["decision"], entry["reason"]) for entry in result["trail"]} == {
        "other_case": ("not_joined", "other_case"),
        "other_gene": ("not_joined", "no_base_row_for_gene"),
        "other_mode": ("not_joined", "no_base_row_for_mode"),
        "other_variant": ("not_joined", "variant_not_in_base_row"),
    }


def test_evidence_for_any_mode_applies_to_every_mode_and_ad_does_not_apply_to_ar():
    base = [kit.base_row(moi="AD", variants=(A,)), kit.base_row(moi="AR", variants=(A, B))]
    assert all(score > 0.5 for score in kit.mode_scores(kit.run(base, [kit.evidence_row("e1", "gene_function", moi="ANY")])).values())
    scores = kit.mode_scores(kit.run(base, [kit.evidence_row("e1", "gene_function", moi="AD")]))
    assert scores[(G1, "AD")] > 0.5 and scores[(G1, "AR")] == pytest.approx(0.5)


def test_a_gap_is_reported_and_never_scored_as_a_zero_row():
    """PLAN.md 7.4: 'missing input never yields a confident result'. contracts/README.md,
    'A gap': skill 10 runs missing_evidence and reports each gap with the gene."""
    base = [kit.base_row()]
    covered = kit.run(base, kit.full_coverage(base))
    assert covered["gaps"] == [] and covered["genes"][0]["evidence_status"] == "complete"
    partial = [row for row in kit.full_coverage(base) if row["line"] not in ("observed_outlier", "celltype_match")]
    result = kit.run(base, partial)
    assert {(gap["gene_id"], gap["line"]) for gap in result["gaps"]} == {(G1, "observed_outlier"), (G1, "celltype_match")}
    gene = result["genes"][0]
    assert gene["evidence_status"] == "gaps" and gene["n_gaps"] == 2
    assert not any(entry["line"] in ("observed_outlier", "celltype_match") for entry in result["trail"])


def test_a_base_row_that_is_no_candidate_keeps_its_base_and_says_so():
    base = [kit.base_row(), kit.base_row(gene=2, score=0.2)]
    result = kit.run(base, kit.full_coverage(base[:1]), candidates=kit.candidate_rows(base[:1]))
    status = {gene["gene_id"]: gene["evidence_status"] for gene in result["genes"]}
    assert status == {G1: "complete", G2: "not_a_candidate"}
    assert kit.gene_scores(result)[G2] == pytest.approx(0.2)


def _two_modes() -> list[dict]:
    """One gene as AD (0.50, variant A) and as AR (0.30, variants A and B)."""
    return [kit.base_row(moi="AD", variants=(A,), score=0.5), kit.base_row(moi="AR", variants=(A, B), score=0.3)]


def test_a_gene_ranked_on_a_mode_the_candidates_do_not_list_is_not_complete():
    """Final review of skill 10, item 2. The base holds the gene as AD (0.50) and as AR
    (0.30, variants A and B); the candidates list the AD mode only; a moderate row against
    takes AD to odds of 350^(-1/4), 0.188 (PLAN.md 7.1, by hand). The gene is then ranked
    on AR, a mode no evidence skill was given, and variant B was never examined: that is
    not complete, it is a gap."""
    base = _two_modes()
    candidates = kit.candidate_rows(base[:1], {A: 0.9})
    evidence = [row for row in kit.full_coverage(base[:1]) if row["line"] != "observed_outlier"]
    evidence.append(kit.evidence_row("e1", "observed_outlier", value=-1.0, tier="moderate", moi="AD", variants=[A]))
    result = kit.run(base, evidence, candidates=candidates)
    assert kit.mode_scores(result)[(G1, "AD")] == pytest.approx(0.188, abs=5e-4)
    gene = result["genes"][0]
    assert (gene["best_moi"], gene["score"]) == ("AR", pytest.approx(0.3))
    assert gene["evidence_status"] == "mode_not_a_candidate"
    assert gene["n_gaps"] == 1
    assert [(gap["moi"], gap["reason"], gap["line"], gap["variant_key"]) for gap in result["gaps"]] == [("AR", "no_candidate_row_for_mode", None, None)]
    assert result["summary"]["genes_with_complete_evidence"] == 0
    assert [(m["gene_id"], m["moi"], m["reason"]) for m in result["base_modes_without_candidate"]] == [(G1, "AR", "no_candidate_row_for_mode")]
    assert result["summary"]["base_modes_without_candidate"] == 1


def test_status_and_gaps_are_those_of_the_ranked_mode():
    """The same gene while AD is still its best mode: AD has a row on every line, so the
    gene is complete. The AR mode is still listed as a base mode without a candidate row,
    and gaps of a mode the gene is not ranked on are counted apart."""
    base = _two_modes()
    result = kit.run(base, kit.full_coverage(base[:1]), candidates=kit.candidate_rows(base[:1]))
    gene = result["genes"][0]
    assert (gene["best_moi"], gene["evidence_status"], gene["n_gaps"], gene["n_gaps_other_modes"]) == ("AD", "complete", 0, 1)
    assert [(m["moi"], m["reason"]) for m in result["base_modes_without_candidate"]] == [("AR", "no_candidate_row_for_mode")]
    modes = {mode["moi"]: mode["candidate_gap"] for mode in result["modes"]}
    assert modes == {"AD": None, "AR": "no_candidate_row_for_mode"}
    # Both modes are candidates; only AD has evidence rows: AR's gaps are not AD's.
    both = kit.run(base, kit.full_coverage(base[:1]), candidates=kit.candidate_rows(base))
    gene = both["genes"][0]
    assert (gene["best_moi"], gene["evidence_status"], gene["n_gaps"]) == ("AD", "complete", 0)
    assert gene["n_gaps_other_modes"] == len([gap for gap in both["gaps"] if gap["moi"] == "AR"]) > 0
    assert {gap["reason"] for gap in both["gaps"]} == {"no_evidence_row"}
    assert both["base_modes_without_candidate"] == []


def test_a_variant_of_the_ranked_mode_that_no_candidate_row_names_is_a_gap():
    """candidates.tsv holds one row per candidate variant (contracts/README.md, the table
    of contracts). A base row of two variants whose candidates name one was examined for
    that one only."""
    base = [kit.base_row(moi="AR", variants=(A, B))]
    one = [kit.base_row(moi="AR", variants=(A,))]
    result = kit.run(base, kit.full_coverage(one), candidates=kit.candidate_rows(one))
    gene = result["genes"][0]
    assert (gene["evidence_status"], gene["n_gaps"]) == ("gaps", 1)
    assert [(gap["moi"], gap["reason"], gap["line"], gap["variant_key"]) for gap in result["gaps"]] == [("AR", "no_candidate_row_for_variant", None, B)]
    assert result["base_modes_without_candidate"] == []


@pytest.mark.parametrize("candidate_moi, base_moi", [("ANY", "AR"), ("AD", "ANY")])
def test_a_candidate_for_any_mode_covers_every_base_mode(candidate_moi, base_moi):
    """Modes match as everywhere in the contract: equal, or ANY on either side."""
    base = [kit.base_row(moi=base_moi)]
    listed = [kit.base_row(moi=candidate_moi)]
    result = kit.run(base, kit.full_coverage(listed), candidates=kit.candidate_rows(listed))
    assert result["genes"][0]["evidence_status"] == "complete"
    assert result["base_modes_without_candidate"] == [] and result["gaps"] == []


def test_a_gene_in_no_candidate_row_is_listed_with_its_base_modes():
    base = [kit.base_row(), kit.base_row(gene=2, score=0.2), kit.base_row(gene=2, moi="AR", score=0.1, variants=(A, B))]
    result = kit.run(base, kit.full_coverage(base[:1]), candidates=kit.candidate_rows(base[:1]))
    assert [(m["gene_id"], m["moi"], m["reason"]) for m in result["base_modes_without_candidate"]] == [(G2, "AD", "no_candidate_row_for_gene"), (G2, "AR", "no_candidate_row_for_gene")]
    gene = next(gene for gene in result["genes"] if gene["gene_id"] == G2)
    assert (gene["evidence_status"], gene["n_gaps"]) == ("not_a_candidate", 0)
    assert result["gaps"] == []


def test_a_candidate_without_a_base_row_is_listed_and_not_scored():
    """PLAN.md 7.1: 'Only genes that pass Exomiser's variant filters are scored.'"""
    base = [kit.base_row()]
    candidates = kit.candidate_rows(base + [kit.base_row(gene=2, moi="AR", variants=(B,))])
    result = kit.run(base, [], candidates=candidates)
    assert [gene["gene_id"] for gene in result["genes"]] == [G1]
    assert [(c["gene_id"], c["moi"], c["reason"]) for c in result["unscored_candidates"]] == [(G2, "AR", "no_base_row_for_gene")]


def test_a_base_row_without_a_gene_identifier_keeps_its_base_score():
    base = [kit.base_row(gene_id=None, ensembl_gene_id=None, score=0.3), kit.base_row(gene=2)]
    result = kit.run(base, [], candidates=kit.candidate_rows(base[1:]))
    orphan = next(gene for gene in result["genes"] if gene["gene_id"] is None)
    assert orphan["score"] == pytest.approx(0.3) and orphan["gene_symbol"] == "FAKE1"


def test_ranks_are_by_score_then_base_then_symbol():
    base = [kit.base_row(gene=n, score=score) for n, score in ((1, 0.2), (2, 0.2), (3, 0.6), (4, 0.1))]
    result = kit.run(base, [kit.evidence_row("e1", "gene_function", gene=4, tier="supporting")])
    assert [(gene["rank"], gene["gene_symbol"]) for gene in result["genes"]] == [(1, "FAKE3"), (2, "FAKE1"), (3, "FAKE2"), (4, "FAKE4")]
    lifted = kit.run(base, [kit.evidence_row(f"e{i}", "same_variant", gene=4, tier="strong", sources=[kit.source(identifier=f"99999990{i}")]) for i in (1, 2)])
    assert [gene["gene_symbol"] for gene in lifted["genes"]] == ["FAKE4", "FAKE3", "FAKE1", "FAKE2"]


def test_cases_are_ranked_apart():
    base = [kit.base_row(score=0.3), kit.base_row(case_id="CASE002", score=0.9), kit.base_row(case_id="CASE002", gene=2, score=0.5)]
    result = kit.run(base, [])
    assert [(gene["case_id"], gene["rank"], gene["gene_symbol"]) for gene in result["genes"]] == [("CASE001", 1, "FAKE1"), ("CASE002", 1, "FAKE1"), ("CASE002", 2, "FAKE2")]


# ---------------------------------------------------------------- refusals


def test_inputs_that_break_their_contract_are_refused_before_scoring():
    base = [kit.base_row()]
    unverified = kit.evidence_row("e1", "gene_function", sources=[kit.source(verified=False)])
    for bad_base, bad_evidence in (
        (base, [unverified]),
        (base, [kit.evidence_row("e1", "gene_function", value=1.5)]),
        (base, [kit.evidence_row("e1", "gene_function", value=-0.5)]),
        (base, [kit.evidence_row("e1", "gene_function"), kit.evidence_row("e1", "gene_function")]),
        ([kit.base_row(score=1.2)], []),
        ([kit.base_row(), kit.base_row()], []),
        ([kit.base_row(phenotype_data_date_for_release="synthetic-0")], []),
    ):
        with pytest.raises(scoring.IntegrationRefused) as refusal:
            kit.run(bad_base, bad_evidence)
        assert refusal.value.errors


def test_files_of_different_genome_builds_are_refused():
    base = [kit.base_row(genome_build="GRCh37")]
    with pytest.raises(scoring.IntegrationRefused):
        kit.run(base, [kit.evidence_row("e1", "gene_function")])
    with pytest.raises(scoring.IntegrationRefused):
        kit.run(base, [], candidates=kit.candidate_rows([kit.base_row()]))
    assert kit.run(base, [kit.evidence_row("e1", "gene_function", genome_build="GRCh37")])["genes"]


NUMBERS = st.sampled_from([float("nan"), float("inf"), float("-inf")])


@PROPERTY
@given(bad=NUMBERS, where=st.sampled_from(["combined_score", "human_pheno_score", "value", "p_at_most", "genmod_rank_score", "spliceai_score", "must_review_value"]))
def test_nan_and_infinity_never_produce_a_result(bad, where):
    """AGENTS.md: 'NaN, infinity and empty input never produce a confident result.'"""
    base = [kit.base_row()]
    candidates = kit.candidate_rows(base, {A: 0.9})
    evidence = [kit.evidence_row("e1", "observed_outlier")]
    review = None
    if where in ("combined_score", "human_pheno_score"):
        base[0][where] = bad
    elif where == "genmod_rank_score":
        base[0][where] = [bad]
    elif where == "value":
        evidence[0]["value"] = bad
    elif where == "p_at_most":
        evidence[0]["call_cutoffs"][0]["p_at_most"] = bad
    elif where == "spliceai_score":
        candidates[0]["spliceai_score"] = bad
    else:
        review = [kit.must_review_row(values=(bad, 30.0))]
    with pytest.raises(scoring.IntegrationRefused):
        scoring.integrate(base, candidates, evidence, review)


def test_empty_input_never_produces_a_confident_result():
    empty = kit.run([], [])
    assert empty["genes"] == [] and empty["summary"]["genes_ranked"] == 0
    base = [kit.base_row(score=0.9)]
    result = kit.run(base, [])
    gene = result["genes"][0]
    assert gene["evidence_status"] == "gaps" and gene["n_gaps"] == len(kit.LINES)
    assert gene["score"] == pytest.approx(0.9)
    assert result["summary"]["genes_with_complete_evidence"] == 0


# ------------------------------------------------------------------ gene labels


@pytest.mark.parametrize(
    "fields, label",
    [
        ({}, "novel_candidate"),
        ({"disease_ids": ["OMIM:999999"], "disease_types": ["DISEASE"], "human_pheno_score": 0.7}, "known_disease_gene"),
        ({"disease_ids": ["OMIM:999999"], "disease_types": ["DISEASE"], "human_pheno_score": 0.51}, "known_disease_gene"),
        ({"disease_ids": ["OMIM:999999"], "disease_types": ["DISEASE"], "human_pheno_score": 0.5}, "known_gene_new_phenotype"),
        ({"disease_ids": ["OMIM:999999"], "disease_types": ["DISEASE"], "human_pheno_score": 0.0}, "known_gene_new_phenotype"),
        ({"disease_ids": ["OMIM:999999"], "disease_types": ["DISEASE"], "human_pheno_score": 0.0, "acmg_evidence": [["PP4"]]}, "known_disease_gene"),
        ({"disease_ids": ["OMIM:999999"], "disease_types": ["SUSCEPTIBILITY"], "human_pheno_score": 0.7}, "novel_candidate"),
        ({"disease_ids": ["OMIM:999999", "OMIM:999998"], "disease_types": ["NON_DISEASE", "DISEASE"], "human_pheno_score": 0.1}, "known_gene_new_phenotype"),
        ({"disease_lookup": False}, None),
        ({"disease_lookup": False, "human_pheno_score": 0.9}, None),
    ],
)
def test_gene_labels(fields, label):
    """PLAN.md 7.4: 'known disease gene, known gene with a new phenotype, or novel
    candidate'. contracts/README.md, 'Gene labels': novel candidate needs disease_lookup
    true and no disease of a counted type; no label when disease_lookup is false."""
    gene = kit.run([kit.base_row(**fields)], [])["genes"][0]
    assert gene["label"] == label
    assert gene["label_reason"]


def test_diseases_of_a_type_that_does_not_count_are_still_shown():
    gene = kit.run([kit.base_row(disease_ids=["OMIM:999999"], disease_types=["UNCONFIRMED"])], [])["genes"][0]
    assert gene["label"] == "novel_candidate" and "OMIM:999999" in gene["label_reason"] and "UNCONFIRMED" in gene["label_reason"]


# ------------------------------------------------------------ must-review block


def test_without_the_file_no_statement_is_made():
    """contracts/README.md: 'Without the file the integrator's report says that no
    statement was made; it does not say nothing to review.'"""
    block = kit.run([kit.base_row()], [])["must_review"]
    assert block["provided"] is False and block["rows"] == []
    assert {statement["statement"] for statement in block["statements"]} == {"no_statement"}
    assert {statement["call_type"] for statement in block["statements"]} == {"repeat_expansion", "smn1_copy_number", "mitochondrial_deletion"}


def test_the_block_follows_a_provisional_contract():
    block = kit.run([kit.base_row()], [], must_review=[kit.must_review_row()])["must_review"]
    assert block["contract"] == "must-review/0.9" and block["provisional"] is True


def test_the_example_block():
    """The contract example: the proband's repeat call has alleles of 22 and 71 against the
    catalogue's own normal maximum of 30 and pathological minimum of 60 (rows of
    contracts/examples/must_review.tsv); the father's are 22 and 23; the mother's locus
    failed its filter; SMN1 was not assessed; the mitochondrial screen wrote three numbers
    and the event caller reported nothing."""
    base, candidates, evidence, review = kit.examples()
    result = kit.run(base, evidence, candidates=candidates, must_review=review)
    block = result["must_review"]
    rows = {(row["sample_id"], row["call_type"], row["status"], row["measure"]): row for row in block["rows"]}
    proband = rows[("PROBAND", "repeat_expansion", "call", "REPCN")]
    assert (proband["rule_class"], proband["rule_score"]) == ("pathological_range", 1.0)
    father = rows[("FATHER", "repeat_expansion", "call", "REPCN")]
    assert (father["rule_class"], father["rule_score"]) == ("normal_range", 0.0)
    mother = rows[("MOTHER", "repeat_expansion", "not_assessed", "REPCN")]
    assert (mother["rule_class"], mother["rule_score"]) == ("not_assessed", None)
    assert rows[("PROBAND", "smn1_copy_number", "not_assessed", None)]["rule_score"] is None
    assert rows[("PROBAND", "mitochondrial_deletion", "measurement", "ratio ppk")]["rule_class"] == "measurement_without_rule"
    assert rows[("PROBAND", "mitochondrial_deletion", "nothing_reported", None)]["rule_class"] == "nothing_reported"
    statements = {s["call_type"]: s["statement"] for s in block["statements"] if s["sample_id"] == "PROBAND"}
    assert statements == {"repeat_expansion": "call", "smn1_copy_number": "not_assessed", "mitochondrial_deletion": "nothing_reported"}
    fake2 = next(gene for gene in result["genes"] if gene["gene_symbol"] == "FAKE2")
    assert fake2["in_must_review"] is True
    assert not any(gene["in_must_review"] for gene in result["genes"] if gene["gene_symbol"] != "FAKE2")


def test_only_a_row_of_the_proband_marks_a_gene_as_in_must_review():
    """Final review, item 7. A call in a relative's sample is shown in the block; it does
    not say the proband's gene has a call to review."""
    base = [kit.base_row(), kit.base_row(gene=2)]
    relative = kit.run(base, [], must_review=[kit.must_review_row(sample="FATHER", role="relative")])
    assert not any(gene["in_must_review"] for gene in relative["genes"])
    assert len(relative["must_review"]["rows"]) == 1
    proband = kit.run(base, [], must_review=[kit.must_review_row(), kit.must_review_row(sample="FATHER", role="relative")])
    assert {gene["gene_id"]: gene["in_must_review"] for gene in proband["genes"]} == {G1: False, G2: True}


def test_a_must_review_file_of_another_case_is_said_and_marks_no_gene():
    """The base file and the must-review file must be of one case: a row of another case
    marks no gene, the run warns, and the case without a row gets no statement."""
    base = [kit.base_row(), kit.base_row(gene=2)]
    same = kit.run(base, [], must_review=[kit.must_review_row()])
    assert same["warnings"] == []
    other = kit.run(base, [], must_review=[kit.must_review_row(case_id="CASE999")])
    assert not any(gene["in_must_review"] for gene in other["genes"])
    assert any("CASE999" in message and "base" in message for message in other["warnings"])
    assert any("CASE001" in message and "no row" in message for message in other["warnings"])
    assert other["summary"]["must_review_cases_not_in_base"] == ["CASE999"]


def test_evidence_written_for_another_candidates_file_is_said():
    """Final review, item 7. An evidence row that cites candidates.tsv records the checksum
    of the file it was written from. When the run is given a file with another checksum,
    the gaps and the splice checks are made against a list the evidence was not written
    for: the run says so. Without the checksum of the file, nothing is compared."""
    base = [kit.base_row()]
    candidates = kit.candidate_rows(base, {A: 0.9})
    rows = [kit.evidence_row("e1", "observed_outlier", value=-0.5, tier="moderate"), kit.evidence_row("e2", "gene_function")]
    cited = rows[0]["sources"][1]["sha256"]
    run = lambda checksum: scoring.integrate(copy.deepcopy(base), copy.deepcopy(candidates), copy.deepcopy(rows), candidates_sha256=checksum)  # noqa: E731
    for same in (None, cited):
        result = run(same)
        assert result["warnings"] == [] and result["summary"]["evidence_rows_citing_other_candidates"] == 0
    other = run("c" * 64)
    assert other["summary"]["evidence_rows_citing_other_candidates"] == 1
    assert len(other["warnings"]) == 1 and "candidates.tsv" in other["warnings"][0] and "e1" in other["warnings"][0]
    assert kit.decisions(other)[("e1", "AD")] == "counted", "the splice score is checked against the file given, which confirms it"


@pytest.mark.parametrize(
    "over, rule_class, score",
    [
        ({"values": [22.0, 71.0]}, "pathological_range", 1.0),
        ({"values": [60.0]}, "pathological_range", 1.0),
        ({"values": [22.0, 45.0]}, "between_normal_and_pathological", 0.5),
        ({"values": [22.0, 30.0]}, "normal_range", 0.0),
        ({"values": [22.0, 45.0], "catalogue_pathologic_min": None}, "call_without_rule", None),
        ({"values": [22.0, 25.0], "catalogue_normal_max": None}, "call_without_rule", None),
        ({"values": [22.0, 71.0], "catalogue_normal_max": None}, "pathological_range", 1.0),
        ({"measure": "OTHER"}, "call_without_rule", None),
        ({"call_type": "smn1_copy_number", "measure": "copies", "values": [0.0]}, "call_without_rule", None),
    ],
)
def test_the_rule_of_the_must_review_block(over, rule_class, score):
    """PLAN.md 7.4: such calls 'receive a rule-based variant score'. The rule compares a
    repeat call with the catalogue's own ranges on the row; a call it has no rule for gets
    no score, never a normal one."""
    row = kit.must_review_row(**over)
    out = kit.run([kit.base_row()], [], must_review=[row])["must_review"]["rows"][0]
    assert (out["rule_class"], out["rule_score"]) == (rule_class, score)


def test_a_call_type_without_a_row_is_no_statement_and_never_normal():
    block = kit.run([kit.base_row()], [], must_review=[kit.must_review_row()])["must_review"]
    statements = {s["call_type"]: s["statement"] for s in block["statements"]}
    assert statements == {"repeat_expansion": "call", "smn1_copy_number": "no_statement", "mitochondrial_deletion": "no_statement"}


def test_the_must_review_file_never_moves_a_score():
    """contracts/README.md: 'The scores of formula 7.1 do not read the file.'"""
    base, candidates, evidence, review = kit.examples()
    without = kit.run(base, evidence, candidates=candidates)
    with_file = kit.run(base, evidence, candidates=candidates, must_review=review)
    assert kit.mode_scores(without) == kit.mode_scores(with_file)


# --------------------------------------------------------------- properties

TIERS = st.sampled_from(["supporting", "moderate", "strong", "very_strong"])
SHARES = st.sampled_from([0.1, 0.25, 0.5, 0.8, 1.0])
PUBLISHED = st.sampled_from([None, "2019", "2025-12", "2025-12-01", "2026-06-01", "2027"])
MODES = st.sampled_from(["AD", "AR", "ANY"])
# Lines of a synthetic outlier table. An RNA row cites one or two of them, whatever its
# sign, and a row may cite the lines of two other rows. Value and tier are drawn per row.
# Rows against cite a second table, or the table of the rows for, where a row against is
# not counted beside a row for of its gene.
OUTLIER_LINES = ["L1", "L2", "L3"]
BASIS = {
    "same_variant": [["published_patient_same_variant"], ["functional_assay_same_variant"]],
    "similar_variants": [
        ["same_residue_variant", "similar_variant_not_in_clinvar"],
        ["same_domain_variant", "similar_variant_not_in_clinvar"],
        ["variant_cluster", "paralogue_equivalent_variant", "similar_variant_not_in_clinvar"],
        ["same_amino_acid_change", "similar_variant_in_clinvar"],
    ],
    "same_gene_other_patients": [["other_patient_same_gene"]],
    "model_organism": [["mouse_model"], ["zebrafish_model"], ["cell_model"], ["rescue_experiment", "other_model_organism"]],
    "gene_function": [["direct_function"], ["interactome_proximity"], ["direct_interaction", "interactome_proximity"]],
    "celltype_match": [["celltype_expression"]],
}


# Bases of the generated cases. Exomiser's JSON is not rounded, so most real bases are far
# below 0.0001 (contracts/README.md, 'The combined score as base': smallest value
# 1.3e-07), a few are near 1, and a base may be exactly 0 or 1.
BASE_SCORES = st.sampled_from([0.0, 1.3e-07, 0.0001, 0.05, 0.2, 0.5, 0.9131, 1.0]) | st.floats(0, 1e-4, exclude_min=True) | st.floats(0.9999, 1, exclude_max=True)


@st.composite
def base_tables(draw) -> list[dict]:
    """One or two genes, each scored under one or two modes, with per-run constants."""
    hiphive = draw(st.sampled_from([[], ["human", "mouse", "fish", "ppi"], ["mouse", "fish", "ppi"], ["human", "ppi"]]))
    lookup = draw(st.booleans())
    rows = []
    for gene in range(1, draw(st.integers(1, 2)) + 1):
        human = draw(st.sampled_from([0.0, 0.7])) if (not hiphive or "human" in hiphive) else 0.0
        disease = draw(st.booleans()) and lookup
        for moi, variants in draw(st.sampled_from([[("AD", (A,))], [("AR", (A, B))], [("AD", (A,)), ("AR", (A, B))], [("AD", (B,)), ("AR", (A, C))]])):
            rows.append(
                kit.base_row(
                    gene=gene,
                    moi=moi,
                    variants=variants,
                    score=draw(BASE_SCORES),
                    human_pheno_score=human,
                    disease_lookup=lookup,
                    disease_ids=["OMIM:999999"] if disease else [],
                    disease_types=["DISEASE"] if disease else [],
                    hiphive_sources=hiphive,
                    acmg_evidence=[draw(st.sampled_from([[], ["PM5"], ["PP4"], ["PS1_Supporting", "PM2"]])) for _ in variants],
                )
            )
    return rows


@st.composite
def evidence_rows(draw, sign: str = "any", lines: tuple[str, ...] = kit.LINES, gene=None, cited: int | None = None) -> dict:
    """One valid evidence row. ``sign``: 'for', 'against', 'zero' or 'any'. ``cited``: how
    many lines of the outlier table an RNA row cites; one or two when not given."""
    line = draw(st.sampled_from(lines))
    gene = draw(st.integers(1, 2)) if gene is None else gene
    moi = draw(MODES)
    if sign == "any":
        sign = draw(st.sampled_from(["for", "for", "against", "zero", "not_assessable"]))
    if sign == "against" and line not in ("same_variant", "observed_outlier"):
        sign = "zero"
    variants = None
    if line in ("same_variant", "similar_variants"):
        variants = draw(st.sampled_from([[A], [B], [C], [A, B]]))
    if line == "observed_outlier":
        variants = [draw(st.sampled_from([A, B, C]))]
    if sign == "not_assessable":
        return kit.not_assessable_row("x", line, gene=gene, moi=moi, variants=variants)
    if sign == "zero":
        return kit.evidence_row("x", line, gene=gene, moi=moi, value=0, variants=variants)
    if line == "observed_outlier":
        count = draw(st.integers(1, 2)) if cited is None else cited
        quotes = draw(st.lists(st.sampled_from(OUTLIER_LINES), min_size=count, max_size=count, unique=True))
        value, tier = draw(SHARES) * (1 if sign == "for" else -1), draw(TIERS)
        # A row against cites the table of the rows for (where it is not valid beside a
        # row for of its gene, and is then not counted) or a second table.
        table = draw(st.sampled_from([{}, kit.OTHER_TABLE])) if value < 0 else {}
        sources = [kit.outlier_source(quote, **table) for quote in quotes] + ([kit.candidates_source()] if value < 0 else [])
        row = kit.evidence_row("x", line, gene=gene, moi=moi, value=value, tier=tier, variants=variants, sources=sources)
        if value > 0 and draw(st.booleans()):
            row["call_cutoffs"][0]["p_at_most"] = draw(st.sampled_from([0.05, 0.1, 0.5]))
        return row
    basis = draw(st.sampled_from(BASIS[line]))
    value = draw(SHARES) * (-1 if sign == "against" else 1)
    if value < 0:
        basis = ["functional_assay_same_variant"]
    sources = [kit.source(identifier=draw(st.sampled_from(["999999901", "999999902"])), published=draw(PUBLISHED)) for _ in range(draw(st.integers(1, 2)))]
    if line == "celltype_match":
        sources = None
    return kit.evidence_row("x", line, gene=gene, moi=moi, value=value, tier=draw(TIERS), basis=basis, variants=variants, sources=sources)


def numbered(rows: list[dict], prefix: str = "r") -> list[dict]:
    return [{**row, "evidence_id": f"{prefix}{index}"} for index, row in enumerate(rows)]


@st.composite
def cases(draw, max_rows: int = 6):
    base = draw(base_tables())
    rows = numbered(draw(st.lists(evidence_rows(), max_size=max_rows)))
    spliceai = {variant: draw(st.sampled_from([None, 0.15, 0.6, 0.9])) for variant in (A, B, C)}
    candidates = kit.candidate_rows(base, {k: v for k, v in spliceai.items() if v is not None})
    return base, rows, candidates


def snapshot_of(result: dict) -> dict:
    """Everything a run says that must not depend on input order."""
    return {
        "modes": {(m["case_id"], m["gene_id"], m["moi"]): (m["score"], m["d"], m["lines"]) for m in result["modes"]},
        "genes": [(g["case_id"], g["rank"], g["gene_id"], g["score"], g["label"], g["evidence_status"]) for g in result["genes"]],
        "trail": sorted((e["evidence_id"], str(e["base_moi"]), e["decision"], e["reason"], e["term"], tuple(e["covered_by"])) for e in result["trail"]),
        "gaps": sorted((str(g["gene_id"]), g["moi"], g["reason"], str(g["line"]), str(g["variant_key"])) for g in result["gaps"]),
        "base_modes_without_candidate": [(str(m["gene_id"]), m["moi"], m["reason"]) for m in result["base_modes_without_candidate"]],
    }


@PROPERTY
@given(case=cases(), added=evidence_rows(sign="for"))
def test_more_supporting_evidence_never_lowers_a_score(case, added):
    """PLAN.md 7.4: 'monotonicity (more supporting evidence never lowers a score)'.
    contracts/README.md, 'Monotonicity': 'adding a row with a positive value to a case's
    evidence never lowers the score of that row's gene, whatever the other rows.' Holds for
    every base row of every gene, and no generated case is set aside. RNA rows cite one
    or two lines of the outlier table, shared across signs: a row added to the RNA rows of
    a base row can only raise the weight of the heaviest set of rows that share no line."""
    base, rows, candidates = case
    before = kit.run(base, rows, candidates=candidates)
    after = kit.run(base, rows + [{**added, "evidence_id": "added"}], candidates=candidates)
    for key, score in kit.mode_logits(before).items():
        assert kit.mode_logits(after)[key] >= score - TOL
    for gene_id, score in kit.gene_logits(before).items():
        assert kit.gene_logits(after)[gene_id] >= score - TOL


@PROPERTY
@given(case=cases(), added=evidence_rows(sign="against", lines=("same_variant", "observed_outlier")))
def test_more_evidence_against_never_raises_a_score(case, added):
    """AGENTS.md: 'More evidence in one direction never moves the result the other way.'"""
    base, rows, candidates = case
    before = kit.run(base, rows, candidates=candidates)
    after = kit.run(base, rows + [{**added, "evidence_id": "added"}], candidates=candidates)
    for key, score in kit.mode_logits(before).items():
        assert kit.mode_logits(after)[key] <= score + TOL


@st.composite
def counted_rna_rows(draw, sign: str | None = None, cited: int | None = None, one_table: bool = False) -> dict:
    """An RNA row that is counted on the AR base row of _compound(): for or against, on
    variant A or B, citing one or two of three lines of an outlier table. Rows for cite
    one table and rows against a second, as valid rows of one gene do. With ``one_table``
    a row against may cite the table of the rows for, where it is not counted."""
    sign = draw(st.sampled_from(["for", "against"])) if sign is None else sign
    count = draw(st.integers(1, 2)) if cited is None else cited
    quotes = draw(st.lists(st.sampled_from(OUTLIER_LINES), min_size=count, max_size=count, unique=True))
    table = draw(st.sampled_from([{}, kit.OTHER_TABLE])) if one_table and sign == "against" else None
    return _rna("x", quotes, variant=draw(st.sampled_from([A, B])), tier=draw(TIERS), value=draw(SHARES) * (1 if sign == "for" else -1), table=table)


def _rna_case(rows: list[dict]) -> dict:
    base = _compound()
    return kit.run(base, rows, candidates=kit.candidate_rows(base, {A: 0.9, B: 0.9}))


@PROPERTY
@given(rows=st.lists(counted_rna_rows(), max_size=5), added=counted_rna_rows(sign="for"))
def test_an_rna_row_for_never_lowers_a_score_whatever_lines_it_cites(rows, added):
    """The bridging case. Every generated row is counted, and the added row for cites one
    or two of the three lines the other rows for cite: it may join two observations. It
    never lowers a score. (Under the closure sets this property failed.)"""
    rows = numbered(rows)
    before = _rna_case(rows)
    after = _rna_case(rows + [{**added, "evidence_id": "added"}])
    assert {entry["decision"] for entry in after["trail"]} <= {"counted", "covered", "not_joined"}
    for key, score in kit.mode_logits(before).items():
        assert kit.mode_logits(after)[key] >= score - TOL


@PROPERTY
@given(rows=st.lists(counted_rna_rows(), max_size=5), added=counted_rna_rows(sign="against"))
def test_an_rna_row_against_never_raises_a_score_whatever_lines_it_cites(rows, added):
    """A row against that cites one or two lines, each of which other rows against may
    already cite, never raises a score."""
    rows = numbered(rows)
    before = _rna_case(rows)
    after = _rna_case(rows + [{**added, "evidence_id": "added"}])
    for key, score in kit.mode_logits(before).items():
        assert kit.mode_logits(after)[key] <= score + TOL


@PROPERTY
@given(rows=st.lists(counted_rna_rows(one_table=True), max_size=5), added=counted_rna_rows(one_table=True))
def test_more_rna_evidence_one_way_never_moves_a_score_the_other_way_on_one_table(rows, added):
    """With rows against that may cite the table of the rows for: such a row is not counted
    beside a row for, and a row for added to it takes its contribution away. Evidence for
    still never lowers a score and evidence against never raises one, and no row against
    is counted on a table that a row for of the gene cites."""
    rows = numbered(rows)
    before = _rna_case(rows)
    after = _rna_case(rows + [{**added, "evidence_id": "added"}])
    for key, score in kit.mode_logits(before).items():
        if added["value"] > 0:
            assert kit.mode_logits(after)[key] >= score - TOL
        else:
            assert kit.mode_logits(after)[key] <= score + TOL
    every = {row["evidence_id"]: row for row in rows + [{**added, "evidence_id": "added"}]}
    tables_for = {source["sha256"] for row in every.values() if row["value"] > 0 for source in row["sources"] if source.get("contract") == "outliers/0.9"}
    for entry in after["trail"]:
        row = every[entry["evidence_id"]]
        if row["value"] < 0 and {source["sha256"] for source in row["sources"] if source.get("contract") == "outliers/0.9"} & tables_for:
            assert entry["decision"] in ("not_counted", "not_joined") and entry["conflicts_with"]
        elif row["value"] < 0:
            assert entry["conflicts_with"] == []


@PROPERTY
@given(rows=st.lists(counted_rna_rows(), max_size=6))
def test_the_rna_term_is_the_heaviest_rows_for_less_the_heaviest_rows_against(rows):
    """The rule itself, against every subset: on the AR base row the RNA line gives the
    weight of the heaviest rows for that share no line, less that of the heaviest rows
    against that share no line, clipped to the caps of PLAN.md 7.2 (strong for, moderate
    against). The weight of a row is tier weight x |value|, capped at what one row gives."""
    rows = numbered(rows)
    result = _rna_case(rows)

    def heaviest(sign: int, cap: float) -> float:
        own = [(min(LN[row["tier"]] * abs(row["value"]), cap), {source["quote"] for source in row["sources"] if source.get("contract") == "outliers/0.9"}) for row in rows if row["value"] * sign > 0]
        subsets = (subset for size in range(len(own) + 1) for subset in itertools.combinations(own, size))
        return max(math.fsum(weight for weight, _ in subset) for subset in subsets if all(not a[1] & b[1] for a, b in itertools.combinations(subset, 2)))

    expected = heaviest(1, LN["strong"]) - heaviest(-1, LN["moderate"])
    expected = max(-LN["moderate"], min(expected, LN["strong"] if any(row["value"] > 0 for row in rows) else 0))
    assert next(mode for mode in result["modes"] if mode["moi"] == "AR")["d"]["rna"] == pytest.approx(expected, abs=TOL)


@PROPERTY
@given(case=cases(), share=st.sampled_from([0.1, 0.5]), bigger=st.sampled_from([0.6, 1.0]), line=st.sampled_from([l for l in kit.LINES if l != "observed_outlier"]))
def test_a_larger_share_of_support_never_lowers_a_score(case, share, bigger, line):
    base, rows, candidates = case
    row = kit.evidence_row("added", line, value=share)
    low = kit.run(base, rows + [row], candidates=candidates)
    high = kit.run(base, rows + [{**row, "value": bigger}], candidates=candidates)
    for key, score in kit.mode_logits(low).items():
        assert kit.mode_logits(high)[key] >= score - TOL


@PROPERTY
@given(case=cases(max_rows=8))
def test_the_trail_recomputed_by_decision_and_by_term_gives_the_same_lines(case):
    """Final review, item 5. For every base row and line, the rows whose decision is
    'counted' are exactly the rows the line counts, and their terms add up to the line's
    sum; every other row has a term of 0. So a reader who filters the trail on 'decision'
    and one who adds up 'term' reach the same numbers, and the tallies agree with both."""
    base, rows, candidates = case
    result = kit.run(base, rows, candidates=candidates)
    for mode in result["modes"]:
        own = [entry for entry in result["trail"] if (entry["gene_id"], entry["base_moi"]) == (mode["gene_id"], mode["moi"])]
        for entry in own:
            if entry["decision"] != "counted":
                assert entry["term"] == 0 and entry["decision"] in ("covered", "zeroed", "not_counted", "not_assessable", "no_support")
            assert (entry["decision"] == "covered") == bool(entry["covered_by"]) == (entry["reason"] == "same_observation_counted_once")
        for line, detail in mode["lines"].items():
            counted = [entry for entry in own if entry["line"] == line and entry["decision"] == "counted"]
            assert detail["n_counted"] == len(counted)
            assert detail["sum"] == pytest.approx(math.fsum(entry["term"] for entry in counted), abs=TOL)
            assert detail["sum"] == pytest.approx(math.fsum(entry["term"] for entry in own if entry["line"] == line), abs=TOL)
        assert mode["decisions"] == {decision: sum(1 for entry in own if entry["decision"] == decision) for decision in mode["decisions"]}
        assert sum(mode["decisions"].values()) == len(own)
    assert sum(result["summary"]["evidence_rows_by_outcome"].values()) == len(rows)


@PROPERTY
@given(case=cases(max_rows=8), seed=st.integers(0, 10_000))
def test_the_result_does_not_depend_on_input_order(case, seed):
    """PLAN.md 7.4, order independence. contracts/README.md: 'The score does not depend on
    the order of rows in evidence.jsonl, of rows in base_scores.tsv, or of sources in a
    row.'"""
    base, rows, candidates = case
    rng = random.Random(seed)
    shuffled_base = base[:]
    rng.shuffle(shuffled_base)
    shuffled_rows = copy.deepcopy(rows)
    rng.shuffle(shuffled_rows)
    for row in shuffled_rows:
        rng.shuffle(row["sources"])
        rng.shuffle(row["basis"])
    assert snapshot_of(kit.run(base, rows, candidates=candidates)) == snapshot_of(kit.run(shuffled_base, shuffled_rows, candidates=candidates))


@PROPERTY
@given(case=cases(), added=st.lists(evidence_rows(sign="not_assessable") | evidence_rows(sign="zero"), min_size=1, max_size=4))
def test_not_assessable_is_never_negative_and_a_zero_row_changes_nothing(case, added):
    """PLAN.md 7.4: 'Not assessable is never negative.' contracts/README.md, 'Combining
    rows within a line': 'a row with value 0 changes nothing'."""
    base, rows, candidates = case
    before = kit.run(base, rows, candidates=candidates)
    after = kit.run(base, rows + numbered(added, "added"), candidates=candidates)
    assert kit.mode_scores(after) == kit.mode_scores(before)
    assert kit.mode_logits(after) == kit.mode_logits(before)
    for entry in after["trail"]:
        if entry["evidence_id"].startswith("added"):
            assert entry["term"] == 0 and entry["decision"] in ("not_assessable", "no_support", "not_joined")


@PROPERTY
@given(base=base_tables(), rows=st.lists(evidence_rows(sign="not_assessable"), max_size=6))
def test_evidence_that_is_only_not_assessable_leaves_every_base_where_it_was(base, rows):
    result = kit.run(base, numbered(rows))
    for mode in result["modes"]:
        assert mode["score_logit"] == mode["base_logit"]
        assert mode["score"] == pytest.approx(mode["base"], rel=1e-9)
        assert mode["d"] == {"rna": 0, "literature": 0, "expression": 0}


def _recheck_scenario() -> dict:
    """The scenario of the re-check of 6 December 2026 (finding 1). Gene 1 is scored as AD
    on variant B (base 0.5, SpliceAI 0.6) and as AR on variants A and C. One RNA row
    against, AD, variant B, cites table T and is counted: AD falls to 0.325. One RNA row
    for, AR, variant A, cites the same T."""
    base = [kit.base_row(moi="AD", variants=(B,), score=0.5), kit.base_row(moi="AR", variants=(A, C))]
    against = kit.evidence_row("r0", "observed_outlier", moi="AD", variants=[B], tier="moderate", value=-0.5, sources=[kit.outlier_source("L1"), kit.candidates_source()])
    row_for = kit.evidence_row("x", "observed_outlier", moi="AR", variants=[A], tier="strong", value=1.0, sources=[kit.outlier_source("L2")])
    return {"case": (base, [against], kit.candidate_rows(base, {B: 0.6})), "about_a": [row_for]}


VARIANT_LINES = ("same_variant", "similar_variants", "observed_outlier")


def _about_a_leaves_the_other_base_rows(base: list[dict], rows: list[dict], candidates: list[dict], about_a: list[dict]) -> int:
    """The check of 'Evidence about one variant', with its one exception. Returns how many
    rows against the rows about A voided, so a caller can tell that the exception was met.

    For every base row that does not hold A, the logit of the score with the rows about A
    equals that of a run without them and without the rows against that they void. Where
    they void nothing, that is the run without them. A voided row is an RNA row against of
    the gene of a row for about A, citing the same outlier table; nothing else is excepted,
    and no row about A is ever counted on a base row that does not hold A."""
    rows = [row for row in rows if A not in row["variant_keys"] or row["line"] not in VARIANT_LINES]
    about_a = numbered([{**row, "variant_keys": [A]} for row in about_a], "a")
    changed = [{**row, "value": row["value"] / 2} for row in about_a[:-1]]
    without = kit.run(base, rows, candidates=candidates)
    other_rows = [(row["gene_id"], row["moi"]) for row in base if A not in row["variant_keys"]]
    n_voided = 0
    for added in (about_a, changed):
        own = {row["evidence_id"]: row for row in added}
        result = kit.run(base, rows + added, candidates=candidates)
        # The rows against, not about A, that a call about A voids. (The mark is on both
        # rows of a conflict: a row for that is marked by a row against about A is not
        # voided, and stays in the reference run.)
        calls = {name for name, row in own.items() if row["value"] > 0}
        against = {row["evidence_id"] for row in rows if row["value"] < 0}
        voided = {entry["evidence_id"]: set(entry["conflicts_with"]) & calls for entry in result["trail"] if entry["evidence_id"] in against and set(entry["conflicts_with"]) & calls}
        for row in rows:
            for name in voided.get(row["evidence_id"], ()):
                # The exception and nothing wider: an RNA row against, voided by a call in
                # its gene that cites its outlier table.
                assert row["line"] == "observed_outlier" == own[name]["line"] and own[name]["gene_id"] == row["gene_id"]
                assert _tables(own[name]) & _tables(row)
        for entry in result["trail"]:
            if entry["evidence_id"] in voided:
                assert (entry["decision"], entry["term"]) in (("not_counted", 0), ("not_joined", 0))
            if entry["evidence_id"] in own and (entry["gene_id"], entry["base_moi"]) in other_rows:
                assert entry["decision"] != "counted" and entry["term"] == 0
        reference = kit.run(base, [row for row in rows if row["evidence_id"] not in voided], candidates=candidates) if voided else without
        for key in other_rows:
            assert kit.mode_logits(result)[key] == kit.mode_logits(reference)[key]
            if not voided:
                assert kit.mode_scores(result)[key] == kit.mode_scores(without)[key]
            # The base row never receives the row for: it is at most where it would be had
            # the voided rows against never been written.
            assert kit.mode_logits(result)[key] >= kit.mode_logits(without)[key] - TOL
            assert kit.mode_logits(result)[key] <= kit.mode_logits(kit.run(base, [row for row in rows if not (row["line"] == "observed_outlier" and row["value"] < 0)], candidates=candidates))[key] + TOL
        n_voided += len(voided)
    return n_voided


def _tables(row: dict) -> set[str]:
    return {source["sha256"] for source in row["sources"] if source.get("contract") == "outliers/0.9"}


@PROPERTY
@example(**_recheck_scenario())
@given(case=cases(), about_a=st.lists(evidence_rows(lines=VARIANT_LINES), min_size=1, max_size=4))
def test_evidence_about_one_variant_never_moves_a_base_row_that_rests_on_another(case, about_a):
    """contracts/README.md, 'Evidence about one variant': 'adding, removing or changing a
    row about variant A leaves every base row that does not hold A unchanged. One
    exception, a correction and not evidence carried across: an RNA row for a gene voids
    every RNA row against that gene citing the same outlier table (by checksum), whatever
    variant or mode each names [...] The other variant's base row returns to what it was
    without the row against; it never receives the row for'.

    The pinned example is the scenario of the re-check: under the property as first
    written (no exception) it failed, 0.5 against 0.3247."""
    _about_a_leaves_the_other_base_rows(*case, about_a)


def test_the_scenario_of_the_re_check_is_the_exception_and_nothing_more():
    """Known answer of the re-check: AD on variant B at base 0.5 falls to 0.325 under the
    row against (half of moderate: odds 1 / 350^(1/8), 0.3247), and returns to 0.5, not
    above, when a row for variant A cites the same table."""
    scenario = _recheck_scenario()
    base, rows, candidates = scenario["case"]
    row_for = {**scenario["about_a"][0], "evidence_id": "a0"}
    key = (G1, "AD")
    assert kit.mode_scores(kit.run(base, rows, candidates=candidates))[key] == pytest.approx(1 / (1 + 350 ** (1 / 8)))
    both = kit.run(base, rows + [row_for], candidates=candidates)
    assert kit.mode_scores(both)[key] == 0.5
    assert _by_id(both)["r0"]["conflicts_with"] == ["a0"]
    assert _about_a_leaves_the_other_base_rows(base, rows, candidates, [row_for]) == 1


@st.composite
def cross_variant_cases(draw):
    """The shape the exception is about, built on purpose: one or two genes, each scored
    as AD on variant B and as AR on variants A and C; RNA rows against variants B and C
    (at least one of the first gene), on the table of the calls or on a second one; other
    rows about B and C; and rows about A, at least one of them a call in the first gene."""
    base = [kit.base_row(gene=gene, moi=moi, variants=variants, score=draw(st.sampled_from([1.3e-07, 0.05, 0.5, 0.9131]))) for gene in range(1, draw(st.integers(1, 2)) + 1) for moi, variants in (("AD", (B,)), ("AR", (A, C)))]
    against = st.lists(evidence_rows(sign="against", lines=("observed_outlier",)), max_size=2)
    rows = [draw(evidence_rows(sign="against", lines=("observed_outlier",), gene=1))] + draw(against) + draw(st.lists(evidence_rows(lines=VARIANT_LINES), max_size=3))
    rows = numbered([row if A not in row["variant_keys"] else {**row, "variant_keys": [draw(st.sampled_from([B, C]))]} for row in draw(st.permutations(rows))])
    candidates = kit.candidate_rows(base, {variant: draw(st.sampled_from([0.6, 0.9])) for variant in (B, C)})
    about_a = draw(st.lists(evidence_rows(lines=VARIANT_LINES), max_size=2)) + [draw(evidence_rows(sign="for", lines=("observed_outlier",), gene=1))]
    return base, rows, candidates, draw(st.permutations(about_a))


def test_a_call_about_one_variant_voids_rows_against_another_and_gives_it_nothing():
    """The same check on cases built so that the exception is met often: the first
    property draws it rarely (the re-check found it passing by luck at 40 examples). The
    examples are drawn in a fixed order, so the count of cases that met the exception is
    the same on every run; a property that never met it would say nothing about it."""
    voided = []

    @settings(PROPERTY, derandomize=True, database=None)
    @given(case=cross_variant_cases())
    def check(case):
        voided.append(_about_a_leaves_the_other_base_rows(*case))

    check()
    assert sum(1 for count in voided if count) * 4 >= len(voided), f"{sum(1 for count in voided if count)} of {len(voided)} cases voided a row against"


@PROPERTY
@given(case=cases(), row=evidence_rows(lines=("observed_outlier",)), other=st.sampled_from([A, B, C]))
def test_duplicating_an_rna_row_under_another_variant_never_changes_a_base_row_it_reached(case, row, other):
    """contracts/README.md, 'One observation, several rows': 'duplicating an RNA row under
    the candidate's other variant never changes a base row's score, up or down.' Stated
    for every base row the original row was counted on. A gene-level observation written
    once per variant joins each variant's own base row by design: a base row that rests on
    the other variant alone receives the observation through the duplicate, for the first
    time, and is not part of this property."""
    base, rows, candidates = case
    assume(row["value"] != 0 and other != row["variant_keys"][0])
    original = {**row, "evidence_id": "original"}
    duplicate = {**copy.deepcopy(row), "evidence_id": "duplicate", "variant_keys": [other]}
    before = kit.run(base, rows + [original], candidates=candidates)
    after = kit.run(base, rows + [original, duplicate], candidates=candidates)
    reached = {(e["gene_id"], e["base_moi"]) for e in before["trail"] if e["evidence_id"] == "original" and e["decision"] == "counted"}
    for key in reached:
        assert kit.mode_logits(after)[key] == pytest.approx(kit.mode_logits(before)[key], abs=TOL)


@PROPERTY
@given(case=cases(max_rows=10))
def test_no_line_exceeds_its_cap_for_the_number_of_counted_rows(case):
    """contracts/README.md, 'Combining rows within a line': 'the line's term never exceeds
    the line's cap for the number of counted rows'. Also PLAN.md 7.2's modality caps and
    7.1's total cap."""
    base, rows, candidates = case
    result = kit.run(base, rows, candidates=candidates)
    for mode in result["modes"]:
        for line, detail in mode["lines"].items():
            caps = DEFAULTS["lines"][line]["cap_for_by_count"]
            allowed = LN[caps[min(detail["n_positive"], len(caps)) - 1]] if detail["n_positive"] else 0
            against = DEFAULTS["lines"][line]["cap_against"]
            assert -(LN[against] if against else 0) - TOL <= detail["term"] <= allowed + TOL
        for modality, cap in DEFAULTS["modalities"].items():
            low = -(LN[cap["cap_against"]] if cap["cap_against"] else 0)
            assert low - TOL <= mode["d"][modality] <= LN[cap["cap_for"]] + TOL
        assert mode["lines"]["model_organism"]["term"] + mode["lines"]["gene_function"]["term"] <= LN["moderate"] + TOL or mode["group_capped"] == ["models_and_function"]
        assert mode["score_logit"] - mode["base_logit"] <= LN["very_strong"] + 1e-6
        assert 0 <= mode["score"] <= 1 and math.isfinite(mode["score"]) and math.isfinite(mode["score_logit"])


# Bases as a real run holds them: Exomiser's JSON is not rounded, so most are far below
# 0.0001 (contracts/README.md, 'The combined score as base': 123 of 264 rows, smallest
# 1.3e-07), a few are above 0.9999, and some are exactly 0 or 1.
BASES = st.one_of(st.just(0.0), st.just(1.0), st.floats(0, 1e-4, exclude_min=True), st.floats(0.9999, 1, exclude_max=True), st.floats(0, 1))


def _told_apart(low: float, high: float) -> bool:
    """Whether two bases differ by more than a float logit can lose: an exact 0 or 1
    against anything else, or a relative difference of a billionth on either side."""
    return low == 0 or high == 1 or high >= low * (1 + 1e-9) or (1 - low) >= (1 - high) * (1 + 1e-9)


@given(low=BASES, high=BASES)
def test_every_base_has_a_finite_logit_and_the_order_of_bases_is_strict(low, high):
    """contracts/README.md, 'A base of 0 or 1': 'the result is finite for every base from 0
    to 1, and the order of bases is kept.' Kept strictly: no two bases are moved onto one
    value, as a clamp to [0.0001, 0.9999] did for every base below 0.0001."""
    assume(low != high)
    low, high = sorted((low, high))
    a, b = scoring.base_logit(low, DEFAULTS), scoring.base_logit(high, DEFAULTS)
    assert math.isfinite(a) and math.isfinite(b)
    assert a <= b
    if _told_apart(low, high):
        assert a < b


@given(base=st.floats(0, 1, exclude_min=True, exclude_max=True) | st.floats(0, 1e-4, exclude_min=True) | st.floats(0.9999, 1, exclude_max=True))
def test_a_base_strictly_inside_0_and_1_is_used_as_it_is(base):
    """No base above 0 and below 1 is moved: its logit is ln(base) - ln(1 - base), computed
    here apart from the code, and a run without evidence gives the base back."""
    assert scoring.base_logit(base, DEFAULTS) == pytest.approx(math.log(base) - math.log1p(-base), rel=1e-12, abs=1e-12)
    mode = kit.run([kit.base_row(score=base)], [])["modes"][0]
    assert mode["base"] == base and mode["base_at_bound"] is False
    assert mode["score"] == pytest.approx(base, rel=1e-9, abs=0)


@pytest.mark.parametrize(
    "rows, expected",
    [
        ([], 1.3e-07),
        ([("observed_outlier", "strong", None)], 2.43e-06),
        ([("observed_outlier", "strong", None), ("same_variant", "moderate", "999999901"), ("same_variant", "moderate", "999999902"), ("celltype_match", "supporting", None)], 4.55e-05),
    ],
)
def test_the_formula_on_a_base_below_one_in_ten_thousand(rows, expected):
    """PLAN.md 7.1 on the smallest base of the real run, 1.3e-07 (contracts/README.md, 'The
    combined score as base'). By hand, with odds 1.3e-07 / (1 - 1.3e-07): one strong line
    multiplies them by 350^(1/2) = 18.708, giving 2.432e-06; every cap reached multiplies
    them by 350, giving 4.550e-05; no evidence leaves 1.3e-07. A clamp to 0.0001 gave
    0.0338 with every cap reached and 0.0001, 769 times the base, with none."""
    evidence = [kit.evidence_row(f"e{n}", line, value=1.0, tier=tier, **({"sources": [kit.source(identifier=pmid)]} if pmid else {})) for n, (line, tier, pmid) in enumerate(rows)]
    result = kit.run([kit.base_row(score=1.3e-07)], evidence)
    assert float(f"{kit.gene_scores(result)[G1]:.3g}") == expected


def test_a_base_of_exactly_0_or_1_is_placed_beyond_every_other_base_by_a_named_default():
    """contracts/README.md, 'A base of 0 or 1': moved 'by a named default'. The default is
    a margin in log odds beyond the smallest base above 0, and beyond the largest below 1,
    that a float holds. A base of 0 then follows the formula's own limit: it stays below
    every score a report can print, whatever the evidence."""
    margin = DEFAULTS["base_bounds"]["margin_log_odds"]
    assert DEFAULTS["sources"]["base_bounds"].startswith("project prior")
    smallest, largest = math.ulp(0.0), math.nextafter(1.0, 0.0)
    assert scoring.base_logit(0.0, DEFAULTS) == pytest.approx(math.log(smallest) - margin)
    assert scoring.base_logit(1.0, DEFAULTS) == pytest.approx(math.log(largest) - math.log1p(-largest) + margin)
    assert scoring.base_logit(0.0, DEFAULTS) < scoring.base_logit(smallest, DEFAULTS)
    assert scoring.base_logit(largest, DEFAULTS) < scoring.base_logit(1.0, DEFAULTS)
    rows = [kit.evidence_row("e1", "observed_outlier", value=1.0, tier="strong"), kit.evidence_row("e2", "same_variant", value=1.0), kit.evidence_row("e3", "same_variant", value=1.0, sources=[kit.source(identifier="999999902")])]
    zero = kit.run([kit.base_row(score=0.0)], rows)["modes"][0]
    assert zero["base_at_bound"] is True and 0 <= zero["score"] < 1e-300
    assert zero["score_logit"] - zero["base_logit"] == pytest.approx(LN["very_strong"])
    one_ = kit.run([kit.base_row(score=1.0)], [kit.evidence_row("e1", "same_variant", value=-1.0, basis=["functional_assay_same_variant"])])["modes"][0]
    assert one_["base_at_bound"] is True and one_["score"] == pytest.approx(1.0)
    assert one_["score_logit"] - one_["base_logit"] == pytest.approx(-LN["supporting"])


@pytest.mark.parametrize("bad", [float("nan"), float("inf"), -0.1, 1.1, None, "0.5", True])
def test_a_base_that_is_no_probability_is_refused(bad):
    with pytest.raises(ValueError):
        scoring.base_logit(bad, DEFAULTS)


@PROPERTY
@given(scores=st.lists(BASES, min_size=2, max_size=5, unique=True), evidence=st.lists(evidence_rows(gene=1, lines=("gene_function", "model_organism", "celltype_match")), max_size=3))
def test_the_same_evidence_keeps_the_order_of_bases(scores, evidence):
    """Two genes with the same evidence rank as their bases do, strictly: the gene with
    the higher base is ranked first, also among bases below 0.0001 and above 0.9999."""
    base = [kit.base_row(gene=n, score=score) for n, score in enumerate(scores, start=1)]
    rows = numbered([{**row, "gene_id": kit.GENES[n][0], "gene_symbol": kit.GENES[n][1], "moi": "AD"} for n in range(1, len(scores) + 1) for row in evidence])
    result = kit.run(base, rows)
    final = kit.gene_scores(result)
    rank = {gene["gene_id"]: gene["rank"] for gene in result["genes"]}
    logits = {gene["gene_id"]: gene["score_logit"] for gene in result["genes"]}
    for first in base:
        for second in base:
            if first["combined_score"] < second["combined_score"]:
                assert final[first["gene_id"]] <= final[second["gene_id"]]
                assert rank[second["gene_id"]] < rank[first["gene_id"]]
                if _told_apart(first["combined_score"], second["combined_score"]):
                    assert logits[first["gene_id"]] < logits[second["gene_id"]]


# ---------------------------------------------- round 2: base rows at exactly 0 or 1


def test_base_rows_at_exactly_0_or_1_are_counted_and_the_run_warns():
    """Re-check of 6 December 2026, finding 3. A base of exactly 0 or 1 stays beyond every
    other base whatever the evidence, and a base file filled from Exomiser's rounded
    table holds many: contracts/README.md, 'The combined score as base', 'genes.tsv rounds
    to four decimals: 123 of 264 rows read 0.0000 there. The JSON is not rounded (smallest
    value 1.3e-07) and leaves out a key whose value is 0'. The run counts such rows and
    warns once; a base inside 0 and 1, however small, is not one of them."""
    base = [kit.base_row(gene=1, score=0.0), kit.base_row(gene=1, moi="AR", variants=(A, B), score=0.0), kit.base_row(gene=2, score=1.0), kit.base_row(gene=3, score=1.3e-07), kit.base_row(gene=4, score=math.nextafter(1.0, 0.0))]
    result = kit.run(base, [])
    assert (result["summary"]["base_rows_at_zero"], result["summary"]["base_rows_at_one"]) == (2, 1)
    assert len(result["warnings"]) == 1
    message = result["warnings"][0]
    assert "2 of 5 base rows" in message and "exactly 0" in message and "1 of 5" in message and "exactly 1" in message
    assert "genes.tsv" in message and "whatever the evidence" in message
    inside = kit.run(base[3:], [])
    assert (inside["summary"]["base_rows_at_zero"], inside["summary"]["base_rows_at_one"], inside["warnings"]) == (0, 0, [])


@pytest.mark.parametrize("score, said, unsaid", [(0.0, "a base of exactly 0", "a base of exactly 1"), (1.0, "a base of exactly 1", "a base of exactly 0")])
def test_the_warning_names_only_the_end_that_is_held(score, said, unsaid):
    message = kit.run([kit.base_row(score=score), kit.base_row(gene=2)], [])["warnings"][0]
    assert said in message and unsaid not in message and "1 of 2 base rows" in message
