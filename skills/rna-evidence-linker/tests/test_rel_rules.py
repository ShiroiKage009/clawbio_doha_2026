"""Tests of rel_rules.py: the splice-prediction classes, variant spans and the fit of an
outlier line to a candidate variant. Pure functions; no file is read."""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest
from hypothesis import example, given, settings
from hypothesis import strategies as st

SKILL_DIR = Path(__file__).resolve().parents[1]


def _load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


rules = _load("rel_rules")
rel = _load("rna_evidence_linker")
DEFAULTS = {k: v["value"] for k, v in json.loads((SKILL_DIR / "rel_defaults.json").read_text()).items() if not k.startswith("_")}


def _cfg() -> dict:
    """The defaults as decide() receives them: read-support scopes and the splice-score name filled in."""
    return rel._resolve(rel.load_defaults(None))


# ------------------------------------------------------- known answers (PLAN 5.2)


@pytest.mark.parametrize(
    ("score", "expected"),
    [(0.2, "candidate"), (0.21, "candidate"), (0.74, "candidate"), (1.0, "candidate"),
     (0.1, "argues_against"), (0.0, "argues_against"), (0.05, "argues_against"),
     (0.15, "indeterminate"), (0.19999, "indeterminate"), (0.10001, "indeterminate"),
     (None, "not_scored")],
)
def test_splice_classes_follow_walker_2023_as_plan_quotes_it(score, expected):
    """PLAN.md 5.2, skill 9, quoting Walker 2023 (https://doi.org/10.1016/j.ajhg.2023.06.002):
    'A splicing candidate is a variant with SpliceAI of 0.2 or more; 0.1 or less argues
    against a splice effect.' Both ends are inclusive in the plan's wording ('or more',
    'or less'). An empty score is 'not scored' (contracts/README.md, 'Missing values')."""
    assert rules.splice_class(score, 0.2, 0.1) == expected


def test_defaults_carry_the_plan_thresholds():
    """The defaults file holds PLAN.md 5.2's numbers, not ones typed elsewhere."""
    assert DEFAULTS["splice_candidate_min"] == 0.2
    assert DEFAULTS["splice_against_max"] == 0.1


@given(st.floats(0, 1, allow_nan=False))
def test_splice_class_is_monotone_in_the_score(score):
    order = {"argues_against": 0, "indeterminate": 1, "candidate": 2}
    lower = rules.splice_class(score, 0.2, 0.1)
    higher = rules.splice_class(min(1.0, score + 0.05), 0.2, 0.1)
    assert order[higher] >= order[lower]


@given(st.sampled_from([float("nan"), float("inf"), float("-inf")]))
def test_a_non_finite_score_is_never_a_confident_class(score):
    assert rules.splice_class(score, 0.2, 0.1) == "not_scored"


# --------------------------------------------------------------- variant spans


@pytest.mark.parametrize(
    ("key", "span"),
    [("1-12345-A-G", ("1", 12345, 12345)),
     ("7-76069617-TG-T", ("7", 76069617, 76069618)),
     ("2-100-C-CA", ("2", 100, 100)),
     ("2-20500-25000-N-<DEL>", ("2", 20500, 25000)),
     ("MT-3460-G-A", ("MT", 3460, 3460))],
)
def test_variant_span_covers_the_ref_allele(key, span):
    """Span of the REF allele, 1-based and inclusive (VCF positions, contracts/README.md
    'Variant key'); a symbolic allele spans POS to END."""
    assert rules.variant_span(key) == span


def test_variant_span_of_nothing_is_nothing():
    assert rules.variant_span(None) is None
    assert rules.variant_span("not-a-key") is None


# ------------------------------------------- a variant and a junction's two ends


def test_junction_fit_measures_from_the_ends_not_the_span():
    """Final review, finding 1: a FRASER junction is an intron-sized range (median 34 kb in
    the real smoke-run table, up to 2.4 Mb), so 'inside the span' is not 'near'. A variant
    is at an end when it lies within the flank of the junction's first or last base."""
    span = rules.variant_span("1-1000100-A-G")
    assert rules.junction_fit(span, "1", 1_000_000, 1_000_500, 250) == ("end", 100)
    assert rules.junction_fit(span, "1", 999_500, 1_000_000, 250) == ("end", 100)
    assert rules.junction_fit(span, "1", 1_000_350, 1_002_000, 250) == ("end", 250)
    assert rules.junction_fit(span, "1", 1_000_351, 1_002_000, 250) is None
    # deep inside a long junction: 50,100 bases from the nearer end
    assert rules.junction_fit(span, "1", 950_000, 3_400_000, 250) == ("inside", 50_100)
    assert rules.junction_fit(span, "2", 1_000_000, 1_000_500, 250) is None


def test_junction_fit_of_a_deletion_uses_its_whole_span():
    span = rules.variant_span("2-20500-25000-N-<DEL>")
    assert rules.junction_fit(span, "2", 24_000, 30_000, 0) == ("end", 0)  # the deletion removes the junction's first base
    assert rules.junction_fit(span, "2", 10_000, 90_000, 250) == ("inside", 10_500)


@given(st.sampled_from([None, float("nan"), float("inf")]), st.sampled_from(["start", "end", "contig"]))
def test_junction_fit_of_a_missing_position_is_nothing(bad, which):
    args = {"contig": "1", "start": 1000, "end": 2000}
    args[which] = None if which == "contig" else bad
    assert rules.junction_fit(rules.variant_span("1-1500-A-G"), args["contig"], args["start"], args["end"], 250) is None
    assert rules.junction_fit(None, "1", 1000, 2000, 250) is None


@given(st.integers(1_000, 10_000_000), st.sampled_from(["A", "CT", "GAT"]), st.integers(0, 3000), st.integers(1, 3_000_000), st.integers(0, 1000), st.booleans())
@example(pos=5000, ref="A", distance=250, width=1, flank=250, before=True)
@example(pos=5000, ref="A", distance=251, width=2_000_000, flank=250, before=False)
def test_junction_fit_depends_only_on_the_distance_to_the_nearer_end(pos, ref, distance, width, flank, before):
    """With one end of the junction ``distance`` bases from the variant's span and the
    other end farther away on the same side, the variant is at an end exactly when
    distance <= flank, whatever the junction's width; and never on another contig."""
    span = rules.variant_span(f"1-{pos}-{ref}-{'G' if ref[0] != 'G' else 'C'}")
    _, v_start, v_end = span
    if before:  # the junction lies wholly before the variant
        end = v_start - distance
        start = end - width + 1
        if start < 1 or distance == 0:
            return
    else:
        start = v_end + distance
        end = start + width - 1
    fit = rules.junction_fit(span, "1", start, end, flank)
    if distance <= flank:
        assert fit == ("end", distance)
    else:
        assert fit is None
    assert rules.junction_fit(span, "2", start, end, flank) is None


@given(st.integers(0, 5000), st.integers(0, 5000), st.integers(0, 600))
def test_junction_fit_never_improves_with_distance(near_by, farther, flank):
    """Moving a junction away from the variant never turns 'no fit' into a fit or 'inside'
    into 'at an end'."""
    order = {None: 0, "inside": 1, "end": 2}
    span = rules.variant_span("1-100000-A-G")
    d1, d2 = sorted((near_by, farther))
    first = rules.junction_fit(span, "1", 100_000 + d1, 100_000 + d1 + 400, flank)
    second = rules.junction_fit(span, "1", 100_000 + d2, 100_000 + d2 + 400, flank)
    assert order[second and second[0]] <= order[first and first[0]]


# -------------------------------------------------------- expression direction


def _candidate(consequence=None, key="1-100-A-G", score=None):
    return {"variant_key": key, "consequence": consequence, "spliceai_score": score}


def test_lower_expression_fits_a_truncating_variant_only():
    assert rules.expression_fits(-4.0, _candidate("stop_gained"), DEFAULTS)
    assert rules.expression_fits(-4.0, _candidate("frameshift_truncation"), DEFAULTS)
    assert not rules.expression_fits(-4.0, _candidate("missense_variant"), DEFAULTS)
    assert not rules.expression_fits(4.0, _candidate("stop_gained"), DEFAULTS)


def test_lower_expression_fits_a_splicing_candidate_and_a_deletion():
    assert rules.expression_fits(-3.0, _candidate("missense_variant", score=0.2), DEFAULTS)
    assert not rules.expression_fits(-3.0, _candidate("missense_variant", score=0.19), DEFAULTS)
    assert rules.expression_fits(-3.0, _candidate(None, key="2-20500-25000-N-<DEL>"), DEFAULTS)


def test_higher_expression_fits_a_duplication():
    assert rules.expression_fits(3.0, _candidate(None, key="2-20500-25000-N-<DUP>"), DEFAULTS)
    assert not rules.expression_fits(-3.0, _candidate(None, key="2-20500-25000-N-<DUP>"), DEFAULTS)


@given(st.sampled_from([None, float("nan"), 0.0]))
def test_no_direction_fits_nothing(effect):
    assert not rules.expression_fits(effect, _candidate("stop_gained"), DEFAULTS)


def test_every_configured_consequence_is_a_jannovar_term():
    """The consequence lists name only strings Jannovar 0.41 writes, as the candidates
    schema lists them (x-jannovar-terms): a typo would silently never match."""
    schema = json.loads((SKILL_DIR / "schemas" / "candidates.schema.json").read_text())
    terms = set(schema["properties"]["consequence"]["x-jannovar-terms"])
    for name in ("expression_down_consequences", "expression_up_consequences"):
        assert set(DEFAULTS[name]) <= terms, set(DEFAULTS[name]) - terms


def test_every_read_support_statistic_is_marked_in_the_outlier_schema():
    """A row against records each statistic with the scope the outlier table marks it with
    (x-read-support); the defaults hold one at gene level and one at junction level."""
    schema = json.loads((SKILL_DIR / "schemas" / "outliers.schema.json").read_text())
    scopes = [schema["properties"][entry["statistic"]].get("x-read-support") for entry in DEFAULTS["read_support"]]
    assert None not in scopes
    assert "gene" in scopes and "junction" in scopes


def test_splice_effect_consequences_are_jannovar_terms():
    schema = json.loads((SKILL_DIR / "schemas" / "candidates.schema.json").read_text())
    terms = set(schema["properties"]["consequence"]["x-jannovar-terms"])
    assert DEFAULTS["splice_effect_consequences"] and set(DEFAULTS["splice_effect_consequences"]) <= terms


def test_tier_caps_come_from_the_defaults_and_name_schema_tiers():
    """Final review, finding 8: the caps of PLAN.md 7.2 (strong for, moderate against) are
    in the defaults file, with the order of the tiers; every name is a tier of the
    evidence-row schema."""
    schema = json.loads((SKILL_DIR / "schemas" / "evidence-row.schema.json").read_text())
    caps = DEFAULTS["tier_caps"]
    assert set(caps["order"]) == set(schema["$defs"]["tier"]["enum"])
    assert caps["for"] == "strong" and caps["against"] == "moderate"


# ------------------------------------------------------------ decide, on typed rows

GENE = ("HGNC:99999901", "FAKE1", "ENSG99999999901")
OTHER = ("HGNC:99999902", "FAKE2", "ENSG99999999902")
POS = 1_000_100


def cand(key: str | None = f"1-{POS}-A-G", score=0.5, consequence="splice_region_variant", symbol=GENE[1]) -> dict:
    return {"case_id": "C1", "gene_id": GENE[0], "ensembl_gene_id": GENE[2], "gene_symbol": symbol, "moi": "AD", "variant_key": key,
            "consequence": consequence if key else None, "spliceai_score": score if key else None}


def line(kind: str = "splicing", called: bool = False, gene=GENE, **kw) -> dict:
    row = {"sample_role": "proband", "sample_id": "P1", "gene_mapped": True, "gene_id": gene[0], "gene_symbol": gene[1], "ensembl_gene_id": gene[2],
           "other_gene_names": [], "outlier_type": kind, "is_outlier": called, "padj_used": "padj", "padj_cutoff": 0.05, "effect_cutoff": None,
           "contig": None, "start": None, "end": None, "variant_key": None, "effect_size": None, "effect_metric": None,
           "junction_counts": None, "junction_total_counts": None, "gene_split_reads": None}
    if kind == "splicing":
        row.update(padj_used="padj_gene", padj_cutoff=0.1, effect_cutoff=0.3, effect_metric="deltaPsi", effect_size=-0.4 if called else 0.01,
                   contig="1", start=1_000_000, end=1_000_500, junction_counts=10, junction_total_counts=40, gene_split_reads=500)
    elif kind == "expression":
        row.update(effect_metric="zScore", effect_size=-4.0 if called else 0.2)
    else:
        row.update(effect_cutoff=0.8, effect_metric="altRatio", effect_size=0.95 if called else 0.5, contig="1", start=POS, end=POS, variant_key=f"1-{POS}-A-G")
    row.update(kw)
    return row


def pairs(*rows: dict) -> list[tuple[str, dict]]:
    return [(f"line {number}: " + json.dumps(row, sort_keys=True), row) for number, row in enumerate(rows)]


def decide(candidate: dict, *rows: dict, blood: str | None = "expressed", **config) -> list:
    cfg = {**_cfg(), **config}
    return rules.decide(candidate, pairs(*rows), {"blood_status": blood} if blood else None, cfg)


def only(decisions: list):
    assert len(decisions) == 1, decisions
    return decisions[0]


# Finding 1: evidence against needs reads at the junction, near one of its ends.


def test_a_covered_gene_with_a_tested_junction_at_the_variant_is_against():
    d = only(decide(cand(score=0.2), line(gene_split_reads=100, junction_total_counts=20)))
    assert (d.outcome, d.reason, d.value, d.tier) == ("negative", "covered_no_outlier_predicted", -0.5, "moderate")
    assert d.read_support == [{"statistic": "gene_split_reads", "scope": "gene", "cutoff": 100},
                              {"statistic": "junction_total_counts", "scope": "junction", "cutoff": 20}]


@pytest.mark.parametrize(("counts", "total"), [(0, 0), (None, None), (5, 19), (0, None)])
def test_a_junction_without_reads_is_not_assessable_and_never_against(counts, total):
    """Final review, finding 1: 73 of the 165 HG00106 rows of the real FRASER table have
    counts 0 and totalCounts 0. Such a line shows no splicing test at the variant, however
    many split reads the gene has."""
    d = only(decide(cand(score=0.9), line(gene_split_reads=5000, junction_counts=counts, junction_total_counts=total)))
    assert (d.outcome, d.reason, d.value, d.tier) == ("not_assessable", "junction_under_covered", 0, None)
    assert "never evidence against" in d.not_assessable_reason


def test_a_junction_over_the_span_limit_is_not_assessable_even_with_reads_at_its_end():
    """Final review, finding 1: lines 535 to 559 of the real table report one junction of
    2,445,977 bases under 25 gene names. A junction longer than junction_max_span_bp is not
    read as a test of one gene's splicing."""
    assert DEFAULTS["junction_max_span_bp"] == 100_000
    wide = line(start=1_000_000, end=1_000_000 + 100_000)  # 100,001 bases
    d = only(decide(cand(score=0.9), wide))
    assert (d.outcome, d.reason, d.value) == ("not_assessable", "junction_too_long", 0)
    at_limit = line(start=1_000_000, end=1_000_000 + 99_999)  # 100,000 bases
    assert only(decide(cand(score=0.9), at_limit)).outcome == "negative"
    mega = line(start=1_000_000, end=3_445_976, junction_total_counts=585)
    assert only(decide(cand(score=0.9), mega)).reason == "junction_too_long"


def test_a_variant_deep_inside_a_junction_is_not_near_it():
    """Span overlap is not nearness: 50,100 bases into a megabase junction."""
    mega = line(start=950_000, end=3_400_000)
    d = only(decide(cand(score=0.9), mega))
    assert (d.outcome, d.reason, d.value) == ("not_assessable", "junction_not_near", 0)
    assert "50100 bases" in d.rationale


@pytest.mark.parametrize(("offset", "outcome"), [(250, "negative"), (251, "not_assessable"), (-250, "negative"), (-251, "not_assessable")])
def test_the_flank_decides_at_either_end(offset, outcome):
    """The junction's first base ``offset`` bases after (or, negative, its last base before)
    the variant: 250 is near, 251 is not."""
    junction = line(start=POS + offset, end=POS + offset + 800) if offset > 0 else line(start=POS + offset - 800, end=POS + offset)
    assert only(decide(cand(score=0.9), junction)).outcome == outcome


def test_one_line_must_meet_every_requirement():
    """A covered line far away and a near line without reads do not add up."""
    far = line(start=2_000_000, end=2_000_400, gene_split_reads=900, junction_total_counts=90)
    near_empty = line(start=1_000_000, end=1_000_500, gene_split_reads=900, junction_total_counts=0)
    assert only(decide(cand(score=0.9), far, near_empty)).outcome == "not_assessable"


# Finding 2: a call under another gene name or at the same junction.


def test_a_call_under_the_tools_symbol_blocks_when_the_candidate_symbol_differs():
    """Final review, finding 2: the candidate is matched by Ensembl identifier and carries
    the symbol NEW1; the tool's annotation calls the gene OLD1. A called line of another
    gene that lists OLD1 among its other names, for the same junction, must block."""
    own = line(gene_symbol="OLD1")
    called_other = line(called=True, gene=OTHER, other_gene_names=["OLD1"])
    d = only(decide(cand(score=0.9, symbol="NEW1"), own, called_other))
    assert d.outcome == "not_assessable" and d.value == 0
    assert d.reason == "called_under_other_name"
    assert [row["gene_symbol"] for _, row in d.outlier_lines] == ["FAKE2"]


def test_a_call_at_the_same_junction_under_another_gene_blocks():
    """The real table reports one junction under two genes with different gene-level
    p-values (lines 154 and 155: RN7SL109P and URB1), so one can be called and not the other."""
    own = line()
    called_other = line(called=True, gene=OTHER)
    d = only(decide(cand(score=0.9), own, called_other))
    assert (d.outcome, d.reason, d.value) == ("not_assessable", "called_same_junction_other_gene", 0)
    elsewhere = line(called=True, gene=OTHER, start=5_000_000, end=5_000_400)
    assert only(decide(cand(score=0.9), own, elsewhere)).outcome == "negative"


def test_an_unmapped_call_under_the_tools_symbol_blocks():
    own = line(gene_symbol="OLD1")
    unmapped = line("expression", True, gene_mapped=False, gene_id=None, ensembl_gene_id=None, gene_symbol="OLD1")
    d = only(decide(cand(score=0.9, symbol="NEW1"), own, unmapped))
    assert d.outcome == "not_assessable" and d.reason == "called_under_other_name"


# Finding 3: a positive splicing row fits position and predicted effect.


def test_a_called_junction_end_at_a_predicted_variant_is_full_support():
    """PLAN.md 7.2: full support (+1) is an outlier 'that fits the candidate variant's
    position and predicted effect'; the cap for is strong."""
    d = only(decide(cand(score=0.2), line(called=True)))
    assert (d.outcome, d.reason, d.value, d.tier) == ("positive", "called_splicing", 1.0, "strong")


def test_a_canonical_splice_consequence_is_a_predicted_effect_without_a_score():
    """Walker 2023 calibrated the 0.2 threshold on variants outside the donor/acceptor
    +/-1,2 dinucleotides (its Table 3, PP3: 'only use for variants located outside of the
    donor/acceptor +/-1,2 dinucleotide positions'); the annotator's own canonical-site
    consequence is the prediction there, and indels arrive unscored."""
    d = only(decide(cand(score=None, consequence="splice_donor_variant"), line(called=True)))
    assert (d.reason, d.value, d.tier) == ("called_splicing", 1.0, "strong")


@pytest.mark.parametrize("score", [None, 0.0, 0.1, 0.19])
def test_a_fit_on_position_alone_is_half_support(score):
    """Final review, finding 3: position alone is not the full cap. Observed RNA evidence
    still outranks prediction (PLAN.md 5.2), so a low or missing score does not veto."""
    d = only(decide(cand(score=score, consequence="missense_variant"), line(called=True)))
    assert (d.outcome, d.reason, d.value, d.tier) == ("positive", "called_splicing_position_only", 0.5, "strong")


def test_inside_a_called_junction_fits_only_with_a_predicted_effect():
    inside = line(called=True, start=990_000, end=1_020_000)  # nearer end 10,100 bases away
    d = only(decide(cand(score=0.6), inside))
    assert (d.outcome, d.reason, d.value, d.tier) == ("positive", "called_splicing_inside_junction", 0.5, "strong")
    d = only(decide(cand(score=0.0, consequence="missense_variant"), inside))
    assert (d.outcome, d.reason, d.value) == ("no_effect", "called_not_fitting", 0)


def test_a_long_called_junction_gives_a_missense_variant_inside_it_nothing():
    """Final review, finding 3: one called junction of 2.4 Mb must not give every missense
    candidate in its span a row at the cap."""
    mega = line(called=True, start=900_000, end=3_345_976)
    d = only(decide(cand(score=0.0, consequence="missense_variant"), mega))
    assert (d.outcome, d.reason, d.value, d.tier) == ("no_effect", "called_not_fitting", 0, None)
    # not even with a predicted effect: containment in a junction over the span limit is no positional fit
    assert only(decide(cand(score=0.9), mega)).outcome == "no_effect"
    # at its end, position and prediction both fit, whatever its length
    at_end = line(called=True, start=POS + 50, end=3_345_976)
    assert only(decide(cand(score=0.9), at_end)).value == 1.0


# Finding 8: a called line that lacks the value the comparison needs.


def test_a_called_expression_line_without_a_direction_cannot_be_compared():
    """A called expression outlier with no effect_size has no direction. For a variant
    whose predicted effect has one, 'looked, nothing found' would be a confident result
    from a missing value (PLAN.md 7.4): the row is not assessable. For a variant that no
    expression change fits, the direction decides nothing and the row stays assessed."""
    no_direction = line("expression", True, effect_size=None, effect_metric=None)
    d = only(decide(cand(score=None, consequence="stop_gained"), no_direction))
    assert (d.outcome, d.reason, d.value) == ("not_assessable", "called_not_comparable", 0)
    d = only(decide(cand(score=None, consequence="missense_variant"), no_direction))
    assert (d.outcome, d.reason, d.value) == ("no_effect", "called_not_fitting", 0)
    # a second called line that does fit still counts
    decisions = decide(cand(score=0.9, consequence="stop_gained"), no_direction, line(called=True))
    assert [d.reason for d in decisions] == ["called_splicing"]


def test_a_called_splicing_line_without_a_position_cannot_be_compared():
    d = only(decide(cand(score=0.9), line(called=True, contig=None, start=None, end=None)))
    assert (d.outcome, d.reason) == ("not_assessable", "called_not_comparable")


# Finding 4: the called lines of a gene-only candidate are carried by the row.


def test_a_gene_only_candidate_carries_its_called_lines():
    decisions = decide(cand(key=None), line("expression", True), line(called=True), line("expression", False, gene=OTHER))
    d = only(decisions)
    assert (d.outcome, d.reason) == ("not_assessable", "no_variant")
    assert sorted(row["outlier_type"] for _, row in d.outlier_lines) == ["expression", "splicing"]
    assert "2 called outlier line(s)" in d.rationale


# Finding 6: no blood measurement.


@pytest.mark.parametrize("status", [None, "unknown"])
def test_unknown_blood_status_with_enough_reads_is_assessable(status):
    """The decision recorded in rel_defaults.json (against_when_blood_unknown): the
    proband's own reads show the gene in this sample; the reference only forbids."""
    assert only(decide(cand(score=0.9), line(), blood=status)).outcome == "negative"
    d = only(decide(cand(score=0.9), line(), blood=status, against_when_blood_unknown=False))
    assert (d.outcome, d.reason) == ("not_assessable", "blood_unknown")
    assert only(decide(cand(score=0.9), line(), blood="expressed", against_when_blood_unknown=False)).outcome == "negative"


# ------------------------------------------------------- properties of decide

SCORES = [None, 0.0, 0.1, 0.19, 0.2, 0.9]
STARTS = [-300_000, -2_000, -900, -251, -250, -100, 0, 100, 250, 251, 5_000]
WIDTHS = [1, 300, 5_000, 100_000, 100_001, 2_500_000]


@st.composite
def scenarios(draw):
    symbol = draw(st.sampled_from(["FAKE1", "NEW1"]))
    key = draw(st.sampled_from([f"1-{POS}-A-G", f"1-{POS}-AT-A", f"1-{POS}-{POS + 4000}-N-<DEL>", None]))
    candidate = cand(key, draw(st.sampled_from(SCORES)), draw(st.sampled_from(["missense_variant", "stop_gained", "splice_region_variant", "splice_donor_variant"])), symbol)
    rows = []
    for _ in range(draw(st.integers(0, 5))):
        kind = draw(st.sampled_from(["splicing", "splicing", "expression", "allelic"]))
        own = draw(st.booleans())
        extra = {}
        if own:
            extra["gene_symbol"] = draw(st.sampled_from(["FAKE1", "OLD1"]))
            if draw(st.integers(0, 5)) == 0:
                extra.update(gene_mapped=False, gene_id=None, ensembl_gene_id=None)
        else:
            extra["other_gene_names"] = draw(st.sampled_from([[], ["FAKE1"], ["OLD1"], ["NEW1"]]))
        if kind == "splicing":
            start = max(1, POS + draw(st.sampled_from(STARTS)))
            extra.update(start=start, end=start + draw(st.sampled_from(WIDTHS)) - 1, junction_total_counts=draw(st.sampled_from([None, 0, 19, 20, 50])),
                         gene_split_reads=draw(st.sampled_from([None, 0, 99, 100, 500])))
            if draw(st.integers(0, 9)) == 0:
                extra.update(contig=None, start=None, end=None)
        elif kind == "expression":
            extra["effect_size"] = draw(st.sampled_from([None, -4.0, 4.0, 0.0]))
        else:
            at = POS + draw(st.sampled_from([0, 700]))
            extra.update(start=at, end=at, variant_key=f"1-{at}-A-G")
        rows.append(line(kind, draw(st.booleans()), GENE if own else OTHER, **extra))
    return candidate, rows, draw(st.sampled_from([None, "expressed", "not_expressed", "unknown"]))


def _shape(decisions: list) -> list[tuple]:
    return [(d.outcome, d.reason, d.value, d.tier, d.kind, tuple(sorted(text for text, _ in d.outlier_lines))) for d in decisions]


@settings(max_examples=400, deadline=None)
@given(scenarios())
def test_property_not_assessable_is_never_negative(data):
    """PLAN.md 7.4: 'Not assessable is never negative.' Whatever the lines: a
    not-assessable decision has value 0, no tier and a reason; only a decision with the
    outcome 'negative' is below zero; and a gene the reference calls not expressed, or a
    candidate without a variant, never gets one."""
    candidate, rows, status = data
    decisions = decide(candidate, *rows, blood=status)
    assert decisions
    for d in decisions:
        assert d.outcome in ("positive", "negative", "no_effect", "not_assessable")
        if d.outcome == "not_assessable":
            assert d.value == 0 and d.tier is None and d.not_assessable_reason
        assert (d.value < 0) == (d.outcome == "negative")
        assert (d.value > 0) == (d.outcome == "positive")
        if status == "not_expressed" or candidate["variant_key"] is None:
            assert d.value >= 0
        if d.value != 0:
            assert d.tier in DEFAULTS["tier_caps"]["order"] and abs(d.value) <= 1


@settings(max_examples=600, deadline=None)
@given(scenarios())
@example((cand(score=0.9), [line(junction_counts=0, junction_total_counts=0, gene_split_reads=5000)], "expressed"))
@example((cand(score=0.9), [line(start=900_000, end=3_345_976, junction_total_counts=500)], "expressed"))
@example((cand(score=0.9, symbol="NEW1"), [line(gene_symbol="OLD1"), line(called=True, gene=OTHER, other_gene_names=["OLD1"])], "expressed"))
def test_property_a_row_against_never_stands_without_junction_level_reads(data):
    """Whatever the lines, a decision against rests on one uncalled splicing line of the
    gene that has the junction-level reads and the gene-level reads the row records, a
    junction end within the flank of the variant and a span within the limit; the variant
    is a splicing candidate; and no called line of the proband names the gene, by
    identifier, by the candidate's symbol, by the tool's symbol for the gene, or by the
    same junction."""
    candidate, rows, status = data
    cfg = _cfg()
    for d in decide(candidate, *rows, blood=status):
        if d.outcome != "negative":
            continue
        assert status != "not_expressed" and candidate["spliceai_score"] >= 0.2
        [(_, cited)] = d.outlier_lines
        assert cited["outlier_type"] == "splicing" and cited["is_outlier"] is False and cited["gene_mapped"] is True
        assert {cited["gene_id"], cited["ensembl_gene_id"]} & {GENE[0], GENE[2]}
        assert {entry["scope"] for entry in d.read_support} == {"gene", "junction"}
        for entry in d.read_support:
            assert entry["cutoff"] > 0 and cited[entry["statistic"]] is not None and cited[entry["statistic"]] >= entry["cutoff"]
        assert cited["junction_total_counts"] >= 20 and cited["gene_split_reads"] >= 100
        fit = rules.junction_fit(rules.variant_span(candidate["variant_key"]), cited["contig"], cited["start"], cited["end"], cfg["junction_flank_bp"])
        assert fit is not None and fit[0] == "end" and fit[1] <= 250
        assert cited["end"] - cited["start"] + 1 <= 100_000
        ids = {GENE[0], GENE[2]}
        own = [r for r in rows if r["gene_mapped"] and {r["gene_id"], r["ensembl_gene_id"]} & ids]
        names = {candidate["gene_symbol"]} | {r["gene_symbol"] for r in own}
        junctions = {(r["contig"], r["start"], r["end"]) for r in own if r["outlier_type"] == "splicing" and r["start"] is not None}
        for r in rows:
            if r["is_outlier"]:
                assert not {r["gene_id"], r["ensembl_gene_id"]} & ids
                assert r["gene_symbol"] not in names and not names & set(r["other_gene_names"])
                assert not (r["outlier_type"] == "splicing" and (r["contig"], r["start"], r["end"]) in junctions)


@settings(max_examples=300, deadline=None)
@given(scenarios(), st.randoms(use_true_random=False))
def test_property_decide_does_not_depend_on_line_order_or_on_unrelated_lines(data, rnd):
    """The decisions are the same for the lines in any order, and for the lines the index
    selects for the candidate as for every line of the case."""
    candidate, rows, status = data
    cfg = _cfg()
    blood_line = {"blood_status": status} if status else None
    lines = pairs(*rows)
    first = _shape(rules.decide(candidate, lines, blood_line, cfg))
    shuffled = lines[:]
    rnd.shuffle(shuffled)
    assert _shape(rules.decide(candidate, shuffled, blood_line, cfg)) == first
    selected = rules.LineIndex(lines).select(candidate)
    assert _shape(rules.decide(candidate, selected, blood_line, cfg)) == first


@settings(max_examples=300, deadline=None)
@given(scenarios())
def test_property_a_stronger_prediction_never_lowers_the_evidence_for(data):
    """More evidence in one direction never moves the result the other way: with the same
    lines, a variant scored 0.9 has at least the positive support it had at its own score."""
    candidate, rows, status = data
    if candidate["variant_key"] is None:
        return
    before = sum(d.value for d in decide(candidate, *rows, blood=status) if d.value > 0)
    after = sum(d.value for d in decide({**candidate, "spliceai_score": 0.9}, *rows, blood=status) if d.value > 0)
    assert after >= before
