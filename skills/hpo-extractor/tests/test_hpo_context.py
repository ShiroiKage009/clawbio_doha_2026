"""Tests of hpo_context: sentences, sections, negation and experiencer scopes in a report.

The trigger lists are the project's own (hpo_defaults.json, written 2026-12-06). These
tests assert behaviour on sentences, never membership in a list. The scope rules:

- a pre-trigger reaches forward to the end of the sentence or the next trigger of another kind;
- a post-trigger reaches back to the start of the sentence, the previous trigger of another
  kind, "and", "but" or a line break;
- pseudo-triggers and termination terms only stop scopes;
- a scope must cover the quote (the quote may hold the trigger itself); overlapping it is
  not enough.

The sentences under "review scenarios" are copied exactly from the skill 1 final review
(/data/scratch/contracts-review/skill1-final-review.md, findings 1 to 5, 2026-12-06).
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest
from hypothesis import given, settings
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


ctx = _load("hpo_context")
DEFAULTS = {k: v["value"] for k, v in json.loads((SKILL_DIR / "hpo_defaults.json").read_text(encoding="utf-8")).items() if not k.startswith("_")}
LEX = ctx.Lexicon.from_defaults(DEFAULTS)


def _context(text: str, quote: str, nth: int = 1):
    start = -1
    for _ in range(nth):
        start = text.index(quote, start + 1)
    return ctx.context_of(text, start, start + len(quote), LEX)


# ------------------------------------------------------------ sentences and sections


def test_sentences_split_at_end_punctuation_blank_lines_headings_bullets_and_capitalised_lines():
    text = "History: She has seizures. No fever!\nShe walks\nwith help.\n\nExam:\n- ptosis\n- hypotonia; no cleft palate\nFindings\nNo hearing loss\nHypotonia\n"
    spans = [text[a:b].strip() for a, b in ctx.sentence_spans(text, LEX)]
    # A heading stays in the sentence it opens ("Skin: striae absent" is one sentence).
    assert [s for s in spans if s] == [
        "History: She has seizures.", "No fever!", "She walks\nwith help.", "Exam:", "- ptosis", "- hypotonia;", "no cleft palate",
        "Findings", "No hearing loss", "Hypotonia",
    ]


def test_sections_are_named_by_the_heading_before_the_colon():
    text = "History: seizures.\nFamily History:\nHer mother is well.\nExamination: ptosis."
    assert ctx.section_at(text, text.index("seizures"), LEX) == "history"
    assert ctx.section_at(text, text.index("mother"), LEX) == "family history"
    assert ctx.section_at(text, text.index("ptosis"), LEX) == "examination"
    assert ctx.section_at("no heading here", 3, LEX) is None


def test_a_section_closes_at_a_blank_line_after_its_text():
    text = "Family history: Her mother has migraine.\n\nShe has hypotonia."
    assert ctx.section_at(text, text.index("migraine"), LEX) == "family history"
    assert ctx.section_at(text, text.index("hypotonia"), LEX) is None


def test_a_blank_line_right_after_a_heading_does_not_close_it():
    text = "Family history:\n\nEpilepsy in two cousins."
    assert ctx.section_at(text, text.index("Epilepsy"), LEX) == "family history"


# ------------------------------------------------------------ negation


@pytest.mark.parametrize(
    ("sentence", "quote", "flag"),
    [
        ("There is no history of seizures.", "seizures", "negated"),
        ("There is no history of seizures.", "no history of seizures", "negated"),  # quote holds its cue
        ("She has hypotonia but no seizures.", "hypotonia", "affirmed"),  # a pre-cue negates forward only
        ("She has hypotonia but no seizures.", "seizures", "negated"),
        ("No seizures, but hypotonia is present.", "hypotonia", "affirmed"),  # "but" ends the scope
        ("The patient denies headaches.", "headaches", "negated"),
        ("She has never had seizures.", "seizures", "negated"),
        ("She was born without a thumb.", "thumb", "negated"),
        ("Seizures have been ruled out.", "Seizures", "negated"),
        ("She is free of seizures.", "seizures", "negated"),
        ("Microcephaly was not observed.", "Microcephaly", "negated"),
        ("Hearing was normal.", "Hearing", "negated"),
        ("Cataract was excluded by slit-lamp examination.", "Cataract", "negated"),
        ("Seizures were ruled out.", "Seizures", "negated"),
        ("Reflexes were absent.", "Reflexes", "negated"),
        ("An EEG was done to rule out seizures.", "seizures", "possible"),
        ("Epilepsy must be ruled out.", "Epilepsy", "possible"),
        ("Seizures could not be ruled out.", "Seizures", "possible"),
        ("Seizures cannot be excluded.", "Seizures", "possible"),
        ("Seizures were not excluded.", "Seizures", "possible"),
        ("Cleft palate is unlikely.", "Cleft palate", "possible"),  # a judgement, not an absence
        ("Possible seizures were reported.", "seizures", "possible"),
        ("It is not certain whether she has seizures.", "seizures", "possible"),
        ("He walked without difficulty and has ataxia.", "ataxia", "affirmed"),  # "without difficulty" negates nothing
        ("There is no change in the scoliosis.", "scoliosis", "affirmed"),
        ("Strabismus was noted at 2 years.", "Strabismus", "affirmed"),
        ("She cannot walk.", "walk", "affirmed"),  # an inability is a finding, not an absence
        ("He has absent thumbs.", "absent thumbs", "affirmed"),  # "absent" before a structure names the finding
    ],
)
def test_negation_on_sentences(sentence, quote, flag):
    assert _context(sentence, quote).negation == flag


def test_a_negation_does_not_cross_a_sentence_boundary():
    text = "No fever. She has seizures."
    assert _context(text, "seizures").negation == "affirmed"


def test_the_cue_that_decides_is_reported():
    c = _context("The patient denies headaches.", "headaches")
    assert c.negation_cue == "denies"


# ------------------------------------------------------------ review scenarios: negation


@pytest.mark.parametrize("sentence", ["We cannot exclude seizures.", "A normal EEG does not exclude seizures.", "An EEG was arranged to exclude seizures."])
def test_review_finding_1_wording_that_leaves_a_finding_open_is_uncertain(sentence):
    """Review finding 1: these three must never read as a definite absence."""
    assert _context(sentence, "seizures").negation == "possible"


@pytest.mark.parametrize("sentence", ["She was checked for seizures.", "Evaluate for seizures.", "We will test for seizures.", "Bloods were sent to exclude seizures."])
def test_review_finding_1_a_search_for_a_finding_is_not_its_absence(sentence):
    assert _context(sentence, "seizures").negation == "possible"


@pytest.mark.parametrize(
    ("text", "quote"),
    [
        ("She has seizures and her MRI was normal.", "seizures"),
        ("He has hypotonia and absent reflexes.", "hypotonia"),
        ("She has seizures but no fever.", "seizures but no fever"),
        ("Findings\nNo hearing loss\nHypotonia\n", "Hypotonia"),
    ],
)
def test_review_finding_2_an_affirmed_finding_next_to_a_negation_stays_affirmed(text, quote):
    assert _context(text, quote).negation == "affirmed"


def test_review_finding_2_the_negated_line_of_a_list_is_still_negated():
    assert _context("Findings\nNo hearing loss\nHypotonia\n", "hearing loss").negation == "negated"


def test_a_post_cue_does_not_reach_back_over_a_line_break():
    assert _context("She has seizures\nhearing was normal.", "seizures").negation == "affirmed"


# ------------------------------------------------------------ family


def test_a_relative_trigger_moves_the_finding_to_that_relative():
    c = _context("Her mother has hypertelorism.", "hypertelorism")
    assert c.family and c.relative == "mother"


def test_a_modifier_stays_in_the_relative_name():
    c = _context("A maternal uncle has seizures.", "seizures")
    assert c.family and c.relative == "maternal uncle"


def test_a_relative_named_after_the_finding_does_not_take_it():
    c = _context("She has seizures, as does her brother.", "seizures")
    assert not c.family and c.relative is None


def test_family_history_without_a_named_relative_is_family_but_unnamed():
    c = _context("No family history of seizures.", "seizures")
    assert c.family and c.relative is None
    assert c.negation == "negated"


def test_every_finding_under_a_family_history_heading_is_family():
    text = "History: hypotonia.\nFamily history:\nEpilepsy in two cousins.\nExamination: ptosis."
    c = _context(text, "Epilepsy")
    assert c.family and c.family_reason == "section" and c.relative == "cousins"
    assert not _context(text, "hypotonia").family
    assert not _context(text, "ptosis").family


def test_a_heading_that_names_a_relative_makes_its_line_that_relative_s():
    text = "History: hypotonia.\nMother: healthy.\nFather: epilepsy.\nExamination: ptosis."
    c = _context(text, "epilepsy")
    assert c.family and c.relative == "father" and c.family_reason == "section"
    assert not _context(text, "ptosis").family


def test_a_possessive_relative_is_named_without_its_s():
    c = _context("Her mother's hypertelorism was noted.", "hypertelorism")
    assert c.family and c.relative == "mother"


def test_a_patient_term_ends_the_relative_scope():
    c = _context("Her brother and the patient both have seizures.", "seizures")
    assert not c.family


def test_a_relative_described_in_a_side_clause_keeps_the_finding():
    c = _context("Her mother, who is 40, has migraine.", "migraine")
    assert c.family and c.relative == "mother"


# ------------------------------------------------------------ review scenarios: family


@pytest.mark.parametrize(("text", "quote"), [("Her parents report global developmental delay.", "global developmental delay"), ("According to her mother, she has seizures.", "seizures")])
def test_review_finding_3_a_relative_who_reports_does_not_take_the_finding(text, quote):
    assert not _context(text, quote).family


def test_like_her_mother_she_has_keeps_the_finding_with_the_proband():
    assert not _context("Like her mother, she has syndactyly.", "syndactyly").family


@pytest.mark.parametrize(
    ("text", "quote", "relative"),
    [
        ("Relevant family history: epilepsy in two cousins.", "epilepsy", "cousins"),
        ("Family history:\nMaternal side: epilepsy in two uncles.", "epilepsy", "maternal uncles"),
        ("Maternal side: epilepsy in two uncles.", "epilepsy", "maternal uncles"),
    ],
)
def test_review_finding_4_family_sections_are_found_by_their_heading(text, quote, relative):
    c = _context(text, quote)
    assert c.family and c.family_reason == "section" and c.relative == relative


def test_review_finding_4_a_family_section_closes_at_a_blank_line():
    text = "Family history: Her mother has migraine.\n\nShe has hypotonia."
    assert not _context(text, "hypotonia").family
    assert _context(text, "migraine").relative == "mother"


@pytest.mark.parametrize(("quote", "relative"), [("autism", "brother"), ("epilepsy", "mother")])
def test_review_finding_5_the_relative_is_the_subject_of_the_clause(quote, relative):
    text = "Family history: Her mother has epilepsy and her brother has autism."
    assert _context(text, quote).relative == relative


# ------------------------------------------------------------ held-out v1 scenarios (round 3)
# Sentences copied exactly from the development set /data/scratch/hpo-heldout/v1/reports
# (H01 to H16, 2026-12-06), as the round-3 fix list names them.


@pytest.mark.parametrize(
    ("text", "quote"),
    [
        ("Hearing normal on audiometry.", "Hearing normal on audiometry"),  # H10
        ("Cognition normal.", "Cognition normal"),  # H10
        ("Developmental milestones: normal.", "Developmental milestones: normal"),  # H13
        ("IQ testing at 12 was within the normal range.", "IQ testing at 12 was within the normal range"),  # H16
        ("Skin: striae absent", "Skin: striae absent"),  # H04
        ("Skin: striae absent", "striae"),
        ("No scoliosis yet.", "No scoliosis yet"),  # H15: "yet" no longer ends a scope
        ("MRI brain: cerebellar atrophy not seen; brainstem normal.", "brainstem normal"),
    ],
)
def test_round3_item1_normal_and_absent_statements_negate(text, quote):
    assert _context(text, quote).negation == "negated"


@pytest.mark.parametrize(
    ("text", "quote"),
    [
        ("She has hypotonia, reflexes normal.", "hypotonia"),
        ("She has hypotonia and reflexes normal.", "hypotonia"),
        ("She has hypotonia but tone absent.", "hypotonia"),
        ("She has hypotonia\nreflexes normal.", "hypotonia"),
        ("He has absent thumbs.", "absent thumbs"),
        ("She has a normal head size.", "head size"),
    ],
)
def test_round3_item1_a_bare_normal_or_absent_never_reaches_another_finding(text, quote):
    assert _context(text, quote).negation == "affirmed"


def test_round3_a_negation_ends_at_until():
    """H01: "did not walk until 26 months" says the walking came late, not that it is absent."""
    text = "According to his mother, he did not walk until 26 months, and he still speaks in single words only."
    c = _context(text, "he did not walk until 26 months")
    assert c.negation == "affirmed" and not c.family


@pytest.mark.parametrize(
    ("text", "quote"),
    [
        ("According to his mother, he did not walk until 26 months, and he still speaks in single words only.", "walk"),  # H01
        ("She did not have seizures until age 5.", "seizures"),
        ("No seizures until age 5, then focal seizures.", "seizures"),
    ],
)
def test_round3_a_negation_that_runs_into_until_is_an_onset_not_an_absence(text, quote):
    """Round-3 stress run: with the finding located inside a longer quote, "She did not have
    seizures until age 5" read as Seizure excluded. "not X until Y" says X began at Y."""
    assert _context(text, quote).negation == "affirmed"


@pytest.mark.parametrize(
    ("text", "quote", "flag"),
    [
        ("Investigations to exclude hypokalaemia were normal.", "hypokalaemia", "negated"),  # H02: a result is given
        ("Investigations to exclude hyperammonaemia are in progress.", "hyperammonaemia", "possible"),  # H06: no result yet
        ("Ophthalmology review to rule out cataract is pending.", "cataract", "possible"),  # H06
    ],
)
def test_round3_item5_a_test_to_exclude_is_an_absence_only_when_its_result_is_normal(text, quote, flag):
    assert _context(text, quote).negation == flag


H03_FAMILY = (
    "Family history\nMaternal side: a cousin with intellectual disability and a maternal aunt with epilepsy.\n"
    "Paternal side: father has dyslexia; paternal grandfather has had hearing loss since his sixties.\n"
)


@pytest.mark.parametrize(
    ("quote", "relative"),
    [("intellectual disability", "maternal cousin"), ("epilepsy", "maternal aunt"), ("dyslexia", "father"), ("hearing loss", "paternal grandfather")],
)
def test_round3_a_side_line_names_the_side_of_an_aunt_uncle_cousin_or_grandparent(quote, relative):
    """H03: under "Maternal side:", "a cousin" is the maternal cousin; a father has no side."""
    c = _context(H03_FAMILY, quote)
    assert c.family and c.relative == relative


@pytest.mark.parametrize(
    ("text", "quote", "relative"),
    [
        ("Family:\n- Mother: type 2 diabetes, treated with metformin\n- Father: well\n- Older brother (4 years): speech delay\n", "speech delay", "older brother"),  # H06
        ("Family: parents are first cousins. Her younger brother, aged 9, is well; an older sister has scoliosis.", "scoliosis", "older sister"),  # H10
        ("Family history: his younger sister has the same night blindness; his parents are unaffected.", "night blindness", "younger sister"),  # H16
    ],
)
def test_round3_item4_older_and_younger_stay_in_the_relative_name(text, quote, relative):
    c = _context(text, quote)
    assert c.family and c.relative == relative


def test_round3_a_family_heading_alone_opens_a_family_section():
    text = "Family: his father also has short stature (152 cm); his mother is of average height."
    assert ctx.is_family_section(ctx.section_at(text, text.index("short stature"), LEX), LEX)


# ------------------------------------------------------------ properties

WORD = st.text(alphabet="qxzjkv", min_size=3, max_size=8)
UNCERTAIN = ["We cannot exclude {f}.", "A normal EEG does not exclude {f}.", "An EEG was arranged to exclude {f}.", "She was checked for {f}.", "{f} could not be ruled out.", "To rule out {f}.", "Possible {f}."]
POST_CUES = ["was normal", "was not observed", "were absent", "was excluded", "has been ruled out", "was unremarkable", "normal", "absent", "within the normal range"]


@settings(deadline=None)
@given(st.lists(WORD, min_size=1, max_size=4), st.lists(WORD, max_size=4))
def test_no_before_a_finding_in_a_plain_sentence_always_negates_it(finding_words, tail):
    finding = " ".join(finding_words)
    sentence = f"There is no {finding}" + (" " + " ".join(tail) if tail else "") + "."
    assert _context(sentence, finding).negation == "negated"


@settings(deadline=None)
@given(st.lists(WORD, min_size=1, max_size=4))
def test_a_plain_sentence_without_triggers_is_affirmed_and_the_proband_s(finding_words):
    finding = " ".join(finding_words)
    c = _context(f"She has {finding}.", finding)
    assert c.negation == "affirmed" and not c.family


@settings(deadline=None)
@given(st.lists(WORD, min_size=1, max_size=3), st.sampled_from(UNCERTAIN))
def test_wording_that_leaves_a_finding_open_is_never_a_definite_absence(finding_words, template):
    finding = " ".join(finding_words)
    assert _context(template.format(f=finding), finding).negation != "negated"


@settings(deadline=None)
@given(st.lists(WORD, min_size=1, max_size=3), st.lists(WORD, min_size=1, max_size=3), st.sampled_from(POST_CUES), st.sampled_from([" and ", " but ", "\n"]))
def test_a_post_cue_never_negates_a_finding_before_and_but_or_a_line_break(finding_words, other_words, cue, joint):
    finding, other = " ".join(finding_words), " ".join(other_words)
    text = f"She has {finding}{joint}{other} {cue}."
    assert _context(text, finding).negation == "affirmed"


@settings(deadline=None)
@given(st.lists(WORD, min_size=1, max_size=3), st.lists(WORD, min_size=1, max_size=3), st.sampled_from(["normal", "absent"]))
def test_a_bare_normal_or_absent_never_negates_a_finding_before_a_comma(finding_words, other_words, cue):
    finding, other = " ".join(finding_words), " ".join(other_words)
    assert _context(f"She has {finding}, {other} {cue}.", finding).negation == "affirmed"


@settings(deadline=None)
@given(st.lists(WORD, min_size=1, max_size=3), st.lists(WORD, min_size=1, max_size=3))
def test_a_quote_reaching_before_a_pre_cue_is_not_negated_by_it(before_words, after_words):
    before, after = " ".join(before_words), " ".join(after_words)
    text = f"She has {before} but no {after}."
    assert _context(text, f"{before} but no {after}").negation == "affirmed"


@settings(deadline=None, max_examples=200)
@given(st.lists(st.sampled_from(list("ab .;:\n\r-\tNo") + ["no ", "mother ", "Family history:", "é", " and ", "she "]), max_size=30).map("".join), st.data())
def test_context_of_any_span_never_fails_and_stays_within_the_text(text, data):
    if not text:
        return
    start = data.draw(st.integers(0, len(text) - 1))
    end = data.draw(st.integers(start + 1, len(text)))
    c = ctx.context_of(text, start, end, LEX)
    assert c.negation in {"negated", "possible", "affirmed"}
    a, b = c.sentence
    assert 0 <= a <= start and end <= max(b, end) <= len(text)
    for a, b in ctx.sentence_spans(text, LEX):
        assert 0 <= a <= b <= len(text)


@pytest.mark.parametrize(
    ("text", "quote", "pair"),
    [
        ("Hearing is not normal.", "Hearing", "not normal"),
        ("Achilles reflexes are not absent.", "Achilles reflexes", "not absent"),
        ("Hearing is not normal.", "Hearing is not normal", "not normal"),
    ],
)
def test_a_pre_negation_before_a_short_post_cue_is_a_double_negative(text, quote, pair):
    """Round-3 stress run: "not normal" and "not absent" cancel. The context reports the
    pair and no negation; whether "absent" is the finding itself is the caller's call."""
    c = _context(text, quote)
    assert (c.negation, c.double_negative) == ("affirmed", pair)


def test_a_conjunction_inside_a_named_finding_does_not_stop_a_scope():
    """HP:0000750 'Delayed speech and language development' (hp.obo v2025-05-06) holds "and".
    When the caller marks the span as the term's own name, a stop word inside it is part of
    the finding; otherwise it still bounds the scope, so a free quote "X but no Y" stays affirmed."""
    text = "Delayed speech and language development was not observed."
    quote = "Delayed speech and language development"
    start = text.index(quote)
    assert ctx.context_of(text, start, start + len(quote), LEX).negation == "affirmed"
    assert ctx.context_of(text, start, start + len(quote), LEX, finding_words=True).negation == "negated"
    text = "No delayed speech and language development."
    start = text.index("delayed")
    assert ctx.context_of(text, start, start + len(quote), LEX, finding_words=True).negation == "negated"
    # HP:0003438 'Absent Achilles reflex': "absent" is a word of the name, so it does not cut
    # the scope of "no" (found by Hypothesis on "There is no Absent Achilles reflex.").
    text = "There is no Absent Achilles reflex."
    quote = "Absent Achilles reflex"
    start = text.index(quote)
    assert ctx.context_of(text, start, start + len(quote), LEX, finding_words=True).negation == "negated"
    text = "Absent Achilles reflex on the left."
    assert ctx.context_of(text, 0, len(quote), LEX, finding_words=True).negation == "affirmed"


# ------------------------------------------------------------ round 5 (0.3.0)
# Decisions of 2026-12-06 after the 0.2.0 release re-check. Every sentence here is invented.


@pytest.mark.parametrize(
    ("text", "quote"),
    [
        ("She has seizures with a normal EEG.", "seizures"),
        ("He has hypotonia with absent reflexes.", "hypotonia"),
        ("He has ptosis with tone normal.", "ptosis"),
        ("She has ataxia with hearing that is not normal.", "ataxia"),
    ],
)
def test_round5_a_short_post_cue_does_not_reach_back_over_with(text, quote):
    """Re-check finding 2: "normal" and "absent" describe the noun next to them, not a
    finding named before "with"."""
    c = _context(text, quote)
    assert (c.negation, c.double_negative) == ("affirmed", None)


@pytest.mark.parametrize(
    ("text", "quote"),
    [
        ("He has ptosis with tone normal.", "tone"),
        ("Seizures with reflexes absent.", "reflexes"),
        ("Seen with her mother; hearing normal.", "hearing"),
        # A post-cue with a verb still reaches the subject of its clause over "with".
        ("Seizures with fever were not observed.", "Seizures"),
        ("Contractures with pterygia were absent.", "Contractures"),
    ],
)
def test_round5_a_post_cue_still_negates_its_own_finding(text, quote):
    assert _context(text, quote).negation == "negated"


@settings(deadline=None)
@given(
    st.lists(WORD, min_size=1, max_size=3),
    st.lists(WORD, min_size=1, max_size=3),
    st.sampled_from(["normal", "absent"]),
    st.sampled_from(["{o} {c}", "a {c} {o}", "{c} {o}"]),
    st.sampled_from(DEFAULTS["negation_post_short_stops"]),
)
def test_a_bare_normal_or_absent_never_negates_a_finding_before_with(finding_words, other_words, cue, shape, stop):
    """Holds for every word of negation_post_short_stops ("with", and since round 6
    "despite" and "after")."""
    finding, other = " ".join(finding_words), " ".join(other_words)
    text = f"She has {finding} {stop} {shape.format(o=other, c=cue)}."
    assert _context(text, finding).negation == "affirmed"


def test_round5_only_the_last_pre_negation_before_until_makes_an_onset():
    """"never had X and did not Y until": Y began late, X is absent. Before 0.3.0 the scope
    of "never" also ran into "until", so X read as present."""
    text = "She never had seizures and did not walk until 2 years."
    c = _context(text, "seizures")
    assert (c.negation, c.negation_cue, c.onset) == ("negated", "never", None)
    c = _context(text, "walk")
    assert (c.negation, c.onset) == ("affirmed", "not ... until")


def test_round5_a_late_onset_is_reported_as_what_the_rules_read():
    assert _context("She did not have seizures until age 5.", "seizures").onset == "not ... until"
    assert _context("No seizures until age 5, then focal seizures.", "seizures").onset == "no ... until"
    assert _context("She has seizures.", "seizures").onset is None
    assert _context("She has no seizures.", "seizures").onset is None


@pytest.mark.parametrize(
    ("name", "kin"),
    [
        ("mother", True), ("mum", True), ("older half-brother", True), ("twin sister", True), ("maternal grandfather", True),
        ("great-aunt", True), ("twins", True), ("II-2 (maternal grandmother)", True),
        ("has", False), ("neighbour", False), ("", False), ("person", False), ("mr smith", False),
        # Round 6: common kinship words that were missing, and a partner, who is a named person.
        ("stepmother", True), ("step-father", True), ("stepsisters", True), ("granddaughter", True), ("grandchildren", True),
        ("mother-in-law", True), ("sisters-in-law", True), ("husband", True), ("wife", True), ("partner", True), ("spouse", True),
        ("child", True), ("her children", True),
        ("step", False), ("in-law", False), ("law", False), ("godmother", False), ("childhood friend", False), ("partnership", False),
    ],
)
def test_round5_a_relative_name_must_hold_a_kinship_word(name, kin):
    """Re-check finding 8. "person" holds the letters of "son", not the word."""
    assert ctx.names_kin(name, LEX) is kin


@settings(deadline=None)
@given(st.lists(WORD, min_size=0, max_size=3))
def test_a_name_made_of_no_kinship_word_never_names_a_relative(words):
    assert ctx.names_kin(" ".join(words), LEX) is False


def test_round5_twin_before_a_relative_word_stays_in_the_name():
    """Two relative words in a row ("Twin brother") are one relative, not the second word alone."""
    text = "Family history:\n- Twin brother has the same hearing loss.\n"
    assert _context(text, "hearing loss").relative == "twin brother"
    assert _context("Her twin has hearing loss.", "hearing loss").relative == "twin"


def test_round5_the_deciding_cue_is_reported_with_its_place():
    text = "She does not have seizures."
    c = _context(text, "seizures")
    assert (c.negation_cue, text[c.cue_span[0] : c.cue_span[1]]) == ("not", "not")
    text = "Hearing is not normal."
    c = _context(text, "Hearing")
    assert (c.double_negative, text[c.double_span[0] : c.double_span[1]]) == ("not normal", "not normal")
    c = _context("She has seizures.", "seizures")
    assert c.cue_span is None and c.double_span is None


def test_round5_a_comma_inside_a_named_finding_does_not_stop_a_short_post_cue():
    """Found on the full release: names such as "Intellectual disability, profound" hold a
    comma, which cut the backward scope of "absent" and "not normal" inside the name. When the
    caller marks the span as the term's own name, a comma inside it is part of the finding."""
    name = "Qxz jkv, profound"
    for text, field, value in [(f"{name} absent.", "negation", "negated"), (f"{name} is not normal.", "double_negative", "not normal")]:
        assert getattr(ctx.context_of(text, 0, len(name), LEX, finding_words=True), field) == value
    # A comma outside the name still stops the scope, and so does one in a free quote.
    assert ctx.context_of(f"{name}, tone absent.", 0, len(name), LEX, finding_words=True).negation == "affirmed"
    assert ctx.context_of(f"{name} absent.", 0, len("Qxz jkv"), LEX).negation == "affirmed"


# ------------------------------------------------------------ round 6 (0.3.0, before the v3 scoring)
# Decisions of the main session, 2026-12-06. Every sentence here is invented.


def test_round6_the_stops_of_a_short_post_cue_are_with_despite_and_after():
    assert DEFAULTS["negation_post_short_stops"] == ["with", "despite", "after"]


@pytest.mark.parametrize(
    ("text", "quote"),
    [
        ("Seizures persist despite a normal EEG.", "Seizures"),
        ("She had seizures after a normal pregnancy.", "seizures"),
        ("He has hypotonia despite absent risk factors.", "hypotonia"),
        ("She has ataxia after an illness with hearing that is not normal.", "ataxia"),
    ],
)
def test_round6_a_short_post_cue_does_not_reach_back_over_despite_or_after(text, quote):
    c = _context(text, quote)
    assert (c.negation, c.double_negative) == ("affirmed", None)


@pytest.mark.parametrize(
    ("text", "quote"),
    [
        # The cue's own finding stands after the stop word.
        ("After treatment, hearing normal.", "hearing"),
        ("Despite prematurity, tone normal.", "tone"),
        # A post-cue with a verb still reaches the subject of its clause over the word.
        ("Seizures after fever were not observed.", "Seizures"),
        ("Hearing after grommets was normal.", "Hearing"),
        # A pre-cue is not stopped by it.
        ("No seizures after the vaccination.", "seizures"),
        ("She has no ptosis despite the weakness.", "ptosis"),
    ],
)
def test_round6_despite_and_after_stop_nothing_else(text, quote):
    assert _context(text, quote).negation == "negated"


@pytest.mark.parametrize(
    ("text", "relative"),
    [
        ("Her stepmother has seizures.", "stepmother"),  # step-
        ("Her step-father has seizures.", "step-father"),
        ("His stepbrothers have seizures.", "stepbrothers"),
        ("Her stepson has seizures.", "stepson"),
        ("Family history: a granddaughter has seizures.", "granddaughter"),  # grand-
        ("Family history: a grandson has seizures.", "grandson"),
        ("Family history: two grandchildren have seizures.", "grandchildren"),
        ("Her mother-in-law has seizures.", "mother-in-law"),  # in-law
        ("Her brother-in-law has seizures.", "brother-in-law"),
        ("Family history: two sisters-in-law have seizures.", "sisters-in-law"),
        ("Her husband has seizures.", "husband"),  # a partner: not a blood relative, still a named person
        ("His wife has seizures.", "wife"),
        ("Her partner has seizures.", "partner"),
        ("Family history: spouse with seizures.", "spouse"),
        ("Her half-brothers have seizures.", "half-brothers"),
    ],
)
def test_round6_a_common_kinship_word_names_the_relative_in_its_clause(text, relative):
    c = _context(text, "seizures")
    assert (c.family, c.relative) == (True, relative)


@pytest.mark.parametrize(
    "text",
    [
        "This child has seizures.",
        "The child has seizures.",
        "A 3-year-old child with seizures.",
        "Two children were seen; the elder has seizures.",
        "She has had seizures since childhood.",
    ],
)
def test_round6_child_is_no_trigger_so_the_proband_keeps_her_findings(text):
    """"child" in a report is most often the proband. It is a kinship word a proposed
    relative's name may hold (names_kin), never a word that gives a finding to a relative."""
    c = _context(text, "seizures")
    assert (c.family, c.relative) == (False, None)


def test_round6_a_partner_who_reports_is_the_source_not_the_person_with_the_finding():
    c = _context("Her partner reports that she has seizures.", "seizures")
    assert (c.family, c.relative) == (False, None)


@pytest.mark.parametrize(
    ("text", "relative"),
    [
        ("Her half brother has seizures.", "half brother"),
        ("Her step sister has seizures.", "step sister"),
        ("A half sibling has seizures.", "half sibling"),
        # Not before a relative word, "half" and "step" name nobody.
        ("Half of the time she has seizures.", None),
        ("The next step is an EEG for her seizures.", None),
    ],
)
def test_round6_half_and_step_written_apart_stay_in_the_relative_s_name(text, relative):
    c = _context(text, "seizures")
    assert (c.family, c.relative) == (relative is not None, relative)
