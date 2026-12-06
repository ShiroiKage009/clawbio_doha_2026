"""hpo_context: where a quoted span sits in a report, and whether it is negated or a relative's.

Sentences and sections are found with the rules in hpo_defaults.json. Within a sentence,
trigger phrases (the project's own lists in hpo_defaults.json) are matched longest first,
case-insensitively, on word boundaries, and each scoping trigger reaches:

- a pre-trigger: forward to the end of the sentence or the next trigger of another kind;
- a post-trigger: back to the start of the sentence, the previous trigger of another kind,
  a post-scope stop ("and", "but") or a line break; a short post-cue ("normal", "absent")
  also stops at a comma and at a short-post stop ("with", "despite", "after"), since it describes the noun
  next to it ("seizures with a normal EEG");
- pseudo-triggers and termination terms only stop scopes.

A span is negated when the scope of a definite trigger covers it, uncertain when only an
uncertain trigger's scope covers it, and affirmed otherwise. A scope that only overlaps
the span does not count; the span may hold the trigger and words of the trigger's own
clause ("there is no microcephaly"), never words across a termination word or a line break. The same machinery with the
experiencer lists says whether a span is about someone other than the proband; there a
scope that overlaps the span counts, so a doubt moves a finding away from the proband
rather than onto it. A span in a family-history section is a relative's whatever its
sentence says.

Imports nothing from ClawBio or from another skill.
"""

from __future__ import annotations

import re
from dataclasses import dataclass

NEG_KINDS = ("PREN", "POST", "POSTS", "DNEG", "PSEU", "CONJ", "ONSET", "PREP", "POSP", "PSTOP", "SSTOP")
# Forward scopes stop at every trigger of another kind except a post-scope stop; backward
# scopes stop at every trigger of another kind. POSTS is a short post-cue ("normal",
# "absent"), whose backward scope also stops at a comma and at a short-post stop (SSTOP,
# "with", "despite", "after"), which stops no other scope. DNEG is a pre-negation written right before a short
# post-cue ("not normal", "not absent"): a double negative, which negates nothing and has
# the backward scope of a short post-cue. ONSET ("until") stops scopes like CONJ, and the
# last pre-negation whose scope runs into it negates nothing: "did not walk until 26
# months" is a late onset.
_STOPS = {
    # A short post-cue does not end a forward scope: "no cysts, normal size" keeps the
    # cysts in the scope of "no" (v1 H16). Right after the pre-cue it forms a DNEG instead.
    "PREN": {k for k in NEG_KINDS if k not in ("PREN", "PSTOP", "POSTS", "SSTOP")},
    "PREP": {k for k in NEG_KINDS if k not in ("PREP", "PSTOP", "POSTS", "SSTOP")},
    "POST": {k for k in NEG_KINDS if k not in ("POST", "SSTOP")},
    "POSTS": {k for k in NEG_KINDS if k != "POSTS"},
    "DNEG": {k for k in NEG_KINDS if k != "DNEG"},
    "POSP": {k for k in NEG_KINDS if k not in ("POSP", "SSTOP")},
}
_FORWARD = ("PREN", "PREP")
_NEGATING = ("PREN", "POST", "POSTS")
_COMMA_BOUND = ("POSTS", "DNEG")


def _phrase_pattern(phrase: str) -> re.Pattern:
    words = phrase.split()
    return re.compile(r"(?<![\w'-])" + r"\s+".join(re.escape(w) for w in words) + r"(?![\w-])", re.IGNORECASE)


def _key(phrase: str) -> str:
    return " ".join(phrase.split()).casefold()


@dataclass(frozen=True)
class Trigger:
    start: int
    end: int
    kind: str
    phrase: str


@dataclass(frozen=True)
class Context:
    sentence: tuple[int, int]
    section: str | None
    negation: str
    negation_cue: str | None
    family: bool
    family_reason: str | None
    relative: str | None
    double_negative: str | None = None
    # "not ... until": the pre-negation and the onset word that make the span a late onset.
    onset: str | None = None
    # Where the deciding cue and the double negative stand in the text (start, end), so a
    # caller can tell a cue inside its quote from the same word outside it.
    cue_span: tuple[int, int] | None = None
    double_span: tuple[int, int] | None = None


class Lexicon:
    """Compiled trigger lists and section rules."""

    def __init__(
        self,
        negation: dict[str, list[str]],
        experiencer: dict[str, list[str]],
        relative_triggers: set[str],
        kinship_words: list[str],
        relative_modifiers: list[str],
        family_headings: list[str],
        family_headings_exact: list[str],
        side_modifiers: list[str],
        side_relatives: list[str],
        name_determiners: list[str],
        heading_pattern: str,
        sentence_end: str,
        blank_line_pattern: str,
        bullet_pattern: str,
        line_break_boundary: str,
    ):
        self.negation = self._compile(negation)
        self.experiencer = self._compile(experiencer)
        self.relative_triggers = {_key(p) for p in relative_triggers}
        self.kinship_words = {_key(p) for p in kinship_words}
        self.relative_modifiers = [_key(m) for m in relative_modifiers]
        self.family_headings = [_phrase_pattern(h) for h in family_headings]
        self.family_headings_exact = {_key(h) for h in family_headings_exact}
        self.side_modifiers = [_key(m) for m in side_modifiers]
        self.side_relatives = {_key(r) for r in side_relatives}
        self.name_determiners = re.compile(r"^(?:" + "|".join(re.escape(_key(w)) for w in name_determiners) + r")\s+") if name_determiners else None
        self.heading = re.compile(heading_pattern, re.MULTILINE)
        self.sentence_end = re.compile("[" + re.escape(sentence_end) + r"](?=\s|$)")
        self.blank = re.compile(blank_line_pattern)
        self.bullet = re.compile(bullet_pattern, re.MULTILINE)
        self.line_break = re.compile(line_break_boundary)

    @staticmethod
    def _compile(groups: dict[str, list[str]]) -> list[tuple[int, str, str, re.Pattern]]:
        entries = {}
        for kind, phrases in groups.items():
            for phrase in phrases:
                key = _key(phrase)
                if key and key not in entries:
                    entries[key] = (kind, phrase)
        # Longest first, then by text, so the result does not depend on list order.
        ordered = sorted(entries.items(), key=lambda item: (-len(item[0]), item[0]))
        return [(len(key), kind, key, _phrase_pattern(phrase)) for key, (kind, phrase) in ordered]

    @classmethod
    def from_defaults(cls, d: dict) -> Lexicon:
        base = list(d["experiencer_relatives"])
        relatives = set(base) | {f"{m} {p}" for m in d["relative_modifiers"] for p in base}
        return cls(
            negation={
                "PREN": d["negation_pre"],
                "POST": d["negation_post"],
                "POSTS": d["negation_post_short"],
                "PSEU": d["negation_pseudo"],
                "CONJ": d["scope_termination"],
                "ONSET": d["negation_onset_terminations"],
                "PREP": d["uncertain_pre"],
                "POSP": d["uncertain_post"],
                "PSTOP": d["post_scope_stops"],
                "SSTOP": d["negation_post_short_stops"],
            },
            experiencer={
                "PREN": sorted(relatives) + list(d["experiencer_others"]),
                "CONJ": list(d["experiencer_termination"]) + list(d["experiencer_reporting"]),
            },
            relative_triggers=relatives,
            kinship_words=base + list(d["relative_name_only_words"]),
            relative_modifiers=d["relative_modifiers"],
            family_headings=d["family_history_headings"],
            family_headings_exact=d["family_section_headings_exact"],
            side_modifiers=d["family_side_modifiers"],
            side_relatives=d["side_relatives"],
            name_determiners=d["relative_name_determiners"],
            heading_pattern=d["heading_pattern"],
            sentence_end=d["sentence_end"],
            blank_line_pattern=d["blank_line_pattern"],
            bullet_pattern=d["bullet_pattern"],
            line_break_boundary=d["line_break_boundary"],
        )


def sentence_spans(text: str, lex: Lexicon) -> list[tuple[int, int]]:
    """Sentence spans (start, end) covering the text, in order."""
    cuts = {0, len(text)}
    cuts.update(m.end() for m in lex.sentence_end.finditer(text))
    cuts.update(m.end() for m in lex.blank.finditer(text))
    cuts.update(m.end() for m in lex.line_break.finditer(text))
    # A heading starts a sentence and stays in it: "Skin: striae absent" is one sentence.
    cuts.update(m.start() for m in lex.heading.finditer(text))
    cuts.update(m.start() for m in lex.bullet.finditer(text))
    points = sorted(c for c in cuts if 0 <= c <= len(text))
    return [(a, b) for a, b in zip(points, points[1:]) if b > a] or [(0, len(text))]


def section_at(text: str, position: int, lex: Lexicon) -> str | None:
    """Name of the section holding ``position``, ignoring case, or None.

    A section opens at a heading and closes at the next heading or at a blank line that
    follows some text of the section."""
    last = None
    for m in lex.heading.finditer(text):
        if m.start() > position:
            break
        last = m
    if last is None:
        return None
    for b in lex.blank.finditer(text, last.end()):
        if b.end() > position:
            break
        if text[last.end() : b.start()].strip():
            return None
    return _key(last.group(1))


def _triggers(sentence: str, offset: int, table) -> list[Trigger]:
    taken = [False] * len(sentence)
    found = []
    for _, kind, key, pattern in table:
        for m in pattern.finditer(sentence):
            if any(taken[m.start() : m.end()]):
                continue
            for i in range(m.start(), m.end()):
                taken[i] = True
            found.append(Trigger(offset + m.start(), offset + m.end(), kind, key))
    return sorted(found, key=lambda t: (t.start, t.end))


def _scopes(triggers: list[Trigger], bounds: tuple[int, int], kinds: dict[str, set[str]], text: str | None = None, name: tuple[int, int] | None = None) -> list[tuple[Trigger, int, int]]:
    """(trigger, scope start, scope end) for each scoping trigger. With ``text``, a
    backward scope also stops at a line break, and a short post-cue's at a comma; a comma
    inside ``name``, the span of a finding's own name, is part of the finding and stops
    nothing ("Intellectual disability, profound")."""
    lo, hi = bounds
    out = []
    for t in triggers:
        stops = kinds.get(t.kind)
        if stops is None:
            continue
        if t.kind in _FORWARD:
            end = min([u.start for u in triggers if u.start >= t.end and u.kind in stops] + [hi])
            out.append((t, t.end, end))
        else:
            start = max([u.end for u in triggers if u.end <= t.start and u.kind in stops] + [lo])
            if text is not None:
                newline = text.rfind("\n", start, t.start)
                if newline != -1:
                    start = newline + 1
                if t.kind in _COMMA_BOUND:
                    comma = text.rfind(",", start, t.start)
                    while comma != -1 and name is not None and name[0] <= comma < name[1]:
                        comma = text.rfind(",", start, comma)
                    if comma != -1:
                        start = comma + 1
            out.append((t, start, t.start))
    return out


def _pair_double_negatives(triggers: list[Trigger], text: str) -> list[Trigger]:
    """A pre-negation followed, with only white space between, by a short post-cue ("not
    normal", "not absent") becomes one DNEG trigger: the two cancel."""
    out: list[Trigger] = []
    i = 0
    while i < len(triggers):
        t = triggers[i]
        u = triggers[i + 1] if i + 1 < len(triggers) else None
        if t.kind == "PREN" and u is not None and u.kind == "POSTS" and not text[t.end : u.start].strip():
            out.append(Trigger(t.start, u.end, "DNEG", f"{t.phrase} {u.phrase}"))
            i += 2
            continue
        out.append(t)
        i += 1
    return out


def _covers(trig: Trigger, a: int, b: int, start: int, end: int, triggers: list[Trigger], bounds: tuple[int, int], text: str) -> bool:
    """Whether the scope covers the span.

    The span must reach into the scope and may not reach past it on the scope's far side.
    On the trigger's own side it may hold the trigger and the words of the same clause
    ("there is no microcephaly", "Hearing was normal on formal testing"), but not reach
    over a termination word or a line break ("seizures but no fever" is not covered by "no")."""
    lo, hi = bounds
    if trig.kind in _FORWARD:
        if not (end > trig.end and end <= b):
            return False
        clause = max([u.end for u in triggers if u.kind == "CONJ" and u.end <= trig.start] + [lo, text.rfind("\n", lo, trig.start) + 1])
        return start >= clause
    if not (start < trig.start and start >= a):
        return False
    newline = text.find("\n", trig.end, hi)
    clause = min([u.start for u in triggers if u.kind == "CONJ" and u.start >= trig.end] + [hi] + ([newline] if newline != -1 else []))
    return end <= clause


def _overlaps(a: int, b: int, c: int, d: int) -> bool:
    return max(a, c) < min(b, d)


def _bare_relative(name: str) -> str:
    """A relative's name without a possessive ending: "mother's" is "mother"."""
    return re.sub(r"'s$", "", name.strip())


def normalize_relative(name: str | None, lex: Lexicon) -> str:
    """A relative's name for comparison: case ignored, white space collapsed, a trailing
    parenthetical ("(4 years)") and leading articles or possessive pronouns ("an", "his")
    dropped, and a possessive 's removed."""
    text = _key(name or "")
    text = re.sub(r"\s*\([^()]*\)\s*$", "", text)
    if lex.name_determiners is not None:
        while True:
            stripped = lex.name_determiners.sub("", text)
            if stripped == text:
                break
            text = stripped
    return _bare_relative(text)


def names_kin(name: str | None, lex: Lexicon) -> bool:
    """Whether a relative's name holds a kinship word: one of the family trigger list
    (``experiencer_relatives``) or of ``relative_name_only_words`` ("child", which is no
    trigger because in a report it is most often the proband), as a whole word or as a
    part of a hyphenated one ("great-aunt"), with or without a plural s ("twins"). "has"
    and "the neighbour" name no relative; neither does "person", which only holds the
    letters of "son", nor "in-law" alone."""

    def kin(word: str) -> bool:
        return word in lex.kinship_words or (word.endswith("s") and word[:-1] in lex.kinship_words)

    for word in re.findall(r"[^\W\d_]+(?:-[^\W\d_]+)*", _key(name or "")):
        if kin(word) or any(kin(part) for part in word.split("-")):
            return True
    return False


def _side_of(section: str | None, lex: Lexicon) -> str | None:
    words = section.split() if section else []
    return words[0] if words and words[0] in lex.side_modifiers else None


def is_family_section(section: str | None, lex: Lexicon) -> bool:
    if section is None:
        return False
    if any(p.search(section) for p in lex.family_headings) or section in lex.family_headings_exact:
        return True
    return _side_of(section, lex) is not None


def heading_relative(section: str | None, lex: Lexicon) -> str | None:
    if section is None:
        return None
    bare = normalize_relative(section, lex)
    return bare if bare in lex.relative_triggers else None


def context_of(text: str, start: int, end: int, lex: Lexicon, finding_words: bool = False) -> Context:
    """The context of the span ``text[start:end]``.

    With ``finding_words``, the caller says the span is exactly the term's own name or a
    synonym as it stands in the text: every negation trigger inside it is a word of the
    finding, so "and" in "Delayed speech and language development" is no clause boundary
    and "absent" in "Absent Achilles reflex" neither negates nor stops the scope of "no"."""
    spans = sentence_spans(text, lex)
    # The sentence that holds the span's first character; a span may run past it.
    s_start, s_end = next(((a, b) for a, b in spans if a <= start < b), spans[-1])
    s_end = max(s_end, min(end, len(text)))
    for a, b in spans:
        if a < end <= b:
            s_end = max(s_end, b)
    sentence = text[s_start:s_end]

    neg = _triggers(sentence, s_start, lex.negation)
    if finding_words:
        neg = [t for t in neg if not (start <= t.start and t.end <= end)]
    neg = _pair_double_negatives(neg, text)
    negated = possible = double = onset = None
    at: dict[str, tuple[int, int]] = {}
    onsets = {t.start: t for t in neg if t.kind == "ONSET"}
    scopes = _scopes(neg, (s_start, s_end), _STOPS, text, (start, end) if finding_words else None)
    # The last pre-negation before an onset word makes the onset ("did not walk until");
    # an earlier one whose scope would also run into it ends where that one starts
    # ("never had seizures and did not walk until 2 years": the seizures are absent).
    onset_negator: dict[int, Trigger] = {}
    for trig, a, b in scopes:
        if trig.kind == "PREN" and b in onsets and (b not in onset_negator or trig.start > onset_negator[b].start):
            onset_negator[b] = trig
    for trig, a, b in scopes:
        if trig.kind == "PREN" and b in onsets:
            if onset_negator[b] is trig:
                if onset is None and _covers(trig, a, b, start, end, neg, (s_start, s_end), text):
                    onset = f"{trig.phrase} ... {onsets[b].phrase}"
                continue
            b = onset_negator[b].start
        if not _covers(trig, a, b, start, end, neg, (s_start, s_end), text):
            continue
        if trig.kind in _NEGATING and negated is None:
            negated = trig.phrase
            at["negated"] = (trig.start, trig.end)
        elif trig.kind in ("PREP", "POSP") and possible is None:
            possible = trig.phrase
            at["possible"] = (trig.start, trig.end)
        elif trig.kind == "DNEG" and double is None:
            double = trig.phrase
            at["double"] = (trig.start, trig.end)
    if negated is not None:
        negation, cue = "negated", negated
    elif possible is not None:
        negation, cue = "possible", possible
    else:
        negation, cue = "affirmed", None

    exp = _triggers(sentence, s_start, lex.experiencer)
    if finding_words:
        # "Relative macrocephaly": a relative word inside the term's own name is the finding.
        exp = [t for t in exp if not (start <= t.start and t.end <= end)]
    covering = [trig for trig, a, b in _scopes(exp, (s_start, s_end), {"PREN": {"CONJ"}}) if _overlaps(start, end, a, b)]
    section = section_at(text, start, lex)
    from_heading = heading_relative(section, lex)
    in_family_section = is_family_section(section, lex) or from_heading is not None
    family = in_family_section or bool(covering)
    relative = None
    if family:
        named = [t for t in covering if t.phrase in lex.relative_triggers]
        if named:
            relative = max(named, key=lambda t: t.start).phrase
        elif from_heading is not None:
            relative = from_heading
        elif in_family_section:
            # "Epilepsy in two cousins": a relative named after the span, before the clause ends.
            later = [t for t in exp if t.start >= end]
            for t in later:
                if t.kind != "PREN":
                    break
                if t.phrase in lex.relative_triggers:
                    relative = t.phrase
                    break
    if relative is not None:
        relative = _bare_relative(relative)
        side = _side_of(section, lex)
        if side is not None and relative in lex.side_relatives:
            relative = f"{side} {relative}"
    reason = "section" if in_family_section else ("trigger" if covering else None)
    return Context(
        (s_start, s_end), section, negation, cue, family, reason, relative, double, onset if negation == "affirmed" else None,
        cue_span=at.get(negation), double_span=at.get("double"),
    )
