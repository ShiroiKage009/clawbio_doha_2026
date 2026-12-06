#!/usr/bin/env python3
"""hpo-extractor: a medical report to the proband's observed and excluded HPO terms.

Two entry points, one validator:

- validate: terms proposed by any agent (a proposals JSON file) plus the report;
- extract: a model reached through ``clawbio.providers`` reads the report and proposes
  terms, which are then validated in the same way.

The validator checks every proposed term deterministically: its identifier is in the
pinned HPO release and not obsolete (an alt_id is mapped to its term), it lies under
Phenotypic abnormality, its label is the term's name or synonym, its quote occurs
verbatim in the report, its status and subject do not disagree with what the context
rules read (a term the rules cannot assess is kept and flagged), a relative's finding is
kept apart from the proband's, and a redundant ancestor is dropped. It writes a GA4GH
Phenopacket (phenopacket/1.0), ``hpo_terms.tsv`` (hpo-terms/1.0) and a table of every
decision.

Usage::

    python hpo_extractor.py --input report.txt --proposals proposals.json --output <dir>
        [--hpo-obo hp.obo | --refs-dir <references root>] [--case-id ID] [--subject-id ID]
        [--config overrides.json]
    python hpo_extractor.py --input report.txt --extract --provider openai|ollama
        --model NAME --output <dir> [--effort high] [--base-url URL] [--timeout S]
    python hpo_extractor.py --demo --output <dir>
"""

from __future__ import annotations

import argparse
import copy
import datetime
import hashlib
import importlib.util
import json
import os
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
SKILL_NAME = "hpo-extractor"
DEFAULTS_FILE = SKILL_DIR / "hpo_defaults.json"
PROPOSALS_SCHEMA = SKILL_DIR / "hpo_proposals.schema.json"
DEMO_REPORT = SKILL_DIR / "demo" / "report.txt"
DEMO_PROPOSALS = SKILL_DIR / "demo" / "proposals.json"
DEMO_ONTOLOGY = SKILL_DIR / "demo" / "hp_slice.obo"
PROCEDURE_START = "<!-- agent-procedure:start -->"
PROCEDURE_END = "<!-- agent-procedure:end -->"
DISCLAIMER = (
    "ClawBio is a research and educational tool. It is not a medical device and does not "
    "provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
)
# https://human-phenotype-ontology.github.io/license.html, read 2026-12-06: products using HPO
# show an acknowledgement with the version and cite this paper, as the page gives it.
HPO_LICENCE_URL = "https://human-phenotype-ontology.github.io/license.html"
HPO_CITATION = (
    "Sebastian Köhler, Sandra C Doelken, Christopher J. Mungall, Sebastian Bauer, Helen V. Firth, et al. "
    "The Human Phenotype Ontology project: linking molecular biology and disease through phenotype data. "
    "Nucl. Acids Res. (1 January 2014) 42 (D1): D966-D974 doi:10.1093/nar/gkt1026."
)
DECISION_COLUMNS = [
    "decision", "reason", "proposed_hpo_id", "proposed_label", "proposed_status", "proposed_subject", "proposed_relative",
    "quote", "hpo_id", "hpo_label", "status", "subject", "relative", "quote_start", "quote_end", "changes", "suggestions",
    "negation_cue", "family_reason", "flags",
]
REASONS = (
    "bad_id_format", "not_in_release", "obsolete", "not_phenotypic_abnormality", "label_mismatch", "quote_empty",
    "quote_not_found", "occurrence_not_found", "ambiguous_quote", "uncertain_negation", "status_disagrees_with_context",
    "subject_disagrees_with_context", "relative_not_named", "relative_mismatch",
    "conflicting_status", "duplicate", "redundant_ancestor",
)
# Flags: a rule detected nothing it could check (round 4), or, on a relative's row, reads
# the status otherwise. A flag stays on the row when a later step rejects it (round 5).
FLAGS = ("negation_unverified", "family_context_unverified", "status_unverified")
# Every file the skill writes under --output; one already there stops the run (AGENTS.md:
# check for existing output before writing).
OUTPUT_NAMES = ("report.md", "result.json", "phenopacket.json", "hpo_terms.tsv", "term_decisions.tsv", "proposals.json", "extract_reply.txt", "reproducibility")
# The trigger lists: recorded in result.json only when a --config file overrides them.
TRIGGER_KEYS = (
    "negation_pre", "negation_post", "negation_pseudo", "scope_termination", "post_scope_stops", "uncertain_pre", "uncertain_post",
    "experiencer_relatives", "experiencer_others", "experiencer_termination", "experiencer_reporting",
)

try:
    from clawbio.common.reproducibility import ReproCommand, ReproPath, write_checksums, write_environment_yml, write_portable_commands_sh
    from clawbio.common.report import Dataset, skill_version, write_result_json
except ImportError:  # run from a checkout without the package installed
    sys.path.insert(0, str(SKILL_DIR.parents[1]))
    from clawbio.common.reproducibility import ReproCommand, ReproPath, write_checksums, write_environment_yml, write_portable_commands_sh
    from clawbio.common.report import Dataset, skill_version, write_result_json


def _load_sibling(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


cio = _load_sibling("hpo_contract_io")
ont = _load_sibling("hpo_ontology")
ctx = _load_sibling("hpo_context")

VERSION = skill_version(__file__)
CONTRACTS = {name: cio.contract_of(cio.load_schema(name)) for name in ("phenopacket", "hpo-terms")}


class SkillError(Exception):
    """A problem with the inputs that stops the run; the message is shown to the user."""


# ------------------------------------------------------------------ defaults


def load_defaults(config: Path | None = None) -> dict:
    """The values of the defaults file, overridden by ``config`` ({name: value})."""
    return load_settings(config)[0]


def load_settings(config: Path | None = None) -> tuple[dict, dict]:
    """(values, overrides): the defaults file overridden by ``config``, and the overrides alone."""
    raw = json.loads(DEFAULTS_FILE.read_text(encoding="utf-8"))
    values = {name: entry["value"] for name, entry in raw.items() if not name.startswith("_")}
    applied: dict = {}
    if config is not None:
        try:
            overrides = json.loads(Path(config).read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as error:
            raise SkillError(f"cannot read the config file {Path(config).name}: {error}") from error
        if not isinstance(overrides, dict):
            raise SkillError("the config file must hold one JSON object of {name: value}")
        unknown = sorted(set(overrides) - set(values))
        if unknown:
            raise SkillError(f"unknown config keys {unknown}; known: {sorted(values)}")
        for name, value in overrides.items():
            values[name] = value["value"] if isinstance(value, dict) and "value" in value and name != "phenopacket_hpo_resource" else value
            applied[name] = values[name]
    return values, applied


# ------------------------------------------------------------------ validation


@dataclass
class Decision:
    proposal: dict
    decision: str = "rejected"
    reason: str | None = None
    changes: list[str] = field(default_factory=list)
    hpo_id: str | None = None
    hpo_label: str | None = None
    status: str | None = None
    subject: str | None = None
    relative: str | None = None
    quote_start: int | None = None
    quote_end: int | None = None
    suggestions: list[str] = field(default_factory=list)
    negation_cue: str | None = None
    family_reason: str | None = None
    # Terms a rule could not assess (policy of 2026-12-06, round 4): not assessable is never
    # negative, so the term is kept and marked. The marks stay when a later step (a
    # conflict, a duplicate) rejects the row.
    flags: list[str] = field(default_factory=list)

    def reject(self, reason: str, suggestions: list[str] | None = None) -> Decision:
        self.decision, self.reason = "rejected", reason
        if suggestions is not None:
            self.suggestions = suggestions
        return self


def _canonical(proposal: dict) -> str:
    return json.dumps(proposal, sort_keys=True, ensure_ascii=False)


def _norm(text: str) -> str:
    return " ".join(text.split()).casefold()


def _occurrences(text: str, quote: str) -> list[int]:
    found, start = [], text.find(quote)
    while start != -1:
        found.append(start)
        start = text.find(quote, start + 1)
    return found


def _strip_modifier(name: str, modifiers: list[str]) -> str:
    words = name.split()
    return " ".join(words[1:]) if len(words) > 1 and words[0] in {m.casefold() for m in modifiers} else name


def _same_relative(a: str, b: str) -> bool:
    """Two normalised names of one relative: equal once hyphens and spaces are left out
    ("step-mother", "stepmother", "step mother"; "brother-in-law", "brother in law")."""
    return re.sub(r"[-\s]", "", a) == re.sub(r"[-\s]", "", b)


def _term_names(term_id: str, ontology, s: dict) -> list[str]:
    term = ontology.terms[term_id]
    return [term.name] + [text for text, scope in term.synonyms if scope in s["label_synonym_scopes"]]


def _name_pattern(name: str, variants: list[list[str]]) -> re.Pattern:
    """A term name as a pattern over report text: case ignored, any run of white space, the
    spelling variants of ``finding_spelling_variants`` ("hypokalaemia" for "Hypokalemia"),
    and an optional plural ending."""
    pieces = []
    for word in name.split():
        w = re.escape(word.casefold())
        for long, short in variants:
            w = w.replace(re.escape(short), "(?:" + re.escape(long) + "|" + re.escape(short) + ")")
        pieces.append(w)
    return re.compile(r"(?<!\w)" + r"\s+".join(pieces) + r"(?:s|es)?(?!\w)", re.IGNORECASE)


def finding_span(quote: str, term_id: str, ontology, s: dict) -> tuple[int, int, bool]:
    """(start, end, named) of the finding inside the quote: the earliest, then longest, match
    of the term's name or a synonym, with named True; the whole quote and False when none
    matches. Negation and family are judged on this span, so a cue elsewhere in the quote
    ("palpitations, no syncope") does not reach the finding."""
    best = None
    for name in _term_names(term_id, ontology, s):
        if " ".join(name.split()).casefold() == " ".join(quote.split()).casefold():
            return (0, len(quote), True)
        for m in _name_pattern(name, s["finding_spelling_variants"]).finditer(quote):
            key = (m.start(), -(m.end() - m.start()))
            if best is None or key < best[0]:
                best = (key, (m.start(), m.end()))
            break
    return (*best[1], True) if best else (0, len(quote), False)


def _cue_in_name(cue: str | None, cue_span: tuple[int, int] | None, quote_span: tuple[int, int], term_id: str, ontology, s: dict) -> bool:
    """Whether the negation cue is part of the finding itself: the cue found stands inside
    the quote, and, less its verbs, is made of words of the term's name or an EXACT synonym
    ("Reflexes are absent at the ankles" for Absent Achilles reflex). A cue outside the
    quote ("There is no motor delay" quoted as "Motor delay") always negates, even when
    the quote holds the same word ("She does not have motor developmental milestones not
    achieved"), and a RELATED synonym ("No development of motor milestones") never counts."""
    if not cue or cue_span is None or not (quote_span[0] <= cue_span[0] and cue_span[1] <= quote_span[1]):
        return False
    ignore = {w.casefold() for w in s["label_cue_ignore_words"]}
    core = [w for w in cue.casefold().split() if w not in ignore]
    if not core:
        return False
    term = ontology.terms[term_id]
    names = [term.name] + [text for text, scope in term.synonyms if scope in s["label_cue_synonym_scopes"]]
    for name in names:
        words = set(re.findall(r"[\w'-]+", name.casefold()))
        if all(w in words for w in core):
            return True
    return False


def _check_one(report: str, proposal: dict, ontology, lex, s: dict) -> Decision:
    d = Decision(proposal=proposal)
    proposed = proposal["hpo_id"]
    if not ont.valid_id_format(proposed):
        return d.reject("bad_id_format")
    primary, how = ontology.resolve(proposed)
    if how == "unknown":
        return d.reject("not_in_release")
    if how == "obsolete":
        term = ontology.terms[proposed]
        return d.reject("obsolete", term.replaced_by + term.consider)
    if how == "alt_id":
        d.changes.append(f"alt_id_mapped:{proposed}")
    d.hpo_id, d.hpo_label = primary, ontology.terms[primary].name
    if not ontology.is_descendant_of(primary, s["phenotypic_abnormality_root"]):
        return d.reject("not_phenotypic_abnormality")
    scopes = s["label_synonym_scopes"]
    if not ontology.label_matches(primary, proposal["hpo_label"], scopes):
        return d.reject("label_mismatch", [i for i in ontology.ids_with_label(proposal["hpo_label"], scopes) if ontology.is_descendant_of(i, s["phenotypic_abnormality_root"])])

    quote = proposal["quote"]
    if not quote.strip():
        return d.reject("quote_empty")
    places = _occurrences(report, quote)
    if not places:
        return d.reject("quote_not_found")
    a, b, named = finding_span(quote, primary, ontology, s)
    if "occurrence" in proposal:
        if proposal["occurrence"] > len(places):
            return d.reject("occurrence_not_found")
        start = places[proposal["occurrence"] - 1]
        c = ctx.context_of(report, start + a, start + b, lex, finding_words=named)
    else:
        contexts = [ctx.context_of(report, p + a, p + b, lex, finding_words=named) for p in places]
        if len({(c.negation, c.family, c.relative) for c in contexts}) > 1:
            return d.reject("ambiguous_quote")
        start, c = places[0], contexts[0]
    d.quote_start, d.quote_end = start, start + len(quote)
    d.negation_cue, d.family_reason = c.negation_cue, c.family_reason
    negation = c.negation
    # ``present``: the rules do not merely find no negation, they read the finding as
    # present: a cue that is the term's own name, a double negative, or a late onset.
    present = False
    quote_span = (d.quote_start, d.quote_end)
    if negation == "affirmed" and c.double_negative and _cue_in_name(c.double_negative.split()[-1], c.double_span, quote_span, primary, ontology, s):
        # "Achilles reflexes are not absent" for Absent Achilles reflex: "absent" is the
        # finding, so "not" negates it.
        negation = "negated"
        d.negation_cue = c.double_negative
    elif negation == "negated" and _cue_in_name(c.negation_cue, c.cue_span, quote_span, primary, ontology, s):
        # "Reflexes are absent at the ankles" for Absent Achilles reflex: the cue is the finding.
        negation, present = "affirmed", True
        d.negation_cue = f"{c.negation_cue} (part of the term's name: present)"
    elif negation == "affirmed" and c.double_negative:
        # "Hearing is not normal": the two cancel.
        present = True
        d.negation_cue = f"{c.double_negative} (double negative: present)"
    elif negation == "affirmed" and c.onset:
        # "did not have seizures until age 5": the finding began late.
        present = True
        d.negation_cue = f"{c.onset} (late onset: present)"

    if negation == "possible":
        return d.reject("uncertain_negation")
    status = proposal["status"]
    is_proband = proposal["subject"] == "proband"
    # A status the context rules contradict is rejected, never rewritten: the rules are
    # imperfect, and asking the proposer is safer than flipping (decision of 2026-12-06).
    # That holds both ways: observed where the rules read an absence, and excluded where
    # they read the finding as present (round 5, decision 3; as in 0.1.2). On a relative's
    # row, which never reaches the Phenopacket, the term is kept and flagged (round 4, B2).
    # An exclusion with no cue either way is not a contradiction: kept and flagged (round 4, A1).
    if negation == "negated" and status == "observed":
        if is_proband:
            return d.reject("status_disagrees_with_context", ["excluded"])
        d.flags.append("status_unverified")
    if negation != "negated" and status == "excluded":
        if not present:
            d.flags.append("negation_unverified")
        elif is_proband:
            return d.reject("status_disagrees_with_context", ["observed"])
        else:
            d.flags.append("status_unverified")

    if is_proband:
        # The subject too is never rewritten (decision of 2026-12-06, round 3): a proband
        # term the family rules give to a relative is sent back, with that relative.
        if c.family:
            return d.reject("subject_disagrees_with_context", [c.relative] if c.relative else [])
        subject, relative = "proband", None
    else:
        subject = "relative"
        named = ctx.normalize_relative(proposal.get("relative"), lex)
        if not c.family or not c.relative:
            # The rules see no family clause, or no relative in it: not assessable, so the
            # proposer's relative is kept and flagged (round 4, A2). With none named, or a
            # name that holds no kinship word ("has"), there is no relative to keep (round
            # 5, decision 4; the words are the family trigger list and, since round 6,
            # relative_name_only_words). The word is looked for in the name as proposed: it
            # may stand in a parenthetical ("II-2 (maternal grandmother)").
            if not named or not ctx.names_kin(proposal.get("relative"), lex):
                return d.reject("relative_not_named")
            d.flags.append("family_context_unverified")
            relative = named
        else:
            # The named relative must be the one whose clause holds the quote (review
            # finding 5). Case, articles, possessive pronouns and a trailing parenthetical
            # are ignored, and so are hyphens and spaces ("stepmother" for "step-mother" or
            # "step mother", round 6); the
            # proposer may leave out a modifier the text has ("cousin" for "maternal
            # cousin"), never add or change one.
            if not any(_same_relative(named, known) for known in (c.relative, _strip_modifier(c.relative, s["relative_modifiers"]))):
                return d.reject("relative_mismatch", [c.relative])
            relative = c.relative
            if named != relative:
                d.changes.append(f"relative_renamed:{relative}")
    d.status, d.subject, d.relative = status, subject, relative
    d.decision = "accepted"
    return d


def _resolve_groups(decisions: list[Decision], ontology) -> None:
    """Conflicts, duplicates and redundant terms, per subject and relative. Set-based, so
    the outcome does not depend on the order of the decisions."""
    groups: dict[tuple, list[Decision]] = {}
    for d in decisions:
        if d.decision == "accepted":
            groups.setdefault((d.subject, d.relative), []).append(d)
    for members in groups.values():
        observed = {d.hpo_id for d in members if d.status == "observed"}
        # A status conflict never rejects an observed term (round 5, decision 1, extending
        # A3 of round 4): the exclusion is rejected alone, whether or not the rules found a
        # cue for it. A cue shows that a negation reaches the quote, not that the excluded
        # term fits it, and the observed proband set is the one scored downstream.
        for d in members:
            if d.status == "excluded":
                met = sorted(o for o in observed if o == d.hpo_id or d.hpo_id in ontology.ancestors(o))
                if met:
                    d.reject("conflicting_status", met)
        live = [d for d in members if d.decision == "accepted"]
        by_term: dict[tuple[str, str], list[Decision]] = {}
        for d in live:
            by_term.setdefault((d.hpo_id, d.status), []).append(d)
        for same in by_term.values():
            # A row the rules could check comes before a flagged one; then the earliest quote.
            same.sort(key=lambda d: (bool(d.flags), d.quote_start, d.quote_end, _canonical(d.proposal)))
            for d in same[1:]:
                d.reject("duplicate", [f"{same[0].hpo_id}@{same[0].quote_start}"])
        live = [d for d in members if d.decision == "accepted"]
        # The true-path rule for observed terms only (PLAN 5.2): an observed ancestor of an
        # observed term adds nothing. Excluded descendants are kept (round 4, A4): each is a
        # statement of its own, and dropping one loses information when the broader
        # exclusion is wrong.
        obs = {d.hpo_id for d in live if d.status == "observed"}
        for d in live:
            if d.status == "observed":
                below = sorted(b for b in obs if b != d.hpo_id and d.hpo_id in ontology.ancestors(b))
                if below:
                    d.reject("redundant_ancestor", below)


def validate_terms(report: str, terms: list[dict], ontology, lex, settings: dict) -> list[Decision]:
    """One decision per proposed term, in a canonical order that does not depend on the
    order of ``terms``."""
    ordered = sorted(terms, key=_canonical)
    decisions = [_check_one(report, copy.deepcopy(t), ontology, lex, settings) for t in ordered]
    _resolve_groups(decisions, ontology)
    return decisions


# ------------------------------------------------------------------ inputs


def _read_report(path: Path) -> tuple[str, str]:
    try:
        data = Path(path).read_bytes()
    except OSError as error:
        raise SkillError(f"cannot read the report {Path(path).name}: {error}") from error
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as error:
        raise SkillError(f"the report {Path(path).name} is not UTF-8 text: {error}") from error
    if not text.strip():
        raise SkillError(f"the report {Path(path).name} is empty")
    return text, hashlib.sha256(data).hexdigest()


def _check_proposals(doc) -> list[str]:
    import jsonschema

    schema = json.loads(PROPOSALS_SCHEMA.read_text(encoding="utf-8"))
    validator = jsonschema.Draft202012Validator(schema)
    return [f"{e.json_path}: {e.message}" for e in sorted(validator.iter_errors(doc), key=lambda e: (e.json_path, e.message))]


def read_proposals(path: Path) -> dict:
    try:
        doc = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        raise SkillError(f"cannot read the proposals file {Path(path).name}: {error}") from error
    problems = _check_proposals(doc)
    if problems:
        raise SkillError(f"the proposals file {Path(path).name} breaks hpo_proposals.schema.json: " + "; ".join(problems[:5]))
    return doc


@dataclass
class OntologySource:
    ontology: object
    dataset: Dataset
    label: str


def load_ontology(settings: dict, *, hpo_obo: Path | None, refs_dir: Path | None, demo: bool) -> OntologySource:
    if demo and hpo_obo is None:
        o = ont.load_obo(DEMO_ONTOLOGY)
        return OntologySource(o, Dataset("clawbio", f"skills/{SKILL_NAME}/demo/hp_slice.obo", o.release or "unknown"), f"bundled slice of HPO v{o.release} ({len(o.terms)} terms)")
    if hpo_obo is not None:
        o = ont.load_obo(hpo_obo)
        if o.release is None:
            raise SkillError(f"{Path(hpo_obo).name} names no release in its data-version header")
        if o.sha256 == settings["hpo_obo_sha256"]:
            return OntologySource(o, Dataset("https://github.com", _release_name(settings), o.release), f"HPO v{o.release} (pinned file, given with --hpo-obo)")
        kind = "slice" if o.is_slice else "file"
        name = f"skills/{SKILL_NAME}/demo/hp_slice.obo" if Path(hpo_obo).resolve() == DEMO_ONTOLOGY.resolve() else Path(hpo_obo).name
        namespace = "clawbio" if name.startswith("skills/") else "file"
        return OntologySource(o, Dataset(namespace, name, o.release), f"HPO v{o.release} ({kind} given with --hpo-obo, not the pinned release file)")
    root = refs_dir or os.environ.get(settings["refs_dir_env"]) or settings["refs_dir_fallback"]
    path = ont.ensure_release(
        Path(root), release=settings["hpo_release"], url=settings["hpo_obo_url"], sha256=settings["hpo_obo_sha256"],
        size=settings["hpo_obo_size"], timeout=settings["download_timeout_seconds"],
    )
    o = ont.load_obo(path)
    return OntologySource(o, Dataset("https://github.com", _release_name(settings), o.release or settings["hpo_release"]), f"HPO v{o.release} (pinned release, cached under the references root)")


def _release_name(settings: dict) -> str:
    return settings["hpo_obo_url"].split("://", 1)[1].split("/", 1)[1]


DEFAULTS_RAW = json.loads(DEFAULTS_FILE.read_text(encoding="utf-8"))


# ------------------------------------------------------------------ extract


def agent_procedure() -> str:
    """The agent procedure of SKILL.md, between its two markers; the prompt quotes it."""
    text = (SKILL_DIR / "SKILL.md").read_text(encoding="utf-8")
    try:
        body = text.split(PROCEDURE_START, 1)[1].split(PROCEDURE_END, 1)[0]
    except IndexError as error:
        raise SkillError("SKILL.md has no agent procedure between its markers") from error
    return body.strip()


def build_prompts(report: str) -> tuple[str, str]:
    system = (
        "You read one medical report and propose Human Phenotype Ontology terms for the proband. "
        "Follow this procedure exactly:\n\n" + agent_procedure() + "\n\n"
        "Reply with one JSON object and nothing else, in this form:\n"
        '{"proposals_version": "1", "terms": [{"hpo_id": "HP:0000000", "hpo_label": "term name", '
        '"status": "observed" or "excluded", "subject": "proband" or "relative", "relative": null or "mother", '
        '"quote": "exact words copied from the report"}], "unmapped": ["findings you could not map"]}'
    )
    prompt = "The report, between the two marker lines:\n-----BEGIN REPORT-----\n" + report + "\n-----END REPORT-----"
    return system, prompt


def parse_reply(text: str) -> dict:
    fenced = re.search(r"```(?:json)?\s*(\{.*\})\s*```", text, re.DOTALL)
    candidate = fenced.group(1) if fenced else text[text.find("{") : text.rfind("}") + 1] if "{" in text else ""
    try:
        doc = json.loads(candidate)
    except json.JSONDecodeError as error:
        raise SkillError(f"the model's reply holds no JSON object ({error}); it began: {text[:200]!r}") from error
    if not isinstance(doc, dict):
        raise SkillError(f"the model's reply is not a JSON object; it began: {text[:200]!r}")
    doc.setdefault("proposals_version", "1")
    return doc


def extract_model_params(settings: dict, effort: str | None) -> dict | None:
    """The generation settings sent to the provider: extract_model_params, with --effort under
    the key extract_effort_param names."""
    params = dict(settings["extract_model_params"] or {})
    if effort:
        params[settings["extract_effort_param"]] = effort
    return params or None


def extract_proposals(report: str, report_sha: str, *, provider_name: str, model: str, effort: str | None, base_url: str | None, timeout: float, settings: dict, provider_factory=None) -> tuple[dict, str]:
    """(proposals, the model's raw reply). Writes nothing."""
    from clawbio.providers import ProviderError, create_provider

    factory = provider_factory or create_provider
    system, prompt = build_prompts(report)
    kwargs = {"model": model, "timeout": timeout}
    if base_url:
        kwargs["base_url"] = base_url
    params = extract_model_params(settings, effort)
    try:
        provider = factory(provider_name, **kwargs)
        with provider:
            result = provider.generate(prompt, system=system, max_output_tokens=settings["extract_max_output_tokens"], model_params=params)
    except (ProviderError, ValueError, ImportError) as error:
        raise SkillError(f"extract failed: {error}") from error
    doc = parse_reply(result.text)
    used_effort = (params or {}).get(settings["extract_effort_param"]) or "provider-default"
    doc["producer"] = {"agent": f"clawbio.providers:{result.provider}", "model": result.model, "effort": str(used_effort)}
    doc["report_sha256"] = report_sha
    problems = _check_proposals(doc)
    if problems:
        raise SkillError("the model's reply breaks hpo_proposals.schema.json: " + "; ".join(problems[:5]))
    return doc, result.text


# ------------------------------------------------------------------ outputs


def _cell(value) -> str:
    if value is None:
        return ""
    if isinstance(value, list):
        return ";".join(str(v) for v in value)
    text = str(value)
    return text.replace("\\", "\\\\").replace("\t", "\\t").replace("\n", "\\n").replace("\r", "\\r")


def _decision_row(d: Decision) -> dict:
    p = d.proposal
    return {
        "decision": d.decision, "reason": d.reason, "proposed_hpo_id": p["hpo_id"], "proposed_label": p["hpo_label"],
        "proposed_status": p["status"], "proposed_subject": p["subject"], "proposed_relative": p.get("relative"),
        "quote": p["quote"], "hpo_id": d.hpo_id if d.decision == "accepted" else None, "hpo_label": d.hpo_label if d.decision == "accepted" else None,
        "status": d.status if d.decision == "accepted" else None, "subject": d.subject if d.decision == "accepted" else None,
        "relative": d.relative if d.decision == "accepted" else None, "quote_start": d.quote_start, "quote_end": d.quote_end,
        "changes": d.changes, "suggestions": d.suggestions, "negation_cue": d.negation_cue, "family_reason": d.family_reason,
        "flags": d.flags,
    }


def _row_order(d: Decision) -> tuple:
    return (d.subject != "proband", d.relative or "", d.quote_start, d.hpo_id)


def _conflicts(decisions: list[Decision]) -> list[dict]:
    """Every exclusion rejected as a conflict, with the accepted observed terms it met (the
    same term, or a more specific one, of the same person)."""
    kept: dict[tuple, list[Decision]] = {}
    for d in decisions:
        if d.decision == "accepted" and d.status == "observed":
            kept.setdefault((d.subject, d.relative, d.hpo_id), []).append(d)
    out = []
    for d in decisions:
        if d.reason == "conflicting_status":
            partners = [k for i in d.suggestions for k in kept.get((d.subject, d.relative, i), [])]
            out.append({
                "hpo_id": d.hpo_id, "hpo_label": d.hpo_label, "status": d.status, "subject": d.subject, "relative": d.relative,
                "quote": d.proposal["quote"], "quote_start": d.quote_start, "quote_end": d.quote_end, "conflicts_with": list(d.suggestions),
                "flags": list(d.flags),
                "kept_observed": [
                    {"hpo_id": k.hpo_id, "hpo_label": k.hpo_label, "quote": k.proposal["quote"], "quote_start": k.quote_start, "quote_end": k.quote_end}
                    for k in sorted(partners, key=lambda k: (k.hpo_id, k.quote_start))
                ],
            })
    return sorted(out, key=lambda c: (c["subject"] != "proband", c["relative"] or "", c["hpo_id"], c["status"], c["quote_start"]))


def build_outputs(*, report_path: Path, report_sha: str, doc: dict, decisions: list[Decision], source: OntologySource, settings: dict, case_id: str | None, subject_id: str) -> tuple[dict[str, bytes], dict]:
    """({file name: content}, summary). Every contract file is checked here, before anything
    is written, so a failure leaves no output behind."""
    producer = doc.get("producer") or {}
    model, effort = producer.get("model"), producer.get("effort") if producer.get("model") else None
    accepted = sorted((d for d in decisions if d.decision == "accepted"), key=_row_order)
    rows = [
        {
            "case_id": case_id, "subject": d.subject, "relative": d.relative, "hpo_id": d.hpo_id, "hpo_label": d.hpo_label,
            "status": d.status, "quote": d.proposal["quote"], "quote_start": d.quote_start, "quote_end": d.quote_end,
            "report_sha256": report_sha, "hpo_release": source.ontology.release, "producer_skill": SKILL_NAME,
            "producer_version": VERSION, "model": model, "effort": effort,
        }
        for d in accepted
    ]
    schema = cio.load_schema("hpo-terms")
    problems = cio.validate_rows(rows, schema) + cio.check_hpo_quotes(rows, report_path)
    if problems:
        raise SkillError("internal error: hpo_terms rows break hpo-terms/1.0: " + "; ".join(problems[:5]))
    files: dict[str, bytes] = {}

    proband = [d for d in accepted if d.subject == "proband"]
    if proband:
        features = []
        for d in proband:
            feature = {"type": {"id": d.hpo_id, "label": d.hpo_label}}
            if d.status == "excluded":
                feature["excluded"] = True
            features.append(feature)
        resource = dict(settings["phenopacket_hpo_resource"])
        resource["version"] = source.ontology.release
        packet = {
            "id": case_id or f"hpo-extractor-{report_sha[:12]}",
            "subject": {"id": subject_id},
            "phenotypicFeatures": features,
            "metaData": {
                "created": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                "createdBy": f"{SKILL_NAME} {VERSION}",
                "resources": [{k: resource[k] for k in ("id", "name", "url", "version", "namespacePrefix", "iriPrefix")}],
                "phenopacketSchemaVersion": "2.0",
            },
        }
        problems = cio.validate(packet, cio.load_schema("phenopacket"))
        if problems:
            raise SkillError("the Phenopacket breaks phenopacket/1.0 (check --case-id and --subject-id): " + "; ".join(problems[:5]))
        files["phenopacket.json"] = (json.dumps(packet, indent=2, ensure_ascii=False) + "\n").encode("utf-8")

    files["hpo_terms.tsv"] = _tsv_bytes(rows, schema)
    lines = [f"#hpo-extractor term decisions (skill-local table, not an interchange contract); HPO v{source.ontology.release}", "\t".join(DECISION_COLUMNS)]
    for d in accepted + sorted((d for d in decisions if d.decision == "rejected"), key=lambda d: _canonical(d.proposal)):
        row = _decision_row(d)
        lines.append("\t".join(_cell(row[c]) for c in DECISION_COLUMNS))
    files["term_decisions.tsv"] = ("\n".join(lines) + "\n").encode("utf-8")
    files["proposals.json"] = (json.dumps(doc, indent=2, ensure_ascii=False) + "\n").encode("utf-8")

    count = lambda pred: sum(1 for d in decisions if pred(d))  # noqa: E731
    reasons = {}
    for d in decisions:
        if d.decision == "rejected":
            reasons[d.reason] = reasons.get(d.reason, 0) + 1
    changes = {}
    flags = {}
    for d in accepted:
        for c in d.changes:
            key = c.split(":", 1)[0]
            changes[key] = changes.get(key, 0) + 1
        for f in d.flags:
            flags[f] = flags.get(f, 0) + 1
    summary = {
        "report": Path(report_path).name,
        "report_sha256": report_sha,
        "case_id": case_id,
        "subject_id": subject_id,
        "hpo_release": source.ontology.release,
        "ontology": source.label,
        "ontology_is_slice": bool(source.ontology.is_slice),
        "proposed": len(decisions),
        "accepted": len(accepted),
        "rejected": count(lambda d: d.decision == "rejected"),
        "proband_observed": sum(1 for d in proband if d.status == "observed"),
        "proband_excluded": sum(1 for d in proband if d.status == "excluded"),
        "relative_rows": len(accepted) - len(proband),
        "rejections": dict(sorted(reasons.items())),
        "changes": dict(sorted(changes.items())),
        "flags": dict(sorted(flags.items())),
        "conflicts": _conflicts(decisions),
        "phenopacket_written": bool(proband),
        "model": model,
        "effort": effort,
        "contracts": CONTRACTS,
    }
    return files, summary


def _tsv_bytes(rows: list[dict], schema: dict) -> bytes:
    """The bytes cio.write_tsv writes, made in memory through a temporary file."""
    import tempfile

    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "hpo_terms.tsv"
        cio.write_tsv(rows, schema, path)
        return path.read_bytes()


def _report_md(summary: dict, decisions: list[Decision], doc: dict) -> str:
    accepted = sorted((d for d in decisions if d.decision == "accepted"), key=_row_order)
    lines = [
        "# HPO extraction report",
        "",
        f"**Report**: `{summary['report']}` (sha256 `{summary['report_sha256'][:16]}...`)  ",
        f"**Ontology**: {summary['ontology']}  ",
        f"**Proposed by**: {(doc.get('producer') or {}).get('agent') or 'not stated'}; model {summary['model'] or 'none'}, effort {summary['effort'] or 'none'}  ",
        f"**Skill version**: {VERSION}",
        "",
        f"{summary['proposed']} terms proposed, {summary['accepted']} accepted, {summary['rejected']} rejected. "
        f"Proband: {summary['proband_observed']} observed, {summary['proband_excluded']} excluded. Relatives: {summary['relative_rows']} rows.",
        "",
        "## Accepted terms",
        "",
        "| Subject | Term | Status | Quote | Location | Changed by the validator | Flags |",
        "|---|---|---|---|---|---|---|",
    ]
    for d in accepted:
        who = "proband" if d.subject == "proband" else f"relative ({d.relative})"
        lines.append(f"| {who} | {d.hpo_id} {d.hpo_label} | {d.status} | \"{_md(d.proposal['quote'])}\" | {d.quote_start}..{d.quote_end} | {', '.join(d.changes) or '-'} | {', '.join(d.flags) or '-'} |")
    if summary["flags"]:
        lines += [
            "",
            "## Flagged terms",
            "",
            "These terms are accepted and are in the outputs, but a rule could not assess them: not assessable is never negative. "
            + ", ".join(f"{name} {n}" for name, n in summary["flags"].items()) + ". "
            "`negation_unverified`: excluded, and the rules find no cue either way (no negation in scope, and nothing that reads the finding as present). "
            "`family_context_unverified`: a relative's term where the rules find no family clause or no relative; the proposer's relative is kept. "
            "`status_unverified`: a relative's term whose status the rules read otherwise (observed where they read an absence, "
            "or excluded where they read the finding as present); the same disagreement on a proband term is a rejection. Read their quotes. "
            "`hpo_terms.tsv` and the Phenopacket carry no flag: a flagged exclusion looks there like any other.",
        ]
    if summary["conflicts"]:
        lines += [
            "",
            "## Conflicts",
            "",
            "**Warning**: these terms were proposed excluded while the same term, or a more specific one, was proposed observed for the same person. "
            "The exclusion is rejected and the observed term is kept, whether or not the rules found a negation cue for the exclusion "
            "(a cue shows that a negation reaches the quote, not that the excluded term fits it). One of the two is wrong and the rules cannot tell which: "
            "read both quotes, and if the report states the absence, propose again without the observed term.",
            "",
            "| Subject | Excluded term (rejected) | Quote | Location | Flags | Observed term kept |",
            "|---|---|---|---|---|---|",
        ]
        for c in summary["conflicts"]:
            who = "proband" if c["subject"] == "proband" else f"relative ({c['relative']})"
            kept = "; ".join(f"{k['hpo_id']} {k['hpo_label']} \"{_md(k['quote'])}\" {k['quote_start']}..{k['quote_end']}" for k in c["kept_observed"]) or ", ".join(c["conflicts_with"])
            lines.append(f"| {who} | {c['hpo_id']} {c['hpo_label']} | \"{_md(c['quote'])}\" | {c['quote_start']}..{c['quote_end']} | {', '.join(c['flags']) or '-'} | {kept} |")
    rejected = [d for d in decisions if d.decision == "rejected"]
    lines += ["", "## Rejected proposals", ""]
    if rejected:
        lines += ["| Proposed term | Quote | Reason | What the rules read | Flags |", "|---|---|---|---|---|"]
        for d in sorted(rejected, key=lambda d: (d.reason, _canonical(d.proposal))):
            lines.append(f"| {d.proposal['hpo_id']} {_md(d.proposal['hpo_label'])} | \"{_md(d.proposal['quote'])}\" | {d.reason} | {', '.join(d.suggestions) or '-'} | {', '.join(d.flags) or '-'} |")
        lines += [
            "",
            "\"What the rules read\" is not a correction to apply. For a status, subject or relative reason it is the status or the relative "
            "the context rules read in the text, and the rules are imperfect: read the sentence first. For `obsolete` and `label_mismatch` it is "
            "the identifier the ontology gives; for `conflicting_status`, `duplicate` and `redundant_ancestor` it is the other term.",
        ]
    else:
        lines.append("None.")
    unmapped = doc.get("unmapped") or []
    if unmapped:
        lines += ["", "## Findings the proposer could not map", ""] + [f"- {_md(u)}" for u in unmapped]
    lines += [
        "",
        "## Output files",
        "",
        f"- `phenopacket.json` ({summary['contracts']['phenopacket']}): proband terms only" + ("" if summary["phenopacket_written"] else " - not written: no proband term was accepted"),
        f"- `hpo_terms.tsv` ({summary['contracts']['hpo-terms']}): every accepted term with its quote and offsets; relatives on their own rows",
        "- `term_decisions.tsv`: every proposal, accepted or rejected, with the reason",
        "- `proposals.json`: the proposals that were validated",
        "",
        "Locations are offsets into the report in Unicode code points from 0, end excluded. "
        "A term the validator rejected is not in the Phenopacket; propose it again with the ontology's identifier or a corrected quote. "
        "The validator checks that each quote is in the report and what its context says; it does not check that the quote means the term.",
        "",
        f"This product is using the Human Phenotype Ontology (version {summary['hpo_release']}). " + HPO_CITATION + f" Licence: {HPO_LICENCE_URL}.",
        "",
        f"*{DISCLAIMER}*",
        "",
    ]
    return "\n".join(lines)


def _md(text: str) -> str:
    return text.replace("|", "\\|").replace("\n", " ").replace("\r", " ")


def _reproducibility(output_dir: Path, args: list) -> None:
    write_portable_commands_sh(
        output_dir,
        ReproCommand(script_path=Path("skills") / SKILL_NAME / "hpo_extractor.py", args=args, comment=f"{SKILL_NAME} {VERSION}"),
        repo_root=SKILL_DIR.parents[1],
    )
    write_environment_yml(output_dir, f"clawbio-{SKILL_NAME}", ["jsonschema>=4.26.0"])
    files = sorted(p for p in output_dir.rglob("*") if p.is_file() and p.name != "checksums.sha256")
    write_checksums(files, output_dir, anchor=output_dir)


# ------------------------------------------------------------------ CLI


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Validate proposed HPO terms against a medical report and a pinned HPO release, or extract them with a model, and write a Phenopacket and hpo_terms.tsv.")
    parser.add_argument("--input", type=Path, help="the report, UTF-8 text")
    parser.add_argument("--output", type=Path, help="output folder; it must not already hold this skill's output files")
    parser.add_argument("--demo", action="store_true", help="validate the bundled recorded proposal on the bundled synthetic report (no model, no network)")
    parser.add_argument("--proposals", type=Path, help="proposals JSON (hpo_proposals.schema.json) to validate")
    parser.add_argument("--extract", action="store_true", help="ask a model through clawbio.providers to propose terms, then validate them")
    parser.add_argument("--provider", choices=["openai", "ollama"], help="provider for --extract; there is no default")
    parser.add_argument("--model", help="model name for --extract")
    parser.add_argument("--effort", help="effort or reasoning level for --extract, sent to the provider as model_params reasoning_effort and recorded")
    parser.add_argument("--base-url", help="provider API base URL for --extract")
    parser.add_argument("--timeout", type=float, help="provider timeout in seconds for --extract (default: extract_timeout_seconds in hpo_defaults.json)")
    parser.add_argument("--hpo-obo", type=Path, help="an HPO hp.obo file to use instead of the pinned release")
    parser.add_argument("--refs-dir", type=Path, help="references root where the pinned HPO release is cached (else $CLAWBIO_REFS_DIR, else ~/.cache/clawbio/refs)")
    parser.add_argument("--case-id", help="case identifier for the Phenopacket and hpo_terms.tsv")
    parser.add_argument("--subject-id", help="the proband's sample identifier (Phenopacket subject.id)")
    parser.add_argument("--config", type=Path, help="JSON file of {name: value} overriding hpo_defaults.json")
    return parser


def _refuse_existing_output(output_dir: Path) -> None:
    present = sorted(name for name in OUTPUT_NAMES if (output_dir / name).exists())
    if present:
        raise SkillError(f"--output {output_dir.name} already holds {', '.join(present)}; give an empty or new folder (nothing was changed)")


def run(args, provider_factory=None) -> tuple[int, dict]:
    settings, overrides = load_settings(args.config)
    if not args.output:
        raise SkillError("--output is required")
    output_dir = Path(args.output)
    _refuse_existing_output(output_dir)
    if args.demo:
        report_path, proposals_path = DEMO_REPORT, DEMO_PROPOSALS
    else:
        if not args.input:
            raise SkillError("give --input <report.txt> with --proposals <file> or --extract, or run --demo")
        report_path, proposals_path = args.input, args.proposals
        if args.extract == bool(proposals_path):
            raise SkillError("give exactly one of --proposals <file> and --extract")
    report, report_sha = _read_report(report_path)
    reply = None
    if args.extract and not args.demo:
        if not args.provider or not args.model:
            raise SkillError("--extract needs --provider and --model")
        timeout = args.timeout if args.timeout is not None else settings["extract_timeout_seconds"]
        doc, reply = extract_proposals(report, report_sha, provider_name=args.provider, model=args.model, effort=args.effort, base_url=args.base_url, timeout=timeout, settings=settings, provider_factory=provider_factory)
    else:
        doc = read_proposals(proposals_path)
    if doc.get("report_sha256") and doc["report_sha256"] != report_sha:
        raise SkillError(f"the proposals were made on another report: their report_sha256 is not the checksum of {Path(report_path).name}")
    try:
        source = load_ontology(settings, hpo_obo=args.hpo_obo, refs_dir=args.refs_dir, demo=args.demo)
    except ont.OntologyError as error:
        raise SkillError(str(error)) from error
    lex = ctx.Lexicon.from_defaults(settings)
    decisions = validate_terms(report, doc["terms"], source.ontology, lex, settings)
    case_id = args.case_id or doc.get("case_id")
    subject_id = args.subject_id or doc.get("subject_id") or settings["subject_id"]
    files, summary = build_outputs(report_path=Path(report_path), report_sha=report_sha, doc=doc, decisions=decisions, source=source, settings=settings, case_id=case_id, subject_id=subject_id)
    summary["config_file"] = Path(args.config).name if args.config else None
    report_md = _report_md(summary, decisions, doc).encode("utf-8")

    # Everything is checked; write.
    output_dir.mkdir(parents=True, exist_ok=True)
    if reply is not None:
        files["extract_reply.txt"] = reply.encode("utf-8")
    for name, content in files.items():
        (output_dir / name).write_bytes(content)
    (output_dir / "report.md").write_bytes(report_md)
    data = {
        "decisions": [_decision_row(d) for d in sorted(decisions, key=lambda d: _canonical(d.proposal))],
        "unmapped": doc.get("unmapped") or [],
        "defaults": {k: v for k, v in settings.items() if k not in TRIGGER_KEYS},
        "config_overrides": overrides,
    }
    if not summary["phenopacket_written"]:
        status = "no_proband_terms"
    elif summary["conflicts"]:
        status = "warning"
    else:
        status = "ok"
    write_result_json(output_dir, SKILL_NAME, VERSION, summary, data, input_checksum=report_sha, datasets=[source.dataset], status=status, ok=bool(summary["phenopacket_written"]))
    record: list = ["--demo"] if args.demo else ["--input", ReproPath(Path(report_path).resolve())]
    if not args.demo:
        record += ["--proposals", ReproPath(output_dir / "proposals.json", anchor="output_dir") if args.extract else ReproPath(Path(proposals_path).resolve())]
    for flag, value in (("--hpo-obo", args.hpo_obo), ("--refs-dir", args.refs_dir), ("--config", args.config)):
        if value is not None:
            record += [flag, ReproPath(Path(value).resolve())]
    for flag, value in (("--case-id", args.case_id), ("--subject-id", args.subject_id)):
        if value:
            record += [flag, value]
    record += ["--output", ReproPath(output_dir, anchor="output_dir")]
    _reproducibility(output_dir, record)
    return (0 if summary["phenopacket_written"] else 1), summary


def main(argv: list[str] | None = None, provider_factory=None) -> int:
    args = build_parser().parse_args(argv)
    try:
        code, s = run(args, provider_factory=provider_factory)
    except SkillError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    print(f"{s['accepted']} of {s['proposed']} proposed terms accepted ({s['proband_observed']} observed, {s['proband_excluded']} excluded for the proband; {s['relative_rows']} relative rows); flags: {', '.join(f'{k} {v}' for k, v in s['flags'].items()) or 'none'}; HPO v{s['hpo_release']}; output in {args.output}")
    if s["conflicts"]:
        n = len(s["conflicts"])
        print(f"warning: {n} excluded term{'s' if n != 1 else ''} rejected as conflicting with an observed term, which is kept; see report.md", file=sys.stderr)
    if code:
        print("no proband term was accepted, so no Phenopacket was written; see term_decisions.tsv", file=sys.stderr)
    return code


if __name__ == "__main__":
    sys.exit(main())
