"""The rules of rna-evidence-linker, on typed rows. Nothing here reads a file.

A candidate variant meets the proband's lines of outliers.tsv and its gene's line of
blood_expression.tsv, and ``decide`` says which RNA evidence rows it gets. The order of
the questions is fixed (contracts/README.md, "RNA evidence and the tested set"):

1. A candidate without a variant gets one not-assessable row: an RNA row with a non-zero
   value names exactly one variant (evidence-row/1.0). The row carries every called line
   that names the gene, so that the report can list them.
2. Called outliers of the proband in the gene come first, whatever the read support and
   whatever the blood reference says. Each called line that fits the variant is one
   positive row; a splicing line is graded by how it fits (position and predicted effect,
   PLAN.md 7.2). A called line that lacks the value the comparison needs makes the variant
   not assessable; one that fits nothing makes it "assessed, nothing for it"; a call under
   another name of the gene, or at the gene's junction under another gene, makes it not
   assessable.
3. With nothing called: a gene the blood reference calls not expressed is not assessable
   (PLAN.md 5.2: "never negative"). So is a gene with no mapped splicing test of the
   proband, and one whose test is below the gene-level read-support cut-off.
4. Covered, nothing called: a splicing candidate (SpliceAI at or above the cut-off) gets
   evidence against only from one line that has a junction end near the variant, a
   junction within the span limit and reads at that junction; otherwise it is not
   assessable. Any other variant gets an assessed row with value 0.

Every cut-off comes from ``cfg`` (rel_defaults.json); none is written here.

Since version 0.1.2 the skill hands ``decide`` the expression lines of a table and no
other (user decision of 13 December 2026; ``ACCEPTED_OUTLIER_TYPES`` in
rna_evidence_linker.py). The rules for splicing and allelic lines are kept as they were,
because outliers/0.9 still defines those rows, and the tests run them below that gate. On
a file, questions 3 and 4 therefore end at "no mapped splicing test": a row is for, is
"assessed, nothing", or is not assessable, and none is against.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field

_SEQUENCE = re.compile(r"^(?P<contig>[0-9XYMT]+)-(?P<pos>[1-9][0-9]*)-(?P<ref>[ACGTN]+)-(?P<alt>[ACGTN]+)$")
_SYMBOLIC = re.compile(r"^(?P<contig>[0-9XYMT]+)-(?P<pos>[1-9][0-9]*)-(?P<end>[1-9][0-9]*)-(?P<ref>[ACGTN]+)-(?P<alt><[A-Z0-9:_]+>)$")

POSITIVE_TAG = {"splicing": "rna_splicing_outlier", "expression": "rna_expression_outlier", "allelic": "rna_allelic_outlier"}
KIND_ORDER = ("splicing", "allelic", "expression")
# How a called splicing line fits a variant, and the entry of positive.splicing that holds its value.
SPLICING_GRADES = {"end_and_predicted": "value", "end_only": "value_position_only", "inside_and_predicted": "value_inside_junction"}
SPLICING_REASON = {"end_and_predicted": "called_splicing", "end_only": "called_splicing_position_only", "inside_and_predicted": "called_splicing_inside_junction"}


def _finite(value) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def splice_class(score, candidate_min: float, against_max: float) -> str:
    """PLAN.md 5.2: a splicing candidate at ``candidate_min`` or more; ``against_max`` or
    less argues against a splice effect; between the two, indeterminate. An empty or
    non-finite score is not scored, which is never "no effect predicted"."""
    if not _finite(score):
        return "not_scored"
    if score >= candidate_min:
        return "candidate"
    if score <= against_max:
        return "argues_against"
    return "indeterminate"


def variant_span(key) -> tuple[str, int, int] | None:
    """Contig and the 1-based, inclusive span of the REF allele; POS to END for a symbolic
    allele. None for no key or a key that is not one."""
    if not isinstance(key, str):
        return None
    match = _SYMBOLIC.match(key)
    if match:
        return match["contig"], int(match["pos"]), int(match["end"])
    match = _SEQUENCE.match(key)
    if match:
        start = int(match["pos"])
        return match["contig"], start, start + len(match["ref"]) - 1
    return None


def symbolic_alt(key) -> str | None:
    match = _SYMBOLIC.match(key) if isinstance(key, str) else None
    return match["alt"] if match else None


def junction_fit(span, contig, start, end, flank: int) -> tuple[str, int] | None:
    """Where a variant lies with respect to a junction that runs from ``start`` to ``end``
    (1-based, the two splice sites it joins), on the same contig:

    - ``("end", d)``: the variant's span is within ``flank`` bases of the junction's first
      or last base; ``d`` is the distance to the nearer of the two, 0 when the span holds it;
    - ``("inside", d)``: the span overlaps start..end and is farther than ``flank`` from both;
    - ``None``: elsewhere, on another contig, or a position is missing or not finite.

    Overlap with the whole span is not nearness: a junction is as long as the intron or
    the range it joins, and the reads that test it sit at its two ends.
    """
    if span is None or contig is None or not _finite(start) or not _finite(end):
        return None
    v_contig, v_start, v_end = span
    if v_contig != contig:
        return None

    def gap(position) -> int:
        return 0 if v_start <= position <= v_end else int(min(abs(v_start - position), abs(v_end - position)))

    distance = min(gap(start), gap(end))
    if distance <= flank:
        return "end", distance
    if v_start <= end and v_end >= start:
        return "inside", distance
    return None


def junction_length(line: dict) -> int | None:
    """Bases from the junction's first to its last base, both included; None without both."""
    start, end = line.get("start"), line.get("end")
    return int(end - start + 1) if _finite(start) and _finite(end) else None


def predicts_splice_effect(candidate: dict, cfg: dict) -> bool:
    """Whether the variant is predicted to change splicing, for the fit of a called splicing
    outlier: a splicing candidate by its score, or a consequence that names a lost splice
    site or exon. (Evidence against needs the score itself.)"""
    klass = splice_class(candidate.get("spliceai_score"), cfg["splice_candidate_min"], cfg["splice_against_max"])
    return klass == "candidate" or candidate.get("consequence") in cfg["splice_effect_consequences"]


def expression_directions(candidate: dict, cfg: dict) -> set[int]:
    """The signs of an expression change the variant's predicted effect gives: -1 after a
    truncating consequence, a splicing candidate or a deletion; +1 after a duplication."""
    consequence, alt = candidate.get("consequence"), symbolic_alt(candidate.get("variant_key"))
    signs = set()
    if (consequence in cfg["expression_down_consequences"] or alt in cfg["expression_down_symbolic"]
            or splice_class(candidate.get("spliceai_score"), cfg["splice_candidate_min"], cfg["splice_against_max"]) == "candidate"):
        signs.add(-1)
    if consequence in cfg["expression_up_consequences"] or alt in cfg["expression_up_symbolic"]:
        signs.add(1)
    return signs


def expression_fits(effect, candidate: dict, cfg: dict) -> bool:
    """Whether a called expression outlier in direction ``effect`` (its sign) fits the
    variant's predicted effect. No direction fits nothing."""
    if not _finite(effect) or effect == 0:
        return False
    return (1 if effect > 0 else -1) in expression_directions(candidate, cfg)


def line_fit(line: dict, candidate: dict, cfg: dict) -> tuple[str, str | None]:
    """How a called outlier line fits the candidate variant (PLAN.md 7.2: 'fits the
    candidate variant's position and predicted effect'):

    - ``("fits", grade)``: the grade is ``expression``, ``allelic`` or, for a splicing
      line, one of SPLICING_GRADES;
    - ``("no", None)``: it does not fit;
    - ``("unknown", what)``: the line lacks the value the comparison needs, and that value
      could change the answer. Missing is never "does not fit".
    """
    kind = line["outlier_type"]
    if kind == "splicing":
        if line.get("contig") is None or not _finite(line.get("start")) or not _finite(line.get("end")):
            return "unknown", "the junction's position"
        fit = junction_fit(variant_span(candidate.get("variant_key")), line["contig"], line["start"], line["end"], cfg["junction_flank_bp"])
        if fit is None:
            return "no", None
        predicted = predicts_splice_effect(candidate, cfg)
        if fit[0] == "end":
            return "fits", "end_and_predicted" if predicted else "end_only"
        if predicted and junction_length(line) <= cfg["junction_max_span_bp"]:
            return "fits", "inside_and_predicted"
        return "no", None
    if kind == "allelic":
        if line.get("variant_key") is None:
            return "unknown", "the variant of the allelic test"
        return ("fits", "allelic") if line["variant_key"] == candidate.get("variant_key") else ("no", None)
    directions = expression_directions(candidate, cfg)
    if not directions:
        return "no", None
    effect = line.get("effect_size")
    if not _finite(effect) or effect == 0:
        return "unknown", "the direction of the expression change (effect_size)"
    return ("fits", "expression") if (1 if effect > 0 else -1) in directions else ("no", None)


# ------------------------------------------------------------ which lines name the gene


def gene_ids(candidate: dict) -> set[str]:
    return {value for value in (candidate.get("gene_id"), candidate.get("ensembl_gene_id")) if value}


def by_identifier(line: dict, ids: set[str]) -> bool:
    return line.get("gene_mapped") is True and bool({line.get("gene_id"), line.get("ensembl_gene_id")} & ids)


def counts_for(line: dict, ids: set[str], symbol) -> bool:
    """A line that can stand behind evidence for the gene: mapped to its identifier, or not
    mapped and named by its symbol (the outlier table's rule for evidence)."""
    return by_identifier(line, ids) or (line.get("gene_mapped") is False and bool(symbol) and line.get("gene_symbol") == symbol)


def junction_key(line: dict) -> tuple | None:
    """Contig, start and end of a splicing line's junction; None for another kind or a
    missing position."""
    if line.get("outlier_type") != "splicing" or line.get("contig") is None or not _finite(line.get("start")) or not _finite(line.get("end")):
        return None
    return line["contig"], line["start"], line["end"]


def gene_names(candidate: dict, lines: list[tuple[str, dict]]) -> set[str]:
    """Every symbol the gene goes by here: the candidate's own, and the symbol the outlier
    table writes on each line mapped to the candidate's identifier. The table carries the
    tool's names from the RNA annotation, which may differ from the candidate's."""
    ids = gene_ids(candidate)
    names = {candidate.get("gene_symbol")} | {line.get("gene_symbol") for _, line in lines if by_identifier(line, ids)}
    return {name for name in names if name}


def gene_junctions(candidate: dict, lines: list[tuple[str, dict]]) -> set[tuple]:
    """The junctions the outlier table reports for the gene on lines mapped to its identifier."""
    ids = gene_ids(candidate)
    return {junction_key(line) for _, line in lines if by_identifier(line, ids)} - {None}


def names_gene(line: dict, ids: set[str], names: set[str]) -> bool:
    """A line that speaks of the gene under any name: identifier, a symbol the gene goes by,
    or one of them among the other names the tool gives. A call on such a line forbids
    evidence against."""
    return (bool({line.get("gene_id"), line.get("ensembl_gene_id")} & ids) or line.get("gene_symbol") in names
            or bool(names & set(line.get("other_gene_names") or [])))


class LineIndex:
    """The proband lines of one case, by every name a line gives its gene and by junction,
    so that each candidate is handed the lines ``decide`` can read and no other. ``decide``
    gives the same answer for the selection as for every line of the case (a test holds
    that)."""

    def __init__(self, lines: list[tuple[str, dict]]):
        self.lines = lines
        self.by_name: dict[str, set[int]] = {}
        self.by_junction: dict[tuple, set[int]] = {}
        for number, (_, line) in enumerate(lines):
            names = {line.get("gene_id"), line.get("ensembl_gene_id"), line.get("gene_symbol"), *(line.get("other_gene_names") or [])} - {None, ""}
            for name in names:
                self.by_name.setdefault(name, set()).add(number)
            key = junction_key(line)
            if key is not None:
                self.by_junction.setdefault(key, set()).add(number)

    def _named(self, names) -> set[int]:
        return set().union(*(self.by_name.get(name, set()) for name in names if name))

    def select(self, candidate: dict) -> list[tuple[str, dict]]:
        ids = gene_ids(candidate)
        numbers = self._named(ids | {candidate.get("gene_symbol")})
        own = [self.lines[n] for n in numbers if by_identifier(self.lines[n][1], ids)]
        numbers |= self._named(gene_names(candidate, own))
        for key in gene_junctions(candidate, own):
            numbers |= self.by_junction.get(key, set())
        return sorted((self.lines[n] for n in numbers), key=lambda pair: pair[0])


# ------------------------------------------------------------------- decisions


@dataclass
class Decision:
    outcome: str  # positive, negative, no_effect, not_assessable
    reason: str  # short code for the table
    rationale: str
    value: float = 0
    tier: str | None = None
    basis: list[str] = field(default_factory=list)
    outlier_lines: list[tuple[str, dict]] = field(default_factory=list)
    cite_blood: bool = False
    kind: str | None = None
    not_assessable_reason: str | None = None
    read_support: list[dict] | None = None
    splice_cutoff: dict | None = None
    call_cutoffs: list[dict] | None = None


def _support(line: dict, entries: list[dict]) -> bool:
    return all(_finite(line.get(e["statistic"])) and line[e["statistic"]] >= e["cutoff"] for e in entries)


def _counts(line: dict, entries: list[dict]) -> str:
    return ", ".join(f"{e['statistic']} {line.get(e['statistic']) if line.get(e['statistic']) is not None else 'empty'}" for e in entries)


def _cuts(entries: list[dict]) -> str:
    return ", ".join(f"{e['statistic']} at least {e['cutoff']:g}" for e in entries)


def _best(lines: list[tuple[str, dict]], statistic: str) -> tuple[str, dict]:
    return sorted(lines, key=lambda pair: (-(pair[1].get(statistic) or 0), pair[0]))[0]


def _by_text(lines: list[tuple[str, dict]]) -> list[tuple[str, dict]]:
    return sorted(lines, key=lambda pair: pair[0])


def _junction(line: dict) -> str:
    if junction_key(line) is None:
        return "no reported junction position"
    return f"{line['contig']}:{line['start']}-{line['end']}"


def _where(fit: tuple[str, int]) -> str:
    place, distance = fit
    if place == "end":
        return "which has an end at the variant" if distance == 0 else f"whose nearer end is {distance} bases from the variant"
    return f"which contains the variant, {distance} bases from its nearer end"


def _na(reason: str, text: str, why: str, **kw) -> Decision:
    return Decision("not_assessable", reason, text, not_assessable_reason=why, **kw)


def decide(candidate: dict, lines: list[tuple[str, dict]], blood_line: dict | None, cfg: dict) -> list[Decision]:
    """The RNA decisions for one candidate row. ``lines`` are the proband's lines of the
    candidate's case, as (text, typed row); ``cfg`` holds the defaults, with each
    read-support entry's ``scope`` filled in."""
    ids, symbol, key = gene_ids(candidate), candidate.get("gene_symbol"), candidate.get("variant_key")
    names, junctions = gene_names(candidate, lines), gene_junctions(candidate, lines)
    called = [pair for pair in lines if pair[1]["is_outlier"] is True]
    usable = [pair for pair in called if counts_for(pair[1], ids, symbol)]
    naming = [pair for pair in called if pair not in usable and names_gene(pair[1], ids, names)]
    same_junction = [pair for pair in called if pair not in usable and pair not in naming and junction_key(pair[1]) in junctions]
    status = blood_line.get("blood_status") if blood_line else None
    score = candidate.get("spliceai_score")
    klass = splice_class(score, cfg["splice_candidate_min"], cfg["splice_against_max"])
    score_text = "not scored for splicing" if klass == "not_scored" else f"scored {score:g} by SpliceAI"
    flank, max_span = cfg["junction_flank_bp"], cfg["junction_max_span_bp"]

    if not key:
        found = _by_text(usable + naming + same_junction)
        extra = f"; {len(found)} called outlier line(s) of the proband name the gene or its junction, and no variant can be tied to them" if found else ""
        return [_na("no_variant", "The candidate names no variant, and an RNA row that counts names exactly one" + extra + ".",
                    "Candidate without a variant: RNA evidence is tied to one variant." + (" The called outlier lines of the gene are cited by this row and listed in the report." if found else ""),
                    outlier_lines=found, cite_blood=blood_line is not None)]

    fits = [(pair, line_fit(pair[1], candidate, cfg)) for pair in usable]
    fitting = sorted(((pair, grade) for pair, (state, grade) in fits if state == "fits"), key=lambda item: (KIND_ORDER.index(item[0][1]["outlier_type"]), item[0][0]))
    if fitting:
        span = variant_span(key)
        decisions = []
        for (text, line), grade in fitting:
            kind = line["outlier_type"]
            prior = cfg["positive"][kind]
            if kind == "splicing":
                value, reason = prior[SPLICING_GRADES[grade]], SPLICING_REASON[grade]
                fit = junction_fit(span, line["contig"], line["start"], line["end"], flank)
                predicted = "a splice effect is predicted" if grade != "end_only" else "no splice effect is predicted, so the fit is on position alone"
                where = f"at the junction {_junction(line)}, {_where(fit)}; the variant is {score_text} and {predicted}"
            else:
                value, reason = prior["value"], f"called_{kind}"
                where = ("at the variant itself" if kind == "allelic"
                         else f"({line.get('effect_metric')} {line.get('effect_size'):g}), in the direction the variant's predicted effect gives") + f"; the variant is {score_text}"
            decisions.append(Decision(
                "positive", reason, f"A called {kind} outlier of the proband in {symbol} {where}.",
                value=value, tier=prior["tier"], basis=[POSITIVE_TAG[kind]], outlier_lines=[(text, line)], kind=kind,
                call_cutoffs=[{"tag": POSITIVE_TAG[kind], "p_statistic": line["padj_used"], "p_at_most": line["padj_cutoff"],
                               "effect_statistic": line.get("effect_metric"), "effect_at_least": line.get("effect_cutoff")}],
            ))
        return decisions
    unknown = [(pair, what) for pair, (state, what) in fits if state == "unknown"]
    if unknown:
        missing = "; ".join(sorted({f"a called {pair[1]['outlier_type']} line lacks {what}" for pair, what in unknown}))
        return [_na("called_not_comparable", f"The proband has a called outlier in {symbol} that cannot be compared with the variant: {missing}. No other called line fits; the RNA neither supports nor argues against.",
                    f"Called outlier in the gene without the value needed to compare it with the variant ({missing}); missing is never 'does not fit'.",
                    outlier_lines=_by_text([pair for pair, _ in unknown]))]
    if usable:
        kinds = ", ".join(sorted({pair[1]["outlier_type"] for pair in usable}))
        return [Decision("no_effect", "called_not_fitting",
                         f"The proband has called {kinds} outlier(s) in {symbol}, none that fits the variant's position and predicted effect; nothing in the RNA bears on this variant.",
                         outlier_lines=_by_text(usable))]
    if naming:
        first = _by_text(naming)[0][1]
        if first.get("gene_symbol") == symbol:
            found = first.get("gene_id")
            return [_na("called_under_other_identifier", f"A called outlier of the proband carries the symbol {symbol} under the identifier {found}, which the candidate does not list; it cannot be tied to this gene, and it forbids evidence against.",
                        f"Called outlier under the gene's symbol with another identifier ({found}); give the candidate its ensembl_gene_id to tie it.", outlier_lines=_by_text(naming)[:1])]
        under = ", ".join(sorted({pair[1].get("gene_symbol") or "" for pair in naming}))
        known = ", ".join(sorted(names))
        return [_na("called_under_other_name", f"A called outlier of the proband names this gene ({known}) on a line of {under} that is not mapped to the candidate's identifier; it cannot be tied to this gene, and it forbids evidence against.",
                    f"Called outlier reported under another gene name ({under}); the RNA neither supports nor argues against.", outlier_lines=_by_text(naming)[:1])]
    if same_junction:
        text, other = _by_text(same_junction)[0]
        return [_na("called_same_junction_other_gene", f"A called splicing outlier of the proband is reported at {_junction(other)}, the junction the table also reports for {symbol}, under {other.get('gene_symbol') or other.get('gene_id')}; it cannot be tied to this gene, and it forbids evidence against.",
                    f"Called splicing outlier at the gene's reported junction ({_junction(other)}) under another gene ({other.get('gene_symbol') or other.get('gene_id')}); the RNA neither supports nor argues against.", outlier_lines=[(text, other)])]

    if status == "not_expressed":
        return [_na("not_expressed", f"{symbol} is not expressed in whole blood by the reference, so RNA from blood cannot test the variant.",
                    "Gene not expressed in whole blood (blood_status not_expressed).", cite_blood=True)]
    entries = cfg["read_support"]
    gene_entries = [e for e in entries if e["scope"] == "gene"]
    junction_entries = [e for e in entries if e["scope"] == "junction"]
    statistic = gene_entries[0]["statistic"]
    tested = [pair for pair in lines if pair[1]["outlier_type"] == "splicing" and pair[1]["is_outlier"] is False and by_identifier(pair[1], ids)]
    no_measurement = status in (None, "unknown")
    if not tested:
        unknown_text = " and the blood reference has no measurement" if no_measurement else ""
        uncalled = any(pair[1]["outlier_type"] == "expression" and pair[1]["is_outlier"] is False and by_identifier(pair[1], ids) for pair in lines)
        expression_text = f" The proband's expression of {symbol} was tested and not called, which is never evidence against a variant." if uncalled else ""
        return [_na("not_tested", f"No splicing test of {symbol} mapped to its identifier was read from the proband's RNA table{unknown_text}; the RNA says nothing either way.{expression_text}",
                    "No splicing test of the gene was read from the proband's RNA table" + (" and blood expression unknown." if no_measurement else "."), cite_blood=blood_line is not None)]
    covered = [pair for pair in tested if _support(pair[1], gene_entries)]
    if not covered:
        best = _best(tested, statistic)
        return [_na("under_covered", f"The proband's splicing test of {symbol} has {_counts(best[1], gene_entries)}, below the cut-off applied ({_cuts(gene_entries)}), and the variant is {score_text}; the RNA says nothing either way.",
                    f"Gene below the read-support cut-off applied ({_counts(best[1], gene_entries)}); not assessable is never evidence against.", outlier_lines=[best])]
    if klass == "candidate":
        if no_measurement and not cfg["against_when_blood_unknown"]:
            return [_na("blood_unknown", f"No reference says whether {symbol} is expressed in whole blood, and this run asks for one before 'tested, nothing called' counts against a variant.",
                        "Blood expression unknown; evidence against needs a reference that says expressed (against_when_blood_unknown false).", outlier_lines=[_best(covered, statistic)], cite_blood=blood_line is not None)]
        span = variant_span(key)

        def fit_of(pair) -> tuple[str, int] | None:
            return junction_fit(span, pair[1].get("contig"), pair[1].get("start"), pair[1].get("end"), flank)

        at_end = [pair for pair in covered if (fit_of(pair) or ("", 0))[0] == "end"] if cfg["against_requires_nearby_junction"] else covered
        if not at_end:
            best = _best(covered, statistic)
            fit = fit_of(best)
            if junction_key(best[1]) is None:
                reported = _junction(best[1])
            elif fit:  # inside the junction, farther than the flank from both of its ends
                reported = f"the junction {_junction(best[1])}, {_where(fit)}"
            else:
                reported = f"the junction {_junction(best[1])}, which has no end within {flank} bases of the variant"
            return [_na("junction_not_near", f"The proband's splicing test of {symbol} reports {reported}; splicing at the variant was not shown to be tested.",
                        f"No tested junction with an end within {flank} bases of the variant; gene-level read support does not show splicing was tested at the variant.", outlier_lines=[best])]
        short = [pair for pair in at_end if junction_length(pair[1]) is not None and junction_length(pair[1]) <= max_span]
        if not short:
            best = _best(at_end, statistic)
            length = junction_length(best[1])
            size = f"spans {length} bases" if length is not None else "has no reported position"
            return [_na("junction_too_long", f"The proband's splicing test of {symbol} reports the junction {_junction(best[1])}, which {size}, over the limit of {max_span} bases for a junction of one gene; splicing at the variant was not shown to be tested.",
                        f"The tested junction at the variant is longer than {max_span} bases ({size}); it is not read as a test of this gene's splicing, and not assessable is never evidence against.", outlier_lines=[best])]
        supported = [pair for pair in short if junction_entries and _support(pair[1], junction_entries)]
        if not supported:
            best = _best(short, statistic)
            return [_na("junction_under_covered", f"The proband's splicing test of {symbol} reports the junction {_junction(best[1])} with {_counts(best[1], junction_entries)}, below the cut-off applied ({_cuts(junction_entries)}), although the gene has {_counts(best[1], gene_entries)}; splicing at the variant was not shown to be tested.",
                        f"Junction at the variant below the read-support cut-off applied ({_counts(best[1], junction_entries)}); gene-level reads do not show splicing was tested there, and not assessable is never evidence against.", outlier_lines=[best])]
        best = _best(supported, statistic)
        fit = fit_of(best)
        prior = cfg["negative"]
        place = f", {_where(fit)}," if fit else ","
        blood_text = "" if not no_measurement else " No reference measurement of blood expression was read; the proband's own reads stand for coverage."
        return [Decision("negative", "covered_no_outlier_predicted",
                         f"The proband's splicing of {symbol} was tested at the junction {_junction(best[1])}{place} with {_counts(best[1], entries)}, and nothing was called in the gene, although the variant's SpliceAI score of {score:g} is at or above {cfg['splice_candidate_min']:g}.{blood_text}",
                         value=prior["value"], tier=prior["tier"], basis=["rna_no_outlier", "splice_prediction"], outlier_lines=[best],
                         read_support=[{"statistic": e["statistic"], "scope": e["scope"], "cutoff": e["cutoff"]} for e in entries],
                         splice_cutoff={"score_name": cfg["splice_score_name"], "cutoff": cfg["splice_candidate_min"]})]
    best = _best(covered, statistic)
    expected = {"argues_against": f"its SpliceAI score of {score:g} argues against a splice effect" if klass != "not_scored" else "",
                "indeterminate": f"its SpliceAI score of {score:g} is below the splicing-candidate cut-off" if klass != "not_scored" else "",
                "not_scored": "it is not scored for splicing, which is not 'no effect predicted'"}[klass]
    return [Decision("no_effect", "covered_no_outlier",
                     f"The proband's splicing of {symbol} was tested with {_counts(best[1], gene_entries)} and nothing was called in the gene; the variant is not a splicing candidate: {expected}.",
                     basis=["rna_no_outlier"], outlier_lines=[best],
                     read_support=[{"statistic": e["statistic"], "scope": e["scope"], "cutoff": e["cutoff"]} for e in gene_entries])]
