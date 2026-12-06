#!/usr/bin/env python3
"""monogenic-evidence-integrator: final score, ranked genes and evidence trail.

Reads four plain files in their contract layouts (``base_scores.tsv``, ``candidates.tsv``,
``evidence.jsonl`` and, optionally, ``must_review.tsv``), validates every one of them with
the skill's own copy of the contract reader, applies PLAN.md section 7 and writes the
ranked genes, what was done with every evidence row, a report and a reproducibility
bundle. Arithmetic only: it reads no database and no network, and it runs no other skill.

The method is in ``monogenic_integrator_scoring.py``; every number of it is in
``monogenic_integrator_defaults.yaml``. This file reads, refuses, and writes.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import math
import sys
from pathlib import Path
from typing import Any

SKILL_DIR = Path(__file__).resolve().parent
_PROJECT_ROOT = SKILL_DIR.parents[1]
if (_PROJECT_ROOT / "clawbio").is_dir() and str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))

from clawbio.common.report import (  # noqa: E402
    Dataset,
    generate_report_footer,
    generate_report_header,
    write_result_json,
)
from clawbio.common.reproducibility import (  # noqa: E402
    ReproCommand,
    ReproPath,
    write_checksums,
    write_environment_yml,
    write_portable_commands_sh,
)
from clawbio.common.skill_manifest import read_skill_manifest  # noqa: E402

SKILL_NAME = "monogenic-evidence-integrator"
SCORING_MODULE = "monogenic_integrator_scoring"
EXAMPLES = SKILL_DIR / "examples"
DEMO_FILES = {"input": "base_scores.tsv", "candidates": "candidates.tsv", "evidence": "evidence.jsonl", "must_review": "must_review.tsv", "config": "demo_config.yaml"}
CONTRACT_FLAGS = {"base-scores": "input", "candidates": "candidates", "evidence-row": "evidence", "must-review": "must_review"}
TABLES = ("ranked_genes.tsv", "mode_scores.tsv", "evidence_trail.tsv", "gaps.tsv", "must_review_statements.tsv", "must_review_rows.tsv")
# How numbers are written, not how they are computed: decimals kept in tables and
# result.json (two platforms agree to more than this), and decimals shown in the report.
FILE_DECIMALS = 9
REPORT_DECIMALS = 4
# A score or a base that the decimals above would round to 0 is written by this many
# leading digits, down to 10^-SMALLEST_EXPONENT; below that it is written as 0. Other
# numbers (terms, sums) are rounded as usual, so float noise near 0 stays 0.
SIGNIFICANT_DIGITS = 3
SMALLEST_EXPONENT = 30
LEADING_DIGIT_COLUMNS = ("score", "base")
EXIT_REFUSED = 2
LABEL_TEXT = {"known_disease_gene": "known disease gene", "known_gene_new_phenotype": "known gene, new phenotype", "novel_candidate": "novel candidate", None: "not labelled"}
LINE_TEXT = {
    "observed_outlier": "RNA: observed outlier",
    "same_variant": "Literature 1: same variant",
    "similar_variants": "Literature 2: similar variants",
    "same_gene_other_patients": "Literature 3: same gene in other patients",
    "model_organism": "Literature 4: animal and knockout models",
    "gene_function": "Literature 5: gene function",
    "celltype_match": "Expression: cell-type match",
}


def _load_scoring():
    if SCORING_MODULE in sys.modules:
        return sys.modules[SCORING_MODULE]
    spec = importlib.util.spec_from_file_location(SCORING_MODULE, SKILL_DIR / f"{SCORING_MODULE}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[SCORING_MODULE] = module
    spec.loader.exec_module(module)
    return module


scoring = _load_scoring()
cio = scoring.cio


class Refused(Exception):
    """The run cannot start: nothing is written."""

    def __init__(self, errors: list[str]):
        super().__init__("; ".join(errors))
        self.errors = errors


# ----------------------------------------------------------------------- reading


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def resolve_files(args: argparse.Namespace) -> dict[str, Path | None]:
    """The files of the run. The demo reads the examples the skill ships; a real run names
    its three files itself, and nothing is guessed from a folder."""
    given = {"input": args.input, "candidates": args.candidates, "evidence": args.evidence, "must_review": args.must_review, "config": args.config}
    flags = {"input": "--input", "candidates": "--candidates", "evidence": "--evidence", "must_review": "--must-review", "config": "--config"}
    if Path(args.output).exists() and not Path(args.output).is_dir():
        raise Refused([f"--output {Path(args.output).name}: exists and is not a directory"])
    if args.demo:
        named = [flags[key] for key, value in given.items() if value]
        if named:
            raise Refused([f"--demo reads the skill's own example files; do not give {', '.join(named)} with it"])
        return {key: EXAMPLES / name for key, name in DEMO_FILES.items()}
    missing = [flags[key] for key in ("input", "candidates", "evidence") if not given[key]]
    if missing:
        raise Refused([f"{flag} is required (or use --demo): --input base_scores.tsv --candidates candidates.tsv --evidence evidence.jsonl" for flag in missing])
    files = {key: Path(value) if value else None for key, value in given.items()}
    absent = [f"{path.name}: no such file (given as {flags[key]})" for key, path in files.items() if path is not None and not path.is_file()]
    if absent:
        raise Refused(absent)
    return files


def read_inputs(files: dict[str, Path | None]) -> tuple[dict, list[dict], list[dict], list[dict], list[dict] | None]:
    """Read the defaults and the four files with the contract reader. Every problem of
    every file is collected before the run is refused."""
    errors: list[str] = []
    config = None
    try:
        config = scoring.load_defaults(files["config"])
    except scoring.ConfigError as error:
        errors.extend(f"config: {message}" for message in error.errors)
    rows: dict[str, Any] = {"must_review": None}
    readers = {
        "input": lambda path: cio.read_tsv(path, scoring.SCHEMAS["base-scores"]),
        "candidates": lambda path: cio.read_tsv(path, scoring.SCHEMAS["candidates"]),
        "evidence": cio.read_jsonl,
        "must_review": lambda path: cio.read_tsv(path, scoring.SCHEMAS["must-review"]),
    }
    for key, reader in readers.items():
        if files[key] is None:
            continue
        try:
            rows[key] = reader(files[key])
        except cio.ContractError as error:
            errors.append(str(error))
        except (OSError, UnicodeDecodeError) as error:
            errors.append(f"{files[key].name}: cannot be read: {type(error).__name__}")
    if errors:
        raise Refused(errors)
    return config, rows["input"], rows["candidates"], rows["evidence"], rows["must_review"]


# -------------------------------------------------------------------- formatting


def _number(value: Any, decimals: int = FILE_DECIMALS, leading: bool = False) -> str:
    """A number as text: rounded, without trailing zeros, never in exponent form. With
    ``leading``, a value too small for the decimals is written by its leading digits."""
    if value is None:
        return ""
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, int):
        return str(value)
    rounded = round(float(value), decimals)
    if rounded == 0:
        # So that a base of 1.3e-07 does not read as 0.
        if not leading or value == 0 or not math.isfinite(value) or abs(value) < 10**-SMALLEST_EXPONENT:
            return "0"
        places = SIGNIFICANT_DIGITS - 1 - math.floor(math.log10(abs(value)))
        return f"{float(value):.{places}f}".rstrip("0").rstrip(".")
    text = f"{rounded:.{decimals}f}"
    return text.rstrip("0").rstrip(".") if "." in text else text


def _shown(value: float | None, leading: bool = False) -> str:
    """A number for the report. A value that rounds to 0 or 1 without being it is shown
    as beyond the last digit, so that no score reads as certain."""
    if value is None:
        return ""
    text = _number(value, REPORT_DECIMALS, leading)
    step = 1 / (10**REPORT_DECIMALS)
    smallest = _number(step, REPORT_DECIMALS)
    if text == "0" and value != 0:
        if leading and value > 0:
            # Below the smallest value written by its leading digits: said to be below
            # that, so it never reads as more than a small score printed in full.
            return f"<1e-{SMALLEST_EXPONENT}"
        return f"<{smallest}" if value > 0 else f">-{smallest}"
    if text == "1" and value < 1:
        return ">" + _number(1 - step, REPORT_DECIMALS)
    return text


def _cell(value: Any, leading: bool = False) -> str:
    """One TSV cell: lists joined with ';', no tab or line break inside."""
    if isinstance(value, (list, tuple)):
        return ";".join(_cell(item) if item is not None else "" for item in value)
    if isinstance(value, dict):
        return ";".join(f"{key}={_cell(item)}" for key, item in sorted(value.items()))
    if isinstance(value, (bool, int, float)) or value is None:
        return _number(value, leading=leading)
    return " ".join(str(value).split())


def _md(value: Any) -> str:
    """One cell of a markdown table."""
    return _cell(value).replace("|", "\\|") or "-"


def _md_table(header: list[str], rows: list[list[Any]]) -> list[str]:
    lines = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    lines += ["| " + " | ".join(_md(cell) for cell in row) + " |" for row in rows]
    return lines


def _rounded(value: Any, leading: bool = False) -> Any:
    """A copy with every float rounded as the tables round it, so result.json is the same
    on two machines."""
    if isinstance(value, float):
        if not math.isfinite(value):
            return None
        if leading and round(value, FILE_DECIMALS) == 0 and abs(value) >= 10**-SMALLEST_EXPONENT:
            return float(f"{value:.{SIGNIFICANT_DIGITS}g}")
        return round(value, FILE_DECIMALS) + 0.0
    if isinstance(value, dict):
        return {key: _rounded(item, key in LEADING_DIGIT_COLUMNS) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_rounded(item) for item in value]
    return value


def _write_tsv(path: Path, columns: list[str], rows: list[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE, escapechar="\\")
        writer.writerow(columns)
        for row in rows:
            writer.writerow([_cell(row.get(column), column in LEADING_DIGIT_COLUMNS) for column in columns])


# ------------------------------------------------------------------------ tables


def table_rows(result: dict) -> dict[str, tuple[list[str], list[dict]]]:
    """Columns and rows of every table the skill writes."""
    modalities = list(scoring.MODALITY_LINES)
    decisions = list(scoring.DECISIONS)

    ranked = [
        {**gene, **{f"d_{m}": gene["d"][m] for m in modalities}, **gene["decisions"], "label": gene["label"] or "", "in_must_review": gene["in_must_review"]}
        for gene in result["genes"]
    ]
    ranked_columns = ["case_id", "rank", "gene_id", "gene_symbol", "score", "score_logit", "best_moi", "base", "base_logit", "base_at_bound", "exomiser_rank", *(f"d_{m}" for m in modalities), "total_capped", "label", "evidence_status", "n_gaps", "n_gaps_other_modes", *decisions, "in_must_review", "modes", "variant_keys", "genmod_rank_score", "label_reason"]

    modes = []
    for mode in result["modes"]:
        row = {**mode, **{f"d_{m}": mode["d"][m] for m in modalities}, **mode["decisions"]}
        for line, detail in mode["lines"].items():
            row.update({f"term_{line}": detail["term"], f"sum_{line}": detail["sum"], f"n_counted_{line}": detail["n_counted"]})
        modes.append(row)
    mode_columns = ["case_id", "gene_id", "gene_symbol", "moi", "exomiser_rank", "base", "base_logit", "base_at_bound", "score", "score_logit", *(f"d_{m}" for m in modalities), "d_sum", "total_capped", "group_capped"]
    for line in scoring.LINES:
        mode_columns += [f"term_{line}", f"sum_{line}", f"n_counted_{line}"]
    mode_columns += [*decisions, "candidate_gap", "variant_keys", "acmg_classification", "clinvar_interpretation", "genmod_rank_score"]

    trail = [{**entry, **{f"producer_{key}": entry["producer"].get(key) for key in ("skill", "version", "model", "effort")}} for entry in result["trail"]]
    trail_columns = ["case_id", "gene_id", "gene_symbol", "base_moi", "evidence_id", "evidence_moi", "modality", "line", "basis", "variant_keys", "joined_variant_keys", "value", "tier", "assessable", "decision", "reason", "term", "term_uncapped", "row_cap", "detail", "sources", "earliest_published", "covered_by", "conflicts_with", "producer_skill", "producer_version", "producer_model", "producer_effort"]

    review = result["must_review"]
    statement_columns = ["case_id", "sample_id", "call_type", "statement", "statuses"]
    review_columns = ["case_id", "sample_id", "sample_role", "call_type", "status", "gene_id", "gene_symbol", "locus", "measure", "values", "catalogue_normal_max", "catalogue_pathologic_min", "inheritance_mode", "disease_label", "filters", "tool", "tool_version", "source_file", "rule_class", "rule_score", "rule_note", "detail"]
    return {
        "ranked_genes.tsv": (ranked_columns, ranked),
        "mode_scores.tsv": (mode_columns, modes),
        "evidence_trail.tsv": (trail_columns, trail),
        "gaps.tsv": (["case_id", "gene_id", "gene_symbol", "moi", "reason", "line", "variant_key"], result["gaps"]),
        "must_review_statements.tsv": (statement_columns, review["statements"]),
        "must_review_rows.tsv": (review_columns, review["rows"]),
    }


# ------------------------------------------------------------------------ report


def _lookup(node: Any, dotted: str) -> Any:
    """The value of a dotted key of the defaults; a name may itself hold a dot."""
    if not dotted:
        return node
    if not isinstance(node, dict):
        return None
    parts = dotted.split(".")
    for cut in range(len(parts), 0, -1):
        head = ".".join(parts[:cut])
        if head in node:
            return _lookup(node[head], ".".join(parts[cut:]))
    return None


def _compact(value: Any) -> str:
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(", ", ": "))


def _case(value: Any) -> str:
    return str(value) if value else "(none)"


def build_report(result: dict, files: dict[str, Path | None], demo: bool, version: str) -> str:
    config = result["config"]
    summary = result["summary"]
    review = result["must_review"]
    ln = scoring.tier_ln_odds(config)
    odds = scoring.tier_odds(config)
    outcome = summary["evidence_rows_by_outcome"]
    given = [path for path in files.values() if path is not None]
    lines = [
        generate_report_header(
            "Monogenic Evidence Integrator Report",
            SKILL_NAME,
            version,
            input_files=given,
            extra_metadata={"Mode": "demo (synthetic example case)" if demo else "files given on the command line"},
        )
    ]

    lines += ["## Summary", ""]
    lines += [
        f"- Cases: {summary['cases']}; genes ranked: {summary['genes_ranked']}; base rows scored (gene and inheritance mode): {summary['base_rows_scored']}.",
        f"- Evidence rows: {summary['evidence_rows']}. Counted: {outcome['counted']}; covered by a counted RNA row of the same observation: {outcome['covered']}; zeroed because the base already counts them: {outcome['zeroed']}; reported and not counted: {outcome['not_counted']}; not assessable: {outcome['not_assessable']}; looked, nothing found: {outcome['no_support']}; joined no base row: {outcome['not_joined']}.",
        f"- Candidates: {summary['candidates']}; without a base row, so not scored: {summary['candidates_not_scored']}.",
        f"- Gaps (never examined; not a zero): {summary['gaps']}. A gap is a candidate, line and variant with no evidence row, or a base mode or variant of a candidate gene that is in no candidate row.",
        f"- Base rows without a candidate row, so no evidence skill was given them: {summary['base_modes_without_candidate']}.",
        f"- Base rows at exactly 0: {summary['base_rows_at_zero']}; at exactly 1: {summary['base_rows_at_one']}." + (" Such a base stays beyond every other base whatever the evidence; see the warning." if summary["base_rows_at_zero"] or summary["base_rows_at_one"] else ""),
        f"- RNA rows that add nothing because a counted row cites the same line of the outlier table: {summary['rna_rows_covered']}.",
        f"- RNA rows for and against one gene that cite the same outlier table, of which the rows against are not counted: {summary['rna_rows_in_conflict']}.",
        f"- Must-review file: {'given, ' + str(summary['must_review_rows']) + ' rows' if review['provided'] else 'not given; no statement is made'} (contract {review['contract']}{', provisional' if review['provisional'] else ''}).",
        f"- Defaults changed by `--config`: {len(summary['defaults_overridden'])}.",
        f"- Warnings: {summary['warnings']}.",
        "",
        "The score is a ranking aid on a prior scale, not a probability that has been calibrated: which line gets which tier is a project prior (PLAN.md 7.1).",
        "",
    ]
    if result["warnings"]:
        lines += ["## Warnings", ""]
        lines += [f"- {message}" for message in result["warnings"]]
        lines.append("")

    lines += ["## Ranked genes", ""]
    if not result["genes"]:
        lines += ["No gene was ranked: `" + (files["input"].name if files["input"] else "base_scores.tsv") + "` holds no row. Nothing here is a negative result.", ""]
    else:
        modalities = list(scoring.MODALITY_LINES)
        header = ["Case", "Rank", "Gene", "Score", "Mode", "Base", "Exomiser rank", *(f"D {m}" for m in modalities), "Label", "Evidence", "Must review"]
        rows = [
            [_case(g["case_id"]), g["rank"], g["gene_symbol"], _shown(g["score"], True), g["best_moi"], _shown(g["base"], True) + (" (exact)" if g["base_at_bound"] else ""), g["exomiser_rank"], *(_shown(g["d"][m]) for m in modalities), LABEL_TEXT[g["label"]], g["evidence_status"] + (f" ({g['n_gaps']})" if g["n_gaps"] and g["evidence_status"] == "gaps" else "") + (f"; other modes: {g['n_gaps_other_modes']} gaps" if g["n_gaps_other_modes"] else ""), "yes" if g["in_must_review"] else "no"]
            for g in result["genes"]
        ]
        lines += _md_table(header, rows)
        lines += [
            "",
            "`D` is the contribution of a modality in log odds, after its caps. A base marked `(exact)` is exactly 0 or 1: it stays beyond every other base whatever the evidence, and a score below 1e-" + str(SMALLEST_EXPONENT) + " is printed as `<1e-" + str(SMALLEST_EXPONENT) + "`. `Evidence` is that of the mode the gene is ranked on: `complete` when the mode is in the candidates file with every variant and has a row on every line, `gaps (n)` when n combinations were never examined, `mode_not_a_candidate` when the gene is a candidate under another mode only, so nothing was examined for this one, and `not_a_candidate` when the gene has a base row and is not in the candidates file. Gaps of the gene's other modes are counted apart. `Must review` says the gene has a row in the must-review block below.",
            "",
        ]
        for gene in result["genes"]:
            lines.append(f"- **{gene['gene_symbol']}** ({LABEL_TEXT[gene['label']]}): {gene['label_reason']}")
        lines.append("")

    lines += ["## How each score was reached", ""]
    lines += ["`logit(score) = logit(base) + min(D_rna + D_literature + D_expression, ln " + _number(odds[config["total_cap_for"]]) + ")` (PLAN.md 7.1). One block per base row; the gene's score is its best mode.", ""]
    for mode in result["modes"]:
        notes = []
        if mode["base_at_bound"]:
            beyond = "below the smallest base above 0" if mode["base"] == 0 else "above the largest base below 1"
            notes.append(f"a base of exactly {_number(mode['base'])} has no logit; it is placed {_number(config['base_bounds']['margin_log_odds'])} log odds {beyond} that a float holds (logit {_shown(mode['base_logit'])})")
        if mode["total_capped"]:
            notes.append(f"the sum {_shown(mode['d_sum'])} was capped at ln {_number(odds[config['total_cap_for']])} = {_shown(ln[config['total_cap_for']])}")
        notes += [f"the lines of group `{name}` were capped together" for name in mode["group_capped"]]
        lines.append(f"### {mode['gene_symbol']}, {mode['moi']}" + (f" (case {mode['case_id']})" if summary["cases"] > 1 else ""))
        lines.append("")
        lines.append(f"Base {_shown(mode['base'], True)} -> score **{_shown(mode['score'], True)}**; " + ", ".join(f"D {m} {_shown(v)}" for m, v in mode["d"].items()) + "." + (" Note: " + "; ".join(notes) + "." if notes else ""))
        lines.append("")
        own = [e for e in result["trail"] if (e["case_id"], e["gene_id"], e["gene_symbol"], e["base_moi"]) == (mode["case_id"], mode["gene_id"], mode["gene_symbol"], mode["moi"])]
        used = [line for line in scoring.LINES if any(e["line"] == line for e in own)]
        if not own:
            lines += ["No evidence row joins this base row.", ""]
            continue
        rows = []
        for line in used:
            detail = mode["lines"][line]
            of_line = [e for e in own if e["line"] == line]
            rows.append([LINE_TEXT[line], len(of_line), detail["n_counted"], _shown(detail["sum"]), _shown(detail["cap_for"]) if detail["n_positive"] else "-", _shown(-detail["cap_against"]) if detail["cap_against"] else "none", _shown(detail["term"])])
        lines += _md_table(["Line", "Rows", "Counted", "Sum", "Cap for", "Cap against", "Term"], rows)
        lines.append("")
        rows = [[e["evidence_id"], e["line"], e["value"], e["tier"] or "-", e["decision"], e["reason"], _shown(e["term"]), "; ".join(e["sources"]) or "-"] for e in own]
        lines += _md_table(["Evidence row", "Line", "Value", "Tier", "Decision", "Reason", "Term", "Sources"], rows)
        lines.append("")

    lines += ["## Evidence that was not counted", ""]
    lines += ["Rows that carry a value, or a label, and add nothing to a score, with the reason. A zeroed row is one the base already counts (PLAN.md 7.3); a row that is not counted failed a check of its own; a covered row is an RNA row that cites a line of the outlier table a counted row cites.", ""]
    kept_out = [e for e in result["trail"] if e["decision"] in ("covered", "zeroed", "not_counted") or e["reason"] == "clinvar_label_never_counted"]
    if kept_out:
        lines += _md_table(["Evidence row", "Gene", "Mode", "Line", "Decision", "Reason", "Why"], [[e["evidence_id"], e["gene_symbol"], e["base_moi"], e["line"], e["decision"], e["reason"], e["detail"]] for e in kept_out])
    else:
        lines.append("None.")
    lines.append("")

    lines += ["## Not assessable and gaps", ""]
    lines += ["Not assessable is never negative: these rows contribute zero and do not lower a score. A gap was never examined and is not a zero either: a candidate, line and variant for which the evidence file holds no row at all (`no_evidence_row`), a base mode of a candidate gene that is in no candidate row (`no_candidate_row_for_mode`), or a variant of a base row that no candidate row names (`no_candidate_row_for_variant`).", ""]
    unassessed = [e for e in result["trail"] if e["decision"] == "not_assessable"]
    if unassessed:
        lines += _md_table(["Evidence row", "Gene", "Line", "Reason given by the producer"], [[e["evidence_id"], e["gene_symbol"], e["line"], e["detail"]] for e in unassessed])
    else:
        lines.append("No row is marked not assessable.")
    lines.append("")
    if result["gaps"]:
        lines += _md_table(["Case", "Gene", "Mode", "Reason", "Line", "Variant"], [[_case(g["case_id"]), g["gene_symbol"], g["moi"], g["reason"], g["line"], g["variant_key"]] for g in result["gaps"]])
    else:
        lines.append("No gap: every candidate has a row on every line, for every variant where the line is variant-level, and every base mode of a candidate gene is in the candidates file with its variants.")
    lines.append("")
    unlisted = result["base_modes_without_candidate"]
    other_mode = [m for m in unlisted if m["reason"] == "no_candidate_row_for_mode"]
    if other_mode:
        lines += ["Base rows of a candidate gene under a mode the candidates file does not list. No evidence was gathered for them; a gene ranked on one is not complete:", ""]
        lines += _md_table(["Case", "Gene", "Mode", "Variants"], [[_case(m["case_id"]), m["gene_symbol"], m["moi"], m["variant_keys"]] for m in other_mode])
        lines.append("")
    if len(unlisted) > len(other_mode):
        lines += [f"Base rows of genes that are in no candidate row (`not_a_candidate` above; listed in `tables/mode_scores.tsv`, column `candidate_gap`): {len(unlisted) - len(other_mode)}. They keep their base score.", ""]

    lines += ["## Not scored", ""]
    lines += ["Only genes with a row in the base file are scored (PLAN.md 7.1). Candidates and evidence rows without one are listed, never dropped.", ""]
    if result["unscored_candidates"]:
        lines += _md_table(["Case", "Gene", "Mode", "Reason"], [[_case(c["case_id"]), c["gene_symbol"], c["moi"], c["reason"]] for c in result["unscored_candidates"]])
        lines.append("")
    unjoined = [e for e in result["trail"] if e["decision"] == "not_joined"]
    if unjoined:
        lines += _md_table(["Evidence row", "Gene", "Mode", "Line", "Value", "Reason"], [[e["evidence_id"], e["gene_symbol"], e["evidence_moi"], e["line"], e["value"], e["reason"]] for e in unjoined])
        lines.append("")
    if not result["unscored_candidates"] and not unjoined:
        lines += ["Every candidate has a base row and every evidence row joins one.", ""]

    lines += [f"## Must review ({'provisional ' if review['provisional'] else ''}contract {review['contract']})", ""]
    if review["provisional"]:
        lines += [f"This block follows the contract `{review['contract']}`, which is provisional: its layout has not been confirmed against real caller output, and the rule-based score below has not been validated. Read every row yourself.", ""]
    lines += ["Calls the base has no model for (PLAN.md 7.4). They are shown beside the ranking and never move a score.", ""]
    if not review["provided"]:
        lines += [
            "No `must_review.tsv` was given. No statement is made about " + ", ".join(f"`{name}`" for name in scoring.CALL_TYPES) + ": this is not a normal result, and it is not a negative one.",
            "",
        ]
    else:
        lines += _md_table(
            ["Case", "Proband sample", "Call type", "Statement", "Rows by status"],
            [[_case(s["case_id"]), s["sample_id"] or "(no proband row)", s["call_type"], s["statement"], s["statuses"] or "-"] for s in review["statements"]],
        )
        lines += ["", "`no_statement` means the file holds no row for that sample and call type: nothing is known, which is not a normal result. `nothing_reported` means the caller ran and reported no call. `not_assessed` means it could not be evaluated.", ""]
        if review["rows"]:
            lines += _md_table(
                ["Sample", "Role", "Call type", "Status", "Gene", "Locus", "Measure", "Values", "Rule class", "Rule score", "Note"],
                [[r["sample_id"], r["sample_role"], r["call_type"], r["status"], r["gene_symbol"], r["locus"], r["measure"], r["values"], r["rule_class"], r["rule_score"], r["rule_note"]] for r in review["rows"]],
            )
            lines += ["", "The rule score is given only to a call the defaults hold a rule for; a call without a rule gets no score, never a normal one. The inheritance mode of a locus is not read by the rule.", ""]

    lines += ["## Cross-checks", ""]
    lines += ["What the base file holds about each contributing variant. GENMOD's rank score is kept as a cross-check and is not summed (PLAN.md 7.4); ClinVar's label is shown and never counted (PLAN.md 7.3).", ""]
    rows = []
    for mode in result["modes"]:
        for index, variant in enumerate(mode["variant_keys"]):
            rows.append([mode["gene_symbol"], mode["moi"], variant, mode["acmg_classification"][index], mode["acmg_evidence"][index], mode["clinvar_interpretation"][index], mode["genmod_rank_score"][index]])
    lines += _md_table(["Gene", "Mode", "Variant", "ACMG class (Exomiser)", "ACMG criteria", "ClinVar", "GENMOD rank score"], rows) if rows else ["No base row holds a variant."]
    lines.append("")

    lines += ["## Producers", ""]
    lines += ["Who wrote the evidence rows, as each row records it. A model and effort are recorded for rows an agent produced.", ""]
    producers: dict[tuple, set[str]] = {}
    for entry in result["trail"]:
        p = entry["producer"]
        producers.setdefault((p.get("skill") or "", p.get("version") or "", p.get("model") or "", p.get("effort") or ""), set()).add(entry["evidence_id"])
    if producers:
        lines += _md_table(["Skill", "Version", "Model", "Effort", "Rows"], [[*key, len(ids)] for key, ids in sorted(producers.items())])
    else:
        lines.append("The evidence file holds no row.")
    lines.append("")

    lines += ["## Defaults", ""]
    lines += [f"Every number of the method is in `monogenic_integrator_defaults.yaml` (layout version {config['defaults_version']}); `--config` changes it. Values this project chose, because neither PLAN.md section 7 nor the contracts fix them (project priors):", ""]
    priors = sorted((key, where) for key, where in config["sources"].items() if where.startswith("project prior"))
    # A value that --config changed without naming a source is not shown with the source
    # of the default it replaced: that sentence is about another value.
    given = config.get("override_sources", {})
    unsourced: dict[str, list[str]] = {}
    for changed in summary["defaults_overridden"]:
        covering = [key for key in config["sources"] if changed == key or changed.startswith(f"{key}.")]
        if given.get(changed) is None and covering:
            unsourced.setdefault(max(covering, key=len), []).append(changed)
    rows = []
    for key, where in priors:
        if key in unsourced:
            where = "changed by `--config`, which gives no source for " + ", ".join(f"`{name}`" for name in unsourced[key]) + "; the justification of the default is about the default's value and is not repeated here"
        rows.append([f"`{key}`", f"`{_compact(_lookup(config, key))}`", where])
    lines += _md_table(["Key", "Value", "Why"], rows)
    lines += ["", "### Overridden", ""]
    if summary["defaults_overridden"]:
        lines += [f"- `{key}` = `{_compact(_lookup(config, key))}` (" + (f"source given by the config: {given[key]}" if given.get(key) else "no source given by the config") + ")" for key in summary["defaults_overridden"]]
    else:
        lines.append("No default was changed.")
    lines.append("")

    lines += ["## Method", ""]
    lines += [
        f"- Tier weights (PLAN.md 7.1; Tavtigian 2018, https://doi.org/10.1038/gim.2017.210): each tier is a power of the odds {_number(config['tier_scale']['odds'])}, and its weight is the exponent x ln {_number(config['tier_scale']['odds'])}: " + ", ".join(f"{tier} {_number(config['tier_scale']['exponents'][tier])} (odds {_shown(odds[tier])}, ln {_shown(ln[tier])})" for tier in scoring.TIERS) + ".",
        "- A row's term is the tier weight x value, capped by what one row may give; the terms of a line are summed and capped by the line's cap for the number of counted rows (PLAN.md 7.2); lines are summed and clipped to the modality cap; the three modalities are summed and capped.",
        "- A row the base already counts is zeroed, with the reason (PLAN.md 7.3). A positive RNA row counts only when the cut-offs it records meet the defaults; RNA evidence against counts only with gene-level read support and a confirmed splice prediction, and never beside RNA evidence for the same gene that cites the same outlier table: one of the two is then wrong, and the run warns. RNA rows that cite the same line of the outlier table are one observation: for each base row, and apart for rows for and rows against, the rows that count are the heaviest set in which no two share a line.",
        "- Every file was validated against its contract before anything was scored; a file that breaks its contract stops the run.",
        "",
    ]
    lines.append(generate_report_footer())
    return "\n".join(lines)


# ----------------------------------------------------------------------- writing


def write_outputs(result: dict, files: dict[str, Path | None], output_dir: Path, demo: bool) -> None:
    """report.md, the tables, result.json and, last, the reproducibility bundle."""
    manifest = read_skill_manifest(SKILL_DIR)
    if output_dir.exists() and any(output_dir.iterdir()):
        print(f"WARNING: the output directory already holds files; this run's outputs replace those of the same name: {output_dir.name}", file=sys.stderr)
    tables_dir = output_dir / "tables"
    tables_dir.mkdir(parents=True, exist_ok=True)
    written = []
    for name, (columns, rows) in table_rows(result).items():
        _write_tsv(tables_dir / name, columns, rows)
        written.append(tables_dir / name)
    (output_dir / "report.md").write_text(build_report(result, files, demo, manifest.version), encoding="utf-8")

    flags = {"input": "--input", "candidates": "--candidates", "evidence": "--evidence", "must_review": "--must-review", "config": "--config"}
    inputs = [{"role": flags[key], "file": path.name, "sha256": _sha256(path)} for key, path in files.items() if path is not None]
    contracts = {name: cio.contract_of(schema) for name, schema in scoring.SCHEMAS.items()}
    config = result["config"]
    data = {
        "inputs": inputs,
        "contracts": contracts,
        "genes": result["genes"],
        "modes": result["modes"],
        "trail": result["trail"],
        "gaps": result["gaps"],
        "unscored_candidates": result["unscored_candidates"],
        "base_modes_without_candidate": result["base_modes_without_candidate"],
        "warnings": result["warnings"],
        "must_review": result["must_review"],
        "defaults": {key: value for key, value in config.items() if key not in ("sources", "overridden", "override_sources")},
        "override_sources": config.get("override_sources", {}),
        "project_priors": sorted(key for key, where in config["sources"].items() if where.startswith("project prior")),
    }
    folder = f"skills/{SKILL_NAME}"
    datasets = [Dataset("clawbio", f"{folder}/{scoring.DEFAULTS_PATH.name}", str(config["defaults_version"]))]
    datasets += [Dataset("clawbio", f"{folder}/schemas/{name}.schema.json", contract.split("/")[-1]) for name, contract in contracts.items()]
    write_result_json(
        output_dir,
        SKILL_NAME,
        manifest.version,
        summary={**result["summary"], "demo": demo},
        data=_rounded(data),
        input_checksum=_sha256(files["input"]),
        datasets=datasets,
    )

    packages = manifest.dependencies.get("packages", []) if isinstance(manifest.dependencies, dict) else []
    write_environment_yml(output_dir, env_name=f"clawbio-{SKILL_NAME}", pip_deps=[str(package) for package in packages])
    if demo:
        args: list[str | ReproPath] = ["--demo"]
    else:
        args = []
        for key, path in files.items():
            if path is not None:
                args += [flags[key], ReproPath(path.resolve(), "auto")]
    args += ["--output", ReproPath(output_dir, "output_dir")]
    command = ReproCommand(script_path=Path("skills") / SKILL_NAME / Path(__file__).name, args=args, comment=f"Reproduce this {SKILL_NAME} run")
    write_portable_commands_sh(output_dir, command, repo_root=_PROJECT_ROOT if (_PROJECT_ROOT / "skills").is_dir() else None)
    write_checksums([output_dir / "report.md", output_dir / "result.json", *written], output_dir, anchor=output_dir)


# -------------------------------------------------------------------------- main


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Combine a base score with evidence rows into a final score per gene (PLAN.md section 7): ranked genes, an evidence trail and a report. Arithmetic only.",
        epilog="Exit code 0: the run was written. Exit code 2: a file or the config breaks its contract, or an argument is missing; nothing is written.",
    )
    parser.add_argument("--input", help="base_scores.tsv (contract base-scores): one row per gene and inheritance mode")
    parser.add_argument("--candidates", help="candidates.tsv (contract candidates): the genes and variants the evidence was written for")
    parser.add_argument("--evidence", help="evidence.jsonl (contract evidence-row): one evidence row per line")
    parser.add_argument("--must-review", dest="must_review", help="must_review.tsv (contract must-review, provisional): optional")
    parser.add_argument("--config", help="YAML file with the defaults to change (keys of monogenic_integrator_defaults.yaml)")
    parser.add_argument("--output", required=True, help="directory to write into; nothing is written anywhere else")
    parser.add_argument("--demo", action="store_true", help="run on the synthetic example case the skill ships")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        files = resolve_files(args)
        config, base_rows, candidate_rows, evidence_rows, review_rows = read_inputs(files)
        names = {contract: files[key].name for contract, key in CONTRACT_FLAGS.items() if files[key] is not None}
        result = scoring.integrate(base_rows, candidate_rows, evidence_rows, review_rows, config, names, candidates_sha256=_sha256(files["candidates"]))
    except (Refused, scoring.IntegrationRefused) as error:
        print(f"{SKILL_NAME}: refused; nothing was written.", file=sys.stderr)
        for message in error.errors:
            print(f"  - {message}", file=sys.stderr)
        return EXIT_REFUSED
    output_dir = Path(args.output)
    write_outputs(result, files, output_dir, args.demo)
    summary = result["summary"]
    for message in result["warnings"]:
        print(f"WARNING: {message}", file=sys.stderr)
    print(f"{SKILL_NAME}: ranked {summary['genes_ranked']} genes from {summary['evidence_rows']} evidence rows ({summary['evidence_rows_by_outcome']['counted']} counted).")
    print(f"Report: {output_dir / 'report.md'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
