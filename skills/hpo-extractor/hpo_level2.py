#!/usr/bin/env python3
"""hpo_level2: the level-2 validation of hpo-extractor (PLAN.md 9.2, row 1).

For each report of a set written from known terms, runs the validator on a proposals file
and scores the result against the report's truth file: precision and recall of the
proband's observed terms and of its excluded terms, apart, and of relatives' rows. The
proposals taken at face value ("raw") are scored too, so the validator's effect shows.

Usage::

    python hpo_level2.py --set examples/level2 --proposals-dir <dir of <case>.json>
        --output <dir> [--refs-dir <references root> | --hpo-obo hp.obo]

A set folder holds ``truth/<case>.json`` and the reports they name. Scores are exact
identifier matches; a missing denominator gives no score, never a perfect one.

Two truth layouts are read. The bundled one names its report and lists
``proband.observed``, ``proband.excluded`` and ``relatives``. The held-out one
(``{"case", "terms": [{"id", "label", "status", "who", "quote"}]}`` with the report at
``reports/<case>.txt``) is read as it is, so no converted copy is needed. Terms whose status
is ``uncertain`` are in no expected set. A proposal or an accepted term that names one
(the same person and identifier, whatever the status) is neither a true positive nor a
false positive: it is left out of every table and counted in a section of its own.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from dataclasses import dataclass
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent


def _load_sibling(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


@dataclass
class Counts:
    tp: int = 0
    fp: int = 0
    fn: int = 0

    def __add__(self, other: Counts) -> Counts:
        return Counts(self.tp + other.tp, self.fp + other.fp, self.fn + other.fn)


def compare(predicted: set, truth: set) -> Counts:
    return Counts(tp=len(predicted & truth), fp=len(predicted - truth), fn=len(truth - predicted))


def prf(c: Counts) -> dict:
    precision = c.tp / (c.tp + c.fp) if c.tp + c.fp else None
    recall = c.tp / (c.tp + c.fn) if c.tp + c.fn else None
    if precision is None or recall is None:
        f1 = None
    else:
        f1 = 0.0 if precision + recall == 0 else 2 * precision * recall / (precision + recall)
    return {"tp": c.tp, "fp": c.fp, "fn": c.fn, "precision": precision, "recall": recall, "f1": f1}


def _norm(text: str | None) -> str:
    return " ".join((text or "").split()).casefold()


def _owner(subject: str, relative: str | None) -> tuple:
    return ("proband",) if subject == "proband" else ("relative", _norm(relative))


def uncertain_keys(truth: dict) -> set:
    """(person, identifier) of every term the truth marks uncertain."""
    return {(_owner(t["subject"], t.get("relative")), t["hpo_id"]) for t in truth.get("uncertain", [])}


def _predicted(case_dir: Path, mode: str, skip: set = frozenset()) -> tuple[set, set, set]:
    """The predicted sets; ``skip`` holds (person, identifier) keys left out of them."""
    observed, excluded, relatives = set(), set(), set()
    if mode == "raw":
        path = case_dir / "proposals.json"
        if not path.is_file():
            return observed, excluded, relatives
        for t in json.loads(path.read_text(encoding="utf-8"))["terms"]:
            if (_owner(t["subject"], t.get("relative")), t["hpo_id"]) in skip:
                continue
            if t["subject"] == "proband":
                (observed if t["status"] == "observed" else excluded).add(t["hpo_id"])
            else:
                relatives.add((_norm(t.get("relative")), t["hpo_id"], t["status"]))
        return observed, excluded, relatives
    path = case_dir / "hpo_terms.tsv"
    if not path.is_file():
        return observed, excluded, relatives
    cio = _load_sibling("hpo_contract_io")
    for r in cio.read_tsv(path, cio.load_schema("hpo-terms")):
        if (_owner(r["subject"], r["relative"]), r["hpo_id"]) in skip:
            continue
        if r["subject"] == "proband":
            (observed if r["status"] == "observed" else excluded).add(r["hpo_id"])
        else:
            relatives.add((_norm(r["relative"]), r["hpo_id"], r["status"]))
    return observed, excluded, relatives


CLASSES = ("observed", "excluded", "relatives")


def load_truth(path: Path) -> dict:
    """A truth file in the bundled layout, whichever layout it was written in, with
    ``uncertain``: the terms the annotator marked uncertain (in no expected set)."""
    doc = json.loads(Path(path).read_text(encoding="utf-8"))
    if "terms" not in doc:
        doc.setdefault("uncertain", [])
        return doc
    truth = {"case_id": doc["case"], "report": f"reports/{doc['case']}.txt", "proband": {"observed": [], "excluded": []}, "relatives": [], "uncertain": []}
    for t in doc["terms"]:
        proband = _norm(t["who"]) == "proband"
        item = {"hpo_id": t["id"], "hpo_label": t["label"], "quote": t.get("quote")}
        if t["status"] == "uncertain":
            truth["uncertain"].append({**item, "subject": "proband" if proband else "relative", "relative": None if proband else t["who"]})
        elif t["status"] not in ("observed", "excluded"):
            raise ValueError(f"{Path(path).name}: unknown status {t['status']!r} for {t['id']}")
        elif proband:
            truth["proband"][t["status"]].append(item)
        else:
            truth["relatives"].append({**item, "relative": t["who"], "status": t["status"]})
    return truth


def uncertain_matches(truth: dict, case_dir: Path) -> tuple[int, list[dict], int]:
    """(raw proposals, accepted rows, number of rejected proposals) that name an uncertain
    truth term: the same person and identifier, whatever the status proposed."""
    keys = uncertain_keys(truth)
    raw = 0
    path = Path(case_dir) / "proposals.json"
    if keys and path.is_file():
        raw = sum(1 for t in json.loads(path.read_text(encoding="utf-8"))["terms"] if (_owner(t["subject"], t.get("relative")), t["hpo_id"]) in keys)
    accepted = [
        {"case_id": truth["case_id"], "subject": r["subject"], "relative": r["relative"] or None, "hpo_id": r["hpo_id"], "status": r["status"], "quote": r["quote"], "flags": r.get("flags") or ""}
        for r in _decision_rows(Path(case_dir))
        if r["decision"] == "accepted" and (_owner(r["subject"], r["relative"]), r["hpo_id"]) in keys
    ]
    rejected = sum(
        1 for r in _decision_rows(Path(case_dir)) if r["decision"] == "rejected" and (_owner(r["proposed_subject"], r["proposed_relative"]), r["proposed_hpo_id"]) in keys
    )
    return raw, accepted, rejected


def _class_of(group: tuple) -> str:
    return "relatives" if group[0] == "relative" else group[0]


def _spans(text: str, quote: str | None) -> list[tuple[int, int]]:
    """Every place the quote stands in the text; none when there is no quote."""
    if not quote:
        return []
    out, at = [], text.find(quote)
    while at != -1:
        out.append((at, at + len(quote)))
        at = text.find(quote, at + 1)
    return out


def _overlap(a: list[tuple[int, int]], b: list[tuple[int, int]]) -> bool:
    return any(x0 < y1 and y0 < x1 for x0, x1 in a for y0, y1 in b)


def tolerant_compare(predicted: list[tuple], truth: list[tuple], ontology) -> Counts:
    """Descendant-tolerant counts. Items are (group, hpo_id, spans). A truth term is covered
    by a prediction of the same group with the same identifier, or with a descendant of it
    whose quote overlaps the truth's quote in the report. TP and FN count truth terms; FP
    counts predictions that cover no truth term."""

    def merged(items):
        out: dict[tuple, list] = {}
        for group, hpo_id, spans in items:
            out.setdefault((group, hpo_id), []).extend(spans)
        return out

    pred, gold = merged(predicted), merged(truth)

    def covers(p, t) -> bool:
        (pg, pid), (tg, tid) = p, t
        if pg != tg:
            return False
        if pid == tid:
            return True
        return pid in ontology.terms and tid in ontology.ancestors(pid) and _overlap(pred[p], gold[t])

    covered = {t for t in gold if any(covers(p, t) for p in pred)}
    useful = {p for p in pred if any(covers(p, t) for t in gold)}
    return Counts(tp=len(covered), fp=len(pred) - len(useful), fn=len(gold) - len(covered))


def _truth_items(truth: dict, text: str) -> list[tuple]:
    items = [(("observed",), t["hpo_id"], _spans(text, t.get("quote"))) for t in truth["proband"]["observed"]]
    items += [(("excluded",), t["hpo_id"], _spans(text, t.get("quote"))) for t in truth["proband"]["excluded"]]
    items += [(("relative", _norm(t["relative"]), t["status"]), t["hpo_id"], _spans(text, t.get("quote"))) for t in truth["relatives"]]
    return items


def _predicted_items(case_dir: Path, mode: str, text: str, skip: set = frozenset()) -> list[tuple]:
    items = []
    if mode == "raw":
        path = case_dir / "proposals.json"
        if path.is_file():
            for t in json.loads(path.read_text(encoding="utf-8"))["terms"]:
                if (_owner(t["subject"], t.get("relative")), t["hpo_id"]) in skip:
                    continue
                group = (t["status"],) if t["subject"] == "proband" else ("relative", _norm(t.get("relative")), t["status"])
                items.append((group, t["hpo_id"], _spans(text, t["quote"])))
        return items
    path = case_dir / "hpo_terms.tsv"
    if path.is_file():
        cio = _load_sibling("hpo_contract_io")
        for r in cio.read_tsv(path, cio.load_schema("hpo-terms")):
            if (_owner(r["subject"], r["relative"]), r["hpo_id"]) in skip:
                continue
            group = (r["status"],) if r["subject"] == "proband" else ("relative", _norm(r["relative"]), r["status"])
            items.append((group, r["hpo_id"], [(int(r["quote_start"]), int(r["quote_end"]))]))
    return items


def _decision_rows(case_dir: Path) -> list[dict]:
    path = case_dir / "term_decisions.tsv"
    if not path.is_file():
        return []
    import csv

    lines = [line for line in path.read_text(encoding="utf-8").splitlines() if not line.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def against_truth(truth: dict, case_dir: Path) -> tuple[dict, dict]:
    """({reason: {in_truth, not_in_truth}} for rejections, the same for flags of accepted
    terms). A rejected proposal is "in truth" when its proposed subject, relative, status
    and identifier are a truth term; a flagged term, when its accepted ones are. A row that
    names an uncertain truth term is in neither column: it is left out."""
    keys = {(g, i) for g, i, _ in _truth_items(truth, "")}
    skip = uncertain_keys(truth)
    rejections: dict[str, dict] = {}
    flags: dict[str, dict] = {}

    def bump(table, name, hit):
        entry = table.setdefault(name, {"in_truth": 0, "not_in_truth": 0})
        entry["in_truth" if hit else "not_in_truth"] += 1

    for r in _decision_rows(case_dir):
        if r["decision"] == "rejected":
            if (_owner(r["proposed_subject"], r["proposed_relative"]), r["proposed_hpo_id"]) in skip:
                continue
            group = (r["proposed_status"],) if r["proposed_subject"] == "proband" else ("relative", _norm(r["proposed_relative"]), r["proposed_status"])
            bump(rejections, r["reason"], (group, r["proposed_hpo_id"]) in keys)
        elif (_owner(r["subject"], r["relative"]), r["hpo_id"]) in skip:
            continue
        else:
            group = (r["status"],) if r["subject"] == "proband" else ("relative", _norm(r["relative"]), r["status"])
            for name in filter(None, (r.get("flags") or "").split(";")):
                bump(flags, name, (group, r["hpo_id"]) in keys)
    return rejections, flags


def _add(table: dict, part: dict) -> None:
    for name, entry in part.items():
        total = table.setdefault(name, {"in_truth": 0, "not_in_truth": 0})
        total["in_truth"] += entry["in_truth"]
        total["not_in_truth"] += entry["not_in_truth"]


def score_case(truth: dict, case_dir: Path, mode: str) -> dict[str, Counts]:
    observed, excluded, relatives = _predicted(Path(case_dir), mode, uncertain_keys(truth))
    return {
        "observed": compare(observed, {t["hpo_id"] for t in truth["proband"]["observed"]}),
        "excluded": compare(excluded, {t["hpo_id"] for t in truth["proband"]["excluded"]}),
        "relatives": compare(relatives, {(_norm(t["relative"]), t["hpo_id"], t["status"]) for t in truth["relatives"]}),
    }


def run_set(set_dir: Path, proposals_dir: Path, output_dir: Path, *, hpo_obo: Path | None = None, refs_dir: Path | None = None) -> dict:
    hx = _load_sibling("hpo_extractor")
    set_dir, proposals_dir, output_dir = Path(set_dir), Path(proposals_dir), Path(output_dir)
    runs = output_dir / "runs"
    totals = {mode: {k: Counts() for k in CLASSES} for mode in ("raw", "validated")}
    tolerant = {mode: {k: Counts() for k in CLASSES} for mode in ("raw", "validated")}
    rejections: dict = {}
    flags: dict = {}
    settings = hx.load_defaults(None)
    ontology = hx.load_ontology(settings, hpo_obo=hpo_obo, refs_dir=refs_dir, demo=False).ontology
    per_case = []
    uncertain = {"truth_terms": 0, "matched_raw": 0, "matched_validated": 0, "matched_rejected": 0, "accepted": []}
    for truth_path in sorted((set_dir / "truth").glob("*.json")):
        truth = load_truth(truth_path)
        case = truth["case_id"]
        text = (set_dir / truth["report"]).read_text(encoding="utf-8")
        argv = ["--input", str(set_dir / truth["report"]), "--proposals", str(proposals_dir / f"{case}.json"), "--output", str(runs / case)]
        if hpo_obo is not None:
            argv += ["--hpo-obo", str(hpo_obo)]
        if refs_dir is not None:
            argv += ["--refs-dir", str(refs_dir)]
        code = hx.main(argv)
        entry = {"case_id": case, "exit_code": code}
        for mode in ("raw", "validated"):
            counts = score_case(truth, runs / case, mode)
            entry[mode] = {k: prf(v) for k, v in counts.items()}
            for k, v in counts.items():
                totals[mode][k] = totals[mode][k] + v
            gold, pred = _truth_items(truth, text), _predicted_items(runs / case, mode, text, uncertain_keys(truth))
            for k in CLASSES:
                part = tolerant_compare([p for p in pred if _class_of(p[0]) == k], [g for g in gold if _class_of(g[0]) == k], ontology)
                tolerant[mode][k] = tolerant[mode][k] + part
        case_rejections, case_flags = against_truth(truth, runs / case)
        _add(rejections, case_rejections)
        _add(flags, case_flags)
        raw_hits, accepted_hits, rejected_hits = uncertain_matches(truth, runs / case)
        uncertain["truth_terms"] += len(truth["uncertain"])
        uncertain["matched_raw"] += raw_hits
        uncertain["matched_validated"] += len(accepted_hits)
        uncertain["matched_rejected"] += rejected_hits
        uncertain["accepted"] += accepted_hits
        per_case.append(entry)
    result = {mode: {k: prf(v) for k, v in totals[mode].items()} for mode in totals}
    result["tolerant"] = {mode: {k: prf(v) for k, v in tolerant[mode].items()} for mode in tolerant}
    result["rejections"] = dict(sorted(rejections.items()))
    result["flags"] = dict(sorted(flags.items()))
    result["uncertain"] = uncertain
    result["cases"] = per_case
    # Exit code 2 is an error of the run (unreadable input, refused output); 1 means it ran and
    # accepted no proband term, which is a result to score, not a failure.
    result["failed_cases"] = [c["case_id"] for c in per_case if c["exit_code"] not in (0, 1)]
    result["set"] = set_dir.name
    result["proposals"] = proposals_dir.name
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "level2.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    (output_dir / "level2.md").write_text(_markdown(result), encoding="utf-8")
    return result


def _fmt(x: float | None) -> str:
    return "n/a" if x is None else f"{x:.3f}"


def _markdown(result: dict) -> str:
    lines = [
        f"# hpo-extractor level 2: set `{result['set']}`, proposals `{result['proposals']}`",
        "",
        "## Exact identifier match (primary): agreement with one annotator",
        "",
        "| Proposals | Class | TP | FP | FN | Precision | Recall | F1 |",
        "|---|---|---|---|---|---|---|---|",
    ]

    def table(scores: dict) -> None:
        for mode in ("raw", "validated"):
            for k in CLASSES:
                m = scores[mode][k]
                lines.append(f"| {mode} | {k} | {m['tp']} | {m['fp']} | {m['fn']} | {_fmt(m['precision'])} | {_fmt(m['recall'])} | {_fmt(m['f1'])} |")

    table(result)
    if result.get("failed_cases"):
        lines += ["", f"**Failed cases** (scored as all missed): {', '.join(result['failed_cases'])}"]
    lines += ["", "Raw: the proposals taken at face value. Validated: `hpo_terms.tsv` after the validator. Proband observed and excluded scored apart.", ""]
    if "tolerant" in result:
        lines += [
            "## Descendant-tolerant match",
            "",
            "A more specific accepted term on the truth term's own words (overlapping quote) counts as covering it. Needs quotes in the truth; without them it equals the exact match.",
            "",
            "| Proposals | Class | TP | FP | FN | Precision | Recall | F1 |",
            "|---|---|---|---|---|---|---|---|",
        ]
        table(result["tolerant"])
        lines += ["", "## Rejections by reason, against the truth", ""]
        lines += _against_table(result["rejections"], "Reason", "rejected proposal names a truth term (subject, relative, status, identifier)")
        lines += ["", "## Flagged terms, against the truth", ""]
        lines += _against_table(result["flags"], "Flag", "accepted flagged term is a truth term")
        lines.append("")
    if "uncertain" in result:
        u = result["uncertain"]
        lines += ["## Uncertain truth terms", ""]
        if not u["truth_terms"]:
            lines += ["The truth of this set marks no term uncertain.", ""]
        else:
            lines += [
                f"The truth marks {u['truth_terms']} terms uncertain; they are in no expected set. A proposal that names one (same person and identifier, any status) is neither a true positive nor a false positive: it is in no table above, raw or validated, exact or tolerant, rejections or flags.",
                "",
                f"Proposals that name an uncertain truth term: {u['matched_raw']}; rejected by the validator: {u.get('matched_rejected', 0)}.",
                "",
                f"Accepted terms that match an uncertain truth term: {u['matched_validated']}.",
                "",
            ]
            if u["accepted"]:
                lines += ["| Case | Subject | Term | Status | Quote | Flags |", "|---|---|---|---|---|---|"]
                for r in u["accepted"]:
                    who = "proband" if r["subject"] == "proband" else f"relative ({r['relative']})"
                    quote = r["quote"].replace("|", "\\|")
                    lines.append(f"| {r['case_id']} | {who} | {r['hpo_id']} | {r['status']} | \"{quote}\" | {r['flags'] or '-'} |")
                lines.append("")
    return "\n".join(lines)


def _against_table(table: dict, title: str, meaning: str) -> list[str]:
    if not table:
        return ["None."]
    out = [f"| {title} | In truth | Not in truth |", "|---|---|---|"]
    out += [f"| {name} | {e['in_truth']} | {e['not_in_truth']} |" for name, e in table.items()]
    return out + ["", f"In truth: the {meaning}."]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Level-2 validation of hpo-extractor: precision and recall against reports written from known terms.")
    parser.add_argument("--set", type=Path, required=True, help="set folder with truth/<case>.json and the reports")
    parser.add_argument("--proposals-dir", type=Path, required=True, help="folder of <case>.json proposals files")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--hpo-obo", type=Path)
    parser.add_argument("--refs-dir", type=Path)
    args = parser.parse_args(argv)
    result = run_set(args.set, args.proposals_dir, args.output, hpo_obo=args.hpo_obo, refs_dir=args.refs_dir)
    print(_markdown(result))
    if result["failed_cases"]:
        print(f"error: the validator failed on {', '.join(result['failed_cases'])}; their terms are scored as missed", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
