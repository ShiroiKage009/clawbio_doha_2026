#!/usr/bin/env python3
"""Post hoc reading of part E of a finished level-2 run of phenotype-expression-matcher.

    uv run python skills/phenotype-expression-matcher/validation/pem_level2_posthoc.py --run <run_dir>

Written on 2026-12-13, AFTER the first run of part E (commit eaa6092e) had been read. It
judges nothing: the result of part E is the one ``pem_level2.py`` wrote from the criteria
in its header, and this script changes no file of the run but its own output,
``level2_posthoc.json``.

Why it exists. Criterion (i) of part E compares the disease gene with the MEAN of its
assessable shuffled genes. Most rows have the value 0. One gene is then above 0 less often
than the mean of five genes is, so a disease gene that is no different from a shuffled gene
is called lower in most cases that are not ties
(``test_sparse_values_make_the_registered_comparison_lopsided_without_any_signal``). The
criterion as registered therefore cannot tell 'no better than a shuffled gene' from 'worse'.
What this script counts from the cases the run saved (``multi_*/cases.json``), on the route
the part was judged on:

``registered``                        the counts of criterion (i), recomputed; they must equal
                                      the run's own, or the script stops.
``first_shuffled_gene``               the disease gene against ONE shuffled gene, the first
                                      drawn for its case: a comparison of like with like,
                                      with a one-sided exact sign test over cases.
``every_pair``                        the disease gene against each of its shuffled genes
                                      (pairs of one case are not independent: no test).
``any_gene_in_the_true_genes_place``  every assessable gene of every case, disease gene or
                                      shuffled, against the mean of the other assessable
                                      genes of its case: what criterion (i) counts when the
                                      gene in the disease gene's place is any gene.
``above_zero``                        assessable rows and rows above 0, both kinds.
"""

from __future__ import annotations

import argparse
import datetime
import hashlib
import json
from math import comb
from pathlib import Path

PARTS = {"E1_multi_anatomy": ("multi_anatomy", "row"), "E2_multi_celltype": ("multi_celltype", "celltype"), "E3_multi_own_query": ("multi_own_query", "celltype")}
CELL_STATES = ("enriched", "enhanced", "none")
CELLTYPE_ROUTE = "celltype_expression"
NOTE = ("post hoc: written after the first run of part E had been read; descriptive only. "
        "The result of part E is the one level2_summary.json holds, by the criteria fixed before that run.")


def sign_test(plus: int, minus: int) -> float:
    """One-sided exact binomial probability of at least ``plus`` successes in plus + minus fair trials."""
    n = plus + minus
    return 1.0 if n == 0 else sum(comb(n, k) for k in range(plus, n + 1)) / 2 ** n


def route_value(row: dict, route: str, values: dict) -> tuple[bool, float]:
    """(assessable, value) of a saved row. ``route`` 'row': the row as the skill wrote it.
    'celltype': the cell-type route alone, from its own state (enriched and enhanced carry
    the route's values, none carries 0; anything else was not assessable on that route)."""
    if route == "row":
        assessable = row["outcome"] != "not_assessable"
        return assessable, row["value"] if assessable else 0
    state = row["celltype_state"].split(":")[0]
    if state not in CELL_STATES:
        return False, 0
    return True, float(values[CELLTYPE_ROUTE][state]) if state in values[CELLTYPE_ROUTE] else 0


def _tally(counts: dict, mine: float, other: float, names: tuple[str, str] = ("true_higher", "shuffled_higher")) -> None:
    counts[names[0] if mine > other else names[1] if mine < other else "equal"] += 1


def describe(cases: list[dict], route: str, values: dict) -> dict:
    """The counts the module's header lists, on saved cases. A row that was not assessable
    is counted nowhere."""
    registered = {"cases_compared": 0, "true_higher": 0, "shuffled_higher": 0, "equal": 0}
    first = {"cases_compared": 0, "true_higher": 0, "shuffled_higher": 0, "equal": 0}
    pairs = {"pairs": 0, "true_higher": 0, "shuffled_higher": 0, "equal": 0}
    place = {"candidates": 0, "higher": 0, "lower": 0, "equal": 0}
    above = {"true_assessable": 0, "true_above_zero": 0, "shuffled_assessable": 0, "shuffled_above_zero": 0}
    for case in cases:
        true_ok, true = route_value(case["true"], route, values)
        shuffled = [route_value(case["shuffled_rows"][symbol], route, values) for symbol in case["shuffled"]]
        others = [value for ok, value in shuffled if ok]
        above["shuffled_assessable"] += len(others)
        above["shuffled_above_zero"] += sum(1 for value in others if value > 0)
        genes = ([true] if true_ok else []) + others
        for n, mine in enumerate(genes):
            rest = genes[:n] + genes[n + 1:]
            if rest:
                place["candidates"] += 1
                _tally(place, mine, sum(rest) / len(rest), ("higher", "lower"))
        if not true_ok:
            continue
        above["true_assessable"] += 1
        above["true_above_zero"] += true > 0
        if others:
            registered["cases_compared"] += 1
            _tally(registered, true, sum(others) / len(others))
        if shuffled and shuffled[0][0]:
            first["cases_compared"] += 1
            _tally(first, true, shuffled[0][1])
        for value in others:
            pairs["pairs"] += 1
            _tally(pairs, true, value)
    first["sign_test_p"] = sign_test(first["true_higher"], first["shuffled_higher"])
    return {"registered": registered, "first_shuffled_gene": first, "every_pair": pairs, "any_gene_in_the_true_genes_place": place, "above_zero": above}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--run", required=True, type=Path, help="output folder of a finished pem_level2.py run (holds level2_summary.json)")
    parser.add_argument("--output", type=Path, help="file to write (default: <run>/level2_posthoc.json)")
    args = parser.parse_args(argv)
    summary = json.loads((args.run / "level2_summary.json").read_text(encoding="utf-8"))
    values = summary["defaults"]["values"]
    parts = {}
    for name, (folder, route) in PARTS.items():
        if name not in summary["parts"]:
            continue
        cases = json.loads((args.run / folder / "cases.json").read_text(encoding="utf-8"))
        found = describe(cases, route, values)
        theirs = {key: summary["parts"][name][key] for key in found["registered"]}
        if theirs != found["registered"]:
            raise SystemExit(f"post hoc: {name}: the saved cases give {found['registered']}, the run's summary says {theirs}; nothing written")
        parts[name] = {"route": "row value" if route == "row" else "cell-type route alone", "cases": len(cases), **found}
        print(f"{name}: one shuffled gene: {found['first_shuffled_gene']}; any gene in the true gene's place: {found['any_gene_in_the_true_genes_place']}")
    if not parts:
        raise SystemExit("post hoc: the run has no part E")
    out = args.output or args.run / "level2_posthoc.json"
    out.write_text(json.dumps({"note": NOTE, "run_commit": summary["provenance"]["commit"], "run_result_unchanged": summary.get("result"),
                               "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                               "written": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"), "parts": parts}, indent=1) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
