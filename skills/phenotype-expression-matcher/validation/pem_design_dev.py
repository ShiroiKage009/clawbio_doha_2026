#!/usr/bin/env python3
"""Ways to score a case of many phenotypes, compared on the development cases (0.2.0).

    uv run python skills/phenotype-expression-matcher/validation/pem_design_dev.py --refs <bundle> \
        --annotations genes_to_phenotype.txt --output <dir> [--multi-slice <development slice>]

This is the record of a design choice, not a validation: it judges nothing. It reads the
development pool only (``pem_level2.py``, header, part E for 0.2.0) and draws the cases
that part E draws for that pool: the anatomy route on the cases of E1, and with
``--multi-slice`` the cell-type route on the cases of E2. The held-out pool is never read
here.

Every variant answers one question: which units is a gene scored in, and which units is it
compared with. The decision itself is always the skill's fold rule (``pem_rules.classify``,
with the cut-offs of ``pem_defaults.json``). A variant may try several comparisons per
case; the gene then gets the best outcome of them, as a rule that tried each would give.

``union``                the rule of 0.1.1: every unit linked to any phenotype, against the
                         units linked to none.
``union_capped``         the same, and not assessable when the linked units are more than
                         max_focus_share of the units compared (a background that has to
                         grow with the linked set, and nothing else).
``each_own_background``  one comparison per phenotype: its units against every other unit.
``each_unlinked``        one comparison per phenotype: its units against the units linked
                         to no phenotype.
``specific_first``       phenotypes in order of how few units they are linked to; their
                         units are scored while they stay within max_focus_share.
``split_vote``           a phenotype gives each of its units one vote divided by how many
                         units it has; the units with the most votes are scored, within the
                         share.
``focus_measured``       the units the most phenotypes are linked to among the measured
                         units only, within the share, against the units linked to none.
``focus_no_cap``         the units the most phenotypes are linked to, counted over every
                         linked unit, measured or not; not assessable when none of them was
                         measured; whatever their share.
``focus_own_background`` those units, within the share, against every other unit.
``focus_weighted``       as ``focus``, with a phenotype counting for each of its units as
                         one divided by how many units it is linked to (measured or not).
``focus``                the rule of 0.2.0 (``pem_rules.classify_focus``): those units,
                         within the share, against the units linked to no phenotype.

The variants before ``focus_no_cap`` read the links to measured units only, as 0.1.1 did.

``one_phenotype`` is the reference: the same cases cut to one phenotype
(``pem_level2.one_phenotype_cases``), scored by the 0.2.0 rule.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import random
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
POOL = "development"


def _load_level2():
    if "pem_level2" in sys.modules:
        return sys.modules["pem_level2"]
    spec = importlib.util.spec_from_file_location("pem_level2", HERE / "pem_level2.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules["pem_level2"] = module
    spec.loader.exec_module(module)
    return module


l2 = _load_level2()
pem, rules, cio = l2.pem, l2.rules, l2.cio
ORDER = {"not_assessable": -1, "none": 0, "enhanced": 1, "enriched": 2}

# ------------------------------------------------------------------ variants
#
# A variant takes the links of a case on one route (phenotype to the units it is linked to,
# measured or not; phenotypes without one are left out), the measured units and the share,
# and returns the comparisons to try: (scored units, background units) pairs.


def _measured(links: dict, measured: set) -> dict:
    """The links to measured units only; a phenotype without one is left out."""
    return {term: set(found) & measured for term, found in links.items() if set(found) & measured}


def _within(scored: set, background: set, share: float) -> bool:
    return len(scored) <= Fraction(str(share)) * (len(scored) + len(background))


def _top(score: dict) -> set:
    best = max(score.values())
    return {unit for unit, value in score.items() if value == best}


def plan_union(links: dict, measured: set, share: float) -> list[tuple[set, set]]:
    linked = set().union(*links.values()) & measured
    return [(linked, measured - linked)] if linked else []


def plan_union_capped(links: dict, measured: set, share: float) -> list[tuple[set, set]]:
    linked = set().union(*links.values()) & measured
    return [(linked, measured - linked)] if linked and _within(linked, measured - linked, share) else []


def plan_each_own_background(links: dict, measured: set, share: float) -> list[tuple[set, set]]:
    return [(found, measured - found) for _, found in sorted(_measured(links, measured).items())]


def plan_each_unlinked(links: dict, measured: set, share: float) -> list[tuple[set, set]]:
    linked = set().union(*links.values())
    return [(found, measured - linked) for _, found in sorted(_measured(links, measured).items())]


def plan_specific_first(links: dict, measured: set, share: float) -> list[tuple[set, set]]:
    links = _measured(links, measured)
    if not links:
        return []
    background = measured - set().union(*links.values())
    scored: set = set()
    for _, found in sorted(links.items(), key=lambda item: (len(item[1]), item[0])):
        if not _within(scored | set(found), background, share):
            break
        scored |= set(found)
    return [(scored, background)] if scored else []


def plan_split_vote(links: dict, measured: set, share: float) -> list[tuple[set, set]]:
    links = _measured(links, measured)
    if not links:
        return []
    votes: dict = {}
    for found in links.values():
        for unit in found:
            votes[unit] = votes.get(unit, 0) + Fraction(1, len(found))
    scored, background = _top(votes), measured - set(votes)
    return [(scored, background)] if _within(scored, background, share) else []


def _support(links: dict) -> dict:
    count: dict = {}
    for found in links.values():
        for unit in found:
            count[unit] = count.get(unit, 0) + 1
    return count


def plan_focus_measured(links: dict, measured: set, share: float) -> list[tuple[set, set]]:
    count = _support(_measured(links, measured))
    if not count:
        return []
    scored, background = _top(count), measured - set(count)
    return [(scored, background)] if _within(scored, background, share) else []


def plan_focus_no_cap(links: dict, measured: set, share: float) -> list[tuple[set, set]]:
    count = _support(links)
    scored = _top(count) & measured
    return [(scored, measured - set(count))] if scored else []


def plan_focus_own_background(links: dict, measured: set, share: float) -> list[tuple[set, set]]:
    scored = _top(_support(links)) & measured
    return [(scored, measured - scored)] if scored and _within(scored, measured - scored, share) else []


def plan_focus(links: dict, measured: set, share: float) -> list[tuple[set, set]]:
    count = _support(links)
    scored, background = _top(count) & measured, measured - set(count)
    return [(scored, background)] if scored and _within(scored, background, share) else []


def plan_focus_weighted(links: dict, measured: set, share: float) -> list[tuple[set, set]]:
    votes: dict = {}
    for found in links.values():
        for unit in found:
            votes[unit] = votes.get(unit, 0) + Fraction(1, len(found))
    scored, background = _top(votes) & measured, measured - set(votes)
    return [(scored, background)] if scored and _within(scored, background, share) else []


VARIANTS = {"union": plan_union, "union_capped": plan_union_capped, "each_own_background": plan_each_own_background, "each_unlinked": plan_each_unlinked,
            "specific_first": plan_specific_first, "split_vote": plan_split_vote, "focus_measured": plan_focus_measured, "focus_no_cap": plan_focus_no_cap,
            "focus_own_background": plan_focus_own_background, "focus_weighted": plan_focus_weighted, "focus": plan_focus}


def outcome(units: dict, links: dict, plan, *, fold: float, floor: float, min_background: int, share: float) -> str:
    """The best outcome of a gene over the comparisons a variant tries. ``units``: the gene's
    measure per unit (a unit without a usable measure was not measured)."""
    measured = {unit for unit, value in units.items() if rules._usable(value)}
    links = {term: set(found) for term, found in links.items() if found}
    best = "not_assessable"
    for scored, background in (plan(links, measured, share) if links else []):
        result = rules.classify({unit: units[unit] for unit in scored | background}, scored, fold=fold, floor=floor, min_background=min_background)
        if ORDER[result["outcome"]] > ORDER[best]:
            best = result["outcome"]
    return best


# ------------------------------------------------------------------ counting


def tally(cases: list[dict], outcomes: dict[tuple[str, str], str]) -> dict:
    """The counts of one variant: rows above nothing among the assessable rows, for the
    disease genes and for the shuffled genes, and the disease gene against the first
    shuffled gene of its case (criterion (i) of part E)."""
    out = {"cases": len(cases), "true_assessable": 0, "true_above_zero": 0, "shuffled_assessable": 0, "shuffled_above_zero": 0, "true_higher": 0, "shuffled_higher": 0, "equal": 0}
    by_size: dict[str, dict] = {}
    for case in cases:
        true = ORDER[outcomes[(case["case"], case["gene"])]]
        others = [ORDER[outcomes[(case["case"], symbol)]] for symbol in case["shuffled"]]
        entry = by_size.setdefault(l2._size_class(len(case["terms"])), {"true_assessable": 0, "true_above_zero": 0, "shuffled_assessable": 0, "shuffled_above_zero": 0})
        for counts in (out, entry):
            counts["true_assessable"] += true >= 0
            counts["true_above_zero"] += true > 0
            counts["shuffled_assessable"] += sum(1 for value in others if value >= 0)
            counts["shuffled_above_zero"] += sum(1 for value in others if value > 0)
        if true >= 0 and others and others[0] >= 0:
            out["true_higher"] += true > others[0]
            out["shuffled_higher"] += true < others[0]
            out["equal"] += true == others[0]
    out["share_true_above_zero"] = out["true_above_zero"] / out["true_assessable"] if out["true_assessable"] else None
    out["share_shuffled_above_zero"] = out["shuffled_above_zero"] / out["shuffled_assessable"] if out["shuffled_assessable"] else None
    out["ratio"] = out["share_true_above_zero"] / out["share_shuffled_above_zero"] if out["share_true_above_zero"] and out["share_shuffled_above_zero"] else None
    out["sign_test_p"] = l2.sign_test(out["true_higher"], out["shuffled_higher"])
    out["by_number_of_phenotypes"] = dict(sorted(by_size.items()))
    return out


def compare(cases: list[dict], units_of, links_of, *, floor: float, cfg: dict, seed: int) -> dict:
    """Every variant on the cases of one route. ``units_of(symbol)``: the gene's measure per
    unit, or None when the route has none for it; ``links_of(term)``: the units a phenotype
    is linked to."""
    keywords = {"fold": cfg["enrichment_fold"], "floor": floor, "min_background": cfg["min_background"], "share": cfg["max_focus_share"]}

    def run(some_cases: list[dict], plan) -> dict:
        outcomes = {}
        for case in some_cases:
            links = {term["hpo_id"]: links_of(term["hpo_id"]) for term in case["terms"]}
            for symbol in (case["gene"], *case["shuffled"]):
                units = units_of(symbol)
                outcomes[(case["case"], symbol)] = "not_assessable" if units is None else outcome(units, links, plan, **keywords)
        return tally(some_cases, outcomes)

    result = {name: run(cases, plan) for name, plan in VARIANTS.items()}
    result["one_phenotype"] = run(l2.one_phenotype_cases(cases, seed), plan_focus)
    return result


def anatomy_route(world, cases: list[dict]) -> dict:
    references, cfg = world.references, world.cfg
    cache: dict = {}

    def units_of(symbol: str):
        if symbol not in cache:
            _, row = references.tissue_row({"ensembl": world.ensembl[symbol], "symbol": symbol})
            cache[symbol] = None if row is None else {tissue: row["values"].get(tissue) for tissue in references.tissues}
        return cache[symbol]

    return compare(cases, units_of, lambda term: set(references.anatomy(term, cfg)["tissues"]), floor=cfg["tissue_expressed_min_tpm"], cfg=cfg, seed=l2.MULTI_SEEDS[POOL])


def celltype_route(world, cases: list[dict], slices: list[Path]) -> dict:
    references, cfg = world.references, world.cfg
    symbols = sorted({symbol for case in cases for symbol in (case["gene"], *case["shuffled"])})
    genes = [{"key": symbol, "ensembl": world.ensembl[symbol], "symbol": symbol} for symbol in symbols]
    entries = pem.read_slices(pem.find_slices(slices), genes, cfg)
    if len(entries) != 1:
        raise SystemExit("the comparison reads one slice")
    measured = entries[0]["genes"]

    def units_of(symbol: str):
        found = measured[symbol]
        return {cl: unit["fraction"] for cl, unit in found["units"].items()} if found["status"] == "measured" else None

    return compare(cases, units_of, lambda term: set(references.cell_links(term, cfg)[1]), floor=cfg["min_detection_fraction"], cfg=cfg, seed=l2.MULTI_SEEDS[POOL])


def _line(name: str, counts: dict) -> str:
    def share(key: str) -> str:
        return "    -" if counts[key] is None else f"{100 * counts[key]:5.1f}"
    ratio = "   -" if counts["ratio"] is None else f"{counts['ratio']:4.2f}"
    return (f"{name:22s} disease gene {counts['true_above_zero']:3d}/{counts['true_assessable']:3d} {share('share_true_above_zero')}%   shuffled {counts['shuffled_above_zero']:3d}/"
            f"{counts['shuffled_assessable']:4d} {share('share_shuffled_above_zero')}%   ratio {ratio}   one against one +{counts['true_higher']} -{counts['shuffled_higher']}")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--refs", type=Path, required=True, help="reference bundle (pem_refs.json)")
    parser.add_argument("--annotations", type=Path, required=True, help="genes_to_phenotype.txt of the bundle's HPO release")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--multi-slice", type=Path, action="append", default=None, help="the development slice of part E: also compare on the cell-type route")
    args = parser.parse_args(argv)
    cfg = pem.load_defaults(None)
    world = l2.World(args.refs, args.annotations, cfg)
    seed = l2.MULTI_SEEDS[POOL]
    allowed = l2.multi_pool(world, POOL, l2.prior_true_genes(world))
    cases = l2.make_cases(world, random.Random(seed), l2.MULTI_CASES, l2.MULTI_SHUFFLED, allowed=allowed)
    summary = {"skill_version": pem.VERSION, "pool": POOL, "seed": seed, "provenance": l2.provenance(list(sys.argv[1:] if argv is None else argv), l2._now()),
               "cut_offs": {key: cfg[key] for key in ("enrichment_fold", "min_background", "max_focus_share", "tissue_expressed_min_tpm", "min_detection_fraction", "min_cells_per_celltype")},
               "routes": {"anatomy": {"cases": len(cases), "variants": anatomy_route(world, cases)}}}
    if args.multi_slice:
        manifest = cio.read_document(pem.find_slices(args.multi_slice)[0])
        in_slice = {world.symbol_of[gene] for gene in (manifest["query"]["genes"] or []) if gene in world.symbol_of}
        if in_slice - allowed:
            raise SystemExit("the slice holds genes outside the development pool: this comparison reads the development slice only")
        slice_cases = l2.make_cases(world, random.Random(seed), l2.MULTI_CASES, l2.MULTI_SHUFFLED, allowed=in_slice)
        summary["routes"]["celltype"] = {"cases": len(slice_cases), "slice_sha256": manifest["file"]["sha256"], "variants": celltype_route(world, slice_cases, args.multi_slice)}
    summary["provenance"]["finished"] = l2._now()
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / "design_dev.json").write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
    for route, entry in summary["routes"].items():
        print(f"{route} route, {entry['cases']} development cases")
        for name, counts in entry["variants"].items():
            print("  " + _line(name, counts))
    return 0


if __name__ == "__main__":
    sys.exit(main())
