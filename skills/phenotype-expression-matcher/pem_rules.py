"""The rules of phenotype-expression-matcher. No file is read here.

One rule decides both routes (SKILL.md, "Algorithm"): among the measured units (cell types
of an atlas slice, or tissues of a tissue table), the gene's best unit linked to the
proband's phenotypes is compared with the units no phenotype is linked to.

- ``enriched``: at least ``fold`` times the highest unlinked unit;
- ``enhanced``: at least ``fold`` times the average of the unlinked units;
- ``none``: neither, or the best linked unit is below the detection ``floor``;
- ``not_assessable``: no linked unit was measured, or too few unlinked ones.

A case has several phenotypes, and a gene is not scored in every unit one of them is linked
to (since 0.2.0): ``classify_focus`` takes the units the most phenotypes are linked to,
checks that they are a small enough share of the units compared, and applies ``classify``
to them. ``query_plan`` names the cell types an atlas query asks for by the same rule.

Every number comes from the caller, which reads it from pem_defaults.json.
"""

from __future__ import annotations

import math
import re
from fractions import Fraction

POSITIVE = ("enriched", "enhanced")


def _usable(value) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value) and value >= 0


def classify(units: dict, linked, *, fold: float, floor: float, min_background: int) -> dict:
    """Decide one gene on one route. ``units`` maps a unit to the gene's measure in it;
    ``linked`` holds the units linked to the phenotypes. A unit whose measure is missing,
    not finite or negative was not measured. The result does not depend on input order."""
    usable = {unit: float(value) for unit, value in units.items() if _usable(value)}
    linked_units = sorted(unit for unit in usable if unit in linked)
    unlinked = sorted(unit for unit in usable if unit not in linked)
    result = {"outcome": "not_assessable", "reason": "", "best": None, "best_value": None, "max_unlinked": None, "mean_unlinked": None,
              "n_linked": len(linked_units), "n_unlinked": len(unlinked)}
    if not linked_units:
        result["reason"] = "no linked unit was measured"
        return result
    if len(unlinked) < min_background:
        result["reason"] = f"fewer than {min_background} measured units outside the linked ones"
        return result
    best = min(linked_units, key=lambda unit: (-usable[unit], unit))
    values = [usable[unit] for unit in unlinked]
    result.update(best=best, best_value=usable[best], max_unlinked=max(values), mean_unlinked=math.fsum(values) / len(values))
    if usable[best] < floor:
        result.update(outcome="none", reason="below the detection level in every linked unit")
    elif usable[best] >= fold * result["max_unlinked"]:
        result.update(outcome="enriched", reason="at least the fold over every unlinked unit")
    elif usable[best] >= fold * result["mean_unlinked"]:
        result.update(outcome="enhanced", reason="at least the fold over the average unlinked unit")
    else:
        result.update(outcome="none", reason="not the fold over the unlinked units")
    return result


def comparison_units(units: dict, linked, set_aside) -> dict:
    """The units a route compares: without those in ``set_aside`` that the route does not
    link itself. The anatomy route sets aside the tissues of the phenotypes the cell-type
    route answered: they are linked to an observed phenotype, so they are no background, and
    the anatomy route does not answer for them, so they are no linked unit either."""
    return {unit: value for unit, value in units.items() if unit in linked or unit not in set_aside}


def _support(links: dict, units=None) -> dict:
    """Per unit that a phenotype is linked to (of ``units``, when given): how many phenotypes are."""
    count: dict = {}
    for found in links.values():
        for unit in set(found):
            if units is None or unit in units:
                count[unit] = count.get(unit, 0) + 1
    return count


NO_FOCUS_MEASURED = "none of the units the most phenotypes are linked to was measured"


def _over_share(n_focus: int, n_background: int, max_share: float) -> bool:
    """True when the focus is more than ``max_share`` of the units compared. The share is
    read as the decimal number it was written as, so that 3 of 10 is not above 0.3."""
    return n_focus > Fraction(str(max_share)) * (n_focus + n_background)


def classify_focus(units: dict, links: dict, *, fold: float, floor: float, min_background: int, max_focus_share: float, set_aside=()) -> dict:
    """Decide one gene on one route of a case with any number of phenotypes (0.2.0).

    ``links`` maps each observed phenotype to the units it is linked to. The **focus** is
    the units that the most phenotypes are linked to (every unit of a tie), counted over
    every linked unit, measured or not. The gene is scored in the measured units of the
    focus only. With one phenotype that is every measured unit it is linked to. The
    background is what it was: the measured units no phenotype is linked to, without
    ``set_aside``. A unit that fewer phenotypes point to is neither scored nor background.
    When no unit of the focus was measured, the route is not assessable: scoring the next
    best measured unit would read a minority of the phenotypes as the case.

    The scored units may be at most ``max_focus_share`` of the units compared (scored and
    background together); beyond it nothing can be called specific and the route is not
    assessable. A gene expressed in one unit only therefore scores for at most that share
    of the placements of its unit, however many phenotypes the case has.

    The result is that of ``classify`` on the scored units, with ``focus`` (the units of the
    focus, measured or not; ``n_linked`` of them were measured and scored), ``support`` (the
    phenotypes linked to each of them), ``n_phenotypes`` (the phenotypes with a linked
    unit), ``n_set_aside`` (measured units neither scored nor background) and
    ``focus_share``. It does not depend on the order of anything given."""
    usable = {unit: float(value) for unit, value in units.items() if _usable(value)}
    count = _support(links)
    top = max(count.values(), default=0)
    focus = sorted(unit for unit, n in count.items() if n == top)
    scored = [unit for unit in focus if unit in usable]
    outside = set(count) | set(set_aside)
    background = sorted(unit for unit in usable if unit not in outside)
    extra = {"focus": focus, "support": top, "n_phenotypes": sum(1 for found in links.values() if found),
             "n_set_aside": len(usable) - len(scored) - len(background),
             "focus_share": len(scored) / (len(scored) + len(background)) if scored else None}
    result = {"outcome": "not_assessable", "reason": "", "best": None, "best_value": None, "max_unlinked": None, "mean_unlinked": None,
              "n_linked": len(scored), "n_unlinked": len(background), **extra}
    if not scored:
        result["reason"] = NO_FOCUS_MEASURED
    elif len(background) < min_background:
        result["reason"] = f"fewer than {min_background} measured units outside the linked ones"
    elif _over_share(len(scored), len(background), max_focus_share):
        result["reason"] = f"the units the phenotypes point to most are more than {max_focus_share:g} of the units compared"
    else:
        compared = {unit: usable[unit] for unit in scored + background}
        result = {**classify(compared, set(scored), fold=fold, floor=floor, min_background=min_background), **extra}
        # the units a gene is scored in are the focus, which need not be every linked unit
        result["reason"] = re.sub(r"\blinked unit", "scored unit", result["reason"])
    return result


def query_plan(links: dict, universe, *, max_focus_share: float, min_background: int) -> dict | None:
    """The cell types an atlas query names for one case: the focus among ``universe`` (the
    cell types that can be asked for), and a background that grows with it: the first units
    of ``universe``, in identifier order, that no phenotype is linked to, as many as keep
    the focus within ``max_focus_share`` and at least ``min_background``. Fewer when
    ``universe`` has no more. None when no phenotype is linked to a unit of ``universe``."""
    universe = sorted(set(universe))
    count = _support(links, set(universe))
    if not count:
        return None
    top = max(count.values())
    focus = sorted(unit for unit, n in count.items() if n == top)
    share = Fraction(str(max_focus_share))
    needed = max(min_background, math.ceil(len(focus) * (1 - share) / share))
    return {"focus": focus, "background": [unit for unit in universe if unit not in count][:needed], "support": top}


def value_of(outcome: str, route: str, values: dict) -> float:
    """The value of an evidence row: the share of full support of the route's outcome; 0
    for anything but ``enriched`` and ``enhanced``. Never negative."""
    return float(values[route][outcome]) if outcome in POSITIVE else 0


def tau(values) -> float | None:
    """Specificity index: sum(1 - x_i / x_max) / (n - 1). None with fewer than two values,
    a value that is not a finite number of 0 or more, or no expression at all. Descriptive
    only: no outcome rests on it."""
    values = list(values)
    if len(values) < 2 or not all(_usable(value) for value in values):
        return None
    top = max(values)
    if top <= 0:
        return None
    return math.fsum(1 - value / top for value in values) / (len(values) - 1)


def author_celltype(name: str, prefixes: list[str]) -> str:
    """The cell-type name the name map is keyed by: the table's name without one leading
    developmental-stage prefix, whatever its case."""
    if not prefixes:
        return name
    return re.sub("|".join(f"^{re.escape(prefix)}_" for prefix in prefixes), "", name, count=1, flags=re.IGNORECASE)


def blood_status(tpm, min_tpm: float) -> str:
    """``expressed`` at or above the cut-off, ``not_expressed`` below it, ``unknown`` when
    there is no finite measurement of 0 or more."""
    if not _usable(tpm):
        return "unknown"
    return "expressed" if tpm >= min_tpm else "not_expressed"


def anatomy_link(term: str, hpo: dict, below, tissues_by_anatomy: dict, *, n_tissues: int, relations: list[str], max_climb: int, max_tissue_share: float) -> dict:
    """The tissues a phenotype is linked to through the ontologies.

    ``hpo`` maps a term to ``is_a`` (parents) and ``anatomy`` (pairs of relation and anatomy
    term from its logical definition); ``below.get(a, {a})`` gives the anatomy terms at or
    below ``a``; ``tissues_by_anatomy`` maps an anatomy term to the tissues measured there.
    The term's own anatomy is tried first, then that of its parents, one level at a time, up
    to ``max_climb`` levels: the nearest level that names a tissue decides. An anatomy term
    that covers more than ``max_tissue_share`` of the ``n_tissues`` tissues says nothing
    specific and is passed over; when a level offers only such terms the climb stops, since
    everything above is more general still.
    """
    if term not in hpo:
        return {"status": "unknown_term", "level": None, "tissues": [], "via": []}
    frontier, seen = {term}, {term}
    for level in range(max_climb + 1):
        via, general = [], False
        for current in sorted(frontier):
            for relation, anatomy in sorted(hpo[current].get("anatomy", [])):
                if relation not in relations:
                    continue
                found = sorted({tissue for node in below.get(anatomy, {anatomy}) for tissue in tissues_by_anatomy.get(node, [])})
                if not found:
                    continue
                if len(found) > max_tissue_share * n_tissues:
                    general = True
                    continue
                via.append({"hpo_id": current, "relation": relation, "anatomy_id": anatomy, "tissues": found})
        if via:
            return {"status": "linked", "level": level, "tissues": sorted({tissue for entry in via for tissue in entry["tissues"]}), "via": via}
        if general:
            return {"status": "too_general", "level": level, "tissues": [], "via": []}
        frontier = {parent for current in frontier for parent in hpo[current].get("is_a", []) if parent in hpo and parent not in seen}
        seen |= frontier
        if not frontier:
            break
    return {"status": "none", "level": None, "tissues": [], "via": []}
