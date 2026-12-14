"""The rules of phenotype-expression-matcher. No file is read here.

One rule decides both routes (SKILL.md, "Algorithm"): among the measured units (cell types
of an atlas slice, or tissues of a tissue table), the gene's best unit linked to the
proband's phenotypes is compared with the units no phenotype is linked to.

- ``enriched``: at least ``fold`` times the highest unlinked unit;
- ``enhanced``: at least ``fold`` times the average of the unlinked units;
- ``none``: neither, or the best linked unit is below the detection ``floor``;
- ``not_assessable``: no linked unit was measured, or too few unlinked ones.

Every number comes from the caller, which reads it from pem_defaults.json.
"""

from __future__ import annotations

import math
import re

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
