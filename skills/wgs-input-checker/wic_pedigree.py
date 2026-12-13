"""The PED file (pedigree/1.0): six tab-separated columns; lines starting with '#' are comments,
as in the pipeline's own pedigree/<case>.ped, which starts with '#family_id'.

Codes (contracts/README.md, variant-calls/0.9 and pedigree/1.0, from Exomiser's PedFiles): sex 1
male, 2 female, 0 unknown; phenotype 1 unaffected, 2 affected, 0 or -9 unknown; parent 0 for none.
"""

from __future__ import annotations

import re
from pathlib import Path

COLUMNS = ("family_id", "individual_id", "paternal_id", "maternal_id", "sex", "phenotype")
_ID = re.compile(r"^[A-Za-z0-9_.\-]+$")


class PedigreeError(ValueError):
    pass


def read_ped(path: Path) -> list[dict]:
    """One dict per individual, sorted by individual_id, checked: one family, each parent an
    individual of the file, a father not female, a mother not male, no one listed twice."""
    path = Path(path)
    rows = []
    for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
        if not line.strip() or line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) != 6 or not all(_ID.match(c) for c in cols[:4]):
            raise PedigreeError(f"{path.name} line {number}: a PED line has six tab-separated columns, identifiers without spaces")
        row = dict(zip(COLUMNS, cols))
        if row["sex"] not in ("0", "1", "2"):
            raise PedigreeError(f"{path.name} line {number}: sex {row['sex']!r} is not 0, 1 or 2")
        if row["phenotype"] not in ("0", "1", "2", "-9"):
            raise PedigreeError(f"{path.name} line {number}: phenotype {row['phenotype']!r} is not 0, 1, 2 or -9")
        rows.append(row)
    if not rows:
        raise PedigreeError(f"{path.name}: no individual")
    families = sorted({r["family_id"] for r in rows})
    if len(families) != 1:
        raise PedigreeError(f"{path.name}: one family per case; the file names {families}")
    people = {}
    for row in rows:
        if row["individual_id"] in people:
            raise PedigreeError(f"{path.name}: {row['individual_id']} is listed twice")
        people[row["individual_id"]] = row
    for row in rows:
        for role, word, wrong in (("paternal_id", "father", "2"), ("maternal_id", "mother", "1")):
            parent = row[role]
            if parent == "0":
                continue
            if parent not in people:
                raise PedigreeError(f"{path.name}: the {word} {parent} of {row['individual_id']} is not an individual of the file")
            if parent == row["individual_id"]:
                raise PedigreeError(f"{path.name}: {parent} is its own {word}")
            if people[parent]["sex"] == wrong:
                raise PedigreeError(f"{path.name}: the {word} {parent} of {row['individual_id']} is recorded as {'female' if wrong == '2' else 'male'}")
    return sorted(rows, key=lambda r: r["individual_id"])


def family_id(ped: list[dict]) -> str:
    return ped[0]["family_id"]


def samples(ped: list[dict]) -> list[str]:
    return [p["individual_id"] for p in ped]


def proband(ped: list[dict], explicit: str | None = None) -> str:
    """The proband: the one named, which must be affected, or the only affected individual."""
    affected = [p["individual_id"] for p in ped if p["phenotype"] == "2"]
    if explicit is not None:
        if explicit not in samples(ped):
            raise PedigreeError(f"--proband {explicit} is not an individual of the pedigree")
        if explicit not in affected:
            raise PedigreeError(f"--proband {explicit} is not marked affected (phenotype 2)")
        return explicit
    if not affected:
        raise PedigreeError("no individual is marked affected (phenotype 2)")
    if len(affected) > 1:
        raise PedigreeError(f"several affected individuals {affected}: name the proband with --proband")
    return affected[0]


def parent_pairs(ped: list[dict]) -> set:
    """Pairs {child, parent} that the pedigree states."""
    out = set()
    for p in ped:
        for role in ("paternal_id", "maternal_id"):
            if p[role] != "0":
                out.add(frozenset((p["individual_id"], p[role])))
    return out


def trios(ped: list[dict]) -> list[tuple[str, str, str]]:
    """(child, father, mother) for each individual with both parents in the pedigree."""
    return [(p["individual_id"], p["paternal_id"], p["maternal_id"]) for p in ped if p["paternal_id"] != "0" and p["maternal_id"] != "0"]


def write_ped(ped: list[dict], path: Path) -> None:
    """Six tab-separated columns, no header line (pedigree/1.0), sorted by individual_id."""
    rows = sorted(ped, key=lambda r: r["individual_id"])
    Path(path).write_text("".join("\t".join(p[c] for c in COLUMNS) + "\n" for p in rows), encoding="utf-8")
