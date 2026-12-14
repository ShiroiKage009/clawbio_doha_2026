"""Readers of the reference bundle of phenotype-expression-matcher.

A bundle is a folder with a manifest (``pem_refs.json``) and six files, each pinned by
its SHA-256: the HPO-to-cell-type table, the map from its cell-type names to Cell Ontology
terms, the HPO file with logical definitions, an anatomy ontology, a tissue expression
table and the list that gives each tissue its anatomy term. ``pem_prepare_refs.py`` builds
one from the public sources; ``demo/refs`` is a synthetic one. Every layout read here was
taken from the real file (SKILL.md, "Reference bundle").
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
from pathlib import Path

LAYOUT = "pem-refs/1"
REQUIRED_FILES = ("phenotype_celltype", "celltype_map", "hpo", "anatomy", "tissue_expression", "tissue_map")
OPTIONAL_FILES = ("tested_phenotypes",)
ENTRY_FIELDS = ("path", "sha256", "database", "release", "retrieved")
CELLTYPE_MAP_HEADER = "ctd\tauthor_celltype\tcl_id\tcl_name"


class RefsError(Exception):
    """A reference bundle or one of its files that the skill refuses; the message says why."""


def sha256_of(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _lines(path: Path) -> list[str]:
    path = Path(path)
    try:
        raw = gzip.decompress(path.read_bytes()) if path.suffix == ".gz" else path.read_bytes()
        text = raw.decode("utf-8")
    except (OSError, UnicodeDecodeError, EOFError) as error:
        raise RefsError(f"cannot read {path.name}: {error}") from error
    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    return [line[:-1] if line.endswith("\r") else line for line in lines]


def load_bundle(refs_dir: Path, manifest_name: str) -> dict:
    """Read the manifest of a bundle and check every file against its checksum."""
    refs_dir = Path(refs_dir)
    manifest_path = refs_dir / manifest_name
    if not manifest_path.is_file():
        raise RefsError(f"no reference bundle in {refs_dir.name}: {manifest_name} is missing. Build one with pem_prepare_refs.py (SKILL.md, 'Reference bundle'), "
                        "or give another folder with --refs")
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        raise RefsError(f"cannot read {manifest_name}: {error}") from error
    if not isinstance(manifest, dict) or manifest.get("layout") != LAYOUT or not isinstance(manifest.get("files"), dict):
        raise RefsError(f"{manifest_name} is not a {LAYOUT} manifest")
    files = {}
    for key in REQUIRED_FILES + OPTIONAL_FILES:
        entry = manifest["files"].get(key)
        if entry is None:
            if key in REQUIRED_FILES:
                raise RefsError(f"{manifest_name} names no {key} file")
            continue
        missing = [field for field in ENTRY_FIELDS if not isinstance(entry.get(field), str) or not entry[field]]
        if missing:
            raise RefsError(f"{manifest_name}: the {key} entry lacks {', '.join(missing)}")
        path = refs_dir / entry["path"]
        if Path(entry["path"]).name != entry["path"] or not path.is_file():
            raise RefsError(f"{manifest_name}: the {key} file {entry['path']} is not in the bundle folder")
        if sha256_of(path) != entry["sha256"]:
            raise RefsError(f"{entry['path']}: sha256 differs from {manifest_name}; the bundle was changed after it was made")
        files[key] = {**entry, "abs": path}
    return {"dir": refs_dir, "synthetic": bool(manifest.get("synthetic")), "files": files}


# ------------------------------------------------------ HPO-to-cell-type table


def _float_or_nan(text: str) -> float:
    try:
        return float(text)
    except ValueError:
        return math.nan


def read_links(path: Path, columns: list[str], q_column: str, q_max: float, estimate_column: str, estimate_above: float = 0.0) -> dict:
    """The links of the HPO-to-cell-type table and every phenotype it tested.

    The table is comma-separated with one column line. A row is significant when its ``q``
    is a number from 0 to below ``q_max``; it is a link when, in addition, its coefficient
    (``estimate_column``) is a finite number above ``estimate_above``. A significant row with
    a coefficient at or below it says the phenotype's genes are *less* specific to the cell
    type and is counted (``n_not_positive``), never a link; so is one whose coefficient
    cannot be read (``n_unusable_estimate``) and a ``q`` that is no probability
    (``n_unusable_q``). ``n_significant`` counts on ``q`` alone, as the source's paper does.
    Rows of one phenotype are returned by ascending ``q``, then by line."""
    lines = _lines(path)
    name = Path(path).name
    if not lines or lines[0] != ",".join(columns):
        raise RefsError(f"{name}: the column line is not that of the HPO-to-cell-type table ({','.join(columns)})")
    index = {column: n for n, column in enumerate(columns)}
    links: dict[str, list[dict]] = {}
    tested: set[str] = set()
    significant_phenotypes: set[str] = set()
    significant_celltypes: set[tuple[str, str]] = set()
    not_positive_phenotypes: set[str] = set()
    unusable_q = unusable_estimate = significant = not_positive = n_links = 0
    for number, line in enumerate(lines[1:], start=2):
        cells = line.split(",")
        if len(cells) != len(columns):
            raise RefsError(f"{name} line {number}: {len(cells)} fields, the column line has {len(columns)}")
        hpo_id = cells[index["hpo_id"]]
        tested.add(hpo_id)
        q = _float_or_nan(cells[index[q_column]])
        if not (math.isfinite(q) and 0 <= q <= 1):
            unusable_q += 1
            continue
        if not q < q_max:
            continue
        significant += 1
        significant_phenotypes.add(hpo_id)
        significant_celltypes.add((cells[index["ctd"]], cells[index["CellType"]]))
        estimate = _float_or_nan(cells[index[estimate_column]])
        if not math.isfinite(estimate):
            unusable_estimate += 1
        elif not estimate > estimate_above:
            not_positive += 1
            not_positive_phenotypes.add(hpo_id)
        else:
            n_links += 1
            links.setdefault(hpo_id, []).append({"ctd": cells[index["ctd"]], "celltype": cells[index["CellType"]], "q": q, "estimate": estimate, "line": line})
    for found in links.values():
        found.sort(key=lambda row: (row["q"], row["line"]))
    return {"header": lines[0], "links": links, "tested": tested, "n_rows": len(lines) - 1, "n_significant": significant, "n_significant_phenotypes": len(significant_phenotypes),
            "n_significant_celltypes": len(significant_celltypes), "n_links": n_links, "n_not_positive": not_positive, "n_not_positive_phenotypes": len(not_positive_phenotypes),
            "n_unusable_estimate": unusable_estimate, "n_unusable_q": unusable_q}


def check_cut(entry: dict, q_max: float) -> None:
    """Refuse a table that was cut below the threshold a run applies.

    ``pem_prepare_refs.py`` keeps the rows with ``q`` below a cut and writes the cut into the
    manifest entry (``kept_q_below``). A run with a looser threshold would miss the rows
    between the two without a word; a stricter one reads exactly what the full table gives."""
    kept = entry.get("kept_q_below")
    if kept is not None and q_max > kept:
        raise RefsError(f"the bundle's HPO-to-cell-type table keeps only rows with q below {kept:g}; link_q_max {q_max:g} needs a bundle built from the full table "
                        "(pem_prepare_refs.py with the same --config)")


def read_tested(path: Path) -> set[str]:
    """The phenotypes the full table tested, one identifier per line, for a bundle whose
    table was cut down to its significant rows."""
    return {line for line in _lines(path) if line}


def read_celltype_map(path: Path) -> dict:
    """(atlas, cell-type name) to Cell Ontology term, from a tab-separated copy of
    MSTExplorer's ``celltype_maps`` data frame."""
    lines = _lines(path)
    name = Path(path).name
    if not lines or lines[0] != CELLTYPE_MAP_HEADER:
        raise RefsError(f"{name}: the column line is not {CELLTYPE_MAP_HEADER!r}")
    table = {}
    for number, line in enumerate(lines[1:], start=2):
        cells = line.split("\t")
        if len(cells) != 4 or not all(cells):
            raise RefsError(f"{name} line {number}: expected four filled columns")
        key = (cells[0], cells[1])
        if key in table and table[key]["cl_id"] != cells[2]:
            raise RefsError(f"{name} line {number}: {cells[1]} of {cells[0]} is given twice, with two cell types")
        table.setdefault(key, {"cl_id": cells[2], "cl_name": cells[3], "line": line})
    return table


# ------------------------------------------------------------------ ontologies


def read_obo(path: Path) -> dict:
    """The [Term] stanzas of an OBO 1.2 file: name, parents, alternative identifiers, the
    relations of the logical definition (``intersection_of: REL TARGET``), ``part_of``-like
    relationships, and the stanza's own lines for quoting."""
    terms: dict[str, dict] = {}
    data_version = None
    current: dict | None = None
    in_term = False
    for line in _lines(path):
        if line.startswith("["):
            in_term = line == "[Term]"
            current = {"name": "", "is_a": [], "alt_id": [], "replaced_by": [], "anatomy": [], "relationship": [], "obsolete": False, "lines": []} if in_term else None
            continue
        if current is None:
            if not in_term and data_version is None and line.startswith("data-version: "):
                data_version = line[len("data-version: "):].strip()
            continue
        if not line:
            continue
        current["lines"].append(line)
        tag, _, rest = line.partition(": ")
        value = rest.split(" ! ")[0].strip()
        if tag == "id":
            terms[value] = current
        elif tag == "name":
            current["name"] = value
        elif tag in ("is_a", "alt_id", "replaced_by"):
            current[tag].append(value.split(" ")[0])
        elif tag == "is_obsolete":
            current["obsolete"] = value == "true"
        elif tag in ("intersection_of", "relationship"):
            parts = value.split(" ")
            if len(parts) >= 2:
                current["anatomy" if tag == "intersection_of" else "relationship"].append((parts[0], parts[1]))
    return {"terms": terms, "data_version": data_version}


def primary_id(term: str, terms: dict) -> str | None:
    """The current identifier of a term: itself, the term that lists it as ``alt_id``, or
    the one an obsolete term was replaced by. None when the file does not know it."""
    entry = terms.get(term)
    if entry is not None and not entry["obsolete"]:
        return term
    for identifier in sorted(terms):
        if term in terms[identifier]["alt_id"] and not terms[identifier]["obsolete"]:
            return identifier
    if entry is not None and len(entry["replaced_by"]) == 1 and entry["replaced_by"][0] in terms:
        return entry["replaced_by"][0]
    return None


class Below:
    """``get(term)``: the term and everything under it by ``is_a`` and the listed
    relationships (``part_of``) of an anatomy ontology."""

    def __init__(self, terms: dict, relations: list[str]):
        self._children: dict[str, set[str]] = {}
        for identifier, entry in terms.items():
            if entry["obsolete"]:
                continue
            parents = set(entry["is_a"]) | {target for relation, target in entry["relationship"] if relation in relations}
            for parent in parents:
                self._children.setdefault(parent, set()).add(identifier)
        self._cache: dict[str, set[str]] = {}

    def get(self, term: str, default=None) -> set[str]:
        if term not in self._cache:
            seen, stack = {term}, [term]
            while stack:
                for child in self._children.get(stack.pop(), ()):
                    if child not in seen:
                        seen.add(child)
                        stack.append(child)
            self._cache[term] = seen
        return self._cache[term]


# --------------------------------------------------------------- tissue tables


def read_tissue_map(path: Path) -> dict:
    """Tissue identifier to anatomy term, from a saved response of the GTEx Portal API
    ``dataset/tissueSiteDetail``: ``data[].tissueSiteDetailId`` and ``data[].ontologyId``."""
    name = Path(path).name
    try:
        document = json.loads(Path(path).read_text(encoding="utf-8"))
        records = document["data"]
        table = {record["tissueSiteDetailId"]: {"ontology_id": record["ontologyId"], "label": record.get("tissueSiteDetail") or record["tissueSiteDetailId"]} for record in records}
    except (OSError, json.JSONDecodeError, KeyError, TypeError) as error:
        raise RefsError(f"{name} is not a tissueSiteDetail response: {error!r}") from error
    paging = document.get("paging_info") or {}
    if paging.get("totalNumberOfItems") not in (None, len(records)) or len(table) != len(records):
        raise RefsError(f"{name}: {len(records)} records, but the response says {paging.get('totalNumberOfItems')} items; one page of a longer list, or a tissue given twice")
    return table


def _number(cell: str) -> float | None:
    try:
        value = float(cell)
    except ValueError:
        return None
    return value if math.isfinite(value) and value >= 0 else None


def read_gct(path: Path) -> dict:
    """A GCT 1.2 table of one value per gene and tissue: ``#1.2``, a line of row and column
    counts, a column line ``Name<TAB>Description<TAB>tissues...``, then one line per gene.
    Rows are keyed by ``Name`` without its version (``ENSG00000000000.12`` gives
    ``ENSG00000000000``; a name that does not end in a dot and digits is kept out of that
    key) and by ``Description``. A cell that is no finite number of 0 or more is None."""
    lines = _lines(path)
    name = Path(path).name
    if len(lines) < 3 or lines[0] != "#1.2":
        raise RefsError(f"{name}: not a GCT file of version #1.2")
    header = lines[2].split("\t")
    if header[:2] != ["Name", "Description"] or len(set(header)) != len(header):
        raise RefsError(f"{name}: the column line does not start with Name and Description, or names a column twice")
    columns = header[2:]
    counts = lines[1].split("\t")
    if counts != [str(len(lines) - 3), str(len(columns))]:
        raise RefsError(f"{name}: line 2 says {' x '.join(counts)} rows and columns, the file has {len(lines) - 3} x {len(columns)}")
    by_ensembl: dict[str, list[dict]] = {}
    by_symbol: dict[str, list[dict]] = {}
    for number, line in enumerate(lines[3:], start=4):
        cells = line.split("\t")
        if len(cells) != len(header):
            raise RefsError(f"{name} line {number}: {len(cells)} fields, the column line has {len(header)}")
        row = {"name": cells[0], "description": cells[1], "line": line, "values": {column: _number(cell) for column, cell in zip(columns, cells[2:])}}
        stem, dot, version = cells[0].rpartition(".")
        if dot and version.isascii() and version.isdigit():
            by_ensembl.setdefault(stem, []).append(row)
        by_symbol.setdefault(cells[1], []).append(row)
    return {"header": lines[2], "columns": columns, "by_ensembl": by_ensembl, "by_symbol": by_symbol, "n_rows": len(lines) - 3}
