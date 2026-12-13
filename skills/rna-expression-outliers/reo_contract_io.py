"""Reference reader, writer and validator for the monogenic interchange contracts.

The contracts are the JSON Schema files in ``schemas/`` next to this module
(PLAN.md section 6, ``contracts/README.md``). A schema says what one row or one
document holds. This module adds what a schema cannot say: how a TSV file is
laid out on disk, that numbers are finite, that a variant key is parsimonious,
a few cross-field rules, and the checks that need a second file (a quote against
the file it cites, a QC file against its pedigree, evidence rows against the base
scores). Every rule here is documented in the README.

A rule here is part of a contract, exactly as its schema is. ``RULES`` names, for
each contract, the functions and constants that belong to it; ``SHARED_RULES``
the ones behind every contract; ``TOOLING`` the ones that judge nothing. Changing
a rule is a change of its contract (README, "Versioning"). ``rule_fingerprint``
and ``schema_fingerprint`` are what ``index.json`` pins and what a skill's copy is
compared by.

Each contract has its own version (``x-contract`` in its schema, for example
``evidence-row/1.0``). A reader checks the version of the file it reads and nothing else.

A skill carries its own copy of the schemas it reads and writes (PLAN.md 5.1).
A skill that reads or writes a contract with rules of its own (``RULES``) must
also carry a copy of this file under a module name of its own, with its
``schemas/`` folder next to it: without the copy it has the schema and not the
rules. A skill whose contracts have no rule beyond the schema may carry it.
Nothing here imports from ClawBio or from a skill.

Needs ``jsonschema``; ``PyYAML`` only for ``case.yaml``.
"""

from __future__ import annotations

import ast
import calendar
import datetime
import gzip
import hashlib
import io
import json
import math
import re
from pathlib import Path
from typing import Any

import jsonschema

SCHEMA_DIR = Path(__file__).resolve().parent / "schemas"

# Definitions that mean the same thing in every schema. Each schema repeats the
# ones it uses, word for word, so that a copied schema stands alone; a test keeps
# the repeats identical.
SHARED_DEFS = (
    "case_id",
    "sample_id",
    "gene_id",
    "gene_symbol",
    "ensembl_gene_id",
    "moi",
    "variant_key",
    "contig",
    "genome_build",
    "genome_build_or_grch37",
    "date",
    "partial_date",
    "hpo_id",
    "semver",
    "sha256",
    "relative_path",
    "tier",
    "unit_interval",
)

_CONTIG = r"(?:[1-9]|1[0-9]|2[0-2]|X|Y|MT)"
_POS = r"[1-9][0-9]*"
_SEQUENCE_KEY = re.compile(rf"^(?P<contig>{_CONTIG})-(?P<pos>{_POS})-(?P<ref>[ACGTN]+)-(?P<alt>[ACGTN]+)$")
_SYMBOLIC_KEY = re.compile(rf"^(?P<contig>{_CONTIG})-(?P<pos>{_POS})-(?P<end>{_POS})-(?P<ref>[ACGTN]+)-(?P<alt><[A-Z0-9:_]+>)$")
_INTEGER = re.compile(r"^-?(?:0|[1-9][0-9]*)$")
_NUMBER = re.compile(r"^-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][-+]?[0-9]+)?$")
_ESCAPES = {"\\": "\\", "t": "\t", "n": "\n", "r": "\r"}
_UNESCAPES = {value: "\\" + key for key, value in _ESCAPES.items()}
_PRIMARY_CONTIG = re.compile(r"^(?:chr)?(?:[1-9]|1[0-9]|2[0-2]|X|Y|M|MT)$")


class ContractError(ValueError):
    """A file cannot be read as its contract at all (layout, not content)."""


# --------------------------------------------------------------------- schemas


def load_schema(name: str, schema_dir: Path | None = None) -> dict:
    """Return the schema of contract ``name`` (for example ``evidence-row``)."""
    path = Path(schema_dir or SCHEMA_DIR) / f"{name}.schema.json"
    return json.loads(path.read_text(encoding="utf-8"))


def _as_schema(schema: str | dict) -> dict:
    return load_schema(schema) if isinstance(schema, str) else schema


def _contract_name(schema: dict) -> str:
    return schema["x-contract"].split("/")[0]


def contract_of(schema: str | dict) -> str:
    """Name and version of a contract, as files state it: ``evidence-row/1.0``."""
    return _as_schema(schema)["x-contract"]


def case_key(case_id: str | None) -> str | None:
    """The case identifier as a join key: an empty string and a missing value are the same."""
    return case_id or None


# ----------------------------------------------------------------------- dates

_REDUCED_DATE = re.compile(r"^([0-9]{4})(?:-(0[1-9]|1[0-2])(?:-([0-9]{2}))?)?$")


def _date_parts(text: str) -> tuple[int, int | None, int | None]:
    match = _REDUCED_DATE.match(text) if isinstance(text, str) else None
    if not match:
        raise ContractError(f"{text!r} is not a date of the form YYYY, YYYY-MM or YYYY-MM-DD")
    year, month, day = (int(part) if part else None for part in match.groups())
    if day is not None:
        try:
            datetime.date(year, month, day)
        except ValueError as error:
            raise ContractError(f"{text!r} is not a calendar date") from error
    return year, month, day


def date_floor(text: str) -> datetime.date:
    """The first day a date can stand for: ``2019`` is 1 January 2019, ``2019-06`` is 1 June 2019.

    Use it to show that a source is later than a date (PLAN.md 7.3: a report published
    after the data release counts as new): the source's first possible day must be later.
    """
    year, month, day = _date_parts(text)
    return datetime.date(year, month or 1, day or 1)


def date_ceiling(text: str) -> datetime.date:
    """The last day a date can stand for: ``2019`` is 31 December 2019, ``2019-06`` is 30 June 2019.

    Use it to show that a source is earlier than a cut-off (the literature cut-offs of
    truth.json, PLAN.md 9.2 and 9.4): the source's last possible day must be earlier.
    """
    year, month, day = _date_parts(text)
    month = month or 12
    return datetime.date(year, month, day or calendar.monthrange(year, month)[1])


def certainly_before(earlier: str, later: str) -> bool:
    """True when every day ``earlier`` can stand for is before every day ``later`` can stand for.

    ``certainly_before("2019", "2019-06")`` is false: the first date may be from late 2019.
    A source is new to a release dated D when ``certainly_before(D, published)``; it is
    earlier literature for a cut-off C when ``certainly_before(published, C)``. A source
    with no date is neither.
    """
    return date_ceiling(earlier) < date_floor(later)


# ----------------------------------------------------------------- variant key


def parse_variant_key(key: str) -> dict | None:
    """Split a variant key into its parts, or return None if it is not one.

    Sequence alleles: ``CONTIG-POS-REF-ALT``. Symbolic alleles: ``CONTIG-POS-END-REF-<ALT>``.
    """
    if not isinstance(key, str):
        return None
    match = _SEQUENCE_KEY.match(key)
    if match:
        return {"contig": match["contig"], "pos": int(match["pos"]), "end": None, "ref": match["ref"], "alt": match["alt"], "symbolic": False}
    match = _SYMBOLIC_KEY.match(key)
    if match:
        return {"contig": match["contig"], "pos": int(match["pos"]), "end": int(match["end"]), "ref": match["ref"], "alt": match["alt"], "symbolic": True}
    return None


def variant_key_problems(key: str) -> list[str]:
    """Say why ``key`` is not a normalised variant key; an empty list means it is one.

    Checked: the format, REF differs from ALT, and the alleles are parsimonious
    (no base can be trimmed from either end while both alleles keep one base).
    Not checked, because it needs the reference sequence: that an indel is
    left-aligned and that REF matches the genome.
    """
    parts = parse_variant_key(key)
    if parts is None:
        return [f"variant key {key!r} is neither CONTIG-POS-REF-ALT nor CONTIG-POS-END-REF-<ALT>"]
    if parts["symbolic"]:
        if parts["end"] < parts["pos"]:
            return [f"variant key {key!r}: END is before POS"]
        if len(parts["ref"]) != 1:
            return [f"variant key {key!r}: a symbolic allele has a one-base REF"]
        return []
    ref, alt = parts["ref"], parts["alt"]
    if ref == alt:
        return [f"variant key {key!r}: REF equals ALT"]
    if len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        return [f"variant key {key!r}: not parsimonious, REF and ALT share their last base"]
    if len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        return [f"variant key {key!r}: not parsimonious, REF and ALT share their first base"]
    return []


# -------------------------------------------------------------------- validate


def _walk(node: Any, path: str = "$"):
    yield path, node
    if isinstance(node, dict):
        for key, value in node.items():
            yield from _walk(value, f"{path}.{key}")
    elif isinstance(node, list):
        for index, value in enumerate(node):
            yield from _walk(value, f"{path}[{index}]")


def _variant_keys_in(node: Any, path: str = "$"):
    if isinstance(node, dict):
        for key, value in node.items():
            if key == "variant_key" and isinstance(value, str):
                yield f"{path}.{key}", value
            elif key == "variant_keys" and isinstance(value, list):
                for index, item in enumerate(value):
                    if isinstance(item, str):
                        yield f"{path}.{key}[{index}]", item
            else:
                yield from _variant_keys_in(value, f"{path}.{key}")
    elif isinstance(node, list):
        for index, value in enumerate(node):
            yield from _variant_keys_in(value, f"{path}[{index}]")


def _check_case(doc: dict) -> list[str]:
    samples = [s.get("sample_id") for s in doc.get("samples", []) if isinstance(s, dict)]
    errors = []
    if doc.get("proband_id") not in samples:
        errors.append("$.proband_id: the proband is not one of the samples")
    if len(set(samples)) != len(samples):
        errors.append("$.samples: a sample_id is listed twice")
    return errors


def _check_hpo_terms(row: dict) -> list[str]:
    quote, start, end = row.get("quote"), row.get("quote_start"), row.get("quote_end")
    if isinstance(quote, str) and isinstance(start, int) and isinstance(end, int) and end - start != len(quote):
        return ["$.quote_end: quote_end minus quote_start must equal the length of the quote in characters"]
    return []


def _check_variant_calls(doc: dict) -> list[str]:
    errors = []
    paths = [f.get("path") for f in doc.get("files", []) if isinstance(f, dict)]
    if len(set(paths)) != len(paths):
        errors.append("$.files: a path is listed twice")
    kinds = [(f.get("variant_class"), f.get("selection")) for f in doc.get("files", []) if isinstance(f, dict)]
    for kind in sorted({k for k in kinds if kinds.count(k) > 1}, key=str):
        errors.append(f"$.files: two files have variant_class {kind[0]} and selection {kind[1]}; a reader could not say which one it read")
    if not any(doc.get("proband_id") in f.get("samples", []) for f in doc.get("files", []) if isinstance(f, dict)):
        errors.append("$.proband_id: the proband is in none of the files")
    return errors


_QC_KINDS_PER_SAMPLE = ("sex", "contamination", "coverage")


def _check_qc(doc: dict) -> list[str]:
    samples = doc.get("samples")
    checks = doc.get("checks")
    if not isinstance(samples, list) or not isinstance(checks, list):
        return []
    errors = []
    checks = [c for c in checks if isinstance(c, dict) and isinstance(c.get("sample_ids"), list)]
    for index, check in enumerate(checks):
        unknown = [s for s in check["sample_ids"] if s not in samples]
        if unknown:
            errors.append(f"$.checks[{index}].sample_ids: {unknown} are not among the file's samples")
    stated: dict[tuple, int] = {}
    for index, check in enumerate(checks):
        key = (check.get("check"), frozenset(map(str, check["sample_ids"])), check.get("tool"), check.get("metric"), check.get("region"), check.get("source_file"))
        if key in stated:
            errors.append(f"$.checks[{index}]: the same check, samples, tool, metric, region and source file as $.checks[{stated[key]}]: stated twice")
        stated.setdefault(key, index)
    if doc.get("overall_status") == "pass":
        for sample in samples:
            for kind in _QC_KINDS_PER_SAMPLE:
                if not any(c.get("check") == kind and c.get("status") == "pass" and sample in c["sample_ids"] for c in checks):
                    errors.append(f"$.overall_status: pass, but sample {sample} has no passed {kind} check")
        related = {frozenset(c["sample_ids"]) for c in checks if c.get("check") == "relatedness" and c.get("status") == "pass"}
        ordered = sorted(s for s in samples if isinstance(s, str))
        for i, first in enumerate(ordered):
            for second in ordered[i + 1 :]:
                if frozenset((first, second)) not in related:
                    errors.append(f"$.overall_status: pass, but the pair {first} and {second} has no passed relatedness check")
    return errors


def _is_number(value: Any) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def _check_outliers(row: dict) -> list[str]:
    """is_outlier is the result of the cut-offs the row records, in both directions."""
    name = row.get("padj_used")
    used = row.get(name) if isinstance(name, str) else None
    cutoff, called = row.get("padj_cutoff"), row.get("is_outlier")
    if not _is_number(used) or not _is_number(cutoff) or not isinstance(called, bool):
        return []
    effect, effect_cutoff = row.get("effect_size"), row.get("effect_cutoff")
    meets = used <= cutoff and (effect_cutoff is None or (_is_number(effect) and _is_number(effect_cutoff) and abs(effect) >= effect_cutoff))
    if called != meets:
        return [f"$.is_outlier: {str(called).lower()}, but the recorded cut-offs ({row['padj_used']} at most {cutoff}, absolute effect at least {effect_cutoff}) give {str(meets).lower()}"]
    return []


def _check_base_scores(row: dict) -> list[str]:
    errors = []
    release, dated_for = row.get("phenotype_data_release"), row.get("phenotype_data_date_for_release")
    if isinstance(release, str) and isinstance(dated_for, str) and release != dated_for:
        errors.append(f"$.phenotype_data_date: recorded for release {dated_for!r}, but the row's phenotype_data_release is {release!r}")
    # hiPHIVE leaves the sub-score of a source it did not run at 0. An empty list is
    # Exomiser's default, all four sources, and contradicts no score.
    sources = row.get("hiphive_sources")
    if isinstance(sources, list) and sources:
        for source, column in (("human", "human_pheno_score"), ("mouse", "mouse_pheno_score"), ("fish", "fish_pheno_score"), ("ppi", "ppi_score")):
            if source not in sources and _is_number(row.get(column)) and row[column] > 0:
                errors.append(f"$.{column}: above 0, but hiphive_sources lists the sources of the run without {source}")
    return errors


def _check_must_review(row: dict) -> list[str]:
    """The confidence intervals go with the values: none, or one per value, low end first."""
    values, intervals = row.get("values"), row.get("value_intervals")
    if not isinstance(values, list) or not isinstance(intervals, list) or not intervals:
        return []
    if len(intervals) != len(values):
        return [f"$.value_intervals: {len(intervals)} intervals for {len(values)} values"]
    for index, interval in enumerate(intervals):
        if isinstance(interval, list) and len(interval) == 2 and all(_is_number(end) for end in interval) and interval[0] > interval[1]:
            return [f"$.value_intervals[{index}]: the low end is above the high end"]
    return []


def validate(obj: Any, schema: str | dict) -> list[str]:
    """Validate one row or one document; return error messages, empty when valid."""
    schema = _as_schema(schema)
    validator = jsonschema.Draft202012Validator(schema)
    errors = [f"{error.json_path}: {error.message}" for error in sorted(validator.iter_errors(obj), key=lambda e: (e.json_path, e.message))]
    for path, value in _walk(obj):
        if isinstance(value, float) and not math.isfinite(value):
            errors.append(f"{path}: {value!r} is not a finite number")
    for path, key in _variant_keys_in(obj):
        errors.extend(f"{path}: {problem}" for problem in variant_key_problems(key))
    if isinstance(obj, dict):
        for group in schema.get("x-aligned", []):
            lengths = {name: len(obj[name]) for name in group if isinstance(obj.get(name), list)}
            if len(set(lengths.values())) > 1:
                errors.append(f"$: per-variant lists differ in length: {lengths}")
        # The rule of a contract is the function named after it; see RULES.
        check = globals().get("_check_" + _contract_name(schema).replace("-", "_"))
        if check:
            errors.extend(check(obj))
    return errors


def validate_rows(rows: list[dict], schema: str | dict) -> list[str]:
    """Validate the rows of one file, and what holds for the file as a whole.

    The file-level rules: the rows the schema's ``x-unique`` columns identify are
    unique (an empty and a missing ``case_id`` count as the same); a file holds one
    genome build (an evidence row without ``genome_build`` is GRCh38); the columns in
    ``x-constant`` have one value per case; and the rows are in the order of
    ``x-sorted-by`` where the schema has one.
    """
    schema = _as_schema(schema)
    errors = []
    for number, row in enumerate(rows, start=1):
        errors.extend(f"row {number} {message}" for message in validate(row, schema))
    if "genome_build" in schema.get("properties", {}):
        builds = sorted({row.get("genome_build", "GRCh38") for row in rows if isinstance(row, dict) and isinstance(row.get("genome_build", "GRCh38"), str)})
        if len(builds) > 1:
            errors.append(f"the file mixes genome builds: {builds}")
    dict_rows = [row for row in rows if isinstance(row, dict)]
    for column in schema.get("x-constant", []):
        by_case: dict[str | None, set[str]] = {}
        for row in dict_rows:
            by_case.setdefault(case_key(row.get("case_id")), set()).add(json.dumps(row.get(column), sort_keys=True))
        if any(len(values) > 1 for values in by_case.values()):
            errors.append(f"{column} differs between the rows of one case; one run has one value")
    if schema.get("x-sorted-by"):
        keys = [_sort_key(row, schema) for row in dict_rows]
        if keys != sorted(keys):
            errors.append(f"the rows are not in the contract's order: {', '.join(schema['x-sorted-by'])}, as plain strings")
    unique = schema.get("x-unique")
    if unique:
        seen: dict[tuple, int] = {}
        for number, row in enumerate(rows, start=1):
            if not isinstance(row, dict):
                continue
            key = tuple(json.dumps(case_key(row.get(column)) if column == "case_id" else row.get(column), sort_keys=True) for column in unique)
            if key in seen:
                errors.append(f"row {number}: same {', '.join(unique)} as row {seen[key]}")
            else:
                seen[key] = number
    return errors


def _sort_key(row: dict, schema: dict) -> tuple:
    return tuple("" if row.get(column) is None else str(row.get(column)) for column in schema["x-sorted-by"])


def sorted_rows(rows: list[dict], schema: str | dict) -> list[dict]:
    """The rows in the order the schema's ``x-sorted-by`` gives: its columns compared as
    plain strings (Unicode code points), a missing value as the empty string.

    candidates.tsv is written in this order, so that the order of the file never shows the
    rank of the base (PLAN.md 7.3)."""
    schema = _as_schema(schema)
    return sorted(rows, key=lambda row: _sort_key(row, schema))


# ------------------------------------------------------------------------- TSV


def _resolve(prop: dict, schema: dict) -> dict:
    """Reduce a property to the plain definition that says how its cell is typed."""
    while True:
        if "$ref" in prop:
            prop = schema["$defs"][prop["$ref"].rsplit("/", 1)[1]]
        elif "anyOf" in prop:
            prop = next(branch for branch in prop["anyOf"] if branch.get("type") != "null")
        else:
            return prop


def _cell_type(prop: dict, schema: dict) -> str:
    prop = _resolve(prop, schema)
    types = prop.get("type", "string")
    if isinstance(types, list):
        types = next(t for t in types if t != "null")
    return types


def _unescape(cell: str, where: str) -> str:
    if "\\" not in cell:
        return cell
    out, index = [], 0
    while index < len(cell):
        char = cell[index]
        if char == "\\":
            index += 1
            if index >= len(cell) or cell[index] not in _ESCAPES:
                raise ContractError(f"{where}: unknown escape in {cell!r}; only \\\\, \\t, \\n and \\r exist")
            out.append(_ESCAPES[cell[index]])
        else:
            out.append(char)
        index += 1
    return "".join(out)


def _scalar_from_cell(cell: str, kind: str, where: str) -> Any:
    """Convert a non-empty cell. A cell that does not fit its type stays a string, and fails validation."""
    if kind == "integer":
        return int(cell) if _INTEGER.match(cell) else cell
    if kind == "number":
        return float(cell) if _NUMBER.match(cell) else cell
    if kind == "boolean":
        return {"true": True, "false": False}.get(cell, cell)
    return _unescape(cell, where)


def _from_cell(cell: str, prop: dict, schema: dict, where: str) -> Any:
    kind = _cell_type(prop, schema)
    tsv = schema["x-tsv"]
    if kind != "array":
        return None if cell == tsv["missing"] else _scalar_from_cell(cell, kind, where)
    if cell == "":
        return []
    items = _resolve(prop, schema)["items"]
    item_kind = _cell_type(items, schema)
    values = []
    for element in cell.split(tsv["list_separator"]):
        if item_kind == "array":
            inner_kind = _cell_type(_resolve(items, schema)["items"], schema)
            if element == tsv["empty_sublist"]:
                values.append([])
            else:
                values.append([_scalar_from_cell(part, inner_kind, where) for part in element.split(tsv["sublist_separator"])])
        elif element == tsv["missing_element"]:
            values.append(None)
        else:
            values.append(_scalar_from_cell(element, item_kind, where))
    return values


def _read_text(path: Path) -> str:
    """The file's bytes as UTF-8, with no line-ending translation."""
    try:
        return Path(path).read_bytes().decode("utf-8")
    except UnicodeDecodeError as error:
        raise ContractError(f"{Path(path).name}: not UTF-8 ({error})") from error


def parse_tsv_line(line: str, schema: str | dict, where: str = "line") -> dict:
    """Read one data line of a TSV contract file into a typed row."""
    schema = _as_schema(schema)
    columns = schema["x-columns"]
    cells = line.split("\t")
    if len(cells) != len(columns):
        raise ContractError(f"{where} has {len(cells)} cells, expected {len(columns)}")
    return {name: _from_cell(cell, schema["properties"][name], schema, where) for name, cell in zip(columns, cells)}


def read_tsv(path: Path, schema: str | dict) -> list[dict]:
    """Read a TSV contract file into typed rows.

    Raises ContractError when the layout is wrong: the ``#contract=`` line, the
    header (exact names, exact order) or the number of cells in a row. Cells are
    never quoted, so a row is split on the tab and nothing else. Cell content is
    converted by the column's type and left for ``validate_rows``.
    """
    schema = _as_schema(schema)
    tsv, columns = schema["x-tsv"], schema["x-columns"]
    path = Path(path)
    lines = _read_text(path).split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    if any("\r" in line for line in lines):
        raise ContractError(f"{path.name}: carriage return found; lines end with a line feed only")
    position = 0
    if tsv["contract_line"]:
        expected = f"#contract={schema['x-contract']}"
        if not lines or lines[0] != expected:
            raise ContractError(f"{path.name}: line 1 must be {expected!r}, found {lines[0] if lines else ''!r}")
        position = 1
    if tsv["header"]:
        header = lines[position].split("\t") if len(lines) > position else []
        if header != columns:
            raise ContractError(f"{path.name}: header must be exactly {columns}, found {header}")
        position += 1
    rows = []
    for number, line in enumerate(lines[position:], start=position + 1):
        if tsv.get("comment_prefix") and line.startswith(tsv["comment_prefix"]):
            continue
        rows.append(parse_tsv_line(line, schema, f"{path.name}: line {number}"))
    return rows


def _scalar_to_cell(value: Any, where: str, forbidden: str = "") -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ContractError(f"{where}: {value!r} is not a finite number")
        return repr(value)
    if not isinstance(value, str):
        raise ContractError(f"{where}: cannot write {type(value).__name__} to a TSV cell")
    if forbidden:
        if value == "" or any(char in value for char in forbidden + "\t\n\r\\"):
            raise ContractError(f"{where}: list element {value!r} is empty or holds a separator")
        return value
    return "".join(_UNESCAPES.get(char, char) for char in value)


def _to_cell(value: Any, tsv: dict, where: str) -> str:
    if value is None:
        return tsv["missing"]
    if not isinstance(value, list):
        cell = _scalar_to_cell(value, where)
        if cell == tsv["missing"]:
            raise ContractError(f"{where}: an empty string cannot be told from a missing value")
        return cell
    separators = tsv["list_separator"] + tsv["sublist_separator"]
    elements = []
    for element in value:
        if element is None:
            elements.append(tsv["missing_element"])
        elif element == tsv["missing_element"]:
            raise ContractError(f"{where}: {tsv['missing_element']!r} is reserved for a missing list element")
        elif isinstance(element, list):
            inner = [_scalar_to_cell(part, where, separators) for part in element]
            if any(part == tsv["empty_sublist"] for part in inner):
                raise ContractError(f"{where}: {tsv['empty_sublist']!r} is reserved for an empty sub-list")
            elements.append(tsv["sublist_separator"].join(inner) if inner else tsv["empty_sublist"])
        else:
            elements.append(_scalar_to_cell(element, where, separators))
    return tsv["list_separator"].join(elements)


def write_tsv(rows: list[dict], schema: str | dict, path: Path) -> None:
    """Write typed rows as a TSV contract file, in the schema's column order.

    Raises ContractError for a value the format cannot carry (a non-finite
    number, a list element holding a separator, an unknown or missing column).
    It does not validate the rows; call ``validate_rows`` for that.
    """
    schema = _as_schema(schema)
    tsv, columns = schema["x-tsv"], schema["x-columns"]
    out = io.StringIO()
    if tsv["contract_line"]:
        out.write(f"#contract={schema['x-contract']}\n")
    if tsv["header"]:
        out.write("\t".join(columns) + "\n")
    for number, row in enumerate(rows, start=1):
        if set(row) != set(columns):
            raise ContractError(f"row {number}: columns differ from the contract: {sorted(set(row) ^ set(columns))}")
        out.write("\t".join(_to_cell(row[name], tsv, f"row {number} {name}") for name in columns) + "\n")
    Path(path).write_bytes(out.getvalue().encode("utf-8"))


# ---------------------------------------------------------------- JSON and YAML


def _no_constant(token: str):
    raise ContractError(f"{token} is not a JSON number")


def _no_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict:
    out: dict = {}
    for key, value in pairs:
        if key in out:
            raise ContractError(f"the key {key!r} is given twice")
        out[key] = value
    return out


def _loads(text: str) -> Any:
    return json.loads(text, parse_constant=_no_constant, object_pairs_hook=_no_duplicate_keys)


def read_jsonl(path: Path) -> list[dict]:
    """Read JSON lines: one JSON value per line, lines ended by a line feed.

    NaN, Infinity, a key given twice, a blank line or a broken line raise
    ContractError. Only the line feed ends a line; U+2028 and the like may
    stand inside a string.
    """
    lines = _read_text(path).split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    rows = []
    for number, line in enumerate(lines, start=1):
        try:
            rows.append(_loads(line))
        except (json.JSONDecodeError, ContractError) as error:
            raise ContractError(f"{Path(path).name} line {number}: {error}") from error
    return rows


def write_jsonl(rows: list[dict], path: Path) -> None:
    """Write JSON lines as ``read_jsonl`` reads them. A non-finite number raises ContractError."""
    out = []
    for number, row in enumerate(rows, start=1):
        try:
            out.append(json.dumps(row, ensure_ascii=False, allow_nan=False))
        except ValueError as error:
            raise ContractError(f"row {number}: {error}") from error
    Path(path).write_bytes("".join(line + "\n" for line in out).encode("utf-8"))


def read_document(path: Path) -> Any:
    """Read one JSON or YAML document. YAML dates stay strings, as the schemas expect."""
    path = Path(path)
    text = _read_text(path)
    if path.suffix in (".yaml", ".yml"):
        import yaml

        class _Loader(yaml.SafeLoader):
            def construct_mapping(self, node, deep=False):
                seen = set()
                for key_node, _ in node.value:
                    key = self.construct_object(key_node, deep=True)
                    if key in seen:
                        raise ContractError(f"{path.name}: the key {key!r} is given twice")
                    seen.add(key)
                return super().construct_mapping(node, deep)

        _Loader.yaml_implicit_resolvers = {
            first: [(tag, pattern) for tag, pattern in resolvers if tag != "tag:yaml.org,2002:timestamp"]
            for first, resolvers in yaml.SafeLoader.yaml_implicit_resolvers.items()
        }
        try:
            return yaml.load(text, Loader=_Loader)  # noqa: S506 - a SafeLoader subclass
        except yaml.YAMLError as error:
            raise ContractError(f"{path.name}: {error}") from error
    try:
        return _loads(text)
    except (json.JSONDecodeError, ContractError) as error:
        raise ContractError(f"{path.name}: {error}") from error


def validate_file(path: Path, schema: str | dict) -> list[str]:
    """Read a file by its contract's format and validate it; return error messages."""
    schema = _as_schema(schema)
    kind = schema["x-format"]
    try:
        if kind in ("tsv", "ped"):
            return validate_rows(read_tsv(path, schema), schema)
        if kind == "jsonl":
            return validate_rows(read_jsonl(path), schema)
        return validate(read_document(path), schema)
    except ContractError as error:
        return [str(error)]


# ------------------------------------------------------------ VCFs and pedigree


def sha256_of(path: Path) -> str:
    """SHA-256 of a file's bytes, as lower-case hexadecimal."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def read_vcf_header(path: Path) -> dict:
    """Return the parts of a VCF header the contract speaks about. Reads plain or gzip text."""
    opener = gzip.open if str(path).endswith((".gz", ".bgz")) else open
    header = {"fileformat": None, "contigs": [], "info": [], "format": [], "samples": None}
    with opener(path, "rt", encoding="utf-8") as handle:
        for number, line in enumerate(handle):
            line = line.rstrip("\n")
            if number == 0 and line.startswith("##fileformat="):
                header["fileformat"] = line.split("=", 1)[1]
            elif line.startswith("##contig=<"):
                match = re.search(r"[<,]ID=([^,>]+)", line)
                if match:
                    header["contigs"].append(match[1])
            elif line.startswith(("##INFO=<", "##FORMAT=<")):
                match = re.search(r"<ID=([^,>]+)", line)
                if match:
                    header["info" if line.startswith("##INFO") else "format"].append(match[1])
            elif line.startswith("#CHROM"):
                header["samples"] = line.split("\t")[9:]
                break
            elif not line.startswith("#"):
                break
    return header


def check_variant_calls(manifest_path: Path, schema_dir: Path | None = None) -> list[str]:
    """Check a variant-calls manifest, its pedigree and the headers of its VCFs.

    Paths in the manifest are relative to the manifest. Checked per VCF: the
    checksum, the ``##fileformat`` line, contig names in the ``chr`` style, the
    sample columns against the manifest and the pedigree, ``GT`` and every INFO
    and FORMAT field the manifest declares. Not checked: the records themselves.
    """
    manifest_path = Path(manifest_path)
    try:
        manifest = read_document(manifest_path)
    except ContractError as error:
        return [str(error)]
    errors = validate(manifest, load_schema("variant-calls", schema_dir))
    if errors:
        return errors
    base = manifest_path.parent
    pedigree_schema = load_schema("pedigree", schema_dir)
    pedigree_path = base / manifest["pedigree"]["path"]
    if not pedigree_path.is_file():
        return [f"pedigree {manifest['pedigree']['path']} not found"]
    if sha256_of(pedigree_path) != manifest["pedigree"]["sha256"]:
        errors.append(f"{pedigree_path.name}: sha256 differs from the manifest")
    errors.extend(f"{pedigree_path.name}: {message}" for message in validate_file(pedigree_path, pedigree_schema))
    if errors:
        return errors
    people = {row["individual_id"]: row for row in read_tsv(pedigree_path, pedigree_schema)}
    proband = people.get(manifest["proband_id"])
    if proband is None:
        errors.append(f"{pedigree_path.name}: proband {manifest['proband_id']} is not in the pedigree")
    elif proband["phenotype"] != "2":
        errors.append(f"{pedigree_path.name}: proband {manifest['proband_id']} is not marked affected")
    for entry in manifest["files"]:
        name = entry["path"]
        path = base / name
        if not path.is_file():
            errors.append(f"{name}: not found")
            continue
        if sha256_of(path) != entry["sha256"]:
            errors.append(f"{name}: sha256 differs from the manifest")
        header = read_vcf_header(path)
        if not header["fileformat"]:
            errors.append(f"{name}: first line is not ##fileformat=")
        if not header["contigs"]:
            errors.append(f"{name}: no ##contig lines")
        bare = [c for c in header["contigs"] if _PRIMARY_CONTIG.match(c) and not c.startswith("chr")]
        if bare or "chrMT" in header["contigs"]:
            errors.append(f"{name}: contigs must be named chr1 to chr22, chrX, chrY and chrM; found {bare or ['chrMT']}")
        if header["samples"] is None:
            errors.append(f"{name}: no #CHROM line")
        else:
            if sorted(header["samples"]) != sorted(entry["samples"]):
                errors.append(f"{name}: sample columns {header['samples']} differ from the manifest {entry['samples']}")
            unknown = [s for s in header["samples"] if s not in people]
            if unknown:
                errors.append(f"{name}: samples {unknown} are not in the pedigree")
        for kind, required in (("format", ["GT"] + entry["format_fields"]), ("info", entry["info_fields"])):
            missing = [field for field in required if field not in header[kind]]
            if missing:
                errors.append(f"{name}: header declares no {kind.upper()} field {missing}")
    return errors


# ------------------------------------------------------ checks across two files


def check_hpo_quotes(rows: list[dict], report_path: Path) -> list[str]:
    """Check the quotes of hpo-terms rows against the report they name.

    Offsets count Unicode code points in the report's bytes decoded as UTF-8,
    with no line-ending translation and no normalisation. A row is checked when
    it has a quote; its ``report_sha256`` must be this file's.
    """
    data = Path(report_path).read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as error:
        return [f"{Path(report_path).name}: not UTF-8 ({error})"]
    errors = []
    for number, row in enumerate(rows, start=1):
        quote = row.get("quote")
        if quote is None:
            continue
        if row.get("report_sha256") != digest:
            errors.append(f"row {number}: report_sha256 is not the checksum of {Path(report_path).name}")
        elif text[row["quote_start"] : row["quote_end"]] != quote:
            errors.append(f"row {number}: the report does not hold the quote at {row['quote_start']}..{row['quote_end']}")
    return errors


def check_qc(qc_path: Path, pedigree_path: Path, schema_dir: Path | None = None) -> list[str]:
    """Validate a QC file and check that its samples are the individuals of the pedigree."""
    try:
        doc = read_document(qc_path)
    except ContractError as error:
        return [str(error)]
    errors = validate(doc, load_schema("qc", schema_dir))
    pedigree_schema = load_schema("pedigree", schema_dir)
    errors.extend(f"{Path(pedigree_path).name}: {message}" for message in validate_file(pedigree_path, pedigree_schema))
    if errors:
        return errors
    people = {row["individual_id"] for row in read_tsv(pedigree_path, pedigree_schema)}
    samples = set(doc["samples"])
    if people - samples:
        errors.append(f"{Path(qc_path).name}: individuals of the pedigree with no QC: {sorted(people - samples)}")
    if samples - people:
        errors.append(f"{Path(qc_path).name}: samples that are not in the pedigree: {sorted(samples - people)}")
    return errors


def check_atlas_slice(manifest_path: Path, schema_dir: Path | None = None) -> list[str]:
    """Validate an atlas-slice manifest and compare the slice file's size and checksum with it.

    The contents of the ``.h5ad`` file are not opened here: that needs a library this
    module does not depend on. The reader of the slice compares counts and columns.
    """
    manifest_path = Path(manifest_path)
    try:
        manifest = read_document(manifest_path)
    except ContractError as error:
        return [str(error)]
    errors = validate(manifest, load_schema("atlas-slice", schema_dir))
    if errors:
        return errors
    name = manifest["file"]["path"]
    path = manifest_path.parent / name
    if not path.is_file():
        return [f"{name}: not found"]
    if path.stat().st_size != manifest["file"]["bytes"]:
        errors.append(f"{name}: {path.stat().st_size} bytes, the manifest says {manifest['file']['bytes']}")
    if sha256_of(path) != manifest["file"]["sha256"]:
        errors.append(f"{name}: sha256 differs from the manifest")
    return errors


def canonical_json(value: Any) -> str:
    """The JSON text a file source quotes for a value of a JSON contract file: keys sorted,
    no spaces, non-ASCII characters as they are."""
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)


def _resolve_pointer(document: Any, pointer: str) -> Any:
    """The value at a JSON pointer (RFC 6901); raises ContractError when there is none."""
    node = document
    if pointer == "":
        return node
    if not pointer.startswith("/"):
        raise ContractError(f"{pointer!r} is not a JSON pointer")
    for token in pointer[1:].split("/"):
        token = token.replace("~1", "/").replace("~0", "~")
        if isinstance(node, dict) and token in node:
            node = node[token]
        elif isinstance(node, list) and _INTEGER.match(token) and not token.startswith("-") and int(token) < len(node):
            node = node[int(token)]
        else:
            raise ContractError(f"nothing at {pointer!r}")
    return node


# Rules of the candidates table for an evidence row that cites it.


def _candidate_gene_ids(row: dict, candidate_rows: list[dict]) -> set[str]:
    """The identifiers another table may list the row's gene under: the row's own, and the
    Ensembl identifier on the candidates lines of that gene."""
    identifiers = {row.get("gene_id")} | {c.get("ensembl_gene_id") for c in candidate_rows if c.get("gene_id") == row.get("gene_id")}
    identifiers.discard(None)
    return identifiers


def check_splice_prediction(row: dict, candidate_rows: list[dict], schema_dir: Path | None = None) -> list[str]:
    """Check the tag ``splice_prediction`` of an evidence row against rows of candidates.tsv.

    The row records, in ``splice_cutoff``, the splice score it compared and the cut-off its
    producer applied. The row names at least one variant, and for every variant it names one
    of the given candidates rows must be of the row's case and gene and that variant, and
    carry that score at or above the cut-off: a prediction for one variant says nothing of
    another. A score of zero, a missing score (which is "not scored", never "no effect
    predicted"), or a column the candidates table does not mark as a splice score supports
    nothing. The support rule of the candidates table gives this the lines the row cites; the
    integrator, which reads candidates.tsv, can give it the whole file and compare the
    recorded cut-off with a floor of its own.
    """
    if "splice_prediction" not in (row.get("basis") or []):
        return []
    row_id = row.get("evidence_id")
    recorded = row.get("splice_cutoff") or {}
    name, cutoff = recorded.get("score_name"), recorded.get("cutoff")
    schema = load_schema("candidates", schema_dir)
    if not isinstance(name, str) or not schema["properties"].get(name, {}).get("x-splice-score"):
        return [f"{row_id}: splice_cutoff names {name!r}, which is not a splice score column of the candidates table"]
    if not _is_number(cutoff) or cutoff <= 0:
        return [f"{row_id}: splice_cutoff records no cut-off above zero"]
    case, variants = case_key(row.get("case_id")), row.get("variant_keys") or []
    if not variants:
        return [f"{row_id}: tagged splice_prediction, but the row names no variant"]
    own = [c for c in candidate_rows if c.get("gene_id") == row.get("gene_id") and case_key(c.get("case_id")) == case]
    return [
        f"{row_id}: tagged splice_prediction, but no given line of the candidates table is the row's variant {variant} with {name} of at least {cutoff}"
        for variant in variants
        if not any(c.get("variant_key") == variant and _is_number(c.get(name)) and c[name] >= cutoff for c in own)
    ]


def _candidates_support(row: dict, cited: list[dict], context: dict) -> list[str]:
    """What an evidence row needs from the lines of the candidates table it cites: the splice
    prediction it is tagged with."""
    return check_splice_prediction(row, [citation["line"] for citation in cited if citation["line"] is not None], context["schema_dir"])


# Rules of the outlier table for an evidence row that cites it.

_OUTLIER_TAG_KIND = {"rna_splicing_outlier": "splicing", "rna_expression_outlier": "expression", "rna_allelic_outlier": "allelic"}
# What a positive evidence row records of the line it cites, and the column it is copied from:
# how the outlier was called. The evidence row has names of its own, so that a column of this
# table can be renamed without touching the evidence-row contract.
_OUTLIER_CALL_FIELDS = {"p_statistic": "padj_used", "p_at_most": "padj_cutoff", "effect_statistic": "effect_metric", "effect_at_least": "effect_cutoff"}


def _outlier_gene_ids(line: dict) -> set[str]:
    return {value for value in (line.get("gene_id"), line.get("ensembl_gene_id")) if value}


def _outlier_table(context: dict) -> tuple[list[dict], list[str]]:
    """Every line of the outlier tables a row cites, and what could not be read of them. A
    file is read once per check."""
    table: list[dict] = []
    unread: list[str] = []
    for name, held in sorted(context["files"].items()):
        key = ("outliers", name)
        if key not in context["memo"]:
            rows, problems = [], []
            for number, text in enumerate(held["lines"], start=1):
                try:
                    rows.append(parse_tsv_line(text, context["schema"], f"{name} row {number}"))
                except ContractError as error:
                    problems.append(str(error))
            context["memo"][key] = (rows, problems)
        table.extend(context["memo"][key][0])
        unread.extend(context["memo"][key][1])
    return table, unread


def _outliers_support(row: dict, cited: list[dict], context: dict) -> list[str]:
    """What an RNA row with a non-zero value needs from the outlier table it cites.

    Every cited line must be valid by the table's schema before it is used, so a call
    written as anything but ``true`` or ``false`` is no call.

    For evidence: for each called-outlier tag of the row, a cited line of the proband that
    is a called outlier of that kind in the row's gene; and the entry of the row's
    ``call_cutoffs`` for that tag holds the cut-offs of every such line.

    Against: a cited splicing line of the proband, mapped to the gene's identifier and not
    called, that meets every read-support cut-off the row records, each on a column the
    table marks with that scope, and at least one of them at gene level; and no line of the
    proband anywhere in the cited tables, under the gene's identifier, its symbol or another
    name the tool gives, that is a called outlier or does not say whether it is one. A table
    with a line that cannot be read shows nothing. A line that is not mapped matches by
    symbol for evidence only. An expression or allelic test that was not called says nothing
    about splicing.
    """
    value = row.get("value")
    if row.get("line") != "observed_outlier" or not _is_number(value) or value == 0:
        return []
    schema = context["schema"]
    row_id, symbol = row.get("evidence_id"), row.get("gene_symbol")
    lines = [citation["line"] for citation in cited if citation["line"] is not None]
    for line in lines:
        problems = validate(line, schema)
        if problems:
            return [f"{row_id}: a cited line of the outlier table is not valid and supports nothing: {problems[0]}"]
    gene_ids = _candidate_gene_ids(row, [citation["line"] for citation in context["cited"].get("candidates", []) if citation["line"] is not None])

    def by_identifier(line: dict) -> bool:
        return line.get("gene_mapped") is True and bool(_outlier_gene_ids(line) & gene_ids)

    def by_symbol(line: dict) -> bool:
        return line.get("gene_mapped") is False and bool(symbol) and line.get("gene_symbol") == symbol

    def named(line: dict) -> bool:
        return bool(symbol) and (line.get("gene_symbol") == symbol or symbol in (line.get("other_gene_names") or []))

    def recorded_call(entry: dict) -> tuple:
        return tuple(entry.get(field) for field in _OUTLIER_CALL_FIELDS)

    def call_of(line: dict) -> tuple:
        return tuple(line.get(column) for column in _OUTLIER_CALL_FIELDS.values())

    proband = [line for line in lines if line["sample_role"] == "proband"]
    if value > 0:
        errors = []
        recorded = [entry for entry in row.get("call_cutoffs") or [] if isinstance(entry, dict)]
        for tag in sorted(tag for tag in row.get("basis") or [] if tag in _OUTLIER_TAG_KIND):
            kind = _OUTLIER_TAG_KIND[tag]
            called = [line for line in proband if (by_identifier(line) or by_symbol(line)) and line["is_outlier"] is True and line["outlier_type"] == kind]
            entries = [entry for entry in recorded if entry.get("tag") == tag]
            if not called:
                errors.append(f"{row_id}: no cited line of the outlier table is a called {kind} outlier of {symbol} in the proband's sample")
            elif len(entries) != 1:
                errors.append(f"{row_id}: call_cutoffs has {len(entries)} entries for {tag}; the cut-offs of each call are recorded once")
            elif any(call_of(line) != recorded_call(entries[0]) for line in called):
                errors.append(f"{row_id}: call_cutoffs for {tag} are not the cut-offs of the cited {kind} line of the outlier table")
        return errors
    tested = [line for line in proband if by_identifier(line) and line["is_outlier"] is False and line["outlier_type"] == "splicing"]
    if not tested:
        return [f"{row_id}: no cited line of the outlier table is a splicing test of {symbol} in the proband's sample that was not called, on a line mapped to the gene's identifier"]
    entries = [entry for entry in row.get("read_support") or [] if isinstance(entry, dict)]
    for entry in entries:
        if schema["properties"].get(entry.get("statistic"), {}).get("x-read-support") != entry.get("scope"):
            return [f"{row_id}: read_support names {entry.get('statistic')!r} as {entry.get('scope')}-level read support, which the outlier table does not say it is"]
    if not any(entry.get("scope") == "gene" for entry in entries):
        return [f"{row_id}: read_support records no gene-level statistic; reads on one junction do not show that the gene is covered"]

    def meets(line: dict) -> bool:
        return all(_is_number(line.get(entry["statistic"])) and _is_number(entry.get("cutoff")) and line[entry["statistic"]] >= entry["cutoff"] for entry in entries)

    if not any(meets(line) for line in tested):
        return [f"{row_id}: no cited splicing test of {symbol} meets every read-support cut-off the row records; the gene is not shown to be covered"]
    table, unread = _outlier_table(context)
    if unread:
        return [f"{row_id}: the outlier table cannot be read in full ({unread[0]}), so it does not show that nothing was called in {symbol}"]
    case = case_key(row.get("case_id"))
    for other in table:
        if other.get("sample_role") != "proband" or other.get("is_outlier") is False or case_key(other.get("case_id")) != case:
            continue
        if _outlier_gene_ids(other) & gene_ids or named(other):
            if other.get("is_outlier") is True:
                return [f"{row_id}: the outlier table holds a called {other.get('outlier_type')} outlier of the proband in {symbol}"]
            return [f"{row_id}: the outlier table holds a line of the proband in {symbol} that does not say whether it is an outlier"]
    return []


# Rule of the atlas slice manifest for an evidence row that cites it.


def _atlas_slice_support(row: dict, cited: list[dict], context: dict) -> list[str]:
    """A counted expression row that cites the manifest pins the slice file: it cites the
    manifest's ``/file``, which holds the checksum of the slice. Any other value of the
    manifest does not say which file was measured."""
    if row.get("line") != "celltype_match" or not row.get("value") or not cited:
        return []
    if not any(citation["pointer"] == "/file" for citation in cited):
        return [f"{row.get('evidence_id')}: the row cites the atlas slice manifest, but not its /file entry, which pins the slice by checksum"]
    return []


def check_file_sources(rows: list[dict], files: dict[str, Path], schema_dir: Path | None = None) -> list[str]:
    """Check the ``file`` and ``public_table`` sources of evidence rows against the files.

    ``files`` maps a file name, as a source's ``id`` gives it, to where the file is. The
    producing skill runs this before it writes ``verified: true``; the integrator does not
    hold the cited files and relies on the flag.

    For every ``file`` source: the file was given, its SHA-256 is the source's, it states
    the source's contract, and this reader has the schema of that contract. A TSV file is
    cited by one whole data line, a JSON file by a JSON pointer, the quote being
    ``canonical_json`` of the value there. The cited line, or the cited JSON document, is
    of the row's case and genome build where it has them, except that a line of a reference
    table (``x-reference-table``) made outside a case may be cited by any case.

    For every ``public_table`` source, a line of a public tab-separated table that no
    contract describes: the file was given, its SHA-256 is the source's, the quote is a
    whole line of it, the header, where the source gives one, is a whole line above the
    quoted one, and one cell of the quoted line is the row's gene: its symbol, its
    identifier, or the Ensembl identifier on a candidates line the row also cites. A cell
    that is such an Ensembl identifier followed by a dot and a version number names the
    gene too; a symbol with a suffix does not. A file that states a contract is not a
    public table: it is cited as a ``file`` source, by the rules of its contract.

    What a row needs from the files of one contract beyond the quote is decided by that
    contract's support rule: the function of this module named after the contract,
    ``_<contract>_support`` with underscores for hyphens, where the contract has one. A
    support rule is a rule of its own contract (``RULES``) and changes with it. It is
    called for each row that cites a file of its contract, and for no other row: a reader
    needs the schema of a contract, and the rule of a contract, only for the rows that cite
    it, so a skill checks its own rows with its own schemas. Where a row cites several
    contracts, their rules are called in the order of the contracts' names. The call is
    ``rule(row, cited, context)``, and it returns error messages:

    - ``cited``: the row's sources that cite a file of that contract and passed the checks
      above, in the row's order; never empty. Each is a dict with ``file``, the file's name; ``line``,
      the quoted line as a typed row, or None for a pointer; ``pointer`` and ``value``, the
      pointer and the value at it, or None for a line.
    - ``context``: a dict with ``schema``, the contract's schema; ``schema_dir``, as given
      here; ``files``, for each file of the contract that the row cites, its name mapped to
      a dict with ``lines`` (every data line, as text) and ``document`` (the parsed JSON,
      or None); ``cited``, the lists described above for every contract, by contract name;
      and ``memo``, a dict that lasts for one call of this function, in which a rule may
      keep what it worked out from a file.

    Nothing that cannot be checked passes: a file that was not given, a cited contract this
    reader has no schema for and a line that cannot be read are all errors. A source that
    failed is not handed to a support rule; its error stands. That a counted row cites the
    contract its tags need is said by the evidence-row schema, which the caller validates
    the row against. A header-only table, a run without the splicing module, a gene that
    was never tested, or a row of another sample or case therefore supports no RNA evidence.
    """
    errors: list[str] = []
    cache: dict[str, dict] = {}
    schemas: dict[str, dict | None] = {}
    memo: dict = {}

    def schema_of(name: str) -> dict | None:
        if name not in schemas:
            try:
                schemas[name] = load_schema(name, schema_dir)
            except (OSError, ValueError):
                schemas[name] = None
        return schemas[name]

    def load(name: str) -> dict:
        if name not in cache:
            path = Path(files[name])
            text = _read_text(path)
            every = [line[:-1] if line.endswith("\r") else line for line in text.split("\n")]
            info: dict = {"sha256": sha256_of(path), "contract": None, "lines": [], "document": None, "every_line": every}
            if text.startswith("#contract="):
                lines = text.split("\n")
                if lines and lines[-1] == "":
                    lines.pop()
                info.update(contract=lines[0][len("#contract=") :], lines=lines[2:])
            else:
                try:
                    document = _loads(text)
                except (json.JSONDecodeError, ContractError):
                    document = None
                if isinstance(document, dict) and isinstance(document.get("contract"), str):
                    info.update(contract=document["contract"], document=document)
            cache[name] = info
        return cache[name]

    suffix = "_support"
    rules = {name[1 : -len(suffix)].replace("_", "-"): rule for name, rule in sorted(globals().items()) if name.startswith("_") and name.endswith(suffix) and callable(rule)}

    for row in rows:
        row_id = row.get("evidence_id")
        row_case = case_key(row.get("case_id"))
        row_build = row.get("genome_build") or "GRCh38"
        cited: dict[str, list[dict]] = {}
        held: dict[str, dict[str, dict]] = {}
        table_lines: list[tuple[str, str, str]] = []
        for index, source in enumerate(row.get("sources") or []):
            kind = source.get("type")
            if kind not in ("file", "public_table"):
                continue
            where = f"{row_id} sources[{index}]"
            name = source.get("id")
            if name not in files:
                errors.append(f"{where}: the file {name} was not given, so the quote cannot be checked")
                continue
            info = load(name)
            if info["sha256"] != source.get("sha256"):
                errors.append(f"{where}: sha256 is not that of {name}")
                continue
            if kind == "public_table":
                every, quote, header = info["every_line"], source.get("quote"), source.get("header")
                if info["contract"] is not None:
                    errors.append(f"{where}: {name} states the contract {info['contract']}; a contract file is cited as a file source, not as a public table")
                elif quote not in every:
                    errors.append(f"{where}: the quote is not a line of {name}")
                elif header is not None and (header not in every or every.index(header) >= every.index(quote)):
                    errors.append(f"{where}: the header is not a line of {name} above the quoted line")
                else:
                    table_lines.append((where, name, quote))
                continue
            if info["contract"] is None or info["contract"] != source.get("contract"):
                errors.append(f"{where}: {name} states the contract {info['contract']}, the source {source.get('contract')}")
                continue
            contract_name = info["contract"].split("/")[0]
            schema = schema_of(contract_name)
            if schema is None:
                errors.append(f"{where}: this reader has no schema for {info['contract']}, so the source cannot be checked")
                continue
            if info["contract"] != schema["x-contract"]:
                errors.append(f"{where}: {name} is {info['contract']}, this reader carries {schema['x-contract']}")
                continue
            citation = {"file": name, "line": None, "pointer": None, "value": None}
            if source.get("pointer") is not None:
                if info["document"] is None:
                    errors.append(f"{where}: {name} is not a JSON file, so it cannot be cited by a pointer")
                    continue
                try:
                    citation["value"] = _resolve_pointer(info["document"], source["pointer"])
                except ContractError as error:
                    errors.append(f"{where}: {name}: {error}")
                    continue
                if canonical_json(citation["value"]) != source.get("quote"):
                    errors.append(f"{where}: the quote is not the value at {source['pointer']} of {name}")
                    continue
                citation["pointer"] = source["pointer"]
                holder, what = info["document"], name
            else:
                if source.get("quote") not in info["lines"]:
                    errors.append(f"{where}: the quote is not a line of {name}")
                    continue
                if "x-columns" not in schema:
                    errors.append(f"{where}: {info['contract']} is not a table, so {name} cannot be cited by a line")
                    continue
                try:
                    citation["line"] = parse_tsv_line(source["quote"], schema, where)
                except ContractError as error:
                    errors.append(f"{where}: the cited line of {name} cannot be read: {error}")
                    continue
                holder, what = citation["line"], "the cited line"
            shared_reference = bool(schema.get("x-reference-table")) and case_key(holder.get("case_id")) is None
            if "case_id" in holder and case_key(holder["case_id"]) != row_case and not shared_reference:
                errors.append(f"{where}: {what} belongs to case {holder['case_id']}, the row to case {row.get('case_id')}")
                continue
            if "genome_build" in holder and holder["genome_build"] != row_build:
                errors.append(f"{where}: {what} is on genome build {holder['genome_build']}, the row on {row_build}")
                continue
            cited.setdefault(contract_name, []).append(citation)
            held.setdefault(contract_name, {})[name] = {"lines": info["lines"], "document": info["document"]}

        for contract, rule in rules.items():
            if contract in cited:
                context = {"schema": schema_of(contract), "schema_dir": schema_dir, "files": held[contract], "cited": cited, "memo": memo}
                errors.extend(rule(row, cited[contract], context))

        if table_lines:
            identifiers = _candidate_gene_ids(row, [citation["line"] for citation in cited.get("candidates", []) if citation["line"] is not None])
            identifiers -= {None, ""}
            genes = identifiers | ({row["gene_symbol"]} if row.get("gene_symbol") else set())
            ensembl = {identifier for identifier in identifiers if identifier.startswith("ENSG")}
            for where, name, quote in table_lines:
                cells = set(quote.split("\t"))
                # ENSG00000000000.12 is the gene ENSG00000000000 in one release of its annotation.
                versioned = {stem for stem, dot, version in (cell.rpartition(".") for cell in cells) if dot and version.isascii() and version.isdigit()}
                if not genes & cells and not ensembl & versioned:
                    errors.append(f"{where}: no cell of the quoted line of {name} is the row's gene, by its symbol or by an identifier the row or a cited candidates line gives")
    return errors


# ------------------------------------------------- joining evidence to the base


def _one_build(rows: list[dict], what: str) -> str | None:
    builds = sorted({row.get("genome_build") or "GRCh38" for row in rows})
    if len(builds) > 1:
        raise ContractError(f"{what} mix genome builds: {builds}")
    return builds[0] if builds else None


def join_evidence_to_base(evidence_rows: list[dict], base_rows: list[dict]) -> list[dict]:
    """Say, for each evidence row, which rows of base_scores.tsv it applies to.

    The rules, which the README states too:

    1. One genome build. Evidence rows without ``genome_build`` are GRCh38. Mixed
       builds, within either file or between the two, raise ContractError.
    2. Same case: ``case_id`` equal, an empty string and a missing value being the same.
    3. Same gene: ``gene_id`` equal. A base row without a ``gene_id`` joins nothing.
    4. Same mode: ``moi`` equal, or ``ANY`` on either side. Evidence gathered for any mode
       applies to every mode of the gene; a base scored without modes takes evidence of
       any mode.
    5. Variants: a row with ``variant_keys`` applies to a base row that shares at least
       one of them, and only the shared ones are joined. A row without ``variant_keys``
       is gene-level and applies to every base row that passed rules 2 to 4.

    Returns one dict per evidence row, in order: ``evidence_id``; ``base_rows``, the
    indices of the base rows it applies to; ``variant_keys``, the shared keys; and
    ``status``: ``joined``, or the first rule that left nothing, ``other_case``,
    ``no_base_row_for_gene``, ``no_base_row_for_mode`` or ``variant_not_in_base_row``.
    A row that is not joined is reported and not scored.
    """
    evidence_build = _one_build(evidence_rows, "the evidence rows")
    base_build = _one_build(base_rows, "the base rows")
    if evidence_build and base_build and evidence_build != base_build:
        raise ContractError(f"the evidence rows are {evidence_build} and the base rows {base_build}")
    joins = []
    for row in evidence_rows:
        indexed = list(enumerate(base_rows))
        same_case = [(i, b) for i, b in indexed if case_key(b.get("case_id")) == case_key(row.get("case_id"))]
        same_gene = [(i, b) for i, b in same_case if b.get("gene_id") and b["gene_id"] == row.get("gene_id")]
        same_mode = [(i, b) for i, b in same_gene if "ANY" in (b.get("moi"), row.get("moi")) or b.get("moi") == row.get("moi")]
        keys = row.get("variant_keys") or []
        same_variant = [(i, b) for i, b in same_mode if not keys or set(keys) & set(b.get("variant_keys") or [])]
        if same_variant:
            status = "joined"
        elif same_mode:
            status = "variant_not_in_base_row"
        elif same_gene:
            status = "no_base_row_for_mode"
        elif same_case:
            status = "no_base_row_for_gene"
        else:
            status = "other_case" if base_rows else "no_base_row_for_gene"
        shared = [key for key in keys if any(key in (b.get("variant_keys") or []) for _, b in same_variant)]
        joins.append({"evidence_id": row.get("evidence_id"), "status": status, "base_rows": [i for i, _ in same_variant], "variant_keys": shared})
    return joins


def missing_evidence(candidate_rows: list[dict], evidence_rows: list[dict], lines: list[str], schema_dir: Path | None = None) -> list[dict]:
    """List what the evidence file does not cover of the candidates it was written for.

    A producer writes at least one row for every candidate (case, gene, mode) and every
    line it is responsible for: value 0 when it looked and found nothing, ``assessable``
    false when it could not look. On the variant-level lines (``x-variant-level-lines``
    of the evidence-row schema) a row covers the variants in its ``variant_keys``, so every
    candidate variant needs a row that names it; a candidate without a variant needs any
    row of its gene on the line. A combination this function returns was therefore never
    examined, or the file is incomplete; it is not a zero. Modes match as in
    ``join_evidence_to_base``: equal, or ``ANY`` on either side.

    Returns dicts with ``case_id``, ``gene_id``, ``gene_symbol``, ``moi``, ``line`` and
    ``variant_key`` (None on gene-level lines and for a candidate without a variant).
    """
    variant_level = set(load_schema("evidence-row", schema_dir).get("x-variant-level-lines", []))
    candidates: dict[tuple, dict] = {}
    for row in candidate_rows:
        key = (case_key(row.get("case_id")), row.get("gene_id"), row.get("moi"))
        entry = candidates.setdefault(key, {"gene_symbol": row.get("gene_symbol"), "variants": []})
        if row.get("variant_key") and row["variant_key"] not in entry["variants"]:
            entry["variants"].append(row["variant_key"])
    gaps = []
    for (case, gene, moi), entry in candidates.items():
        for line in lines:
            own = [
                e
                for e in evidence_rows
                if e.get("line") == line and case_key(e.get("case_id")) == case and e.get("gene_id") == gene and ("ANY" in (moi, e.get("moi")) or e.get("moi") == moi)
            ]
            gap = {"case_id": case, "gene_id": gene, "gene_symbol": entry["gene_symbol"], "moi": moi, "line": line}
            if line in variant_level and entry["variants"]:
                named = {key for e in own for key in e.get("variant_keys") or []}
                gaps.extend({**gap, "variant_key": variant} for variant in entry["variants"] if variant not in named)
            elif not own:
                gaps.append({**gap, "variant_key": None})
    return gaps


def variant_facts(base_row: dict, variant_key: str) -> dict | None:
    """What a base score row holds about one of its contributing variants, or None if the
    variant is not among them.

    The per-variant lists of base_scores.tsv are aligned with ``variant_keys``; this reads
    each at the variant's position. ``acmg_criteria`` adds the ACMG criteria without their
    strength (``PM5_Supporting`` becomes ``PM5``), which is what the overlap rules of
    PLAN.md 7.3 ask about.
    """
    keys = base_row.get("variant_keys") or []
    if variant_key not in keys:
        return None
    position = keys.index(variant_key)
    facts = {"variant_key": variant_key}
    for column in ("acmg_classification", "acmg_evidence", "clinvar_whitelist", "clinvar_variation_id", "clinvar_interpretation", "clinvar_star_rating", "genmod_rank_score"):
        facts[column] = base_row[column][position]
    facts["acmg_criteria"] = [criterion.split("_")[0] for criterion in facts["acmg_evidence"]]
    return facts


def genmod_rank_score(value: str | None, family_id: str) -> float | None:
    """Return the family's rank score from the INFO ``RankScore`` value GENMOD writes.

    GENMOD declares the tag ``Number=.``, ``Type=String``, "The rank score for this
    variant in this family. family_id:rank_score.": one ``family_id:rank_score`` entry
    per family, separated by commas. Returns ``None`` when the tag is absent or has
    no entry for this family, so that another family's score (or the tag of the same
    name Stranger writes, ``1:10``) is never read as this family's. A value that is
    not in that form, is not a finite number, or names the family twice raises
    ``ContractError``.
    """
    if value is None:
        return None
    found = []
    for entry in str(value).split(","):
        family, colon, score = entry.rpartition(":")
        if not colon or not family or not _NUMBER.match(score):
            raise ContractError(f"RankScore entry {entry!r} is not family_id:rank_score")
        if family == family_id:
            found.append(float(score))
    if len(found) > 1:
        raise ContractError(f"RankScore names the family {family_id} {len(found)} times")
    return found[0] if found else None


def base_took_human_data(base_row: dict) -> bool:
    """Whether the base score of this row rests on human disease data for the gene: the row
    has a human phenotype score above zero; or it has a disease in ``disease_ids`` and the
    run used the human source. The run used it when ``hiphive_sources`` lists ``human`` and
    when the list is empty: an empty list is Exomiser's default, all four sources, which is
    what an analysis file with an empty ``hiPhivePrioritiser`` step runs. Only a list that
    names sources and leaves ``human`` out says that the human source was not used.

    PLAN.md 7.3 lets line 3 count 'only reports that Exomiser's data release lacks'. A report
    older than the release can be in the base only if the base took human data for the gene;
    where this is false, the date alone does not zero the report. A wrong 'false' counts a
    report twice, so a human score above zero is never argued away by the list."""
    score = base_row.get("human_pheno_score")
    if _is_number(score) and score > 0:
        return True
    sources = base_row.get("hiphive_sources")
    used_human = not isinstance(sources, list) or not sources or "human" in sources
    return used_human and bool(base_row.get("disease_ids"))


def split_exomiser_variant_id(identifier: str) -> tuple[str, str]:
    """Split the ID column of Exomiser's variants.tsv into the variant key and the mode.

    Exomiser 15.1.0 writes ``CONTIG-START-REF-ALT_MOI`` for a sequence allele
    (``MT-3460-G-A_MT``) and ``CONTIG-START-END-REF-ALT_MOI`` for a symbolic one
    (``10-123300000-123310000-N-<DEL>_AD``). The part before the last underscore is the
    variant key of the contracts; the mode is the short code of the ``MOI`` column. Raises
    ``ContractError`` when the identifier has no mode or its first part is not a variant key.
    """
    key, underscore, moi = str(identifier).rpartition("_")
    if not underscore or not re.fullmatch(r"[A-Z]+", moi):
        raise ContractError(f"{identifier!r} is not a variant identifier with an inheritance mode after its last underscore")
    problems = variant_key_problems(key)
    if problems:
        raise ContractError(problems[0])
    return key, moi


def split_exomiser_genotype(genotype: str, samples: list[str]) -> dict[str, str]:
    """Split the GENOTYPE cell of Exomiser's variants.tsv into one genotype per sample.

    Exomiser joins the samples' genotypes with ':' in the order of the VCF's sample
    columns and writes no sample names (``VariantEvaluation.genotypeString``), so the
    caller supplies that order.
    """
    parts = genotype.split(":")
    if len(parts) != len(samples):
        raise ContractError(f"genotype {genotype!r} has {len(parts)} parts for {len(samples)} samples")
    return dict(zip(samples, parts))


# ------------------------------------------------------ which rule is whose

# The functions and constants of this module that are part of one contract: what its schema
# cannot say. Changing one of them is a change of that contract. A rule that reads two
# contracts belongs to the one that is read against: what an evidence row needs from a file it
# cites belongs to the cited file's contract, the join of evidence to the base to the base
# scores, the list of gaps to the candidates. The rule a cited contract has for the rows that
# cite it is its support rule, named ``_<contract>_support``; ``check_file_sources`` finds it
# by that name and calls it with one fixed signature.
RULES = {
    "case": ("_check_case",),
    "hpo-terms": ("_check_hpo_terms", "check_hpo_quotes"),
    "variant-calls": ("_PRIMARY_CONTIG", "_check_variant_calls", "read_vcf_header", "check_variant_calls"),
    "qc": ("_QC_KINDS_PER_SAMPLE", "_check_qc", "check_qc"),
    "must-review": ("_check_must_review",),
    "base-scores": ("_check_base_scores", "variant_facts", "base_took_human_data", "_one_build", "join_evidence_to_base"),
    "candidates": ("_candidate_gene_ids", "check_splice_prediction", "_candidates_support", "missing_evidence"),
    "atlas-slice": ("check_atlas_slice", "_atlas_slice_support"),
    "outliers": ("_check_outliers", "_OUTLIER_TAG_KIND", "_OUTLIER_CALL_FIELDS", "_outlier_gene_ids", "_outlier_table", "_outliers_support"),
    "evidence-row": ("canonical_json", "_resolve_pointer", "check_file_sources"),
}

# Behind every contract: the layout of the files, the shared definitions (variant keys,
# dates, case identifiers) and the validation every file goes through. Changing one of
# these is a change of every contract.
SHARED_RULES = (
    "SHARED_DEFS",
    "_CONTIG",
    "_POS",
    "_SEQUENCE_KEY",
    "_SYMBOLIC_KEY",
    "_INTEGER",
    "_NUMBER",
    "_ESCAPES",
    "_UNESCAPES",
    "ContractError",
    "_as_schema",
    "_contract_name",
    "contract_of",
    "case_key",
    "_REDUCED_DATE",
    "_date_parts",
    "date_floor",
    "date_ceiling",
    "certainly_before",
    "parse_variant_key",
    "variant_key_problems",
    "_walk",
    "_variant_keys_in",
    "_is_number",
    "validate",
    "validate_rows",
    "_sort_key",
    "sorted_rows",
    "_resolve",
    "_cell_type",
    "_unescape",
    "_scalar_from_cell",
    "_from_cell",
    "_read_text",
    "parse_tsv_line",
    "read_tsv",
    "_scalar_to_cell",
    "_to_cell",
    "write_tsv",
    "_no_constant",
    "_no_duplicate_keys",
    "_loads",
    "read_jsonl",
    "write_jsonl",
    "read_document",
    "validate_file",
    "sha256_of",
)

# Judges no file: where the schemas are, the fingerprints themselves, and the parsers of
# upstream formats that only the skill writing the base calls (skill 3 owns them; a correction
# there changes no contract).
TOOLING = (
    "SCHEMA_DIR",
    "load_schema",
    "_NOT_NORMATIVE",
    "_NAME_MAPS",
    "_normative",
    "schema_fingerprint",
    "_definition_sources",
    "rule_fingerprint",
    "unlisted_definitions",
    "fingerprints",
    "genmod_rank_score",
    "split_exomiser_genotype",
    "split_exomiser_variant_id",
)

# Keys of a schema that say nothing about which files are valid. A change to one of these
# alone is a patch: the copies skills carry still match by ``schema_fingerprint``. The last
# two name the skills that write and read the file. ``index.json`` is the authority for both
# (``written_by``, ``read_by``), a schema repeats them for a reader who holds the schema alone,
# and no rule reads them. A renamed writer or reader, the same skill under a new name, is a
# patch. An added or dropped one changes no valid file and moves no fingerprint either, but it
# is not a patch that passes unchecked: README, "Who writes and who reads".
_NOT_NORMATIVE = ("title", "description", "$comment", "examples", "x-source", "x-provisional", "x-not-in-schema", "x-not-checked", "x-written-by", "x-read-by")
# Keys whose value maps names (of columns, of definitions) to schemas; a name is never dropped.
_NAME_MAPS = ("properties", "$defs", "patternProperties", "dependentSchemas", "dependentRequired")


def _normative(node: Any, names: bool = False) -> Any:
    if isinstance(node, dict):
        return {key: _normative(value, key in _NAME_MAPS and not names) for key, value in node.items() if names or key not in _NOT_NORMATIVE}
    if isinstance(node, list):
        return [_normative(value) for value in node]
    return node


def schema_fingerprint(schema: str | dict) -> str:
    """SHA-256 of what a schema accepts: the schema without its descriptions, titles, source
    notes and lists of writers and readers, as canonical JSON. Two schemas with one fingerprint
    refuse the same files.
    The meaning of a field is in its description, so a change of meaning needs a version
    bump, which changes ``x-contract`` and with it the fingerprint."""
    return hashlib.sha256(canonical_json(_normative(_as_schema(schema))).encode("utf-8")).hexdigest()


def _definition_sources(module_path: Path | None = None) -> dict[str, str]:
    """The source text of every top-level function, class and constant of this module, or of
    the copy of it at ``module_path``."""
    lines = Path(module_path or __file__).read_text(encoding="utf-8").split("\n")
    sources: dict[str, str] = {}
    for node in ast.parse("\n".join(lines)).body:
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            names = [node.name]
        elif isinstance(node, ast.Assign):
            names = [target.id for target in node.targets if isinstance(target, ast.Name)]
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            names = [node.target.id]
        else:
            continue
        first = min([node.lineno, *(decorator.lineno for decorator in getattr(node, "decorator_list", []))])
        text = "\n".join(line.rstrip() for line in lines[first - 1 : node.end_lineno])
        for name in names:
            sources[name] = text
    return sources


def rule_fingerprint(contract: str | None, module_path: Path | None = None) -> str:
    """SHA-256 over the source text of the rules of one contract, or of the shared rules when
    ``contract`` is None. A contract without rules of its own has the fingerprint of nothing.

    The text is read from the file this module was loaded from, or from the copy of the
    module at ``module_path``. The drift test calls the canonical module with the path of
    each skill's copy, so that a copy is never asked about itself with tooling of its own;
    which names are the rules is always this module's ``RULES`` and ``SHARED_RULES``. It
    compares, for each skill, the fingerprints of the contracts that skill reads or writes,
    and the shared one, with ``index.json``. A copy that lacks one of the rules raises
    ``ContractError``."""
    names = SHARED_RULES if contract is None else RULES.get(contract, ())
    sources = _definition_sources(module_path)
    digest = hashlib.sha256()
    for name in sorted(names):
        if name not in sources:
            raise ContractError(f"{Path(module_path or __file__).name} does not define {name}")
        digest.update(f"{name}\n{sources[name]}\n".encode("utf-8"))
    return digest.hexdigest()


def unlisted_definitions(module_path: Path | None = None) -> list[str]:
    """The top-level names this module, or the copy of it at ``module_path``, defines and
    none of ``RULES``, ``SHARED_RULES`` and ``TOOLING`` of this module lists. The fingerprints
    cover the listed names only, and ``check_file_sources`` finds a support rule by its name,
    so a copy with a ``_<contract>_support`` of its own would run a rule nothing pins. The
    drift test refuses a copy for which this is not empty."""
    listed = {name for names in RULES.values() for name in names} | set(SHARED_RULES) | set(TOOLING)
    listed |= {"RULES", "SHARED_RULES", "TOOLING", "__all__"}
    return sorted(set(_definition_sources(module_path)) - listed)


def fingerprints(schema_dir: Path | None = None, module_path: Path | None = None) -> dict:
    """What ``index.json`` pins: per contract the checksum of its schema file, the
    fingerprint of what the schema accepts, its rules and their fingerprint; and the
    fingerprint of the shared rules. ``python contract_io.py`` prints it. With
    ``module_path``, the rule fingerprints are those of the copy of the module there."""
    folder = Path(schema_dir or SCHEMA_DIR)
    contracts = {}
    for path in sorted(folder.glob("*.schema.json")):
        name = path.name[: -len(".schema.json")]
        contracts[name] = {
            "schema_sha256": sha256_of(path),
            "schema_fingerprint": schema_fingerprint(load_schema(name, folder)),
            "rules": list(RULES.get(name, ())),
            "rules_sha256": rule_fingerprint(name, module_path),
        }
    return {"contracts": contracts, "shared_rules_sha256": rule_fingerprint(None, module_path)}


__all__ = [
    "RULES",
    "SCHEMA_DIR",
    "SHARED_DEFS",
    "SHARED_RULES",
    "TOOLING",
    "ContractError",
    "base_took_human_data",
    "canonical_json",
    "case_key",
    "certainly_before",
    "check_atlas_slice",
    "check_file_sources",
    "check_hpo_quotes",
    "check_qc",
    "check_splice_prediction",
    "check_variant_calls",
    "contract_of",
    "date_ceiling",
    "date_floor",
    "fingerprints",
    "genmod_rank_score",
    "join_evidence_to_base",
    "load_schema",
    "missing_evidence",
    "parse_tsv_line",
    "parse_variant_key",
    "read_document",
    "read_jsonl",
    "read_tsv",
    "read_vcf_header",
    "rule_fingerprint",
    "schema_fingerprint",
    "sha256_of",
    "sorted_rows",
    "split_exomiser_genotype",
    "split_exomiser_variant_id",
    "unlisted_definitions",
    "validate",
    "validate_file",
    "validate_rows",
    "variant_facts",
    "variant_key_problems",
    "write_jsonl",
    "write_tsv",
]


if __name__ == "__main__":
    print(json.dumps(fingerprints(), indent=2))
