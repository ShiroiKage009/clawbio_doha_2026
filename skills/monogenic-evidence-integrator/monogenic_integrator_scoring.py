"""Scoring of monogenic-evidence-integrator: PLAN.md section 7, arithmetic only.

    logit(score) = logit(base) + min(D_rna + D_literature + D_expression, ln 350)
    D_modality   = sum over its lines of ln(tier odds) x value, clipped to the modality cap

This module reads typed rows of four contract files (base-scores, candidates,
evidence-row and, optionally, must-review), validates every one of them with the skill's
own copy of the contract reader, and returns the scores with the decision taken on every
evidence row. It reads no file but the skill's schemas and defaults, and writes none.

Every number of the method is in ``monogenic_integrator_defaults.yaml``; none is here.
The rules are those of PLAN.md 7.1 to 7.4 and of contracts/README.md ("Decisions for the
integrator's first gate"); the docstrings name the passage each function applies.
"""

from __future__ import annotations

import copy
import importlib.util
import math
import sys
from pathlib import Path
from typing import Any

import yaml

SKILL_DIR = Path(__file__).resolve().parent
DEFAULTS_PATH = SKILL_DIR / "monogenic_integrator_defaults.yaml"
SCHEMA_DIR = SKILL_DIR / "schemas"
CONTRACT_MODULE = "monogenic_integrator_contract_io"


def _load_contract_reader():
    """The skill's own copy of contracts/contract_io.py, loaded by path under its own name."""
    if CONTRACT_MODULE in sys.modules:
        return sys.modules[CONTRACT_MODULE]
    spec = importlib.util.spec_from_file_location(CONTRACT_MODULE, SKILL_DIR / f"{CONTRACT_MODULE}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[CONTRACT_MODULE] = module
    spec.loader.exec_module(module)
    return module


cio = _load_contract_reader()

SCHEMAS = {name: cio.load_schema(name, SCHEMA_DIR) for name in ("base-scores", "candidates", "evidence-row", "must-review")}
EVIDENCE = SCHEMAS["evidence-row"]
MODALITY_LINES: dict[str, list[str]] = EVIDENCE["x-lines"]
LINES: list[str] = [line for lines in MODALITY_LINES.values() for line in lines]
LINE_MODALITY = {line: modality for modality, lines in MODALITY_LINES.items() for line in lines}
TIERS: list[str] = EVIDENCE["$defs"]["tier"]["enum"]
TAG_LINE = {tag: note["line"] for tag, note in EVIDENCE["x-basis-tags"].items()}
CALL_TAGS: list[str] = EVIDENCE["properties"]["call_cutoffs"]["items"]["properties"]["tag"]["enum"]
READ_SCOPES: list[str] = EVIDENCE["properties"]["read_support"]["items"]["properties"]["scope"]["enum"]
# The scope a row of evidence against must be supported at (contracts/README.md, "Well
# covered": "At least one entry is at gene level").
GENE_SCOPE = "gene"
assert GENE_SCOPE in READ_SCOPES
DISEASE_TYPES: list[str] = SCHEMAS["base-scores"]["properties"]["disease_types"]["items"]["enum"]
HIPHIVE_SOURCES: list[str] = SCHEMAS["base-scores"]["properties"]["hiphive_sources"]["items"]["enum"]
CALL_TYPES: list[str] = SCHEMAS["must-review"]["properties"]["call_type"]["enum"]
# The contract whose lines make RNA rows one observation (contracts/README.md, "One
# observation, several rows"), and the label a ClinVar row carries.
OUTLIER_CONTRACT = "outliers"
CANDIDATES_CONTRACT = cio.contract_of(SCHEMAS["candidates"]).split("/")[0]
# The name each contract's file has in PLAN.md 6.4, used in messages unless another is given.
FILE_NAMES = {"base-scores": "base_scores.tsv", "candidates": "candidates.tsv", "evidence-row": "evidence.jsonl", "must-review": "must_review.tsv"}
CLINVAR_LABEL_TAG = "clinvar_assertion"
ANY_MODE = "ANY"
HUMAN_SOURCE = "human"
# Which statement a sample's rows of one call type make, most telling first.
STATEMENT_ORDER = ("call", "not_assessed", "nothing_reported", "measurement")
# What can be decided on an evidence row for a base row it joins. Only 'counted' rows have
# a term; 'covered' is an RNA row left out because a counted row cites the same line.
DECISIONS = ("counted", "covered", "zeroed", "not_counted", "not_assessable", "no_support")


class ConfigError(ValueError):
    """The defaults, or a --config file merged over them, are not a valid set of defaults."""

    def __init__(self, errors: list[str]):
        super().__init__("; ".join(errors))
        self.errors = errors


class IntegrationRefused(ValueError):
    """An input breaks its contract, or the inputs do not fit together. Nothing is scored."""

    def __init__(self, errors: list[str]):
        super().__init__("; ".join(errors))
        self.errors = errors


# --------------------------------------------------------------------- defaults


def _is_number(value: Any) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def _merge(target: dict, override: dict, path: str, changed: list[str], errors: list[str], open_maps: tuple[str, ...]) -> None:
    for key, value in override.items():
        where = f"{path}.{key}" if path else str(key)
        if key not in target and not path.startswith(open_maps):
            errors.append(f"{where}: not a key of the defaults")
            continue
        if isinstance(value, dict) and isinstance(target.get(key), dict):
            _merge(target[key], value, where, changed, errors, open_maps)
        else:
            if key not in target or target[key] != value:
                changed.append(where)
            target[key] = value


# Maps of the defaults that take new names: a statistic counts once the defaults name it.
_OPEN_MAPS = ("rna_call.p_ceilings", "rna_call.effect_floors", "rna_against.read_support_floors", "rna_against.splice_score_floors", "sources", "overlap.base_criteria_zero", "overlap.date_rule")


def load_defaults(override: Path | None = None) -> dict:
    """The skill's defaults, with the values of ``override`` (a --config file) merged over
    them. Maps merge key by key and lists are replaced. ``overridden`` in the result lists
    the keys that changed. Raises ConfigError when the result is not a valid set of defaults."""
    config = yaml.safe_load(DEFAULTS_PATH.read_text(encoding="utf-8"))
    changed: list[str] = []
    errors: list[str] = []
    if override is not None:
        try:
            given = yaml.safe_load(Path(override).read_text(encoding="utf-8"))
        except (OSError, UnicodeDecodeError, yaml.YAMLError) as error:
            raise ConfigError([f"{Path(override).name}: cannot be read as YAML: {error}"]) from error
        if not isinstance(given, dict):
            raise ConfigError([f"{Path(override).name}: a config is a map of the keys to change"])
        _merge(config, given, "", changed, errors, _OPEN_MAPS)
    errors.extend(config_problems(config))
    if errors:
        raise ConfigError(errors)
    config["overridden"] = sorted(key for key in changed if not key.startswith("sources"))
    # Where each changed value comes from, as the --config file itself says; None when it
    # gives no source. The default's own source is for the default's value and is never
    # passed on to a value that replaced it.
    given_sources = given.get("sources") if override is not None and isinstance(given.get("sources"), dict) else {}
    config["override_sources"] = {}
    for key in config["overridden"]:
        covering = [name for name in given_sources if key == name or key.startswith(f"{name}.")]
        config["override_sources"][key] = given_sources[max(covering, key=len)] if covering else None
    return config


def _tier_problem(value: Any, where: str, optional: bool = False) -> list[str]:
    if value is None and optional:
        return []
    return [] if value in TIERS else [f"{where}: {value!r} is not one of the tiers {TIERS}"]


def _keyed_map_problems(node: Any, where: str, keys: list[str], check) -> list[str]:
    """A map with exactly the given keys, each holding a map from a name to a value."""
    if not isinstance(node, dict) or sorted(node) != sorted(keys):
        return [f"{where}: must give a map of names for exactly {sorted(keys)}"]
    return [error for key in keys for error in _name_map_problems(node[key], f"{where}.{key}", check)]


def _name_map_problems(node: Any, where: str, check) -> list[str]:
    if not isinstance(node, dict):
        return [f"{where}: must be a map"]
    errors = []
    for name, value in node.items():
        if not isinstance(name, str) or not name:
            errors.append(f"{where}: {name!r} is not a name")
        elif not check(value):
            errors.append(f"{where}.{name}: {value!r} is not an accepted value")
    return errors


def config_problems(config: Any) -> list[str]:
    """Why a set of defaults cannot be used; empty when it can. A number that is not finite,
    a tier that does not exist, a cap that falls as items are added, or a key the skill does
    not know is an error: a default that is silently ignored is a wrong score."""
    if not isinstance(config, dict):
        return ["the defaults are not a map"]
    errors: list[str] = []
    known = {"defaults_version", "tier_scale", "total_cap_for", "base_bounds", "row_combination", "modalities", "lines", "line_groups", "overlap", "rna_call", "rna_against", "rna_observations", "labels", "must_review", "sources", "overridden", "override_sources"}
    errors.extend(f"{key}: not a key of the defaults" for key in config if key not in known)
    missing = sorted(known - {"overridden", "override_sources"} - set(config))
    if missing:
        return errors + [f"missing keys: {missing}"]

    scale = config["tier_scale"]
    if not isinstance(scale, dict) or sorted(scale) != ["exponents", "odds"]:
        errors.append("tier_scale: needs odds and exponents")
    else:
        if not _is_number(scale["odds"]) or scale["odds"] <= 1:
            errors.append("tier_scale.odds: a finite number above 1")
        exponents = scale["exponents"]
        if not isinstance(exponents, dict) or sorted(exponents) != sorted(TIERS):
            errors.append(f"tier_scale.exponents: must give an exponent for exactly the tiers {TIERS}")
        else:
            values = [exponents[tier] for tier in TIERS]
            if not all(_is_number(v) and v > 0 for v in values):
                errors.append("tier_scale.exponents: every exponent is a finite number above 0")
            elif any(a >= b for a, b in zip(values, values[1:])):
                errors.append(f"tier_scale.exponents: must rise in the order {TIERS}")
    errors.extend(_tier_problem(config["total_cap_for"], "total_cap_for"))

    bounds = config["base_bounds"]
    if not isinstance(bounds, dict) or sorted(bounds) != ["margin_log_odds"] or not _is_number(bounds["margin_log_odds"]) or bounds["margin_log_odds"] <= 0:
        errors.append("base_bounds: needs margin_log_odds, a finite number above 0")
    if config["row_combination"] != "sum":
        errors.append("row_combination: 'sum' is the only rule this version implements")

    modalities = config["modalities"]
    if not isinstance(modalities, dict) or sorted(modalities) != sorted(MODALITY_LINES):
        errors.append(f"modalities: must be exactly {sorted(MODALITY_LINES)}")
    else:
        for name, entry in modalities.items():
            if not isinstance(entry, dict) or sorted(entry) != ["cap_against", "cap_for", "lines"]:
                errors.append(f"modalities.{name}: needs lines, cap_for and cap_against")
                continue
            if entry["lines"] != MODALITY_LINES[name]:
                errors.append(f"modalities.{name}.lines: the contract gives this modality the lines {MODALITY_LINES[name]}")
            errors.extend(_tier_problem(entry["cap_for"], f"modalities.{name}.cap_for"))
            errors.extend(_tier_problem(entry["cap_against"], f"modalities.{name}.cap_against", optional=True))

    lines = config["lines"]
    if not isinstance(lines, dict) or sorted(lines) != sorted(LINES):
        errors.append(f"lines: must be exactly {sorted(LINES)}")
    else:
        for name, entry in lines.items():
            where = f"lines.{name}"
            if not isinstance(entry, dict) or not {"cap_for_by_count", "cap_against"} <= set(entry) or set(entry) - {"cap_for_by_count", "cap_against", "row_cap_by_tag"}:
                errors.append(f"{where}: needs cap_for_by_count and cap_against, and may have row_cap_by_tag")
                continue
            caps = entry["cap_for_by_count"]
            if not isinstance(caps, list) or not caps or any(cap not in TIERS for cap in caps):
                errors.append(f"{where}.cap_for_by_count: a list of at least one tier")
            elif any(TIERS.index(a) > TIERS.index(b) for a, b in zip(caps, caps[1:])):
                errors.append(f"{where}.cap_for_by_count: a cap never falls as items are added")
            errors.extend(_tier_problem(entry["cap_against"], f"{where}.cap_against", optional=True))
            by_tag = entry.get("row_cap_by_tag", {})
            if not isinstance(by_tag, dict):
                errors.append(f"{where}.row_cap_by_tag: must be a map")
                continue
            for tag, cap in by_tag.items():
                if TAG_LINE.get(tag) != name:
                    errors.append(f"{where}.row_cap_by_tag: {tag!r} is not a basis tag of this line")
                errors.extend(_tier_problem(cap, f"{where}.row_cap_by_tag.{tag}"))

    groups = config["line_groups"]
    if not isinstance(groups, list):
        errors.append("line_groups: must be a list")
    else:
        for index, group in enumerate(groups):
            where = f"line_groups[{index}]"
            if not isinstance(group, dict) or sorted(group) != ["cap_for", "lines", "name"] or not isinstance(group["name"], str) or not isinstance(group["lines"], list):
                errors.append(f"{where}: needs name, lines and cap_for")
                continue
            if not group["lines"] or any(line not in LINES for line in group["lines"]) or len({LINE_MODALITY.get(line) for line in group["lines"]}) != 1:
                errors.append(f"{where}.lines: lines of one modality")
            errors.extend(_tier_problem(group["cap_for"], f"{where}.cap_for"))
        if isinstance(groups, list) and all(isinstance(g, dict) and isinstance(g.get("lines"), list) for g in groups):
            listed = [line for group in groups for line in group["lines"]]
            if len(listed) != len(set(listed)):
                errors.append("line_groups: a line is in at most one group")

    overlap = config["overlap"]
    if not isinstance(overlap, dict) or sorted(overlap) != ["base_criteria_zero", "date_rule", "disease_lookup_off", "zero_tags", "zero_when_only_tags"]:
        errors.append("overlap: needs zero_tags, zero_when_only_tags, base_criteria_zero, date_rule and disease_lookup_off")
    else:
        for key in ("zero_tags", "zero_when_only_tags"):
            if not isinstance(overlap[key], list) or any(tag not in TAG_LINE for tag in overlap[key]):
                errors.append(f"overlap.{key}: a list of basis tags")
        criteria = overlap["base_criteria_zero"]
        if not isinstance(criteria, dict) or any(line not in LINES or not isinstance(names, list) or not all(isinstance(n, str) and n for n in names) for line, names in criteria.items()):
            errors.append("overlap.base_criteria_zero: a map from a line to a list of ACMG criteria")
        dated = overlap["date_rule"]
        if not isinstance(dated, dict) or any(tag not in TAG_LINE or source not in HIPHIVE_SOURCES for tag, source in dated.items()):
            errors.append(f"overlap.date_rule: a map from a basis tag to one of {HIPHIVE_SOURCES}")
        if overlap["disease_lookup_off"] not in ("not_looked_up", "no_disease"):
            errors.append("overlap.disease_lookup_off: not_looked_up or no_disease")

    call = config["rna_call"]
    if not isinstance(call, dict) or sorted(call) != ["effect_cutoff_not_required", "effect_floors", "effect_statistic_not_required", "p_ceilings"]:
        errors.append("rna_call: needs p_ceilings, effect_floors, effect_cutoff_not_required and effect_statistic_not_required")
    else:
        errors.extend(_keyed_map_problems(call["p_ceilings"], "rna_call.p_ceilings", CALL_TAGS, lambda v: _is_number(v) and 0 < v < 1))
        errors.extend(_keyed_map_problems(call["effect_floors"], "rna_call.effect_floors", CALL_TAGS, lambda v: _is_number(v) and v > 0))
        exempt_cutoff = call["effect_cutoff_not_required"]
        if not isinstance(exempt_cutoff, dict) or sorted(exempt_cutoff) != sorted(CALL_TAGS) or not all(isinstance(names, list) and all(isinstance(n, str) and n for n in names) for names in exempt_cutoff.values()):
            errors.append(f"rna_call.effect_cutoff_not_required: a list of statistic names for exactly {sorted(CALL_TAGS)}")
        exempt = call["effect_statistic_not_required"]
        if not isinstance(exempt, list) or not all(isinstance(e, dict) and sorted(e) == ["p_statistic", "tag"] and e["tag"] in CALL_TAGS and isinstance(e["p_statistic"], str) for e in exempt):
            errors.append(f"rna_call.effect_statistic_not_required: a list of entries with tag (one of {CALL_TAGS}) and p_statistic")

    packing = config["rna_observations"]
    if not isinstance(packing, dict) or sorted(packing) != ["exhaustive_max_rows"]:
        errors.append("rna_observations: needs exhaustive_max_rows")
    elif isinstance(packing["exhaustive_max_rows"], bool) or not isinstance(packing["exhaustive_max_rows"], int) or packing["exhaustive_max_rows"] < 0:
        errors.append("rna_observations.exhaustive_max_rows: a whole number, 0 or more")

    against = config["rna_against"]
    if not isinstance(against, dict) or sorted(against) != ["read_support_floors", "splice_score_floors"]:
        errors.append("rna_against: needs read_support_floors and splice_score_floors")
    else:
        errors.extend(_keyed_map_problems(against["read_support_floors"], "rna_against.read_support_floors", READ_SCOPES, lambda v: _is_number(v) and v > 0))
        errors.extend(_name_map_problems(against["splice_score_floors"], "rna_against.splice_score_floors", lambda v: _is_number(v) and 0 < v <= 1))

    labels = config["labels"]
    if not isinstance(labels, dict) or sorted(labels) != ["counted_disease_types", "human_pheno_match_min", "match_criteria"]:
        errors.append("labels: needs counted_disease_types, human_pheno_match_min and match_criteria")
    else:
        if not isinstance(labels["counted_disease_types"], list) or any(kind not in DISEASE_TYPES for kind in labels["counted_disease_types"]):
            errors.append(f"labels.counted_disease_types: a list from {DISEASE_TYPES}")
        if not _is_number(labels["human_pheno_match_min"]) or not 0 < labels["human_pheno_match_min"] <= 1:
            errors.append("labels.human_pheno_match_min: a number above 0 and at most 1")
        if not isinstance(labels["match_criteria"], list) or not all(isinstance(n, str) and n for n in labels["match_criteria"]):
            errors.append("labels.match_criteria: a list of ACMG criteria")

    review = config["must_review"]
    repeat = review.get("repeat_expansion") if isinstance(review, dict) else None
    classes = ["between_normal_and_pathological", "normal_range", "pathological_range"]
    if not isinstance(repeat, dict) or sorted(repeat) != ["measures", "scores"] or sorted(review) != ["repeat_expansion"]:
        errors.append("must_review: needs repeat_expansion with measures and scores")
    else:
        if not isinstance(repeat["measures"], list) or not all(isinstance(n, str) and n for n in repeat["measures"]):
            errors.append("must_review.repeat_expansion.measures: a list of measure names")
        scores = repeat["scores"]
        if not isinstance(scores, dict) or sorted(scores) != classes or not all(_is_number(v) and 0 <= v <= 1 for v in scores.values()):
            errors.append(f"must_review.repeat_expansion.scores: a number from 0 to 1 for each of {classes}")

    if not isinstance(config["sources"], dict) or not all(isinstance(k, str) and isinstance(v, str) and v for k, v in config["sources"].items()):
        errors.append("sources: a map from a key of this file to where its value comes from")
    return errors


def tier_ln_odds(config: dict) -> dict[str, float]:
    """The weight of each tier: its exponent times ln(odds) (PLAN.md 7.1, column ln(odds);
    Tavtigian 2018, equation 5). Never the logarithm of a rounded odds."""
    scale = config["tier_scale"]
    return {tier: scale["exponents"][tier] * math.log(scale["odds"]) for tier in TIERS}


def tier_odds(config: dict) -> dict[str, float]:
    """The odds of pathogenicity of each tier, for display: odds ** exponent."""
    scale = config["tier_scale"]
    return {tier: scale["odds"] ** scale["exponents"][tier] for tier in TIERS}


# ---------------------------------------------------------------------- formula


def base_logit(base: Any, config: dict) -> float:
    """The logit the formula starts from (PLAN.md 7.1).

    A base above 0 and below 1 is used as it is: ln(base) - ln(1 - base), which is finite
    for every float, so nothing is clamped. A base of exactly 0 or 1 has no logit
    (contracts/README.md, "A base of 0 or 1"): 0 is placed ``base_bounds.margin_log_odds``
    below the smallest base above 0 that a float holds, and 1 as far above the largest base
    below 1. The order of bases is therefore kept strictly, as far as a float logit can
    tell two bases apart, and the result does not depend on any other row."""
    if not _is_number(base) or not 0 <= base <= 1:
        raise ValueError(f"a base score is a finite number from 0 to 1, not {base!r}")
    margin = config["base_bounds"]["margin_log_odds"]
    if base == 0:
        return math.log(math.ulp(0.0)) - margin
    if base == 1:
        largest = math.nextafter(1.0, 0.0)
        return math.log(largest) - math.log1p(-largest) + margin
    return math.log(base) - math.log1p(-base)


def _expit(x: float) -> float:
    if x >= 0:
        return 1 / (1 + math.exp(-x))
    grown = math.exp(x)
    return grown / (1 + grown)


def _clip(value: float, low: float, high: float) -> float:
    return min(max(value, low), high)


# ------------------------------------------------------------------- validation


def input_problems(base_rows: Any, candidate_rows: Any, evidence_rows: Any, must_review_rows: Any = None, names: dict[str, str] | None = None) -> list[str]:
    """Every way the inputs break their contracts or do not fit together. Each file is
    validated with the skill's copy of the contract reader: the schema, and the rules a
    schema cannot say (contracts/README.md, "What a schema cannot say"). ``names`` gives
    the name each file was given under, by contract, for the messages."""
    errors: list[str] = []
    names = {**FILE_NAMES, **(names or {})}
    files = [(names["base-scores"], "base-scores", base_rows), (names["candidates"], "candidates", candidate_rows), (names["evidence-row"], "evidence-row", evidence_rows)]
    if must_review_rows is not None:
        files.append((names["must-review"], "must-review", must_review_rows))
    for label, contract, rows in files:
        if not isinstance(rows, list):
            errors.append(f"{label}: not a list of rows")
            continue
        errors.extend(f"{label}: {message}" for message in cio.validate_rows(rows, SCHEMAS[contract]))
    if errors:
        return errors
    builds = {label: sorted({row.get("genome_build") or "GRCh38" for row in rows}) for label, _, rows in files if rows}
    if len({tuple(found) for found in builds.values()}) > 1:
        errors.append(f"the files are of different genome builds: {builds}")
    return errors


# ------------------------------------------------- RNA rows that share a line


def _outlier_lines(row: dict) -> frozenset:
    """The lines of an outlier table a row cites: 'a line is the same when the sources agree
    in id, sha256 and quote' (contracts/README.md, "One observation, several rows")."""
    return frozenset(
        (source["id"], source.get("sha256"), source["quote"])
        for source in row["sources"]
        if source["type"] == "file" and (source.get("contract") or "").split("/")[0] == OUTLIER_CONTRACT
    )


def _outlier_tables(row: dict) -> frozenset:
    """The outlier tables a row cites, each by its checksum: the checksum says which table
    it is, whatever name the file was given. A source without one is known by its id."""
    return frozenset(
        source.get("sha256") or f"id:{source['id']}"
        for source in row["sources"]
        if source["type"] == "file" and (source.get("contract") or "").split("/")[0] == OUTLIER_CONTRACT
    )


def table_conflicts(evidence_rows: list[dict]) -> dict[str, list[str]]:
    """RNA rows for and against one gene that cite the same outlier table.

    A row against is supported only when the table it cites holds no called outlier of the
    proband in the gene (contracts/README.md, "What skill 9 writes", the negative row; the
    contract reader's ``_outliers_support`` refuses it otherwise), and a row for that rests
    on a call cites such an outlier. Both cannot be valid, whatever mode or variant each was
    written for, and whether or not the row for is itself counted. The integrator holds no
    outlier table and cannot tell which row is wrong. Returns, for each such row, the
    identifiers of the rows of the other sign it contradicts."""
    calls: dict[tuple, list[tuple[str, frozenset]]] = {}
    against: dict[tuple, list[tuple[str, frozenset]]] = {}
    for row in evidence_rows:
        if row["line"] not in MODALITY_LINES["rna"] or not row["assessable"] or row["value"] == 0:
            continue
        if row["value"] > 0 and not set(row["basis"]) & set(CALL_TAGS):
            continue
        side = calls if row["value"] > 0 else against
        side.setdefault(_gene_key(row), []).append((row["evidence_id"], _outlier_tables(row)))
    found: dict[str, set[str]] = {}
    for gene, rows_against in against.items():
        for negative, tables in rows_against:
            for positive, cited in calls.get(gene, []):
                if tables & cited:
                    found.setdefault(negative, set()).add(positive)
                    found.setdefault(positive, set()).add(negative)
    return {name: sorted(others) for name, others in found.items()}


def pack_rows(rows: list[tuple[str, float, frozenset]], exhaustive_max_rows: int) -> tuple[set[str], bool]:
    """The heaviest set of rows in which no two cite the same line.

    ``rows``: (evidence_id, weight, cited lines), weights not negative. Returns the chosen
    identifiers and whether the choice was greedy. A row that shares no line with another
    row is always chosen. Among the others every set of rows that share no line is tried;
    of sets of equal weight the larger is kept, and of those the one whose identifiers
    sort first. So a row that is left out always shares a line with a chosen row, a row
    added to the table never lowers the weight chosen, and the order of the table does not
    matter. Above ``exhaustive_max_rows`` rows that share lines, they are taken by falling
    weight, of equal rows the smallest identifier first, each when it shares no line with
    a row already taken; that choice need not be the heaviest."""
    rows = sorted(rows, key=lambda row: row[0])
    citing: dict[Any, int] = {}
    for _, _, lines in rows:
        for line in lines:
            citing[line] = citing.get(line, 0) + 1
    shared = [row for row in rows if any(citing[line] > 1 for line in row[2])]
    chosen = {row[0] for row in rows if not any(citing[line] > 1 for line in row[2])}
    if len(shared) > exhaustive_max_rows:
        taken: frozenset = frozenset()
        for name, _, lines in sorted(shared, key=lambda row: (-row[1], row[0])):
            if not lines & taken:
                chosen.add(name)
                taken |= lines
        return chosen, True

    best: list[tuple] = []

    def search(index: int, taken: frozenset, picked: tuple) -> None:
        if index == len(shared):
            key = (math.fsum(row[1] for row in picked), len(picked))
            names = tuple(row[0] for row in picked)
            if not best or key > best[0][0] or (key == best[0][0] and names < best[0][1]):
                best[:] = [(key, names)]
            return
        if not shared[index][2] & taken:
            search(index + 1, taken | shared[index][2], picked + (shared[index],))
        search(index + 1, taken, picked)

    search(0, frozenset(), ())
    return chosen | set(best[0][1]), False


# -------------------------------------------- checks a row must pass on its own


def _call_problems(row: dict, config: dict) -> list[tuple[str, str]]:
    """A positive RNA row against the integrator's ceiling and floor (contracts/README.md,
    "The cut-offs a positive RNA row records", "A statistic skill 10 has no default for")."""
    call = config["rna_call"]
    problems = []
    for entry in sorted(row.get("call_cutoffs") or [], key=lambda e: e["tag"]):
        tag, p_name, effect_name, effect_min = entry["tag"], entry["p_statistic"], entry["effect_statistic"], entry["effect_at_least"]
        ceilings = call["p_ceilings"][tag]
        if p_name not in ceilings:
            problems.append(("no_default_for_statistic", f"{tag}: the defaults hold no ceiling for the p-value statistic {p_name!r} of a call of this kind"))
        elif entry["p_at_most"] > ceilings[p_name]:
            problems.append(("p_cutoff_above_ceiling", f"{tag}: called at {p_name} <= {entry['p_at_most']}, above the ceiling {ceilings[p_name]} of a call of this kind"))
        if effect_name is None:
            if {"tag": tag, "p_statistic": p_name} not in call["effect_statistic_not_required"]:
                problems.append(("effect_statistic_missing", f"{tag}: the call names no effect statistic, and the defaults exempt no call of this tag on {p_name!r}"))
        elif effect_name in call["effect_cutoff_not_required"][tag]:
            continue
        elif effect_name not in call["effect_floors"][tag]:
            problems.append(("no_default_for_statistic", f"{tag}: the defaults hold no floor for the effect statistic {effect_name!r} of a call of this kind"))
        elif effect_min is None:
            problems.append(("effect_cutoff_missing", f"{tag}: no cut-off was applied to {effect_name}, which is below every floor"))
        elif effect_min < call["effect_floors"][tag][effect_name]:
            problems.append(("effect_cutoff_below_floor", f"{tag}: called at |{effect_name}| >= {effect_min}, below the floor {call['effect_floors'][tag][effect_name]}"))
    return problems


def _against_problems(row: dict, candidate_rows: list[dict], config: dict) -> list[tuple[str, str]]:
    """A row of RNA evidence against, against the integrator's floors and candidates.tsv
    (contracts/README.md, "The cut-offs a row of evidence against records")."""
    floors = config["rna_against"]
    problems = []
    gene_level = False
    for entry in sorted(row.get("read_support") or [], key=lambda e: (e["scope"], e["statistic"])):
        name, scope = entry["statistic"], entry["scope"]
        of_scope = floors["read_support_floors"][scope]
        if name not in of_scope:
            problems.append(("no_default_for_statistic", f"the defaults hold no floor for {name!r} as {scope}-level read support"))
        elif entry["cutoff"] < of_scope[name]:
            problems.append(("read_support_below_floor", f"required {name} >= {entry['cutoff']}, below the floor {of_scope[name]}"))
        elif scope == GENE_SCOPE:
            gene_level = True
    if not gene_level:
        problems.append(("read_support_not_gene_level", "no entry of read_support is a gene-level statistic at or above its floor; reads on one junction do not show that the gene is covered"))
    recorded = row.get("splice_cutoff") or {}
    name = recorded.get("score_name")
    if name not in floors["splice_score_floors"]:
        problems.append(("no_default_for_statistic", f"the defaults hold no floor for the splice score {name!r}"))
    elif recorded["cutoff"] < floors["splice_score_floors"][name]:
        problems.append(("splice_cutoff_below_floor", f"required {name} >= {recorded['cutoff']}, below the floor {floors['splice_score_floors'][name]}"))
    problems.extend(("splice_prediction_not_confirmed", message) for message in cio.check_splice_prediction(row, candidate_rows, SCHEMA_DIR))
    return problems


def row_problems(row: dict, candidate_rows: list[dict], config: dict) -> list[tuple[str, str]]:
    """Why a row with a value is reported and not counted, whatever base row it joins."""
    if row["line"] not in MODALITY_LINES["rna"] or row["value"] == 0:
        return []
    return _call_problems(row, config) if row["value"] > 0 else _against_problems(row, candidate_rows, config)


# ------------------------------------------ what the base already counts (7.3)


def _newer_than_release(row: dict, base_row: dict) -> bool:
    """Every source of the row is certainly newer than the phenotype data release. A source
    without a date cannot show that it is new; a reduced date is compared by its first day
    (contracts/README.md, "A source with no date, or a reduced one")."""
    release = base_row["phenotype_data_date"]
    return bool(row["sources"]) and all(source.get("published") and cio.certainly_before(release, source["published"]) for source in row["sources"])


def _source_used(base_row: dict, source: str) -> bool:
    """An empty hiphive_sources is Exomiser's default, all four sources."""
    return not base_row["hiphive_sources"] or source in base_row["hiphive_sources"]


def overlap(row: dict, base_row: dict, joined: list[str], config: dict) -> tuple[str, str] | None:
    """Whether the base already counts what a row rests on (PLAN.md 7.3; contracts/README.md,
    "Walk-through"). Returns the reason and a sentence, or None when the row is new to the base."""
    rules = config["overlap"]
    tags = row["basis"]
    hit = sorted(set(tags) & set(rules["zero_tags"]))
    if hit:
        return "tag_already_in_base", f"tagged {', '.join(hit)}: the base may hold it and it is never counted"
    if tags and set(tags) <= set(rules["zero_when_only_tags"]):
        return "tag_already_in_base", f"rests only on {', '.join(sorted(tags))}, which the base already counts"
    criteria = set(rules["base_criteria_zero"].get(row["line"], []))
    for variant in sorted(joined):
        held = sorted(criteria & set(cio.variant_facts(base_row, variant)["acmg_criteria"]))
        if held:
            return "base_holds_criterion", f"the base assigned {', '.join(held)} to {variant}; its own criteria overrule the row's status tag"
    for tag in sorted(set(tags) & set(rules["date_rule"])):
        if _newer_than_release(row, base_row):
            continue
        source = rules["date_rule"][tag]
        release = base_row["phenotype_data_date"]
        if source != HUMAN_SOURCE:
            if _source_used(base_row, source):
                return "not_newer_than_release", f"{tag}: no source is certainly newer than the phenotype data release ({release}), and the run used the {source} source"
            continue
        if cio.base_took_human_data(base_row):
            return "not_newer_than_release", f"{tag}: no source is certainly newer than the phenotype data release ({release}), and the base took human data for the gene"
        if not base_row["disease_lookup"] and _source_used(base_row, source) and rules["disease_lookup_off"] == "not_looked_up":
            return "disease_not_looked_up", f"{tag}: not newer than the release ({release}); the gene's diseases were not looked up, so the report cannot be shown to be new"
    return None


# --------------------------------------------------------------------- one row


def _row_cap(row: dict, config: dict, ln: dict[str, float]) -> float:
    """What one row alone may give: the highest cap among its kind tags where the line caps
    by kind (PLAN.md 7.2, lines 2 and 4), else the line's cap for a single item."""
    line = config["lines"][row["line"]]
    by_tag = [ln[cap] for tag, cap in line.get("row_cap_by_tag", {}).items() if tag in row["basis"]]
    return max(by_tag) if by_tag else ln[line["cap_for_by_count"][0]]


def decide(row: dict, base_row: dict, joined: list[str], problems: list[tuple[str, str]], config: dict, ln: dict[str, float]) -> dict:
    """The decision on one evidence row for one base row it joins, and its term.
    ``row_cap`` is the bound that applied to the row: what one row may give for the gene,
    or, for a row against, the line's cap against as a negative number (0 on a line that
    takes no evidence against)."""
    out = {"decision": "counted", "reason": "counted", "detail": "", "term": 0.0, "term_uncapped": 0.0, "row_cap": None}
    if not row["assessable"]:
        return {**out, "decision": "not_assessable", "reason": "not_assessable", "detail": row.get("not_assessable_reason") or ""}
    if row["value"] == 0:
        if CLINVAR_LABEL_TAG in row["basis"]:
            return {**out, "decision": "no_support", "reason": "clinvar_label_never_counted", "detail": "ClinVar's label is shown and never counted (PLAN.md 7.3)"}
        return {**out, "decision": "no_support", "reason": "looked_nothing_found", "detail": "assessed; value 0"}
    if problems:
        return {**out, "decision": "not_counted", "reason": problems[0][0], "detail": "; ".join(message for _, message in problems)}
    in_base = overlap(row, base_row, joined, config)
    if in_base:
        return {**out, "decision": "zeroed", "reason": in_base[0], "detail": in_base[1]}
    uncapped = ln[row["tier"]] * row["value"]
    against = config["lines"][row["line"]]["cap_against"]
    if uncapped < 0:
        cap = -ln[against] if against else 0.0
        term = max(uncapped, cap)
    else:
        cap = _row_cap(row, config, ln)
        term = min(uncapped, cap)
    return {**out, "term": term, "term_uncapped": uncapped, "row_cap": cap}


# ----------------------------------------------------------------- one base row


def _line_term(line: str, items: list[tuple[float, float]], config: dict, ln: dict[str, float]) -> dict:
    """Combine the counted items of one line: (term, row cap) pairs.

    The terms are summed. The sum is capped for by the line's cap for the number of items
    that count for the gene and, on a line that caps by kind of evidence, by the highest
    cap any of those items has on its own (two domain-level rows stay domain-level); it is
    capped against by the line's cap against (PLAN.md 7.2; contracts/README.md, "Combining
    rows within a line")."""
    rule = config["lines"][line]
    positive = [(term, cap) for term, cap in items if term > 0]
    total = math.fsum(term for term, _ in items)
    cap_for = 0.0
    if positive:
        by_count = rule["cap_for_by_count"]
        cap_for = ln[by_count[min(len(positive), len(by_count)) - 1]]
        if rule.get("row_cap_by_tag"):
            cap_for = min(cap_for, max(cap for _, cap in positive))
    cap_against = ln[rule["cap_against"]] if rule["cap_against"] else 0.0
    return {"term": _clip(total, -cap_against, cap_for), "sum": total, "n_counted": len(items), "n_positive": len(positive), "cap_for": cap_for, "cap_against": cap_against}


def score_base_row(base_row: dict, entries: list[dict], lines_of: dict[str, frozenset], config: dict, ln: dict[str, float]) -> dict:
    """Apply PLAN.md 7.1 to one base row and the decisions on the rows joined to it."""
    per_line: dict[str, list[tuple[float, float]]] = {line: [] for line in LINES}
    counted = sorted((entry for entry in entries if entry["decision"] == "counted"), key=lambda e: e["evidence_id"])
    # RNA rows that cite the same line of the outlier table are one observation. For each
    # sign, the rows that count are the heaviest set in which no two share a line; the
    # weight of a row is what it adds on its own, its term after the cap of one row. The
    # two signs are packed apart and both contributions enter the line's sum.
    covered: dict[str, list[str]] = {}
    greedy: list[str] = []
    for sign, name in ((1, "for"), (-1, "against")):
        members = [entry for entry in counted if entry["line"] in MODALITY_LINES["rna"] and entry["value"] * sign > 0]
        chosen, fell_back = pack_rows([(entry["evidence_id"], abs(entry["term"]), lines_of[entry["evidence_id"]]) for entry in members], config["rna_observations"]["exhaustive_max_rows"])
        if fell_back:
            greedy.append(name)
        for entry in members:
            if entry["evidence_id"] not in chosen:
                covered[entry["evidence_id"]] = [other["evidence_id"] for other in members if other["evidence_id"] in chosen and lines_of[other["evidence_id"]] & lines_of[entry["evidence_id"]]]
    for entry in counted:
        if entry["evidence_id"] in covered:
            by = covered[entry["evidence_id"]]
            note = f"cites a line of the outlier table that {', '.join(by)} cites; rows that share a line are one observation, counted once, on the heaviest rows of this base row that share no line"
            entry.update(decision="covered", reason="same_observation_counted_once", detail="; ".join(part for part in (note, entry["detail"]) if part), term=0.0, covered_by=by)
            continue
        per_line[entry["line"]].append((entry["term"], entry["row_cap"]))
    lines = {line: _line_term(line, per_line[line], config, ln) for line in LINES}
    grouped = {line: group for group in config["line_groups"] for line in group["lines"]}
    group_capped = []
    d = {}
    for modality, modality_lines in MODALITY_LINES.items():
        parts = [lines[line]["term"] for line in modality_lines if line not in grouped]
        for group in config["line_groups"]:
            if LINE_MODALITY[group["lines"][0]] != modality:
                continue
            together = math.fsum(lines[line]["term"] for line in group["lines"])
            if together > ln[group["cap_for"]]:
                group_capped.append(group["name"])
            parts.append(min(together, ln[group["cap_for"]]))
        caps = config["modalities"][modality]
        d[modality] = _clip(math.fsum(parts), -(ln[caps["cap_against"]] if caps["cap_against"] else 0.0), ln[caps["cap_for"]])
    summed = math.fsum(d.values())
    total_cap = ln[config["total_cap_for"]]
    start = base_logit(base_row["combined_score"], config)
    final = start + min(summed, total_cap)
    return {
        "base": base_row["combined_score"],
        "base_logit": start,
        "base_at_bound": base_row["combined_score"] in (0, 1),
        "score_logit": final,
        "score": _expit(final),
        "d": d,
        "d_sum": summed,
        "total_capped": summed > total_cap,
        "group_capped": group_capped,
        "rna_greedy": greedy,
        "lines": lines,
    }


# ------------------------------------------------------------------ gene labels


def gene_label(rows: list[dict], config: dict) -> tuple[str | None, str]:
    """The label of PLAN.md 7.4 for one gene, from its base rows (contracts/README.md,
    "Gene labels"). No label when the disease lookup did not run: that is 'not looked up',
    never 'no disease'."""
    rule = config["labels"]
    if not all(row["disease_lookup"] for row in rows):
        return None, "The disease lookup did not run (disease_lookup false): the gene's diseases are not known, which is never read as 'no disease'."
    diseases = sorted({(disease, kind) for row in rows for disease, kind in zip(row["disease_ids"], row["disease_types"])})
    counted = [disease for disease, kind in diseases if kind in rule["counted_disease_types"]]
    others = [f"{disease} ({kind})" for disease, kind in diseases if kind not in rule["counted_disease_types"]]
    shown = f" Diseases of a type that does not count: {', '.join(others)}." if others else ""
    if not counted:
        return "novel_candidate", f"The disease lookup ran and ties no disease of a counted type ({', '.join(rule['counted_disease_types'])}) to the gene.{shown}"
    human = max(row["human_pheno_score"] for row in rows)
    criteria = sorted({c for row in rows for variant in row["variant_keys"] for c in cio.variant_facts(row, variant)["acmg_criteria"]} & set(rule["match_criteria"]))
    tied = f"Tied to {', '.join(counted)}."
    if human >= rule["human_pheno_match_min"] or criteria:
        why = [f"human phenotype score {human:g} at or above {rule['human_pheno_match_min']:g}"] if human >= rule["human_pheno_match_min"] else []
        why += [f"{', '.join(criteria)} assigned by the base"] if criteria else []
        return "known_disease_gene", f"{tied} Phenotype match: {'; '.join(why)}.{shown}"
    return "known_gene_new_phenotype", f"{tied} No phenotype match: human phenotype score {human:g} below {rule['human_pheno_match_min']:g} and none of {', '.join(rule['match_criteria'])} assigned.{shown}"


# ------------------------------------------------------------ must-review block


def _review_rule(row: dict, config: dict) -> tuple[str, float | None, str]:
    """The rule-based class and score of one row of must_review.tsv (PLAN.md 7.4). A call
    the rule does not cover gets no score; no row is ever read as normal by default."""
    status = row["status"]
    if status == "not_assessed":
        return "not_assessed", None, row.get("detail") or "not assessed"
    if status == "nothing_reported":
        return "nothing_reported", None, "the caller ran and reported no call"
    if status == "measurement":
        return "measurement_without_rule", None, "a number the tool writes for every sample; the defaults hold no rule for it"
    rule = config["must_review"].get(row["call_type"])
    if not rule or row["measure"] not in rule["measures"]:
        return "call_without_rule", None, f"the defaults hold no rule for a {row['call_type']} call measured as {row['measure']!r}"
    largest = max(row["values"])
    normal_max, pathologic_min = row["catalogue_normal_max"], row["catalogue_pathologic_min"]
    if pathologic_min is not None and largest >= pathologic_min:
        return "pathological_range", rule["scores"]["pathological_range"], f"largest allele {largest:g} at or above the catalogue's pathological minimum {pathologic_min:g}"
    if normal_max is None or pathologic_min is None:
        return "call_without_rule", None, "the row does not carry both of the catalogue's ranges, so the call cannot be placed"
    if largest <= normal_max:
        return "normal_range", rule["scores"]["normal_range"], f"largest allele {largest:g} within the catalogue's normal maximum {normal_max:g}"
    return "between_normal_and_pathological", rule["scores"]["between_normal_and_pathological"], f"largest allele {largest:g} above the catalogue's normal maximum {normal_max:g} and below its pathological minimum {pathologic_min:g}"


def review_block(rows: list[dict] | None, config: dict) -> dict:
    """The must-review block (PLAN.md 7.4). Without the file no statement is made; a sample
    and call type without a row is 'no statement', never a normal result (contracts/README.md)."""
    contract = cio.contract_of(SCHEMAS["must-review"])
    block = {"provided": rows is not None, "contract": contract, "provisional": SCHEMAS["must-review"]["x-status"] == "provisional", "rows": [], "statements": []}
    key = lambda row: tuple("" if row.get(column) is None else str(row.get(column)) for column in SCHEMAS["must-review"]["x-unique"])  # noqa: E731
    for row in sorted(rows or [], key=key):
        rule_class, score, note = _review_rule(row, config)
        block["rows"].append({**row, "rule_class": rule_class, "rule_score": score, "rule_note": note})
    probands = sorted({(cio.case_key(row["case_id"]), row["sample_id"]) for row in rows or [] if row["sample_role"] == "proband"}, key=repr)
    for case, sample in probands or [(None, None)]:
        for call_type in CALL_TYPES:
            statuses = [row["status"] for row in rows or [] if (cio.case_key(row["case_id"]), row["sample_id"]) == (case, sample) and row["call_type"] == call_type]
            statement = next((status for status in STATEMENT_ORDER if status in statuses), "no_statement")
            block["statements"].append({"case_id": case, "sample_id": sample, "call_type": call_type, "statement": statement, "statuses": {status: statuses.count(status) for status in sorted(set(statuses))}})
    return block


# ------------------------------------------------------------------- integrate


def _gene_key(row: dict) -> tuple:
    return (cio.case_key(row["case_id"]), row["gene_id"] or f"symbol:{row['gene_symbol']}")


def _same_mode(first: Any, second: Any) -> bool:
    """Modes match as in ``join_evidence_to_base``: equal, or ANY on either side."""
    return ANY_MODE in (first, second) or first == second


def candidate_gaps(base_rows: list[dict], candidate_rows: list[dict]) -> tuple[list[str | None], list[dict]]:
    """What of the base file no evidence skill was given, the reverse of the candidates
    without a base row.

    Returns, per base row, None or why it has no candidate row (``no_candidate_row_for_gene``:
    the gene is in no candidate row; ``no_candidate_row_for_mode``: it is, under another
    mode only), and the gaps this leaves in a candidate gene: one for each base mode without
    a candidate row, and one for each variant of a base row that no candidate row of the
    gene and mode names, where those rows name variants at all. Such a mode or variant was
    never examined, whatever the evidence file holds for the gene's other candidates."""
    listed: dict[tuple, list[dict]] = {}
    for row in candidate_rows:
        listed.setdefault((cio.case_key(row["case_id"]), row["gene_id"]), []).append(row)
    reasons: list[str | None] = []
    gaps = []
    for base_row in base_rows:
        case, gene_id = cio.case_key(base_row["case_id"]), base_row["gene_id"]
        own = listed.get((case, gene_id), []) if gene_id else []
        same = [row for row in own if _same_mode(row["moi"], base_row["moi"])]
        gap = {"case_id": case, "gene_id": gene_id, "gene_symbol": base_row["gene_symbol"], "moi": base_row["moi"], "line": None}
        if not own:
            reasons.append("no_candidate_row_for_gene")
        elif not same:
            reasons.append("no_candidate_row_for_mode")
            gaps.append({**gap, "variant_key": None, "reason": "no_candidate_row_for_mode"})
        else:
            reasons.append(None)
            named = {row["variant_key"] for row in same if row["variant_key"]}
            if named:
                gaps.extend({**gap, "variant_key": variant, "reason": "no_candidate_row_for_variant"} for variant in base_row["variant_keys"] if variant not in named)
    return reasons, gaps


def integrate(
    base_rows: list[dict],
    candidate_rows: list[dict],
    evidence_rows: list[dict],
    must_review_rows: list[dict] | None = None,
    config: dict | None = None,
    names: dict[str, str] | None = None,
    candidates_sha256: str | None = None,
) -> dict:
    """Score every base row, rank the genes of each case, and say what was done with every
    evidence row. Raises IntegrationRefused, and scores nothing, when an input is invalid.

    ``candidates_sha256`` is the checksum of the candidates file the rows were read from;
    with it, evidence rows that cite a candidates file of another checksum are reported."""
    config = load_defaults() if config is None else config
    errors = config_problems(config) or input_problems(base_rows, candidate_rows, evidence_rows, must_review_rows, names)
    if errors:
        raise IntegrationRefused(errors)
    try:
        joins = cio.join_evidence_to_base(evidence_rows, base_rows)
    except cio.ContractError as error:
        raise IntegrationRefused([str(error)]) from error
    ln = tier_ln_odds(config)
    lines_of = {row["evidence_id"]: _outlier_lines(row) for row in evidence_rows if row["line"] in MODALITY_LINES["rna"]}

    trail: list[dict] = []
    joined_to: dict[int, list[dict]] = {index: [] for index in range(len(base_rows))}
    warnings: list[str] = []
    conflicts = table_conflicts(evidence_rows)
    for row, join in zip(evidence_rows, joins):
        problems = row_problems(row, candidate_rows, config)
        others = conflicts.get(row["evidence_id"], [])
        clash = ""
        if others and row["value"] < 0:
            clash = f"cites the same outlier table as {', '.join(others)}, RNA evidence for the gene; a row against is allowed only when that table holds no called outlier of the gene, so it is not counted"
            problems = problems + [("rna_call_in_same_table", clash)]
            warnings.append(
                f"{row['gene_symbol']}: the RNA row against {row['evidence_id']} and the RNA evidence for the gene in {', '.join(others)} cite the same outlier table. A row against is allowed only when that table "
                "holds no called outlier of the proband in the gene (contracts/README.md, 'What skill 9 writes'), so one of these rows is not valid, and the integrator cannot tell which. "
                "The row against is not counted; the rows are not netted. Check the producer's output."
            )
        elif others:
            clash = f"{', '.join(others)}, RNA evidence against the gene, cites the same outlier table and is not counted; one of these rows is not valid, and the integrator cannot tell which"
        if row["value"] == 0:
            warnings.extend(f"{message} (value 0: nothing is counted either way)" for message in cio.check_splice_prediction(row, candidate_rows, SCHEMA_DIR))
        common = {
            "evidence_id": row["evidence_id"],
            "case_id": cio.case_key(row["case_id"]),
            "gene_id": row["gene_id"],
            "gene_symbol": row["gene_symbol"],
            "evidence_moi": row["moi"],
            "modality": row["modality"],
            "line": row["line"],
            "basis": sorted(row["basis"]),
            "variant_keys": sorted(row["variant_keys"]),
            "value": row["value"],
            "tier": row["tier"],
            "assessable": row["assessable"],
            "sources": sorted({f"{source['type']}:{source['id']}" for source in row["sources"]}),
            "earliest_published": min((source["published"] for source in row["sources"] if source.get("published")), key=lambda date: (cio.date_floor(date), date), default=None),
            "covered_by": [],
            "conflicts_with": others,
            "producer": row["producer"],
        }
        if join["status"] != "joined":
            trail.append({**common, "base_moi": None, "joined_variant_keys": [], "decision": "not_joined", "reason": join["status"], "detail": "joins no row of base_scores.tsv; reported and not scored", "term": 0.0, "term_uncapped": 0.0, "row_cap": None})
            continue
        for index in join["base_rows"]:
            base_row = base_rows[index]
            shared = sorted(set(row["variant_keys"]) & set(base_row["variant_keys"]))
            entry = {**common, "base_moi": base_row["moi"], "joined_variant_keys": shared, **decide(row, base_row, shared, problems, config, ln)}
            if clash and row["value"] > 0:
                entry["detail"] = "; ".join(part for part in (entry["detail"], clash) if part)
            trail.append(entry)
            joined_to[index].append(entry)

    # A gap is something that was never examined: a candidate, line and variant without an
    # evidence row, or a base mode or variant that is in no candidate row.
    gaps = [{**gap, "reason": "no_evidence_row"} for gap in cio.missing_evidence(candidate_rows, evidence_rows, LINES, SCHEMA_DIR)]
    without_candidate, unlisted = candidate_gaps(base_rows, candidate_rows)
    gaps = sorted(gaps + unlisted, key=lambda gap: (str(gap["case_id"]), str(gap["gene_id"]), gap["moi"], gap["line"] or "", str(gap["variant_key"]), gap["reason"]))
    review = review_block(must_review_rows, config)
    file_of = {**FILE_NAMES, **(names or {})}
    # A gene is marked only by a row of the proband: a relative's call is shown in the
    # block and says nothing about the proband's gene.
    reviewed_genes = {(cio.case_key(row["case_id"]), row["gene_id"]) for row in must_review_rows or [] if row["gene_id"] and row["sample_role"] == "proband"}
    base_cases = {cio.case_key(row["case_id"]) for row in base_rows}
    review_cases = {cio.case_key(row["case_id"]) for row in must_review_rows or []}
    strangers = sorted((case for case in review_cases - base_cases), key=repr) if base_rows else []
    for case in strangers:
        warnings.append(f"{file_of['must-review']} holds rows of case {case or '(no case_id)'}, which the base file {file_of['base-scores']} does not hold: they are shown in the must-review block and mark no ranked gene. Check that the files are of the same case.")
    for case in sorted(base_cases - review_cases, key=repr) if must_review_rows is not None else []:
        warnings.append(f"{file_of['must-review']} holds no row of case {case or '(no case_id)'}, which the base file ranks: no statement is made for that case, which is not a normal result.")
    other_candidates = sorted(
        {
            row["evidence_id"]
            for row in evidence_rows
            for source in row["sources"]
            if source["type"] == "file" and (source.get("contract") or "").split("/")[0] == CANDIDATES_CONTRACT and source.get("sha256") and source["sha256"] != candidates_sha256
        }
        if candidates_sha256
        else []
    )
    if other_candidates:
        warnings.append(
            f"{len(other_candidates)} evidence rows, the first {other_candidates[0]}, cite {file_of['candidates']} with another checksum than the file given: the evidence was written for another list of candidates. "
            "Gaps and splice predictions are checked here against the file given."
        )

    modes = []
    for index, base_row in enumerate(base_rows):
        scored = score_base_row(base_row, joined_to[index], lines_of, config, ln)
        if scored["rna_greedy"]:
            warnings.append(
                f"{base_row['gene_symbol']}, {base_row['moi']}: more than {config['rna_observations']['exhaustive_max_rows']} RNA rows ({' and '.join(scored['rna_greedy'])}) share lines of the outlier table; "
                "the rows counted were chosen greedily, by weight, and need not be the heaviest set (rna_observations.exhaustive_max_rows)"
            )
        facts = [cio.variant_facts(base_row, variant) for variant in base_row["variant_keys"]]
        modes.append(
            {
                "case_id": cio.case_key(base_row["case_id"]),
                "gene_id": base_row["gene_id"],
                "gene_symbol": base_row["gene_symbol"],
                "moi": base_row["moi"],
                "exomiser_rank": base_row["rank"],
                **scored,
                "variant_keys": list(base_row["variant_keys"]),
                "acmg_classification": [fact["acmg_classification"] for fact in facts],
                "acmg_evidence": [fact["acmg_evidence"] for fact in facts],
                "clinvar_interpretation": [fact["clinvar_interpretation"] for fact in facts],
                "genmod_rank_score": [fact["genmod_rank_score"] for fact in facts],
                "decisions": {decision: sum(1 for entry in joined_to[index] if entry["decision"] == decision) for decision in DECISIONS},
                "candidate_gap": without_candidate[index],
                "_gene": _gene_key(base_row),
            }
        )
    modes.sort(key=lambda mode: (str(mode["case_id"]), mode["gene_symbol"], str(mode["gene_id"]), mode["moi"]))

    genes = []
    for gene in sorted({mode["_gene"] for mode in modes}, key=repr):
        own = [mode for mode in modes if mode["_gene"] == gene]
        best = max(own, key=lambda mode: (mode["score_logit"], mode["base"], [-ord(c) for c in mode["moi"]]))
        rows_of = [row for row in base_rows if _gene_key(row) == gene]
        label, why = gene_label(rows_of, config)
        case, gene_id = best["case_id"], best["gene_id"]
        # Status and gaps are those of the mode the gene is ranked on: evidence for another
        # mode says nothing about this one.
        of_gene = [gap for gap in gaps if (gap["case_id"], gap["gene_id"]) == (case, gene_id)] if gene_id else []
        gene_gaps = [gap for gap in of_gene if _same_mode(gap["moi"], best["moi"])]
        if best["candidate_gap"] == "no_candidate_row_for_gene":
            status = "not_a_candidate"
        elif best["candidate_gap"]:
            status = "mode_not_a_candidate"
        else:
            status = "gaps" if gene_gaps else "complete"
        genes.append(
            {
                "case_id": case,
                "rank": 0,
                "gene_id": gene_id,
                "gene_symbol": best["gene_symbol"],
                "score": best["score"],
                "score_logit": best["score_logit"],
                "best_moi": best["moi"],
                "base": best["base"],
                "base_logit": best["base_logit"],
                "base_at_bound": best["base_at_bound"],
                "exomiser_rank": min(mode["exomiser_rank"] for mode in own),
                "d": best["d"],
                "total_capped": best["total_capped"],
                "label": label,
                "label_reason": why,
                "evidence_status": status,
                "n_gaps": len(gene_gaps),
                "n_gaps_other_modes": len(of_gene) - len(gene_gaps),
                "decisions": best["decisions"],
                "in_must_review": bool(gene_id) and (case, gene_id) in reviewed_genes,
                "modes": [mode["moi"] for mode in own],
                "variant_keys": best["variant_keys"],
                "genmod_rank_score": best["genmod_rank_score"],
            }
        )
    # Ranked on the logit, which tells apart scores that print alike near 0 and 1.
    genes.sort(key=lambda gene: (str(gene["case_id"]), -gene["score_logit"], -gene["base"], gene["gene_symbol"], str(gene["gene_id"])))
    position: dict[Any, int] = {}
    for gene in genes:
        position[gene["case_id"]] = position.get(gene["case_id"], 0) + 1
        gene["rank"] = position[gene["case_id"]]
    for mode in modes:
        del mode["_gene"]

    unlisted_modes = [
        {"case_id": mode["case_id"], "gene_id": mode["gene_id"], "gene_symbol": mode["gene_symbol"], "moi": mode["moi"], "variant_keys": mode["variant_keys"], "reason": mode["candidate_gap"]}
        for mode in modes
        if mode["candidate_gap"]
    ]
    base_genes = {(cio.case_key(row["case_id"]), row["gene_id"]) for row in base_rows}
    base_modes = {(cio.case_key(row["case_id"]), row["gene_id"], row["moi"]) for row in base_rows}
    unscored = []
    for case, gene_id, symbol, moi in sorted({(cio.case_key(r["case_id"]), r["gene_id"], r["gene_symbol"], r["moi"]) for r in candidate_rows}, key=repr):
        if (case, gene_id) not in base_genes:
            unscored.append({"case_id": case, "gene_id": gene_id, "gene_symbol": symbol, "moi": moi, "reason": "no_base_row_for_gene"})
        elif moi != ANY_MODE and not ({(case, gene_id, moi), (case, gene_id, ANY_MODE)} & base_modes):
            unscored.append({"case_id": case, "gene_id": gene_id, "gene_symbol": symbol, "moi": moi, "reason": "no_base_row_for_mode"})

    trail.sort(key=lambda entry: (str(entry["case_id"]), entry["gene_symbol"], entry["gene_id"], LINES.index(entry["line"]), entry["evidence_id"], str(entry["base_moi"])))
    by_row: dict[str, set[str]] = {}
    for entry in trail:
        by_row.setdefault(entry["evidence_id"], set()).add(entry["decision"])
    order = (*DECISIONS, "not_joined")
    outcome = [next(decision for decision in order if decision in found) for found in by_row.values()]
    if evidence_rows and base_rows and outcome.count("not_joined") == len(outcome):
        warnings.append(f"none of the {len(evidence_rows)} evidence rows joins a row of the base file: every score is its base. Check that the files are of the same case (case_id) and name the genes alike (gene_id).")
    at_zero = sum(1 for mode in modes if mode["base"] == 0)
    at_one = sum(1 for mode in modes if mode["base"] == 1)
    if at_zero or at_one:
        held = [f"{count} of {len(modes)} base rows hold a base of exactly {end}, which stays {side} every other base" for count, end, side in ((at_zero, 0, "below"), (at_one, 1, "above")) if count]
        warnings.append(
            "; ".join(held) + ", whatever the evidence (base_bounds.margin_log_odds). Exomiser's genes.tsv is rounded to four decimals and its JSON is not "
            "(contracts/README.md, 'The combined score as base'): a base file filled from genes.tsv holds every score that rounds to 0.0000 or 1.0000 as that end value, and no evidence brings it back among the other bases. "
            "Check that base_scores.tsv was filled from the JSON."
        )
    warnings = sorted(set(warnings))
    summary = {
        "cases": len({gene["case_id"] for gene in genes}),
        "genes_ranked": len(genes),
        "base_rows_scored": len(modes),
        "candidates": len({(cio.case_key(r["case_id"]), r["gene_id"], r["moi"]) for r in candidate_rows}),
        "candidates_not_scored": len(unscored),
        "base_modes_without_candidate": len(unlisted_modes),
        "base_rows_at_zero": at_zero,
        "base_rows_at_one": at_one,
        "evidence_rows": len(evidence_rows),
        "evidence_rows_by_outcome": {decision: outcome.count(decision) for decision in order},
        "gaps": len(gaps),
        "genes_with_complete_evidence": sum(1 for gene in genes if gene["evidence_status"] == "complete"),
        "rna_rows_covered": len({entry["evidence_id"] for entry in trail if entry["reason"] == "same_observation_counted_once"}),
        "rna_packings_greedy": sum(len(mode["rna_greedy"]) for mode in modes),
        "rna_rows_in_conflict": len(conflicts),
        "must_review_provided": review["provided"],
        "must_review_rows": len(review["rows"]),
        "must_review_cases_not_in_base": strangers,
        "evidence_rows_citing_other_candidates": len(other_candidates),
        "defaults_overridden": list(config.get("overridden", [])),
        "warnings": len(warnings),
    }
    return {
        "summary": summary,
        "genes": genes,
        "modes": modes,
        "trail": trail,
        "gaps": gaps,
        "unscored_candidates": unscored,
        "base_modes_without_candidate": unlisted_modes,
        "warnings": warnings,
        "must_review": review,
        "config": copy.deepcopy(config),
    }
