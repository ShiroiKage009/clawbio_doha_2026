#!/usr/bin/env python3
"""rna-evidence-linker: join RNA outlier calls to candidate variants.

Reads outliers.tsv (outliers/0.9), candidates.tsv (candidates/1.0) and, where given,
blood_expression.tsv (blood-expression/1.0), and writes evidence.jsonl (evidence-row/1.0):
one or more rows on the RNA line for every candidate variant, keeping "the RNA says
nothing" (not assessable) apart from "looked, nothing found" and from evidence against.
The rules are in rel_rules.py and SKILL.md; every tunable is in rel_defaults.json.

Only the expression rows of outliers.tsv are read (``ACCEPTED_OUTLIER_TYPES``). A splicing
or an allelic row, whatever it holds, reaches no rule, is cited by no row and moves no
value; the run counts such rows and says so in the report, in result.json and on stderr.

Every input is validated with the skill's own copy of the contract reader
(rel_contract_io.py, schemas/), every row's file sources are checked against the files
with ``check_file_sources`` before ``verified`` is set, and every row is validated before
it is written.
"""

from __future__ import annotations

import argparse
import datetime
import hashlib
import importlib.util
import json
import sys
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
SKILL_NAME = "rna-evidence-linker"
SCHEMA_DIR = SKILL_DIR / "schemas"
DEFAULTS_FILE = SKILL_DIR / "rel_defaults.json"
DEMO_DIR = SKILL_DIR / "demo"
INPUT_NAMES = {"outliers": "outliers.tsv", "candidates": "candidates.tsv", "blood": "blood_expression.tsv"}
LINE = "observed_outlier"
# The kinds of outlier row this skill reads from outliers.tsv. The project's only writer of
# the table, rna-expression-outliers, writes expression rows; a splicing or an allelic
# table written by hand is not an accepted input, and RNA evidence against a gene cannot
# come from one (user, 13 December 2026; contracts/README.md, "RNA evidence and the tested
# set"). This is a decision, not a tunable: it is in no defaults entry, and no flag,
# --config entry or argument changes it.
ACCEPTED_OUTLIER_TYPES = frozenset({"expression"})
OUTLIERS_WRITER = "rna-expression-outliers"
DISCLAIMER = (
    "ClawBio is a research and educational tool. It is not a medical device and does not "
    "provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
)

try:
    from clawbio.common.reproducibility import ReproCommand, ReproPath, write_checksums, write_environment_yml, write_portable_commands_sh
    from clawbio.common.report import skill_version, write_result_json
except ImportError:  # run from a checkout without the package installed
    sys.path.insert(0, str(SKILL_DIR.parents[1]))
    from clawbio.common.reproducibility import ReproCommand, ReproPath, write_checksums, write_environment_yml, write_portable_commands_sh
    from clawbio.common.report import skill_version, write_result_json


def _load_sibling(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


cio = _load_sibling("rel_contract_io")
rules = _load_sibling("rel_rules")
VERSION = skill_version(__file__)


class LinkError(Exception):
    """An input or a setting the skill refuses; the message says which."""


# ---------------------------------------------------------------- defaults


def load_defaults(config: Path | None) -> dict:
    """The values of rel_defaults.json, with the entries of a --config JSON file over them."""
    raw = json.loads(DEFAULTS_FILE.read_text(encoding="utf-8"))
    values = {name: entry["value"] for name, entry in raw.items() if not name.startswith("_")}
    if config is not None:
        try:
            override = json.loads(Path(config).read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as error:
            raise LinkError(f"cannot read --config {Path(config).name}: {error}") from error
        unknown = sorted(set(override) - set(values))
        if unknown:
            raise LinkError(f"--config names unknown settings: {unknown}")
        values.update(override)
    return values


def _resolve(defaults: dict) -> dict:
    """Check the settings against the schemas and fill in what the schemas say: the scope of
    each read-support statistic and the name of the splice-score column."""
    cfg = dict(defaults)
    outliers = cio.load_schema("outliers", SCHEMA_DIR)
    candidates = cio.load_schema("candidates", SCHEMA_DIR)
    entries = []
    for entry in cfg["read_support"]:
        scope = outliers["properties"].get(entry.get("statistic"), {}).get("x-read-support")
        cutoff = entry.get("cutoff")
        if scope is None:
            raise LinkError(f"read_support names {entry.get('statistic')!r}, which the outlier table does not mark as read support")
        if not isinstance(cutoff, (int, float)) or isinstance(cutoff, bool) or cutoff <= 0:
            raise LinkError(f"read_support cut-off for {entry['statistic']} must be a number above zero")
        entries.append({"statistic": entry["statistic"], "scope": scope, "cutoff": cutoff})
    if not any(entry["scope"] == "gene" for entry in entries):
        raise LinkError("read_support needs at least one gene-level statistic; reads on one junction do not show that the gene is covered")
    if not any(entry["scope"] == "junction" for entry in entries):
        raise LinkError("read_support needs at least one junction-level statistic; reads over the gene do not show that splicing was tested at the variant")
    cfg["read_support"] = sorted(entries, key=lambda entry: (entry["scope"] != "gene", entry["statistic"]))
    names = [name for name, prop in candidates["properties"].items() if prop.get("x-splice-score")]
    if len(names) != 1:
        raise LinkError(f"the candidates schema marks {len(names)} splice-score columns; expected one")
    cfg["splice_score_name"] = names[0]
    if not 0 < cfg["splice_against_max"] < cfg["splice_candidate_min"] <= 1:
        raise LinkError("splice cut-offs must satisfy 0 < splice_against_max < splice_candidate_min <= 1")
    caps = cfg["tier_caps"]
    order = caps["order"]
    tiers = cio.load_schema("evidence-row", SCHEMA_DIR)["$defs"]["tier"]["enum"]
    if sorted(order) != sorted(tiers) or caps["for"] not in order or caps["against"] not in order:
        raise LinkError(f"tier_caps must order the tiers of the evidence-row schema ({', '.join(tiers)}) and name one as the cap for and one as the cap against")
    negative = cfg["negative"]
    if not -1 <= negative["value"] < 0 or negative["tier"] not in order[: order.index(caps["against"]) + 1]:
        raise LinkError(f"negative must have a value below zero, at least -1, and a tier no higher than the cap against in tier_caps ({caps['against']})")
    for kind in rules.POSITIVE_TAG:
        prior = cfg["positive"][kind]
        names = ["value"] + ([name for name in rules.SPLICING_GRADES.values() if name != "value"] if kind == "splicing" else [])
        for name in names:
            value = prior.get(name)
            if not isinstance(value, (int, float)) or isinstance(value, bool) or not 0 < value <= 1:
                raise LinkError(f"positive.{kind}.{name} must be a number above 0 and at most 1")
        if prior["tier"] not in order[: order.index(caps["for"]) + 1]:
            raise LinkError(f"positive.{kind} must have a tier no higher than the cap for in tier_caps ({caps['for']})")
    splicing = cfg["positive"]["splicing"]
    if max(splicing["value_position_only"], splicing["value_inside_junction"]) > splicing["value"]:
        raise LinkError("positive.splicing: a partial fit (value_position_only, value_inside_junction) cannot count more than the full fit (value)")
    for name, least in (("junction_flank_bp", 0), ("junction_max_span_bp", 1)):
        if not isinstance(cfg[name], int) or isinstance(cfg[name], bool) or cfg[name] < least:
            raise LinkError(f"{name} must be a whole number of bases, {least} or more")
    for name in ("against_requires_nearby_junction", "against_when_blood_unknown"):
        if not isinstance(cfg[name], bool):
            raise LinkError(f"{name} must be true or false")
    return cfg


# ------------------------------------------------------------------ inputs


def _read_table(path: Path, contract: str) -> list[tuple[str, dict]]:
    """The data lines of a contract TSV file as (text, typed row), after validating the file."""
    schema = cio.load_schema(contract, SCHEMA_DIR)
    try:
        rows = cio.read_tsv(path, schema)
    except (cio.ContractError, OSError) as error:
        raise LinkError(f"{Path(path).name} is not a valid {schema['x-contract']} file: {error}") from error
    problems = cio.validate_rows(rows, schema)
    if problems:
        raise LinkError(f"{Path(path).name} breaks {schema['x-contract']}: {problems[0]}" + (f" (and {len(problems) - 1} more)" if len(problems) > 1 else ""))
    lines = Path(path).read_bytes().decode("utf-8").split("\n")[2:]
    if lines and lines[-1] == "":
        lines.pop()
    if len(lines) != len(rows):
        raise LinkError(f"{Path(path).name}: {len(lines)} data lines but {len(rows)} rows read")
    return list(zip(lines, rows))


def read_lines(outliers: list[tuple[str, dict]]) -> tuple[list[tuple[str, dict]], list[tuple[str, dict]]]:
    """The lines of the outlier table that the skill reads, and those it does not. A line
    is read when its ``outlier_type`` is accepted, and by nothing else on the line: no
    value of a splicing or an allelic row can bring it among the lines the rules see."""
    read = [pair for pair in outliers if pair[1]["outlier_type"] in ACCEPTED_OUTLIER_TYPES]
    return read, [pair for pair in outliers if pair[1]["outlier_type"] not in ACCEPTED_OUTLIER_TYPES]


def not_read_summary(not_read: list[tuple[str, dict]], candidates: list[tuple[str, dict]]) -> dict:
    """What the run reports of the lines it did not read: per kind, how many and how many
    of them called; and, for each candidate gene that such a line of the proband names
    (by identifier, by symbol or among its other names), how many and how many called.
    This is a count for the reader. It is no evidence, and no statement that a gene was
    tested."""
    kinds = [kind for kind in cio.load_schema("outliers", SCHEMA_DIR)["properties"]["outlier_type"]["enum"] if kind not in ACCEPTED_OUTLIER_TYPES]
    counts = {kind: {"rows": sum(1 for _, line in not_read if line["outlier_type"] == kind),
                     "called": sum(1 for _, line in not_read if line["outlier_type"] == kind and line["is_outlier"] is True)} for kind in kinds}
    genes: dict[tuple, dict] = {}
    for _, candidate in candidates:
        case = cio.case_key(candidate.get("case_id"))
        key = (case or "", candidate["gene_id"])
        if key in genes:
            continue
        ids, names = rules.gene_ids(candidate), {candidate["gene_symbol"]}
        naming = [line for _, line in not_read if line["sample_role"] == "proband" and cio.case_key(line.get("case_id")) == case and rules.names_gene(line, ids, names)]
        if naming:
            genes[key] = {"case_id": case or "", "gene_id": candidate["gene_id"], "gene_symbol": candidate["gene_symbol"], "rows": len(naming),
                          "called": sum(1 for line in naming if line["is_outlier"] is True), "kinds": sorted({line["outlier_type"] for line in naming})}
    return {"counts": counts, "candidate_genes": [genes[key] for key in sorted(genes)]}


def not_read_warning(summary: dict, name: str) -> list[str]:
    held = [f"{count['rows']} {kind}" for kind, count in summary["counts"].items() if count["rows"]]
    if not held:
        return []
    called = sum(count["called"] for count in summary["counts"].values())
    read = ", ".join(sorted(ACCEPTED_OUTLIER_TYPES))
    return [f"{name} holds {' and '.join(held)} row(s), {called} of them called, which were not read: this skill reads {read} rows only, as {OUTLIERS_WRITER} writes them, "
            "and a splicing or allelic table written by hand is not an accepted input. No evidence row rests on them, for or against, and they do not show that a gene was tested"]


def _blood_ids(row: dict) -> set[str]:
    return {value for value in (row.get("gene_id"), row.get("ensembl_gene_id")) if value}


def _blood_line(blood: list[tuple[str, dict]], candidate: dict) -> tuple[str, dict] | None:
    """The gene's line of the blood reference. A line names the gene when its gene_id or
    its ensembl_gene_id is the candidate's gene_id or ensembl_gene_id: a reference keyed by
    Ensembl identifier still speaks for a candidate keyed by HGNC identifier. The case's
    own line comes before one made outside a case, and a line with the candidate's own
    gene_id before one matched through the Ensembl identifier only."""
    case = cio.case_key(candidate.get("case_id"))
    ids = rules.gene_ids(candidate)
    found = [pair for pair in blood if _blood_ids(pair[1]) & ids and cio.case_key(pair[1].get("case_id")) in (case, None)]
    found.sort(key=lambda pair: (cio.case_key(pair[1].get("case_id")) != case, pair[1]["gene_id"] != candidate["gene_id"], pair[0]))
    return found[0] if found else None


# -------------------------------------------------------------------- rows


def _source(name: str, sha: str, contract: str, text: str, locator: str, retrieved: str) -> dict:
    return {"type": "file", "id": name, "sha256": sha, "contract": contract, "published": None, "quote": text,
            "locator": locator, "retrieved": retrieved, "verified": False}


def _evidence_id(candidate: dict, decision, quotes: list[str]) -> str:
    case = cio.case_key(candidate.get("case_id"))
    digest = hashlib.sha256(json.dumps([case, candidate["gene_id"], candidate["moi"], candidate.get("variant_key"), decision.outcome, decision.kind, sorted(quotes)]).encode("utf-8")).hexdigest()[:16]
    return f"{case}.{SKILL_NAME}.{digest}" if case else f"{SKILL_NAME}.{digest}"


def _locator(line: dict) -> str:
    call = "called" if line["is_outlier"] else "tested, not called"
    return f"{line['sample_id']}, {line.get('gene_symbol') or line.get('gene_id')}, {line['outlier_type']}, {call}"


def _called_line(line: dict) -> dict:
    """What the report lists of a called outlier line that a row of value 0 looked at."""
    effect = line.get("effect_size")
    where = {"splicing": f"{line['contig']}:{line['start']}-{line['end']}" if rules.junction_key(line) else "",
             "allelic": line.get("variant_key") or ""}.get(line["outlier_type"], "")
    return {"sample_id": line["sample_id"], "outlier_type": line["outlier_type"], "gene_symbol": line.get("gene_symbol") or "", "gene_id": line.get("gene_id") or "",
            "where": where, "effect": f"{line.get('effect_metric')} {effect:g}" if effect is not None and line.get("effect_metric") else "",
            "padj_used": line["padj_used"], "padj": line.get(line["padj_used"]), "padj_cutoff": line["padj_cutoff"], "effect_cutoff": line.get("effect_cutoff")}


# What tables/rna_links.tsv records of each line a row looked at.
LOOKED_AT_KEYS = ("id", "sha256", "locator", "quote")


def found_nothing(row: dict) -> bool:
    """An assessable row of value 0: the RNA was read and found nothing for the variant.
    contracts/README.md: such a row has 'assessable: true, value 0 and no sources'."""
    return row["assessable"] is True and row["value"] == 0


def build_rows(candidates: list[tuple[str, dict]], outliers: list[tuple[str, dict]], blood: list[tuple[str, dict]], files: dict, cfg: dict, retrieved: str) -> tuple[list[dict], list[dict]]:
    """Evidence rows (not yet verified) and one table record per row, for every candidate."""
    rows, records = [], []
    # The proband's lines of each case, indexed by every name a line gives its gene and by
    # junction: decide() is handed the lines that can bear on the candidate and no other.
    by_case: dict[str | None, list] = {}
    for pair in outliers:
        if pair[1]["sample_role"] == "proband":
            by_case.setdefault(cio.case_key(pair[1].get("case_id")), []).append(pair)
    index = {case: rules.LineIndex(pairs) for case, pairs in by_case.items()}
    for candidate_text, candidate in candidates:
        case = cio.case_key(candidate.get("case_id"))
        lines = index[case].select(candidate) if case in index else []
        blood_pair = _blood_line(blood, candidate)
        for decision in rules.decide(candidate, lines, blood_pair[1] if blood_pair else None, cfg):
            for _, line in decision.outlier_lines:
                if line["outlier_type"] not in ACCEPTED_OUTLIER_TYPES:
                    raise LinkError(f"a row for {candidate['gene_symbol']} would cite a {line['outlier_type']} line of the outlier table, a kind that is not read; nothing is written")
            sources = [_source(files["outliers"][0], files["outliers"][1], files["outliers"][2], text, _locator(line), retrieved) for text, line in sorted(decision.outlier_lines, key=lambda pair: pair[0])]
            if decision.cite_blood and blood_pair:
                sources.append(_source(files["blood"][0], files["blood"][1], files["blood"][2], blood_pair[0], f"{blood_pair[1]['gene_symbol']}, {blood_pair[1]['blood_status']}", retrieved))
            sources.append(_source(files["candidates"][0], files["candidates"][1], files["candidates"][2], candidate_text,
                                   f"{candidate['gene_symbol']}, {candidate.get('variant_key') or 'no variant'}, {cfg['splice_score_name']}", retrieved))
            row = {
                "contract": cio.load_schema("evidence-row", SCHEMA_DIR)["x-contract"],
                "evidence_id": _evidence_id(candidate, decision, [s["quote"] for s in sources]),
                "case_id": candidate.get("case_id"),
                "gene_id": candidate["gene_id"],
                "gene_symbol": candidate["gene_symbol"],
                "moi": candidate["moi"],
                "genome_build": candidate["genome_build"],
                "variant_keys": [candidate["variant_key"]] if candidate.get("variant_key") else [],
                "modality": "rna",
                "line": LINE,
                "basis": decision.basis,
                "value": decision.value,
                "tier": decision.tier,
                "assessable": decision.outcome != "not_assessable",
                "rationale": decision.rationale,
                "sources": sources,
                "producer": {"skill": SKILL_NAME, "version": VERSION, "model": None, "effort": None},
            }
            for name in ("not_assessable_reason", "read_support", "splice_cutoff", "call_cutoffs"):
                if getattr(decision, name) is not None:
                    row[name] = getattr(decision, name)
            rows.append(row)
            records.append({"evidence_id": row["evidence_id"], "case_id": case or "", "gene_id": candidate["gene_id"], "gene_symbol": candidate["gene_symbol"],
                            "moi": candidate["moi"], "variant_key": candidate.get("variant_key") or "", "outcome": decision.outcome, "reason": decision.reason,
                            "observation": decision.kind or "", "value": decision.value, "tier": decision.tier or "",
                            "splice_class": rules.splice_class(candidate.get("spliceai_score"), cfg["splice_candidate_min"], cfg["splice_against_max"]) if candidate.get("variant_key") else "",
                            "blood_status": blood_pair[1]["blood_status"] if blood_pair else "",
                            "called_not_counted": [_called_line(line) for _, line in sorted(decision.outlier_lines, key=lambda pair: pair[0])
                                                   if decision.value == 0 and line["is_outlier"] is True],
                            "looked_at": [{key: s[key] for key in LOOKED_AT_KEYS} for s in sources]})
    return rows, records


def case_warnings(candidates: list[tuple[str, dict]], outliers: list[tuple[str, dict]], name: str) -> list[str]:
    """Say when the lines read from the outlier table hold no proband line for a case of
    the candidates: every candidate of that case is then not assessable, which is usually a
    mismatch of case identifiers rather than a finding. ``outliers`` are the lines read."""
    kinds = "/".join(sorted(ACCEPTED_OUTLIER_TYPES))
    held = {cio.case_key(row.get("case_id")) for _, row in outliers if row["sample_role"] == "proband"}
    wanted = {cio.case_key(row.get("case_id")) for _, row in candidates}
    shown = sorted(case or "(no case)" for case in held)
    return [f"{name} holds no proband {kinds} line for case {case or '(no case)'}" + (f"; it holds such lines of {', '.join(shown)}" if shown else "")
            + ": every candidate of that case is not assessable" for case in sorted(wanted - held, key=lambda c: c or "")]


def blood_warnings(candidates: list[tuple[str, dict]], blood: list[tuple[str, dict]], name: str) -> list[str]:
    """Say when a blood reference was given and names none of the candidates: every gene is
    then read as 'no measurement', which is usually a mismatch of identifiers."""
    if not blood or not candidates or any(_blood_line(blood, row) for _, row in candidates):
        return []
    return [f"{name} matches no candidate by gene_id or ensembl_gene_id: every candidate is read as having no blood measurement"]


def _row_order(row: dict) -> tuple:
    return (cio.case_key(row.get("case_id")) or "", row["gene_id"], row["moi"], (row["variant_keys"] or [""])[0], row["evidence_id"])


def link_files(outliers_path: Path, candidates_path: Path, blood_path: Path | None, defaults: dict, retrieved: str, records_out: list | None = None, warnings_out: list | None = None,
               not_read_out: dict | None = None) -> list[dict]:
    """Read the three files, decide every candidate, check and verify the rows; return them
    in a fixed order. Raises LinkError on an input or a setting it refuses.

    The whole outlier table is validated, and only its lines of an accepted kind are read
    (``read_lines``). The others reach no rule and no check of this function; their count
    goes to ``not_read_out`` (``not_read_summary``) and into one warning."""
    cfg = _resolve(defaults)
    paths = {"outliers": Path(outliers_path), "candidates": Path(candidates_path)}
    if blood_path is not None:
        paths["blood"] = Path(blood_path)
    names = [p.name for p in paths.values()]
    if len(set(names)) != len(names):
        raise LinkError(f"two inputs have the same file name ({names}); a file source names a file without its folder")
    candidates = _read_table(paths["candidates"], "candidates")
    outliers, not_read = read_lines(_read_table(paths["outliers"], "outliers"))
    unread = not_read_summary(not_read, candidates)
    if not_read_out is not None:
        not_read_out.update(unread)
    blood = _read_table(paths["blood"], "blood-expression") if "blood" in paths else []
    builds = {row["genome_build"] for _, row in candidates} | {row["genome_build"] for _, row in outliers}
    if len(builds) > 1:
        raise LinkError(f"the candidates and the outlier table are on different genome builds: {sorted(builds)}")
    if warnings_out is not None:
        warnings_out.extend(not_read_warning(unread, paths["outliers"].name))
        warnings_out.extend(case_warnings(candidates, outliers, paths["outliers"].name))
        if "blood" in paths:
            warnings_out.extend(blood_warnings(candidates, blood, paths["blood"].name))
    contracts = {"outliers": "outliers", "candidates": "candidates", "blood": "blood-expression"}
    files = {key: (path.name, cio.sha256_of(path), cio.load_schema(contracts[key], SCHEMA_DIR)["x-contract"]) for key, path in paths.items()}
    files.setdefault("blood", None)
    rows, records = build_rows(candidates, outliers, blood, files, cfg, retrieved)

    problems = cio.check_file_sources(rows, {path.name: path for path in paths.values()}, SCHEMA_DIR)
    if problems:
        raise LinkError(f"a row failed the check of its file sources, so none is written: {problems[0]}")
    # Every row was checked with the lines it looked at, so the links table's record of
    # them is checked too; a row that found nothing then drops them, as the contract says.
    for row in rows:
        if found_nothing(row):
            row["sources"] = []
        for source in row["sources"]:
            source["verified"] = True
    schema = cio.load_schema("evidence-row", SCHEMA_DIR)
    problems = cio.validate_rows(rows, schema)
    if problems:
        raise LinkError(f"a row breaks {schema['x-contract']}, so none is written: {problems[0]}")
    gaps = cio.missing_evidence([row for _, row in candidates], rows, [LINE], SCHEMA_DIR)
    if gaps:
        raise LinkError(f"a candidate has no RNA row: {gaps[0]}")
    order = sorted(range(len(rows)), key=lambda i: _row_order(rows[i]))
    if records_out is not None:
        records_out.extend(records[i] for i in order)
    return [rows[i] for i in order]


# ------------------------------------------------------------------ output

TABLE_COLUMNS = ["evidence_id", "case_id", "gene_id", "gene_symbol", "moi", "variant_key", "outcome", "reason", "observation", "value", "tier", "splice_class", "blood_status",
                 "n_called_not_counted", "looked_at"]


def _cell(value) -> str:
    # looked_at is a list of lines that themselves hold tabs: JSON escapes them.
    return json.dumps(value, ensure_ascii=False, separators=(",", ":")) if isinstance(value, list) else str(value)


def _write_table(records: list[dict], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    def cell(record: dict, column: str) -> str:
        return str(len(record["called_not_counted"])) if column == "n_called_not_counted" else _cell(record[column])

    text = "\t".join(TABLE_COLUMNS) + "\n" + "".join("\t".join(cell(record, c) for c in TABLE_COLUMNS) + "\n" for record in records)
    path.write_bytes(text.encode("utf-8"))


def _not_read_section(unread: dict) -> list[str]:
    read = ", ".join(sorted(ACCEPTED_OUTLIER_TYPES))
    lines = ["## Outlier rows not read", "",
             f"This skill reads the {read} rows of the outlier table and no other kind. {OUTLIERS_WRITER}, the project's only writer of the table, tests {read} only; "
             "splicing and allele-specific expression are not assessable from its table, and the absence of such a test is never evidence that the proband has no such outlier.", ""]
    if not any(count["rows"] for count in unread["counts"].values()):
        return lines + [f"None: the table holds {read} rows only."]
    lines += ["The table also holds the rows below. A splicing or allelic table written by hand is not an accepted input: these rows were not read, whatever they hold. "
              "They are no evidence for or against any gene, and they do not show that a gene was tested.", "",
              "| Kind | Rows | Called |", "|---|---|---|"]
    lines += [f"| {kind} | {count['rows']} | {count['called']} |" for kind, count in unread["counts"].items()]
    if unread["candidate_genes"]:
        lines += ["", "Candidate genes that such rows of the proband name:", "", "| Gene | Rows not read | Called |", "|---|---|---|"]
        lines += [f"| {gene['gene_symbol']} ({gene['gene_id']}) | {gene['rows']} | {gene['called']} |" for gene in unread["candidate_genes"]]
    return lines


def _report(rows: list[dict], records: list[dict], inputs: dict, cfg: dict, contracts: dict, warnings: list[str], unread: dict) -> str:
    counts = {outcome: sum(1 for r in records if r["outcome"] == outcome) for outcome in ("positive", "negative", "no_effect", "not_assessable")}
    lines = [
        "# RNA evidence linker report",
        "",
        f"**Inputs**: `{inputs['outliers']}` ({contracts['outliers']}), `{inputs['candidates']}` ({contracts['candidates']})"
        + (f", `{inputs['blood']}` ({contracts['blood']})" if inputs.get("blood") else ", no blood expression table") + "  ",
        f"**Skill version**: {VERSION}  ",
        f"**Rows written**: {len(rows)} on the RNA line (`evidence.jsonl`, {contracts['evidence']})",
        "",
        "| Outcome | Rows | Meaning |",
        "|---|---|---|",
        f"| evidence for | {counts['positive']} | A called expression outlier of the proband fits the variant's predicted effect |",
        f"| evidence against | {counts['negative']} | Needs a splicing test with reads at the variant. Splicing rows are not read, so no row is against: the RNA supports a variant or is silent |",
        f"| assessed, nothing | {counts['no_effect']} | The RNA was read and bears on nothing for this variant (value 0) |",
        f"| not assessable | {counts['not_assessable']} | The RNA cannot say anything for this variant (value 0, never negative) |",
        "",
    ]
    if warnings:
        lines += ["## Warnings", ""] + [f"- {w}" for w in warnings] + [""]
    lines += [
        "## Rows",
        "",
        "| Gene | Mode | Variant | Splice prediction | Blood | Outcome | Observation | Value | Tier | Reason |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    for r in records:
        lines.append(f"| {r['gene_symbol']} ({r['gene_id']}) | {r['moi']} | {r['variant_key'] or '-'} | {r['splice_class'] or '-'} | {r['blood_status'] or '-'} | {r['outcome']} | {r['observation'] or '-'} | {r['value']:g} | {r['tier'] or '-'} | {r['reason']} |")
    lines += ["", "## Called outliers that no row counts", ""]
    uncounted = [(r, called) for r in records for called in r["called_not_counted"]]
    if uncounted:
        lines += [
            "Called outlier lines of the proband that a row of value 0 looked at: a call in the gene of a candidate without a variant, a call that does not fit the variant, "
            "one that cannot be compared with it, or one that names the gene under another name or at its junction. None of them counts; each is cited or traced in `tables/rna_links.tsv`.",
            "",
            "| Gene | Variant | Reason | Sample | Kind | Where | Effect | Adjusted p | Called at | Gene on the line |",
            "|---|---|---|---|---|---|---|---|---|---|",
        ]
        for r, called in uncounted:
            cut = f"{called['padj_used']} at most {called['padj_cutoff']:g}" + (f", absolute effect at least {called['effect_cutoff']:g}" if called["effect_cutoff"] is not None else "")
            padj = f"{called['padj']:g}" if called["padj"] is not None else "-"
            lines.append(f"| {r['gene_symbol']} ({r['gene_id']}) | {r['variant_key'] or '-'} | {r['reason']} | {called['sample_id']} | {called['outlier_type']} | {called['where'] or '-'} | "
                         f"{called['effect'] or '-'} | {padj} | {cut} | {called['gene_symbol'] or called['gene_id'] or '-'} |")
    else:
        lines.append("None.")
    lines += [""] + _not_read_section(unread)
    support = ", ".join(f"{e['statistic']} at least {e['cutoff']:g} ({e['scope']} level)" for e in cfg["read_support"])
    grades = cfg["positive"]["splicing"]
    lines += [
        "",
        "## Cut-offs applied",
        "",
        f"- Outlier rows read: {', '.join(sorted(ACCEPTED_OUTLIER_TYPES))}. The cut-offs below on read support, junctions and splicing outliers belong to the rules for splicing rows; "
        "they are kept in the defaults and were applied to no row of this run.",
        f"- Splicing candidate: {cfg['splice_score_name']} at least {cfg['splice_candidate_min']:g}; at most {cfg['splice_against_max']:g} argues against (PLAN.md 5.2, Walker 2023). "
        "A called lower-expression outlier fits a splicing candidate.",
        f"- Read support before 'tested, nothing called' counts against: {support}, all on one line (project prior).",
        f"- A variant is at a junction when it lies within {cfg['junction_flank_bp']} bases of the junction's first or last base (project prior); "
        f"evidence against {'needs' if cfg['against_requires_nearby_junction'] else 'does not need'} such a tested junction, and never rests on a junction longer than {cfg['junction_max_span_bp']} bases.",
        f"- A called splicing outlier counts {grades['value']:g} with a junction end at the variant and a predicted splice effect, {grades['value_position_only']:g} on position alone, "
        f"{grades['value_inside_junction']:g} for a variant with a predicted splice effect inside a junction of at most {cfg['junction_max_span_bp']} bases, and nothing otherwise (project prior).",
        f"- No blood measurement for a gene: the proband's own reads {'decide' if cfg['against_when_blood_unknown'] else 'do not suffice for evidence against'}; `not_expressed` always makes the gene not assessable.",
        "- Whether a line is a called outlier is the outlier table's own call, with the cut-offs each line records; positive rows copy them into `call_cutoffs`.",
        "",
        "## Limits",
        "",
        f"- `{contracts['outliers']}` is provisional. Its splicing and allelic rows have no writer in this project and are not read, so evidence against, which needs a splicing test, is never written.",
        "- Splicing was not tested: a splice variant without an expression outlier is not assessable here, never negative.",
        "- Blood RNA cannot show splicing or expression specific to another tissue: a not-assessable or zero row is no statement about the variant.",
        "- The skill cannot tell who wrote a table. Expression rows are read as they stand, with the cut-offs each line records.",
        "- Rows that cite lines of two proband samples for what may be one event are not merged here.",
        "",
        f"*{DISCLAIMER}*",
        "",
    ]
    return "\n".join(lines)


def run(output_dir: Path, outliers: Path, candidates: Path, blood: Path | None, *, config: Path | None = None, retrieved: str | None = None, argv_record: list | None = None) -> dict:
    output_dir = Path(output_dir)
    if (output_dir / "evidence.jsonl").exists():
        raise LinkError(f"{output_dir.name} already holds evidence.jsonl; choose an empty output folder")
    defaults = load_defaults(config)
    date = retrieved or datetime.date.today().isoformat()
    records: list[dict] = []
    warnings: list[str] = []
    unread: dict = {}
    rows = link_files(outliers, candidates, blood, defaults, date, records, warnings, unread)
    cfg = _resolve(defaults)
    output_dir.mkdir(parents=True, exist_ok=True)
    cio.write_jsonl(rows, output_dir / "evidence.jsonl")
    _write_table(records, output_dir / "tables" / "rna_links.tsv")
    contracts = {key: cio.load_schema(name, SCHEMA_DIR)["x-contract"] for key, name in (("outliers", "outliers"), ("candidates", "candidates"), ("blood", "blood-expression"), ("evidence", "evidence-row"))}
    inputs = {"outliers": Path(outliers).name, "candidates": Path(candidates).name, "blood": Path(blood).name if blood else None}
    (output_dir / "report.md").write_bytes(_report(rows, records, inputs, cfg, contracts, warnings, unread).encode("utf-8"))
    for warning in warnings:
        print(f"warning: {warning}", file=sys.stderr)
    summary = {
        "n_rows": len(rows),
        "n_candidates": len({(r["case_id"], r["gene_id"], r["moi"], r["variant_key"]) for r in records}),
        "outcomes": {outcome: sum(1 for r in records if r["outcome"] == outcome) for outcome in ("positive", "negative", "no_effect", "not_assessable")},
        "contracts": contracts,
        "provisional_contracts": sorted(v for v in contracts.values() if v.endswith("/0.9")),
        "outlier_types_read": sorted(ACCEPTED_OUTLIER_TYPES),
        "outlier_rows_not_read": unread["counts"],
        "warnings": warnings,
    }
    data = {"inputs": inputs, "retrieved": date, "defaults": defaults, "outlier_rows_not_read": unread, "rows": records}
    write_result_json(output_dir, SKILL_NAME, VERSION, summary, data, input_checksum=cio.sha256_of(Path(outliers)))
    _reproducibility(output_dir, argv_record or ["--outliers", ReproPath(Path(outliers).resolve()), "--candidates", ReproPath(Path(candidates).resolve())]
                     + (["--blood-expression", ReproPath(Path(blood).resolve())] if blood else []) + ["--retrieved", date, "--output", ReproPath(output_dir, anchor="output_dir")])
    return summary


def _reproducibility(output_dir: Path, args: list) -> None:
    write_portable_commands_sh(
        output_dir,
        ReproCommand(script_path=Path("skills") / SKILL_NAME / "rna_evidence_linker.py", args=args, comment=f"{SKILL_NAME} {VERSION}"),
        repo_root=SKILL_DIR.parents[1],
    )
    write_environment_yml(output_dir, f"clawbio-{SKILL_NAME}", ["jsonschema>=4.26.0"])
    files = sorted(p for p in output_dir.rglob("*") if p.is_file() and p.name != "checksums.sha256")
    write_checksums(files, output_dir, anchor=output_dir)


# --------------------------------------------------------------------- CLI


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Join RNA outlier calls (outliers.tsv) to candidate variants (candidates.tsv) and write evidence rows on the RNA line.")
    parser.add_argument("--input", type=Path, help="folder holding outliers.tsv, candidates.tsv and, optionally, blood_expression.tsv")
    parser.add_argument("--outliers", type=Path, help="outliers.tsv (outliers/0.9); overrides --input")
    parser.add_argument("--candidates", type=Path, help="candidates.tsv (candidates/1.0); overrides --input")
    parser.add_argument("--blood-expression", type=Path, help="blood_expression.tsv (blood-expression/1.0); optional; overrides --input")
    parser.add_argument("--output", type=Path, help="output folder")
    parser.add_argument("--demo", action="store_true", help="run on the bundled synthetic tables")
    parser.add_argument("--config", type=Path, default=None, help="JSON file of {name: value} overriding rel_defaults.json")
    parser.add_argument("--retrieved", default=None, help="date written as 'retrieved' on every source (YYYY-MM-DD); default today, the demo's from the defaults file")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if not args.output:
            raise LinkError("--output is required")
        folder = DEMO_DIR if args.demo else args.input
        paths = {key: (folder / name if folder else None) for key, name in INPUT_NAMES.items()}
        for key, value in (("outliers", args.outliers), ("candidates", args.candidates), ("blood", args.blood_expression)):
            if value is not None:
                paths[key] = value
        if paths["blood"] is not None and not paths["blood"].exists() and args.blood_expression is None:
            paths["blood"] = None
        if paths["outliers"] is None or paths["candidates"] is None:
            raise LinkError("give --input <folder>, or --outliers and --candidates, or --demo")
        retrieved = args.retrieved
        if retrieved is not None:
            try:
                datetime.date.fromisoformat(retrieved)
            except ValueError as error:
                raise LinkError(f"--retrieved must be a date YYYY-MM-DD: {error}") from error
        if args.demo and retrieved is None:
            retrieved = load_defaults(args.config)["demo_retrieved"]
        record = ["--demo"] if args.demo else []
        if not args.demo:
            record += ["--outliers", ReproPath(Path(paths["outliers"]).resolve()), "--candidates", ReproPath(Path(paths["candidates"]).resolve())]
            if paths["blood"] is not None:
                record += ["--blood-expression", ReproPath(Path(paths["blood"]).resolve())]
        if args.config is not None:
            record += ["--config", ReproPath(Path(args.config).resolve())]
        record += ["--retrieved", retrieved or datetime.date.today().isoformat(), "--output", ReproPath(args.output, anchor="output_dir")]
        summary = run(args.output, paths["outliers"], paths["candidates"], paths["blood"], config=args.config, retrieved=record[record.index("--retrieved") + 1], argv_record=record)
    except LinkError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    o = summary["outcomes"]
    print(f"wrote {summary['n_rows']} RNA rows for {summary['n_candidates']} candidates: {o['positive']} for, {o['negative']} against, {o['no_effect']} assessed with nothing, {o['not_assessable']} not assessable; in {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
