#!/usr/bin/env python3
"""phenotype-expression-matcher: is a candidate gene expressed and enriched in the cell
types, or failing that the tissues, tied to the proband's observed phenotypes?

Reads candidates.tsv (candidates/1.0), the proband's HPO terms (hpo-terms/1.0, or a
phenopacket/1.0 file), any number of atlas slices (atlas-slice/1.0) and a reference
bundle (pem_refs.py). Writes evidence.jsonl (evidence-row/1.0): one row on the expression
line for every candidate gene and inheritance mode, with a value of 0 or more, and
blood_expression.tsv (blood-expression/1.0): whether each gene is expressed in whole
blood in the reference tissue table.

The rules are in pem_rules.py and SKILL.md; every tunable is in pem_defaults.json. Inputs
are validated with the skill's own copy of the contract reader (pem_contract_io.py,
schemas/); every source is checked against its file before ``verified`` is set, and every
row is validated before it is written.
"""

from __future__ import annotations

import argparse
import datetime
import hashlib
import importlib.util
import json
import sys
from pathlib import Path
from urllib.parse import urlsplit

SKILL_DIR = Path(__file__).resolve().parent
SKILL_NAME = "phenotype-expression-matcher"
SCHEMA_DIR = SKILL_DIR / "schemas"
DEFAULTS_FILE = SKILL_DIR / "pem_defaults.json"
DEMO_DIR = SKILL_DIR / "demo"
LINE = "celltype_match"
ROUTES = {"celltype": "celltype_expression", "anatomy": "anatomy_expression"}
SLICE_MANIFEST = "atlas_slice.json"
DISCLAIMER = (
    "ClawBio is a research and educational tool. It is not a medical device and does not "
    "provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
)

try:
    from clawbio.common.reproducibility import ReproCommand, ReproPath, write_checksums, write_environment_yml, write_portable_commands_sh
    from clawbio.common.report import Dataset, skill_version, write_result_json
except ImportError:  # run from a checkout without the package installed
    sys.path.insert(0, str(SKILL_DIR.parents[1]))
    from clawbio.common.reproducibility import ReproCommand, ReproPath, write_checksums, write_environment_yml, write_portable_commands_sh
    from clawbio.common.report import Dataset, skill_version, write_result_json


def _load_sibling(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


cio = _load_sibling("pem_contract_io")
rules = _load_sibling("pem_rules")
refs = _load_sibling("pem_refs")
atlas = _load_sibling("pem_atlas")
VERSION = skill_version(__file__)


# Entries of pem_defaults.json that no run of the skill applies: the pins pem_prepare_refs.py
# builds a bundle from (a run reads the bundle's own manifest) and the address the level-2
# validation asks for a second answer. They are left out of result.json's "defaults".
NOT_APPLIED_BY_A_RUN = ("reference_sources", "level2_blood_endpoint")


class MatchError(Exception):
    """An input or a setting the skill refuses; the message says which."""


# ---------------------------------------------------------------- defaults


def load_defaults(config: Path | None) -> dict:
    """The values of pem_defaults.json, with the entries of a --config JSON file over them."""
    raw = json.loads(DEFAULTS_FILE.read_text(encoding="utf-8"))
    values = {name: entry["value"] for name, entry in raw.items() if not name.startswith("_")}
    if config is not None:
        try:
            override = json.loads(Path(config).read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as error:
            raise MatchError(f"cannot read --config {Path(config).name}: {error}") from error
        unknown = sorted(set(override) - set(values)) if isinstance(override, dict) else ["(not an object)"]
        if unknown:
            raise MatchError(f"--config names unknown settings: {unknown}")
        values.update(override)
    return values


def _number(value, low, high=None, *, above=False) -> bool:
    if not isinstance(value, (int, float)) or isinstance(value, bool) or value != value:
        return False
    return (value > low if above else value >= low) and (high is None or value <= high)


def check_defaults(cfg: dict) -> None:
    """Refuse a setting that would let a row break its contract or a rule lose its meaning."""
    tiers = cio.load_schema("evidence-row", SCHEMA_DIR)["$defs"]["tier"]["enum"]
    if cfg["tier"] != "supporting" or cfg["tier"] not in tiers:
        raise MatchError("tier must be 'supporting': PLAN.md 7.2 caps the expression line there")
    values = cfg["values"]
    if not isinstance(values, dict) or set(values) != set(ROUTES.values()):
        raise MatchError(f"values must give {sorted(ROUTES.values())}")
    for route, entry in values.items():
        if not isinstance(entry, dict) or set(entry) != set(rules.POSITIVE) or not all(_number(entry[name], 0, 1, above=True) for name in rules.POSITIVE):
            raise MatchError(f"values.{route} must give 'enriched' and 'enhanced' above 0 and at most 1")
        if entry["enhanced"] > entry["enriched"]:
            raise MatchError(f"values.{route}: 'enhanced' cannot count more than 'enriched'")
    if not _number(cfg["enrichment_fold"], 1, above=True):
        raise MatchError("enrichment_fold must be above 1")
    if not _number(cfg["link_q_max"], 0, 1, above=True):
        raise MatchError("link_q_max must be above 0 and at most 1")
    if not _number(cfg["min_detection_fraction"], 0, 1, above=True):
        raise MatchError("min_detection_fraction must be above 0 and at most 1: a floor of 0 would call a gene without any count expressed")
    for name in ("tissue_expressed_min_tpm", "blood_expressed_min_tpm"):
        if not _number(cfg[name], 0, above=True):
            raise MatchError(f"{name} must be above 0")
    if not _number(cfg["anatomy_max_tissue_share"], 0, 1, above=True):
        raise MatchError("anatomy_max_tissue_share must be above 0 and at most 1")
    if not _number(cfg["max_focus_share"], 0, 1, above=True):
        raise MatchError("max_focus_share must be above 0 and at most 1: it is the largest share of the compared units a gene may be scored in")
    for name, least in (("min_cells_per_celltype", 1), ("min_background", 1), ("anatomy_max_climb", 0), ("query_background_celltypes", 0)):
        if not isinstance(cfg[name], int) or isinstance(cfg[name], bool) or cfg[name] < least:
            raise MatchError(f"{name} must be a whole number, {least} or more")
    if cfg["link_q_column"] not in cfg["link_columns"] or not {"ctd", "hpo_id", "CellType"} <= set(cfg["link_columns"]):
        raise MatchError("link_columns must hold ctd, hpo_id, CellType and the link_q_column")
    if cfg["link_estimate_column"] not in cfg["link_columns"]:
        raise MatchError("link_estimate_column must be one of the link_columns")
    if not _number(cfg["link_estimate_above"], 0) or cfg["link_estimate_above"] == float("inf"):
        raise MatchError("link_estimate_above must be a number of 0 or more: below 0, a row that says the phenotype's genes are less specific to a cell type would count as a link")


# ------------------------------------------------------------------ inputs


def _read_table(path: Path, contract: str) -> list[tuple[str, dict]]:
    """The data lines of a contract TSV file as (text, typed row), after validating the file."""
    schema = cio.load_schema(contract, SCHEMA_DIR)
    try:
        rows = cio.read_tsv(path, schema)
    except (cio.ContractError, OSError) as error:
        raise MatchError(f"{Path(path).name} is not a valid {schema['x-contract']} file: {error}") from error
    problems = cio.validate_rows(rows, schema)
    if problems:
        raise MatchError(f"{Path(path).name} breaks {schema['x-contract']}: {problems[0]}" + (f" (and {len(problems) - 1} more)" if len(problems) > 1 else ""))
    lines = Path(path).read_bytes().decode("utf-8").split("\n")[2:]
    if lines and lines[-1] == "":
        lines.pop()
    if len(lines) != len(rows):
        raise MatchError(f"{Path(path).name}: {len(lines)} data lines but {len(rows)} rows read")
    return list(zip(lines, rows))


def read_phenotypes(hpo_terms: Path | None, phenopacket: Path | None) -> dict:
    """Per case: the proband's observed terms (identifier to label) and how many lines were
    left out as excluded or as a relative's. Only observed terms of the proband are ever
    scored (PLAN.md 5.2)."""
    cases: dict[str | None, dict] = {}
    if hpo_terms is not None:
        for _, row in _read_table(hpo_terms, "hpo-terms"):
            case = cases.setdefault(cio.case_key(row.get("case_id")), {"observed": {}, "excluded": 0, "relative": 0, "releases": set()})
            case["releases"].add(row["hpo_release"])
            if row["subject"] != "proband":
                case["relative"] += 1
            elif row["status"] != "observed":
                case["excluded"] += 1
            else:
                case["observed"][row["hpo_id"]] = row["hpo_label"]
    else:
        schema = cio.load_schema("phenopacket", SCHEMA_DIR)
        try:
            document = cio.read_document(phenopacket)
        except (cio.ContractError, OSError) as error:
            raise MatchError(f"{Path(phenopacket).name} cannot be read: {error}") from error
        problems = cio.validate(document, schema)
        if problems:
            raise MatchError(f"{Path(phenopacket).name} breaks {schema['x-contract']}: {problems[0]}")
        case = cases.setdefault(cio.case_key(document["id"]), {"observed": {}, "excluded": 0, "relative": 0, "releases": set()})
        case["releases"] |= {r.get("version") for r in document["metaData"]["resources"] if r.get("namespacePrefix") == "HP"}
        for feature in document["phenotypicFeatures"]:
            if feature.get("excluded"):
                case["excluded"] += 1
            else:
                case["observed"][feature["type"]["id"]] = feature["type"]["label"]
    return cases


def find_slices(given: list[Path]) -> list[Path]:
    """Manifest paths from --atlas values: a manifest, or a folder that holds atlas_slice.json."""
    found = []
    for path in given:
        path = Path(path)
        manifest = path / SLICE_MANIFEST if path.is_dir() else path
        if not manifest.is_file():
            raise MatchError(f"no atlas slice manifest at {path.name}: give {SLICE_MANIFEST} or the folder that holds it")
        found.append(manifest)
    return found


def read_slices(paths: list[Path], genes: list[dict], cfg: dict) -> list[dict]:
    slices = []
    for path in paths:
        problems = cio.check_atlas_slice(path, SCHEMA_DIR)
        if problems:
            raise MatchError(f"{path.name} ({path.parent.name}) is not a usable atlas slice: {problems[0]}")
        manifest = cio.read_document(path)
        try:
            measured = atlas.measure(path, manifest, genes, cfg["min_cells_per_celltype"])
        except atlas.AtlasError as error:
            raise MatchError(str(error)) from error
        slices.append({"path": path, "name": path.name, "sha256": cio.sha256_of(path), "manifest": manifest, **measured,
                       "count_index": {entry["cell_type_id"]: n for n, entry in enumerate(manifest["cell_counts"])}})
    shas = [entry["sha256"] for entry in slices]
    if len(set(shas)) != len(shas):
        raise MatchError("the same atlas slice was given twice")
    return sorted(slices, key=lambda entry: entry["sha256"])


class References:
    """The reference bundle, read once."""

    def __init__(self, refs_dir: Path, cfg: dict):
        try:
            self.bundle = refs.load_bundle(refs_dir, cfg["refs_manifest"])
            files = self.bundle["files"]
            refs.check_cut(files["phenotype_celltype"], cfg["link_q_max"])
            self.links = refs.read_links(files["phenotype_celltype"]["abs"], cfg["link_columns"], cfg["link_q_column"], cfg["link_q_max"],
                                         cfg["link_estimate_column"], cfg["link_estimate_above"])
            self.tested = refs.read_tested(files["tested_phenotypes"]["abs"]) | self.links["tested"] if "tested_phenotypes" in files else self.links["tested"]
            self.celltype_map = refs.read_celltype_map(files["celltype_map"]["abs"])
            hpo = refs.read_obo(files["hpo"]["abs"])
            self.hpo, self.hpo_version = hpo["terms"], hpo["data_version"]
            self.below = refs.Below(refs.read_obo(files["anatomy"]["abs"])["terms"], cfg["anatomy_part_relations"])
            self.gct = refs.read_gct(files["tissue_expression"]["abs"])
            self.tissue_map = refs.read_tissue_map(files["tissue_map"]["abs"])
        except refs.RefsError as error:
            raise MatchError(str(error)) from error
        self.files = files
        # Tissues that are a column of the table and have an anatomy term.
        self.tissues = sorted(t for t, entry in self.tissue_map.items() if entry["ontology_id"].startswith("UBERON:") and t in self.gct["columns"])
        self.tissues_by_anatomy: dict[str, list[str]] = {}
        for tissue in self.tissues:
            self.tissues_by_anatomy.setdefault(self.tissue_map[tissue]["ontology_id"], []).append(tissue)
        self.cl_names: dict[str, str] = {}
        for entry in self.celltype_map.values():
            self.cl_names.setdefault(entry["cl_id"], entry["cl_name"])
        self._alt: dict[str, str] | None = None

    def current(self, term: str) -> str | None:
        """The term's identifier in the bundle's HPO file, through alt_id and replaced_by."""
        entry = self.hpo.get(term)
        if entry is not None and not entry["obsolete"]:
            return term
        if self._alt is None:
            self._alt = {alt: identifier for identifier in sorted(self.hpo, reverse=True) if not self.hpo[identifier]["obsolete"] for alt in self.hpo[identifier]["alt_id"]}
        if term in self._alt:
            return self._alt[term]
        if entry is not None and len(entry["replaced_by"]) == 1 and entry["replaced_by"][0] in self.hpo:
            return entry["replaced_by"][0]
        return None

    def cell_links(self, term: str, cfg: dict) -> tuple[str, dict]:
        """The table's state for a term and its linked cell types: Cell Ontology term to the
        link row with the lowest q and its line of the name map."""
        current = self.current(term)
        names = [term] + sorted({current, *(self.hpo[current]["alt_id"] if current else [])} - {term, None})
        state, found = "not_in_table", {}
        for name in names:
            if name in self.tested and state == "not_in_table":
                state = "tested_no_link"
            for row in self.links["links"].get(name, []):
                mapped = self.celltype_map.get((row["ctd"], rules.author_celltype(row["celltype"], cfg["celltype_prefixes"])))
                if mapped is None:
                    continue
                state = "linked"
                best = found.get(mapped["cl_id"])
                if best is None or (row["q"], row["line"]) < (best["row"]["q"], best["row"]["line"]):
                    found[mapped["cl_id"]] = {"row": row, "map": mapped, "hpo_id": name}
        return state, found

    def anatomy(self, term: str, cfg: dict) -> dict:
        current = self.current(term)
        if current is None:
            return {"status": "unknown_term", "level": None, "tissues": [], "via": []}
        return rules.anatomy_link(current, self.hpo, self.below, self.tissues_by_anatomy, n_tissues=len(self.tissues), relations=cfg["anatomy_relations"],
                                  max_climb=cfg["anatomy_max_climb"], max_tissue_share=cfg["anatomy_max_tissue_share"])

    def tissue_row(self, gene: dict) -> tuple[str, dict | None]:
        """The gene's line of the tissue table: by Ensembl identifier, or by symbol when the
        candidate has no Ensembl identifier. One line, or none."""
        if gene.get("ensembl"):
            found = self.gct["by_ensembl"].get(gene["ensembl"], [])
        else:
            found = self.gct["by_symbol"].get(gene["symbol"], [])
        if len(found) > 1:
            return "the tissue table has more than one line for the gene", None
        return ("", found[0]) if found else ("the gene is not in the tissue table", None)


# -------------------------------------------------------------------- rows


def _words(reason: str, unit: str) -> str:
    """A reason of the fold rule, with the route's own word for a unit."""
    return reason.replace("units", unit + "s").replace("unit", unit)


def _percent(fraction: float) -> str:
    return f"{100 * fraction:.1f}%"


def _file_source(name: str, sha: str, contract: str, quote: str, locator: str, retrieved: str, pointer: str | None = None) -> dict:
    source = {"type": "file", "id": name, "sha256": sha, "contract": contract, "published": None, "quote": quote, "locator": locator, "retrieved": retrieved, "verified": False}
    if pointer is not None:
        source["pointer"] = pointer
    return source


def _reference_source(entry: dict, identifier: str, quote: str, locator: str) -> dict:
    source = {"type": "database", "id": identifier, "database": entry["database"], "release": entry["release"], "published": entry.get("published"),
              "quote": quote, "locator": locator, "retrieved": entry["retrieved"], "verified": False}
    if entry.get("url"):
        source["url"] = entry["url"]
    return source


def decide_gene(gene: dict, observed: dict, case_links: dict, case_anatomy: dict, slices: list[dict], references: References, cfg: dict) -> dict:
    """Both routes for one gene of one case. ``case_links``: term to (state, linked cell
    types); ``case_anatomy``: term to its anatomy link. Returns what the row, the table and
    the report need; no source is built here.

    On each route the gene is scored in the focus of the route's phenotypes (the units the
    most of them are linked to), not in every linked unit: ``pem_rules.classify_focus``."""
    cell_links = {term: set(found) for term, (_, found) in case_links.items()}
    linked_cells = {cl for found in cell_links.values() for cl in found}
    rule = {"fold": cfg["enrichment_fold"], "min_background": cfg["min_background"], "max_focus_share": cfg["max_focus_share"]}
    cell = {"state": "not_assessable", "reason": "", "slice": None, "result": None, "units": {}, "terms": []}
    if not slices:
        cell["reason"] = "no atlas slice was given"
    elif not linked_cells:
        cell["reason"] = "the table links no cell type to the observed phenotypes"
    else:
        best_rank, reasons, covered = None, [], set()
        for entry in slices:
            measured = entry["genes"][gene["key"]]
            if measured["status"] != "measured":
                reasons.append({"not_in_slice": "the gene is not in the slice", "ambiguous_symbol": "the slice has two genes under the gene's symbol"}[measured["status"]])
                continue
            units = {cl: unit["fraction"] for cl, unit in measured["units"].items()}
            result = rules.classify_focus(units, cell_links, floor=cfg["min_detection_fraction"], **rule)
            if result["outcome"] == "not_assessable":
                why = sorted({reason for cl, reason in measured["skipped"].items() if cl in result["focus"]})
                wanted = ", ".join(result["focus"][:3]) + (f" and {len(result['focus']) - 3} more" if len(result["focus"]) > 3 else "")
                reasons.append({rules.NO_FOCUS_MEASURED: f"the slice has no unit for the gene among the cell types the most phenotypes are linked to ({wanted}"
                                                         + (f": {'; '.join(why)}" if why else "") + ")",
                                }.get(result["reason"], _words(result["reason"], "cell type")))
                continue
            # The focus is counted over every phenotype the table links: where the route is
            # assessable it has answered them all, also one whose cell types the slice does
            # not hold. Handing that one to the fallback would read the gene a second time.
            covered |= {term for term, found in cell_links.items() if found}
            rank = (-rules.value_of(result["outcome"], ROUTES["celltype"], cfg["values"]), entry["sha256"])
            if best_rank is None or rank < best_rank:
                best_rank = rank
                cell.update(state=result["outcome"], reason=_words(result["reason"], "cell type"), slice=entry, result=result, units=measured["units"])
        cell["terms"] = sorted(covered)
        if best_rank is None:
            cell["reason"] = "; ".join(sorted(set(reasons)))
    remaining = sorted(set(observed) - set(cell["terms"]))
    tissue = {"state": "not_used", "reason": "every observed phenotype was answered on the cell-type route", "result": None, "row": None, "terms": remaining, "linked": [], "set_aside": []}
    if remaining:
        tissue_links = {term: set(case_anatomy[term]["tissues"]) for term in remaining}
        linked_tissues = sorted({t for found in tissue_links.values() for t in found})
        # Tissues of the phenotypes the cell-type route answered are linked to an observed
        # phenotype: they are no background here, and this route does not answer for them.
        set_aside = sorted({t for term in cell["terms"] for t in case_anatomy[term]["tissues"]} - set(linked_tissues))
        tissue.update(linked=linked_tissues, set_aside=set_aside)
        problem, row = references.tissue_row(gene)
        if not linked_tissues:
            statuses = sorted({case_anatomy[term]["status"] for term in remaining})
            tissue.update(state="not_assessable", reason="the ontologies link no measured tissue to the phenotypes left for this route (" + ", ".join(statuses).replace("_", " ") + ")")
        elif row is None:
            tissue.update(state="not_assessable", reason=problem)
        else:
            units = {t: row["values"].get(t) for t in references.tissues}
            result = rules.classify_focus(units, tissue_links, floor=cfg["tissue_expressed_min_tpm"], set_aside=set(set_aside), **rule)
            reason = {rules.NO_FOCUS_MEASURED: "the table has no value for the gene in a tissue the most phenotypes are linked to"}.get(result["reason"], _words(result["reason"], "tissue"))
            tissue.update(state=result["outcome"], reason=reason, result=result, row=row)
    values = {route: rules.value_of(part["state"], ROUTES[route], cfg["values"]) for route, part in (("celltype", cell), ("anatomy", tissue))}
    assessed = [route for route, part in (("celltype", cell), ("anatomy", tissue)) if part["state"] in ("enriched", "enhanced", "none")]
    route = None
    if max(values.values()) > 0:
        route = "celltype" if values["celltype"] >= values["anatomy"] else "anatomy"
    return {"cell": cell, "tissue": tissue, "values": values, "assessable": bool(assessed), "route": route, "value": max(values.values())}


def _cell_sources(gene, decision, case_links, observed, references, files, retrieved) -> tuple[list[dict], str]:
    cell, cfg_fold = decision["cell"], decision["fold"]
    entry, result = cell["slice"], cell["result"]
    best = result["best"]
    term = min(term for term, (_, found) in case_links.items() if best in found)
    link = case_links[term][1][best]
    unit = cell["units"][best]
    label = entry["labels"].get(best) or link["map"]["cl_name"]
    manifest = entry["manifest"]
    sources = [
        _reference_source(references.files["phenotype_celltype"], f"{link['hpo_id']}|{best}", link["row"]["line"],
                          f"row of {link['hpo_id']} and {link['row']['celltype']} ({link['row']['ctd']}), q {link['row']['q']:g}, estimate {link['row']['estimate']:g}"),
        _reference_source(references.files["celltype_map"], f"{link['row']['ctd']}|{link['map']['line'].split(chr(9))[1]}|{best}", link["map"]["line"],
                          f"row of the cell-type name map: {link['row']['celltype']} is {link['map']['cl_name']}"),
        _file_source(entry["name"], entry["sha256"], manifest["contract"], cio.canonical_json(manifest["file"]), "the slice the expression was measured in, by checksum", retrieved, "/file"),
    ]
    if best in entry["count_index"]:
        index = entry["count_index"][best]
        sources.append(_file_source(entry["name"], entry["sha256"], manifest["contract"], cio.canonical_json(manifest["cell_counts"][index]),
                                    f"cells of {label} in the slice", retrieved, f"/cell_counts/{index}"))
    sources.append(_file_source(*files["candidates"], gene["line"], f"{gene['symbol']}, {gene.get('ensembl') or 'no Ensembl identifier'}", retrieved))
    against = (f"at least {cfg_fold:g}-fold the share in every one of the {result['n_unlinked']} cell types of the slice that no observed phenotype is linked to (highest {_percent(result['max_unlinked'])})"
               if cell["state"] == "enriched" else
               f"at least {cfg_fold:g}-fold the average share ({_percent(result['mean_unlinked'])}) in the {result['n_unlinked']} cell types of the slice that no observed phenotype is linked to, "
               f"though not every one of them (highest {_percent(result['max_unlinked'])})")
    rationale = (f"{gene['symbol']} has counts in {unit['n_detected']} of {unit['n_cells']} cells ({_percent(unit['fraction'])}) of {label} ({best}), a cell type the "
                 f"HPO-to-cell-type table links to {observed[term]} ({term}): {against}." + _focus_text(result, "cell type"))
    return sources, rationale


def _tissue_sources(gene, decision, case_anatomy, observed, references, files, retrieved) -> tuple[list[dict], str]:
    tissue, fold = decision["tissue"], decision["fold"]
    result, row = tissue["result"], tissue["row"]
    best = result["best"]
    term = min(term for term in tissue["terms"] if best in case_anatomy[term]["tissues"])
    link = case_anatomy[term]
    via = next(entry for entry in link["via"] if best in entry["tissues"])
    stanza = references.hpo[via["hpo_id"]]
    wanted = f"intersection_of: {via['relation']} {via['anatomy_id']}"
    quote = next(line for line in stanza["lines"] if line == wanted or line.startswith(wanted + " "))
    where = f"logical definition of {via['hpo_id']} ({stanza['name']})"
    if link["level"]:
        where += f", {link['level']} is_a level{'s' if link['level'] > 1 else ''} above {term} ({observed[term]})"
    expression = references.files["tissue_expression"]
    table = {"type": "public_table", "id": expression["path"], "sha256": expression["sha256"], "database": expression["database"], "release": expression["release"],
             "header": references.gct["header"], "published": expression.get("published"), "quote": row["line"],
             "locator": f"value of {gene['symbol']} in {best}: {result['best_value']:g}", "retrieved": expression["retrieved"], "verified": False}
    if expression.get("url"):
        table["url"] = expression["url"]
    ontology_id = references.tissue_map[best]["ontology_id"]
    sources = [
        _reference_source(references.files["hpo"], f"{via['hpo_id']}|{via['anatomy_id']}", quote, where),
        _reference_source(references.files["tissue_map"], f"{best}|{ontology_id}", ontology_id, f"data[tissueSiteDetailId={best}].ontologyId"),
        table,
        _file_source(*files["candidates"], gene["line"], f"{gene['symbol']}, {gene.get('ensembl') or 'no Ensembl identifier'}", retrieved),
    ]
    against = (f"at least {fold:g}-fold every one of the {result['n_unlinked']} tissues the ontologies do not link to the phenotypes (highest {result['max_unlinked']:g})"
               if tissue["state"] == "enriched" else
               f"at least {fold:g}-fold the average ({result['mean_unlinked']:.3g}) of the {result['n_unlinked']} tissues the ontologies do not link to the phenotypes, "
               f"though not every one of them (highest {result['max_unlinked']:g})")
    rationale = (f"Through the anatomy fallback: {gene['symbol']} has a median of {result['best_value']:g} TPM in {references.tissue_map[best]['label']} ({best}), "
                 f"a tissue the ontologies link to {observed[term]} ({term}): {against}." + _focus_text(result, "tissue"))
    return sources, rationale


def _focus_text(result: dict, unit: str) -> str:
    """One sentence on the focus, for a case where more than one phenotype has a linked unit."""
    if result["n_phenotypes"] < 2:
        return ""
    n = result["n_linked"]
    scored = f"the {unit} that" if n == 1 else f"the {n} {unit}s that"
    text = f" The gene was scored in {scored} the most observed phenotypes are linked to ({result['support']} of {result['n_phenotypes']} with a linked {unit})"
    if result["n_set_aside"]:
        text += f"; {result['n_set_aside']} other {unit}{'' if result['n_set_aside'] == 1 else 's'} linked to an observed phenotype {'was' if result['n_set_aside'] == 1 else 'were'} neither scored nor compared with"
    return text + "."


def _state_text(part: dict) -> str:
    return part["state"] + (f": {part['reason']}" if part["reason"] and part["state"] not in rules.POSITIVE else "")


def build_rows(candidates: list[tuple[str, dict]], phenotypes: dict, slices: list[dict], references: References, files: dict, cfg: dict, retrieved: str) -> tuple[list[dict], list[dict], list[dict]]:
    """Evidence rows (not yet verified), one table record per row, and one record per case
    and observed phenotype."""
    contract = cio.load_schema("evidence-row", SCHEMA_DIR)["x-contract"]
    groups: dict[tuple, dict] = {}
    for text, row in candidates:
        key = (cio.case_key(row.get("case_id")), row["gene_id"], row["moi"])
        groups.setdefault(key, {"key": row["gene_id"], "line": text, "row": row, "symbol": row["gene_symbol"], "ensembl": row.get("ensembl_gene_id")})
    per_case: dict[str | None, dict] = {}
    link_records = []
    for case in sorted({key[0] for key in groups}, key=lambda c: c or ""):
        observed = dict(sorted(phenotypes.get(case, {"observed": {}})["observed"].items()))
        case_links = {term: references.cell_links(term, cfg) for term in observed}
        case_anatomy = {term: references.anatomy(term, cfg) for term in observed}
        per_case[case] = {"observed": observed, "links": case_links, "anatomy": case_anatomy}
        in_slices = {cl for entry in slices for measured in entry["genes"].values() for cl in measured["units"]}
        for term, label in observed.items():
            state, found = case_links[term]
            link = case_anatomy[term]
            link_records.append({"case_id": case or "", "hpo_id": term, "hpo_label": label, "table_state": state, "cell_types": sorted(found),
                                 "cell_types_in_slices": sorted(set(found) & in_slices), "anatomy_status": link["status"],
                                 "anatomy_level": "" if link["level"] is None else link["level"],
                                 "anatomy_via": [f"{entry['hpo_id']}|{entry['anatomy_id']}" for entry in link["via"]], "tissues": link["tissues"]})
    rows, records = [], []
    for (case, gene_id, moi), gene in sorted(groups.items(), key=lambda item: (item[0][0] or "", item[0][1], item[0][2])):
        context = per_case[case]
        observed = context["observed"]
        if observed:
            decision = decide_gene(gene, observed, context["links"], context["anatomy"], slices, references, cfg)
        else:
            nothing = {"state": "not_assessable", "reason": "no observed phenotype of the proband was given for this case", "result": None, "terms": []}
            decision = {"cell": {**nothing, "slice": None, "units": {}}, "tissue": {**nothing, "row": None, "linked": []}, "values": {"celltype": 0, "anatomy": 0},
                        "assessable": False, "route": None, "value": 0}
        decision["fold"] = cfg["enrichment_fold"]
        cell, tissue, route = decision["cell"], decision["tissue"], decision["route"]
        sources, basis, reason = [], [], None
        if route == "celltype":
            sources, rationale = _cell_sources(gene, decision, context["links"], observed, references, files, retrieved)
            basis, outcome = [ROUTES["celltype"]], f"celltype_{cell['state']}"
        elif route == "anatomy":
            sources, rationale = _tissue_sources(gene, decision, context["anatomy"], observed, references, files, retrieved)
            basis, outcome = [ROUTES["anatomy"]], f"anatomy_{tissue['state']}"
        elif decision["assessable"]:
            outcome = "assessed_nothing"
            rationale = (f"Assessed, nothing found: {gene['symbol']} is not enriched in the cell types or tissues the observed phenotypes point to most "
                         f"(cell-type route {_state_text(cell)}; anatomy route {_state_text(tissue)}).")
        else:
            outcome = "not_assessable"
            reason = (cell["reason"] if cell["reason"] == tissue["reason"] else f"Cell-type route: {cell['reason']}. Anatomy route: {tissue['reason']}.")
            reason = reason[0].upper() + reason[1:] + ("" if reason.endswith(".") else ".")
            rationale = f"The expression of {gene['symbol']} in cell types or tissues linked to the observed phenotypes could not be evaluated."
        value = decision["value"]
        digest = hashlib.sha256(json.dumps([case, gene_id, moi, outcome, value, sorted(source["quote"] for source in sources)]).encode("utf-8")).hexdigest()[:16]
        row = {
            "contract": contract,
            "evidence_id": f"{case}.{SKILL_NAME}.{digest}" if case else f"{SKILL_NAME}.{digest}",
            "case_id": gene["row"].get("case_id"),
            "gene_id": gene_id,
            "gene_symbol": gene["symbol"],
            "moi": moi,
            "genome_build": gene["row"]["genome_build"],
            "variant_keys": [],
            "modality": "expression",
            "line": LINE,
            "basis": basis,
            "value": value,
            "tier": cfg["tier"] if value > 0 else None,
            "assessable": decision["assessable"],
            "rationale": rationale,
            "sources": sources,
            "producer": {"skill": SKILL_NAME, "version": VERSION, "model": None, "effort": None},
        }
        if reason is not None:
            row["not_assessable_reason"] = reason
        rows.append(row)
        cr, tr = cell["result"] or {}, tissue["result"] or {}
        best_cell = cr.get("best")
        records.append({
            "evidence_id": row["evidence_id"], "case_id": case or "", "gene_id": gene_id, "gene_symbol": gene["symbol"], "moi": moi, "outcome": outcome, "value": value,
            "tier": row["tier"] or "", "celltype_state": _state_text(cell), "celltype_slice": cell["slice"]["sha256"][:12] if cell.get("slice") else "",
            "celltype_best": best_cell or "", "celltype_best_label": (cell["slice"]["labels"].get(best_cell) or references.cl_names.get(best_cell, "")) if best_cell else "",
            "celltype_fraction": cr.get("best_value"), "celltype_max_unlinked": cr.get("max_unlinked"), "celltype_mean_unlinked": cr.get("mean_unlinked"),
            "celltype_n_linked": cr.get("n_linked"), "celltype_n_unlinked": cr.get("n_unlinked"), "celltype_focus": cr.get("focus", []),
            "celltype_support": cr.get("support"), "celltype_n_phenotypes": cr.get("n_phenotypes"), "celltype_n_set_aside": cr.get("n_set_aside"),
            "celltype_tau": rules.tau([unit["fraction"] for unit in cell.get("units", {}).values()]) if cr else None, "celltype_terms": cell["terms"],
            "anatomy_state": _state_text(tissue), "anatomy_best": tr.get("best") or "", "anatomy_tpm": tr.get("best_value"), "anatomy_max_unlinked": tr.get("max_unlinked"),
            "anatomy_mean_unlinked": tr.get("mean_unlinked"), "anatomy_n_linked": tr.get("n_linked"), "anatomy_n_unlinked": tr.get("n_unlinked"),
            "anatomy_focus": tr.get("focus", []), "anatomy_support": tr.get("support"), "anatomy_n_phenotypes": tr.get("n_phenotypes"), "anatomy_n_set_aside": tr.get("n_set_aside"),
            "anatomy_set_aside": tissue.get("set_aside", []) if tr else [],
            "anatomy_tau": rules.tau([v for t in references.tissues if (v := tissue["row"]["values"].get(t)) is not None]) if tissue.get("row") else None,
            "anatomy_terms": tissue["terms"] if tissue["state"] != "not_used" else [],
        })
    return rows, records, link_records


def verify_reference_quotes(rows: list[dict], references: References) -> list[str]:
    """Check every ``database`` source against the reference file it quotes, read again from
    disk: the quote is a whole line of the file (for the tissue list: the anatomy term of
    the named record), and the identifiers in the source's ``id`` stand on that line."""
    by_database = {entry["database"]: (key, entry) for key, entry in references.files.items()}
    if len(by_database) != len(references.files):
        return ["two reference files of the bundle have the same database name, so a database source cannot be traced to one of them"]
    lines: dict[str, set[str]] = {}
    again: dict[str, dict] = {}
    problems = []
    for row in rows:
        for index, source in enumerate(row["sources"]):
            if source["type"] != "database":
                continue
            where = f"{row['evidence_id']} sources[{index}]"
            key, entry = by_database.get(source.get("database"), (None, None))
            if entry is None:
                problems.append(f"{where}: no reference file of the bundle is {source.get('database')!r}")
                continue
            if key == "tissue_map":
                if key not in again:
                    again[key] = refs.read_tissue_map(entry["abs"])
                tissue, _, anatomy = source["id"].partition("|")
                if again[key].get(tissue, {}).get("ontology_id") != source["quote"] or anatomy != source["quote"]:
                    problems.append(f"{where}: {entry['path']} does not give {tissue} the anatomy term {source['quote']}")
                continue
            if key not in lines:
                lines[key] = set(refs._lines(entry["abs"]))
            parts = source["id"].split("|")
            if source["quote"] not in lines[key]:
                problems.append(f"{where}: the quote is not a line of {entry['path']}")
            elif key == "hpo":
                if key not in again:
                    again[key] = refs.read_obo(entry["abs"])["terms"]
                stanza = again[key].get(parts[0], {"lines": []})
                if source["quote"] not in stanza["lines"] or parts[1] not in source["quote"].split(" "):
                    problems.append(f"{where}: the quote is not a line of the stanza of {parts[0]} that names {parts[1]}")
            elif key == "phenotype_celltype" and parts[0] not in source["quote"].split(","):
                problems.append(f"{where}: the quoted line is not of {parts[0]}")
            elif key == "celltype_map" and not set(parts) <= set(source["quote"].split("\t")):
                problems.append(f"{where}: the quoted line does not hold {source['id']}")
    return problems


def blood_rows(candidates: list[tuple[str, dict]], references: References, cfg: dict) -> list[dict]:
    """One line per case and gene: the gene's value in the whole-blood column of the tissue
    table. No line of the table for the gene, or no number there, is ``unknown``."""
    entry = references.files["tissue_expression"]
    column = cfg["blood_tissue_id"]
    if column not in references.gct["columns"]:
        raise MatchError(f"{entry['path']} has no column {column} (blood_tissue_id)")
    out, seen = [], set()
    for _, row in candidates:
        key = (cio.case_key(row.get("case_id")), row["gene_id"])
        if key in seen:
            continue
        seen.add(key)
        _, found = references.tissue_row({"ensembl": row.get("ensembl_gene_id"), "symbol": row["gene_symbol"]})
        tpm = found["values"].get(column) if found else None
        status = rules.blood_status(tpm, cfg["blood_expressed_min_tpm"])
        out.append({"case_id": row.get("case_id"), "gene_id": row["gene_id"], "gene_symbol": row["gene_symbol"], "ensembl_gene_id": row.get("ensembl_gene_id"),
                    "blood_status": status, "tpm": tpm if status != "unknown" else None, "source": f"{entry['database']}, column {column} of {entry['path']}",
                    "source_release": entry["release"], "retrieved": entry["retrieved"]})
    return sorted(out, key=lambda r: (cio.case_key(r["case_id"]) or "", r["gene_id"]))


def atlas_query(candidates: list[tuple[str, dict]], link_records: list[dict], references: References, cfg: dict) -> dict | None:
    """A query in the layout cellxgene-census-fetch reads. Per case: the cell types the most
    observed phenotypes are linked to (the focus a gene is scored in), then cell types the
    table links to none of the case's phenotypes, as many as keep the focus within
    ``max_focus_share`` of the cell types compared (``pem_rules.query_plan``). The cell types
    of every case, the focus ones first, and the candidates' Ensembl identifiers. None when
    no cell type is linked."""
    cases: dict[str, dict] = {}
    for record in link_records:
        cases.setdefault(record["case_id"], {})[record["hpo_id"]] = record["cell_types"]
    plans = [plan for _, links in sorted(cases.items())
             if (plan := rules.query_plan(links, references.cl_names, max_focus_share=cfg["max_focus_share"], min_background=cfg["query_background_celltypes"])) is not None]
    if not plans:
        return None
    focus = sorted({cl for plan in plans for cl in plan["focus"]})
    others = sorted({cl for plan in plans for cl in plan["background"]} - set(focus))
    genes = sorted({row["ensembl_gene_id"] for _, row in candidates if row.get("ensembl_gene_id")})
    return {"organism": cfg["query_organism"], "cell_types": [{"id": cl, "label": references.cl_names[cl]} for cl in focus + others], "tissues": [], "genes": genes,
            "primary_only": True}


def match_files(candidates_path: Path, hpo_terms: Path | None, phenopacket: Path | None, atlas_paths: list[Path], refs_dir: Path, defaults: dict, retrieved: str) -> dict:
    """Read every input, decide every candidate, check and verify the rows. Raises MatchError
    on an input or a setting it refuses; writes nothing."""
    check_defaults(defaults)
    cfg = defaults
    candidates = _read_table(candidates_path, "candidates")
    phenotypes = read_phenotypes(hpo_terms, phenopacket)
    references = References(refs_dir, cfg)
    manifests = find_slices(atlas_paths)
    table_name = references.files["tissue_expression"]["path"]
    names = [Path(candidates_path).name, table_name] + sorted({m.name for m in manifests})
    if len(set(names)) != len(names):
        raise MatchError(f"two inputs have the same file name ({names}); a file source names a file without its folder")
    genes = {}
    for text, row in candidates:
        genes.setdefault(row["gene_id"], {"key": row["gene_id"], "ensembl": row.get("ensembl_gene_id"), "symbol": row["gene_symbol"]})
        if genes[row["gene_id"]]["ensembl"] != row.get("ensembl_gene_id"):
            raise MatchError(f"{Path(candidates_path).name}: {row['gene_id']} has two Ensembl identifiers")
    slices = read_slices(manifests, list(genes.values()), cfg)
    files = {"candidates": (Path(candidates_path).name, cio.sha256_of(candidates_path), cio.load_schema("candidates", SCHEMA_DIR)["x-contract"])}
    rows, records, link_records = build_rows(candidates, phenotypes, slices, references, files, cfg, retrieved)

    warnings = []
    wanted = {cio.case_key(row.get("case_id")) for _, row in candidates}
    for case in sorted(wanted, key=lambda c: c or ""):
        if not phenotypes.get(case, {"observed": {}})["observed"]:
            held = sorted(c or "(no case)" for c in phenotypes)
            warnings.append(f"no observed phenotype of the proband for case {case or '(no case)'}" + (f"; the phenotype input holds {', '.join(held)}" if held else "")
                            + ": every candidate of that case is not assessable")
    bundle_release = references.files["hpo"]["release"].lstrip("v")
    for release in sorted({r for case in phenotypes.values() for r in case["releases"] if r and r != bundle_release}):
        warnings.append(f"the phenotypes were coded in HPO {release}, the bundle's anatomy links are from HPO {references.files['hpo']['release']}: terms are matched by identifier, "
                        "through alt_id and replaced_by")

    # Two slices may both be named atlas_slice.json: rows are checked in groups that cite the
    # same slice, each group with that slice's manifest under the name.
    by_sha = {entry["sha256"]: entry["path"] for entry in slices}
    grouped: dict[str, list[dict]] = {}
    for row in rows:
        cited = sorted({source["sha256"] for source in row["sources"] if source["type"] == "file" and source["sha256"] in by_sha})
        if len(cited) > 1:
            raise MatchError(f"{row['evidence_id']} cites two atlas slices; a row rests on one")
        grouped.setdefault(cited[0] if cited else "", []).append(row)
    for sha, group in sorted(grouped.items()):
        given = {files["candidates"][0]: Path(candidates_path), table_name: references.files["tissue_expression"]["abs"]}
        if sha:
            given[by_sha[sha].name] = by_sha[sha]
        problems = cio.check_file_sources(group, given, SCHEMA_DIR)
        if problems:
            raise MatchError(f"a row failed the check of its file sources, so none is written: {problems[0]}")
    problems = verify_reference_quotes(rows, references)
    if problems:
        raise MatchError(f"a row failed the check of its reference quotes, so none is written: {problems[0]}")
    for row in rows:
        for source in row["sources"]:
            source["verified"] = True
    schema = cio.load_schema("evidence-row", SCHEMA_DIR)
    problems = cio.validate_rows(rows, schema)
    if problems:
        raise MatchError(f"a row breaks {schema['x-contract']}, so none is written: {problems[0]}")
    gaps = cio.missing_evidence([row for _, row in candidates], rows, [LINE], SCHEMA_DIR)
    if gaps:
        raise MatchError(f"a candidate has no expression row: {gaps[0]}")
    blood = blood_rows(candidates, references, cfg)
    blood_schema = cio.load_schema("blood-expression", SCHEMA_DIR)
    problems = cio.validate_rows(blood, blood_schema)
    if problems:
        raise MatchError(f"a blood line breaks {blood_schema['x-contract']}, so none is written: {problems[0]}")
    for record, line in zip(records, rows):
        record["blood_status"] = next(b["blood_status"] for b in blood if cio.case_key(b["case_id"]) == cio.case_key(line["case_id"]) and b["gene_id"] == line["gene_id"])
    return {"rows": rows, "records": records, "links": link_records, "blood": blood, "warnings": warnings, "references": references, "slices": slices,
            "phenotypes": phenotypes, "query": atlas_query(candidates, link_records, references, cfg), "n_candidate_lines": len(candidates)}


# ------------------------------------------------------------------ output

MATCH_COLUMNS = ["evidence_id", "case_id", "gene_id", "gene_symbol", "moi", "outcome", "value", "tier", "celltype_state", "celltype_slice", "celltype_best", "celltype_best_label",
                 "celltype_fraction", "celltype_max_unlinked", "celltype_mean_unlinked", "celltype_n_linked", "celltype_n_unlinked", "celltype_focus", "celltype_support", "celltype_n_phenotypes", "celltype_n_set_aside",
                 "celltype_tau", "celltype_terms",
                 "anatomy_state", "anatomy_best", "anatomy_tpm", "anatomy_max_unlinked", "anatomy_mean_unlinked", "anatomy_n_linked", "anatomy_n_unlinked", "anatomy_focus", "anatomy_support",
                 "anatomy_n_phenotypes", "anatomy_n_set_aside", "anatomy_set_aside", "anatomy_tau", "anatomy_terms", "blood_status"]
LINK_COLUMNS = ["case_id", "hpo_id", "hpo_label", "table_state", "cell_types", "cell_types_in_slices", "anatomy_status", "anatomy_level", "anatomy_via", "tissues"]
OUTCOMES = ("celltype_enriched", "celltype_enhanced", "anatomy_enriched", "anatomy_enhanced", "assessed_nothing", "not_assessable")


def _cell(value) -> str:
    if value is None:
        return ""
    if isinstance(value, list):
        return ";".join(str(item) for item in value)
    if isinstance(value, float):
        return f"{value:.6g}"
    return str(value).replace("\t", " ").replace("\n", " ")


def _write_table(records: list[dict], columns: list[str], path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = "\t".join(columns) + "\n" + "".join("\t".join(_cell(record[column]) for column in columns) + "\n" for record in records)
    path.write_bytes(text.encode("utf-8"))


# What the level-2 run of this version measured on cases of 5 to 20 phenotypes: typed from
# level2_summary.json of the held-out run (VALIDATION.md, part E), not computed by a run.
MANY_PHENOTYPES_MEASURED = ("On held-out annotation cases of 5 to 20 phenotypes (level 2 of version 0.2.0, 2026-12-14) a gene annotated to none of the phenotypes "
                            "scored above 0 in 5.3% of its assessable rows through the tissues and in 2.0% through the cell types, the disease gene in 19.3% and 11.9% "
                            "(VALIDATION.md of the skill, part E).")


def _link_counts(links: dict, cfg: dict) -> str:
    """How many rows the direction rule set aside, in words."""
    def verb(n: int) -> str:
        return "has" if n == 1 else "have"
    significant, not_positive, unreadable = links["n_significant"], links["n_not_positive"], links["n_unusable_estimate"]
    text = (f"{significant} row{'' if significant == 1 else 's'} of the table {verb(significant)} `{cfg['link_q_column']}` below {cfg['link_q_max']:g}; {links['n_links']} of them are links, "
            f"{not_positive} {verb(not_positive)} a coefficient that is not positive")
    if unreadable:
        text += f", {unreadable} {verb(unreadable)} a coefficient that cannot be read"
    return text + "."


def _report(result: dict, inputs: dict, cfg: dict, contracts: dict) -> str:
    records, references = result["records"], result["references"]
    counts = {outcome: sum(1 for r in records if r["outcome"] == outcome) for outcome in OUTCOMES}
    values = cfg["values"]
    lines = [
        "# Phenotype expression matcher report",
        "",
        f"**Inputs**: `{inputs['candidates']}` ({contracts['candidates']}), `{inputs['phenotypes']}` ({contracts[inputs['phenotype_contract']]}), "
        + (", ".join(f"atlas slice `{entry['name']}` ({entry['sha256'][:12]}, {entry['manifest']['source']['name']} {entry['manifest']['source']['release']}, {entry['n_cells']} cells)"
                     for entry in result["slices"]) or "no atlas slice") + "  ",
        f"**Reference bundle**: `{inputs['refs']}`" + (" (synthetic)" if references.bundle["synthetic"] else "") + "  ",
        f"**Skill version**: {VERSION}  ",
        f"**Rows written**: {len(result['rows'])} on the expression line (`evidence.jsonl`, {contracts['evidence']}); {len(result['blood'])} lines in `blood_expression.tsv` ({contracts['blood']})",
        "",
        "| Outcome | Rows | Value | Meaning |",
        "|---|---|---|---|",
        f"| cell type, enriched | {counts['celltype_enriched']} | {values['celltype_expression']['enriched']:g} | Detected in a phenotype-linked cell type at {cfg['enrichment_fold']:g}-fold every cell type no phenotype is linked to |",
        f"| cell type, enhanced | {counts['celltype_enhanced']} | {values['celltype_expression']['enhanced']:g} | The same against the average of those cell types |",
        f"| anatomy fallback, enriched | {counts['anatomy_enriched']} | {values['anatomy_expression']['enriched']:g} | Expressed in a tissue linked by ontology, {cfg['enrichment_fold']:g}-fold every unlinked tissue |",
        f"| anatomy fallback, enhanced | {counts['anatomy_enhanced']} | {values['anatomy_expression']['enhanced']:g} | The same against the average unlinked tissue |",
        f"| assessed, nothing | {counts['assessed_nothing']} | 0 | Measured, and not enriched where the phenotypes point |",
        f"| not assessable | {counts['not_assessable']} | 0 | Could not be evaluated; this is not evidence against the gene |",
        "",
        "Every value above 0 has tier `supporting`; no value is negative. One gene and inheritance mode has one row: the better of the two routes, never both.",
        "",
    ]
    if not result["slices"]:
        lines += ["No atlas slice was given: every phenotype went through the anatomy fallback. `atlas_query.json`, when written, lists the cell types to fetch.", ""]
    if result["warnings"]:
        lines += ["## Warnings", ""] + [f"- {w}" for w in result["warnings"]] + [""]
    lines += ["## Rows", "", "| Gene | Mode | Outcome | Value | Cell-type route | Anatomy route | Blood |", "|---|---|---|---|---|---|---|"]
    for r in records:
        cell = r["celltype_state"] + (f" ({r['celltype_best_label'] or r['celltype_best']}, {_percent(r['celltype_fraction'])} of cells)" if r["celltype_best"] else "")
        tissue = r["anatomy_state"] + (f" ({r['anatomy_best']}, {r['anatomy_tpm']:g} TPM)" if r["anatomy_best"] else "")
        lines.append(f"| {r['gene_symbol']} ({r['gene_id']}) | {r['moi']} | {r['outcome'].replace('_', ' ')} | {r['value']:g} | {cell} | {tissue} | {r['blood_status'].replace('_', ' ')} |")
    lines += ["", "## Phenotypes and what they are linked to", "", "| Case | Phenotype | In the cell-type table | Linked cell types (in a slice) | Anatomy link | Tissues |", "|---|---|---|---|---|---|"]
    for r in result["links"]:
        cells = ", ".join(f"{cl}{' *' if cl in r['cell_types_in_slices'] else ''}" for cl in r["cell_types"]) or "-"
        level = r["anatomy_level"]
        how = "its own anatomy term" if level == 0 else f"a parent {level} level{'s' if level != 1 else ''} up"
        link = r["anatomy_status"].replace("_", " ") + (f" by {how} ({', '.join(r['anatomy_via'])})" if r["anatomy_status"] == "linked" else "")
        lines.append(f"| {r['case_id'] or '-'} | {r['hpo_label']} ({r['hpo_id']}) | {r['table_state'].replace('_', ' ')} | {cells} | {link} | {', '.join(r['tissues']) or '-'} |")
    left_out = {case or "(no case)": (entry["excluded"], entry["relative"]) for case, entry in result["phenotypes"].items()}
    lines += ["", "A star marks a linked cell type that is a unit in a given slice. Excluded phenotypes and relatives' phenotypes are never scored: "
              + "; ".join(f"{case}: {excluded} excluded, {relative} of relatives left out" for case, (excluded, relative) in sorted(left_out.items())) + ".", ""]
    blood = {status: sum(1 for b in result["blood"] if b["blood_status"] == status) for status in ("expressed", "not_expressed", "unknown")}
    lines += [
        "## Blood expression",
        "",
        f"`blood_expression.tsv`: {blood['expressed']} genes expressed, {blood['not_expressed']} not expressed, {blood['unknown']} unknown, at {cfg['blood_expressed_min_tpm']:g} TPM in column "
        f"`{cfg['blood_tissue_id']}` of `{references.files['tissue_expression']['path']}`. This is a public reference, not the patient's RNA.",
        "",
        "## Cut-offs applied",
        "",
        f"- A phenotype is linked to a cell type by a row of the table with `{cfg['link_q_column']}` below {cfg['link_q_max']:g} and `{cfg['link_estimate_column']}` above "
        f"{cfg['link_estimate_above']:g} (Schilder 2026, FDR < 0.05; a coefficient that is not positive says the phenotype's genes are not more specific to the cell type, and is no link). "
        + _link_counts(references.links, cfg),
        f"- Enriched: the best scored unit is at least {cfg['enrichment_fold']:g}-fold the highest unlinked unit; enhanced: {cfg['enrichment_fold']:g}-fold their average "
        "(Human Protein Atlas definitions, applied to the phenotype-linked group; the transfer is a project prior).",
        "- Scored units: with one phenotype, every unit linked to it. With several, only the units the most observed phenotypes are linked to (every unit of a tie), "
        "counted over every linked unit, in a slice or not; the other linked units are neither scored nor compared with. The unlinked units are those no observed phenotype "
        "is linked to. A route is not assessable when none of the units to score was measured (for cell types: fetch the slice of `atlas_query.json`), or when they are more "
        f"than {cfg['max_focus_share']:g} of the units compared, scored and unlinked together (project prior).",
        f"- Cell-type route: share of cells with a count above zero, among cells whose dataset measured the gene; a cell type needs {cfg['min_cells_per_celltype']} such cells, "
        f"the best linked one a share of at least {cfg['min_detection_fraction']:g}, and at least {cfg['min_background']} unlinked cell types must be measured (project priors).",
        f"- Anatomy route: median TPM per tissue; the best linked tissue needs at least {cfg['tissue_expressed_min_tpm']:g} TPM (HPA detection level), and at least {cfg['min_background']} unlinked tissues. "
        f"A phenotype reaches tissues through its own anatomy term or that of a parent at most {cfg['anatomy_max_climb']} levels up; an anatomy term covering more than "
        f"{cfg['anatomy_max_tissue_share']:g} of the {len(references.tissues)} tissues is passed over (project priors).",
        "- Sources and the reasoning for every number: `pem_defaults.json` and SKILL.md of the skill.",
        "",
        "## Reference files",
        "",
        "| Role | File | Source | Release | Fetched | SHA-256 |",
        "|---|---|---|---|---|---|",
    ]
    for key, entry in references.files.items():
        lines.append(f"| {key.replace('_', ' ')} | `{entry['path']}` | {entry['database']} | {entry['release']} | {entry['retrieved']} | `{entry['sha256'][:16]}` |")
    lines += [
        "",
        "## Limits",
        "",
        "- The cell-type table was built to find therapy targets, not to diagnose, and about 39% of its associations replicated between its two atlases (Schilder 2026): "
        "this line has the smallest weight of all.",
        "- A source pins the slice and quotes the phenotype link and the tissue value; the share of cells with a count is in `tables/expression_matches.tsv`, which is not a contract file.",
        "- For a gene already annotated to the observed phenotypes, this line is not independent of a phenotype-based score of the gene (for example Exomiser's human phenotype score): "
        "the table's links were fitted on HPO's gene annotations weighted by GenCC evidence (Schilder 2026, Methods), so such a gene helped to define the cell types it is then found in. "
        "An integrator has to decide how the two count together; this skill does not know the base.",
        "- With several phenotypes a gene is scored only where the most of them point. A gene that explains a minority of the phenotypes gets nothing from this line, "
        "and a case whose phenotypes point too widely, or to cell types the slice does not hold, is not assessable. " + MANY_PHENOTYPES_MEASURED,
        "- Cell types are matched by identical Cell Ontology identifier: a slice of a narrower or broader cell type than the table's is not used.",
        f"- The table's cell-type names lose their stage prefix ({', '.join(cfg['celltype_prefixes'])}) before they are mapped, as in the source's own map: a link found in fetal cells is "
        "matched against cells of whatever stage the slice holds.",
        "- Shares of cells with a count ignore how much is expressed and differ between assays; tissue medians hide a cell type that is rare in the tissue.",
        "- A not-assessable row and a row of value 0 say nothing against the gene.",
        "",
        f"*{DISCLAIMER}*",
        "",
    ]
    return "\n".join(lines)


def _datasets(references: References) -> list:
    out = []
    for entry in references.files.values():
        url = entry.get("url")
        if url:
            parts = urlsplit(url)
            out.append(Dataset(f"{parts.scheme}://{parts.netloc}", parts.path.rsplit("/", 1)[-1] or entry["path"], entry["release"]))
        else:
            out.append(Dataset("clawbio", f"skills/{SKILL_NAME}/demo/refs/{entry['path']}", entry["release"]))
    return out


def run(output_dir: Path, candidates: Path, *, hpo_terms: Path | None = None, phenopacket: Path | None = None, atlas_paths: list[Path] | None = None, refs_dir: Path | None = None,
        config: Path | None = None, retrieved: str | None = None, argv_record: list | None = None) -> dict:
    output_dir = Path(output_dir)
    if (output_dir / "evidence.jsonl").exists():
        raise MatchError(f"{output_dir.name} already holds evidence.jsonl; choose an empty output folder")
    if (hpo_terms is None) == (phenopacket is None):
        raise MatchError("give the phenotypes once: --hpo-terms or --phenopacket")
    defaults = load_defaults(config)
    date = retrieved or datetime.date.today().isoformat()
    refs_dir = Path(refs_dir) if refs_dir is not None else Path(defaults["refs_dir"])
    result = match_files(candidates, hpo_terms, phenopacket, list(atlas_paths or []), refs_dir, defaults, date)
    output_dir.mkdir(parents=True, exist_ok=True)
    cio.write_jsonl(result["rows"], output_dir / "evidence.jsonl")
    cio.write_tsv(result["blood"], cio.load_schema("blood-expression", SCHEMA_DIR), output_dir / "blood_expression.tsv")
    _write_table(result["records"], MATCH_COLUMNS, output_dir / "tables" / "expression_matches.tsv")
    _write_table(result["links"], LINK_COLUMNS, output_dir / "tables" / "phenotype_links.tsv")
    if result["query"] is not None:
        (output_dir / "atlas_query.json").write_bytes((json.dumps(result["query"], indent=2) + "\n").encode("utf-8"))
    contracts = {key: cio.load_schema(name, SCHEMA_DIR)["x-contract"] for key, name in (("candidates", "candidates"), ("hpo-terms", "hpo-terms"), ("phenopacket", "phenopacket"),
                                                                                         ("atlas", "atlas-slice"), ("evidence", "evidence-row"), ("blood", "blood-expression"))}
    phenotype_path = hpo_terms if hpo_terms is not None else phenopacket
    inputs = {"candidates": Path(candidates).name, "phenotypes": Path(phenotype_path).name, "phenotype_contract": "hpo-terms" if hpo_terms is not None else "phenopacket",
              "atlas": [f"{entry['path'].parent.name}/{entry['name']}" for entry in result["slices"]], "refs": refs_dir.name}
    (output_dir / "report.md").write_bytes(_report(result, inputs, defaults, contracts).encode("utf-8"))
    for warning in result["warnings"]:
        print(f"warning: {warning}", file=sys.stderr)
    records = result["records"]
    references = result["references"]
    summary = {
        "n_rows": len(result["rows"]),
        "n_candidate_lines": result["n_candidate_lines"],
        "outcomes": {outcome: sum(1 for r in records if r["outcome"] == outcome) for outcome in OUTCOMES},
        "blood": {status: sum(1 for b in result["blood"] if b["blood_status"] == status) for status in ("expressed", "not_expressed", "unknown")},
        "n_slices": len(result["slices"]),
        "atlas_query_written": result["query"] is not None,
        "contracts": contracts,
        "warnings": result["warnings"],
    }
    data = {
        "inputs": inputs, "retrieved": date, "defaults": {name: value for name, value in defaults.items() if name not in NOT_APPLIED_BY_A_RUN}, "rows": records, "phenotype_links": result["links"],
        "references": [{"role": key, "file": entry["path"], "database": entry["database"], "release": entry["release"], "retrieved": entry["retrieved"], "sha256": entry["sha256"],
                        "url": entry.get("url")} for key, entry in references.files.items()],
        "reference_table": {"n_link_rows": references.links["n_rows"], "n_significant": references.links["n_significant"], "n_links": references.links["n_links"],
                            "n_significant_not_positive": references.links["n_not_positive"], "n_unusable_estimate": references.links["n_unusable_estimate"],
                            "n_unusable_q": references.links["n_unusable_q"],
                            "n_tested_phenotypes": len(references.tested), "n_tissues_with_anatomy": len(references.tissues), "synthetic": references.bundle["synthetic"]},
        "slices": [{"manifest": entry["name"], "sha256": entry["sha256"], "source": entry["manifest"]["source"], "n_cells": entry["n_cells"], "presence_matrix": entry["presence_known"]}
                   for entry in result["slices"]],
    }
    write_result_json(output_dir, SKILL_NAME, VERSION, summary, data, input_checksum=cio.sha256_of(Path(candidates)), datasets=_datasets(references))
    _reproducibility(output_dir, argv_record or [])
    return summary


def _reproducibility(output_dir: Path, args: list) -> None:
    write_portable_commands_sh(
        output_dir,
        ReproCommand(script_path=Path("skills") / SKILL_NAME / "phenotype_expression_matcher.py", args=args, comment=f"{SKILL_NAME} {VERSION}"),
        repo_root=SKILL_DIR.parents[1],
    )
    write_environment_yml(output_dir, f"clawbio-{SKILL_NAME}", ["jsonschema>=4.26.0", "anndata>=0.13.4"])
    files = sorted(p for p in output_dir.rglob("*") if p.is_file() and p.name != "checksums.sha256")
    write_checksums(files, output_dir, anchor=output_dir)


# --------------------------------------------------------------------- CLI


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Score candidate genes for expression in the cell types or tissues linked to the proband's phenotypes, and flag expression in blood.")
    parser.add_argument("--input", type=Path, help="folder holding candidates.tsv, hpo_terms.tsv (or phenopacket.json) and, optionally, atlas slices: atlas_slice.json in the folder or in its subfolders")
    parser.add_argument("--candidates", type=Path, help="candidates.tsv (candidates/1.0); overrides --input")
    parser.add_argument("--hpo-terms", type=Path, help="hpo_terms.tsv (hpo-terms/1.0); overrides --input")
    parser.add_argument("--phenopacket", type=Path, help="phenopacket.json (phenopacket/1.0), instead of --hpo-terms")
    parser.add_argument("--atlas", type=Path, action="append", default=None, help="an atlas slice: atlas_slice.json or its folder (atlas-slice/1.0); may be given more than once")
    parser.add_argument("--refs", type=Path, default=None, help="reference bundle folder (pem_refs.json); default: refs_dir of pem_defaults.json")
    parser.add_argument("--output", type=Path, help="output folder")
    parser.add_argument("--demo", action="store_true", help="run on the bundled synthetic case, slice and reference bundle")
    parser.add_argument("--config", type=Path, default=None, help="JSON file of {name: value} overriding pem_defaults.json")
    parser.add_argument("--retrieved", default=None, help="date written as 'retrieved' on the case-file sources (YYYY-MM-DD); default today, the demo's from the defaults file")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if not args.output:
            raise MatchError("--output is required")
        folder = DEMO_DIR if args.demo else args.input
        candidates = args.candidates or (folder / "candidates.tsv" if folder else None)
        hpo_terms, phenopacket = args.hpo_terms, args.phenopacket
        if hpo_terms is None and phenopacket is None and folder is not None:
            if (folder / "hpo_terms.tsv").is_file():
                hpo_terms = folder / "hpo_terms.tsv"
            elif (folder / "phenopacket.json").is_file():
                phenopacket = folder / "phenopacket.json"
        if candidates is None or (hpo_terms is None and phenopacket is None):
            raise MatchError("give --input <folder>, or --candidates with --hpo-terms or --phenopacket, or --demo")
        atlas_paths = list(args.atlas or [])
        if not atlas_paths and folder is not None:
            atlas_paths = sorted(p for p in list(folder.glob(SLICE_MANIFEST)) + list(folder.glob(f"*/{SLICE_MANIFEST}")))
        refs_dir = args.refs or (DEMO_DIR / "refs" if args.demo else None)
        retrieved = args.retrieved
        if retrieved is not None:
            try:
                datetime.date.fromisoformat(retrieved)
            except ValueError as error:
                raise MatchError(f"--retrieved must be a date YYYY-MM-DD: {error}") from error
        if args.demo and retrieved is None:
            retrieved = load_defaults(args.config)["demo_retrieved"]
        retrieved = retrieved or datetime.date.today().isoformat()
        record: list = ["--demo"] if args.demo else ["--candidates", ReproPath(Path(candidates).resolve())]
        if not args.demo:
            record += ["--hpo-terms", ReproPath(Path(hpo_terms).resolve())] if hpo_terms is not None else ["--phenopacket", ReproPath(Path(phenopacket).resolve())]
            for path in atlas_paths:
                record += ["--atlas", ReproPath(Path(path).resolve())]
            if refs_dir is not None:
                record += ["--refs", ReproPath(Path(refs_dir).resolve())]
        if args.config is not None:
            record += ["--config", ReproPath(Path(args.config).resolve())]
        record += ["--retrieved", retrieved, "--output", ReproPath(args.output, anchor="output_dir")]
        summary = run(args.output, candidates, hpo_terms=hpo_terms, phenopacket=phenopacket, atlas_paths=atlas_paths, refs_dir=refs_dir, config=args.config,
                      retrieved=retrieved, argv_record=record)
    except MatchError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    o, b = summary["outcomes"], summary["blood"]
    print(f"wrote {summary['n_rows']} expression rows: {o['celltype_enriched'] + o['celltype_enhanced']} through cell types, {o['anatomy_enriched'] + o['anatomy_enhanced']} through the anatomy fallback, "
          f"{o['assessed_nothing']} assessed with nothing, {o['not_assessable']} not assessable; blood: {b['expressed']} expressed, {b['not_expressed']} not, {b['unknown']} unknown; in {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
