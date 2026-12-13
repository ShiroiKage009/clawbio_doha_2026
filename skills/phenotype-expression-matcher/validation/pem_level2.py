#!/usr/bin/env python3
"""Level-2 validation of phenotype-expression-matcher (PLAN.md 9.2, row 7).

    uv run python skills/phenotype-expression-matcher/validation/pem_level2.py --refs <bundle> \
        --annotations genes_to_phenotype.txt --output <run_dir> [--full-table phenomix_results.tsv.gz] \
        [--slice <slice_dir> --slice-plan slice_plan.json] [--blood-api | --blood-response <saved.json>]

Parts, each PASS or FAIL by a criterion fixed below before the first scoring run:

A  ``table``     The bundle's table is the published one: its counts equal the paper's.
B  ``pairs``     Gene-phenotype pairs from the top of the table score above shuffled pairs.
                 B1 scores them through the anatomy fallback (no slice); B2, with ``--slice``
                 and ``--slice-plan``, through the cell-type route on a real atlas slice.
C  ``fallback``  The anatomy fallback answers for phenotypes the table lacks.
D  ``blood``     The blood flag agrees with GTEx whole blood asked a second way (the Portal
                 API, ``--blood-api``; or a response saved by an earlier run, ``--blood-response``).

Gene-phenotype pairs come from the HPO's own ``genes_to_phenotype.txt`` (the release of
the bundle's HPO file). Every score is produced by the skill's own code path
(``match_files``, ``blood_rows``) on case files written here: one case per pair, with one
gene and one observed phenotype. Nothing is scored by a second implementation. Real files
stay outside the repository; this script writes only under ``--output``.

``--plan-celltypes`` and ``--plan-slice`` write the two queries part B2 needs for an atlas
fetcher that reads the query layout of ``atlas_query.json`` (run it yourself, as a separate
step; VALIDATION.md has the commands). ``--plan-slice`` also writes ``slice_plan.json``:
the pairs of part B2, drawn before the slice exists.
"""

from __future__ import annotations

import argparse
import datetime
import gzip
import importlib.metadata
import importlib.util
import json
import platform
import random
import re
import sys
import urllib.parse
import urllib.request
from math import comb
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parents[1]
USER_AGENT = "pem-level2/0.1"
SEED = 20261213

# ---- criteria, fixed before the first scoring run (2026-12-13) ----------------------------
# A: Schilder 2026 (doi 10.1186/s13073-026-01692-0), read in the Europe PMC full text of
#    PMC13411100 on 2026-12-06: '(2,206,994 association tests total)'; 'significant
#    associations between 201 cell types and 9,575/11,028 (86.7%) phenotypes'; '>46,514
#    significant phenotype–cell type relationships'. Every count must be equal, and every
#    cell-type name of a significant row must have a Cell Ontology term in the name map.
PAPER = {"association_tests": 2206994, "significant_rows": 46514, "phenotypes_tested": 11028, "phenotypes_with_a_link": 9575, "cell_types": 201}
# B: a pair is a drawn gene with a phenotype it is annotated to (true) and the same gene
#    with a drawn phenotype of another cell type that it is annotated to neither directly
#    nor through the hierarchy (shuffled). Among the pairs where both rows are assessable,
#    more true rows score higher than shuffled rows, and the same holds by phenotype with a
#    one-sided exact sign test below PAIRS_ALPHA: the unit is the true phenotype, its sign
#    that of the mean difference over its pairs (pairs of one phenotype share its link, so
#    they are not independent trials; phenotypes nearly are). B1 compares row values; B2
#    compares the cell-type route alone, among pairs that route could assess.
PAIRS_ALPHA = 0.05
PHENOTYPES_PER_CELLTYPE = 5  # phenotypes taken per cell type, by ascending q
GENES_PER_PHENOTYPE = 3      # annotated genes drawn per phenotype
MIN_GENES = 3                # a phenotype needs this many annotated genes in the tissue table
MAX_GENES = 300              # and at most this many: beyond it the term is too broad to be 'a phenotype of the gene'
# B2 slice: the cell types of the table with between SLICE_MIN_CELLS and SLICE_MAX_CELLS
#    primary cells in the atlas release, the SLICE_CELLTYPES with the most cells. Chosen by
#    cell count alone, before any expression is read; 20 x 10,000 is the largest slice the
#    fetcher's default size guard lets through.
SLICE_MIN_CELLS, SLICE_MAX_CELLS, SLICE_CELLTYPES = 500, 10000, 20
# C: every drawn phenotype the table lacks gets an assessable row through the anatomy route
#    for each of its drawn genes, none citing a slice, and at least one row has a value above 0.
FALLBACK_PHENOTYPES = 40
# D: every sampled gene is returned by the second route, the flag is the same for every
#    gene, and the two medians differ by less than 1e-3 TPM or 0.1%.
BLOOD_GENES = 200
BLOOD_TOLERANCE = 1e-3
BLOOD_ENDPOINT = "https://gtexportal.org/api/v2/expression/medianGeneExpression"  # GTEx Portal API v2 (its openapi.json, read 2026-12-06)


def _load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


pem = _load("phenotype_expression_matcher")
cio, rules, refs = pem.cio, pem.rules, pem.refs
CELL_STATES = ("enriched", "enhanced", "none")


def sign_test(plus: int, minus: int) -> float:
    """One-sided exact binomial probability of at least ``plus`` successes in plus + minus fair trials."""
    n = plus + minus
    return 1.0 if n == 0 else sum(comb(n, k) for k in range(plus, n + 1)) / 2 ** n


# ------------------------------------------------------------------ inputs


def read_annotations(path: Path) -> dict[str, set[str]]:
    """HPO term to gene symbols, from genes_to_phenotype.txt (columns ncbi_gene_id,
    gene_symbol, hpo_id, hpo_name, frequency, disease_id)."""
    lines = Path(path).read_text(encoding="utf-8").split("\n")
    header = lines[0].split("\t")
    if header[:4] != ["ncbi_gene_id", "gene_symbol", "hpo_id", "hpo_name"]:
        raise SystemExit(f"{Path(path).name}: not a genes_to_phenotype.txt file (column line {header[:4]})")
    by_term: dict[str, set[str]] = {}
    for line in lines[1:]:
        cells = line.split("\t")
        if len(cells) >= 3 and cells[1] and cells[2]:
            by_term.setdefault(cells[2], set()).add(cells[1])
    return by_term


class World:
    """The bundle, the annotations and what the parts need of them."""

    def __init__(self, refs_dir: Path, annotations: Path, cfg: dict):
        self.cfg = cfg
        self.refs_dir = Path(refs_dir)
        self.references = pem.References(self.refs_dir, cfg)
        self.by_term = read_annotations(annotations)
        self.by_gene: dict[str, set[str]] = {}
        for term, genes in self.by_term.items():
            for gene in genes:
                self.by_gene.setdefault(gene, set()).add(term)
        defs = cio.load_schema("candidates", pem.SCHEMA_DIR)["$defs"]
        symbol_ok, ensembl_ok = re.compile(defs["gene_symbol"]["pattern"]), re.compile(defs["ensembl_gene_id"]["pattern"])
        # A gene is usable when its symbol names exactly one line of the tissue table, and
        # that line is of an Ensembl gene no other symbol shares.
        self.ensembl: dict[str, str] = {}
        self.versioned: dict[str, str] = {}
        for symbol, rows in self.references.gct["by_symbol"].items():
            stem, dot, version = rows[0]["name"].rpartition(".")
            if (len(rows) == 1 and dot and version.isdigit() and ensembl_ok.fullmatch(stem) and symbol_ok.fullmatch(symbol)
                    and len(self.references.gct["by_ensembl"].get(stem, [])) == 1):
                self.ensembl[symbol] = stem
                self.versioned[symbol] = rows[0]["name"]
        self.symbol_of = {identifier: symbol for symbol, identifier in self.ensembl.items()}
        self._ancestors: dict[str, set[str]] = {}

    def ancestors(self, term: str) -> set[str]:
        if term not in self._ancestors:
            seen, stack = {term}, [term]
            while stack:
                for parent in self.references.hpo.get(stack.pop(), {"is_a": []})["is_a"]:
                    if parent not in seen:
                        seen.add(parent)
                        stack.append(parent)
            self._ancestors[term] = seen
        return self._ancestors[term]

    def related(self, gene: str, term: str) -> bool:
        """True when the gene is annotated to the term, to a term under it or to one above it."""
        up = self.ancestors(term)
        return any(own in up or term in self.ancestors(own) for own in self.by_gene.get(gene, ()))

    def genes_of(self, term: str) -> list[str]:
        return sorted(gene for gene in self.by_term.get(term, ()) if gene in self.ensembl)


# ----------------------------------------------------------- part A: table


def count_full_table(path: Path, cfg: dict) -> dict:
    """The counts of part A taken from the full table (the release asset), line by line."""
    opener = gzip.open if Path(path).suffix == ".gz" else open
    rows = significant = 0
    tested, with_link, cell_types = set(), set(), set()
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        columns = handle.readline().rstrip("\n").split(",")
        if columns != cfg["link_columns"]:
            raise SystemExit(f"{Path(path).name}: the column line is not that of the HPO-to-cell-type table")
        hpo_at, ctd_at, cell_at, q_at = (columns.index(name) for name in ("hpo_id", "ctd", "CellType", cfg["link_q_column"]))
        for line in handle:
            cells = line.rstrip("\n").split(",")
            rows += 1
            tested.add(cells[hpo_at])
            try:
                q = float(cells[q_at])
            except ValueError:
                continue
            if 0 <= q < cfg["link_q_max"]:
                significant += 1
                with_link.add(cells[hpo_at])
                cell_types.add((cells[ctd_at], cells[cell_at]))
    return {"association_tests": rows, "significant_rows": significant, "phenotypes_tested": len(tested), "phenotypes_with_a_link": len(with_link), "cell_types": len(cell_types)}


def part_table(world: World, full_table: Path | None) -> dict:
    entry = world.references.files["phenotype_celltype"]
    links = world.references.links
    found = {
        "association_tests": entry.get("rows_in_source", links["n_rows"]),
        "significant_rows": links["n_significant"],
        "phenotypes_tested": len(world.references.tested),
        "phenotypes_with_a_link": len(links["links"]),
        "cell_types": len({(row["ctd"], row["celltype"]) for rows in links["links"].values() for row in rows}),
    }
    mapped = {world.references.celltype_map.get((row["ctd"], rules.author_celltype(row["celltype"], world.cfg["celltype_prefixes"]))) is not None
              for rows in links["links"].values() for row in rows}
    out = {"expected": PAPER, "found_in_bundle": found, "every_cell_type_name_maps_to_a_cell_ontology_term": mapped == {True},
           "distinct_cell_ontology_terms": len(world.references.cl_names), "unusable_q": links["n_unusable_q"]}
    ok = found == PAPER and mapped == {True}
    if full_table is not None:
        out["found_in_full_table"] = count_full_table(full_table, world.cfg)
        out["full_table_sha256"] = cio.sha256_of(full_table)
        ok = ok and out["found_in_full_table"] == PAPER and out["full_table_sha256"] == entry.get("source_sha256")
    out["result"] = "PASS" if ok else "FAIL"
    return out


# ------------------------------------------------- case files and scoring


def write_candidates(path: Path, rows: list[tuple[str, str]], world: World) -> Path:
    """candidates.tsv with one line per (case, gene symbol)."""
    schema = cio.load_schema("candidates", pem.SCHEMA_DIR)
    out = []
    for case, symbol in rows:
        row = {column: None for column in schema["x-columns"]}
        row.update(case_id=case, gene_id=world.ensembl[symbol], gene_symbol=symbol, ensembl_gene_id=world.ensembl[symbol], moi="AD", genome_build="GRCh38")
        out.append(row)
    out = cio.sorted_rows(out, schema)
    problems = cio.validate_rows(out, schema)
    if problems:
        raise SystemExit(f"level 2 wrote an invalid candidates.tsv: {problems[0]}")
    path.parent.mkdir(parents=True, exist_ok=True)
    cio.write_tsv(out, schema, path)
    return path


def write_cases(folder: Path, cases: list[tuple[str, str, str, str]], world: World) -> tuple[Path, Path]:
    """candidates.tsv and hpo_terms.tsv for (case, gene symbol, HPO term, label) tuples. The
    terms come from no report, so they carry no quote."""
    candidates = write_candidates(folder / "candidates.tsv", [(case, symbol) for case, symbol, _, _ in cases], world)
    schema = cio.load_schema("hpo-terms", pem.SCHEMA_DIR)
    release = world.references.files["hpo"]["release"].lstrip("v")
    terms = []
    for case, _, term, label in cases:
        line = {column: None for column in schema["x-columns"]}
        line.update(case_id=case, subject="proband", hpo_id=term, hpo_label=label, status="observed", hpo_release=release, producer_skill="pem-level2", producer_version=pem.VERSION)
        terms.append(line)
    problems = cio.validate_rows(terms, schema)
    if problems:
        raise SystemExit(f"level 2 wrote an invalid hpo_terms.tsv: {problems[0]}")
    cio.write_tsv(terms, schema, folder / "hpo_terms.tsv")
    return candidates, folder / "hpo_terms.tsv"


def score(folder: Path, cases: list[tuple[str, str, str, str]], world: World, slices: list[Path], retrieved: str) -> dict[str, dict]:
    """Run the skill's own code on the cases; returns, per case, its table record with the
    row's ``assessable`` and ``basis`` and the cell-type route's own state and value."""
    candidates, terms = write_cases(folder, cases, world)
    result = pem.match_files(candidates, terms, None, slices, world.refs_dir, world.cfg, retrieved)
    cio.write_jsonl(result["rows"], folder / "evidence.jsonl")
    pem._write_table(result["records"], pem.MATCH_COLUMNS, folder / "expression_matches.tsv")
    pem._write_table(result["links"], pem.LINK_COLUMNS, folder / "phenotype_links.tsv")
    by_row = {row["evidence_id"]: row for row in result["rows"]}
    out = {}
    for record in result["records"]:
        row = by_row[record["evidence_id"]]
        state = record["celltype_state"].split(":")[0]
        out[record["case_id"]] = {**record, "assessable": row["assessable"], "basis": row["basis"],
                                  "cites_slice": any(str(source.get("contract", "")).startswith("atlas-slice/") for source in row["sources"]),
                                  "celltype_assessable": state in CELL_STATES, "celltype_value": rules.value_of(state, pem.ROUTES["celltype"], world.cfg["values"])}
    if len(out) != len(cases):
        raise SystemExit(f"level 2: {len(cases)} cases written, {len(out)} scored")
    return out


def top_phenotypes(world: World, cell_types: set[str] | None, per_celltype: int) -> list[dict]:
    """The top links of the table per cell type: for each Cell Ontology term (all of them, or
    those given), its phenotypes by ascending q that have enough annotated genes. A
    phenotype is taken once, for the first cell type in identifier order that reaches it."""
    best: dict[str, list[tuple[float, str, str]]] = {}
    for term, rows in world.references.links["links"].items():
        for row in rows:
            mapped = world.references.celltype_map.get((row["ctd"], rules.author_celltype(row["celltype"], world.cfg["celltype_prefixes"])))
            if mapped is not None and (cell_types is None or mapped["cl_id"] in cell_types):
                best.setdefault(mapped["cl_id"], []).append((row["q"], row["line"], term))
    picked, used = [], set()
    for cl_id in sorted(best):
        taken = 0
        for q, _, term in sorted(best[cl_id]):
            if taken == per_celltype:
                break
            current = world.references.current(term)
            if term in used or current is None or not MIN_GENES <= len(world.genes_of(term)) <= MAX_GENES:
                continue
            used.add(term)
            taken += 1
            picked.append({"hpo_id": term, "label": world.references.hpo[current]["name"], "cl_id": cl_id, "q": q})
    return picked


def make_pairs(phenotypes: list[dict], world: World, rng: random.Random, group_key: str | None) -> list[dict]:
    """True pairs (a drawn annotated gene with its phenotype) and, for each, the same gene
    with another drawn phenotype it is not annotated to, directly or through the hierarchy;
    with ``group_key`` the other phenotype is also of another group (cell type)."""
    pairs = []
    for phenotype in phenotypes:
        genes = world.genes_of(phenotype["hpo_id"])
        for symbol in rng.sample(genes, min(GENES_PER_PHENOTYPE, len(genes))):
            others = [p for p in phenotypes if p["hpo_id"] != phenotype["hpo_id"] and (group_key is None or p[group_key] != phenotype[group_key])
                      and not world.related(symbol, p["hpo_id"])]
            if others:
                pairs.append({"gene": symbol, "true": phenotype, "shuffled": rng.choice(others)})
    return pairs


def _cases(pairs: list[dict]) -> list[tuple[str, str, str, str]]:
    cases = [(f"T{n:05d}", pair["gene"], pair["true"]["hpo_id"], pair["true"]["label"]) for n, pair in enumerate(pairs)]
    return cases + [(f"S{n:05d}", pair["gene"], pair["shuffled"]["hpo_id"], pair["shuffled"]["label"]) for n, pair in enumerate(pairs)]


def compare(pairs: list[dict], scored: dict[str, dict], route: str) -> dict:
    """True against shuffled, pair by pair and phenotype by phenotype. ``route`` 'row' reads
    the row's value and its ``assessable``; 'celltype' the cell-type route's own. A pair
    counts only when both of its rows were assessable."""
    flag, value = ("assessable", "value") if route == "row" else ("celltype_assessable", "celltype_value")
    true_rows = [scored[f"T{n:05d}"] for n in range(len(pairs))]
    shuffled_rows = [scored[f"S{n:05d}"] for n in range(len(pairs))]
    both = [(n, true[value], shuffled[value]) for n, (true, shuffled) in enumerate(zip(true_rows, shuffled_rows)) if true[flag] and shuffled[flag]]
    plus = sum(1 for _, a, b in both if a > b)
    minus = sum(1 for _, a, b in both if a < b)
    by_phenotype: dict[str, list[float]] = {}
    for n, a, b in both:
        by_phenotype.setdefault(pairs[n]["true"]["hpo_id"], []).append(a - b)
    means = [sum(differences) / len(differences) for differences in by_phenotype.values()]
    phenotypes_plus, phenotypes_minus = sum(1 for mean in means if mean > 0), sum(1 for mean in means if mean < 0)
    mean = lambda values: sum(values) / len(values) if values else None  # noqa: E731
    out = {
        "compared": "row value" if route == "row" else "cell-type route alone",
        "pairs": len(pairs), "true_assessable": sum(1 for row in true_rows if row[flag]), "shuffled_assessable": sum(1 for row in shuffled_rows if row[flag]),
        "both_assessable": len(both), "true_higher": plus, "shuffled_higher": minus, "equal": len(both) - plus - minus,
        "mean_true": mean([a for _, a, _ in both]), "mean_shuffled": mean([b for _, _, b in both]),
        "true_above_zero": sum(1 for _, a, _ in both if a > 0), "shuffled_above_zero": sum(1 for _, _, b in both if b > 0),
        "sign_test_p_pairs": sign_test(plus, minus),
        "phenotypes": len(by_phenotype), "phenotypes_true_higher": phenotypes_plus, "phenotypes_shuffled_higher": phenotypes_minus,
        "phenotypes_equal": len(by_phenotype) - phenotypes_plus - phenotypes_minus, "sign_test_p_phenotypes": sign_test(phenotypes_plus, phenotypes_minus),
    }
    out["result"] = "PASS" if plus > minus and phenotypes_plus > phenotypes_minus and out["sign_test_p_phenotypes"] < PAIRS_ALPHA else "FAIL"
    return out


def _outcomes(pairs: list[dict], scored: dict[str, dict], prefix: str) -> dict:
    counts: dict[str, int] = {}
    for n in range(len(pairs)):
        key = scored[f"{prefix}{n:05d}"]["outcome"]
        counts[key] = counts.get(key, 0) + 1
    return dict(sorted(counts.items()))


def _write_pairs(path: Path, pairs: list[dict], scored: dict[str, dict]) -> None:
    keys = ("value", "outcome", "celltype_state", "anatomy_state")
    path.write_text(json.dumps([{"gene": p["gene"], "true": p["true"], "shuffled": p["shuffled"],
                                 **{f"true_{key}": scored[f"T{n:05d}"][key] for key in keys}, **{f"shuffled_{key}": scored[f"S{n:05d}"][key] for key in keys}}
                                for n, p in enumerate(pairs)], indent=1) + "\n", encoding="utf-8")


def part_pairs_anatomy(world: World, out: Path, rng: random.Random, retrieved: str) -> dict:
    phenotypes = top_phenotypes(world, None, PHENOTYPES_PER_CELLTYPE)
    pairs = make_pairs(phenotypes, world, rng, "cl_id")
    scored = score(out / "pairs_anatomy", _cases(pairs), world, [], retrieved)
    result = compare(pairs, scored, "row")
    result.update(phenotypes_drawn=len(phenotypes), cell_types=len({p["cl_id"] for p in phenotypes}), true_outcomes=_outcomes(pairs, scored, "T"),
                  shuffled_outcomes=_outcomes(pairs, scored, "S"), route="anatomy fallback only (no slice)")
    _write_pairs(out / "pairs_anatomy" / "pairs.json", pairs, scored)
    return result


def slice_composition(manifest_path: Path, manifest: dict) -> dict:
    """Where the cells of a slice come from: cells per dataset (the column the manifest
    names) and per assay (the obs column ``assay`` of a Census slice, where there is one),
    overall and per cell type. Reported only; no criterion reads it."""
    import warnings

    import anndata as ad

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        obs = ad.read_h5ad(Path(manifest_path).parent / manifest["file"]["path"], backed="r").obs

    def counts(column: str | None) -> dict:
        if not column or column not in obs.columns:
            return {}
        return {str(key): int(n) for key, n in sorted(obs[column].astype(str).value_counts().items())}

    by_type: dict[str, dict] = {}
    cell_type = manifest["obs_columns"].get("cell_type_id")
    if cell_type in obs.columns and "assay" in obs.columns:
        for (cl, assay), n in sorted(obs.groupby([obs[cell_type].astype(str), obs["assay"].astype(str)]).size().items()):
            if n:
                by_type.setdefault(cl, {})[assay] = int(n)
    return {"cells_by_dataset": counts(manifest["obs_columns"].get("dataset_id")), "cells_by_assay": counts("assay"), "cells_by_cell_type_and_assay": by_type}


def part_pairs_celltype(world: World, out: Path, plan_path: Path, slices: list[Path], retrieved: str) -> dict:
    """The pairs of the plan, drawn before the slice existed, on the slice(s) given."""
    plan = json.loads(Path(plan_path).read_text(encoding="utf-8"))
    pairs = plan["pairs"]
    manifest_paths = pem.find_slices(slices)
    manifests = [cio.read_document(path) for path in manifest_paths]
    in_slices = {gene for manifest in manifests for gene in (manifest["query"]["genes"] or [])}
    missing = sorted({world.ensembl[pair["gene"]] for pair in pairs} - in_slices)
    scored = score(out / "pairs_celltype", _cases(pairs), world, slices, retrieved)
    result = compare(pairs, scored, "celltype")
    rows = compare(pairs, scored, "row")
    rows.pop("result")
    by_cell_type: dict[str, dict] = {}
    for n, pair in enumerate(pairs):
        entry = by_cell_type.setdefault(pair["true"]["cl_id"], {"pairs": 0, "both_assessable": 0, "true_higher": 0, "shuffled_higher": 0})
        true, shuffled = scored[f"T{n:05d}"], scored[f"S{n:05d}"]
        entry["pairs"] += 1
        if true["celltype_assessable"] and shuffled["celltype_assessable"]:
            entry["both_assessable"] += 1
            entry["true_higher"] += true["celltype_value"] > shuffled["celltype_value"]
            entry["shuffled_higher"] += true["celltype_value"] < shuffled["celltype_value"]
    result.update(phenotypes_drawn=len({p["true"]["hpo_id"] for p in pairs}), cell_types_planned=len(plan["release_primary_cells"]),
                  cell_types_with_enough_cells=sorted({entry["cell_type_id"] for manifest in manifests for entry in manifest["cell_counts"]
                                                       if entry["n_cells"] >= world.cfg["min_cells_per_celltype"]} & set(plan["release_primary_cells"])),
                  genes_of_the_plan_not_asked_of_the_slice=missing, true_outcomes=_outcomes(pairs, scored, "T"), shuffled_outcomes=_outcomes(pairs, scored, "S"),
                  rows_with_both_routes=rows, by_true_cell_type=dict(sorted(by_cell_type.items())),
                  route="cell types of the slice; the criterion reads the cell-type route alone",
                  slices=[{"name": manifest["source"]["name"], "release": manifest["source"]["release"], "retrieved": manifest["source"]["retrieved"],
                           "sha256": manifest["file"]["sha256"], "n_cells": manifest["n_cells"], "n_genes": manifest["n_genes"], **slice_composition(path, manifest)}
                          for path, manifest in zip(manifest_paths, manifests)])
    if missing:
        result["result"] = "FAIL"
    _write_pairs(out / "pairs_celltype" / "pairs.json", pairs, scored)
    return result


# -------------------------------------------------------- part C: fallback


def anatomy_coverage(world: World) -> dict:
    """What the anatomy link gives for every phenotypic abnormality of the bundle's HPO file."""
    hpo = world.references.hpo
    children: dict[str, list[str]] = {}
    for term, entry in hpo.items():
        for parent in entry["is_a"]:
            children.setdefault(parent, []).append(term)
    seen, stack = set(), ["HP:0000118"]
    while stack:
        for child in children.get(stack.pop(), ()):
            if child not in seen:
                seen.add(child)
                stack.append(child)
    counts: dict[str, int] = {}
    lacking = {"linked": 0, "other": 0}
    for term in sorted(seen):
        if hpo[term]["obsolete"]:
            continue
        link = world.references.anatomy(term, world.cfg)
        key = link["status"] if link["status"] != "linked" else f"linked_level_{link['level']}"
        counts[key] = counts.get(key, 0) + 1
        if world.references.cell_links(term, world.cfg)[0] != "linked":
            lacking["linked" if link["status"] == "linked" else "other"] += 1
    return {"phenotypic_abnormalities": sum(counts.values()), "anatomy_link": dict(sorted(counts.items())), "without_a_cell_type_link": lacking}


def part_fallback(world: World, out: Path, rng: random.Random, retrieved: str) -> dict:
    lacking = []
    for term in sorted(world.by_term):
        if world.references.current(term) != term or not MIN_GENES <= len(world.genes_of(term)) <= MAX_GENES:
            continue
        state, _ = world.references.cell_links(term, world.cfg)
        link = world.references.anatomy(term, world.cfg)
        if state != "linked" and link["status"] == "linked":
            lacking.append({"hpo_id": term, "label": world.references.hpo[term]["name"], "table_state": state, "tissues": ";".join(link["tissues"])})
    drawn = rng.sample(lacking, min(FALLBACK_PHENOTYPES, len(lacking)))
    pairs = make_pairs(drawn, world, rng, "tissues")
    scored = score(out / "fallback", _cases(pairs), world, [], retrieved) if pairs else {}
    true_rows = [scored[f"T{n:05d}"] for n in range(len(pairs))]
    answered = all(row["assessable"] and not row["cites_slice"] for row in true_rows)
    positive = [row for row in true_rows if row["value"] > 0]
    through_anatomy = all(row["basis"] == [pem.ROUTES["anatomy"]] for row in positive)
    comparison = compare(pairs, scored, "row")
    comparison.pop("result")
    if pairs:
        _write_pairs(out / "fallback" / "pairs.json", pairs, scored)
    return {"phenotypes_the_table_lacks_with_genes_and_an_anatomy_link": len(lacking), "phenotypes_drawn": len(drawn),
            "by_table_state": {state: sum(1 for p in drawn if p["table_state"] == state) for state in ("not_in_table", "tested_no_link")},
            "true_pairs": len(pairs), "true_pairs_assessable": sum(1 for row in true_rows if row["assessable"]), "true_pairs_above_zero": len(positive),
            "true_outcomes": _outcomes(pairs, scored, "T"), "all_rows_through_anatomy": through_anatomy, "against_shuffled_informative_only": comparison,
            "result": "PASS" if pairs and answered and positive and through_anatomy else "FAIL"}


# ----------------------------------------------------------- part D: blood


def fetch_blood(names: list[str], column: str, dataset: str, path: Path) -> Path:
    """Ask the tissue service for the median of each gene in one tissue; save the answer."""
    records = []
    for start in range(0, len(names), 50):
        query = [("gencodeId", name) for name in names[start:start + 50]] + [("tissueSiteDetailId", column), ("datasetId", dataset), ("itemsPerPage", "250")]
        url = BLOOD_ENDPOINT + "?" + urllib.parse.urlencode(query)
        with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": USER_AGENT}), timeout=120) as response:
            document = json.loads(response.read().decode("utf-8"))
        if document.get("paging_info", {}).get("totalNumberOfItems") != len(document["data"]):
            raise SystemExit("the tissue service answered with one page of a longer list")
        records += document["data"]
    path.write_text(json.dumps({"endpoint": BLOOD_ENDPOINT, "datasetId": dataset, "tissueSiteDetailId": column, "fetched": datetime.date.today().isoformat(), "data": records}, indent=1) + "\n",
                    encoding="utf-8")
    return path


def part_blood(world: World, out: Path, rng: random.Random, response_path: Path | None, live: bool) -> dict:
    column = world.cfg["blood_tissue_id"]
    release = world.references.files["tissue_expression"]["release"]
    drawn = rng.sample(sorted(world.ensembl), min(BLOOD_GENES, len(world.ensembl)))
    if response_path is None and not live:
        return {"result": "NOT RUN", "reason": "give --blood-api (network) or --blood-response", "genes": len(drawn)}
    candidates = write_candidates(out / "blood" / "candidates.tsv", [("BLOOD", symbol) for symbol in drawn], world)
    table = pem.blood_rows(pem._read_table(candidates, "candidates"), world.references, world.cfg)
    cio.write_tsv(table, cio.load_schema("blood-expression", pem.SCHEMA_DIR), out / "blood" / "blood_expression.tsv")
    if response_path is None:
        response_path = fetch_blood(sorted(world.versioned[symbol] for symbol in drawn), column, f"gtex_{release}", out / "blood" / "gtex_api_medianGeneExpression.json")
    api = {record["gencodeId"]: record for record in json.loads(Path(response_path).read_text(encoding="utf-8"))["data"] if record["tissueSiteDetailId"] == column}
    missing, differ, flags = [], [], []
    for line in table:
        record = api.get(world.versioned[line["gene_symbol"]])
        if record is None or record.get("unit") != "TPM":
            missing.append(line["gene_symbol"])
            continue
        theirs = rules.blood_status(record["median"], world.cfg["blood_expressed_min_tpm"])
        if theirs != line["blood_status"]:
            flags.append({"gene": line["gene_symbol"], "skill": line["blood_status"], "second_route": theirs})
        if line["tpm"] is None or abs(line["tpm"] - record["median"]) > max(BLOOD_TOLERANCE, BLOOD_TOLERANCE * abs(record["median"])):
            differ.append({"gene": line["gene_symbol"], "skill": line["tpm"], "second_route": record["median"]})
    statuses = {status: sum(1 for line in table if line["blood_status"] == status) for status in ("expressed", "not_expressed", "unknown")}
    return {"genes": len(drawn), "skill_statuses": statuses, "not_returned_by_second_route": missing, "flag_disagreements": flags, "median_disagreements": differ,
            "second_route": Path(response_path).name, "result": "PASS" if not missing and not flags and not differ else "FAIL"}


# ---------------------------------------------------------- slice planning


def plan_celltypes(world: World, out: Path) -> Path:
    """A query naming every cell type of the table, for an estimate without a fetch: its
    result gives the release's cell count per type, by which --plan-slice chooses."""
    query = {"organism": world.cfg["query_organism"], "cell_types": [{"id": cl, "label": world.references.cl_names[cl]} for cl in sorted(world.references.cl_names)],
             "tissues": [], "genes": [sorted(world.ensembl.values())[0]], "primary_only": True}
    out.mkdir(parents=True, exist_ok=True)
    (out / "celltypes_query.json").write_text(json.dumps(query, indent=2) + "\n", encoding="utf-8")
    return out / "celltypes_query.json"


def plan_slice(world: World, out: Path, estimate: Path, rng: random.Random) -> Path:
    """The slice query of part B2 and its pairs: the cell types of the table with a count of
    primary cells in the release between SLICE_MIN_CELLS and SLICE_MAX_CELLS (the
    SLICE_CELLTYPES with the most cells), and every gene of the pairs drawn for them.

    ``estimate`` is the result.json of an estimate without a fetch. Its layout was taken
    from a real one (Census 2025-11-08, 2026-12-13): the release's counts per cell type are
    ``data.release.cell_types[<id>].unique_cell_count`` (primary cells); a cell type the
    release does not hold has no entry."""
    try:
        release = json.loads(Path(estimate).read_text(encoding="utf-8"))["data"]["release"]
        counts = {cl: int(entry["unique_cell_count"]) for cl, entry in release["cell_types"].items()}
    except (KeyError, TypeError, ValueError) as error:
        raise SystemExit(f"{Path(estimate).name} is not the result of an estimate (data.release.cell_types): {error!r}") from error
    fitting = sorted((cl for cl in world.references.cl_names if SLICE_MIN_CELLS <= counts.get(cl, 0) <= SLICE_MAX_CELLS), key=lambda cl: (-counts[cl], cl))[:SLICE_CELLTYPES]
    if not fitting:
        raise SystemExit(f"no cell type of the table has between {SLICE_MIN_CELLS} and {SLICE_MAX_CELLS} primary cells in the release: nothing to plan")
    phenotypes = top_phenotypes(world, set(fitting), PHENOTYPES_PER_CELLTYPE)
    pairs = make_pairs(phenotypes, world, rng, "cl_id")
    genes = sorted({world.ensembl[pair["gene"]] for pair in pairs})
    query = {"organism": world.cfg["query_organism"], "cell_types": [{"id": cl, "label": world.references.cl_names[cl]} for cl in sorted(fitting)], "tissues": [], "genes": genes,
             "primary_only": True}
    out.mkdir(parents=True, exist_ok=True)
    (out / "slice_query.json").write_text(json.dumps(query, indent=2) + "\n", encoding="utf-8")
    in_release = sum(1 for cl in world.references.cl_names if counts.get(cl, 0) > 0)
    (out / "slice_plan.json").write_text(json.dumps({"release": release.get("census_version"), "release_primary_cells": {cl: counts[cl] for cl in sorted(fitting)},
                                                     "expected_cells": sum(counts[cl] for cl in fitting), "cell_types_of_the_table": len(world.references.cl_names),
                                                     "cell_types_of_the_table_in_the_release": in_release,
                                                     "cell_types_of_the_table_in_the_size_range": sum(1 for cl in world.references.cl_names if SLICE_MIN_CELLS <= counts.get(cl, 0) <= SLICE_MAX_CELLS),
                                                     "phenotypes": phenotypes, "genes": len(genes), "pairs": pairs}, indent=1) + "\n", encoding="utf-8")
    return out / "slice_query.json"


def _versions() -> dict:
    out = {"python": platform.python_version()}
    for package in ("anndata", "numpy", "pandas", "jsonschema", "h5py"):
        try:
            out[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            out[package] = None
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--refs", type=Path, required=True, help="reference bundle (pem_refs.json)")
    parser.add_argument("--annotations", type=Path, required=True, help="genes_to_phenotype.txt of the bundle's HPO release")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=SEED)
    parser.add_argument("--full-table", type=Path, default=None, help="part A: the full table (the release asset), counted line by line as well")
    parser.add_argument("--slice", type=Path, action="append", default=None, help="atlas slice for part B2 (fetched from slice_query.json)")
    parser.add_argument("--slice-plan", type=Path, default=None, help="slice_plan.json written by --plan-slice; needed with --slice")
    parser.add_argument("--blood-api", action="store_true", help="part D: ask the GTEx Portal API (network)")
    parser.add_argument("--blood-response", type=Path, default=None, help="part D: a response saved by an earlier run")
    parser.add_argument("--plan-celltypes", action="store_true", help="only write celltypes_query.json")
    parser.add_argument("--plan-slice", type=Path, default=None, metavar="ESTIMATE_RESULT_JSON", help="only write slice_query.json and slice_plan.json from the result.json of the estimate")
    parser.add_argument("--parts", default="table,pairs,fallback,blood", help="comma-separated parts to run")
    parser.add_argument("--retrieved", default=None, help="date written on the case-file sources (YYYY-MM-DD); default today")
    args = parser.parse_args(argv)
    if (args.slice is None) != (args.slice_plan is None):
        parser.error("--slice and --slice-plan go together")
    retrieved = args.retrieved or datetime.date.today().isoformat()
    cfg = pem.load_defaults(None)
    world = World(args.refs, args.annotations, cfg)
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    if args.plan_celltypes:
        print(plan_celltypes(world, out))
        return 0
    if args.plan_slice is not None:
        print(plan_slice(world, out, args.plan_slice, random.Random(args.seed)))
        return 0
    parts = [part.strip() for part in args.parts.split(",") if part.strip()]
    criteria = {"pairs_alpha": PAIRS_ALPHA, "phenotypes_per_celltype": PHENOTYPES_PER_CELLTYPE, "genes_per_phenotype": GENES_PER_PHENOTYPE, "min_genes": MIN_GENES, "max_genes": MAX_GENES,
                "slice_min_cells": SLICE_MIN_CELLS, "slice_max_cells": SLICE_MAX_CELLS, "slice_celltypes": SLICE_CELLTYPES, "fallback_phenotypes": FALLBACK_PHENOTYPES,
                "blood_genes": BLOOD_GENES, "blood_tolerance": BLOOD_TOLERANCE}
    summary: dict = {"skill_version": pem.VERSION, "seed": args.seed, "retrieved": retrieved, "versions": _versions(), "criteria": criteria,
                     "bundle": {key: {"file": entry["path"], "release": entry["release"], "sha256": entry["sha256"]} for key, entry in world.references.files.items()},
                     "annotations_sha256": cio.sha256_of(args.annotations), "usable_genes": len(world.ensembl),
                     "defaults": {k: cfg[k] for k in sorted(cfg) if k not in ("link_columns",)}, "parts": {}}
    if "table" in parts:
        summary["parts"]["A_table"] = part_table(world, args.full_table)
    if "pairs" in parts:
        summary["parts"]["B1_pairs_anatomy"] = part_pairs_anatomy(world, out, random.Random(args.seed), retrieved)
        if args.slice:
            summary["parts"]["B2_pairs_celltype"] = part_pairs_celltype(world, out, args.slice_plan, args.slice, retrieved)
    if "fallback" in parts:
        summary["anatomy_coverage"] = anatomy_coverage(world)
        summary["parts"]["C_fallback"] = part_fallback(world, out, random.Random(args.seed), retrieved)
    if "blood" in parts:
        summary["parts"]["D_blood"] = part_blood(world, out, random.Random(args.seed), args.blood_response, args.blood_api)
    results = {name: part["result"] for name, part in summary["parts"].items()}
    summary["results"] = results
    summary["result"] = "PASS" if results and all(value == "PASS" for value in results.values()) else "FAIL" if "FAIL" in results.values() else "INCOMPLETE"
    (out / "level2_summary.json").write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
    for name, part in summary["parts"].items():
        print(f"{name}: {part['result']}")
    print(f"level 2: {summary['result']}  ({(out / 'level2_summary.json').name} in {out.name})")
    return 0 if summary["result"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
