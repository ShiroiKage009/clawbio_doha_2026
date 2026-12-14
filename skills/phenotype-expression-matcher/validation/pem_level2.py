#!/usr/bin/env python3
"""Level-2 validation of phenotype-expression-matcher (PLAN.md 9.2, row 7).

    uv run python skills/phenotype-expression-matcher/validation/pem_level2.py --refs <bundle> \
        --annotations genes_to_phenotype.txt --output <run_dir> [--full-table phenomix_results.tsv.gz] \
        [--slice <slice_dir> --slice-plan slice_plan.json] [--blood-api | --blood-response <saved.json>] \
        --pool development|heldout [--multi-slice <slice_dir>] [--release-counts <estimate result.json>]

Parts, each PASS or FAIL by a criterion fixed below before the first scoring run:

A  ``table``     The bundle's table is the published one: its counts equal the paper's, and
                 the rows the skill takes for links are those with a positive coefficient.
B  ``pairs``     Gene-phenotype pairs from the top of the table score above shuffled pairs.
                 B1 scores them through the anatomy fallback (no slice); B2, with ``--slice``
                 and ``--slice-plan``, through the cell-type route on a real atlas slice.
C  ``fallback``  The anatomy fallback answers for phenotypes the table lacks.
D  ``blood``     The blood flag agrees with GTEx whole blood asked a second way (the Portal
                 API, ``--blood-api``; or a response saved by an earlier run, ``--blood-response``).
E  ``multi``     Cases of 5 to 20 phenotypes, as a real case has: the disease gene against
                 shuffled genes, and the same cases cut to one phenotype as the reference
                 of the chance rate. The cases are drawn from one of two gene pools
                 (``--pool``). E1 through the anatomy fallback (no slice); with
                 ``--multi-slice``, E2 through the cell-type route on the whole slice and E3
                 on the part of it that the case's own ``atlas_query.json`` rule would name.

Gene-phenotype pairs come from the HPO's own ``genes_to_phenotype.txt`` (the release of
the bundle's HPO file). Every score is produced by the skill's own code path
(``match_files``, ``blood_rows``) on case files written here: in parts B and C one case per
pair, with one gene and one observed phenotype; in part E one case per disease gene, with
its phenotypes and the shuffled genes as further candidates. Nothing is scored by a second
implementation. Real files stay outside the repository; this script writes only under
``--output``. ``level2_summary.json`` records the command, the commit of the checkout and
the checksums of the code that ran.

``--plan-celltypes`` and ``--plan-slice`` write the two queries part B2 needs for an atlas
fetcher that reads the query layout of ``atlas_query.json`` (run it yourself, as a separate
step; VALIDATION.md has the commands). ``--plan-slice`` also writes ``slice_plan.json``:
the pairs of part B2, drawn before the slice exists. ``--plan-multi-slice`` with ``--pool``
and ``--release-counts`` writes the query of the slice of parts E2 and E3 for that pool.
``--workers`` spreads the parts of the slice that E3 writes over processes.
"""

from __future__ import annotations

import argparse
import datetime
import gzip
import hashlib
import importlib.metadata
import importlib.util
import json
import multiprocessing
import platform
import random
import re
import shutil
import statistics
import subprocess
import sys
import urllib.parse
import urllib.request
from fractions import Fraction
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
#    The paper counts on q alone, rows of either direction.
PAPER = {"association_tests": 2206994, "significant_rows": 46514, "phenotypes_tested": 11028, "phenotypes_with_a_link": 9575, "cell_types": 201}
# A, by direction (added 2026-12-13 for version 0.1.1, before its first run). The final
#    review of 0.1.0 counted, in the bundle's table, 936 of the 46,514 rows with a negative
#    estimate, across 220 phenotypes; the project lead confirmed both numbers on the same
#    file. Neither number comes from this skill's code. The links are the rest: 46,514 - 936.
#    The counts by direction must be equal; no row read as a link may carry an estimate that
#    is not above link_estimate_above; and the review's example must be in the table, with a
#    negative estimate, and be no link: intellectual disability with myeloid cells.
DIRECTION = {"significant_rows_not_positive": 936, "phenotypes_with_such_a_row": 220, "links": 46514 - 936}
DIRECTION_EXAMPLE = {"hpo_id": "HP:0001249", "ctd": "DescartesHuman", "CellType": "Myeloid_cells"}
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
# The address of the second route is pem_defaults.json, level2_blood_endpoint.
#
# ---- part E, criteria fixed on 2026-12-13, before its first scoring run --------------------
# Why: parts B and C score one phenotype per case. A real case has many, the linked units
#    are then the union over all of them, and the background of a slice fetched from the
#    skill's atlas_query.json is the first query_background_celltypes cell types in
#    identifier order (final review of 0.1.0, finding 2). What had been looked at before
#    these criteria were written: sizes only (the cell count of the own query and the number
#    of linked tissues of 300 sampled cases). No score of a case with several phenotypes had
#    been computed.
# Cases: one per gene. A (disease, gene) annotation set of genes_to_phenotype.txt is usable
#    when the gene has one line of the tissue table and the set holds at least
#    MULTI_MIN_TERMS current terms under 'Phenotypic abnormality' (HP:0000118). For a drawn
#    gene, one of its usable diseases is drawn, then n of its terms, n uniform from
#    MULTI_MIN_TERMS to min(MULTI_MAX_TERMS, terms it has). The case's other candidates are
#    MULTI_SHUFFLED genes drawn from the other usable genes that are annotated to none of
#    the case's terms, nor to a term above or below one of them. A case with no such gene is
#    dropped. E1 draws MULTI_CASES cases from every usable gene; E2 and E3 draw from the
#    genes the slice holds (true and shuffled alike), as many cases as there are, at most
#    MULTI_CASES.
# Routes: E1 the anatomy fallback, no slice. E2 the cell-type route on the whole slice of
#    part B2 (every cell type of the slice no phenotype is linked to is background). E3 the
#    cell-type route on a part of that slice made per case: the cell types the case's
#    phenotypes are linked to, and the first query_background_celltypes others in identifier
#    order, both among the cell types the slice holds. That is the rule of atlas_query.json
#    applied within the slice; it is a reduced route. A slice fetched from a case's own
#    query was not available: with --release-counts, part E1 reports how many cells each
#    own query names in the atlas release against the fetcher's size guard.
# Criteria, the same two for E1, E2 and E3 (E1 on the row value; E2 and E3 on the cell-type
#    route alone, as in B2):
#    (i)  the cases in which the disease gene scores above the mean of its assessable
#         shuffled genes outnumber the cases with the reverse, with a one-sided exact sign
#         test over cases below PAIRS_ALPHA (a case counts when the disease gene and at
#         least one shuffled gene were assessable);
#    (ii) a value above 0 is at least as much likelier for a disease gene than for a
#         shuffled gene as the rows claim. The ratio is (assessable disease-gene rows above
#         0 / assessable disease-gene rows) over (assessable shuffled rows above 0 /
#         assessable shuffled rows). The claim is SUPPORTING_ODDS to the power of the mean
#         value of the disease-gene rows above 0: PLAN.md 7.1 adds ln(tier odds) x value to
#         the log-odds of a gene, and gives 2.08 as the odds of the supporting tier
#         (Tavtigian 2018, doi 10.1038/gim.2017.210). With no shuffled row above 0 the
#         ratio has no finite value and the criterion holds when a disease-gene row is
#         above 0; with no disease-gene row above 0 it fails.
#    Reported and not judged: the same counts by number of phenotypes (MULTI_SIZE_CLASSES)
#    and by value.
#    Note of 2026-12-13, after the first run (commit eaa6092e; E1, E2 and E3 held (ii) and
#    failed (i)). The criteria stay as registered and the result stays FAIL. Criterion (i)
#    turned out to be badly built: it compares one gene with the mean of MULTI_SHUFFLED
#    genes, most values are 0, and the mean of five is above 0 more often than one gene is.
#    A disease gene no different from a shuffled gene is then 'lower' in most cases that
#    are not ties, so (i) cannot tell 'no better' from 'worse'. pem_level2_posthoc.py counts,
#    from the saved cases, the disease gene against one shuffled gene and what (i) gives
#    for any gene in the disease gene's place. That reading is post hoc and judges nothing.
#    A next run that wants a criterion of this kind has to register a new one, dated,
#    before it scores new cases (another SEED), not these.
MULTI_MIN_TERMS, MULTI_MAX_TERMS = 5, 20
MULTI_SIZE_CLASSES = ((5, 9), (10, 14), (15, 20))
MULTI_CASES = 300
MULTI_SHUFFLED = 5
SUPPORTING_ODDS = 2.08
PHENOTYPE_ROOT = "HP:0000118"
#
# ---- part E for version 0.2.0: the cases, fixed on 2026-12-14 before any of them was scored --
# Decision of the user, 14 December 2026: the many-phenotype scoring is redesigned (0.2.0),
#    developed on a draw of its own, and judged once on fresh cases under another seed.
# Two pools. Every gene symbol belongs to one pool by the symbol alone: the parity of the
#    first byte of SHA-256(MULTI_POOL_SALT + ':' + symbol), even for 'development', odd for
#    'heldout'. A case of a pool has its disease gene and its shuffled genes in that pool, so
#    no gene of a held-out case was a candidate of a development case.
# Left out of both pools: the disease genes of the part E1 cases of the 0.1.1 run (drawn
#    again here with that run's seed, PRIOR_SEED, by the same function). Left out of the
#    slices of the cell-type arms as well: the genes of the B2 pairs, which were the genes of
#    parts E2 and E3 of the 0.1.1 run. No case of 0.2.0 has a disease gene of a 0.1.1 case of
#    the same route.
# Seeds: MULTI_SEEDS, one per pool, neither the seed of the 0.1.1 run. Parts A to D keep
#    their seed (SEED) and their criteria: they are repeated, not drawn again.
# Slices of the cell-type arms: one per pool, written as a query by --plan-multi-slice, with
#    MULTI_SLICE_GENES genes drawn from the pool. The held-out slice is fetched only after
#    the criteria below are registered.
#    Cell types, changed on 2026-12-14 during development, before any held-out case was
#    drawn or scored. The first plan took the cell types of the B2 slice (19, chosen by cell
#    count alone). On the development cases that slice held a cell type of the focus (the
#    cell types the most phenotypes of a case are linked to, counted over the whole table)
#    for 31 of 300 cases: the atlas has millions of cells of the cell types phenotypes most
#    often point to, and a slice chosen for being small leaves them out. Scored on what such
#    a slice does hold, a gene is read against a minority of the phenotypes, and the disease
#    gene was no better than a shuffled one (pem_design_dev.py, 'focus_measured'). The skill
#    now scores a gene only in the focus, and a slice has to hold it.
#    The rule now, the same cell types for both pools, from the development cases alone:
#    the E1 cases of the development pool are drawn, and each gets the plan of the skill's
#    own query rule over the cell types of the table (pem_rules.query_plan). (a) Focus cell
#    types are taken in descending order of (development cases with the cell type in their
#    focus) / (primary cells of it in the release), each one that still fits while the sum
#    of their cells stays within MULTI_SLICE_FOCUS_CELLS; a cell type the release does not
#    hold is left out. (b) Every cell type that the query rule names as background for at
#    least MULTI_SLICE_BACKGROUND_SHARE of the development cases is added. No held-out case
#    is drawn to plan a slice, and no score takes part.
MULTI_POOL_SALT = "pem-level2-0.2.0"
MULTI_SEEDS = {"development": 20261214, "heldout": 20261215}
PRIOR_SEED = 20261213
MULTI_SLICE_GENES = 300
MULTI_SLICE_FOCUS_CELLS = 700_000
MULTI_SLICE_BACKGROUND_SHARE = 0.5
#
# ---- part E for version 0.2.0: the arms and the criteria ------------------------------------
# Registered on 2026-12-14, in the commit that adds this paragraph: after the development
#    run, and before the held-out pool was touched. No case of the held-out pool had been
#    drawn, no slice of its genes planned or fetched, and no gene of it scored by 0.2.0.
#    Seen before registering: the 0.1.1 run (pem-level2-eaa6092e: other disease genes,
#    another seed), and the development run of this script at commit 60c8ab1f (pool
#    'development', seed 20261214, its own slice; /data/runs/pem-level2-020-dev), in which
#    every arm met all three criteria below.
#    Changed during development, on development cases only: the focus is counted over every
#    linked unit and not over the measured ones; where the cell-type route is assessable it
#    answers every phenotype the table links; the slice plan of the cell-type arms (above);
#    E3 keeps what the slice holds of the case's own query, made over the table.
#    Not changed after a development score was read: max_focus_share (0.3; in the tests of
#    the rule at commit fe266189, before the first development case was scored), the three
#    criteria and MULTI_CHANCE_TOLERANCE (1.5). The history cannot show the last two: they
#    were written before the first development try and first committed after it (b6eee9bb).
#    The held-out pool is scored once, with these criteria and with the rule and the
#    cut-offs of this commit. Its result stands, whatever it is.
# Arms. E1: MULTI_CASES cases drawn with the pool's seed from the pool's genes, through the
#    anatomy fallback (no slice), judged on the row value. E2 and E3: cases drawn with the
#    same seed from the genes of the pool's slice (--multi-slice), judged on the cell-type
#    route alone, as in B2. E2 reads the whole slice. E3 reads, per case, the part of the
#    slice that the case's own atlas_query.json names (pem_rules.query_plan over the cell
#    types of the table: the cell types the most phenotypes of the case are linked to, and
#    the first cell types in identifier order that none is linked to, as many as keep the
#    scored ones within max_focus_share, at least query_background_celltypes). E3 is a
#    reduced route: not a slice fetched from the case's own query, and a case whose query
#    names cell types the slice does not hold has fewer of them than its own slice would.
# Reference of the chance rate: every arm is scored a second time with each case cut to one
#    of its phenotypes, drawn by the pool's seed and the case alone (one_phenotype_cases);
#    the genes and the shuffled genes stay. That is the one-phenotype level in the same
#    design.
# Criteria, the same three for E1, E2 and E3:
#    (i)   Paired, one against one. Each case compares its disease gene with ONE shuffled
#          gene, the first of the case's sorted list; a case counts when both rows were
#          assessable. The cases in which the disease gene is higher outnumber those in which
#          it is lower, with a one-sided exact sign test below PAIRS_ALPHA. For a gene no
#          better than a shuffled one, higher and lower are equally likely: this is what the
#          criterion (i) of 2026-12-13 lacked.
#    (ii)  As registered on 2026-12-13: a value above 0 is at least as much likelier for a
#          disease gene than for a shuffled gene as the rows claim, SUPPORTING_ODDS to the
#          power of the mean value of the disease-gene rows above 0. All assessable shuffled
#          rows count. With no shuffled row above 0 the criterion holds when a disease-gene
#          row is above 0; with no disease-gene row above 0 it fails.
#    (iii) Chance stays near the one-phenotype level: the share of the assessable shuffled
#          rows that are above 0 is at most MULTI_CHANCE_TOLERANCE times that share in the
#          reference arm. Compared by cross-multiplication, so that a reference with no row
#          above 0 holds only for an arm with none; an arm or a reference without an
#          assessable shuffled row fails.
#    Reported and not judged: the reference arm's own counts, the counts by number of
#    phenotypes (MULTI_SIZE_CLASSES) and by value, how many units were scored per case, and
#    why rows were not assessable.
MULTI_CHANCE_TOLERANCE = 1.5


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


def read_disease_annotations(path: Path) -> dict[tuple[str, str], set[str]]:
    """(disease, gene symbol) to the HPO terms of that gene in that disease, from the same
    file (its last column is disease_id)."""
    lines = Path(path).read_text(encoding="utf-8").split("\n")
    header = lines[0].split("\t")
    if header[:4] != ["ncbi_gene_id", "gene_symbol", "hpo_id", "hpo_name"] or "disease_id" not in header:
        raise SystemExit(f"{Path(path).name}: not a genes_to_phenotype.txt file with a disease_id column (column line {header})")
    at = header.index("disease_id")
    out: dict[tuple[str, str], set[str]] = {}
    for line in lines[1:]:
        cells = line.split("\t")
        if len(cells) > at and cells[1] and cells[2] and cells[at]:
            out.setdefault((cells[at], cells[1]), set()).add(cells[2])
    return out


class World:
    """The bundle, the annotations and what the parts need of them."""

    def __init__(self, refs_dir: Path, annotations: Path, cfg: dict):
        self.cfg = cfg
        self.refs_dir = Path(refs_dir)
        self.references = pem.References(self.refs_dir, cfg)
        self.by_term = read_annotations(annotations)
        self.by_disease = read_disease_annotations(annotations)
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

    def observable(self, term: str) -> bool:
        """A current term of the bundle's HPO file under 'Phenotypic abnormality': what a
        case can observe (no mode of inheritance, no onset, no obsolete term)."""
        return self.references.current(term) == term and term != PHENOTYPE_ROOT and PHENOTYPE_ROOT in self.ancestors(term)


# ----------------------------------------------------------- part A: table


def count_full_table(path: Path, cfg: dict) -> dict:
    """The counts of part A taken from the full table (the release asset), line by line: on
    q alone, as the paper counts, and by the direction of the coefficient. Written apart
    from the skill's reader on purpose."""
    opener = gzip.open if Path(path).suffix == ".gz" else open
    rows = significant = not_positive = links = 0
    tested, with_link, cell_types, with_negative = set(), set(), set(), set()
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        columns = handle.readline().rstrip("\n").split(",")
        if columns != cfg["link_columns"]:
            raise SystemExit(f"{Path(path).name}: the column line is not that of the HPO-to-cell-type table")
        hpo_at, ctd_at, cell_at, q_at, estimate_at = (columns.index(name) for name in ("hpo_id", "ctd", "CellType", cfg["link_q_column"], cfg["link_estimate_column"]))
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
                try:
                    estimate = float(cells[estimate_at])
                except ValueError:
                    continue
                if estimate > cfg["link_estimate_above"] and estimate != float("inf"):
                    links += 1
                elif estimate <= cfg["link_estimate_above"]:
                    not_positive += 1
                    with_negative.add(cells[hpo_at])
    return {"association_tests": rows, "significant_rows": significant, "phenotypes_tested": len(tested), "phenotypes_with_a_link": len(with_link), "cell_types": len(cell_types),
            "by_direction": {"significant_rows_not_positive": not_positive, "phenotypes_with_such_a_row": len(with_negative), "links": links}}


def find_rows(path: Path, cfg: dict, wanted: dict) -> list[dict]:
    """The rows of a table (the bundle's or the full one) with the given values, read
    without the skill's reader: q and estimate as written."""
    opener = gzip.open if Path(path).suffix == ".gz" else open
    found = []
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        columns = handle.readline().rstrip("\n").split(",")
        at = {name: columns.index(name) for name in (*wanted, cfg["link_q_column"], cfg["link_estimate_column"])}
        for line in handle:
            cells = line.rstrip("\n").split(",")
            if all(cells[at[name]] == value for name, value in wanted.items()):
                found.append({"q": cells[at[cfg["link_q_column"]]], "estimate": cells[at[cfg["link_estimate_column"]]]})
    return found


def part_table(world: World, full_table: Path | None) -> dict:
    entry = world.references.files["phenotype_celltype"]
    links = world.references.links
    cfg = world.cfg
    found = {
        "association_tests": entry.get("rows_in_source", links["n_rows"]),
        "significant_rows": links["n_significant"],
        "phenotypes_tested": len(world.references.tested),
        "phenotypes_with_a_link": links["n_significant_phenotypes"],
        "cell_types": links["n_significant_celltypes"],
    }
    by_direction = {"significant_rows_not_positive": links["n_not_positive"], "phenotypes_with_such_a_row": links["n_not_positive_phenotypes"], "links": links["n_links"]}
    link_rows = [row for rows in links["links"].values() for row in rows]
    mapped = {world.references.celltype_map.get((row["ctd"], rules.author_celltype(row["celltype"], cfg["celltype_prefixes"]))) is not None for row in link_rows}
    # the estimate of every link, read again from the quoted line
    estimate_at = cfg["link_columns"].index(cfg["link_estimate_column"])
    every_link_positive = all(float(row["line"].split(",")[estimate_at]) > cfg["link_estimate_above"] for row in link_rows)
    example_rows = find_rows(entry["abs"], cfg, DIRECTION_EXAMPLE)
    example_is_a_link = any(row["ctd"] == DIRECTION_EXAMPLE["ctd"] and row["celltype"] == DIRECTION_EXAMPLE["CellType"] for row in links["links"].get(DIRECTION_EXAMPLE["hpo_id"], []))
    example_ok = len(example_rows) == 1 and float(example_rows[0]["q"]) < cfg["link_q_max"] and float(example_rows[0]["estimate"]) < 0 and not example_is_a_link
    out = {"expected": PAPER, "found_in_bundle": found, "expected_by_direction": DIRECTION, "found_by_direction": by_direction,
           "phenotypes_with_a_link_by_the_skills_rule": len(links["links"]), "unusable_estimate": links["n_unusable_estimate"],
           "every_link_has_an_estimate_above_the_cut": every_link_positive, "review_example": {**DIRECTION_EXAMPLE, "rows_in_the_bundle_table": example_rows},
           "review_example_is_a_link": example_is_a_link,
           "every_cell_type_name_maps_to_a_cell_ontology_term": mapped == {True},
           "cell_types_with_a_link": len({(row["ctd"], row["celltype"]) for row in link_rows}),
           "distinct_cell_ontology_terms": len(world.references.cl_names), "unusable_q": links["n_unusable_q"]}
    ok = found == PAPER and mapped == {True} and by_direction == DIRECTION and every_link_positive and example_ok
    if full_table is not None:
        counted = count_full_table(full_table, cfg)
        out["found_in_full_table"] = {key: counted[key] for key in PAPER}
        out["found_by_direction_in_full_table"] = counted["by_direction"]
        out["full_table_sha256"] = cio.sha256_of(full_table)
        ok = ok and out["found_in_full_table"] == PAPER and counted["by_direction"] == DIRECTION and out["full_table_sha256"] == entry.get("source_sha256")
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


def write_terms(path: Path, terms: list[tuple[str, str, str]], world: World) -> Path:
    """hpo_terms.tsv for (case, HPO term, label) tuples, each observed in the proband. The
    terms come from no report, so they carry no quote."""
    schema = cio.load_schema("hpo-terms", pem.SCHEMA_DIR)
    release = world.references.files["hpo"]["release"].lstrip("v")
    lines = []
    for case, term, label in terms:
        line = {column: None for column in schema["x-columns"]}
        line.update(case_id=case, subject="proband", hpo_id=term, hpo_label=label, status="observed", hpo_release=release, producer_skill="pem-level2", producer_version=pem.VERSION)
        lines.append(line)
    problems = cio.validate_rows(lines, schema)
    if problems:
        raise SystemExit(f"level 2 wrote an invalid hpo_terms.tsv: {problems[0]}")
    cio.write_tsv(lines, schema, path)
    return path


def write_cases(folder: Path, cases: list[tuple[str, str, str, str]], world: World) -> tuple[Path, Path]:
    """candidates.tsv and hpo_terms.tsv for (case, gene symbol, HPO term, label) tuples."""
    candidates = write_candidates(folder / "candidates.tsv", [(case, symbol) for case, symbol, _, _ in cases], world)
    return candidates, write_terms(folder / "hpo_terms.tsv", [(case, term, label) for case, _, term, label in cases], world)


def _match(folder: Path, candidates: Path, terms: Path, world: World, slices: list[Path], retrieved: str) -> tuple[dict, list[dict]]:
    """Run the skill's own code on case files; returns its result and, per row, the table
    record with the row's ``assessable`` and ``basis`` and the cell-type route's own state
    and value."""
    result = pem.match_files(candidates, terms, None, slices, world.refs_dir, world.cfg, retrieved)
    cio.write_jsonl(result["rows"], folder / "evidence.jsonl")
    pem._write_table(result["records"], pem.MATCH_COLUMNS, folder / "expression_matches.tsv")
    pem._write_table(result["links"], pem.LINK_COLUMNS, folder / "phenotype_links.tsv")
    by_row = {row["evidence_id"]: row for row in result["rows"]}
    out = []
    for record in result["records"]:
        row = by_row[record["evidence_id"]]
        state = record["celltype_state"].split(":")[0]
        out.append({**record, "assessable": row["assessable"], "basis": row["basis"],
                    "cites_slice": any(str(source.get("contract", "")).startswith("atlas-slice/") for source in row["sources"]),
                    "celltype_assessable": state in CELL_STATES, "celltype_value": rules.value_of(state, pem.ROUTES["celltype"], world.cfg["values"])})
    return result, out


def score(folder: Path, cases: list[tuple[str, str, str, str]], world: World, slices: list[Path], retrieved: str) -> dict[str, dict]:
    """Cases of one gene and one phenotype: the scored record per case."""
    candidates, terms = write_cases(folder, cases, world)
    _, records = _match(folder, candidates, terms, world, slices, retrieved)
    out = {record["case_id"]: record for record in records}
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


def anatomy_coverage(world: World, max_climb: int | None = None) -> dict:
    """What the anatomy link gives for every phenotypic abnormality of the bundle's HPO
    file, at the run's ``anatomy_max_climb`` or at another one."""
    cfg = world.cfg if max_climb is None else {**world.cfg, "anatomy_max_climb": max_climb}
    hpo = world.references.hpo
    children: dict[str, list[str]] = {}
    for term, entry in hpo.items():
        for parent in entry["is_a"]:
            children.setdefault(parent, []).append(term)
    seen, stack = set(), [PHENOTYPE_ROOT]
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
        link = world.references.anatomy(term, cfg)
        key = link["status"] if link["status"] != "linked" else f"linked_level_{link['level']}"
        counts[key] = counts.get(key, 0) + 1
        if world.references.cell_links(term, world.cfg)[0] != "linked":
            lacking["linked" if link["status"] == "linked" else "other"] += 1
    linked = {int(key.rsplit("_", 1)[1]): n for key, n in counts.items() if key.startswith("linked_level_")}
    return {"anatomy_max_climb": cfg["anatomy_max_climb"], "phenotypic_abnormalities": sum(counts.values()), "linked": sum(linked.values()),
            "linked_within_four_levels": sum(n for level, n in linked.items() if level <= 4), "linked_only_above_four_levels": sum(n for level, n in linked.items() if level > 4),
            "anatomy_link": dict(sorted(counts.items())), "without_a_cell_type_link": lacking}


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


def fetch_blood(names: list[str], column: str, dataset: str, path: Path, endpoint: str) -> Path:
    """Ask the tissue service for the median of each gene in one tissue; save the answer."""
    records = []
    for start in range(0, len(names), 50):
        query = [("gencodeId", name) for name in names[start:start + 50]] + [("tissueSiteDetailId", column), ("datasetId", dataset), ("itemsPerPage", "250")]
        url = endpoint + "?" + urllib.parse.urlencode(query)
        with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": USER_AGENT}), timeout=120) as response:
            document = json.loads(response.read().decode("utf-8"))
        if document.get("paging_info", {}).get("totalNumberOfItems") != len(document["data"]):
            raise SystemExit("the tissue service answered with one page of a longer list")
        records += document["data"]
    path.write_text(json.dumps({"endpoint": endpoint, "datasetId": dataset, "tissueSiteDetailId": column, "fetched": datetime.date.today().isoformat(), "data": records}, indent=1) + "\n",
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
        response_path = fetch_blood(sorted(world.versioned[symbol] for symbol in drawn), column, f"gtex_{release}", out / "blood" / "gtex_api_medianGeneExpression.json",
                                    world.cfg["level2_blood_endpoint"])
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


# ------------------------------------------------ part E: many phenotypes


def usable_diseases(world: World, allowed: set[str] | None = None) -> dict[str, dict[str, list[str]]]:
    """Gene symbol to its usable diseases, each with its observable terms: a gene of the
    tissue table (and of ``allowed``, when given) with at least MULTI_MIN_TERMS such terms
    in one disease."""
    usable: dict[str, dict[str, list[str]]] = {}
    for (disease, gene), terms in world.by_disease.items():
        if gene not in world.ensembl or (allowed is not None and gene not in allowed):
            continue
        kept = sorted(term for term in terms if world.observable(term))
        if len(kept) >= MULTI_MIN_TERMS:
            usable.setdefault(gene, {})[disease] = kept
    return usable


def pool_of(symbol: str) -> str:
    """The pool a gene symbol belongs to, by the symbol alone (header, part E for 0.2.0)."""
    return "development" if hashlib.sha256(f"{MULTI_POOL_SALT}:{symbol}".encode("utf-8")).digest()[0] % 2 == 0 else "heldout"


def prior_true_genes(world: World) -> set[str]:
    """The disease genes of the part E1 cases of the 0.1.1 run: its cases, drawn again with
    its seed and no pool. Drawn once per World."""
    if getattr(world, "_prior_true_genes", None) is None:
        world._prior_true_genes = {case["gene"] for case in make_cases(world, random.Random(PRIOR_SEED), MULTI_CASES, MULTI_SHUFFLED)}
    return set(world._prior_true_genes)


def multi_pool(world: World, pool: str, left_out: set[str]) -> set[str]:
    """The usable genes of one pool, without those left out."""
    if pool not in MULTI_SEEDS:
        raise SystemExit(f"no pool {pool!r}: give one of {sorted(MULTI_SEEDS)}")
    return {symbol for symbol in world.ensembl if pool_of(symbol) == pool} - set(left_out)


def choose_slice_celltypes(focus_cases: dict[str, int], background_cases: dict[str, int], n_cases: int, cells: dict[str, int]) -> tuple[list[str], list[str]]:
    """The cell types of a part E slice (header, 'Slices of the cell-type arms'): (a) focus
    cell types in descending order of cases per cell, each one that still fits within
    MULTI_SLICE_FOCUS_CELLS; (b) the cell types named as background for at least
    MULTI_SLICE_BACKGROUND_SHARE of the cases. A cell type without cells in the release is
    left out of both. Ties are taken in identifier order."""
    focus, total = [], 0
    for cl in sorted((cl for cl, n in focus_cases.items() if n > 0 and cells.get(cl, 0) > 0), key=lambda cl: (-Fraction(focus_cases[cl], cells[cl]), cl)):
        if total + cells[cl] <= MULTI_SLICE_FOCUS_CELLS:
            focus.append(cl)
            total += cells[cl]
    needed = Fraction(str(MULTI_SLICE_BACKGROUND_SHARE)) * n_cases
    background = sorted(cl for cl, n in background_cases.items() if n > 0 and n >= needed and cells.get(cl, 0) > 0)
    return sorted(focus), background


def plan_multi_slice(world: World, out: Path, b2_plan: Path, estimate: Path, pool: str) -> Path:
    """The slice query of the cell-type arms of part E for one pool. The cell types are the
    same for both pools and come from the development cases alone (choose_slice_celltypes);
    the genes are MULTI_SLICE_GENES genes drawn from the pool's genes that have a usable
    disease, without the genes of the B2 pairs and the prior true genes."""
    plan = json.loads(Path(b2_plan).read_text(encoding="utf-8"))
    try:
        b2_genes = {pair["gene"] for pair in plan["pairs"]}
    except (KeyError, TypeError) as error:
        raise SystemExit(f"{Path(b2_plan).name} is not a slice plan written by --plan-slice: {error!r}") from error
    release, counts, limit = read_release_counts(estimate)
    prior = prior_true_genes(world)
    development = make_cases(world, random.Random(MULTI_SEEDS["development"]), MULTI_CASES, MULTI_SHUFFLED, allowed=multi_pool(world, "development", prior))
    focus_cases: dict[str, int] = {}
    background_cases: dict[str, int] = {}
    plans = []
    for case in development:
        links = {term["hpo_id"]: set(world.references.cell_links(term["hpo_id"], world.cfg)[1]) for term in case["terms"]}
        found = rules.query_plan(links, world.references.cl_names, max_focus_share=world.cfg["max_focus_share"], min_background=world.cfg["query_background_celltypes"])
        if found is None:
            continue
        plans.append(found)
        for cl in found["focus"]:
            focus_cases[cl] = focus_cases.get(cl, 0) + 1
        for cl in found["background"]:
            background_cases[cl] = background_cases.get(cl, 0) + 1
    focus, background = choose_slice_celltypes(focus_cases, background_cases, len(plans), counts)
    cell_types = sorted(set(focus) | set(background))
    if not cell_types:
        raise SystemExit("no cell type of the development cases' queries has cells in the release: nothing to plan")
    eligible = sorted(usable_diseases(world, multi_pool(world, pool, prior | b2_genes)))
    if not eligible:
        raise SystemExit(f"no gene of the {pool} pool has a usable disease: nothing to plan")
    genes = sorted(random.Random(MULTI_SEEDS[pool]).sample(eligible, min(MULTI_SLICE_GENES, len(eligible))))
    query = {"organism": world.cfg["query_organism"], "cell_types": [{"id": cl, "label": world.references.cl_names[cl]} for cl in cell_types], "tissues": [],
             "genes": sorted(world.ensembl[symbol] for symbol in genes), "primary_only": True}
    out.mkdir(parents=True, exist_ok=True)
    (out / "multi_slice_query.json").write_text(json.dumps(query, indent=2) + "\n", encoding="utf-8")
    held = set(cell_types)
    described = {cl: {"label": world.references.cl_names[cl], "primary_cells": counts.get(cl, 0), "development_cases_with_it_in_the_focus": focus_cases.get(cl, 0),
                      "development_cases_with_it_as_background": background_cases.get(cl, 0), "taken_as": [role for role, chosen in (("focus", focus), ("background", background)) if cl in chosen]}
                 for cl in sorted(set(focus_cases) | set(background_cases) | held)}
    (out / "multi_slice_plan.json").write_text(json.dumps({
        "pool": pool, "seed": MULTI_SEEDS[pool], "release": release.get("census_version"), "cell_types": cell_types, "focus_cell_types": focus, "background_cell_types": background,
        "expected_cells": sum(counts[cl] for cl in cell_types), "focus_cells": sum(counts[cl] for cl in focus), "focus_cells_limit": MULTI_SLICE_FOCUS_CELLS,
        "background_share": MULTI_SLICE_BACKGROUND_SHARE, "fetcher_limit_cells": limit,
        "development_cases": {"drawn": len(development), "with_a_query": len(plans), "whole_focus_in_the_slice": sum(1 for found in plans if set(found["focus"]) <= held),
                              "part_of_the_focus_in_the_slice": sum(1 for found in plans if set(found["focus"]) & held),
                              "at_least_min_background_of_the_query_in_the_slice": sum(1 for found in plans if len(set(found["background"]) & held) >= world.cfg["min_background"])},
        "cell_types_of_the_development_queries": described, "eligible_genes_of_the_pool": len(eligible), "genes": genes,
        "left_out": {"genes_of_the_b2_pairs": len(b2_genes), "prior_true_genes": len(prior)}}, indent=1) + "\n", encoding="utf-8")
    return out / "multi_slice_query.json"


def make_cases(world: World, rng: random.Random, n_cases: int, n_shuffled: int, allowed: set[str] | None = None) -> list[dict]:
    """Cases of part E (criteria at the top of this file): one per gene, with MULTI_MIN_TERMS
    to MULTI_MAX_TERMS phenotypes of one of its diseases and up to ``n_shuffled`` genes that
    are annotated to none of them. With ``allowed``, every gene is one of those symbols. The
    result depends on the seed and on what the annotation file holds, not on its line order."""
    usable = usable_diseases(world, allowed)
    eligible = sorted(usable)
    cases: list[dict] = []
    for gene in rng.sample(eligible, len(eligible)):
        if len(cases) == n_cases:
            break
        disease = rng.choice(sorted(usable[gene]))
        terms = usable[gene][disease]
        drawn = sorted(rng.sample(terms, rng.randint(MULTI_MIN_TERMS, min(MULTI_MAX_TERMS, len(terms)))))
        shuffled: list[str] = []
        for other in rng.sample(eligible, len(eligible)):
            if len(shuffled) == n_shuffled:
                break
            if other != gene and not any(world.related(other, term) for term in drawn):
                shuffled.append(other)
        if shuffled:
            cases.append({"case": f"M{len(cases):04d}", "gene": gene, "disease": disease,
                          "terms": [{"hpo_id": term, "label": world.references.hpo[term]["name"]} for term in drawn], "shuffled": sorted(shuffled)})
    return cases


def score_cases(folder: Path, cases: list[dict], world: World, slices: list[Path], retrieved: str) -> tuple[dict[tuple[str, str], dict], dict]:
    """Cases of several phenotypes and several genes: the scored record per (case, gene
    symbol), and the skill's result."""
    candidates = write_candidates(folder / "candidates.tsv", [(case["case"], symbol) for case in cases for symbol in (case["gene"], *case["shuffled"])], world)
    terms = write_terms(folder / "hpo_terms.tsv", [(case["case"], term["hpo_id"], term["label"]) for case in cases for term in case["terms"]], world)
    result, records = _match(folder, candidates, terms, world, slices, retrieved)
    out = {(record["case_id"], record["gene_symbol"]): record for record in records}
    if len(out) != sum(1 + len(case["shuffled"]) for case in cases):
        raise SystemExit(f"level 2: {sum(1 + len(case['shuffled']) for case in cases)} case genes written, {len(out)} scored")
    return out, result


def _size_class(n_terms: int) -> str:
    for low, high in MULTI_SIZE_CLASSES:
        if low <= n_terms <= high:
            return str(low) if low == high else f"{low}-{high}"
    return "other"


def one_phenotype_cases(cases: list[dict], seed: int) -> list[dict]:
    """Each case cut to one of its phenotypes, drawn by the seed and the case alone: the
    reference arm of criterion (iii). The disease gene and the shuffled genes stay."""
    return [{**case, "terms": [random.Random(f"{seed}:{case['case']}:{case['gene']}").choice(case["terms"])]} for case in cases]


def summarise_multi(cases: list[dict], scored: dict[tuple[str, str], dict], route: str, reference: dict | None = None) -> dict:
    """The criteria of part E (0.2.0) on scored cases. ``route`` 'row' reads the row's value
    and its ``assessable``; 'celltype' the cell-type route's own. A row that was not
    assessable is counted nowhere. ``reference`` is the summary of the same cases cut to one
    phenotype: with it criterion (iii) is judged, without it only (i) and (ii)."""
    flag, value = ("assessable", "value") if route == "row" else ("celltype_assessable", "celltype_value")
    plus = minus = equal = 0
    true_values, shuffled_values = [], []
    n_shuffled_rows = 0
    by_size: dict[str, dict] = {}
    for case in cases:
        true = scored[(case["case"], case["gene"])]
        others = [scored[(case["case"], symbol)] for symbol in case["shuffled"]]
        n_shuffled_rows += len(others)
        assessable = [row[value] for row in others if row[flag]]
        entry = by_size.setdefault(_size_class(len(case["terms"])), {"cases": 0, "true_assessable": 0, "true_above_zero": 0, "shuffled_assessable": 0, "shuffled_above_zero": 0})
        entry["cases"] += 1
        entry["shuffled_assessable"] += len(assessable)
        entry["shuffled_above_zero"] += sum(1 for v in assessable if v > 0)
        shuffled_values += assessable
        if not true[flag]:
            continue
        true_values.append(true[value])
        entry["true_assessable"] += 1
        entry["true_above_zero"] += true[value] > 0
        partner = others[0] if others else None      # one shuffled gene: the first of the case's sorted list
        if partner is not None and partner[flag]:
            plus += true[value] > partner[value]
            minus += true[value] < partner[value]
            equal += true[value] == partner[value]
    true_positive = [v for v in true_values if v > 0]
    shuffled_positive = [v for v in shuffled_values if v > 0]
    ratio = None
    if true_values and shuffled_values and shuffled_positive:
        ratio = (len(true_positive) / len(true_values)) / (len(shuffled_positive) / len(shuffled_values))
    claimed = SUPPORTING_ODDS ** (sum(true_positive) / len(true_positive)) if true_positive else None
    by_value = {}
    for level in sorted(set(true_positive) | set(shuffled_positive)):
        n_true, n_shuffled = sum(1 for v in true_values if v == level), sum(1 for v in shuffled_values if v == level)
        by_value[f"{level:g}"] = {"true_rows": n_true, "shuffled_rows": n_shuffled, "claimed_odds": SUPPORTING_ODDS ** level,
                                  "ratio": (n_true / len(true_values)) / (n_shuffled / len(shuffled_values)) if n_true and n_shuffled else None}
    p = sign_test(plus, minus)
    criteria = {"true_above_one_shuffled": plus > minus and p < PAIRS_ALPHA,
                "odds_at_least_claimed": bool(true_positive) and (ratio is None or ratio >= claimed)}
    chance = None
    if reference is not None:
        n, k, ref_n, ref_k = len(shuffled_values), len(shuffled_positive), reference["shuffled_assessable"], reference["shuffled_above_zero"]
        criteria["chance_near_one_phenotype"] = n > 0 and ref_n > 0 and k * ref_n <= Fraction(str(MULTI_CHANCE_TOLERANCE)) * ref_k * n
        chance = {"tolerance": MULTI_CHANCE_TOLERANCE, "share_shuffled_above_zero": k / n if n else None, "reference_shuffled_assessable": ref_n, "reference_shuffled_above_zero": ref_k,
                  "reference_share_shuffled_above_zero": ref_k / ref_n if ref_n else None, "ratio_to_the_reference": (k / n) / (ref_k / ref_n) if n and ref_n and ref_k else None}
    return {"compared": "row value" if route == "row" else "cell-type route alone",
            "cases": len(cases), "cases_compared": plus + minus + equal, "true_higher": plus, "shuffled_higher": minus, "equal": equal, "sign_test_p_cases": p,
            "true_assessable": len(true_values), "true_above_zero": len(true_positive), "shuffled_rows": n_shuffled_rows, "shuffled_assessable": len(shuffled_values),
            "shuffled_above_zero": len(shuffled_positive), "odds_ratio_of_a_value_above_zero": ratio, "claimed_odds": claimed, "supporting_odds": SUPPORTING_ODDS,
            "chance": chance, "by_value": by_value, "by_number_of_phenotypes": dict(sorted(by_size.items())), "criteria": criteria,
            "result": "PASS" if all(criteria.values()) else "FAIL"}


def _reference(summary: dict) -> dict:
    """What an arm reports of its one-phenotype reference: its counts, no verdict."""
    return {key: value for key, value in summary.items() if key not in ("result", "criteria", "chance", "by_number_of_phenotypes")}


def _spread(values: list) -> dict | None:
    return {"min": min(values), "median": statistics.median(values), "max": max(values)} if values else None


def _route_states(cases: list[dict], scored: dict, key: str, true: bool) -> dict:
    """How often each state of one route (with its reason) was written, for the disease genes
    or for the shuffled genes."""
    counts: dict[str, int] = {}
    for case in cases:
        for symbol in ([case["gene"]] if true else case["shuffled"]):
            state = scored[(case["case"], symbol)][key]
            counts[state] = counts.get(state, 0) + 1
    return dict(sorted(counts.items(), key=lambda item: (-item[1], item[0])))


def _scored_units(cases: list[dict], scored: dict, prefix: str) -> dict:
    """Per case, on the disease gene's row where the route was assessable: how many units
    were scored (the measured part of the focus), how many phenotypes point to each of
    them, of how many with a linked unit, how many units the gene was compared with, and
    how many measured units linked to a phenotype were set aside."""
    rows = [row for case in cases if (row := scored[(case["case"], case["gene"])])[f"{prefix}_state"].split(":")[0] in CELL_STATES]
    return {"rows": len(rows), "scored_units": _spread([row[f"{prefix}_n_linked"] for row in rows]), "phenotypes_linked_to_each": _spread([row[f"{prefix}_support"] for row in rows]),
            "phenotypes_with_a_linked_unit": _spread([row[f"{prefix}_n_phenotypes"] for row in rows]), "unlinked_units": _spread([row[f"{prefix}_n_unlinked"] for row in rows]),
            "units_set_aside": _spread([row[f"{prefix}_n_set_aside"] for row in rows])}


def read_release_counts(estimate: Path) -> tuple[dict, dict[str, int], int | None]:
    """The release's primary cells per cell type and the fetcher's size guard, from the
    result.json of an estimate without a fetch (layout: see plan_slice)."""
    try:
        document = json.loads(Path(estimate).read_text(encoding="utf-8"))
        release = document["data"]["release"]
        counts = {cl: int(entry["unique_cell_count"]) for cl, entry in release["cell_types"].items()}
    except (KeyError, TypeError, ValueError) as error:
        raise SystemExit(f"{Path(estimate).name} is not the result of an estimate (data.release.cell_types): {error!r}") from error
    limit = ((document.get("summary") or {}).get("estimate") or {}).get("limit_cells")
    return release, counts, limit


def own_query_sizes(cases: list[dict], result: dict, world: World, estimate: Path) -> dict:
    """How large the slice of each case's own atlas_query.json would be: the query is made by
    the skill's own function from the case's phenotype links, the cells are the release's
    primary cells of the cell types it names."""
    release, counts, limit = read_release_counts(estimate)
    cells, n_types, n_linked = [], [], []
    for case in cases:
        records = [record for record in result["links"] if record["case_id"] == case["case"]]
        query = pem.atlas_query([], records, world.references, world.cfg)
        if query is None:
            continue
        linked = {cl for record in records for cl in record["cell_types"]}
        cells.append(sum(counts.get(entry["id"], 0) for entry in query["cell_types"]))
        n_types.append(len(query["cell_types"]))
        n_linked.append(len(linked))

    return {"release": release.get("census_version"), "cases": len(cases), "cases_with_a_query": len(cells), "cell_types_named": _spread(n_types), "of_them_linked": _spread(n_linked),
            "primary_cells_in_the_release": _spread(cells), "limit_cells": limit, "cases_within_the_limit": None if limit is None else sum(1 for n in cells if n <= limit)}


def part_multi_anatomy(world: World, out: Path, pool: str, retrieved: str, estimate: Path | None) -> dict:
    """E1: the cases of one pool through the anatomy fallback, and the same cases cut to one
    phenotype as the reference of the chance rate."""
    seed = MULTI_SEEDS[pool]
    cases = make_cases(world, random.Random(seed), MULTI_CASES, MULTI_SHUFFLED, allowed=multi_pool(world, pool, prior_true_genes(world)))
    folder, one_folder = out / "multi_anatomy", out / "multi_anatomy_one"
    for path in (folder, one_folder):
        path.mkdir(parents=True, exist_ok=True)
    scored, result = score_cases(folder, cases, world, [], retrieved)
    one_cases = one_phenotype_cases(cases, seed)
    one_scored, _ = score_cases(one_folder, one_cases, world, [], retrieved)
    reference = summarise_multi(one_cases, one_scored, "row")
    summary = summarise_multi(cases, scored, "row", reference)
    linked = [len({tissue for record in result["links"] if record["case_id"] == case["case"] for tissue in record["tissues"]}) for case in cases]
    summary.update(route="anatomy fallback only (no slice)", pool=pool, seed=seed, phenotypes_per_case=_spread([len(c["terms"]) for c in cases]),
                   linked_tissues_per_case={**_spread(linked), "of": len(world.references.tissues)} if cases else None,
                   scored_tissues=_scored_units(cases, scored, "anatomy"),
                   outcomes_true=_case_outcomes(cases, scored, True), outcomes_shuffled=_case_outcomes(cases, scored, False),
                   anatomy_states_true=_route_states(cases, scored, "anatomy_state", True),
                   one_phenotype_reference={**_reference(reference), "outcomes_true": _case_outcomes(one_cases, one_scored, True),
                                            "anatomy_states_true": _route_states(one_cases, one_scored, "anatomy_state", True)})
    if estimate is not None:
        summary["own_query"] = own_query_sizes(cases, result, world, estimate)
    _write_cases(folder / "cases.json", cases, scored)
    _write_cases(one_folder / "cases.json", one_cases, one_scored)
    return summary


def _case_outcomes(cases: list[dict], scored: dict, true: bool) -> dict:
    counts: dict[str, int] = {}
    for case in cases:
        for symbol in ([case["gene"]] if true else case["shuffled"]):
            key = scored[(case["case"], symbol)]["outcome"]
            counts[key] = counts.get(key, 0) + 1
    return dict(sorted(counts.items()))


def _write_cases(path: Path, cases: list[dict], scored: dict) -> None:
    keys = ("value", "outcome", "celltype_state", "anatomy_state")
    path.write_text(json.dumps([{**case, "true": {key: scored[(case["case"], case["gene"])][key] for key in keys},
                                 "shuffled_rows": {symbol: {key: scored[(case["case"], symbol)][key] for key in keys} for symbol in case["shuffled"]}}
                                for case in cases], indent=1) + "\n", encoding="utf-8")


def own_query_types(terms: list[dict], universe: dict[str, str], world: World) -> list[str]:
    """What a slice (``universe``: its cell types) holds of the case's own atlas_query.json.
    The query is made as the skill makes it, over the cell types of the table: the cell
    types the most phenotypes are linked to, then the first others in identifier order that
    no phenotype is linked to, as many as ``pem_rules.query_plan`` asks for. Empty when the
    skill would write no query, or when the slice holds none of the scored cell types."""
    links = {term["hpo_id"]: set(world.references.cell_links(term["hpo_id"], world.cfg)[1]) for term in terms}
    plan = rules.query_plan(links, world.references.cl_names, max_focus_share=world.cfg["max_focus_share"], min_background=world.cfg["query_background_celltypes"])
    if plan is None or not set(plan["focus"]) & set(universe):
        return []
    return sorted(set(plan["focus"] + plan["background"]) & set(universe))


_SLICES: dict[Path, object] = {}


def subset_slice(manifest_path: Path, keep: set[str], out_dir: Path) -> Path:
    """Write the cells of the kept cell types of a slice as a slice of its own (atlas-slice
    manifest and .h5ad): what a fetch of fewer cell types of the same release holds."""
    import warnings

    import anndata as ad

    manifest_path = Path(manifest_path)
    manifest = cio.read_document(manifest_path)
    if manifest_path not in _SLICES:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            _SLICES[manifest_path] = ad.read_h5ad(manifest_path.parent / manifest["file"]["path"])
    data = _SLICES[manifest_path]
    if not keep:
        return manifest_path                    # nothing to write: the slice is read and kept in memory
    mask = data.obs[manifest["obs_columns"]["cell_type_id"]].astype(str).isin(keep).to_numpy()
    out_dir.mkdir(parents=True, exist_ok=True)
    target = out_dir / "atlas_slice.h5ad"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        data[mask].copy().write_h5ad(target)
    new = json.loads(json.dumps(manifest))
    new["file"] = {**manifest["file"], "path": target.name, "sha256": cio.sha256_of(target), "bytes": target.stat().st_size}
    new["n_cells"] = int(mask.sum())
    new["cell_counts"] = [entry for entry in manifest["cell_counts"] if entry["cell_type_id"] in keep]
    new["query"]["cell_types"] = [entry for entry in manifest["query"]["cell_types"] if entry["id"] in keep]
    if sum(entry["n_cells"] for entry in new["cell_counts"]) != new["n_cells"]:
        raise SystemExit(f"{manifest_path.name}: the cell counts of the manifest do not add up to the cells kept")
    (out_dir / "atlas_slice.json").write_text(json.dumps(new, indent=2) + "\n", encoding="utf-8")
    return out_dir / "atlas_slice.json"


_PARTS: dict = {}


def _score_part(item: tuple[tuple[str, ...], list[dict]]) -> tuple[dict, int]:
    """One part of the slice (the kept cell types) and the cases that share it: written,
    scored by the skill, and removed. Reads what score_own_queries left in _PARTS, so that a
    forked worker needs nothing sent to it but the item."""
    keep, group = item
    part_folder = _PARTS["folder"] / hashlib.sha256(";".join(keep).encode("utf-8")).hexdigest()[:12]
    subset = subset_slice(_PARTS["manifest_path"], set(keep), part_folder)
    scored, _ = score_cases(part_folder, group, _PARTS["world"], [part_folder], _PARTS["retrieved"])
    n_cells = json.loads(subset.read_text(encoding="utf-8"))["n_cells"]
    (part_folder / "atlas_slice.h5ad").unlink()
    return scored, n_cells


def score_own_queries(folder: Path, cases: list[dict], universe: dict[str, str], manifest_path: Path, world: World, retrieved: str,
                      workers: int = 1) -> tuple[list[dict], dict, dict]:
    """Score each case on the part of the slice its own query rule names. Cases that name the
    same cell types share one part: it is written once, scored and removed, and its manifest
    stays as the record of what was kept. Returns the cases that name a cell type, their
    scored records, and the sizes of the parts. ``workers`` spreads the parts over forked
    processes; the result does not depend on it."""
    folder.mkdir(parents=True, exist_ok=True)
    groups: dict[tuple[str, ...], list[dict]] = {}
    for case in cases:
        keep = own_query_types(case["terms"], universe, world)
        if keep:
            groups.setdefault(tuple(keep), []).append(case)
    items = sorted(groups.items())
    _PARTS.update(folder=folder, manifest_path=Path(manifest_path), world=world, retrieved=retrieved)
    if workers > 1 and len(items) > 1:
        subset_slice(manifest_path, set(), folder)          # read the slice once, before the workers are forked
        with multiprocessing.get_context("fork").Pool(min(workers, len(items))) as pool:
            done = pool.map(_score_part, items, chunksize=1)
    else:
        done = [_score_part(item) for item in items]
    own_cases, own_scored, sizes, kept_types = [], {}, [], []
    for (keep, group), (scored, n_cells) in zip(items, done):
        own_scored.update(scored)
        own_cases += group
        sizes += [n_cells] * len(group)
        kept_types += [len(keep)] * len(group)
    own_cases.sort(key=lambda case: case["case"])
    return own_cases, own_scored, {"cases_drawn": len(cases), "cases_without_a_scored_cell_type_in_the_slice": len(cases) - len(own_cases), "subsets": len(groups),
                                   "cell_types_per_case": _spread(kept_types), "cells_per_case": _spread(sizes)}


def part_multi_celltype(world: World, out: Path, pool: str, slices: list[Path], retrieved: str, workers: int = 1) -> tuple[dict, dict]:
    """E2 (the whole slice) and E3 (per case, the part of the slice its own query rule names)
    on the same cases, drawn from the genes the pool's slice holds; each with the same cases
    cut to one phenotype as the reference of the chance rate."""
    manifest_paths = pem.find_slices(slices)
    if len(manifest_paths) != 1:
        raise SystemExit("part E reads one slice")
    manifest = cio.read_document(manifest_paths[0])
    seed = MULTI_SEEDS[pool]
    in_slice = {world.symbol_of[gene] for gene in (manifest["query"]["genes"] or []) if gene in world.symbol_of}
    strangers = sorted(in_slice - multi_pool(world, pool, prior_true_genes(world)))
    if strangers:
        raise SystemExit(f"the slice of part E holds genes that are not of the {pool} pool or were disease genes of the 0.1.1 cases ({', '.join(strangers[:5])}): "
                         "fetch the slice from the query --plan-multi-slice writes for this pool")
    cases = make_cases(world, random.Random(seed), MULTI_CASES, MULTI_SHUFFLED, allowed=in_slice)
    one_cases = one_phenotype_cases(cases, seed)
    universe = {entry["cell_type_id"]: "" for entry in manifest["cell_counts"]}
    described = {"release": manifest["source"]["release"], "sha256": manifest["file"]["sha256"], "n_cells": manifest["n_cells"], "n_genes": manifest["n_genes"]}

    def arm(folder: Path, arm_cases: list[dict], scored: dict, reference: dict | None) -> dict:
        summary = summarise_multi(arm_cases, scored, "celltype", reference)
        rows = summarise_multi(arm_cases, scored, "row")
        summary.update(rows_with_both_routes={key: rows[key] for key in rows if key not in ("result", "criteria", "chance")},
                       scored_cell_types=_scored_units(arm_cases, scored, "celltype"),
                       outcomes_true=_case_outcomes(arm_cases, scored, True), outcomes_shuffled=_case_outcomes(arm_cases, scored, False),
                       celltype_states_true=_route_states(arm_cases, scored, "celltype_state", True))
        _write_cases(folder / "cases.json", arm_cases, scored)
        return summary

    folder, one_folder = out / "multi_celltype", out / "multi_celltype_one"
    for path in (folder, one_folder):
        path.mkdir(parents=True, exist_ok=True)
    scored, result = score_cases(folder, cases, world, slices, retrieved)
    one_scored, _ = score_cases(one_folder, one_cases, world, slices, retrieved)
    reference = arm(one_folder, one_cases, one_scored, None)
    whole = arm(folder, cases, scored, reference)
    linked_in_slice = [len({cl for record in result["links"] if record["case_id"] == case["case"] for cl in record["cell_types_in_slices"]}) for case in cases]
    whole.update(route="cell types of the whole slice; the criteria read the cell-type route alone", pool=pool, seed=seed, genes_of_the_slice_usable=len(in_slice),
                 cell_types_of_the_slice=len(universe), linked_cell_types_of_the_slice_per_case=_spread(linked_in_slice), slice=described,
                 one_phenotype_reference=_reference(reference))

    own_cases, own_scored, sizes = score_own_queries(out / "multi_own_query", cases, universe, manifest_paths[0], world, retrieved, workers)
    own_one_cases, own_one_scored, one_sizes = score_own_queries(out / "multi_own_query_one", one_cases, universe, manifest_paths[0], world, retrieved, workers)
    own_reference = arm(out / "multi_own_query_one", own_one_cases, own_one_scored, None)
    own = arm(out / "multi_own_query", own_cases, own_scored, own_reference)
    own.update(route=("reduced route: per case, what the slice holds of the case's own atlas_query.json (pem_rules.query_plan over the cell types of the table: the cell types the "
                      "most of its phenotypes are linked to and the first others in identifier order that none is linked to); not a slice fetched from the case's own query"),
               pool=pool, seed=seed, slice=described, **sizes, one_phenotype_reference={**_reference(own_reference), **one_sizes})
    return whole, own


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
    release, counts, _ = read_release_counts(estimate)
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


def _now() -> str:
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")


def provenance(argv: list[str], started: str) -> dict:
    """What ran: the command, the commit of the checkout this script lies in (None outside
    a git checkout), whether the skill folder had uncommitted changes, and the checksum of
    every code file of the skill, which holds whatever the commit says."""
    def git(*args: str) -> str | None:
        try:
            done = subprocess.run(["git", "-C", str(SKILL_DIR), *args], capture_output=True, text=True, timeout=60, check=False)
        except (OSError, subprocess.SubprocessError):
            return None
        return done.stdout.strip() if done.returncode == 0 else None

    commit = git("rev-parse", "HEAD")
    status = git("status", "--porcelain", "--", str(SKILL_DIR)) if commit else None
    code = sorted(SKILL_DIR.glob("*.py")) + [SKILL_DIR / "pem_defaults.json", Path(__file__).resolve()]
    return {"command": [str(Path("skills") / SKILL_DIR.name / "validation" / Path(__file__).name), *argv], "commit": commit,
            "skill_folder_clean": None if status is None else status == "",
            "code_sha256": {str(path.relative_to(SKILL_DIR).as_posix()): cio.sha256_of(path) for path in code}, "started": started, "finished": None}


def main(argv: list[str] | None = None) -> int:
    started = _now()
    argv = list(sys.argv[1:] if argv is None else argv)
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
    parser.add_argument("--release-counts", type=Path, default=None, metavar="ESTIMATE_RESULT_JSON",
                        help="part E: the result.json of the estimate over every cell type of the table; with it, part E1 reports the size of each case's own atlas query")
    parser.add_argument("--pool", choices=sorted(MULTI_SEEDS), default=None, help="part E: the pool its cases are drawn from (header, part E for 0.2.0)")
    parser.add_argument("--multi-slice", type=Path, action="append", default=None, help="parts E2 and E3: the atlas slice of the pool (fetched from multi_slice_query.json)")
    parser.add_argument("--plan-multi-slice", type=Path, default=None, metavar="SLICE_PLAN_JSON",
                        help="only write multi_slice_query.json and multi_slice_plan.json for --pool (needs --release-counts); the slice plan of part B2 names the genes to leave out")
    parser.add_argument("--workers", type=int, default=1, help="processes for the parts of the slice in E3; the result does not depend on it")
    parser.add_argument("--parts", default="table,pairs,fallback,blood,multi", help="comma-separated parts to run")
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
    if args.plan_multi_slice is not None:
        if args.pool is None or args.release_counts is None:
            parser.error("--plan-multi-slice needs --pool and --release-counts")
        print(plan_multi_slice(world, out, args.plan_multi_slice, args.release_counts, args.pool))
        return 0
    parts = [part.strip() for part in args.parts.split(",") if part.strip()]
    if "multi" in parts and args.pool is None:
        parser.error("part E draws its cases from a pool: give --pool, or leave 'multi' out of --parts")
    criteria = {"pairs_alpha": PAIRS_ALPHA, "phenotypes_per_celltype": PHENOTYPES_PER_CELLTYPE, "genes_per_phenotype": GENES_PER_PHENOTYPE, "min_genes": MIN_GENES, "max_genes": MAX_GENES,
                "slice_min_cells": SLICE_MIN_CELLS, "slice_max_cells": SLICE_MAX_CELLS, "slice_celltypes": SLICE_CELLTYPES, "fallback_phenotypes": FALLBACK_PHENOTYPES,
                "blood_genes": BLOOD_GENES, "blood_tolerance": BLOOD_TOLERANCE, "direction": DIRECTION, "direction_example": DIRECTION_EXAMPLE,
                "multi_min_terms": MULTI_MIN_TERMS, "multi_max_terms": MULTI_MAX_TERMS, "multi_size_classes": [list(pair) for pair in MULTI_SIZE_CLASSES], "multi_cases": MULTI_CASES,
                "multi_shuffled": MULTI_SHUFFLED, "supporting_odds": SUPPORTING_ODDS, "multi_chance_tolerance": MULTI_CHANCE_TOLERANCE, "multi_pool_salt": MULTI_POOL_SALT,
                "multi_seeds": MULTI_SEEDS, "multi_slice_genes": MULTI_SLICE_GENES, "multi_slice_focus_cells": MULTI_SLICE_FOCUS_CELLS,
                "multi_slice_background_share": MULTI_SLICE_BACKGROUND_SHARE}
    summary: dict = {"skill_version": pem.VERSION, "provenance": provenance(argv, started), "seed": args.seed, "pool": args.pool, "retrieved": retrieved, "versions": _versions(),
                     "criteria": criteria,
                     "bundle": {key: {"file": entry["path"], "release": entry["release"], "sha256": entry["sha256"]} for key, entry in world.references.files.items()},
                     "annotations_sha256": cio.sha256_of(args.annotations), "usable_genes": len(world.ensembl),
                     "defaults": {k: cfg[k] for k in sorted(cfg) if k not in ("link_columns", "reference_sources")}, "parts": {}}
    if "table" in parts:
        summary["parts"]["A_table"] = part_table(world, args.full_table)
    if "pairs" in parts:
        summary["parts"]["B1_pairs_anatomy"] = part_pairs_anatomy(world, out, random.Random(args.seed), retrieved)
        if args.slice:
            summary["parts"]["B2_pairs_celltype"] = part_pairs_celltype(world, out, args.slice_plan, args.slice, retrieved)
    if "fallback" in parts:
        summary["anatomy_coverage"] = anatomy_coverage(world)
        summary["anatomy_coverage_climb_50"] = anatomy_coverage(world, 50)
        summary["parts"]["C_fallback"] = part_fallback(world, out, random.Random(args.seed), retrieved)
    if "blood" in parts:
        summary["parts"]["D_blood"] = part_blood(world, out, random.Random(args.seed), args.blood_response, args.blood_api)
    if "multi" in parts:
        summary["parts"]["E1_multi_anatomy"] = part_multi_anatomy(world, out, args.pool, retrieved, args.release_counts)
        if args.multi_slice:
            summary["parts"]["E2_multi_celltype"], summary["parts"]["E3_multi_own_query"] = part_multi_celltype(world, out, args.pool, args.multi_slice, retrieved, args.workers)
    summary["provenance"]["finished"] = _now()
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
