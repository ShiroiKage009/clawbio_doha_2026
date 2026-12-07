"""Read the output of one Exomiser 15.1.0 run: the log, genes.tsv, variants.tsv and the JSON
lines file, and build the rows of base_scores.tsv (base-scores/1.0) and candidates.tsv
(candidates/1.0) from them.

Every column name, JSON key and log line read here was taken from real runs of Exomiser
15.1.0 with data release 2512 on its bundled Pfeiffer examples (contracts/README.md, 'What
the real Exomiser output showed'), and from Exomiser's docs/result_interpretation.rst.
"""

from __future__ import annotations

import gzip
import importlib.util
import json
import math
import re
import sys
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
SCHEMA_DIR = SKILL_DIR / "schemas"


def _load_sibling(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


cio = _load_sibling("exo_contract_io")


class ParseError(ValueError):
    """Exomiser output the skill cannot read as one consistent run; the message says why."""


# Columns this skill reads; a file without one of them is refused. The files hold more.
GENE_COLUMNS = ["#RANK", "ID", "GENE_SYMBOL", "ENTREZ_GENE_ID", "MOI", "P-VALUE", "EXOMISER_GENE_COMBINED_SCORE", "EXOMISER_GENE_PHENO_SCORE",
                "EXOMISER_GENE_VARIANT_SCORE", "HUMAN_PHENO_SCORE", "MOUSE_PHENO_SCORE", "FISH_PHENO_SCORE", "WALKER_SCORE", "PHIVE_ALL_SPECIES_SCORE", "OMIM_SCORE"]
VARIANT_COLUMNS = ["#RANK", "ID", "GENE_SYMBOL", "MOI", "CONTRIBUTING_VARIANT", "WHITELIST_VARIANT", "RS_ID", "GENOTYPE", "FUNCTIONAL_CLASS", "HGVS",
                   "EXOMISER_ACMG_CLASSIFICATION", "EXOMISER_ACMG_EVIDENCE", "CLINVAR_VARIATION_ID", "CLINVAR_PRIMARY_INTERPRETATION", "CLINVAR_STAR_RATING", "ALL_PATH"]

# geneScores[].modeOfInheritance in the JSON, and the short code of the MOI column.
MODE_CODES = {"AUTOSOMAL_DOMINANT": "AD", "AUTOSOMAL_RECESSIVE": "AR", "X_RECESSIVE": "XR", "X_DOMINANT": "XD", "MITOCHONDRIAL": "MT"}
SOURCES = ("human", "mouse", "fish", "ppi")
ORGANISMS = {"human": "HUMAN", "mouse": "MOUSE", "fish": "FISH"}
# genes.tsv column of each hiPHIVE source.
SOURCE_COLUMNS = {"human": "HUMAN_PHENO_SCORE", "mouse": "MOUSE_PHENO_SCORE", "fish": "FISH_PHENO_SCORE", "ppi": "WALKER_SCORE"}
# Score of a base row, its genes.tsv column.
SCORE_COLUMNS = {"combined_score": "EXOMISER_GENE_COMBINED_SCORE", "pheno_score": "EXOMISER_GENE_PHENO_SCORE", "variant_score": "EXOMISER_GENE_VARIANT_SCORE",
                 "p_value": "P-VALUE", "human_pheno_score": "HUMAN_PHENO_SCORE", "mouse_pheno_score": "MOUSE_PHENO_SCORE", "fish_pheno_score": "FISH_PHENO_SCORE",
                 "ppi_score": "WALKER_SCORE", "hiphive_score": "PHIVE_ALL_SPECIES_SCORE", "omim_score": "OMIM_SCORE"}
RELEASE_COLUMNS = ("hiphive_sources", "exomiser_version", "genome_build", "genome_data_release", "clinvar_data_release", "phenotype_data_release",
                   "clinvar_data_date", "phenotype_data_date", "phenotype_data_date_for_release", "phenotype_data_date_source")


# ------------------------------------------------------------------- the log

_LOG = {
    "version": re.compile(r"Starting Main v(\S+) using"),
    "config": re.compile(r"ExomiserConfigReporter\s+:\s+exomiser\.(hg19|hg38|phenotype)\.(data-version|clinvar-data-version):\s*(\S+)"),
    "assembly": re.compile(r"Running analysis using (hg19|hg38) assembly"),
    "proband": re.compile(r"Running analysis for proband (\S+) \(sample (\d+) in VCF\) from samples: \[([^\]]*)\]"),
    "hiphive": re.compile(r"Running Prioritiser: HiPhivePriority\{.*HiPhiveOptions\{(.*)\}"),
    "analysed": re.compile(r"Analysed sample \S+ with (\d+) genes containing (\d+) filtered variants"),
}


def parse_log(text: str) -> dict:
    """What the skill needs from the log Exomiser writes to standard output."""
    log = {"exomiser_version": None, "assembly": None, "genome_data_release": None, "clinvar_data_release": None, "phenotype_data_release": None,
           "proband": None, "proband_index": None, "n_samples": None, "samples": None, "inheritance_filter": False, "omim_prioritiser": False,
           "hiphive_flags": None, "analysed_genes": None, "analysed_variants": None, "finished": False}
    config: dict[tuple[str, str], str] = {}
    for line in text.splitlines():
        if (m := _LOG["version"].search(line)) and log["exomiser_version"] is None:
            log["exomiser_version"] = m[1]
        elif m := _LOG["config"].search(line):
            config[(m[1], m[2])] = m[3]
        elif m := _LOG["assembly"].search(line):
            log["assembly"] = m[1]
        elif m := _LOG["proband"].search(line):
            samples = [s.strip() for s in m[3].split(",") if s.strip()]
            log.update(proband=m[1], proband_index=int(m[2]), n_samples=len(samples), samples=samples)
        elif "Running GeneFilter: InheritanceFilter" in line:
            log["inheritance_filter"] = True
        elif "Running Prioritiser: OmimPrioritiser" in line:
            log["omim_prioritiser"] = True
        elif m := _LOG["hiphive"].search(line):
            flags = {}
            for source, name in (("human", "runHuman"), ("mouse", "runMouse"), ("fish", "runFish"), ("ppi", "runPpi")):
                f = re.search(rf"\b{name}=(true|false)\b", m[1])
                flags[source] = None if f is None else f[1] == "true"
            log["hiphive_flags"] = None if None in flags.values() else flags
        elif m := _LOG["analysed"].search(line):
            log["analysed_genes"], log["analysed_variants"] = int(m[1]), int(m[2])
        elif "Exomising finished" in line:
            log["finished"] = True
    assembly = log["assembly"]
    if assembly:
        log["genome_data_release"] = config.get((assembly, "data-version"))
        # Exomiser reports the ClinVar release separately; it defaults to the genome release.
        log["clinvar_data_release"] = config.get((assembly, "clinvar-data-version"), log["genome_data_release"])
    log["phenotype_data_release"] = config.get(("phenotype", "data-version"))
    return log


def hiphive_sources(flags: dict) -> list[str]:
    """The hiPHIVE sources a run used, in canonical order."""
    return [s for s in SOURCES if flags.get(s)]


# ------------------------------------------------------------- cell parsers


def unit_score(cell: str, column: str) -> float:
    """A score cell: a finite number from 0 to 1."""
    try:
        value = float(cell)
    except (TypeError, ValueError):
        raise ParseError(f"{column}: {cell!r} is not a number") from None
    if not math.isfinite(value) or not 0 <= value <= 1:
        raise ParseError(f"{column}: {cell!r} is not a number from 0 to 1")
    return value


def spliceai_score(all_path: str) -> float | None:
    """The SPLICE_AI entry of the ALL_PATH cell (KEY=value entries joined by commas), or None."""
    found = []
    for entry in (all_path or "").split(","):
        key, eq, value = entry.partition("=")
        if key.strip() == "SPLICE_AI":
            found.append(value.strip())
    if not found:
        return None
    if len(found) > 1:
        raise ParseError(f"ALL_PATH {all_path!r} holds SPLICE_AI {len(found)} times")
    return unit_score(found[0], "ALL_PATH SPLICE_AI")


# candidates/1.0 rs_id is a 'dbSNP identifier'; its pattern is read from the skill's schema copy.
DBSNP_ID = re.compile(cio.load_schema("candidates", SCHEMA_DIR)["properties"]["rs_id"]["pattern"])
_LETTERS_DIGITS = re.compile(r"([A-Za-z]+)[0-9]+")


def dbsnp_id(cell: str | None) -> str | None:
    """The RS_ID cell if it is a dbSNP identifier, else None. Exomiser 15.1.0 also writes dbVar
    accessions there (nsv3281164 in a real run of 2026-12-07); they are not dbSNP identifiers."""
    return cell if cell and DBSNP_ID.fullmatch(cell) else None


def non_dbsnp_rs_ids(rows: list[dict], dbvar_prefixes: list[str]) -> dict:
    """Count the variants.tsv rows whose RS_ID is neither empty nor a dbSNP identifier. A cell of
    letters then digits counts under its letters, any other shape under 'other'; a cell whose
    letters are in dbvar_prefixes is a dbVar accession."""
    by_prefix: dict[str, int] = {}
    n_dbvar = 0
    for row in rows:
        cell = row.get("RS_ID") or ""
        if not cell or dbsnp_id(cell):
            continue
        m = _LETTERS_DIGITS.fullmatch(cell)
        prefix = m[1] if m else "other"
        by_prefix[prefix] = by_prefix.get(prefix, 0) + 1
        n_dbvar += bool(m) and prefix in dbvar_prefixes
    n = sum(by_prefix.values())
    return {"n_rows": n, "n_dbvar": n_dbvar, "n_other": n - n_dbvar, "by_prefix": dict(sorted(by_prefix.items()))}


def split_hgvs(cell: str) -> tuple[str | None, str | None, str | None]:
    """The HGVS cell, GENE:TRANSCRIPT:c.:p., as (transcript, coding, protein); an empty part is None."""
    if not cell:
        return (None, None, None)
    parts = cell.split(":")
    if len(parts) != 4:
        raise ParseError(f"HGVS {cell!r} is not GENE:TRANSCRIPT:CODING:PROTEIN")
    return tuple(p or None for p in parts[1:])  # type: ignore[return-value]


def split_variant_id(identifier: str) -> tuple[str, str]:
    """The ID column of variants.tsv as (variant key, mode)."""
    try:
        return cio.split_exomiser_variant_id(identifier)
    except cio.ContractError as error:
        raise ParseError(str(error)) from None


def proband_genotype(genotype: str, index: int, n_samples: int) -> str:
    """The proband's part of the GENOTYPE cell (the samples' genotypes joined by ':' in VCF
    order); index is the 1-based 'sample N in VCF' of the log."""
    parts = (genotype or "").split(":")
    if len(parts) != n_samples or not 1 <= index <= n_samples:
        raise ParseError(f"GENOTYPE {genotype!r} has {len(parts)} parts; the log names {n_samples} samples and the proband at {index}")
    return parts[index - 1]


_PRIMARY = re.compile(r"^(?:[1-9]|1[0-9]|2[0-2]|X|Y|MT)$")


def vcf_allele_key(contig: str, pos: int, ref: str, alt: str, end: int | None) -> str | None:
    """The contract variant key of one VCF allele (contracts/README.md, 'Variant key'), or None
    for an allele that has none: a spanning deletion, a missing allele, a non-primary contig.
    Bases shared at the end and then at the start are trimmed while both alleles keep one."""
    c = contig[3:] if contig.startswith("chr") else contig
    c = "MT" if c == "M" else c
    if not _PRIMARY.match(c) or alt in ("*", ".", "") or not ref:
        return None
    ref, alt = ref.upper(), alt.upper()
    if alt.startswith("<") and alt.endswith(">"):
        if end is None:
            return None
        key = f"{c}-{pos}-{end}-{ref[0]}-{alt}"
    else:
        if not re.fullmatch(r"[ACGTN]+", ref) or not re.fullmatch(r"[ACGTN]+", alt) or ref == alt:
            return None
        while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
            ref, alt = ref[:-1], alt[:-1]
        while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
            ref, alt, pos = ref[1:], alt[1:], pos + 1
        key = f"{c}-{pos}-{ref}-{alt}"
    return key if not cio.variant_key_problems(key) else None


# ------------------------------------------------------------------- files


def read_exomiser_tsv(path: Path, columns: list[str]) -> list[dict]:
    """genes.tsv or variants.tsv as a list of {column: cell}; refuses a file without the columns."""
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    if not lines:
        raise ParseError(f"{Path(path).name} is empty")
    header = lines[0].split("\t")
    missing = [c for c in columns if c not in header]
    if missing:
        raise ParseError(f"{Path(path).name} has no column {', '.join(missing)}")
    rows = []
    for number, line in enumerate(lines[1:], start=2):
        if not line.strip():
            continue
        cells = line.split("\t")
        if len(cells) != len(header):
            raise ParseError(f"{Path(path).name} line {number}: {len(cells)} cells for {len(header)} columns")
        rows.append(dict(zip(header, cells)))
    return rows


def read_gene_json(path: Path) -> dict[str, dict]:
    """The JSON lines file, one gene per line, keyed by geneSymbol."""
    genes: dict[str, dict] = {}
    text = Path(path).read_text(encoding="utf-8")
    for number, line in enumerate(text.splitlines(), start=1):
        if not line.strip():
            continue
        try:
            gene = json.loads(line)
        except json.JSONDecodeError as error:
            raise ParseError(f"{Path(path).name} line {number}: {error}") from None
        symbol = gene.get("geneSymbol")
        if not symbol:
            raise ParseError(f"{Path(path).name} line {number}: no geneSymbol")
        if symbol in genes:
            raise ParseError(f"{Path(path).name}: gene {symbol} appears twice")
        genes[symbol] = gene
    return genes


def tsv_gene_scores(row: dict) -> dict:
    """One genes.tsv row with its scores as numbers (four decimals, as printed)."""
    entrez = row["ENTREZ_GENE_ID"].strip()
    out = {"rank": int(row["#RANK"]), "gene_symbol": row["GENE_SYMBOL"], "moi": row["MOI"],
           "entrez_gene_id": None if entrez in ("", "-1") else entrez}
    for name, column in SCORE_COLUMNS.items():
        out[name] = unit_score(row[column], column)
    return out


def parse_variant_row(row: dict, proband_index: int, n_samples: int) -> dict:
    """One variants.tsv row as the fields the contract files carry."""
    key, moi = split_variant_id(row["ID"])
    if moi != row["MOI"]:
        raise ParseError(f"variants.tsv {row['ID']}: the ID says {moi}, the MOI column {row['MOI']}")
    transcript, hgvs_c, hgvs_p = split_hgvs(row["HGVS"])
    evidence = [e for e in row["EXOMISER_ACMG_EVIDENCE"].split(",") if e]
    star = row["CLINVAR_STAR_RATING"].strip()
    return {
        "rank": int(row["#RANK"]), "gene_symbol": row["GENE_SYMBOL"], "variant_key": key, "moi": moi,
        "contributing": row["CONTRIBUTING_VARIANT"] == "1", "whitelist": row["WHITELIST_VARIANT"] == "1",
        "proband_genotype": proband_genotype(row["GENOTYPE"], proband_index, n_samples),
        "consequence": row["FUNCTIONAL_CLASS"] or None, "transcript_id": transcript, "hgvs_c": hgvs_c, "hgvs_p": hgvs_p,
        "rs_id": dbsnp_id(row["RS_ID"]),
        "acmg_classification": row["EXOMISER_ACMG_CLASSIFICATION"] or None, "acmg_evidence": evidence,
        "clinvar_variation_id": row["CLINVAR_VARIATION_ID"] or None,
        "clinvar_interpretation": row["CLINVAR_PRIMARY_INTERPRETATION"] or None,
        "clinvar_star_rating": int(star) if star else None,
        "spliceai_score": spliceai_score(row["ALL_PATH"]),
    }


# ------------------------------------------------------------ JSON scores


def _json_scores(gene: dict, moi: str) -> dict:
    """The unrounded scores of one gene and mode from the JSON. Exomiser leaves out a key whose
    value is zero, so an absent key reads as 0."""
    full = {code: name for name, code in MODE_CODES.items()}[moi]
    entry = next((s for s in gene.get("geneScores", []) if s.get("modeOfInheritance") == full), None)
    if entry is None:
        raise ParseError(f"{gene['geneSymbol']} {moi}: no geneScores entry for {full} in the JSON")
    results = gene.get("priorityResults", {})
    hiphive = results.get("HIPHIVE_PRIORITY", {})
    best = {source: 0.0 for source in ORGANISMS}
    for ev in hiphive.get("phenotypeEvidence", []) or []:
        organism = (ev.get("model") or {}).get("organism")
        for source, name in ORGANISMS.items():
            if organism == name:
                best[source] = max(best[source], float(ev.get("score", 0.0)))
    # genes.tsv OMIM_SCORE is the score of the row's mode (scoresByMode), not OMIM_PRIORITY.score:
    # the real Pfeiffer run gives DNAH8_AD 0.5 with score 1.0 and scoresByMode AUTOSOMAL_DOMINANT 0.5.
    omim = results.get("OMIM_PRIORITY", {})
    by_mode = omim.get("scoresByMode") or {}
    omim_score = float(by_mode[full]) if full in by_mode else float(omim.get("score", 0.0))
    return {
        "combined_score": float(entry.get("combinedScore", 0.0)), "pheno_score": float(entry.get("phenotypeScore", 0.0)),
        "variant_score": float(entry.get("variantScore", 0.0)), "p_value": float(entry.get("pValue", 0.0)),
        "human_pheno_score": best["human"], "mouse_pheno_score": best["mouse"], "fish_pheno_score": best["fish"],
        "ppi_score": float(hiphive.get("ppiScore", 0.0)), "hiphive_score": float(hiphive.get("score", 0.0)),
        "omim_score": omim_score,
    }


def unrun_source_problems(genes: list[dict], gene_json: dict[str, dict], sources: list[str]) -> list[str]:
    """Scores for hiPHIVE sources the log says were not run. A run leaves them at 0; a score
    means the output files and the log are not of one run."""
    problems = []
    unrun = [s for s in SOURCES if s not in sources]
    for symbol, gene in gene_json.items():
        hiphive = gene.get("priorityResults", {}).get("HIPHIVE_PRIORITY", {})
        for source in unrun:
            if source == "ppi":
                values = [float(hiphive.get("ppiScore", 0.0))]
            else:
                values = [float(ev.get("score", 0.0)) for ev in hiphive.get("phenotypeEvidence", []) or [] if (ev.get("model") or {}).get("organism") == ORGANISMS[source]]
            if any(v > 0 for v in values):
                problems.append(f"{symbol}: a {source} score of {max(values)} in the JSON, but the log says the {source} source was not run")
    for row in genes:
        for source in unrun:
            value = unit_score(row[SOURCE_COLUMNS[source]], SOURCE_COLUMNS[source])
            if value > 0:
                problems.append(f"{row['GENE_SYMBOL']} {row['MOI']}: {SOURCE_COLUMNS[source]} {row[SOURCE_COLUMNS[source]]} in genes.tsv, but the log says the {source} source was not run")
    return problems


def _gene_ids(gene: dict | None) -> tuple[str | None, str | None]:
    if gene is None:
        return None, None
    ident = gene.get("geneIdentifier") or {}
    ensembl = ident.get("ensemblId") or None
    return ident.get("hgncId") or ensembl, ensembl


def _diseases(gene: dict | None) -> tuple[list[str], list[str]]:
    ids, types = [], []
    for d in ((gene or {}).get("priorityResults", {}).get("OMIM_PRIORITY", {}).get("associatedDiseases") or []):
        if d.get("diseaseId") and d["diseaseId"] not in ids:
            ids.append(d["diseaseId"])
            types.append(d.get("diseaseType"))
    return ids, types


def build_base_rows(genes: list[dict], variants: list[dict], gene_json: dict[str, dict], log: dict, *, case_id: str | None, release: dict,
                    tolerance: float, genmod: dict[str, float] | None = None) -> tuple[list[dict], dict, list[str]]:
    """One base-scores row per genes.tsv row, in Exomiser's rank order (ties as Exomiser wrote
    them). Scores come unrounded from the JSON and must agree with genes.tsv within tolerance;
    an ANY row, which the JSON does not hold, keeps the four decimals of genes.tsv.

    Returns the rows, the contributing variants of each (gene_symbol, moi), and warnings."""
    warnings: list[str] = []
    index, n = log.get("proband_index") or 1, log.get("n_samples") or 1
    by_gene: dict[tuple[int, str, str], list[dict]] = {}
    gene_keys = {(int(g["#RANK"]), g["GENE_SYMBOL"], g["MOI"]) for g in genes}
    for row in variants:
        v = parse_variant_row(row, index, n)
        k = (v["rank"], v["gene_symbol"], v["moi"])
        if k not in gene_keys:
            raise ParseError(f"variants.tsv {row['ID']} ({v['gene_symbol']} {v['moi']}, rank {v['rank']}) matches no genes.tsv row")
        by_gene.setdefault(k, []).append(v)
    rows, details = [], {}
    for g in sorted(genes, key=lambda r: int(r["#RANK"])):
        t = tsv_gene_scores(g)
        symbol, moi = t["gene_symbol"], t["moi"]
        gene = gene_json.get(symbol)
        if moi == "ANY":
            scores = {name: t[name] for name in SCORE_COLUMNS}
            warnings.append(f"{symbol}: mode ANY (no inheritance mode applied); its scores are the four decimals of genes.tsv, as the JSON holds no ANY entry")
        else:
            if gene is None:
                raise ParseError(f"{symbol}: in genes.tsv but not in the JSON; the files are not of one run")
            scores = _json_scores(gene, moi)
            for name, value in scores.items():
                if abs(value - t[name]) > tolerance:
                    raise ParseError(f"{symbol} {moi}: {SCORE_COLUMNS[name]} is {t[name]} in genes.tsv and {value} in the JSON; the files are not of one run")
        gene_id, ensembl = _gene_ids(gene)
        if gene_id is None:
            warnings.append(f"{symbol} {moi}: no HGNC or Ensembl identifier in the JSON; the row has no gene_id")
        ids, types = _diseases(gene)
        contributing = [v for v in by_gene.get((t["rank"], symbol, moi), []) if v["contributing"]]
        for v in contributing:
            for field in ("acmg_classification", "clinvar_interpretation", "clinvar_star_rating"):
                if v[field] is None:
                    raise ParseError(f"variants.tsv {v['variant_key']}_{moi}: {field} is empty")
        details[(symbol, moi)] = contributing
        row = {
            "case_id": case_id, "rank": t["rank"], "gene_id": gene_id, "gene_symbol": symbol, "ensembl_gene_id": ensembl,
            "entrez_gene_id": t["entrez_gene_id"], "moi": moi, **scores,
            "disease_lookup": bool(log.get("omim_prioritiser")), "disease_ids": ids, "disease_types": types,
            "variant_keys": [v["variant_key"] for v in contributing],
            "acmg_classification": [v["acmg_classification"] for v in contributing],
            "acmg_evidence": [v["acmg_evidence"] for v in contributing],
            "clinvar_whitelist": [v["whitelist"] for v in contributing],
            "clinvar_variation_id": [v["clinvar_variation_id"] for v in contributing],
            "clinvar_interpretation": [v["clinvar_interpretation"] for v in contributing],
            "clinvar_star_rating": [v["clinvar_star_rating"] for v in contributing],
            "genmod_rank_score": [(genmod or {}).get(v["variant_key"]) for v in contributing],
            **{name: release.get(name) for name in RELEASE_COLUMNS},
        }
        rows.append(row)
    return rows, details, warnings


# ------------------------------------------------------------ candidates


def _gene_key(row: dict) -> str:
    return row["gene_id"] or f"symbol:{row['gene_symbol']}"


def shortlist(rows: list[dict], n: int) -> set[str]:
    """The genes holding the first n distinct gene places of the ranking (a gene's place is its
    best-ranked mode); genes tied with the n-th are all kept. Genes without a gene_id are
    named 'symbol:<symbol>'."""
    best: dict[str, int] = {}
    for row in rows:
        key = _gene_key(row)
        best[key] = min(best.get(key, row["rank"]), row["rank"])
    ordered = sorted(best.items(), key=lambda kv: (kv[1], kv[0]))
    if n <= 0 or not ordered:
        return set()
    if len(ordered) <= n:
        return set(best)
    cut = ordered[n - 1][1]
    return {key for key, rank in ordered if rank <= cut}


def candidate_rows(rows: list[dict], details: dict, genes: set[str], spliceai_source: str) -> tuple[list[dict], list[str]]:
    """Every mode and contributing variant of the shortlisted genes; a mode without a
    contributing variant gives one gene-only row. No score and no rank."""
    out, warnings = [], []
    for row in rows:
        if _gene_key(row) not in genes:
            continue
        if row["gene_id"] is None:
            warnings.append(f"{row['gene_symbol']} {row['moi']}: shortlisted but without a gene_id, so it cannot enter candidates.tsv")
            continue
        base = {"case_id": row["case_id"], "gene_id": row["gene_id"], "gene_symbol": row["gene_symbol"], "ensembl_gene_id": row["ensembl_gene_id"],
                "moi": row["moi"], "genome_build": row["genome_build"]}
        variants = details.get((row["gene_symbol"], row["moi"]), [])
        if not variants:
            out.append({**base, "variant_key": None, "proband_genotype": None, "consequence": None, "transcript_id": None, "hgvs_c": None,
                        "hgvs_p": None, "rs_id": None, "spliceai_score": None, "spliceai_source": None})
        for v in variants:
            out.append({**base, "variant_key": v["variant_key"], "proband_genotype": v["proband_genotype"], "consequence": v["consequence"],
                        "transcript_id": v["transcript_id"], "hgvs_c": v["hgvs_c"], "hgvs_p": v["hgvs_p"], "rs_id": v["rs_id"],
                        "spliceai_score": v["spliceai_score"], "spliceai_source": spliceai_source if v["spliceai_score"] is not None else None})
    return out, warnings


# ------------------------------------------------------------ GENMOD


def genmod_scores(vcf: Path, family_id: str) -> dict[str, float]:
    """The family's GENMOD RankScore of every allele of a VCF whose header declares the INFO
    tag RankScore; an empty dict for a VCF without it."""
    opener = gzip.open if str(vcf).endswith((".gz", ".bgz")) else open
    scores: dict[str, float] = {}
    with opener(vcf, "rt", encoding="utf-8") as handle:
        declared = False
        for line in handle:
            if line.startswith("##"):
                if line.startswith("##INFO=<ID=RankScore,"):
                    declared = True
                continue
            if line.startswith("#"):
                if not declared:
                    return {}
                continue
            cells = line.rstrip("\n").split("\t", 8)
            if len(cells) < 8:
                continue
            info = dict(item.partition("=")[::2] for item in cells[7].split(";"))
            try:
                score = cio.genmod_rank_score(info.get("RankScore"), family_id)
            except cio.ContractError as error:
                raise ParseError(f"{Path(vcf).name} {cells[0]}:{cells[1]}: {error}") from None
            if score is None:
                continue
            end = int(info["END"]) if info.get("END", "").isdigit() else None
            for alt in cells[4].split(","):
                key = vcf_allele_key(cells[0], int(cells[1]), cells[3], alt, end)
                if key:
                    scores[key] = score
    return scores
