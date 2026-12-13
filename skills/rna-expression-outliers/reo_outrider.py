"""Turn an OUTRIDER results(all = TRUE) table into expression rows of outliers.tsv (outliers/0.9).

The table is the one r/reo_export_outrider.R writes from the saved results: geneID, sampleID,
pValue, padjust, zScore, l2fc, rawcounts, meanRawcounts, normcounts, meanCorrected, theta,
aberrant, AberrantBySample, AberrantByGene, padj_rank and foldChange (the header of DROP's
OUTRIDER_results_all.Rds in the nf-core/drop 1.0.0 test-profile run on this machine,
6 December 2026).

Whether a row is called is decided here, from the skill's cut-offs, never from OUTRIDER's own
`aberrant` column (contracts/README.md, "Who decides what is called"). The rule is OUTRIDER's
aberrant(): padj at most the cut-off and, where a z-score cut-off above 0 is set, |zScore| at
least that cut-off.
"""

from __future__ import annotations

import csv
import gzip
import math
import re
from collections import Counter
from pathlib import Path

NA_TOKENS = {"", "NA", "NaN", "nan", "NULL", "Inf", "-Inf", "inf", "-inf"}
COLUMNS = (
    "case_id", "sample_id", "sample_role", "gene_mapped", "gene_id", "gene_symbol", "ensembl_gene_id", "other_gene_names", "outlier_type",
    "is_outlier", "padj_used", "padj_cutoff", "effect_cutoff", "genome_build", "contig", "start", "end", "strand", "variant_key", "effect_size",
    "effect_metric", "p_value", "padj", "p_value_gene", "padj_gene", "junction_counts", "junction_total_counts", "gene_split_reads", "raw_counts",
    "norm_counts", "ref_count", "alt_count", "tool", "tool_version",
)
# Contract columns a gene count matrix cannot fill: they belong to splicing (FRASER) and allelic
# (MAE) rows, or need gene coordinates the matrix does not carry.
NOT_FILLED = ("other_gene_names", "contig", "start", "end", "strand", "variant_key", "p_value_gene", "padj_gene", "junction_counts",
              "junction_total_counts", "gene_split_reads", "ref_count", "alt_count")
_ENSG = re.compile(r"^(ENSG[0-9]{11})(?:\.[0-9A-Za-z_]+)?$")
_SYMBOL = re.compile(r"^\S+$")
COLLISION = "identifier repeats another once the version is cut"


def num(text) -> float | None:
    """A finite number, or None for a missing or non-finite cell."""
    if text is None:
        return None
    if isinstance(text, (int, float)) and not isinstance(text, bool):
        value = float(text)
    else:
        text = str(text).strip()
        if text in NA_TOKENS:
            return None
        try:
            value = float(text)
        except ValueError:
            return None
    return value if math.isfinite(value) else None


def count(text) -> int | None:
    """A non-negative whole count, or None."""
    value = num(text)
    if value is None or value < 0 or value != int(value):
        return None
    return int(value)


def ensembl_id(text: str | None) -> str | None:
    """ENSG00000215458.8_5 -> ENSG00000215458; None when it is no Ensembl gene identifier."""
    if not text:
        return None
    match = _ENSG.match(str(text).strip())
    return match.group(1) if match else None


def is_called(padj, effect, padj_cutoff: float, effect_cutoff: float | None) -> bool:
    """The contract's rule: adjusted p-value at most its cut-off and, where an effect cut-off is
    applied, the absolute effect at least that cut-off. Missing or non-finite values never call."""
    padj, effect = num(padj), num(effect)
    if padj is None or padj > padj_cutoff:
        return False
    if effect_cutoff is None:
        return True
    return effect is not None and abs(effect) >= effect_cutoff


def call_cut(cfg: dict) -> dict:
    """The cut-offs rows are called with. A z-score cut-off of 0 excludes nothing and is recorded as none."""
    z = float(cfg["z_score_cutoff"])
    return {"padj_cutoff": float(cfg["padj_cutoff"]), "effect_cutoff": z if z > 0 else None, "effect_metric": cfg["effect_metric"]}


def read_table(path: Path) -> list[dict]:
    """A tab-separated table with a header line, gzip or plain."""
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def _symbol(text: str | None) -> str | None:
    text = (text or "").strip()
    return text if text and text not in NA_TOKENS and _SYMBOL.match(text) else None


def gene_keys(gene: str, id_type: str, symbols: dict | None) -> tuple[str | None, str | None]:
    """(Ensembl identifier without version, symbol) of one matrix gene."""
    if id_type == "symbol":
        return None, _symbol(gene)
    return ensembl_id(gene), _symbol((symbols or {}).get(gene))


def _matches(item: dict, ensembl: str | None, symbol: str | None) -> bool:
    return bool((item["ensembl"] and item["ensembl"] == ensembl) or (item["symbol"] and item["symbol"] == symbol))


def expression_rows(table: list[dict], roles: dict[str, str], cut: dict, tool: tuple[str, str], id_type: str, symbols: dict | None = None,
                    report: list[dict] | None = None) -> tuple[list[dict], Counter]:
    """One row per tested gene of each case sample, called or not, with what was skipped and why."""
    rows, skipped = [], Counter()
    metric = cut["effect_metric"]
    seen: set[tuple[str, str]] = set()
    lines = sorted((line for line in table if line.get("sampleID") in roles), key=lambda line: (line["sampleID"], line.get("geneID") or ""))
    for line in lines:
        sample, gene = line["sampleID"], (line.get("geneID") or "").strip()
        ensembl, symbol = gene_keys(gene, id_type, symbols)
        if report is not None and not any(_matches(item, ensembl, symbol) for item in report):
            continue
        padj = num(line.get("padjust"))
        if padj is None:
            skipped["padj missing"] += 1
            continue
        if ensembl is None and symbol is None:
            skipped["no gene identifier or name"] += 1
            continue
        key = (sample, ensembl or f"symbol:{symbol}")
        if key in seen:
            skipped[COLLISION] += 1
            continue
        seen.add(key)
        effect = num(line.get(metric))
        rows.append({
            "sample_id": sample, "sample_role": roles[sample], "gene_mapped": ensembl is not None, "gene_id": ensembl, "ensembl_gene_id": ensembl,
            "gene_symbol": symbol, "outlier_type": "expression", "padj_used": "padj", "padj_cutoff": cut["padj_cutoff"],
            "effect_cutoff": cut["effect_cutoff"], "is_outlier": is_called(padj, effect, cut["padj_cutoff"], cut["effect_cutoff"]),
            "effect_size": effect, "effect_metric": metric if effect is not None else None, "p_value": num(line.get("pValue")), "padj": padj,
            "raw_counts": count(line.get("rawcounts")), "norm_counts": num(line.get("normcounts")), "tool": tool[0], "tool_version": tool[1],
        })
    return rows, skipped


def complete_row(row: dict) -> dict:
    """Every contract column, in order; what this input does not fill is missing."""
    out = {name: row.get(name) for name in COLUMNS}
    if out["other_gene_names"] is None:
        out["other_gene_names"] = []
    return out


def contract_rows(rows: list[dict], case_id: str | None, genome_build: str) -> list[dict]:
    """Complete rows in a fixed order: sample, then gene identifier, then symbol."""
    done = [complete_row({**row, "case_id": case_id, "genome_build": genome_build}) for row in rows]
    return sorted(done, key=lambda r: (r["sample_id"], r["gene_id"] or "", r["gene_symbol"] or ""))


def untested(report: list[dict], matrix_genes, tested_genes, id_type: str, symbols: dict | None) -> list[dict]:
    """Genes of the list that have no row, and why: absent from the matrix, or removed by the filter."""
    in_matrix = [gene_keys(g, id_type, symbols) for g in matrix_genes]
    tested = [gene_keys(g, id_type, symbols) for g in tested_genes]
    has_symbols = id_type == "symbol" or bool(symbols)
    out = []
    for item in report:
        if any(_matches(item, e, s) for e, s in tested):
            continue
        if any(_matches(item, e, s) for e, s in in_matrix):
            reason = "did not pass the expression filter"
        elif id_type == "symbol" and not item["symbol"]:
            reason = "no gene symbol to match the matrix's symbols"
        elif id_type != "symbol" and not item["ensembl"] and not has_symbols:
            reason = "no Ensembl identifier to match the matrix's identifiers"
        else:
            reason = "not in the count matrix"
        out.append({"gene": item["label"], "reason": reason})
    return out
