"""Read and check the inputs of rna-expression-outliers: a gene count matrix, its sample metadata,
an optional list of genes to report, and the cohort-size gate.

The count matrix has genes as rows and samples as columns, raw integer read counts, tab or comma
separated, gzip allowed. Two layouts are read:

* a plain table: the first column holds the gene identifiers, every other column is a sample;
* GCT 1.2, the layout GTEx publishes its gene read counts in (gene_reads_v10_whole_blood.gct.gz,
  read 2026-12-06): a '#1.2' line, a dimensions line, then Name, Description and the samples.
  Description holds the gene symbol.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import math
import re
from dataclasses import dataclass, field
from pathlib import Path

SAMPLE_ID = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")  # outliers/0.9 $defs.sample_id
_ENSG_VERSIONED = re.compile(r"^ENSG[0-9]{11}\.[0-9A-Za-z_]+$")
_ENSG = re.compile(r"^ENSG[0-9]{11}$")
_ENSG_ANY = re.compile(r"^(ENSG[0-9]{11})(?:\.[0-9A-Za-z_]+)?$")
_GENE_COLUMNS = ("ensembl_gene_id", "gene_id", "gene_symbol")
# The annotation columns featureCounts 2.0.6 writes after Geneid (seen in a run on this machine,
# quay.io/biocontainers/subread:2.0.6--he4a0461_2, 2026-12-06); the sample columns follow them.
FEATURECOUNTS_ANNOTATION = ("Chr", "Start", "End", "Strand", "Length")


class InputError(ValueError):
    """The inputs cannot be used as given; the message says which cell or sample."""


@dataclass(frozen=True)
class CountMatrix:
    genes: tuple[str, ...]
    samples: tuple[str, ...]
    counts: tuple[tuple[int, ...], ...]
    symbols: dict[str, str] = field(default_factory=dict)
    layout: str = "table"


def _open_text(path: Path) -> io.TextIOBase:
    path = Path(path)
    with open(path, "rb") as probe:
        gz = probe.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt", encoding="utf-8", newline="") if gz else open(path, "r", encoding="utf-8", newline="")


def _delimiter(line: str) -> str:
    return "\t" if line.count("\t") >= line.count(",") and "\t" in line else ","


def _count(text: str, gene: str, sample: str) -> int:
    cell = text.strip()
    try:
        value = float(cell)
    except ValueError:
        raise InputError(f"gene {gene}, sample {sample}: {cell!r} is not a count") from None
    if not math.isfinite(value):
        raise InputError(f"gene {gene}, sample {sample}: {cell!r} is not a count")
    if value < 0:
        raise InputError(f"gene {gene}, sample {sample}: {cell!r} is negative; raw counts are never below 0")
    if value != int(value):
        raise InputError(f"gene {gene}, sample {sample}: {cell!r} is not a whole count; give raw read counts, not expected counts, TPM or normalised values")
    return int(value)


def _check_unique(names: list[str], what: str) -> None:
    seen: set[str] = set()
    for name in names:
        if name in seen:
            raise InputError(f"{what} {name!r} appears twice")
        seen.add(name)


def read_counts(path: Path) -> CountMatrix:
    """The count matrix, checked: whole non-negative counts, unique genes and samples, no ragged row."""
    with _open_text(path) as handle:
        lines = handle.read().splitlines()
    layout = "table"
    if lines and lines[0].strip() == "#1.2":
        layout, lines = "gct", lines[2:]
    else:
        lines = [line for line in lines if not line.startswith("#")]
    lines = [line for line in lines if line.strip()]
    if not lines:
        raise InputError(f"{Path(path).name}: the file is empty")
    sep = _delimiter(lines[0])
    rows = list(csv.reader(lines, delimiter=sep))
    header = [cell.strip() for cell in rows[0]]
    first_sample = 2 if layout == "gct" else 1
    if layout == "table" and tuple(header[1:6]) == FEATURECOUNTS_ANNOTATION:
        layout, first_sample = "featurecounts", 6
    samples = header[first_sample:]
    if not samples:
        raise InputError(f"{Path(path).name}: no sample columns after the gene column")
    for sample in samples:
        if not SAMPLE_ID.match(sample):
            raise InputError(f"sample column {sample!r} is not an identifier (letters, digits, '_', '.', '-'; starting with a letter or digit)")
    _check_unique(samples, "sample")
    genes, symbols, counts = [], {}, []
    for number, row in enumerate(rows[1:], start=2):
        if len(row) != len(header):
            raise InputError(f"line {number}: {len(row)} cells where the header has {len(header)}")
        gene = row[0].strip()
        if not gene:
            raise InputError(f"line {number}: no gene identifier")
        genes.append(gene)
        if layout == "gct" and row[1].strip():
            symbols[gene] = row[1].strip()
        counts.append(tuple(_count(cell, gene, sample) for cell, sample in zip(row[first_sample:], samples)))
    if not genes:
        raise InputError(f"{Path(path).name}: no gene rows")
    _check_unique(genes, "gene")
    return CountMatrix(tuple(genes), tuple(samples), tuple(counts), symbols, layout)


def gene_id_type(genes) -> str:
    """ensembl_versioned, ensembl or symbol; a matrix mixing Ensembl identifiers and symbols is refused."""
    genes = list(genes)
    ensembl = [g for g in genes if _ENSG_ANY.match(g)]
    if not ensembl:
        return "symbol"
    if len(ensembl) != len(genes):
        other = next(g for g in genes if not _ENSG_ANY.match(g))
        raise InputError(f"the gene column mixes Ensembl identifiers and other names (for example {other!r}); give one identifier type")
    return "ensembl_versioned" if any(_ENSG_VERSIONED.match(g) for g in genes) else "ensembl"


def read_metadata(path: Path) -> list[dict]:
    """One row per sample, with a sample_id column; other columns are kept as text."""
    with _open_text(path) as handle:
        lines = [line for line in handle.read().splitlines() if line.strip() and not line.startswith("#")]
    if not lines:
        raise InputError(f"{Path(path).name}: the metadata file is empty")
    reader = csv.DictReader(lines, delimiter=_delimiter(lines[0]))
    if "sample_id" not in (reader.fieldnames or []):
        raise InputError(f"{Path(path).name}: no sample_id column (found: {', '.join(reader.fieldnames or [])})")
    rows = [{k.strip(): (v or "").strip() for k, v in row.items() if k} for row in reader]
    _check_unique([r["sample_id"] for r in rows], "metadata sample_id")
    return rows


def check_samples(matrix: CountMatrix, metadata: list[dict]) -> None:
    """The matrix columns and the metadata rows name the same samples."""
    in_matrix, in_meta = set(matrix.samples), {r["sample_id"] for r in metadata}
    only_matrix, only_meta = sorted(in_matrix - in_meta), sorted(in_meta - in_matrix)
    if only_matrix or only_meta:
        parts = []
        if only_matrix:
            parts.append(f"in the count matrix but not the metadata: {', '.join(only_matrix[:10])}{' ...' if len(only_matrix) > 10 else ''}")
        if only_meta:
            parts.append(f"in the metadata but not the count matrix: {', '.join(only_meta[:10])}{' ...' if len(only_meta) > 10 else ''}")
        raise InputError("the count matrix and the metadata must hold the same samples; " + "; ".join(parts))


def canonical(matrix: CountMatrix) -> CountMatrix:
    """The same matrix with genes and samples in sorted order, so the fit never sees input order."""
    gene_order = sorted(range(len(matrix.genes)), key=lambda i: matrix.genes[i])
    sample_order = sorted(range(len(matrix.samples)), key=lambda j: matrix.samples[j])
    counts = tuple(tuple(matrix.counts[i][j] for j in sample_order) for i in gene_order)
    return CountMatrix(tuple(matrix.genes[i] for i in gene_order), tuple(matrix.samples[j] for j in sample_order), counts,
                       dict(sorted(matrix.symbols.items())), matrix.layout)


def write_counts(matrix: CountMatrix, path: Path) -> Path:
    """A plain tab-separated matrix for the R fit: geneID, then one column per sample."""
    with open(path, "w", encoding="utf-8", newline="") as handle:
        handle.write("\t".join(["geneID", *matrix.samples]) + "\n")
        for gene, row in zip(matrix.genes, matrix.counts):
            handle.write(gene + "\t" + "\t".join(map(str, row)) + "\n")
    return Path(path)


def matrix_digest(matrix: CountMatrix) -> str:
    """sha256 of the canonical matrix's content, the same for any row or column order of one input."""
    m = canonical(matrix)
    digest = hashlib.sha256()
    digest.update(("\t".join(m.samples) + "\n").encode())
    for gene, row in zip(m.genes, m.counts):
        digest.update((gene + "\t" + "\t".join(map(str, row)) + "\n").encode())
    return digest.hexdigest()


def cohort_gate(n_samples: int, cfg: dict) -> dict:
    """Whether a cohort of this size may be fitted (DROP's documented minimum and recommendation)."""
    minimum, recommended = int(cfg["min_cohort"]), int(cfg["recommended_cohort"])
    if n_samples < minimum:
        return {"status": "not_assessable", "n_samples": n_samples, "minimum": minimum, "recommended": recommended, "warning": None,
                "reason": f"{n_samples} samples; DROP's documentation requires at least {minimum} samples per aberrant-expression group"}
    warning = None
    if n_samples < recommended:
        warning = f"{n_samples} samples, fewer than {recommended}: DROP recommends at least {recommended}, and power to call outliers is lower in a smaller cohort"
    return {"status": "assessable", "n_samples": n_samples, "minimum": minimum, "recommended": recommended, "warning": warning, "reason": None}


def _gene_item(ensembl: str | None, symbol: str | None) -> dict | None:
    ens = _ENSG_ANY.match(ensembl or "")
    ens_id = ens.group(1) if ens else None
    symbol = (symbol or "").strip() or None
    if ens_id is None and symbol is None:
        return None
    return {"ensembl": ens_id, "symbol": symbol, "label": symbol or ens_id}


def read_genes(path: Path) -> list[dict]:
    """Genes to report: a table with gene_id, ensembl_gene_id or gene_symbol columns (the layout of
    candidates.tsv), or one identifier per line. Duplicates are dropped, first occurrence kept."""
    with _open_text(path) as handle:
        lines = [line for line in handle.read().splitlines() if line.strip() and not line.startswith("#")]
    items: list[dict] = []
    if lines and any(col in [c.strip() for c in lines[0].split("\t")] for col in _GENE_COLUMNS):
        for row in csv.DictReader(lines, delimiter="\t"):
            ensembl = row.get("ensembl_gene_id") or ""
            if not _ENSG_ANY.match(ensembl.strip()) and _ENSG_ANY.match((row.get("gene_id") or "").strip()):
                ensembl = row["gene_id"]
            item = _gene_item(ensembl.strip(), row.get("gene_symbol"))
            if item:
                items.append(item)
    else:
        for line in lines:
            token = line.split("\t")[0].strip()
            items.append(_gene_item(token, None) if _ENSG_ANY.match(token) else _gene_item(None, token))
    out, seen = [], set()
    for item in items:
        key = (item["ensembl"], item["symbol"])
        if key not in seen:
            seen.add(key)
            out.append(item)
    return out
