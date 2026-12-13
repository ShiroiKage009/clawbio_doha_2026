"""Helpers for the rna-expression-outliers tests (module name unique across skills)."""

from __future__ import annotations

import gzip
import importlib.util
import sys
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parents[1]
DEMO = SKILL_DIR / "demo"
SCHEMA_DIR = SKILL_DIR / "schemas"
# The header reo_export_outrider.R wrote from DROP's OUTRIDER_results_all.Rds in the nf-core/drop 1.0.0
# test-profile run on this machine (6 December 2026), without the padjust_Test_subset column that
# DROP's genes_to_test option adds.
RESULT_COLUMNS = ("geneID", "sampleID", "pValue", "padjust", "zScore", "l2fc", "rawcounts", "meanRawcounts", "normcounts", "meanCorrected",
                  "theta", "aberrant", "AberrantBySample", "AberrantByGene", "padj_rank", "foldChange")


def load(name: str):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def _write(path: Path, text: str) -> Path:
    if path.suffix == ".gz":
        with gzip.open(path, "wt", encoding="utf-8") as handle:
            handle.write(text)
    else:
        path.write_text(text, encoding="utf-8")
    return path


def write_matrix(path: Path, genes: list[str], samples: list[str], values: list[list], sep: str = "\t", first: str = "gene_id") -> Path:
    """A count matrix: genes as rows, samples as columns; gzip when the name ends in .gz."""
    lines = [sep.join([first, *samples])] + [sep.join([g, *(str(v) for v in row)]) for g, row in zip(genes, values)]
    return _write(path, "\n".join(lines) + "\n")


def write_gct(path: Path, genes: list[str], symbols: list[str], samples: list[str], values: list[list]) -> Path:
    """The GCT 1.2 layout GTEx publishes gene read counts in (gene_reads_v10_whole_blood.gct.gz, read
    2026-12-06): '#1.2', the dimensions, then Name, Description and one column per sample."""
    lines = ["#1.2", f"{len(genes)}\t{len(samples)}", "\t".join(["Name", "Description", *samples])]
    lines += ["\t".join([g, s, *(str(v) for v in row)]) for g, s, row in zip(genes, symbols, values)]
    return _write(path, "\n".join(lines) + "\n")


def write_metadata(path: Path, samples: list[str], extra: dict[str, list] | None = None, sep: str = "\t") -> Path:
    extra = extra or {}
    header = ["sample_id", *extra]
    lines = [sep.join(header)] + [sep.join([s, *(str(extra[k][i]) for k in extra)]) for i, s in enumerate(samples)]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def cohort(n: int, genes: int = 5, prefix: str = "S") -> tuple[list[str], list[str], list[list[int]]]:
    """A small deterministic cohort of ``n`` samples with synthetic Ensembl-shaped gene identifiers."""
    samples = [f"{prefix}{i:02d}" for i in range(1, n + 1)]
    gene_ids = [f"ENSG{90000000000 + g:011d}.1" for g in range(1, genes + 1)]
    values = [[(g * 37 + s * 11) % 97 + g for s in range(n)] for g in range(genes)]
    return gene_ids, samples, values


def write_results(path: Path, rows: list[dict]) -> Path:
    """A table in the layout reo_export_outrider.R writes from OUTRIDER results(all = TRUE)."""
    lines = ["\t".join(RESULT_COLUMNS)] + ["\t".join(str(r.get(c, "NA")) for c in RESULT_COLUMNS) for r in rows]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path
