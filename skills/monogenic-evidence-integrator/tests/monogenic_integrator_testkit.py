"""Builders of synthetic contract rows for the integrator's tests.

Every identifier is from the list ``contracts/index.json`` reserves for examples
(``example_identifiers``): none of them resolves. The rows are valid under the schema
copies the skill carries; ``test_the_testkit_rows_are_valid`` keeps them so.
"""

from __future__ import annotations

import copy
import importlib.util
import sys
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent.parent
EXAMPLES = SKILL_DIR / "examples"


def load(name: str, path: Path | None = None):
    """Load a module of the skill by path, once, under a name unique to the skill."""
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path or SKILL_DIR / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


scoring = load("monogenic_integrator_scoring")
cio = scoring.cio

GENES = {n: (f"HGNC:9999990{n}", f"FAKE{n}", f"ENSG9999999990{n}") for n in range(1, 9)}
VARIANT_A = "1-12345-A-G"
VARIANT_B = "1-12400-C-T"
VARIANT_C = "1-12500-G-A"
RELEASE_DATE = "2025-12-01"
HEX = "a" * 64
# A second outlier table. A row against is valid only when the table it cites holds no
# called outlier of the gene, so a row for and a row against of one gene that are both
# valid cite two tables; the kit's rows against cite this one unless told otherwise.
OTHER_TABLE = {"identifier": "outliers_second_run.tsv", "sha256": "b" * 64}


def base_row(gene: int = 1, moi: str = "AD", score: float = 0.5, variants: tuple[str, ...] = (VARIANT_A,), **over) -> dict:
    """One row of base_scores.tsv: no disease, no sub-score, no ACMG criterion, unless given."""
    gene_id, symbol, ensembl = GENES[gene]
    n = len(variants)
    row = {
        "case_id": "CASE001",
        "rank": 1,
        "gene_id": gene_id,
        "gene_symbol": symbol,
        "ensembl_gene_id": ensembl,
        "entrez_gene_id": None,
        "moi": moi,
        "combined_score": score,
        "pheno_score": 0.0,
        "variant_score": 0.0,
        "p_value": None,
        "human_pheno_score": 0.0,
        "mouse_pheno_score": 0.0,
        "fish_pheno_score": 0.0,
        "ppi_score": 0.0,
        "hiphive_score": 0.0,
        "omim_score": 1.0,
        "disease_lookup": True,
        "disease_ids": [],
        "disease_types": [],
        "variant_keys": list(variants),
        "acmg_classification": ["UNCERTAIN_SIGNIFICANCE"] * n,
        "acmg_evidence": [[] for _ in range(n)],
        "clinvar_whitelist": [False] * n,
        "clinvar_variation_id": [None] * n,
        "clinvar_interpretation": ["NOT_PROVIDED"] * n,
        "clinvar_star_rating": [0] * n,
        "genmod_rank_score": [None] * n,
        "hiphive_sources": ["human", "mouse", "fish", "ppi"],
        "exomiser_version": "0.0.0",
        "genome_build": "GRCh38",
        "genome_data_release": "synthetic-1",
        "clinvar_data_release": "synthetic-1",
        "phenotype_data_release": "synthetic-1",
        "clinvar_data_date": RELEASE_DATE,
        "phenotype_data_date": RELEASE_DATE,
        "phenotype_data_date_for_release": "synthetic-1",
        "phenotype_data_date_source": "Synthetic test row.",
    }
    row.update(over)
    return row


def candidate_rows(base_rows: list[dict], spliceai: dict[str, float] | None = None) -> list[dict]:
    """candidates.tsv for the given base rows, one row per variant, in the contract's order."""
    rows = []
    for base in base_rows:
        for variant in base["variant_keys"] or [None]:
            score = (spliceai or {}).get(variant)
            rows.append(
                {
                    "case_id": base["case_id"],
                    "gene_id": base["gene_id"],
                    "gene_symbol": base["gene_symbol"],
                    "ensembl_gene_id": base["ensembl_gene_id"],
                    "moi": base["moi"],
                    "genome_build": base["genome_build"],
                    "variant_key": variant,
                    "proband_genotype": "0/1",
                    "consequence": "missense_variant",
                    "transcript_id": None,
                    "hgvs_c": None,
                    "hgvs_p": None,
                    "rs_id": None,
                    "spliceai_score": score,
                    "spliceai_source": "synthetic test score" if score is not None else None,
                }
            )
    unique = {(r["case_id"], r["gene_id"], r["moi"], r["variant_key"]): r for r in rows}
    return cio.sorted_rows(list(unique.values()), cio.load_schema("candidates"))


def source(kind: str = "pmid", identifier: str = "999999901", published: str | None = "2026-06-01", **over) -> dict:
    row = {"type": kind, "id": identifier, "published": published, "quote": "synthetic quote", "locator": "synthetic", "retrieved": "2026-12-05", "verified": True}
    row.update(over)
    return row


def outlier_source(quote: str = "synthetic outlier line 1", identifier: str = "outliers.tsv", sha256: str = HEX) -> dict:
    """A file source that cites one line of an outlier table."""
    return source("file", identifier, None, quote=quote, sha256=sha256, contract="outliers/0.9")


def candidates_source(quote: str = "synthetic candidates line") -> dict:
    return source("file", "candidates.tsv", None, quote=quote, sha256=HEX, contract="candidates/1.0")


_LINE = {
    "same_variant": ("literature", ["published_patient_same_variant"], True),
    "similar_variants": ("literature", ["same_residue_variant", "similar_variant_not_in_clinvar"], True),
    "same_gene_other_patients": ("literature", ["other_patient_same_gene"], False),
    "model_organism": ("literature", ["rescue_experiment"], False),
    "gene_function": ("literature", ["direct_function"], False),
    "observed_outlier": ("rna", ["rna_splicing_outlier"], True),
    "celltype_match": ("expression", ["celltype_expression"], False),
}
LINES = tuple(_LINE)


def evidence_row(
    evidence_id: str,
    line: str = "same_variant",
    *,
    gene: int = 1,
    moi: str = "AD",
    value: float = 1.0,
    tier: str | None = "moderate",
    basis: list[str] | None = None,
    variants: list[str] | None = None,
    sources: list[dict] | None = None,
    **over,
) -> dict:
    """One evidence row that the schema accepts, with the fields its line and sign need."""
    modality, default_basis, variant_level = _LINE[line]
    gene_id, symbol, _ = GENES[gene]
    basis = default_basis if basis is None else basis
    if variants is None:
        variants = [VARIANT_A] if variant_level else []
    row = {
        "contract": "evidence-row/1.0",
        "evidence_id": evidence_id,
        "case_id": "CASE001",
        "gene_id": gene_id,
        "gene_symbol": symbol,
        "moi": moi,
        "variant_keys": list(variants),
        "modality": modality,
        "line": line,
        "basis": list(basis),
        "value": value,
        "tier": tier if value != 0 else None,
        "assessable": True,
        "rationale": "Synthetic test row.",
        "sources": sources,
        "producer": {"skill": "synthetic-producer", "version": "0.0.0", "model": None, "effort": None},
    }
    if value == 0:
        row["basis"] = [] if basis is default_basis else list(basis)
    if row["sources"] is None:
        if value == 0:
            row["sources"] = []
        elif line == "observed_outlier":
            row["sources"] = [outlier_source()]
        elif line == "celltype_match":
            row["sources"] = [source("file", "atlas_slice.json", None, quote='"synthetic.h5ad"', sha256=HEX, contract="atlas-slice/1.0", pointer="/file")]
        else:
            row["sources"] = [source()]
    if line == "observed_outlier" and value > 0:
        row["call_cutoffs"] = [
            {"tag": tag, "p_statistic": "padj", "p_at_most": 0.05, "effect_statistic": "deltaPsi", "effect_at_least": 0.3}
            for tag in row["basis"]
            if tag in ("rna_splicing_outlier", "rna_expression_outlier", "rna_allelic_outlier")
        ]
    if line == "observed_outlier" and value < 0:
        row["basis"] = ["rna_no_outlier", "splice_prediction"]
        row["read_support"] = [{"statistic": "gene_split_reads", "scope": "gene", "cutoff": 100}]
        row["splice_cutoff"] = {"score_name": "spliceai_score", "cutoff": 0.5}
        if sources is None:
            row["sources"] = [outlier_source(**OTHER_TABLE), candidates_source()]
    row.update(over)
    return row


def not_assessable_row(evidence_id: str, line: str, **kw) -> dict:
    row = evidence_row(evidence_id, line, value=0, **kw)
    row["assessable"] = False
    row["not_assessable_reason"] = "Synthetic: could not be evaluated."
    return row


def full_coverage(base_rows: list[dict], prefix: str = "cover") -> list[dict]:
    """A value-0 row on every line for every base row and variant: 'looked, found nothing'."""
    rows = []
    for number, base in enumerate(base_rows):
        gene = next(n for n, ids in GENES.items() if ids[0] == base["gene_id"])
        for line in LINES:
            _, _, variant_level = _LINE[line]
            if line == "observed_outlier":
                for index, variant in enumerate(base["variant_keys"]):
                    rows.append(evidence_row(f"{prefix}.{number}.{line}.{index}", line, gene=gene, moi=base["moi"], value=0, variants=[variant]))
            else:
                rows.append(evidence_row(f"{prefix}.{number}.{line}", line, gene=gene, moi=base["moi"], value=0, variants=list(base["variant_keys"]) if variant_level else []))
    return rows


def must_review_row(sample: str = "PROBAND", role: str = "proband", values: tuple[float, ...] = (22.0, 71.0), status: str = "call", **over) -> dict:
    gene_id, symbol, _ = GENES[2]
    row = {
        "case_id": "CASE001",
        "sample_id": sample,
        "sample_role": role,
        "call_type": "repeat_expansion",
        "status": status,
        "gene_id": gene_id,
        "gene_symbol": symbol,
        "locus": "FAKE2_SYNTHETIC_REPEAT",
        "genome_build": "GRCh38",
        "contig": "2",
        "start": 21000,
        "end": 21060,
        "measure": "REPCN",
        "values": list(values),
        "value_intervals": [],
        "locus_coverage": 30.0,
        "filters": ["PASS"],
        "tool_calls": [],
        "catalogue_normal_max": 30.0,
        "catalogue_pathologic_min": 60.0,
        "reference_source": "synthetic repeat catalogue, release synthetic-1",
        "inheritance_mode": "AD",
        "disease_label": "SYNTHETIC-DISEASE-2",
        "tool": "synthetic-caller",
        "tool_version": "synthetic",
        "source_file": f"{sample}_repeat_expansion.vcf",
        "detail": None,
    }
    row.update(over)
    return row


def examples() -> tuple[list[dict], list[dict], list[dict], list[dict]]:
    """The four example files the skill ships: copies of the contract examples."""
    return (
        cio.read_tsv(EXAMPLES / "base_scores.tsv", cio.load_schema("base-scores")),
        cio.read_tsv(EXAMPLES / "candidates.tsv", cio.load_schema("candidates")),
        cio.read_jsonl(EXAMPLES / "evidence.jsonl"),
        cio.read_tsv(EXAMPLES / "must_review.tsv", cio.load_schema("must-review")),
    )


def run(base_rows: list[dict], evidence_rows: list[dict], *, candidates: list[dict] | None = None, must_review: list[dict] | None = None, config: dict | None = None) -> dict:
    """Integrate, with candidates.tsv derived from the base rows unless given."""
    candidates = candidate_rows(base_rows) if candidates is None else candidates
    return scoring.integrate(copy.deepcopy(base_rows), copy.deepcopy(candidates), copy.deepcopy(evidence_rows), copy.deepcopy(must_review), config=config)


def mode_scores(result: dict) -> dict[tuple, float]:
    """(gene_id, moi) -> score, over every base row."""
    return {(mode["gene_id"], mode["moi"]): mode["score"] for mode in result["modes"]}


def mode_logits(result: dict) -> dict[tuple, float]:
    """(gene_id, moi) -> logit of the score, the quantity genes are ranked on. A score
    near 0 or 1 hides a change that its logit shows."""
    return {(mode["gene_id"], mode["moi"]): mode["score_logit"] for mode in result["modes"]}


def gene_logits(result: dict) -> dict[str, float]:
    return {gene["gene_id"]: gene["score_logit"] for gene in result["genes"]}


def gene_scores(result: dict) -> dict[str, float]:
    return {gene["gene_id"]: gene["score"] for gene in result["genes"]}


def decisions(result: dict) -> dict[tuple, str]:
    """(evidence_id, base moi or None) -> decision."""
    return {(entry["evidence_id"], entry["base_moi"]): entry["decision"] for entry in result["trail"]}


def reasons(result: dict) -> dict[str, set[str]]:
    out: dict[str, set[str]] = {}
    for entry in result["trail"]:
        out.setdefault(entry["evidence_id"], set()).add(entry["reason"])
    return out
