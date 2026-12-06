#!/usr/bin/env python3
"""Write the demo's synthetic Exomiser 15.1.0 output: genes.tsv, variants.tsv, the JSON
lines file and the log, in the layout of a real run.

The layout (column names and order, the JSON keys, the log lines the skill reads) was
taken from real runs of Exomiser 15.1.0 with data release 2512 on the bundled Pfeiffer
examples (step 0.5 of the project; those outputs stay outside the repository). Every
row here is synthetic: the genes FAKE1 to FAKE8 and every identifier come from the
reserved example identifiers of contracts/index.json, which resolve to nothing.

Run it to regenerate the files; a test checks that the committed files are its output.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "exomiser_output"
PREFIX = "demo-trio"

GENE_HEADER = ["#RANK", "ID", "GENE_SYMBOL", "ENTREZ_GENE_ID", "MOI", "P-VALUE", "EXOMISER_GENE_COMBINED_SCORE", "EXOMISER_GENE_PHENO_SCORE", "EXOMISER_GENE_VARIANT_SCORE", "HUMAN_PHENO_SCORE", "MOUSE_PHENO_SCORE", "FISH_PHENO_SCORE", "WALKER_SCORE", "PHIVE_ALL_SPECIES_SCORE", "OMIM_SCORE", "MATCHES_CANDIDATE_GENE", "HUMAN_PHENO_EVIDENCE", "MOUSE_PHENO_EVIDENCE", "FISH_PHENO_EVIDENCE", "HUMAN_PPI_EVIDENCE", "MOUSE_PPI_EVIDENCE", "FISH_PPI_EVIDENCE"]
VARIANT_HEADER = ["#RANK", "ID", "GENE_SYMBOL", "ENTREZ_GENE_ID", "MOI", "P-VALUE", "EXOMISER_GENE_COMBINED_SCORE", "EXOMISER_GENE_PHENO_SCORE", "EXOMISER_GENE_VARIANT_SCORE", "EXOMISER_VARIANT_SCORE", "CONTRIBUTING_VARIANT", "WHITELIST_VARIANT", "VCF_ID", "RS_ID", "CONTIG", "START", "END", "REF", "ALT", "CHANGE_LENGTH", "QUAL", "FILTER", "GENOTYPE", "FUNCTIONAL_CLASS", "HGVS", "EXOMISER_ACMG_CLASSIFICATION", "EXOMISER_ACMG_EVIDENCE", "EXOMISER_ACMG_DISEASE_ID", "EXOMISER_ACMG_DISEASE_NAME", "CLINVAR_VARIATION_ID", "CLINVAR_PRIMARY_INTERPRETATION", "CLINVAR_STAR_RATING", "GENE_CONSTRAINT_LOEUF", "GENE_CONSTRAINT_LOEUF_LOWER", "GENE_CONSTRAINT_LOEUF_UPPER", "MAX_FREQ_SOURCE", "MAX_FREQ", "ALL_FREQ", "MAX_PATH_SOURCE", "MAX_PATH", "ALL_PATH"]
MODES = ["AUTOSOMAL_DOMINANT", "AUTOSOMAL_RECESSIVE", "X_RECESSIVE", "X_DOMINANT", "MITOCHONDRIAL"]
CODE = {"AUTOSOMAL_DOMINANT": "AD", "AUTOSOMAL_RECESSIVE": "AR", "X_RECESSIVE": "XR", "X_DOMINANT": "XD", "MITOCHONDRIAL": "MT"}

# Samples in VCF column order; the proband is the second column.
SAMPLES = ["FATHER", "PROBAND", "MOTHER"]

# One entry per gene. scores: per mode code, (combined, pheno, variant, p) for the modes with
# a ranked row; sub: hiPHIVE evidence per organism and the ppi score; diseases: (id, type).
GENES = [
    {"symbol": "FAKE1", "hgnc": "HGNC:99999901", "ensembl": "ENSG99999999901", "entrez": "999999901",
     "sub": {"HUMAN": 0.7214031, "MOUSE": 0.5532118, "FISH": 0.0, "ppi": 0.5021346}, "diseases": [("OMIM:999999", "DISEASE")],
     "rows": {"AD": (1, 0.9131402777, 0.7214031, 1.0, 0.0004)}},
    {"symbol": "FAKE2", "hgnc": "HGNC:99999902", "ensembl": "ENSG99999999902", "entrez": "999999902",
     "sub": {"HUMAN": 0.0, "MOUSE": 0.5012345, "FISH": 0.3107654, "ppi": 0.5003001}, "diseases": [("OMIM:999998", "DISEASE"), ("OMIM:999999", "SUSCEPTIBILITY")],
     "rows": {"AR": (2, 0.4127335, 0.5012345, 0.9388112, 0.0121), "AD": (5, 0.0731156, 0.5012345, 0.8420077, 0.1503)}},
    {"symbol": "FAKE3", "hgnc": "HGNC:99999903", "ensembl": "ENSG99999999903", "entrez": "999999903",
     "sub": {"HUMAN": 0.0, "MOUSE": 0.0, "FISH": 0.0, "ppi": 0.2511877}, "diseases": [],
     "rows": {"AD": (3, 0.0522441, 0.2511877, 0.8644203, 0.2048)}},
    {"symbol": "FAKE-CLONE.4", "hgnc": None, "ensembl": "ENSG99999999904", "entrez": None,
     "sub": {"HUMAN": 0.0, "MOUSE": 0.0, "FISH": 0.0, "ppi": 0.0}, "diseases": [],
     "rows": {"AD": (4, 1.3e-07, 0.0, 0.7026418, 0.6412)}},
    {"symbol": "FAKE5", "hgnc": "HGNC:99999905", "ensembl": "ENSG99999999905", "entrez": "999999905",
     "sub": {"HUMAN": 0.4411002, "MOUSE": 0.0, "FISH": 0.0, "ppi": 0.0}, "diseases": [("OMIM:999998", "UNCONFIRMED")],
     "rows": {"XR": (6, 0.0389904, 0.4411002, 0.7400000, 0.2301)}},
    {"symbol": "FAKE6", "hgnc": "HGNC:99999906", "ensembl": "ENSG99999999906", "entrez": "999999906",
     "sub": {"HUMAN": 0.0, "MOUSE": 0.3301250, "FISH": 0.0, "ppi": 0.0}, "diseases": [],
     "rows": {"AD": (7, 0.0101001, 0.3301250, 0.6100000, 0.4120)}},
    {"symbol": "FAKE8", "hgnc": "HGNC:99999908", "ensembl": "ENSG99999999908", "entrez": "999999908",
     "sub": {"HUMAN": 0.0, "MOUSE": 0.0, "FISH": 0.2700000, "ppi": 0.0}, "diseases": [],
     "rows": {"MT": (7, 0.0101001, 0.2700000, 0.6900000, 0.4120)}},
    {"symbol": "FAKE7", "hgnc": "HGNC:99999907", "ensembl": "ENSG99999999907", "entrez": "999999907",
     "sub": {"HUMAN": 0.0, "MOUSE": 0.0, "FISH": 0.0, "ppi": 0.0}, "diseases": [],
     "rows": {"ANY": (9, 0.0, 0.0, 0.0, 1.0)}},
]

# Variant rows: gene, mode, contributing, contig, start, end, ref, alt, genotypes (VCF order),
# class, hgvs, acmg class, acmg evidence, clinvar id, interpretation, stars, whitelist, all_path.
VARIANTS = [
    ("FAKE1", "AD", 1, "1", 12345, 12345, "A", "G", "0/0:0/1:0/0", "missense_variant", "FAKE1:ENST99999999901.1:c.100A>G:p.(Lys34Glu)", "LIKELY_PATHOGENIC", "PM2_Supporting,PP3_Strong,PP4,PP5", "999999901", "LIKELY_PATHOGENIC", 1, 1, "REVEL=0.912,MVP=0.88,ALPHA_MISSENSE=0.951"),
    ("FAKE1", "AD", 0, "1", 13001, 13001, "C", "T", "0/1:0/1:0/0", "synonymous_variant", "FAKE1:ENST99999999901.1:c.756C>T:p.(=)", "LIKELY_BENIGN", "BP7", "", "NOT_PROVIDED", 0, 0, ""),
    ("FAKE2", "AR", 1, "2", 20000, 20000, "C", "T", "0/1:0/1:0/0", "splice_region_variant", "FAKE2:ENST99999999902.1:c.200+5C>T:p.?", "UNCERTAIN_SIGNIFICANCE", "PM2_Supporting,PP3", "999999902", "CONFLICTING_PATHOGENICITY_INTERPRETATIONS", 1, 0, "SPLICE_AI=0.31"),
    ("FAKE2", "AR", 1, "2", 20500, 25000, "N", "<DEL>", "0/0:0/1:0/1", "exon_loss_variant", "FAKE2:ENST99999999902.1::", "NOT_AVAILABLE", "", "", "NOT_PROVIDED", 0, 0, ""),
    ("FAKE2", "AD", 1, "2", 21000, 21000, "G", "A", "0/0:0/1:0/0", "missense_variant", "FAKE2:ENST99999999902.1:c.410G>A:p.(Arg137His)", "UNCERTAIN_SIGNIFICANCE", "PM2_Supporting,PP3_Moderate", "", "NOT_PROVIDED", 0, 0, "REVEL=0.77,MVP=0.69"),
    ("FAKE3", "AD", 1, "3", 30000, 30000, "G", "A", "0/0:0/1:0/0", "splice_region_variant", "FAKE3:ENST99999999903.1:c.300-4G>A:p.?", "UNCERTAIN_SIGNIFICANCE", "PM2_Supporting", "", "NOT_PROVIDED", 0, 0, "REVEL=0.105,SPLICE_AI=0.62"),
    ("FAKE-CLONE.4", "AD", 1, "4", 40000, 40001, "CT", "C", "0/0:0/1:0/0", "frameshift_truncation", "FAKE-CLONE.4:ENST99999999904.1:c.50del:p.(Leu17fs)", "UNCERTAIN_SIGNIFICANCE", "", "", "NOT_PROVIDED", 0, 0, ""),
    ("FAKE5", "XR", 1, "X", 50000, 50000, "A", "G", "0/0:1/1:0/1", "missense_variant", "FAKE5:ENST99999999905.1:c.500A>G:p.(Asn167Ser)", "UNCERTAIN_SIGNIFICANCE", "PM2_Supporting,PP3_Moderate", "", "NOT_PROVIDED", 0, 0, "REVEL=0.701,MVP=0.65,ALPHA_MISSENSE=0.72"),
    ("FAKE6", "AD", 1, "6", 60000, 60000, "T", "C", "0/0:0/1:0/0", "missense_variant", "FAKE6:ENST99999999906.1:c.600T>C:p.(Leu200Pro)", "UNCERTAIN_SIGNIFICANCE", "PM2_Supporting", "", "NOT_PROVIDED", 0, 0, "REVEL=0.61"),
    ("FAKE8", "MT", 1, "MT", 3460, 3460, "G", "A", "0/0:1/1:1/1", "missense_variant", "FAKE8:ENST99999999908.1:c.154G>A:p.(Ala52Thr)", "UNCERTAIN_SIGNIFICANCE", "PM2_Supporting", "999999903", "UNCERTAIN_SIGNIFICANCE", 1, 0, ""),
    ("FAKE7", "ANY", 0, "7", 70000, 70000, "G", "T", "./.:0/1:0/0", "missense_variant", "FAKE7:ENST99999999907.1:c.700G>T:p.(Gly234Cys)", "NOT_AVAILABLE", "", "", "NOT_PROVIDED", 0, 0, ""),
]


def fmt4(x: float) -> str:
    return f"{x:.4f}"


def gene_rows() -> list[list[str]]:
    rows = []
    for gene in GENES:
        sub = gene["sub"]
        phive = max(sub["HUMAN"], sub["MOUSE"], sub["FISH"], sub["ppi"])
        for code, (rank, comb, pheno, var, p) in gene["rows"].items():
            omim = 1.0
            rows.append([str(rank), f"{gene['symbol']}_{code}", gene["symbol"], gene["entrez"] or "-1", code, fmt4(p), fmt4(comb), fmt4(pheno), fmt4(var),
                         fmt4(sub["HUMAN"]), fmt4(sub["MOUSE"]), fmt4(sub["FISH"]), fmt4(sub["ppi"]), fmt4(phive), fmt4(omim), "0", "", "", "", "", "", ""])
    rows.sort(key=lambda r: int(r[0]))
    return rows


def _gene(symbol: str) -> dict:
    return next(g for g in GENES if g["symbol"] == symbol)


def variant_rows() -> list[list[str]]:
    rows = []
    for (symbol, code, contrib, contig, start, end, ref, alt, gt, fclass, hgvs, acmg, evidence, cv_id, cv_int, stars, white, all_path) in VARIANTS:
        gene = _gene(symbol)
        rank, comb, pheno, var, p = gene["rows"][code]
        symbolic = alt.startswith("<")
        vid = f"{contig}-{start}-{end}-{ref}-{alt}_{code}" if symbolic else f"{contig}-{start}-{ref}-{alt}_{code}"
        change = str(start - end) if symbolic else str(len(alt) - len(ref))
        path_source, path_max = "", ""
        if all_path:
            entries = [e.split("=") for e in all_path.split(",")]
            best = max(entries, key=lambda e: float(e[1]))
            path_source, path_max = best[0], best[1]
        disease_id, disease_name = (gene["diseases"][0][0], "Synthetic disease") if gene["diseases"] and acmg in ("LIKELY_PATHOGENIC", "PATHOGENIC") else ("", "")
        rows.append([str(rank), vid, symbol, gene["entrez"] or "-1", code, fmt4(p), fmt4(comb), fmt4(pheno), fmt4(var), fmt4(var if contrib else 0.5), str(contrib), str(white),
                     "", "", contig, str(start), str(end), ref, alt, change, "60.0000", "PASS", gt, fclass, hgvs, acmg, evidence, disease_id, disease_name, cv_id, cv_int, str(stars),
                     "0.5", "0.4", "0.6", "", "", "", path_source, path_max, all_path])
    rows.sort(key=lambda r: int(r[0]))
    return rows


def gene_json(gene: dict) -> dict:
    ident = {"geneId": gene["ensembl"], "geneSymbol": gene["symbol"]}
    if gene["hgnc"]:
        ident.update({"hgncId": gene["hgnc"], "hgncSymbol": gene["symbol"]})
    if gene["entrez"]:
        ident["entrezId"] = gene["entrez"]
    ident["ensemblId"] = gene["ensembl"]
    sub = gene["sub"]
    hiphive = {"geneId": int(gene["entrez"]) if gene["entrez"] else -1, "geneSymbol": gene["symbol"], "score": max(sub["HUMAN"], sub["MOUSE"], sub["FISH"], sub["ppi"])}
    if sub["ppi"]:
        hiphive["ppiScore"] = sub["ppi"]
    hiphive["queryPhenotypeTerms"] = [{"id": "HP:0001159", "label": "Syndactyly"}, {"id": "HP:0001363", "label": "Craniosynostosis"}]
    evidence = []
    for organism in ("HUMAN", "MOUSE", "FISH"):
        if sub[organism]:
            model = {"modelId": f"SYNTHETIC:{organism}_{gene['symbol']}", "organism": organism}
            if organism == "HUMAN" and gene["diseases"]:
                model["disease"] = {"diseaseId": gene["diseases"][0][0], "diseaseName": "Synthetic disease", "diseaseType": gene["diseases"][0][1]}
            evidence.append({"score": sub[organism], "model": model})
    if evidence:
        hiphive["phenotypeEvidence"] = evidence
    hiphive["priorityType"] = "HIPHIVE_PRIORITY"
    omim = {"geneId": hiphive["geneId"], "geneSymbol": gene["symbol"], "score": 1.0}
    if gene["diseases"]:
        omim["associatedDiseases"] = [{"diseaseId": d, "diseaseName": "Synthetic disease", "diseaseType": t, "inheritanceMode": "AUTOSOMAL_DOMINANT", "phenotypeIds": ["HP:0001159"]} for d, t in gene["diseases"]]
    omim["scoresByMode"] = {m: 1.0 if CODE[m] in gene["rows"] else 0.5 for m in MODES}
    omim["priorityType"] = "OMIM_PRIORITY"
    best_code = min(gene["rows"], key=lambda c: gene["rows"][c][0])
    _, comb, pheno, var, p = gene["rows"][best_code]
    top = {"geneSymbol": gene["symbol"], "geneIdentifier": ident}
    for key, value in (("combinedScore", comb), ("priorityScore", pheno), ("variantScore", var), ("pValue", p)):
        if value:
            top[key] = value
    top["priorityResults"] = {"HIPHIVE_PRIORITY": hiphive, "OMIM_PRIORITY": omim}
    scores = []
    for mode in MODES:
        entry = {"geneIdentifier": ident, "modeOfInheritance": mode}
        if CODE[mode] in gene["rows"]:
            _, comb, pheno, var, p = gene["rows"][CODE[mode]]
        else:
            best = gene["rows"][best_code]
            comb, pheno, var, p = 7.003753253564832e-07, best[2] / 2, 0.0, 0.948152
        for key, value in (("combinedScore", comb), ("phenotypeScore", pheno), ("variantScore", var), ("pValue", p)):
            if value:
                entry[key] = value
        scores.append(entry)
    top["geneScores"] = scores
    top["variantEvaluations"] = [{"contigName": v[3], "start": v[4], "end": v[5], "ref": v[6], "alt": v[7], "contributesToGeneScore": bool(v[2])} for v in VARIANTS if v[0] == gene["symbol"]]
    return top


LOG = """\
2026-12-06T09:00:00.000+03:00  INFO 4242 --- [           main] o.monarchinitiative.exomiser.cli.Main    : Starting Main v15.1.0 using Java 21.0.13.1 with PID 4242 (exomiser-cli-15.1.0.jar started by demo in demo)
2026-12-06T09:01:00.000+03:00  INFO 4242 --- [           main] o.m.e.a.ExomiserConfigReporter           : exomiser.hg38.data-version: 2512
2026-12-06T09:01:00.000+03:00  INFO 4242 --- [           main] o.m.e.a.ExomiserConfigReporter           : exomiser.hg38.clinvar-data-version: 2512
2026-12-06T09:01:00.000+03:00  INFO 4242 --- [           main] o.m.e.a.ExomiserConfigReporter           : exomiser.phenotype.data-version: 2512
2026-12-06T09:01:01.000+03:00  INFO 4242 --- [           main] o.monarchinitiative.exomiser.cli.Main    : Started Main in 61.000 seconds (process running for 62.000)
2026-12-06T09:01:01.100+03:00  INFO 4242 --- [           main] o.m.exomiser.core.Exomiser               : Running analysis using hg38 assembly with mode: PASS_ONLY
2026-12-06T09:01:01.200+03:00  INFO 4242 --- [           main] o.m.e.c.analysis.AbstractAnalysisRunner  : Running analysis for proband PROBAND (sample 2 in VCF) from samples: [FATHER, PROBAND, MOTHER]. Using coordinates for genome assembly hg38.
2026-12-06T09:01:02.000+03:00  INFO 4242 --- [           main] o.m.e.c.analysis.AbstractAnalysisRunner  : Loaded 120 variants - 14 passed variant filters
2026-12-06T09:01:02.100+03:00  INFO 4242 --- [           main] o.m.e.c.analysis.AbstractAnalysisRunner  : Running GeneFilter: InheritanceFilter{compatibleModes=[AUTOSOMAL_DOMINANT, AUTOSOMAL_RECESSIVE, X_RECESSIVE, X_DOMINANT, MITOCHONDRIAL]}
2026-12-06T09:01:02.200+03:00  INFO 4242 --- [           main] o.m.e.c.analysis.AbstractAnalysisRunner  : Running Prioritiser: OmimPrioritiser{}
2026-12-06T09:01:02.300+03:00  INFO 4242 --- [           main] o.m.e.c.analysis.AbstractAnalysisRunner  : Running Prioritiser: HiPhivePriority{options=HiPhiveOptions{diseaseId='', candidateGeneSymbol='', isBenchmarkingEnabled=false, runPpi=true, runHuman=true, runMouse=true, runFish=true}}
2026-12-06T09:01:03.000+03:00  INFO 4242 --- [           main] o.m.e.c.analysis.AbstractAnalysisRunner  : Analysed sample PROBAND with 8 genes containing 11 filtered variants
2026-12-06T09:01:03.100+03:00  INFO 4242 --- [           main] o.m.e.c.c.analyse.AnalyseCommandRunner   : Writing results...
2026-12-06T09:01:04.000+03:00  INFO 4242 --- [           main] o.m.e.c.c.analyse.AnalyseCommandRunner   : Exomising finished - Bye!
"""


def write(out: Path = OUT) -> list[Path]:
    out.mkdir(parents=True, exist_ok=True)
    paths = []
    for name, header, rows in ((f"{PREFIX}.genes.tsv", GENE_HEADER, gene_rows()), (f"{PREFIX}.variants.tsv", VARIANT_HEADER, variant_rows())):
        path = out / name
        path.write_text("\t".join(header) + "\n" + "".join("\t".join(r) + "\n" for r in rows), encoding="utf-8")
        paths.append(path)
    path = out / f"{PREFIX}.jsonl"
    path.write_text("".join(json.dumps(gene_json(g), separators=(",", ":")) + "\n" for g in GENES), encoding="utf-8")
    paths.append(path)
    path = out / f"{PREFIX}.log"
    path.write_text(LOG, encoding="utf-8")
    paths.append(path)
    return paths


if __name__ == "__main__":
    target = Path(sys.argv[1]) if len(sys.argv) > 1 else OUT
    for p in write(target):
        print(p.name)
