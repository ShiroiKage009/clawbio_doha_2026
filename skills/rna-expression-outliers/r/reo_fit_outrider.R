#!/usr/bin/env Rscript
# Fit OUTRIDER to a gene count matrix the way nf-core/drop 1.0.0 does, and save results(all = TRUE).
#
# Mirrors DROP's templates (nf-core/drop 1.0.0, modules/local/genecounts/filtercounts/templates/
# filterCounts.R, modules/local/outrider/fit/templates/runOutrider.R, modules/local/outrider/pvals/
# templates/pvalsOutrider.R and modules/local/outrider/results/templates/results.R):
#   filterExpression (FPKM >= cut-off at the 95th percentile with a GTF; OUTRIDER's minCounts filter
#   without one), estimateSizeFactors, estimateBestQ(useOHT = TRUE) and getBestQ,
#   controlForConfounders, fit (pca and peer only), computePvalues, computeZscores, results(all = TRUE)
#   and foldChange := round(2^l2fc, 2).
# Not mirrored: DROP's gene ranges (a count matrix has none), its genes_to_test FDR subsets, and its
# HPO columns.
#
# Arguments are key=value: counts, out, implementation, fpkm_cutoff, percentile, padj_cutoff,
# z_cutoff, round, seed, threads, and optionally gtf.
# Writes <out>/outrider_results_all.Rds and <out>/fit_info.tsv.

args <- commandArgs(trailingOnly = TRUE)
kv <- setNames(sub("^[^=]*=", "", args), sub("=.*$", "", args))
need <- c("counts", "out", "implementation", "fpkm_cutoff", "percentile", "padj_cutoff", "z_cutoff", "round", "seed", "threads")
missing_keys <- setdiff(need, names(kv))
if (length(missing_keys) > 0) stop("missing arguments: ", paste(missing_keys, collapse = ", "))

suppressPackageStartupMessages({
    library(data.table)
    library(SummarizedExperiment)
    library(OUTRIDER)
})

set.seed(as.integer(kv[["seed"]]))
threads <- as.integer(kv[["threads"]])
register(if (threads > 1) MulticoreParam(threads) else SerialParam())

dt <- fread(kv[["counts"]], sep = "\t", header = TRUE, check.names = FALSE, colClasses = list(character = 1))
counts <- as.matrix(dt[, -1, with = FALSE])
storage.mode(counts) <- "integer"
rownames(counts) <- dt[[1]]
ods <- OutriderDataSet(countData = counts)
n_in <- nrow(ods)

genes_missing <- 0L
if (!is.na(kv["gtf"]) && nzchar(kv[["gtf"]])) {
    filter_used <- "fpkm"
    txdb <- txdbmaker::makeTxDbFromGFF(kv[["gtf"]], format = "gtf")
    known <- names(GenomicFeatures::exonsBy(txdb, by = "gene"))
    genes_missing <- sum(!rownames(ods) %in% known)
    # DROP passes filter=FALSE, which no argument takes, so its genes are filtered (filterGenes = TRUE).
    ods <- filterExpression(ods, gtfFile = txdb, filterGenes = TRUE, fpkmCutoff = as.numeric(kv[["fpkm_cutoff"]]),
                            percentile = as.numeric(kv[["percentile"]]), addExpressedGenes = TRUE)
} else {
    filter_used <- "min_counts"
    ods <- filterExpression(ods, minCounts = TRUE, filterGenes = TRUE)
}
n_pass <- nrow(ods)
if (n_pass < 2) stop("fewer than 2 genes pass the expression filter; OUTRIDER cannot be fitted")

implementation <- tolower(kv[["implementation"]])
ods <- estimateSizeFactors(ods)
ods <- estimateBestQ(ods, useOHT = TRUE)
opt_q <- getBestQ(ods)
ods <- controlForConfounders(ods, q = opt_q, implementation = implementation)
if (implementation == "peer" || implementation == "pca") {
    ods <- fit(ods)
}
ods <- computePvalues(ods)
ods <- computeZscores(ods, peerResiduals = grepl("^peer$", implementation))

res <- results(ods, padjCutoff = as.numeric(kv[["padj_cutoff"]]), zScoreCutoff = as.numeric(kv[["z_cutoff"]]),
               round = as.integer(kv[["round"]]), all = TRUE)
res[, foldChange := round(2^l2fc, 2)]
saveRDS(res, file.path(kv[["out"]], "outrider_results_all.Rds"))

info <- data.frame(
    key = c("outrider_version", "r_version", "n_genes_input", "n_genes_passed_filter", "filter", "q", "genes_missing_from_gtf", "n_samples"),
    value = c(as.character(packageVersion("OUTRIDER")), paste(R.version$major, R.version$minor, sep = "."), n_in, n_pass, filter_used,
              opt_q, genes_missing, ncol(ods)), stringsAsFactors = FALSE)
fwrite(info, file.path(kv[["out"]], "fit_info.tsv"), sep = "\t")
cat("OUTRIDER", as.character(packageVersion("OUTRIDER")), "fitted", n_pass, "genes x", ncol(ods), "samples, q =", opt_q, "\n")
