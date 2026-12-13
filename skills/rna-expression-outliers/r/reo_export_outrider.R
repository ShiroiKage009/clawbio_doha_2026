#!/usr/bin/env Rscript
# Export an OUTRIDER results(all = TRUE) table, saved as .Rds, to a tab-separated file.
# Usage: Rscript reo_export_outrider.R <results_all.Rds> <out.tsv> [sample1,sample2,...]
# The optional third argument keeps only those samples (the case's), so a large cohort does not
# write a row for every gene of every control.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% c(2, 3))
suppressPackageStartupMessages(library(data.table))
res <- as.data.table(readRDS(args[1]))
if (length(args) == 3) {
    keep <- strsplit(args[3], ",", fixed = TRUE)[[1]]
    res <- res[sampleID %in% keep]
}
setorderv(res, c("sampleID", "geneID"))
fwrite(res, args[2], sep = "\t", quote = FALSE, na = "NA")
cat("OUTRIDER", as.character(packageVersion("OUTRIDER")), nrow(res), "rows\n")
