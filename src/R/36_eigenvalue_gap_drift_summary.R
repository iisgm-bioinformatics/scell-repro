#!/usr/bin/env Rscript
# =============================================================================
# 36_eigenvalue_gap_drift_summary.R — regime-stratified Davis-Kahan summary
# =============================================================================
# Loads the per-PC drift table produced by 34_eigenvalue_gap_drift.R and
# prints a regime-stratified summary of the Davis-Kahan invariant
# `drift_i x gap_i`. The four PC ranges (1-10, 11-30, 31-40, 41-49) align
# with the dims-sensitivity grid (dims = 1:10, 1:30, 1:40, 1:50) so the
# numerical summary maps directly onto the clustering experiment.
#
# Inputs:
#   results/eigenvalue_gap_drift.csv   (from script 34)
#
# Outputs:
#   results/logs/36_eigenvalue_gap_drift_summary.log
#     captured stdout when invoked as
#       Rscript src/R/36_eigenvalue_gap_drift_summary.R \
#         > results/logs/36_eigenvalue_gap_drift_summary.log 2>&1
# =============================================================================

suppressPackageStartupMessages(library(data.table))
source(here::here("src/R/paths.R"))

dt <- fread(csv_path("eigenvalue_gap_drift.csv"))
dt <- dt[!is.na(gap) & gap > 0]
dt[, range := fcase(
  pc <= 10, "PC1-10",
  pc <= 30, "PC11-30",
  pc <= 40, "PC31-40",
  pc <= 49, "PC41-49"
)]
dt[, dxg := max_abs_drift_pooled * gap]

cat("=======================================================================\n")
cat("DAVIS-KAHAN INVARIANT SUMMARY: drift_i x gap_i\n")
cat("=======================================================================\n")
cat("Source: results/eigenvalue_gap_drift.csv (script 34)\n")
cat(sprintf("Rows analyzed: %d  (PC 1..49, gap > 0, 4 datasets x 3 factors)\n",
            nrow(dt)))
cat("\n")

cat("--- Pooled across datasets, by factor x PC range ---\n")
print(dt[, .(min_dxg     = min(dxg),
             median_dxg  = median(dxg),
             p99_dxg     = quantile(dxg, 0.99),
             max_dxg     = max(dxg),
             n           = .N),
         by = .(factor, range)][order(factor, range)])

cat("\n--- Per dataset (median drift x gap) ---\n")
print(dcast(dt[, .(med = median(dxg)), by = .(factor, dataset, range)],
            factor + dataset ~ range, value.var = "med"))

cat("\n--- Where the cliff is: top 3 (PC, drift x gap) per factor ---\n")
print(dt[order(-dxg)][, head(.SD, 3), by = factor])

cat("\n--- Headline ---\n")
cat(sprintf("PC 1..40 pooled: median drift x gap = %.2e\n",
            median(dt[range != "PC41-49"]$dxg)))
cat(sprintf("PC 1..40 pooled: 99th percentile     = %.2e\n",
            quantile(dt[range != "PC41-49"]$dxg, 0.99)))
cat(sprintf("PC 41-49 pooled: median              = %.2e\n",
            median(dt[range == "PC41-49"]$dxg)))
cat(sprintf("PC 41-49 pooled: 99th percentile     = %.2e\n",
            quantile(dt[range == "PC41-49"]$dxg, 0.99)))
cat(sprintf("Ratio (PC41-49 p99) / (PC1-40 p99)   = %.2e\n",
            quantile(dt[range == "PC41-49"]$dxg, 0.99) /
            quantile(dt[range != "PC41-49"]$dxg, 0.99)))
cat("\nDone.\n")
