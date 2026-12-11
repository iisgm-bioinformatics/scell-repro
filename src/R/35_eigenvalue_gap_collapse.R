#!/usr/bin/env Rscript
# =============================================================================
# 35_eigenvalue_gap_collapse.R — eigenvalue-gap collapse per dataset
# =============================================================================
# Reads results/sensitivity_dims_pca_variance.csv (per-PC sdev), computes
# lambda_i = sdev_i^2 and the per-PC gap = lambda_i - lambda_{i+1}, and
# summarises the gap profile by PC range per dataset. The output anchors
# the Davis-Kahan inverse-gap argument in the discussion: a perturbation
# of fixed operator norm produces drift scaled by 1/gap_i, so the
# per-range gap profile is what the per-range drift fingerprint should
# (and does) mirror.
#
# Outputs:
#   results/eigenvalue_gap_collapse.csv
#     columns: dataset, range, n_pcs, mean_gap, median_gap, min_gap,
#              mean_inv_gap
#   results/logs/35_eigenvalue_gap_collapse.log
#     captured stdout when invoked as
#       Rscript src/R/35_eigenvalue_gap_collapse.R \
#         > results/logs/35_eigenvalue_gap_collapse.log 2>&1
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
})
source(here::here("src/R/paths.R"))

variance_path <- csv_path("sensitivity_dims_pca_variance.csv")
out_path      <- csv_path("eigenvalue_gap_collapse.csv")

# Optional argument: one of the larger datasets. Its variance profile is not in
# the table of 29_sensitivity_dims.R, so it is taken here in the same way (the
# stored run of the same reference library and seed 1) and written with the
# suffix _<dataset>, as is the gap summary.
LARGE_ARG <- large_dataset_arg()
if (!is.null(LARGE_ARG)) {
  suppressPackageStartupMessages(library(Seurat))
  obj  <- readRDS(run_rds(sprintf("%s__docker_mkl_t1_s001_v540", LARGE_ARG)))
  sdev <- Stdev(obj, reduction = "pca"); rm(obj)
  pct  <- 100 * sdev^2 / sum(sdev^2)
  variance_path <- csv_path(sprintf("sensitivity_dims_pca_variance_%s.csv", LARGE_ARG))
  out_path      <- csv_path(sprintf("eigenvalue_gap_collapse_%s.csv", LARGE_ARG))
  fwrite(data.table(dataset = LARGE_ARG, pc = seq_along(sdev), sdev = sdev,
                    var_pct = pct, cum_var_pct = cumsum(pct)), variance_path)
}

cat("=======================================================================\n")
cat("EIGENVALUE-GAP COLLAPSE SUMMARY\n")
cat("=======================================================================\n")
cat("Input:  ", variance_path, "\n", sep = "")

v <- fread(variance_path)[order(dataset, pc)]
v[, lambda := sdev^2]
v[, gap    := lambda - shift(lambda, type = "lead"), by = dataset]

# PC ranges used in the manuscript.
ranges <- list(
  "PC 1-10"  = 1:10,
  "PC 11-30" = 11:30,
  "PC 31-40" = 31:40,
  "PC 41-49" = 41:49
)

summarise_range <- function(dt, range_label, pcs) {
  sub <- dt[pc %in% pcs & !is.na(gap) & gap > 0]
  data.table(
    range        = range_label,
    n_pcs        = nrow(sub),
    mean_gap     = mean(sub$gap),
    median_gap   = median(sub$gap),
    min_gap      = min(sub$gap),
    mean_inv_gap = mean(1 / sub$gap)
  )
}

out <- v[, {
  rbindlist(lapply(names(ranges), function(r) summarise_range(.SD, r, ranges[[r]])))
}, by = dataset]

setcolorder(out, c("dataset", "range", "n_pcs",
                   "mean_gap", "median_gap", "min_gap", "mean_inv_gap"))

cat("\nGap profile per dataset and PC range:\n")
print(out)

# Collapse factor: mean_gap[1-10] / mean_gap[41-49]
collapse <- dcast(out, dataset ~ range, value.var = "mean_gap")
setnames(collapse, c("dataset", "g_1_10", "g_11_30", "g_31_40", "g_41_49"))
collapse[, collapse_1_10_to_41_49 := g_1_10 / g_41_49]
cat("\nCollapse factor (mean gap PC 1-10 / mean gap PC 41-49) per dataset:\n")
print(collapse[, .(dataset,
                   mean_gap_1_10  = round(g_1_10, 3),
                   mean_gap_11_30 = round(g_11_30, 3),
                   mean_gap_31_40 = round(g_31_40, 4),
                   mean_gap_41_49 = round(g_41_49, 4),
                   collapse_factor = round(collapse_1_10_to_41_49, 0))])

fwrite(out, out_path)
cat("\nSaved: ", out_path, "\n", sep = "")
cat("Done.\n")
