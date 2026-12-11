#!/usr/bin/env Rscript
# =============================================================================
# 41_failure_rate_bound.R — Zero-discordance count and a reference binomial bound
# =============================================================================
# The environmental grids return ARI = 1.000 in every pairwise comparison
# (zero observed discordances). A point observation of "always 1.000" does not,
# on its own, quantify how rare a discordance would have to be. This script
# turns the zero-failure observation into a one-sided upper confidence bound on
# the true (unobserved) discordance rate, using the exact Clopper-Pearson
# interval for a binomial proportion with x = 0 events.
#
#   For x = 0 failures in N trials, the one-sided upper bound at confidence
#   level c is  p_upper = qbeta(c, x + 1, N - x) = 1 - (1 - c)^(1/N),
#   which coincides with the "rule of three" (p_upper ~ 3 / N at 95%).
#
# IMPORTANT (independence caveat): the binomial model assumes independent
# trials, and the comparisons are NOT independent. They share outputs: one
# clustering enters several pairs (within a dataset and seed, NETLIB, OpenBLAS
# and MKL give three pairs from three outputs, and the third pair is determined
# by the other two), reference runs are reused across factors, the Annoy and
# RANN comparisons start from the same PCA, and everything comes from four
# datasets. Splitting by dataset does not remove that pairing structure.
# The numbers printed here are therefore a REFERENCE CALCULATION under an
# assumed independence model, NOT a valid confidence bound for this design.
# What the study supports without any probability model is the descriptive
# result: zero discordant pairs among the tested comparisons.
#
# N is read from the committed per-comparison CSVs, not hardcoded. The script
# also asserts that every ARI value equals 1 (within tolerance); if any
# discordance ever appears it is counted as a failure and folded into x.
#
# Output (cat to stdout; run_all.sh tees to results/logs/failure_rate_bound.log):
#   - per-source comparison counts and failure counts
#   - total N, x, and min ARI observed
#   - reference Clopper-Pearson bounds at 95% and 99% (independence model)
#   - the same calculation per dataset (no cross-dataset pooling)
# =============================================================================

source(here::here("src/R/paths.R"))

# Environmental comparison CSVs (ARI vs reference at fixed seed), both KNN
# backends. These are exactly the comparisons summarised as "3,120
# environmental comparisons" in the manuscript.
ENV_FILES <- c(
  "blas_annoy_results.csv",       # BLAS, Annoy   (360)
  "blas_exact_results.csv",       # BLAS, RANN    (360)
  "isa_annoy_results.csv",        # ISA, Annoy    (240)
  "isa_rann_results.csv",         # ISA, RANN     (240)
  "threading_annoy_results.csv",  # threading, Annoy (240)
  "threading_exact_results.csv",  # threading, RANN  (240)
  "coretype_annoy.csv",           # coretype, Annoy  (480)
  "coretype_rann.csv",            # coretype, RANN   (480)
  "host_vs_docker_annoy.csv",     # host/Docker, Annoy (240)
  "host_vs_docker_rann.csv"       # host/Docker, RANN  (240)
)

# A discordance is any comparison with ARI strictly below 1 (tolerance guards
# against float formatting). Identical clusterings give exactly 1.
ARI_TOL <- 1e-9

# Clopper-Pearson one-sided upper bound for x failures in n trials.
cp_upper <- function(x, n, conf) qbeta(conf, x + 1, n - x)

read_env <- function(fname) {
  df <- read.csv(csv_path(fname), stringsAsFactors = FALSE)
  if (!"ari" %in% names(df)) {
    stop(sprintf("%s has no 'ari' column (found: %s)",
                 fname, paste(names(df), collapse = ", ")))
  }
  if (!"dataset" %in% names(df)) {
    stop(sprintf("%s has no 'dataset' column", fname))
  }
  data.frame(
    source  = fname,
    dataset = df$dataset,
    ari     = as.numeric(df$ari),
    stringsAsFactors = FALSE
  )
}

# Optional argument: one of the larger datasets. The same reference calculation
# on its 390 + 390 comparisons of the five factors (53_large_dataset_factors.R),
# for all pairs and for the pairs whose two runs selected the same variable
# features; nothing is written, the log holds the numbers.
LARGE_ARG <- large_dataset_arg()
if (!is.null(LARGE_ARG)) {
  lf <- read.csv(csv_path(large_csv_name("large_dataset_factors", LARGE_ARG)), stringsAsFactors = FALSE)
  nfeat <- max(lf$hvg_shared)
  cat("=======================================================================\n")
  cat("DISCORDANCE COUNT AND REFERENCE BINOMIAL BOUND:", LARGE_ARG, "\n")
  cat("=======================================================================\n")
  cat("(reference calculation under an assumed independence model; the comparisons\n")
  cat(" share outputs, so these are not valid confidence bounds)\n\n")
  for (grp in c("all pairs", "pairs with the same variable features", "pairs with different variable features")) {
    sub <- switch(grp, "all pairs" = lf,
                  "pairs with the same variable features" = lf[lf$hvg_shared == nfeat, ],
                  lf[lf$hvg_shared < nfeat, ])
    if (nrow(sub) == 0) { cat(sprintf("%s: none\n\n", grp)); next }
    ari <- c(sub$ari_annoy, sub$ari_rann)
    N <- length(ari); X <- sum(ari < (1 - ARI_TOL))
    cat(sprintf("%s: N = %d comparisons (%d Annoy + %d RANN), discordant = %d, min ARI = %.6f\n",
                grp, N, nrow(sub), nrow(sub), X, min(ari)))
    for (conf in c(0.95, 0.99)) {
      ub <- cp_upper(X, N, conf)
      cat(sprintf("  %2.0f%% : p < %.4f%%\n", conf * 100, ub * 100))
    }
    cat("\n")
  }
  cat("Done.\n")
  quit(save = "no", status = 0)
}

cat("=======================================================================\n")
cat("FAILURE-RATE UPPER BOUND FROM ZERO OBSERVED DISCORDANCES\n")
cat("=======================================================================\n\n")

all_rows <- do.call(rbind, lapply(ENV_FILES, read_env))
all_rows$fail <- all_rows$ari < (1 - ARI_TOL)

cat("Per-source comparison counts (environmental, fixed seed, ARI vs reference):\n")
for (f in ENV_FILES) {
  sub <- all_rows[all_rows$source == f, ]
  cat(sprintf("  %-30s n=%4d   failures(ARI<1)=%d\n",
              f, nrow(sub), sum(sub$fail)))
}

N      <- nrow(all_rows)
X      <- sum(all_rows$fail)
minari <- min(all_rows$ari)
cat(sprintf("  %-30s n=%4d   failures=%d\n", "TOTAL", N, X))
cat(sprintf("\nMin ARI observed across all %d comparisons: %.6f\n", N, minari))

cat("\nREFERENCE CALCULATION UNDER AN ASSUMED INDEPENDENCE MODEL\n")
cat("(not a valid confidence bound for this design: comparisons share outputs)\n")
cat("One-sided upper bound on the discordance rate p if trials were independent\n")
cat(sprintf("(Clopper-Pearson exact, x = %d failures in N = %d):\n", X, N))
for (conf in c(0.95, 0.99)) {
  ub <- cp_upper(X, N, conf)
  cat(sprintf("  %2.0f%% : p < %.4f%%   (1 in %s)\n",
              conf * 100, ub * 100,
              format(round(1 / ub), big.mark = ",")))
}

# Inverse framing: how unlikely is the all-clean observation if p were large?
cat("\nExclusion of elevated failure rates (P(observe 0 in N | true p)):\n")
for (p in c(0.05, 0.01, 0.005)) {
  cat(sprintf("  if true p = %.1f%% : P(0 discordances in %d) = %.2e\n",
              p * 100, N, (1 - p)^N))
}

cat("\nSame reference calculation within each dataset (no cross-dataset pooling).\n")
cat("  Restricting to one dataset removes the between-dataset dependence only;\n")
cat("  the shared-output pairing inside a dataset remains, so these are not\n")
cat("  valid confidence bounds either:\n")
for (ds in DATASETS) {
  sub <- all_rows[all_rows$dataset == ds, ]
  if (nrow(sub) == 0) next
  ub95 <- cp_upper(sum(sub$fail), nrow(sub), 0.95)
  ub99 <- cp_upper(sum(sub$fail), nrow(sub), 0.99)
  cat(sprintf("    %-12s n=%4d  failures=%d  95%% bound: p < %.3f%%  99%% bound: p < %.3f%%\n",
              ds, nrow(sub), sum(sub$fail), ub95 * 100, ub99 * 100))
}

cat("\nDone.\n")
