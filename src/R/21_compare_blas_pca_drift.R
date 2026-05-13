#!/usr/bin/env Rscript
# =============================================================================
# 21_compare_blas_pca_drift.R — Numerical PCA drift across BLAS pairs
# =============================================================================
# Companion to 10_compare_blas_annoy.R (Annoy clustering ARI) and
# 17_compare_blas_exact.R (RANN clustering ARI). Those report whether the
# clustering output changes between BLAS implementations; they do NOT report
# whether the PCA embedding itself changes.
#
# The key narrative point of the paper depends on this script: with default
# Annoy KNN, BLAS-induced numerical drift in PCA exists but is invisible
# downstream because Annoy's random hyperplane partitioning + fixed seed +
# 50 trees absorb borderline reassignments. We need to characterize the
# drift directly to make that argument.
#
# Metrics per (dataset × BLAS pair × seed):
#   - raw max |Δ|: dominated by per-component sign flips (uninformative)
#   - sign-aligned max |Δ| / Frobenius: real drift after sign reconciliation
#   - number of PCs that flip sign per paired run
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(Seurat)
})

# --- Config ---
source(here::here("src/R/paths.R"))

runs_dir   <- RUNS_DIR
datasets   <- DATASETS
seeds      <- SEEDS
blas_list  <- c("netlib", "openblas", "mkl")
blas_pairs <- combn(blas_list, 2, simplify = FALSE)
out_csv    <- csv_path("blas_pca_drift.csv")

cat("=======================================================================\n")
cat("BLAS — PCA EMBEDDING DRIFT\n")
cat("Docker, t1, OpenBLAS-openmp / NETLIB / MKL\n")
cat("=======================================================================\n\n")

results <- list()

for (ds in datasets) {
  cat("===", toupper(ds), "===\n")

  for (bp in blas_pairs) {
    b1 <- bp[1]
    b2 <- bp[2]

    raw_max      <- numeric(0)
    aligned_max  <- numeric(0)
    aligned_frob <- numeric(0)
    flips        <- numeric(0)
    n_compared   <- 0

    for (s in seeds) {
      sp  <- sprintf("%03d", s)
      r1  <- paste0(ds, "__docker_", b1, "_t1_s", sp, "_v540")
      r2  <- paste0(ds, "__docker_", b2, "_t1_s", sp, "_v540")
      p1  <- file.path(runs_dir, r1, paste0(r1, ".rds"))
      p2  <- file.path(runs_dir, r2, paste0(r2, ".rds"))

      if (!file.exists(p1) || !file.exists(p2)) next

      a <- readRDS(p1)
      b <- readRDS(p2)
      ea <- Embeddings(a, "pca")
      eb <- Embeddings(b, "pca")

      # Per-component sign alignment
      signs <- sign(colSums(ea * eb))
      signs[signs == 0] <- 1
      eb_aligned <- sweep(eb, 2, signs, "*")

      raw_max      <- c(raw_max,      max(abs(ea - eb)))
      aligned_max  <- c(aligned_max,  max(abs(ea - eb_aligned)))
      aligned_frob <- c(aligned_frob, sqrt(sum((ea - eb_aligned)^2)))
      flips        <- c(flips,        sum(signs == -1))
      n_compared   <- n_compared + 1

      results[[length(results) + 1]] <- data.table(
        dataset      = ds,
        seed         = s,
        blas1        = b1,
        blas2        = b2,
        raw_max      = max(abs(ea - eb)),
        aligned_max  = max(abs(ea - eb_aligned)),
        aligned_frob = sqrt(sum((ea - eb_aligned)^2)),
        n_pc_flipped = sum(signs == -1)
      )

      rm(a, b, ea, eb, eb_aligned)
      invisible(gc(verbose = FALSE))
    }

    if (n_compared == 0) {
      cat(sprintf("  %-10s vs %-10s: no paired runs found\n", b1, b2))
      next
    }

    cat(sprintf(
      paste0("  %-10s vs %-10s (n=%d): ",
             "raw max|Δ|=%s | aligned max|Δ|=%s | aligned Frob mean=%s max=%s | ",
             "PCs flipped (of 50): mean=%.1f range=[%d, %d]\n"),
      b1, b2, n_compared,
      format(max(raw_max),         digits = 3, scientific = TRUE),
      format(max(aligned_max),     digits = 3, scientific = TRUE),
      format(mean(aligned_frob),   digits = 3, scientific = TRUE),
      format(max(aligned_frob),    digits = 3, scientific = TRUE),
      mean(flips), min(flips), max(flips)
    ))
  }
  cat("\n")
}

if (length(results) > 0) {
  res_dt <- rbindlist(results)

  cat("=======================================================================\n")
  cat("GLOBAL SUMMARY\n")
  cat("=======================================================================\n\n")

  for (bp in blas_pairs) {
    sub <- res_dt[blas1 == bp[1] & blas2 == bp[2]]
    if (nrow(sub) == 0) next
    cat(sprintf("  %s vs %s (all datasets, n=%d):\n", bp[1], bp[2], nrow(sub)))
    cat(sprintf("    raw max|Δ|        max=%s\n",
                format(max(sub$raw_max),     digits = 3, scientific = TRUE)))
    cat(sprintf("    aligned max|Δ|    max=%s\n",
                format(max(sub$aligned_max), digits = 3, scientific = TRUE)))
    cat(sprintf("    aligned Frobenius mean=%s max=%s\n",
                format(mean(sub$aligned_frob), digits = 3, scientific = TRUE),
                format(max(sub$aligned_frob),  digits = 3, scientific = TRUE)))
    cat(sprintf("    PC sign flips     mean=%.1f range=[%d, %d]\n",
                mean(sub$n_pc_flipped), min(sub$n_pc_flipped), max(sub$n_pc_flipped)))
    cat("\n")
  }

  fwrite(res_dt, out_csv)
  cat("Per-pair results saved to:", out_csv, "\n")
}

cat("\nDone.\n")
