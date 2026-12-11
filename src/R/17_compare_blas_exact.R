#!/usr/bin/env Rscript
# =============================================================================
# 17_compare_blas_exact.R — BLAS comparison using EXACT KNN (RANN)
# =============================================================================
# Re-clusters every BLAS-paired run with RANN (exact KD-tree) to rule out any
# Annoy (approximate) interaction with BLAS-induced numerical drift. Covers
# all three BLAS pairs: netlib-openblas, netlib-mkl, openblas-mkl.
# 3 pairs x 4 datasets x 30 seeds = 360 comparisons.
# =============================================================================

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
  library(Seurat)
})

source(here::here("src/R/paths.R"))
source(here::here("src/R/utils/recluster.R"))
source(here::here("src/R/utils/metrics.R"))

datasets  <- DATASETS
seeds     <- SEEDS
blas_list <- BLAS_LIBS
blas_pairs <- combn(blas_list, 2, simplify = FALSE)


align_and_count_diff <- function(cl1, cl2) {
  tab <- table(cl2, cl1)
  mapping <- colnames(tab)[apply(tab, 1, which.max)]
  names(mapping) <- rownames(tab)
  cl2_aligned <- mapping[cl2]
  sum(cl1 != cl2_aligned)
}

cat("=======================================================================\n")
cat("BLAS EFFECT WITH EXACT KNN (RANN, not Annoy) — ALL 3 PAIRS\n")
cat("=======================================================================\n\n")

results <- list()

for (ds in datasets) {
  cat("===", toupper(ds), "===\n\n")

  for (pair in blas_pairs) {
    ref_blas  <- pair[1]
    test_blas <- pair[2]

    ari_vals <- numeric(0)
    n_diff_vals <- numeric(0)
    cl_count_match <- 0
    n_compared <- 0

    for (s in seeds) {
      sp <- sprintf("%03d", s)
      rid_ref  <- paste0(ds, "__docker_", ref_blas, "_t1_s", sp, "_v540")
      rid_test <- paste0(ds, "__docker_", test_blas, "_t1_s", sp, "_v540")

      rds_ref  <- run_rds(rid_ref)
      rds_test <- run_rds(rid_test)

      if (!file.exists(rds_ref) || !file.exists(rds_test)) next

      obj_ref  <- readRDS(rds_ref)
      obj_test <- readRDS(rds_test)

      obj_ref_x  <- recluster(obj_ref, s)
      obj_test_x <- recluster(obj_test, s)

      cl_ref  <- as.character(obj_ref_x$seurat_clusters)
      cl_test <- as.character(obj_test_x$seurat_clusters)

      ari <- adjustedRandIndex(cl_ref, cl_test)
      nd  <- align_and_count_diff(cl_ref, cl_test)

      n_clu_ref  <- length(unique(cl_ref))
      n_clu_test <- length(unique(cl_test))
      if (n_clu_ref == n_clu_test) cl_count_match <- cl_count_match + 1

      ari_vals <- c(ari_vals, ari)
      n_diff_vals <- c(n_diff_vals, nd)
      n_compared <- n_compared + 1

      results[[length(results) + 1]] <- data.table(
        dataset = ds, seed = s,
        ref_blas = ref_blas, test_blas = test_blas,
        ari = ari, n_diff = nd, n_cl_ref = n_clu_ref, n_cl_test = n_clu_test
      )

      rm(obj_ref, obj_test, obj_ref_x, obj_test_x)
      gc(verbose = FALSE)
    }

    total_cells <- {
      sp1 <- sprintf("%03d", seeds[1])
      rid1 <- paste0(ds, "__docker_", ref_blas, "_t1_s", sp1, "_v540")
      ncol(readRDS(run_rds(rid1)))
    }

    cat(sprintf("  %s vs %s (%d seeds, EXACT KNN):\n",
                toupper(ref_blas), toupper(test_blas), n_compared))
    if (n_compared > 0) {
      cat(sprintf("    ARI:     mean=%.6f  min=%.6f  max=%.6f\n",
                  mean(ari_vals), min(ari_vals), max(ari_vals)))
      cat(sprintf("    Same cluster count: %d/%d\n", cl_count_match, n_compared))
      cat(sprintf("    Cells differing (label-aligned): mean=%.1f  max=%d  (%.2f%% of %d)\n",
                  mean(n_diff_vals), max(n_diff_vals),
                  100 * max(n_diff_vals) / total_cells, total_cells))
    }
    cat("\n")
  }
}

if (length(results) > 0) {
  res_dt <- rbindlist(results)
  cat("=======================================================================\n")
  cat("GLOBAL SUMMARY (EXACT KNN) — per pair across all datasets\n")
  cat("=======================================================================\n\n")

  for (pair in blas_pairs) {
    rb <- pair[1]; tb <- pair[2]
    sub <- res_dt[ref_blas == rb & test_blas == tb]
    cat(sprintf("%s vs %s (all datasets, n=%d):\n",
                toupper(rb), toupper(tb), nrow(sub)))
    cat(sprintf("  ARI:     mean=%.6f  min=%.6f  max=%.6f\n",
                mean(sub$ari), min(sub$ari), max(sub$ari)))
    cat(sprintf("  Perfect (ARI=1): %d/%d\n", sum(sub$ari == 1), nrow(sub)))
    cat(sprintf("  Cells differing: mean=%.1f  max=%d\n",
                mean(sub$n_diff), max(sub$n_diff)))
    cat("\n")
  }

  cat("=======================================================================\n")
  cat(sprintf("OVERALL: %d/%d comparisons with ARI=1.0\n",
              sum(res_dt$ari == 1), nrow(res_dt)))
  cat("=======================================================================\n\n")

  fwrite(res_dt, csv_path("blas_exact_results.csv"))
  cat("Results saved to: results/blas_exact_results.csv\n")
}

cat("\nDone.\n")
