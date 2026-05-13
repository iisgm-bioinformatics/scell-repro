#!/usr/bin/env Rscript
# =============================================================================
# 27_verify_threading_knn_pca.R — Verify threading KNN identity + PCA drift
#                                  by PC range
# =============================================================================
# Mirror of 25_verify_blas_knn_pca.R but for the threading factor.
# Ensures consistency: every factor gets the same level of verification.
#
#   1. KNN graph identity: does changing thread count (t1 vs t2/t4)
#      produce the exact same RANN KNN graph when using dims=1:30?
#
#   2. PCA drift decomposition: PCs 1-30 (used) vs PCs 31-50 (unused).
#
# BLAS: OpenBLAS-openmp Docker, 4 datasets, 30 seeds
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

source(here::here("src/R/paths.R"))

runs_dir      <- RUNS_DIR
datasets      <- DATASETS
seeds         <- SEEDS
thread_counts <- c(2, 4)
ref_threads   <- 1

DIMS    <- 30
K_PARAM <- 20

run_id_for <- function(ds, tc, s) {
  sprintf("%s__docker_openblas_t%d_s%03d_v540", ds, tc, s)
}
rds_for <- function(rid) file.path(runs_dir, rid, paste0(rid, ".rds"))

cat("=======================================================================\n")
cat("THREADING VERIFICATION: KNN IDENTITY + PCA DRIFT BY PC RANGE\n")
cat("=======================================================================\n")
cat("dims=1:", DIMS, "  k=", K_PARAM, "\n\n", sep = "")

# =========================================================================
# Part 1: KNN graph identity between thread counts
# =========================================================================
cat("=== PART 1: KNN GRAPH IDENTITY (RANN, dims=1:30) ===\n\n")

knn_results <- list()

for (ds in datasets) {
  cat("---", toupper(ds), "---\n")

  for (tc in thread_counts) {
    n_identical <- 0
    n_compared  <- 0

    for (s in seeds) {
      rid_ref  <- run_id_for(ds, ref_threads, s)
      rid_test <- run_id_for(ds, tc, s)
      p_ref  <- rds_for(rid_ref)
      p_test <- rds_for(rid_test)
      if (!file.exists(p_ref) || !file.exists(p_test)) next

      obj_ref  <- readRDS(p_ref)
      obj_test <- readRDS(p_test)

      obj_ref  <- FindNeighbors(obj_ref,  dims = 1:DIMS, k.param = K_PARAM,
                                nn.method = "rann", verbose = FALSE)
      obj_test <- FindNeighbors(obj_test, dims = 1:DIMS, k.param = K_PARAM,
                                nn.method = "rann", verbose = FALSE)

      knn_ref  <- as.matrix(obj_ref@graphs$RNA_nn)
      knn_test <- as.matrix(obj_test@graphs$RNA_nn)
      is_id <- identical(knn_ref, knn_test)
      if (is_id) n_identical <- n_identical + 1
      n_compared <- n_compared + 1

      knn_results[[length(knn_results) + 1]] <- data.table(
        dataset = ds, seed = s, threads = tc, knn_identical = is_id
      )

      rm(obj_ref, obj_test, knn_ref, knn_test); gc(verbose = FALSE)
    }

    cat(sprintf("  t1 vs t%-2d: KNN identical %d / %d\n",
                tc, n_identical, n_compared))
  }
  cat("\n")
}

knn_dt <- rbindlist(knn_results)

cat("GLOBAL KNN IDENTITY SUMMARY:\n")
for (tc in thread_counts) {
  sub <- knn_dt[threads == tc]
  cat(sprintf("  t1 vs t%d: %d / %d identical (%s)\n",
              tc, sum(sub$knn_identical), nrow(sub),
              ifelse(all(sub$knn_identical), "ALL IDENTICAL", "DIFFERENCES FOUND")))
}
n_total <- nrow(knn_dt)
n_id    <- sum(knn_dt$knn_identical)
cat(sprintf("\n  TOTAL: %d / %d KNN graphs identical across all thread counts\n\n",
            n_id, n_total))

fwrite(knn_dt, csv_path("threading_knn_identity.csv"))
cat("Saved: results/threading_knn_identity.csv\n\n")

# =========================================================================
# Part 2: PCA drift decomposed by PC range
# =========================================================================
cat("=== PART 2: PCA DRIFT BY PC RANGE ===\n\n")

drift_results <- list()

for (ds in datasets) {
  cat("---", toupper(ds), "---\n")

  for (tc in thread_counts) {
    for (s in seeds) {
      rid_ref  <- run_id_for(ds, ref_threads, s)
      rid_test <- run_id_for(ds, tc, s)
      p_ref  <- rds_for(rid_ref)
      p_test <- rds_for(rid_test)
      if (!file.exists(p_ref) || !file.exists(p_test)) next

      obj_ref  <- readRDS(p_ref)
      obj_test <- readRDS(p_test)
      ea <- Embeddings(obj_ref, "pca")
      eb <- Embeddings(obj_test, "pca")

      signs <- sign(colSums(ea * eb))
      signs[signs == 0] <- 1
      eb_aligned <- sweep(eb, 2, signs, "*")
      diff_mat <- ea - eb_aligned

      for (range_label in c("PC1_30", "PC31_50")) {
        cols <- if (range_label == "PC1_30") 1:30 else 31:50
        d <- diff_mat[, cols, drop = FALSE]
        pc_max <- apply(abs(d), 2, max)

        drift_results[[length(drift_results) + 1]] <- data.table(
          dataset    = ds,
          seed       = s,
          threads    = tc,
          pc_range   = range_label,
          max_abs    = max(abs(d)),
          frob       = sqrt(sum(d^2)),
          mean_abs   = mean(abs(d)),
          worst_pc   = cols[which.max(pc_max)],
          worst_pc_max = max(pc_max)
        )
      }

      rm(obj_ref, obj_test, ea, eb, eb_aligned, diff_mat); gc(verbose = FALSE)
    }

    sub_lo <- rbindlist(drift_results[sapply(drift_results, function(r)
      r$dataset[1] == ds & r$threads[1] == tc & r$pc_range[1] == "PC1_30")])
    sub_hi <- rbindlist(drift_results[sapply(drift_results, function(r)
      r$dataset[1] == ds & r$threads[1] == tc & r$pc_range[1] == "PC31_50")])

    if (nrow(sub_lo) > 0 && nrow(sub_hi) > 0) {
      cat(sprintf("  t1 vs t%d (n=%d):\n", tc, nrow(sub_lo)))
      cat(sprintf("    PC 1-30:  max|Δ|=%s  mean Frob=%s\n",
                  format(max(sub_lo$max_abs), digits = 3, scientific = TRUE),
                  format(mean(sub_lo$frob), digits = 3, scientific = TRUE)))
      cat(sprintf("    PC 31-50: max|Δ|=%s  mean Frob=%s\n",
                  format(max(sub_hi$max_abs), digits = 3, scientific = TRUE),
                  format(mean(sub_hi$frob), digits = 3, scientific = TRUE)))
    }
  }
  cat("\n")
}

drift_dt <- rbindlist(drift_results)

cat("=======================================================================\n")
cat("GLOBAL PCA DRIFT SUMMARY\n")
cat("=======================================================================\n\n")

for (range_label in c("PC1_30", "PC31_50")) {
  sub <- drift_dt[pc_range == range_label]
  cat(sprintf("%s (all datasets, all thread counts, n=%d):\n", range_label, nrow(sub)))
  cat(sprintf("  max|Δ|:    max=%s  median=%s\n",
              format(max(sub$max_abs), digits = 3, scientific = TRUE),
              format(median(sub$max_abs), digits = 3, scientific = TRUE)))
  cat(sprintf("  Frobenius: max=%s  median=%s\n",
              format(max(sub$frob), digits = 3, scientific = TRUE),
              format(median(sub$frob), digits = 3, scientific = TRUE)))
  cat("\n")
}

ratio_dt <- drift_dt[, .(max_abs = max_abs[1]), by = .(dataset, seed, threads, pc_range)]
ratio_wide <- dcast(ratio_dt, dataset + seed + threads ~ pc_range, value.var = "max_abs")
ratio_wide[, ratio := PC31_50 / PC1_30]
cat(sprintf("Drift ratio (PC31-50 / PC1-30): median=%.0f  min=%.0f  max=%.0f\n",
            median(ratio_wide$ratio, na.rm = TRUE),
            min(ratio_wide$ratio, na.rm = TRUE),
            max(ratio_wide$ratio, na.rm = TRUE)))

fwrite(drift_dt, csv_path("threading_pca_drift_by_range.csv"))
cat("\nSaved: results/threading_pca_drift_by_range.csv\n")

cat("\nDone.\n")
