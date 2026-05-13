#!/usr/bin/env Rscript
# =============================================================================
# 25_verify_blas_knn_pca.R — Verify BLAS KNN identity + PCA drift by PC range
# =============================================================================
# Two verification tests that close argumentative gaps in the BLAS analysis:
#
#   1. KNN graph identity: do different BLAS produce the exact same RANN KNN
#      graph when using dims=1:30? (Companion to 17_compare_blas_exact.R, which
#      showed ARI=1.0 but did not explicitly check the graph.)
#
#   2. PCA drift decomposition: break the PCA drift into PCs 1-30 (used for
#      clustering) vs PCs 31-50 (unused). This proves that the eigenvalue gap
#      confines BLAS-induced numerical perturbation to the high, unused PCs.
#
# BLAS: Docker NETLIB / OpenBLAS / MKL, t1, seeds 1-30, 4 datasets
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

source(here::here("src/R/paths.R"))

runs_dir   <- RUNS_DIR
datasets   <- DATASETS
seeds      <- SEEDS
blas_list  <- c("netlib", "openblas", "mkl")
blas_pairs <- combn(blas_list, 2, simplify = FALSE)

DIMS    <- 30
K_PARAM <- 20

run_id_for <- function(ds, bl, s) {
  sprintf("%s__docker_%s_t1_s%03d_v540", ds, bl, s)
}
rds_for <- function(rid) file.path(runs_dir, rid, paste0(rid, ".rds"))

cat("=======================================================================\n")
cat("BLAS VERIFICATION: KNN IDENTITY + PCA DRIFT BY PC RANGE\n")
cat("=======================================================================\n")
cat("dims=1:", DIMS, "  k=", K_PARAM, "\n\n", sep = "")

# =========================================================================
# Part 1: KNN graph identity between BLAS pairs
# =========================================================================
cat("=== PART 1: KNN GRAPH IDENTITY (RANN, dims=1:30) ===\n\n")

knn_results <- list()

for (ds in datasets) {
  cat("---", toupper(ds), "---\n")

  for (bp in blas_pairs) {
    b1 <- bp[1]; b2 <- bp[2]
    n_identical <- 0
    n_compared  <- 0

    for (s in seeds) {
      rid1 <- run_id_for(ds, b1, s)
      rid2 <- run_id_for(ds, b2, s)
      p1 <- rds_for(rid1); p2 <- rds_for(rid2)
      if (!file.exists(p1) || !file.exists(p2)) next

      obj1 <- readRDS(p1)
      obj2 <- readRDS(p2)

      # Build RANN KNN graphs using only PCs 1-30
      obj1 <- FindNeighbors(obj1, dims = 1:DIMS, k.param = K_PARAM,
                            nn.method = "rann", verbose = FALSE)
      obj2 <- FindNeighbors(obj2, dims = 1:DIMS, k.param = K_PARAM,
                            nn.method = "rann", verbose = FALSE)

      knn1 <- as.matrix(obj1@graphs$RNA_nn)
      knn2 <- as.matrix(obj2@graphs$RNA_nn)
      is_id <- identical(knn1, knn2)
      if (is_id) n_identical <- n_identical + 1
      n_compared <- n_compared + 1

      knn_results[[length(knn_results) + 1]] <- data.table(
        dataset = ds, seed = s, blas1 = b1, blas2 = b2,
        knn_identical = is_id
      )

      rm(obj1, obj2, knn1, knn2); gc(verbose = FALSE)
    }

    cat(sprintf("  %-10s vs %-10s: KNN identical %d / %d\n",
                b1, b2, n_identical, n_compared))
  }
  cat("\n")
}

knn_dt <- rbindlist(knn_results)

cat("GLOBAL KNN IDENTITY SUMMARY:\n")
for (bp in blas_pairs) {
  sub <- knn_dt[blas1 == bp[1] & blas2 == bp[2]]
  cat(sprintf("  %s vs %s: %d / %d identical (%s)\n",
              bp[1], bp[2], sum(sub$knn_identical), nrow(sub),
              ifelse(all(sub$knn_identical), "ALL IDENTICAL", "DIFFERENCES FOUND")))
}
n_total <- nrow(knn_dt)
n_id    <- sum(knn_dt$knn_identical)
cat(sprintf("\n  TOTAL: %d / %d KNN graphs identical across all BLAS pairs\n\n",
            n_id, n_total))

fwrite(knn_dt, csv_path("blas_knn_identity.csv"))
cat("Saved: results/blas_knn_identity.csv\n\n")

# =========================================================================
# Part 2: PCA drift decomposed by PC range
# =========================================================================
cat("=== PART 2: PCA DRIFT BY PC RANGE ===\n\n")

drift_results <- list()

for (ds in datasets) {
  cat("---", toupper(ds), "---\n")

  for (bp in blas_pairs) {
    b1 <- bp[1]; b2 <- bp[2]

    for (s in seeds) {
      rid1 <- run_id_for(ds, b1, s)
      rid2 <- run_id_for(ds, b2, s)
      p1 <- rds_for(rid1); p2 <- rds_for(rid2)
      if (!file.exists(p1) || !file.exists(p2)) next

      obj1 <- readRDS(p1)
      obj2 <- readRDS(p2)
      ea <- Embeddings(obj1, "pca")  # cells × 50
      eb <- Embeddings(obj2, "pca")

      # Sign alignment per component
      signs <- sign(colSums(ea * eb))
      signs[signs == 0] <- 1
      eb_aligned <- sweep(eb, 2, signs, "*")

      diff_mat <- ea - eb_aligned

      # Decompose by PC range
      for (range_label in c("PC1_30", "PC31_50")) {
        if (range_label == "PC1_30") {
          cols <- 1:30
        } else {
          cols <- 31:50
        }

        d <- diff_mat[, cols, drop = FALSE]
        max_abs  <- max(abs(d))
        frob     <- sqrt(sum(d^2))
        mean_abs <- mean(abs(d))

        # Per-PC max absolute difference
        pc_max <- apply(abs(d), 2, max)

        drift_results[[length(drift_results) + 1]] <- data.table(
          dataset    = ds,
          seed       = s,
          blas1      = b1,
          blas2      = b2,
          pc_range   = range_label,
          max_abs    = max_abs,
          frob       = frob,
          mean_abs   = mean_abs,
          worst_pc   = cols[which.max(pc_max)],
          worst_pc_max = max(pc_max)
        )
      }

      rm(obj1, obj2, ea, eb, eb_aligned, diff_mat); gc(verbose = FALSE)
    }

    # Summary for this pair
    sub_lo <- rbindlist(drift_results[sapply(drift_results, function(r)
      r$dataset[1] == ds & r$blas1[1] == b1 & r$blas2[1] == b2 & r$pc_range[1] == "PC1_30")])
    sub_hi <- rbindlist(drift_results[sapply(drift_results, function(r)
      r$dataset[1] == ds & r$blas1[1] == b1 & r$blas2[1] == b2 & r$pc_range[1] == "PC31_50")])

    if (nrow(sub_lo) > 0 && nrow(sub_hi) > 0) {
      cat(sprintf("  %s vs %s (n=%d):\n", b1, b2, nrow(sub_lo)))
      cat(sprintf("    PC 1-30:  max|Δ|=%s  mean Frob=%s  worst PC=%d\n",
                  format(max(sub_lo$max_abs), digits = 3, scientific = TRUE),
                  format(mean(sub_lo$frob), digits = 3, scientific = TRUE),
                  sub_lo$worst_pc[which.max(sub_lo$max_abs)]))
      cat(sprintf("    PC 31-50: max|Δ|=%s  mean Frob=%s  worst PC=%d\n",
                  format(max(sub_hi$max_abs), digits = 3, scientific = TRUE),
                  format(mean(sub_hi$frob), digits = 3, scientific = TRUE),
                  sub_hi$worst_pc[which.max(sub_hi$max_abs)]))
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
  cat(sprintf("%s (all datasets, all BLAS pairs, n=%d):\n", range_label, nrow(sub)))
  cat(sprintf("  max|Δ|:    max=%s  median=%s\n",
              format(max(sub$max_abs), digits = 3, scientific = TRUE),
              format(median(sub$max_abs), digits = 3, scientific = TRUE)))
  cat(sprintf("  Frobenius: max=%s  median=%s\n",
              format(max(sub$frob), digits = 3, scientific = TRUE),
              format(median(sub$frob), digits = 3, scientific = TRUE)))
  cat(sprintf("  mean|Δ|:   max=%s  median=%s\n",
              format(max(sub$mean_abs), digits = 3, scientific = TRUE),
              format(median(sub$mean_abs), digits = 3, scientific = TRUE)))
  cat("\n")
}

# Ratio: how much larger is PC31-50 drift vs PC1-30?
ratio_dt <- drift_dt[, .(max_abs = max_abs[1]), by = .(dataset, seed, blas1, blas2, pc_range)]
ratio_wide <- dcast(ratio_dt, dataset + seed + blas1 + blas2 ~ pc_range, value.var = "max_abs")
ratio_wide[, ratio := PC31_50 / PC1_30]
cat(sprintf("Drift ratio (PC31-50 / PC1-30): median=%.0f  min=%.0f  max=%.0f\n",
            median(ratio_wide$ratio, na.rm = TRUE),
            min(ratio_wide$ratio, na.rm = TRUE),
            max(ratio_wide$ratio, na.rm = TRUE)))

fwrite(drift_dt, csv_path("blas_pca_drift_by_range.csv"))
cat("\nSaved: results/blas_pca_drift_by_range.csv\n")

cat("\nDone.\n")
