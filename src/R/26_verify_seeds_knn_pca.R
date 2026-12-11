#!/usr/bin/env Rscript
# =============================================================================
# 26_verify_seeds_knn_pca.R — Verify seed KNN identity + PCA drift by PC range
# =============================================================================
# Parallel to 25_verify_blas_knn_pca.R, for the seed-variability grid.
#
# Two verification tests:
#
#   1. KNN graph identity: do different seeds produce the exact same RANN KNN
#      graph when using dims=1:30? (Companion check to 22_compare_seeds_exact,
#      which reported 29/29 identical per dataset vs seed 1.)
#
#   2. PCA drift decomposition: break the seed-driven PCA drift into PCs 1-30
#      (used for clustering) vs PCs 31-50 (unused). Establishes that irlba's
#      random starting vector — like BLAS perturbation — produces drift that
#      is confined to high, near-degenerate PCs by the same eigenvalue-gap
#      mechanism.
#
# Fixed: BLAS=NETLIB docker, threads=1. Reference: seed 1.
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

source(here::here("src/R/paths.R"))
source(here::here("src/R/utils/metrics.R"))

# Optional argument: one of the larger datasets (outputs with suffix _<dataset>).
LARGE_ARG <- large_dataset_arg()
datasets <- if (is.null(LARGE_ARG)) DATASETS else LARGE_ARG
SUFFIX   <- if (is.null(LARGE_ARG)) "" else paste0("_", LARGE_ARG)
seeds    <- 2:30        # compared against reference seed 1; full grid via SEEDS
blas     <- "netlib"
env      <- "docker"

DIMS    <- PIPE_DIMS
K_PARAM <- PIPE_K_PARAM

# Form in which two neighbour graphs are compared. A dense matrix for the
# full-grid datasets; for a larger dataset the dense form of a cells x cells
# graph does not fit in memory (about 35 GB), so the sparse representation
# (dimensions, row indices, column pointers, values) is compared instead.
graph_key <- function(g) {
  if (is.null(LARGE_ARG)) as.matrix(g) else list(dim(g), g@i, g@p, g@x)
}

run_id_for <- function(ds, s) {
  sprintf("%s__%s_%s_t1_s%03d_v540", ds, env, blas, s)
}

cat("=======================================================================\n")
cat("SEED VERIFICATION: KNN IDENTITY + PCA DRIFT BY PC RANGE\n")
cat("=======================================================================\n")
cat("BLAS=NETLIB docker t1 | reference seed: 1 | dims=1:", DIMS,
    "  k=", K_PARAM, "\n\n", sep = "")

# =========================================================================
# Part 1: KNN graph identity between seed pairs (each seed vs seed 1)
# =========================================================================
cat("=== PART 1: KNN GRAPH IDENTITY (RANN, dims=1:30) ===\n\n")

knn_results <- list()

for (ds in datasets) {
  cat("---", toupper(ds), "---\n")

  rid_ref <- run_id_for(ds, 1)
  p_ref   <- run_rds(rid_ref)
  if (!file.exists(p_ref)) {
    cat("  MISSING reference:", rid_ref, "\n")
    next
  }
  obj_ref <- readRDS(p_ref)
  obj_ref <- FindNeighbors(obj_ref, dims = 1:DIMS, k.param = K_PARAM,
                           nn.method = "rann", verbose = FALSE)
  knn_ref <- graph_key(obj_ref@graphs$RNA_nn)

  n_identical <- 0
  n_compared  <- 0

  for (s in seeds) {
    rid <- run_id_for(ds, s)
    p   <- run_rds(rid)
    if (!file.exists(p)) next

    obj <- readRDS(p)
    obj <- FindNeighbors(obj, dims = 1:DIMS, k.param = K_PARAM,
                         nn.method = "rann", verbose = FALSE)
    knn <- graph_key(obj@graphs$RNA_nn)
    is_id <- identical(knn_ref, knn)
    if (is_id) n_identical <- n_identical + 1
    n_compared <- n_compared + 1

    knn_results[[length(knn_results) + 1]] <- data.table(
      dataset = ds, seed = s, knn_identical = is_id
    )

    rm(obj, knn); gc(verbose = FALSE)
  }

  cat(sprintf("  KNN identical vs seed 1: %d / %d\n\n",
              n_identical, n_compared))

  rm(obj_ref, knn_ref); gc(verbose = FALSE)
}

knn_dt <- rbindlist(knn_results)

cat("GLOBAL KNN IDENTITY SUMMARY:\n")
for (ds in datasets) {
  sub <- knn_dt[dataset == ds]
  cat(sprintf("  %-12s : %d / %d identical\n",
              ds, sum(sub$knn_identical), nrow(sub)))
}
cat(sprintf("\n  TOTAL: %d / %d KNN graphs identical across all datasets\n\n",
            sum(knn_dt$knn_identical), nrow(knn_dt)))

fwrite(knn_dt, csv_path(sprintf("seeds_knn_identity%s.csv", SUFFIX)))
cat(sprintf("Saved: results/seeds_knn_identity%s.csv\n\n", SUFFIX))

# =========================================================================
# Part 2: PCA drift decomposed by PC range (each seed vs seed 1)
# =========================================================================
cat("=== PART 2: PCA DRIFT BY PC RANGE ===\n\n")

drift_results <- list()

for (ds in datasets) {
  cat("---", toupper(ds), "---\n")

  rid_ref <- run_id_for(ds, 1)
  p_ref   <- run_rds(rid_ref)
  if (!file.exists(p_ref)) {
    cat("  MISSING reference:", rid_ref, "\n")
    next
  }
  obj_ref <- readRDS(p_ref)
  ea <- Embeddings(obj_ref, "pca")  # cells × 50

  for (s in seeds) {
    rid <- run_id_for(ds, s)
    p   <- run_rds(rid)
    if (!file.exists(p)) next

    obj <- readRDS(p)
    eb <- Embeddings(obj, "pca")

    # Sign alignment per component
    signs <- pc_signs(ea, eb)
    eb_aligned <- sweep(eb, 2, signs, "*")

    diff_mat <- ea - eb_aligned

    for (range_label in c("PC1_30", "PC31_50")) {
      cols <- if (range_label == "PC1_30") 1:30 else 31:50
      d <- diff_mat[, cols, drop = FALSE]
      pc_max <- apply(abs(d), 2, max)

      drift_results[[length(drift_results) + 1]] <- data.table(
        dataset      = ds,
        seed         = s,
        pc_range     = range_label,
        max_abs      = max(abs(d)),
        frob         = sqrt(sum(d^2)),
        mean_abs     = mean(abs(d)),
        worst_pc     = cols[which.max(pc_max)],
        worst_pc_max = max(pc_max)
      )
    }

    rm(obj, eb, eb_aligned, diff_mat); gc(verbose = FALSE)
  }

  sub_lo <- rbindlist(drift_results[sapply(drift_results, function(r)
    r$dataset[1] == ds & r$pc_range[1] == "PC1_30")])
  sub_hi <- rbindlist(drift_results[sapply(drift_results, function(r)
    r$dataset[1] == ds & r$pc_range[1] == "PC31_50")])

  if (nrow(sub_lo) > 0 && nrow(sub_hi) > 0) {
    cat(sprintf("  n=%d seed comparisons\n", nrow(sub_lo)))
    cat(sprintf("    PC 1-30:  max|Δ|=%s  mean Frob=%s  worst PC=%d\n",
                format(max(sub_lo$max_abs), digits = 3, scientific = TRUE),
                format(mean(sub_lo$frob), digits = 3, scientific = TRUE),
                sub_lo$worst_pc[which.max(sub_lo$max_abs)]))
    cat(sprintf("    PC 31-50: max|Δ|=%s  mean Frob=%s  worst PC=%d\n",
                format(max(sub_hi$max_abs), digits = 3, scientific = TRUE),
                format(mean(sub_hi$frob), digits = 3, scientific = TRUE),
                sub_hi$worst_pc[which.max(sub_hi$max_abs)]))
  }
  cat("\n")

  rm(obj_ref, ea); gc(verbose = FALSE)
}

drift_dt <- rbindlist(drift_results)

cat("=======================================================================\n")
cat("GLOBAL PCA DRIFT SUMMARY\n")
cat("=======================================================================\n\n")

for (range_label in c("PC1_30", "PC31_50")) {
  sub <- drift_dt[pc_range == range_label]
  cat(sprintf("%s (all datasets, n=%d):\n", range_label, nrow(sub)))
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

ratio_dt <- drift_dt[, .(max_abs = max_abs[1]), by = .(dataset, seed, pc_range)]
ratio_wide <- dcast(ratio_dt, dataset + seed ~ pc_range, value.var = "max_abs")
ratio_wide[, ratio := PC31_50 / PC1_30]
cat(sprintf("Drift ratio (PC31-50 / PC1-30): median=%.0f  min=%.0f  max=%.0f\n",
            median(ratio_wide$ratio, na.rm = TRUE),
            min(ratio_wide$ratio, na.rm = TRUE),
            max(ratio_wide$ratio, na.rm = TRUE)))

fwrite(drift_dt, csv_path(sprintf("seeds_pca_drift_by_range%s.csv", SUFFIX)))
cat(sprintf("\nSaved: results/seeds_pca_drift_by_range%s.csv\n", SUFFIX))

cat("\nDone.\n")
