#!/usr/bin/env Rscript
# =============================================================================
# 32_verify_coretype_knn_pca.R — Coretype KNN identity + PCA drift by PC range
# =============================================================================
# Two verification tests that close the remaining argumentative gap in the
# coretype analysis (parallel to 25/26/27/28 for BLAS/seeds/threading/ISA):
#
#   1. KNN graph identity: do different OPENBLAS_CORETYPE kernels produce the
#      exact same RANN KNN graph when using dims=1:30? (Companion to
#      23_compare_coretype.R, which shows RANN ARI=1.0 but does not verify
#      graph identity for every seed.)
#
#   2. PCA drift decomposition: break the PCA drift into PCs 1-30 (used for
#      clustering) vs PCs 31-50 (unused) across all 480 comparisons. Extends
#      23_compare_coretype.R, which computed the per-PC breakdown only for
#      seed 1 (16 rows).
#
# Coretypes: PRESCOTT, NEHALEM, HASWELL, ZEN vs native SKYLAKEX.
# Seeds 1-30, 4 datasets.
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

source(here::here("src/R/paths.R"))
source(here::here("src/R/utils/metrics.R"))

datasets  <- DATASETS
seeds     <- SEEDS
coretypes <- c("prescott", "nehalem", "haswell", "zen")
ref_ct    <- "native"   # existing OpenBLAS runs (auto-detected SKYLAKEX)

DIMS    <- PIPE_DIMS
K_PARAM <- PIPE_K_PARAM

run_id_for <- function(ds, ct, s) {
  if (ct == "native") {
    sprintf("%s__docker_openblas_t1_s%03d_v540", ds, s)
  } else {
    sprintf("%s__docker_openblas_%s_t1_s%03d_v540", ds, ct, s)
  }
}

cat("=======================================================================\n")
cat("CORETYPE VERIFICATION: KNN IDENTITY + PCA DRIFT BY PC RANGE\n")
cat("Reference coretype: SKYLAKEX (native OpenBLAS runs)\n")
cat("=======================================================================\n")
cat("dims=1:", DIMS, "  k=", K_PARAM, "\n\n", sep = "")

# =========================================================================
# Part 1: KNN graph identity between coretype pairs
# =========================================================================
cat("=== PART 1: KNN GRAPH IDENTITY (RANN, dims=1:30) ===\n\n")

knn_results <- list()

for (ds in datasets) {
  cat("---", toupper(ds), "---\n")

  for (ct in coretypes) {
    n_identical <- 0
    n_compared  <- 0

    for (s in seeds) {
      rid_ref <- run_id_for(ds, ref_ct, s)
      rid_ct  <- run_id_for(ds, ct, s)
      p_ref <- run_rds(rid_ref); p_ct <- run_rds(rid_ct)
      if (!file.exists(p_ref) || !file.exists(p_ct)) {
        cat(sprintf("  MISSING: seed %d (%s or %s)\n", s,
                    ifelse(!file.exists(p_ref), rid_ref, ""),
                    ifelse(!file.exists(p_ct), rid_ct, "")))
        next
      }

      obj_ref <- readRDS(p_ref)
      obj_ct  <- readRDS(p_ct)

      # Build RANN KNN graphs using only PCs 1-30
      obj_ref <- FindNeighbors(obj_ref, dims = 1:DIMS, k.param = K_PARAM,
                               nn.method = "rann", verbose = FALSE)
      obj_ct  <- FindNeighbors(obj_ct,  dims = 1:DIMS, k.param = K_PARAM,
                               nn.method = "rann", verbose = FALSE)

      knn_ref <- as.matrix(obj_ref@graphs$RNA_nn)
      knn_ct  <- as.matrix(obj_ct@graphs$RNA_nn)
      is_id <- identical(knn_ref, knn_ct)
      if (is_id) n_identical <- n_identical + 1
      n_compared <- n_compared + 1

      knn_results[[length(knn_results) + 1]] <- data.table(
        dataset = ds, seed = s,
        ref = ref_ct, coretype = ct,
        knn_identical = is_id
      )

      rm(obj_ref, obj_ct, knn_ref, knn_ct); gc(verbose = FALSE)
    }

    cat(sprintf("  %-8s vs %-8s: KNN identical %d / %d\n",
                ref_ct, ct, n_identical, n_compared))
  }
  cat("\n")
}

knn_dt <- rbindlist(knn_results)

cat("GLOBAL KNN IDENTITY SUMMARY:\n")
for (ct in coretypes) {
  sub <- knn_dt[coretype == ct]
  cat(sprintf("  %s vs %s: %d / %d identical (%s)\n",
              ref_ct, ct, sum(sub$knn_identical), nrow(sub),
              ifelse(all(sub$knn_identical), "ALL IDENTICAL", "DIFFERENCES FOUND")))
}
n_total <- nrow(knn_dt)
n_id    <- sum(knn_dt$knn_identical)
cat(sprintf("\n  TOTAL: %d / %d KNN graphs identical across all coretypes\n\n",
            n_id, n_total))

fwrite(knn_dt, csv_path("coretype_knn_identity.csv"))
cat("Saved: results/coretype_knn_identity.csv\n\n")

# =========================================================================
# Part 2: PCA drift decomposed by PC range
# =========================================================================
cat("=== PART 2: PCA DRIFT BY PC RANGE ===\n\n")

drift_results <- list()

for (ds in datasets) {
  cat("---", toupper(ds), "---\n")

  for (ct in coretypes) {
    for (s in seeds) {
      rid_ref <- run_id_for(ds, ref_ct, s)
      rid_ct  <- run_id_for(ds, ct, s)
      p_ref <- run_rds(rid_ref); p_ct <- run_rds(rid_ct)
      if (!file.exists(p_ref) || !file.exists(p_ct)) next

      obj_ref <- readRDS(p_ref)
      obj_ct  <- readRDS(p_ct)
      ea <- Embeddings(obj_ref, "pca")
      eb <- Embeddings(obj_ct, "pca")

      # Sign alignment per component
      signs <- pc_signs(ea, eb)
      eb_aligned <- sweep(eb, 2, signs, "*")
      diff_mat <- ea - eb_aligned

      for (range_label in c("PC1_30", "PC31_50")) {
        cols <- if (range_label == "PC1_30") 1:30 else 31:50
        d <- diff_mat[, cols, drop = FALSE]
        max_abs  <- max(abs(d))
        frob     <- sqrt(sum(d^2))
        mean_abs <- mean(abs(d))
        pc_max   <- apply(abs(d), 2, max)

        drift_results[[length(drift_results) + 1]] <- data.table(
          dataset    = ds,
          seed       = s,
          ref        = ref_ct,
          coretype   = ct,
          pc_range   = range_label,
          max_abs    = max_abs,
          frob       = frob,
          mean_abs   = mean_abs,
          worst_pc   = cols[which.max(pc_max)],
          worst_pc_max = max(pc_max)
        )
      }

      rm(obj_ref, obj_ct, ea, eb, eb_aligned, diff_mat); gc(verbose = FALSE)
    }

    sub_lo <- rbindlist(drift_results[sapply(drift_results, function(r)
      r$dataset[1] == ds & r$coretype[1] == ct & r$pc_range[1] == "PC1_30")])
    sub_hi <- rbindlist(drift_results[sapply(drift_results, function(r)
      r$dataset[1] == ds & r$coretype[1] == ct & r$pc_range[1] == "PC31_50")])

    if (nrow(sub_lo) > 0 && nrow(sub_hi) > 0) {
      cat(sprintf("  %s vs %s (n=%d):\n", ref_ct, ct, nrow(sub_lo)))
      cat(sprintf("    PC 1-30:  max|d|=%s  mean Frob=%s  worst PC=%d\n",
                  format(max(sub_lo$max_abs), digits = 3, scientific = TRUE),
                  format(mean(sub_lo$frob), digits = 3, scientific = TRUE),
                  sub_lo$worst_pc[which.max(sub_lo$max_abs)]))
      cat(sprintf("    PC 31-50: max|d|=%s  mean Frob=%s  worst PC=%d\n",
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
  cat(sprintf("%s (all datasets, all coretypes, n=%d):\n", range_label, nrow(sub)))
  cat(sprintf("  max|d|:    max=%s  median=%s\n",
              format(max(sub$max_abs), digits = 3, scientific = TRUE),
              format(median(sub$max_abs), digits = 3, scientific = TRUE)))
  cat(sprintf("  Frobenius: max=%s  median=%s\n",
              format(max(sub$frob), digits = 3, scientific = TRUE),
              format(median(sub$frob), digits = 3, scientific = TRUE)))
  cat(sprintf("  mean|d|:   max=%s  median=%s\n",
              format(max(sub$mean_abs), digits = 3, scientific = TRUE),
              format(median(sub$mean_abs), digits = 3, scientific = TRUE)))
  cat("\n")
}

ratio_dt <- drift_dt[, .(max_abs = max_abs[1]),
                       by = .(dataset, seed, ref, coretype, pc_range)]
ratio_wide <- dcast(ratio_dt,
                    dataset + seed + ref + coretype ~ pc_range,
                    value.var = "max_abs")
ratio_wide[, ratio := PC31_50 / PC1_30]
cat(sprintf("Drift ratio (PC31-50 / PC1-30): median=%.0f  min=%.0f  max=%.0f\n",
            median(ratio_wide$ratio, na.rm = TRUE),
            min(ratio_wide$ratio, na.rm = TRUE),
            max(ratio_wide$ratio, na.rm = TRUE)))

fwrite(drift_dt, csv_path("coretype_pca_drift_by_range.csv"))
cat("\nSaved: results/coretype_pca_drift_by_range.csv\n")

# =========================================================================
# Part 3: which forced kernels give the same PCA
# =========================================================================
# Parts 1 and 2 compare each forced kernel with the auto-selected one. This
# part compares the forced kernels with each other, to show how many distinct
# arithmetic paths the four settings exercise.
cat("\n=== PART 3: BIT-IDENTITY OF THE PCA BETWEEN FORCED KERNELS ===\n\n")
ident <- matrix(0L, length(coretypes), length(coretypes), dimnames = list(coretypes, coretypes))
n_cmp <- 0
for (ds in datasets) for (s in seeds) {
  files <- vapply(coretypes, function(ct) run_rds(run_id_for(ds, ct, s)), character(1))
  if (!all(file.exists(files))) next
  emb <- lapply(files, function(f) Embeddings(readRDS(f), "pca"))
  n_cmp <- n_cmp + 1
  for (i in seq_along(coretypes)) for (j in seq_along(coretypes))
    ident[i, j] <- ident[i, j] + identical(emb[[i]], emb[[j]])
  rm(emb)
}
cat(sprintf("  Bit-identical PCA embeddings, out of %d dataset x seed:\n", n_cmp))
print(ident)

cat("\nDone.\n")
