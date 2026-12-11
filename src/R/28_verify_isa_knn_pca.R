#!/usr/bin/env Rscript
# =============================================================================
# 28_verify_isa_knn_pca.R — Verify ISA KNN identity + PCA drift by PC range
# =============================================================================
# Two verification tests that close argumentative gaps in the ISA analysis:
#
#   1. KNN graph identity: do different ISAs produce the exact same RANN KNN
#      graph when using dims=1:30? (Companion to 15_compare_isa_exact.R, which
#      showed ARI=1.0 but did not explicitly check the graph for all seeds.)
#
#   2. PCA drift decomposition: break the PCA drift into PCs 1-30 (used for
#      clustering) vs PCs 31-50 (unused). This proves that the eigenvalue gap
#      confines ISA-induced numerical perturbation to the high, unused PCs.
#
# ISA: MKL Docker with MKL_ENABLE_INSTRUCTIONS = SSE4_2 / AVX2 / AVX512
# Reference: AVX-512 (native ISA). Seeds 1-30, 4 datasets.
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

source(here::here("src/R/paths.R"))
source(here::here("src/R/utils/metrics.R"))

datasets   <- DATASETS
seeds      <- SEEDS
isa_levels <- c("sse4_2", "avx2", "avx512")
ref_isa    <- "avx512"
isa_pairs  <- lapply(setdiff(isa_levels, ref_isa), function(x) c(ref_isa, x))

DIMS    <- PIPE_DIMS
K_PARAM <- PIPE_K_PARAM

run_id_for <- function(ds, isa, s) {
  sprintf("%s__docker_mkl-%s_t1_s%03d_v540", ds, isa, s)
}

cat("=======================================================================\n")
cat("ISA VERIFICATION: KNN IDENTITY + PCA DRIFT BY PC RANGE\n")
cat("Reference ISA: AVX-512 (native to this CPU)\n")
cat("=======================================================================\n")
cat("dims=1:", DIMS, "  k=", K_PARAM, "\n\n", sep = "")

# =========================================================================
# Part 1: KNN graph identity between ISA pairs
# =========================================================================
cat("=== PART 1: KNN GRAPH IDENTITY (RANN, dims=1:30) ===\n\n")

knn_results <- list()

for (ds in datasets) {
  cat("---", toupper(ds), "---\n")

  for (ip in isa_pairs) {
    i1 <- ip[1]; i2 <- ip[2]
    n_identical <- 0
    n_compared  <- 0

    for (s in seeds) {
      rid1 <- run_id_for(ds, i1, s)
      rid2 <- run_id_for(ds, i2, s)
      p1 <- run_rds(rid1); p2 <- run_rds(rid2)
      if (!file.exists(p1) || !file.exists(p2)) {
        cat(sprintf("  MISSING: seed %d (%s or %s)\n", s,
                    ifelse(!file.exists(p1), rid1, ""),
                    ifelse(!file.exists(p2), rid2, "")))
        next
      }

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
        dataset = ds, seed = s, isa1 = i1, isa2 = i2,
        knn_identical = is_id
      )

      rm(obj1, obj2, knn1, knn2); gc(verbose = FALSE)
    }

    cat(sprintf("  %-8s vs %-8s: KNN identical %d / %d\n",
                i1, i2, n_identical, n_compared))
  }
  cat("\n")
}

knn_dt <- rbindlist(knn_results)

cat("GLOBAL KNN IDENTITY SUMMARY:\n")
for (ip in isa_pairs) {
  sub <- knn_dt[isa1 == ip[1] & isa2 == ip[2]]
  cat(sprintf("  %s vs %s: %d / %d identical (%s)\n",
              ip[1], ip[2], sum(sub$knn_identical), nrow(sub),
              ifelse(all(sub$knn_identical), "ALL IDENTICAL", "DIFFERENCES FOUND")))
}
n_total <- nrow(knn_dt)
n_id    <- sum(knn_dt$knn_identical)
cat(sprintf("\n  TOTAL: %d / %d KNN graphs identical across all ISA pairs\n\n",
            n_id, n_total))

fwrite(knn_dt, csv_path("isa_knn_identity.csv"))
cat("Saved: results/isa_knn_identity.csv\n\n")

# =========================================================================
# Part 2: PCA drift decomposed by PC range
# =========================================================================
cat("=== PART 2: PCA DRIFT BY PC RANGE ===\n\n")

drift_results <- list()

for (ds in datasets) {
  cat("---", toupper(ds), "---\n")

  for (ip in isa_pairs) {
    i1 <- ip[1]; i2 <- ip[2]

    for (s in seeds) {
      rid1 <- run_id_for(ds, i1, s)
      rid2 <- run_id_for(ds, i2, s)
      p1 <- run_rds(rid1); p2 <- run_rds(rid2)
      if (!file.exists(p1) || !file.exists(p2)) next

      obj1 <- readRDS(p1)
      obj2 <- readRDS(p2)
      ea <- Embeddings(obj1, "pca")  # cells x 50
      eb <- Embeddings(obj2, "pca")

      # Sign alignment per component
      signs <- pc_signs(ea, eb)
      eb_aligned <- sweep(eb, 2, signs, "*")

      diff_mat <- ea - eb_aligned

      # Decompose by PC range
      for (range_label in c("PC1_30", "PC31_50")) {
        cols <- if (range_label == "PC1_30") 1:30 else 31:50

        d <- diff_mat[, cols, drop = FALSE]
        max_abs  <- max(abs(d))
        frob     <- sqrt(sum(d^2))
        mean_abs <- mean(abs(d))

        # Per-PC max absolute difference
        pc_max <- apply(abs(d), 2, max)

        drift_results[[length(drift_results) + 1]] <- data.table(
          dataset    = ds,
          seed       = s,
          isa1       = i1,
          isa2       = i2,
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
      r$dataset[1] == ds & r$isa1[1] == i1 & r$isa2[1] == i2 & r$pc_range[1] == "PC1_30")])
    sub_hi <- rbindlist(drift_results[sapply(drift_results, function(r)
      r$dataset[1] == ds & r$isa1[1] == i1 & r$isa2[1] == i2 & r$pc_range[1] == "PC31_50")])

    if (nrow(sub_lo) > 0 && nrow(sub_hi) > 0) {
      cat(sprintf("  %s vs %s (n=%d):\n", i1, i2, nrow(sub_lo)))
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
  cat(sprintf("%s (all datasets, all ISA pairs, n=%d):\n", range_label, nrow(sub)))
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

# Ratio: how much larger is PC31-50 drift vs PC1-30?
ratio_dt <- drift_dt[, .(max_abs = max_abs[1]), by = .(dataset, seed, isa1, isa2, pc_range)]
ratio_wide <- dcast(ratio_dt, dataset + seed + isa1 + isa2 ~ pc_range, value.var = "max_abs")
ratio_wide[, ratio := PC31_50 / PC1_30]
cat(sprintf("Drift ratio (PC31-50 / PC1-30): median=%.0f  min=%.0f  max=%.0f\n",
            median(ratio_wide$ratio, na.rm = TRUE),
            min(ratio_wide$ratio, na.rm = TRUE),
            max(ratio_wide$ratio, na.rm = TRUE)))

fwrite(drift_dt, csv_path("isa_pca_drift_by_range.csv"))
cat("\nSaved: results/isa_pca_drift_by_range.csv\n")

# =========================================================================
# Part 3: forced AVX-512 against MKL with no instruction-set setting
# =========================================================================
# AVX-512 is the path MKL selects by itself on this CPU. Some analyses take
# the forced AVX-512 run as the ISA reference and others the default MKL run
# of the BLAS grid; this part checks that the two are the same run output.
cat("\n=== PART 3: FORCED AVX-512 vs DEFAULT MKL (BLAS grid) ===\n\n")
n_cmp <- 0; n_pca <- 0; n_hvg <- 0; n_cl <- 0
for (ds in datasets) for (s in seeds) {
  rid_a <- sprintf("%s__docker_mkl_t1_s%03d_v540", ds, s)
  rid_b <- run_id_for(ds, "avx512", s)
  if (!file.exists(run_rds(rid_a)) || !file.exists(run_rds(rid_b))) next
  oa <- readRDS(run_rds(rid_a)); ob <- readRDS(run_rds(rid_b))
  n_cmp <- n_cmp + 1
  n_pca <- n_pca + identical(Embeddings(oa, "pca"), Embeddings(ob, "pca"))
  n_hvg <- n_hvg + identical(VariableFeatures(oa), VariableFeatures(ob))
  n_cl  <- n_cl  + identical(as.character(oa$seurat_clusters), as.character(ob$seurat_clusters))
  rm(oa, ob)
}
cat(sprintf("  PCA embedding bit-identical: %d / %d\n", n_pca, n_cmp))
cat(sprintf("  ordered variable features identical: %d / %d\n", n_hvg, n_cmp))
cat(sprintf("  cluster labels identical: %d / %d\n", n_cl, n_cmp))

cat("\nDone.\n")
