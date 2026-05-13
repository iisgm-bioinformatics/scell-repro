#!/usr/bin/env Rscript
# =============================================================================
# 33_verify_host_vs_docker_pca.R — Host vs Docker KNN identity + full PCA drift
# =============================================================================
# Closes the argumentative gap in the host-vs-docker analysis (parallel to
# 25/26/27/28/32 for BLAS/seeds/threading/ISA/coretype):
#
#   1. KNN graph identity: do host and Docker produce the exact same RANN KNN
#      graph when using dims=1:30? (Companion to 19_compare_host_vs_docker.R,
#      which shows RANN ARI=1.0 but does not verify graph identity.)
#
#   2. PCA drift decomposition: measure sign-aligned PCA drift in PC 1-30 vs
#      PC 31-50 across all 240 comparisons. Extends 19_compare_host_vs_docker.R,
#      which computed PCA drift only for seed 1 (8 rows).
#
# BLAS levels: NETLIB, OPENBLAS (MKL only exists in Docker).
# Datasets:    pbmc5k, pbmc10k, mouse_brain, heart_e18.
# Seeds:       1-30.
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

source(here::here("src/R/paths.R"))

runs_dir  <- RUNS_DIR
datasets  <- DATASETS
blas_list <- c("netlib", "openblas")
seeds     <- SEEDS

DIMS    <- 30
K_PARAM <- 20

run_id_for <- function(ds, env, bl, s) {
  sprintf("%s__%s_%s_t1_s%03d_v540", ds, env, bl, s)
}
rds_for <- function(rid) file.path(runs_dir, rid, paste0(rid, ".rds"))

cat("=======================================================================\n")
cat("HOST vs DOCKER VERIFICATION: KNN IDENTITY + PCA DRIFT BY PC RANGE\n")
cat("=======================================================================\n")
cat("dims=1:", DIMS, "  k=", K_PARAM, "\n\n", sep = "")

# =========================================================================
# Part 1: KNN graph identity between host and docker
# =========================================================================
cat("=== PART 1: KNN GRAPH IDENTITY (RANN, dims=1:30) ===\n\n")

knn_results <- list()

for (ds in datasets) {
  cat("---", toupper(ds), "---\n")

  for (bl in blas_list) {
    n_identical <- 0
    n_compared  <- 0

    for (s in seeds) {
      rid_h <- run_id_for(ds, "host",   bl, s)
      rid_d <- run_id_for(ds, "docker", bl, s)
      p_h <- rds_for(rid_h); p_d <- rds_for(rid_d)
      if (!file.exists(p_h) || !file.exists(p_d)) {
        cat(sprintf("  MISSING: seed %d (%s or %s)\n", s,
                    ifelse(!file.exists(p_h), rid_h, ""),
                    ifelse(!file.exists(p_d), rid_d, "")))
        next
      }

      obj_h <- readRDS(p_h)
      obj_d <- readRDS(p_d)

      obj_h <- FindNeighbors(obj_h, dims = 1:DIMS, k.param = K_PARAM,
                             nn.method = "rann", verbose = FALSE)
      obj_d <- FindNeighbors(obj_d, dims = 1:DIMS, k.param = K_PARAM,
                             nn.method = "rann", verbose = FALSE)

      knn_h <- as.matrix(obj_h@graphs$RNA_nn)
      knn_d <- as.matrix(obj_d@graphs$RNA_nn)
      is_id <- identical(knn_h, knn_d)
      if (is_id) n_identical <- n_identical + 1
      n_compared <- n_compared + 1

      knn_results[[length(knn_results) + 1]] <- data.table(
        dataset = ds, blas = bl, seed = s,
        knn_identical = is_id
      )

      rm(obj_h, obj_d, knn_h, knn_d); gc(verbose = FALSE)
    }

    cat(sprintf("  host vs docker, BLAS=%-8s: KNN identical %d / %d\n",
                toupper(bl), n_identical, n_compared))
  }
  cat("\n")
}

knn_dt <- rbindlist(knn_results)

cat("GLOBAL KNN IDENTITY SUMMARY:\n")
for (bl in blas_list) {
  sub <- knn_dt[blas == bl]
  cat(sprintf("  BLAS=%s: %d / %d identical (%s)\n",
              toupper(bl), sum(sub$knn_identical), nrow(sub),
              ifelse(all(sub$knn_identical), "ALL IDENTICAL", "DIFFERENCES FOUND")))
}
n_total <- nrow(knn_dt)
n_id    <- sum(knn_dt$knn_identical)
cat(sprintf("\n  TOTAL: %d / %d KNN graphs identical across host vs docker\n\n",
            n_id, n_total))

fwrite(knn_dt, csv_path("host_vs_docker_knn_identity.csv"))
cat("Saved: results/host_vs_docker_knn_identity.csv\n\n")

# =========================================================================
# Part 2: PCA drift decomposed by PC range
# =========================================================================
cat("=== PART 2: PCA DRIFT BY PC RANGE ===\n\n")

drift_results <- list()

for (ds in datasets) {
  cat("---", toupper(ds), "---\n")

  for (bl in blas_list) {
    for (s in seeds) {
      rid_h <- run_id_for(ds, "host",   bl, s)
      rid_d <- run_id_for(ds, "docker", bl, s)
      p_h <- rds_for(rid_h); p_d <- rds_for(rid_d)
      if (!file.exists(p_h) || !file.exists(p_d)) next

      obj_h <- readRDS(p_h)
      obj_d <- readRDS(p_d)
      ea <- Embeddings(obj_h, "pca")
      eb <- Embeddings(obj_d, "pca")

      signs <- sign(colSums(ea * eb))
      signs[signs == 0] <- 1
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
          blas       = bl,
          pc_range   = range_label,
          max_abs    = max_abs,
          frob       = frob,
          mean_abs   = mean_abs,
          worst_pc   = cols[which.max(pc_max)],
          worst_pc_max = max(pc_max)
        )
      }

      rm(obj_h, obj_d, ea, eb, eb_aligned, diff_mat); gc(verbose = FALSE)
    }

    sub_lo <- rbindlist(drift_results[sapply(drift_results, function(r)
      r$dataset[1] == ds & r$blas[1] == bl & r$pc_range[1] == "PC1_30")])
    sub_hi <- rbindlist(drift_results[sapply(drift_results, function(r)
      r$dataset[1] == ds & r$blas[1] == bl & r$pc_range[1] == "PC31_50")])

    if (nrow(sub_lo) > 0 && nrow(sub_hi) > 0) {
      cat(sprintf("  host vs docker, BLAS=%s (n=%d):\n", toupper(bl), nrow(sub_lo)))
      cat(sprintf("    PC 1-30:  max|d|=%s  mean Frob=%s\n",
                  format(max(sub_lo$max_abs), digits = 3, scientific = TRUE),
                  format(mean(sub_lo$frob), digits = 3, scientific = TRUE)))
      cat(sprintf("    PC 31-50: max|d|=%s  mean Frob=%s\n",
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
  cat(sprintf("%s (all datasets, all BLAS, n=%d):\n", range_label, nrow(sub)))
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

n_zero_pc1_30  <- sum(drift_dt[pc_range == "PC1_30"]$max_abs  == 0)
n_zero_pc31_50 <- sum(drift_dt[pc_range == "PC31_50"]$max_abs == 0)
n_per_range    <- nrow(drift_dt[pc_range == "PC1_30"])
cat(sprintf("Bit-identical PCA (max|d| == 0 exactly):\n"))
cat(sprintf("  PC 1-30 : %d / %d\n", n_zero_pc1_30,  n_per_range))
cat(sprintf("  PC 31-50: %d / %d\n", n_zero_pc31_50, n_per_range))
cat("\n")

fwrite(drift_dt, csv_path("host_vs_docker_pca_drift_by_range.csv"))
cat("Saved: results/host_vs_docker_pca_drift_by_range.csv\n")

cat("\nDone.\n")
