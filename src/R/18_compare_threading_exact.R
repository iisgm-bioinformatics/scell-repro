#!/usr/bin/env Rscript
# =============================================================================
# 18_compare_threading_exact.R — Threading comparison using EXACT KNN (RANN)
# =============================================================================
# Initial threading analysis (13_compare_threading_annoy.R) used Annoy and found
# ARI=1.0. Re-cluster with RANN to verify whether multi-threading actually
# affects results when the masking layer is removed.
# =============================================================================

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
  library(Seurat)
})

source(here::here("src/R/paths.R"))

runs_dir <- RUNS_DIR
datasets <- DATASETS
seeds    <- SEEDS
thread_counts <- c(2, 4)
ref_threads <- 1

DIMS    <- 30   # Must match config/experiment_params.yaml → pipeline.neighbors.dims
K_PARAM <- 20
RES     <- 0.8
ALG     <- 1

adjustedRandIndex <- function(x, y) {
  tab <- table(x, y)
  a <- sum(choose(tab, 2))
  b <- sum(choose(rowSums(tab), 2))
  c <- sum(choose(colSums(tab), 2))
  n <- sum(tab); d <- choose(n, 2)
  expected <- b * c / d; max_val <- (b + c) / 2
  if (max_val == expected) return(1)
  (a - expected) / (max_val - expected)
}

align_and_count_diff <- function(cl1, cl2) {
  tab <- table(cl2, cl1)
  mapping <- colnames(tab)[apply(tab, 1, which.max)]
  names(mapping) <- rownames(tab)
  cl2_aligned <- mapping[cl2]
  sum(cl1 != cl2_aligned)
}

recluster_exact <- function(obj, seed) {
  obj <- FindNeighbors(obj, dims=1:DIMS, k.param=K_PARAM,
                       nn.method="rann", verbose=FALSE)
  obj <- FindClusters(obj, resolution=RES, algorithm=ALG,
                      random.seed=seed, verbose=FALSE)
  obj
}

cat("=======================================================================\n")
cat("THREADING EFFECT WITH EXACT KNN (RANN, not Annoy)\n")
cat("OpenBLAS-openmp Docker, t1 vs t2/t4\n")
cat("=======================================================================\n\n")

results <- list()

for (ds in datasets) {
  cat("===", toupper(ds), "===\n\n")

  for (threads in thread_counts) {
    ari_vals <- numeric(0)
    n_diff_vals <- numeric(0)
    cl_count_match <- 0
    n_compared <- 0

    for (s in seeds) {
      sp <- sprintf("%03d", s)
      rid_ref  <- paste0(ds, "__docker_openblas_t", ref_threads, "_s", sp, "_v540")
      rid_test <- paste0(ds, "__docker_openblas_t", threads, "_s", sp, "_v540")

      rds_ref  <- file.path(runs_dir, rid_ref, paste0(rid_ref, ".rds"))
      rds_test <- file.path(runs_dir, rid_test, paste0(rid_test, ".rds"))

      if (!file.exists(rds_ref) || !file.exists(rds_test)) next

      obj_ref  <- readRDS(rds_ref)
      obj_test <- readRDS(rds_test)

      obj_ref_x  <- recluster_exact(obj_ref, s)
      obj_test_x <- recluster_exact(obj_test, s)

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
        dataset = ds, seed = s, threads = threads,
        ari = ari, n_diff = nd, n_cl_ref = n_clu_ref, n_cl_test = n_clu_test
      )

      rm(obj_ref, obj_test, obj_ref_x, obj_test_x)
      gc(verbose = FALSE)
    }

    total_cells <- {
      sp1 <- sprintf("%03d", seeds[1])
      rid1 <- paste0(ds, "__docker_openblas_t", ref_threads, "_s", sp1, "_v540")
      ncol(readRDS(file.path(runs_dir, rid1, paste0(rid1, ".rds"))))
    }

    cat(sprintf("  t1 vs t%d (%d seeds, EXACT KNN):\n", threads, n_compared))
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
  cat("GLOBAL SUMMARY (EXACT KNN)\n")
  cat("=======================================================================\n\n")

  for (tc in thread_counts) {
    sub <- res_dt[threads == tc]
    cat(sprintf("t1 vs t%d (all datasets):\n", tc))
    cat(sprintf("  ARI:     mean=%.6f  min=%.6f\n", mean(sub$ari), min(sub$ari)))
    cat(sprintf("  Cells differing: mean=%.1f  max=%d\n", mean(sub$n_diff), max(sub$n_diff)))
    cat("\n")
  }

  fwrite(res_dt, csv_path("threading_exact_results.csv"))
  cat("Results saved to: results/threading_exact_results.csv\n")
}

cat("\nDone.\n")
