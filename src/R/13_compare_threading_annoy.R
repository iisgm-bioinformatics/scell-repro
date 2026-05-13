#!/usr/bin/env Rscript
# =============================================================================
# 13_compare_threading_annoy.R — Compare results across thread counts (Annoy KNN)
# =============================================================================
# For each dataset+seed, compares t1 vs t2, t1 vs t4.
# Metrics: cluster agreement (ARI, exact match), marker overlap (Jaccard).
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

# --- ARI ---
adjustedRandIndex <- function(x, y) {
  tab <- table(x, y)
  a <- sum(choose(tab, 2))
  b <- sum(choose(rowSums(tab), 2))
  c <- sum(choose(colSums(tab), 2))
  n <- sum(tab)
  d <- choose(n, 2)
  expected <- b * c / d
  max_val <- (b + c) / 2
  if (max_val == expected) return(1)
  (a - expected) / (max_val - expected)
}

# --- Jaccard ---
jaccard <- function(a, b) {
  length(intersect(a, b)) / length(union(a, b))
}

# --- Label-aligned cell diff (majority vote) ---
align_and_count_diff <- function(cl1, cl2) {
  tab <- table(cl2, cl1)
  mapping <- colnames(tab)[apply(tab, 1, which.max)]
  names(mapping) <- rownames(tab)
  cl2_aligned <- mapping[cl2]
  sum(cl1 != cl2_aligned)
}

cat("=======================================================================\n")
cat("THREADING EFFECT ANALYSIS\n")
cat("Comparing t1 (single-thread) vs t2, t4\n")
cat("BLAS: OpenBLAS-openmp, env: Docker\n")
cat("=======================================================================\n\n")

all_results <- list()

for (ds in datasets) {
  cat("===", toupper(ds), "===\n\n")

  for (threads in thread_counts) {
    ari_vals     <- numeric(0)
    n_diff_vals  <- numeric(0)
    jacc_vals    <- numeric(0)
    cluster_same <- 0
    cluster_diff <- 0
    missing      <- 0

    for (s in seeds) {
      sp <- sprintf("%03d", s)
      rid_ref  <- paste0(ds, "__docker_openblas_t", ref_threads, "_s", sp, "_v540")
      rid_test <- paste0(ds, "__docker_openblas_t", threads, "_s", sp, "_v540")

      rds_ref  <- file.path(runs_dir, rid_ref, paste0(rid_ref, ".rds"))
      rds_test <- file.path(runs_dir, rid_test, paste0(rid_test, ".rds"))
      mark_ref  <- file.path(runs_dir, rid_ref, paste0(rid_ref, "_markers.csv"))
      mark_test <- file.path(runs_dir, rid_test, paste0(rid_test, "_markers.csv"))

      if (!file.exists(rds_ref) || !file.exists(rds_test)) {
        missing <- missing + 1
        next
      }

      obj_ref  <- readRDS(rds_ref)
      obj_test <- readRDS(rds_test)

      cl_ref  <- as.character(obj_ref$seurat_clusters)
      cl_test <- as.character(obj_test$seurat_clusters)

      ari <- adjustedRandIndex(cl_ref, cl_test)
      nd  <- align_and_count_diff(cl_ref, cl_test)
      ari_vals    <- c(ari_vals, ari)
      n_diff_vals <- c(n_diff_vals, nd)

      if (identical(cl_ref, cl_test)) {
        cluster_same <- cluster_same + 1
      } else {
        cluster_diff <- cluster_diff + 1
      }

      # Marker Jaccard
      g_ref  <- unique(fread(mark_ref)$gene)
      g_test <- unique(fread(mark_test)$gene)
      jacc_vals <- c(jacc_vals, jaccard(g_ref, g_test))

      rm(obj_ref, obj_test)
    }

    n_compared <- length(ari_vals)
    total_cells <- if (n_compared > 0) {
      sp1 <- sprintf("%03d", seeds[1])
      rid1 <- paste0(ds, "__docker_openblas_t", ref_threads, "_s", sp1, "_v540")
      ncol(readRDS(file.path(runs_dir, rid1, paste0(rid1, ".rds"))))
    } else 0

    cat(sprintf("  t1 vs t%d (%d seeds compared, %d missing):\n", threads, n_compared, missing))
    if (n_compared > 0) {
      cat(sprintf("    ARI:     mean=%.6f  min=%.6f  max=%.6f  sd=%.6f\n",
                  mean(ari_vals), min(ari_vals), max(ari_vals), sd(ari_vals)))
      cat(sprintf("    Exact:   %d/%d seeds identical clusters\n", cluster_same, n_compared))
      cat(sprintf("    Cells:   mean=%.1f  max=%d differ (%.2f%% of %d)\n",
                  mean(n_diff_vals), max(n_diff_vals),
                  100 * max(n_diff_vals) / max(total_cells, 1), total_cells))
      cat(sprintf("    Jaccard: mean=%.4f  min=%.4f\n", mean(jacc_vals), min(jacc_vals)))

      for (i in seq_along(ari_vals)) {
        all_results[[length(all_results) + 1]] <- data.table(
          dataset = ds, seed = seeds[i], threads = threads,
          ari = ari_vals[i], n_differ = n_diff_vals[i], jaccard = jacc_vals[i]
        )
      }
    }
    cat("\n")
    gc(verbose = FALSE)
  }
}

# --- Global summary ---
if (length(all_results) > 0) {
  res_dt <- rbindlist(all_results)

  cat("=======================================================================\n")
  cat("GLOBAL SUMMARY\n")
  cat("=======================================================================\n\n")

  for (tc in thread_counts) {
    sub <- res_dt[threads == tc]
    cat(sprintf("  t1 vs t%d (all datasets):\n", tc))
    cat(sprintf("    ARI:     mean=%.6f  min=%.6f\n", mean(sub$ari), min(sub$ari)))
    cat(sprintf("    Exact:   %d/%d identical\n", sum(sub$n_differ == 0), nrow(sub)))
    cat(sprintf("    Jaccard: mean=%.4f  min=%.4f\n", mean(sub$jaccard), min(sub$jaccard)))
    cat("\n")
  }

  # Is threading worse than seed variability?
  cat("=======================================================================\n")
  cat("THREADING vs SEED VARIABILITY\n")
  cat("=======================================================================\n")
  cat("(Compare these numbers with 12_compare_seeds_annoy.R output to see if\n")
  cat(" threading introduces MORE variability than seed choice alone)\n")

  # Persist per-pair results so the Annoy comparison count is CSV-traceable
  # (parallel to 18_compare_threading_exact.R writing threading_exact_results.csv).
  fwrite(res_dt, csv_path("threading_annoy_results.csv"))
  cat(sprintf("\nResults saved to: %s\n",
              csv_path("threading_annoy_results.csv")))
}

cat("\nDone.\n")
