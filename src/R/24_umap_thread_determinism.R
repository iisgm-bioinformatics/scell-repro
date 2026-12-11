#!/usr/bin/env Rscript
# =============================================================================
# 24_umap_thread_determinism.R — UMAP determinism across thread counts
# =============================================================================
# Tests whether RunUMAP produces identical embeddings when the number of
# available threads varies. uwot (Seurat's UMAP backend) uses multithreaded
# SGD with negative sampling. Thread count changes the order of gradient
# updates, potentially producing different embeddings even with the same seed.
#
# Seurat 5.x does NOT pass n.threads to uwot via RunUMAP(). Instead, uwot
# reads the number of threads from RcppParallel::defaultNumThreads(), which
# honours the RCPP_PARALLEL_NUM_THREADS / OMP_NUM_THREADS environment
# variables. We control threads via Sys.setenv() before each RunUMAP call.
#
# For each dataset (seed 1, OpenBLAS Docker t1 run):
#   - Runs RunUMAP with 1, 2 and 4 threads (same seed.use = 42)
#   - Checks self-consistency (same thread count twice)
#   - Reports pairwise: identical?, max|Δ|, correlation
#
# This investigates whether UMAP non-determinism across machines could be
# explained by different thread counts rather than BLAS/ISA differences.
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

source(here::here("src/R/paths.R"))

# Optional argument: one of the larger datasets (output with suffix _<dataset>).
LARGE_ARG <- large_dataset_arg()
datasets  <- if (is.null(LARGE_ARG)) DATASETS else LARGE_ARG
SUFFIX    <- if (is.null(LARGE_ARG)) "" else paste0("_", LARGE_ARG)
UMAP_SEED <- 42
DIMS      <- 1:PIPE_DIMS
THREADS   <- c(1, 2, 4)

run_id <- function(ds) {
  sprintf("%s__docker_openblas_t1_s001_v540", ds)
}

# Helper: run UMAP controlling uwot threads via RcppParallel
run_umap_with_threads <- function(obj, nt) {
  Sys.setenv(RCPP_PARALLEL_NUM_THREADS = nt)
  # uwot also checks this directly in some builds
  Sys.setenv(UWOT_NTHREADS = nt)
  RunUMAP(obj, dims = DIMS, seed.use = UMAP_SEED, verbose = FALSE)
}

cat("=======================================================================\n")
cat("UMAP THREAD DETERMINISM TEST\n")
cat("=======================================================================\n")
cat("seed.use =", UMAP_SEED, " dims = 1:30\n")
cat("Thread control: RCPP_PARALLEL_NUM_THREADS + UWOT_NTHREADS\n")
cat("Threads tested:", paste(THREADS, collapse = ", "), "\n\n")

all_results <- list()

for (ds in datasets) {
  rid <- run_id(ds)
  rds_path <- run_rds(rid)

  if (!file.exists(rds_path)) {
    cat("---", toupper(ds), "--- (not found, skipping)\n\n")
    next
  }

  cat("===", toupper(ds), "===\n")
  obj <- readRDS(rds_path)
  cat(sprintf("  Cells: %d\n\n", ncol(obj)))

  # Run UMAP at each thread count
  umaps <- list()
  for (nt in THREADS) {
    cat(sprintf("  Running UMAP threads=%d ...\n", nt))
    tmp <- run_umap_with_threads(obj, nt)
    umaps[[as.character(nt)]] <- Embeddings(tmp, "umap")
    rm(tmp); gc(verbose = FALSE)
  }

  # Pairwise comparison
  cat(sprintf("\n  %-10s %-10s %10s %12s %10s\n",
              "Threads_A", "Threads_B", "Identical", "Max|Δ|", "Min_Corr"))
  for (i in 1:(length(THREADS) - 1)) {
    for (j in (i + 1):length(THREADS)) {
      a <- as.character(THREADS[i])
      b <- as.character(THREADS[j])
      u_a <- umaps[[a]]
      u_b <- umaps[[b]]

      is_id    <- identical(u_a, u_b)
      max_diff <- max(abs(u_a - u_b))
      corr1    <- cor(u_a[, 1], u_b[, 1])
      corr2    <- cor(u_a[, 2], u_b[, 2])
      min_corr <- min(corr1, corr2)

      cat(sprintf("  t%-9s t%-9s %10s %12.3e %10.4f\n",
                  a, b, is_id, max_diff, min_corr))

      all_results[[length(all_results) + 1]] <- data.table(
        dataset = ds, threads_a = as.integer(a), threads_b = as.integer(b),
        identical = is_id, max_diff = max_diff,
        corr_umap1 = corr1, corr_umap2 = corr2, min_corr = min_corr
      )
    }
  }

  # Self-consistency: t=1 twice, t=4 twice
  cat("\n  Self-consistency:\n")
  for (nt in c(1, 4)) {
    tmp1 <- run_umap_with_threads(obj, nt)
    tmp2 <- run_umap_with_threads(obj, nt)
    u1 <- Embeddings(tmp1, "umap")
    u2 <- Embeddings(tmp2, "umap")
    is_id    <- identical(u1, u2)
    max_diff <- max(abs(u1 - u2))
    cat(sprintf("    t%d vs t%d (repeat): identical=%s  max|Δ|=%.3e\n",
                nt, nt, is_id, max_diff))
    rm(tmp1, tmp2); gc(verbose = FALSE)
  }

  rm(obj); gc(verbose = FALSE)
  cat("\n")
}

# Save results
if (length(all_results) > 0) {
  dt <- rbindlist(all_results)
  fwrite(dt, csv_path(sprintf("umap_thread_determinism%s.csv", SUFFIX)))
  cat(sprintf("Results saved to: umap_thread_determinism%s.csv\n", SUFFIX))
}

cat("\nDone.\n")
