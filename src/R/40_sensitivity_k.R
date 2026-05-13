#!/usr/bin/env Rscript
# =============================================================================
# 40_sensitivity_k.R — Sensitivity of BLAS reproducibility to k.param choice
# =============================================================================
# Companion to 29_sensitivity_dims.R. The main grid (3,120 environmental
# comparisons, ARI = 1.0 in all) and the dims sweep (29) both fix
# k.param = 20 in FindNeighbors. This script asks the corresponding question
# for k.param: does varying the number of nearest neighbours change the
# headline result?
#
# Mechanistically the Davis-Kahan reading predicts NO effect: the gate
# against environmental perturbation is the dims = 1:30 cut, which restricts
# the PCA space *before* the KNN graph is built. Once that cut is in place,
# whether the graph uses k = 5 or k = 50 nearest neighbours should be
# orthogonal to the environmental sensitivity question.
#
# Design:
#   - Fixed: dims = 1:30, resolution = 0.8, algorithm = 1 (Louvain).
#   - Varied: k.param in {5, 10, 15, 20, 30, 50}.
#   - Environmental axis tested: BLAS (3 pairs — the factor with the
#     largest PC 31-50 sign-aligned drift, where any k-driven sensitivity
#     would surface first).
#   - Backends: both Annoy (Seurat default) and RANN (exact).
#
# Output:
#   results/csv/sensitivity_k_ari.csv  (one row per
#       dataset × BLAS pair × seed × k × backend)
#
# Cost: ~360 RDS loads (one per (dataset, BLAS, seed)), each then
# reclustered at 6 k values × 2 backends = 12 reclusterings per RDS.
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

source(here::here("src/R/paths.R"))

runs_dir  <- RUNS_DIR
datasets  <- DATASETS
seeds     <- SEEDS
blas_list <- c("netlib", "openblas", "mkl")

blas_pairs <- list(
  list(ref = "mkl",    test = "netlib"),
  list(ref = "mkl",    test = "openblas"),
  list(ref = "netlib", test = "openblas")
)

k_levels <- c(5, 10, 15, 20, 30, 50)
backends <- c("annoy", "rann")

DIMS <- 30
RES  <- 0.8
ALG  <- 1

run_id_for <- function(ds, bl, s) {
  sprintf("%s__docker_%s_t1_s%03d_v540", ds, bl, s)
}
rds_for <- function(rid) file.path(runs_dir, rid, paste0(rid, ".rds"))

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

cat("=======================================================================\n")
cat("SENSITIVITY OF BLAS REPRODUCIBILITY TO k.param CHOICE\n")
cat("Fixed: dims = 1:30, resolution = 0.8, algorithm = Louvain\n")
cat("Varied: k.param =", paste(k_levels, collapse = ", "), "\n")
cat("Backends:", paste(backends, collapse = ", "), "\n")
cat("=======================================================================\n\n")

# Cache reclusterings per (dataset, blas, seed, k, backend) so that pair
# comparisons can reuse the same cluster vectors across pairs that share a
# BLAS. We index by (dataset, blas, seed, k, backend) → cluster vector.
cluster_cache <- new.env(hash = TRUE)

cluster_key <- function(ds, bl, s, k, backend) {
  paste(ds, bl, s, k, backend, sep = "::")
}

recluster_one <- function(obj, k, backend, seed) {
  obj <- FindNeighbors(obj, dims = 1:DIMS, k.param = k,
                       nn.method = backend, verbose = FALSE)
  obj <- FindClusters(obj, resolution = RES, algorithm = ALG,
                      random.seed = seed, verbose = FALSE)
  as.character(obj$seurat_clusters)
}

ari_results <- list()
n_processed <- 0
n_total     <- length(datasets) * length(blas_list) * length(seeds)

for (ds in datasets) {
  cat("===", toupper(ds), "===\n")

  for (s in seeds) {
    # Load all 3 BLAS for this (dataset, seed) and cache reclusterings
    for (bl in blas_list) {
      rid  <- run_id_for(ds, bl, s)
      path <- rds_for(rid)
      if (!file.exists(path)) {
        cat("  SKIP", rid, "— file not found\n")
        next
      }
      obj <- readRDS(path)
      for (backend in backends) {
        for (k in k_levels) {
          key <- cluster_key(ds, bl, s, k, backend)
          cluster_cache[[key]] <- recluster_one(obj, k, backend, s)
        }
      }
      rm(obj); gc(verbose = FALSE)
      n_processed <- n_processed + 1
    }

    # Compute pairwise ARI for the 3 BLAS pairs at each (k, backend)
    for (pair in blas_pairs) {
      for (backend in backends) {
        for (k in k_levels) {
          k_ref  <- cluster_cache[[cluster_key(ds, pair$ref,  s, k, backend)]]
          k_test <- cluster_cache[[cluster_key(ds, pair$test, s, k, backend)]]
          if (is.null(k_ref) || is.null(k_test)) next
          ari <- adjustedRandIndex(k_ref, k_test)
          ari_results[[length(ari_results) + 1]] <- data.table(
            dataset   = ds,
            seed      = s,
            ref_blas  = pair$ref,
            test_blas = pair$test,
            backend   = backend,
            k_param   = k,
            ari       = ari,
            n_cl_ref  = length(unique(k_ref)),
            n_cl_test = length(unique(k_test))
          )
        }
      }
    }

    # Drop cluster cache for this seed to keep memory bounded
    seed_keys <- ls(cluster_cache)
    seed_keys <- seed_keys[grepl(sprintf("::%d::", s), seed_keys)]
    for (kk in seed_keys) rm(list = kk, envir = cluster_cache)
  }

  cat(sprintf("  Done %s (loaded %d/%d RDS so far)\n", ds, n_processed, n_total))
}

ari_dt <- rbindlist(ari_results)

# Persist the per-pair CSV BEFORE the summary section, so a syntax bug in
# the summary code (which would not affect the data itself) does not lose
# the 4,320-row computation that took ~3 hours of CPU. The summary is just
# pretty-printing of the same data the CSV holds.
fwrite(ari_dt, csv_path("sensitivity_k_ari.csv"))
cat("\nSaved:", csv_path("sensitivity_k_ari.csv"), "\n")
cat("Rows:", nrow(ari_dt), "\n\n")

cat("=======================================================================\n")
cat("GLOBAL SUMMARY: ARI BY k.param × BACKEND\n")
cat("=======================================================================\n\n")

# Use loop-variable names that do NOT shadow the column names of ari_dt.
# data.table's i-expression evaluator can become ambiguous when a column
# and a non-`..`-prefixed outer variable share the same identifier.
for (.b in backends) {
  cat(sprintf("--- Backend: %s ---\n", .b))
  for (.k in k_levels) {
    sub <- ari_dt[backend == .b & k_param == .k]
    if (nrow(sub) == 0) next
    n_perfect <- sum(sub$ari >= 1 - 1e-9)
    cat(sprintf("  k=%2d (n=%d):  mean=%.6f  min=%.6f  max=%.6f  perfect=%d/%d (%.1f%%)\n",
                .k, nrow(sub),
                mean(sub$ari), min(sub$ari), max(sub$ari),
                n_perfect, nrow(sub), 100 * n_perfect / nrow(sub)))
  }
  cat("\n")
}

cat("Done.\n")
