#!/usr/bin/env Rscript
# =============================================================================
# 38_dims50_annoy.R — does the dims=1:50 break also occur under Annoy?
# =============================================================================
# Script 29 measured the dims=1:50 break with exact RANN KNN to isolate the
# eigenvalue-gap mechanism. The discussion ("Annoy at the dims = 1:50
# boundary") explicitly flagged that Annoy at dims=1:50 was untested. This
# script closes that gap.
#
# Hypothesis A: Annoy averages over the noisy tail PCs (its randomised
#               tree projections smooth high-variance directions); ARI=1.0
#               persists at dims=1:50 even when RANN breaks.
# Hypothesis B: Annoy fails the same way RANN does at dims=1:50, because
#               the underlying KNN distances depend on the same perturbed
#               PCA tail; the break is a property of the embedding, not of
#               the KNN algorithm.
#
# Reuses the saved 50-PC PCA embeddings, runs FindNeighbors with
# nn.method="annoy" (Seurat default) at dims=1:50 only, and compares
# paired clusters via ARI. The dims=1:30 control is already established
# at ARI=1.0 by the per-factor analyses (scripts 10, 14, 23) and is not
# repeated here.
#
# Caches one cluster vector per (dataset, key, seed) so shared reference
# keys (mkl is reference for BLAS and ISA; openblas is reference for BLAS
# and coretype) are reclustered only once.
#
# Outputs:
#   results/sensitivity_dims_annoy_ari.csv
#     columns: dataset, factor, ref_key, test_key, seed, dims, ari,
#              n_cl_ref, n_cl_test
#   results/logs/38_dims50_annoy.log
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

source(here::here("src/R/paths.R"))

runs_dir <- RUNS_DIR
# DATASETS and SEEDS provided by paths.R
DIMS     <- 50
K_PARAM  <- 20
RES      <- 0.8
ALG      <- 1

run_id_for <- function(ds, suffix, s) {
  sprintf("%s__%s_s%03d_v540", ds, suffix, s)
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

# Recluster one (ds, suffix, seed) at dims=1:DIMS with Annoy
recluster_one <- function(ds, suffix, s) {
  rid <- run_id_for(ds, suffix, s)
  path <- rds_for(rid)
  if (!file.exists(path)) return(NULL)
  obj <- readRDS(path)
  obj <- FindNeighbors(obj, dims = 1:DIMS, k.param = K_PARAM,
                       nn.method = "annoy", verbose = FALSE)
  obj <- FindClusters(obj, resolution = RES, algorithm = ALG,
                      random.seed = s, verbose = FALSE)
  v <- as.integer(as.character(obj$seurat_clusters))
  rm(obj); gc(verbose = FALSE)
  v
}

# Unique keys (logical name -> run-id suffix)
keys <- c(
  "netlib"            = "docker_netlib_t1",
  "openblas"          = "docker_openblas_t1",
  "mkl"               = "docker_mkl_t1",
  "mkl-sse4_2"        = "docker_mkl-sse4_2_t1",
  "mkl-avx2"          = "docker_mkl-avx2_t1",
  "mkl-avx512"        = "docker_mkl-avx512_t1",
  "openblas_prescott" = "docker_openblas_prescott_t1",
  "openblas_nehalem"  = "docker_openblas_nehalem_t1",
  "openblas_haswell"  = "docker_openblas_haswell_t1",
  "openblas_zen"      = "docker_openblas_zen_t1"
)

# Pair definitions (use logical key names)
pair_groups <- list(
  list(factor = "BLAS",
       pairs  = list(c("mkl",      "netlib"),
                     c("mkl",      "openblas"),
                     c("openblas", "netlib"))),
  # Only the two non-trivial ISA pairs are reported: on this host
  # (i9-10980XE with native AVX-512 dispatch), default-MKL and
  # forced-MKL-AVX-512 execute the same code path, so (mkl vs mkl-avx512)
  # is bit-identical by construction and would tautologically contribute
  # 100% perfect ARI to the count.
  list(factor = "ISA",
       pairs  = list(c("mkl", "mkl-sse4_2"),
                     c("mkl", "mkl-avx2"))),
  list(factor = "Coretype",
       pairs  = list(c("openblas", "openblas_prescott"),
                     c("openblas", "openblas_nehalem"),
                     c("openblas", "openblas_haswell"),
                     c("openblas", "openblas_zen")))
)

cat("=======================================================================\n")
cat("DIMS=1:50 UNDER ANNOY (closes Annoy-at-dims=1:50 boundary gap)\n")
cat("=======================================================================\n")
cat(sprintf("Datasets: %s\n", paste(DATASETS, collapse = ", ")))
cat(sprintf("Seeds:    %d..%d\n", min(SEEDS), max(SEEDS)))
cat(sprintf("Dims:     1:%d only (1:30 control already at ARI=1.0)\n", DIMS))
cat(sprintf("KNN:      annoy (Seurat default)\n"))
cat(sprintf("Reclusterings: %d datasets x %d keys x %d seeds = %d\n\n",
            length(DATASETS), length(keys), length(SEEDS),
            length(DATASETS) * length(keys) * length(SEEDS)))

# =============================================================================
# Recluster every (dataset, key, seed) once and cache the cluster vector
# =============================================================================
cluster_cache <- vector("list", length(DATASETS))
names(cluster_cache) <- DATASETS
for (ds in DATASETS) {
  cluster_cache[[ds]] <- vector("list", length(keys))
  names(cluster_cache[[ds]]) <- names(keys)
  for (k in names(keys)) {
    cluster_cache[[ds]][[k]] <- vector("list", length(SEEDS))
    names(cluster_cache[[ds]][[k]]) <- as.character(SEEDS)
  }
}

t_start <- Sys.time()
n_done <- 0L
for (ds in DATASETS) {
  cat(sprintf("=== %s ===\n", toupper(ds)))
  for (k in names(keys)) {
    for (s in SEEDS) {
      v <- tryCatch(recluster_one(ds, keys[[k]], s),
                    error = function(e) {
                      cat("  ERROR:", ds, k, s, "—",
                          conditionMessage(e), "\n"); NULL })
      cluster_cache[[ds]][[k]][[as.character(s)]] <- v
      n_done <- n_done + 1L
    }
    cat(sprintf("  [%-20s] %d/%d seeds reclustered\n", k,
                sum(!sapply(cluster_cache[[ds]][[k]], is.null)),
                length(SEEDS)))
  }
}
t_recluster <- as.numeric(Sys.time() - t_start, units = "mins")
cat(sprintf("\nReclustering elapsed: %.1f min (%d clusterings)\n",
            t_recluster, n_done))

# =============================================================================
# Pairwise ARI from cached vectors
# =============================================================================
cat("\nComputing pairwise ARI...\n")
results <- list()
for (g in pair_groups) {
  for (pp in g$pairs) {
    ref_key <- pp[1]; test_key <- pp[2]
    for (ds in DATASETS) {
      for (s in SEEDS) {
        ref  <- cluster_cache[[ds]][[ref_key]][[as.character(s)]]
        test <- cluster_cache[[ds]][[test_key]][[as.character(s)]]
        if (is.null(ref) || is.null(test)) next
        ari <- adjustedRandIndex(ref, test)
        results[[length(results) + 1]] <- data.table(
          dataset   = ds,
          factor    = g$factor,
          ref_key   = ref_key,
          test_key  = test_key,
          seed      = s,
          dims      = DIMS,
          ari       = ari,
          n_cl_ref  = length(unique(ref)),
          n_cl_test = length(unique(test))
        )
      }
    }
  }
}
dt <- rbindlist(results)
fwrite(dt, csv_path("sensitivity_dims_annoy_ari.csv"))

cat("\n=======================================================================\n")
cat("SUMMARY — Annoy at dims=1:50\n")
cat("=======================================================================\n\n")

cat("--- Pooled across all factors and datasets ---\n")
cat(sprintf("Total comparisons: %d\n", nrow(dt)))
cat(sprintf("Mean ARI: %.6f\n", mean(dt$ari)))
cat(sprintf("Min ARI:  %.6f\n", min(dt$ari)))
cat(sprintf("Perfect (ARI=1.0): %d / %d (%.1f%%)\n",
            sum(dt$ari == 1), nrow(dt), 100 * mean(dt$ari == 1)))

cat("\n--- Per factor ---\n")
print(dt[, .(n         = .N,
             ari_mean  = mean(ari),
             ari_min   = min(ari),
             n_perfect = sum(ari == 1),
             frac_perfect = mean(ari == 1)),
         by = factor][order(factor)])

cat("\n--- Per dataset (pooled across factors) ---\n")
print(dt[, .(n            = .N,
             ari_mean     = mean(ari),
             ari_min      = min(ari),
             frac_perfect = mean(ari == 1)),
         by = dataset][order(dataset)])

cat("\n--- dims=1:50 by factor x dataset ---\n")
print(dt[, .(n            = .N,
             ari_mean     = mean(ari),
             ari_min      = min(ari),
             frac_perfect = mean(ari == 1)),
         by = .(factor, dataset)][order(factor, dataset)])

cat("\nSaved: results/sensitivity_dims_annoy_ari.csv\n")
cat("Done.\n")
