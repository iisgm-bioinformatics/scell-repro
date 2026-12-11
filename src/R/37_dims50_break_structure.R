#!/usr/bin/env Rscript
# =============================================================================
# 37_dims50_break_structure.R — what does the dims=1:50 break actually look like?
# =============================================================================
# Sensitivity grid (script 29) reports ARI per (dataset, factor, pair, seed) at
# dims=1:50 but does not store cluster identity per cell. This script
# reconstructs the cluster vectors at dims=1:50 (RANN, k.param=20, res=0.8,
# random.seed=s) and computes the *structure* of the break:
#
#   - n_cells_flipping    cells in the larger of "ref - majority-vote(test)"
#                         and "test - majority-vote(ref)" disagreements
#   - frac_cells_flipping idem, normalised by total cell count
#   - n_clusters_affected number of ref-clusters with >0 flipping cells
#   - mean_split_fraction for ref-clusters that split, fraction of the cluster
#                         that diverts to a non-majority test cluster
#   - is_merge_or_split   is the dominant transformation a merge (multiple ref
#                         clusters -> 1 test) or split (1 ref -> multiple test)?
#
# Scope: mouse_brain (worst-case dataset, ARI min 0.72 at dims=1:50). Three
# factors (BLAS, ISA, coretype) at dims=1:50 only. Other dims levels are
# already at ARI=1.0 (script 29) and have no break to characterise.
#
# Reclustering cost: 10 unique keys * 30 seeds = 300 reclusterings on
# mouse_brain (~5,354 cells each), expected ~25-40 min on this hardware.
# Cluster vectors are kept in memory; RDS objects are released after each
# read.
#
# Outputs:
#   results/dims50_break_structure.csv
#     one row per (factor, ref_key, test_key, seed)
#   results/logs/37_dims50_break_structure.log
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

source(here::here("src/R/paths.R"))
source(here::here("src/R/utils/recluster.R"))
source(here::here("src/R/utils/metrics.R"))

# Optional argument: one of the larger datasets (output with the suffix
# _<dataset>). The reclusterings then run as parallel tasks (SCELL_CORES), one
# per stored run, and each pair carries the number of variable features its
# two runs share (from 55_large_dataset_dims.R): where they differ, the labels
# differ at every dims level and the structure is not that of the dims = 1:50
# break.
LARGE_ARG <- large_dataset_arg()
DATASET  <- if (is.null(LARGE_ARG)) "mouse_brain" else LARGE_ARG
SUFFIX   <- if (is.null(LARGE_ARG)) "" else paste0("_", LARGE_ARG)
N_CORES  <- as.integer(Sys.getenv("SCELL_CORES", "1"))
DIMS     <- 50
K_PARAM  <- PIPE_K_PARAM
RES      <- PIPE_RES
ALG      <- PIPE_ALG

run_id_for <- function(ds, suffix, s) {
  sprintf("%s__%s_s%03d_v540", ds, suffix, s)
}

# ARI helper (matches scripts 12, 22, 29)
# =============================================================================
# Recluster at dims=1:50 and return integer cluster vector
# =============================================================================
recluster_dims50 <- function(rds_path, seed) {
  obj <- readRDS(rds_path)
  obj <- recluster(obj, seed, dims = DIMS)
  v <- as.integer(as.character(obj$seurat_clusters))
  rm(obj); gc(verbose = FALSE)
  v
}

# =============================================================================
# Per-pair break structure (one ref vector + one test vector, same length)
# =============================================================================
break_structure <- function(ref, test) {
  if (length(ref) != length(test)) stop("ref/test length mismatch")
  n <- length(ref)
  ari <- adjustedRandIndex(ref, test)

  # Majority-vote relabel test -> ref space, then count disagreements
  conf <- table(ref, test)
  # For each test cluster, the majority ref cluster
  test_to_ref <- apply(conf, 2, function(col) rownames(conf)[which.max(col)])
  test_relabel <- as.integer(test_to_ref[as.character(test)])
  n_flip_t <- sum(test_relabel != ref)

  # The reverse direction (relabel ref -> test) catches asymmetric merges
  ref_to_test <- apply(conf, 1, function(row) colnames(conf)[which.max(row)])
  ref_relabel  <- as.integer(ref_to_test[as.character(ref)])
  n_flip_r <- sum(ref_relabel != test)

  # Use the larger of the two directions as the "flip count" — captures both
  # split (ref cluster spreads across multiple test clusters) and merge
  # (multiple ref clusters collapse into one test cluster) directions
  n_flip <- max(n_flip_t, n_flip_r)
  frac_flip <- n_flip / n

  # Number of ref-clusters with at least one cell flipping
  ref_split_counts <- tapply(test_relabel != ref, ref, sum)
  n_clusters_affected <- sum(ref_split_counts > 0)

  # For affected ref-clusters, what fraction of the cluster flips?
  affected_sizes <- tapply(rep(1, length(ref)), ref, sum)[ref_split_counts > 0]
  affected_flips <- ref_split_counts[ref_split_counts > 0]
  mean_split_fraction <- if (length(affected_flips) > 0)
                           mean(affected_flips / affected_sizes) else NA_real_

  # "Merge vs split": if more ref-clusters affected than test-clusters with
  # incoming flips, the dominant motion is split; otherwise merge
  test_recv_counts    <- tapply(test_relabel != ref, test, sum)
  n_test_affected     <- sum(test_recv_counts > 0)
  pattern <- if (n_clusters_affected == 0) "identical"
             else if (n_clusters_affected > n_test_affected) "split-dominant"
             else if (n_clusters_affected < n_test_affected) "merge-dominant"
             else "balanced"

  # Cluster size of the affected reference clusters
  ref_sizes <- tapply(rep(1, n), ref, sum)
  largest_affected_ref_size <- if (n_clusters_affected > 0)
                                  max(ref_sizes[ref_split_counts > 0]) else 0L

  list(
    ari                       = ari,
    n_cells                   = n,
    n_cells_flipping          = n_flip,
    frac_cells_flipping       = frac_flip,
    n_ref_clusters            = length(unique(ref)),
    n_test_clusters           = length(unique(test)),
    n_clusters_affected       = n_clusters_affected,
    mean_split_fraction       = mean_split_fraction,
    pattern                   = pattern,
    largest_affected_ref_size = as.integer(largest_affected_ref_size)
  )
}

# =============================================================================
# Recluster the full grid: 10 unique keys x 30 seeds
# =============================================================================
keys <- list(
  # BLAS keys (suffix used in run-id)
  netlib              = "docker_netlib_t1",
  openblas            = "docker_openblas_t1",
  mkl                 = "docker_mkl_t1",
  # ISA keys
  `mkl-sse4_2`        = "docker_mkl-sse4_2_t1",
  `mkl-avx2`          = "docker_mkl-avx2_t1",
  `mkl-avx512`        = "docker_mkl-avx512_t1",
  # Coretype keys (skylakex == openblas, already loaded above)
  openblas_prescott   = "docker_openblas_prescott_t1",
  openblas_nehalem    = "docker_openblas_nehalem_t1",
  openblas_haswell    = "docker_openblas_haswell_t1",
  openblas_zen        = "docker_openblas_zen_t1"
)

cat("=======================================================================\n")
cat("DIMS=1:50 BREAK STRUCTURE — DATASET:", DATASET, "\n")
cat("=======================================================================\n")
cat(sprintf("Reclustering %d keys x %d seeds = %d total at dims=1:%d\n",
            length(keys), length(SEEDS), length(keys) * length(SEEDS), DIMS))
cat("Configuration: RANN, k.param =", K_PARAM, ", resolution =", RES,
    ", algorithm =", ALG, "\n\n")

# Cache: list of [[key]] -> [[seed]] -> integer vector
cluster_cache <- vector("list", length(keys))
names(cluster_cache) <- names(keys)

t_start <- Sys.time()
if (!is.null(LARGE_ARG)) {
  tasks <- CJ(k = names(keys), s = SEEDS, sorted = FALSE)
  tasks[, path := run_rds(run_id_for(DATASET, unlist(keys[k]), s)), by = seq_len(nrow(tasks))]
  if (!all(file.exists(tasks$path))) stop("Stored runs missing for ", DATASET)
  res <- parallel::mclapply(seq_len(nrow(tasks)),
                            function(i) recluster_dims50(tasks$path[i], tasks$s[i]),
                            mc.cores = max(1, N_CORES), mc.preschedule = FALSE)
  stop_if_failed(res)
  if (any(sapply(res, is.null))) stop("Task(s) lost (NULL result): ",
    paste(sprintf("%s seed %d", tasks$k, tasks$s)[sapply(res, is.null)], collapse = ", "))
  for (k_name in names(keys)) {
    i <- which(tasks$k == k_name)
    cluster_cache[[k_name]] <- setNames(res[i], as.character(tasks$s[i]))
  }
  rm(res)
}
for (k_name in (if (is.null(LARGE_ARG)) names(keys) else character(0))) {
  cluster_cache[[k_name]] <- vector("list", length(SEEDS))
  names(cluster_cache[[k_name]]) <- as.character(SEEDS)
  for (s in SEEDS) {
    rid <- run_id_for(DATASET, keys[[k_name]], s)
    path <- run_rds(rid)
    if (!file.exists(path)) {
      cat(sprintf("  MISSING: %s\n", rid))
      next
    }
    v <- tryCatch(recluster_dims50(path, s),
                  error = function(e) { cat("  ERROR:", rid, "—",
                                            conditionMessage(e), "\n"); NULL })
    cluster_cache[[k_name]][[as.character(s)]] <- v
  }
  cat(sprintf("  [%s] done, %d/%d seeds\n", k_name,
              sum(!sapply(cluster_cache[[k_name]], is.null)), length(SEEDS)))
}
t_recluster <- Sys.time() - t_start
cat(sprintf("\nReclustering elapsed: %.1f min\n",
            as.numeric(t_recluster, units = "mins")))

# =============================================================================
# Per-pair structure analysis
# =============================================================================
cat("\nComputing pairwise break structure...\n")

pairs_def <- list(
  list(factor = "BLAS",     ref = "mkl",      test = "netlib"),
  list(factor = "BLAS",     ref = "mkl",      test = "openblas"),
  list(factor = "BLAS",     ref = "openblas", test = "netlib"),
  list(factor = "ISA",      ref = "mkl",      test = "mkl-sse4_2"),
  list(factor = "ISA",      ref = "mkl",      test = "mkl-avx2"),
  list(factor = "ISA",      ref = "mkl",      test = "mkl-avx512"),
  list(factor = "Coretype", ref = "openblas", test = "openblas_prescott"),
  list(factor = "Coretype", ref = "openblas", test = "openblas_nehalem"),
  list(factor = "Coretype", ref = "openblas", test = "openblas_haswell"),
  list(factor = "Coretype", ref = "openblas", test = "openblas_zen")
)

results <- list()
for (pp in pairs_def) {
  for (s in SEEDS) {
    ref  <- cluster_cache[[pp$ref]][[as.character(s)]]
    test <- cluster_cache[[pp$test]][[as.character(s)]]
    if (is.null(ref) || is.null(test)) next
    bs <- break_structure(ref, test)
    results[[length(results) + 1]] <- data.table(
      dataset                   = DATASET,
      factor                    = pp$factor,
      ref_key                   = pp$ref,
      test_key                  = pp$test,
      seed                      = s,
      ari                       = bs$ari,
      n_cells                   = bs$n_cells,
      n_cells_flipping          = bs$n_cells_flipping,
      frac_cells_flipping       = bs$frac_cells_flipping,
      n_ref_clusters            = bs$n_ref_clusters,
      n_test_clusters           = bs$n_test_clusters,
      n_clusters_affected       = bs$n_clusters_affected,
      mean_split_fraction       = bs$mean_split_fraction,
      pattern                   = bs$pattern,
      largest_affected_ref_size = bs$largest_affected_ref_size
    )
  }
}

dt <- rbindlist(results)
if (!is.null(LARGE_ARG)) {
  pk <- function(a, b) mapply(function(x, y) paste(sort(c(x, y)), collapse = "|"), a, b)
  hv <- fread(csv_path(large_csv_name("large_dataset_dims", LARGE_ARG)))[
    dims == DIMS, .(pair = pk(ref, test), seed, hvg_shared)]
  dt[, pair := pk(ref_key, test_key)]
  dt <- merge(dt, hv, by = c("pair", "seed"), all.x = TRUE, sort = FALSE)[, pair := NULL]
  setcolorder(dt, c("dataset", "factor", "ref_key", "test_key", "seed"))
  cat(sprintf("\nPairs absent from the table of 55 (no hvg_shared): %d of %d\n",
              sum(is.na(dt$hvg_shared)), nrow(dt)))
}
fwrite(dt, csv_path(sprintf("dims50_break_structure%s.csv", SUFFIX)))

cat("\n=======================================================================\n")
cat(sprintf("SUMMARY — break structure at dims=1:50, %s\n", DATASET))
cat("=======================================================================\n\n")

cat("--- Cases with ARI < 1.0 (the actual break) ---\n")
break_dt <- dt[ari < 1]
cat(sprintf("Total break cases: %d / %d (%.1f%%)\n",
            nrow(break_dt), nrow(dt), 100 * nrow(break_dt) / nrow(dt)))
if (nrow(break_dt) > 0) {
  cat(sprintf("Cells flipping: median = %d (%.2f%%), max = %d (%.2f%%)\n",
              as.integer(median(break_dt$n_cells_flipping)),
              100 * median(break_dt$frac_cells_flipping),
              max(break_dt$n_cells_flipping),
              100 * max(break_dt$frac_cells_flipping)))
  cat(sprintf("Ref-clusters affected: median = %.1f, max = %d (out of %d)\n",
              median(break_dt$n_clusters_affected),
              max(break_dt$n_clusters_affected),
              max(break_dt$n_ref_clusters)))
  cat(sprintf("Mean split fraction: median = %.2f%% (cells redistributing within affected clusters)\n",
              100 * median(break_dt$mean_split_fraction, na.rm = TRUE)))
  cat("\nPattern (split vs merge):\n")
  print(break_dt[, .N, by = pattern])
}

cat("\n--- Per factor ---\n")
print(dt[, .(n_cases    = .N,
             n_breaks   = sum(ari < 1),
             frac_break = mean(ari < 1),
             med_ari    = median(ari),
             min_ari    = min(ari),
             med_flip   = median(n_cells_flipping),
             max_flip   = max(n_cells_flipping),
             max_frac_flip = max(frac_cells_flipping))
         , by = factor][order(factor)])

if (!is.null(LARGE_ARG) && any(!is.na(dt$hvg_shared))) {
  cat("\n--- Per factor, pairs with the same variable features only ---\n")
  sm <- dt[hvg_shared == max(hvg_shared, na.rm = TRUE)]
  print(sm[, .(n_cases = .N, n_breaks = sum(ari < 1), med_ari = median(ari), min_ari = min(ari),
               med_flip = median(n_cells_flipping), max_flip = max(n_cells_flipping),
               max_frac_flip = max(frac_cells_flipping)), by = factor][order(factor)])
  bs <- sm[ari < 1]
  if (nrow(bs) > 0) { cat("Pattern in those breaks:\n"); print(bs[, .N, by = pattern]) }
}
cat("\n--- Worst case per factor ---\n")
print(dt[order(ari)][, head(.SD, 1), by = factor])

cat(sprintf("\nSaved: results/dims50_break_structure%s.csv\n", SUFFIX))
cat("Done.\n")
