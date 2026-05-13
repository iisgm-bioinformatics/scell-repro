#!/usr/bin/env Rscript
# =============================================================================
# 10_compare_blas_annoy.R — Compare results across BLAS implementations (Annoy KNN)
# =============================================================================
# Reads all _meta.json files from results/runs/ and compares:
#   1. Cluster counts and marker counts across BLAS for same dataset+seed
#   2. Timing differences across BLAS
#   3. Cell-level cluster assignment agreement (from .rds objects)
# =============================================================================

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
})

source(here::here("src/R/paths.R"))

# ---- 1. Load all metadata ----
runs_dir <- RUNS_DIR
meta_files <- list.files(runs_dir, pattern = "_meta\\.json$", recursive = TRUE, full.names = TRUE)
cat("Found", length(meta_files), "meta files\n")

read_meta <- function(f) {
  m <- fromJSON(f)
  timings <- as.data.table(m$extra$timings)
  data.table(
    run_id     = m$extra$run_id,
    dataset    = m$extra$dataset_id %||% m$dataset_id,
    blas       = m$blas_name,
    env        = m$extra$env,
    seed       = m$seed,
    n_cells    = m$extra$n_cells,
    n_genes    = m$extra$n_genes,
    n_clusters = m$extra$n_clusters,
    n_markers  = m$extra$n_markers,
    r_version  = m$r_version,
    seurat_version = m$seurat_version,
    blas_library   = m$blas_library,
    total_wall_s   = timings[step == "TotalPipeline", wall_s],
    pca_wall_s     = timings[step == "RunPCA", wall_s],
    umap_wall_s    = timings[step == "RunUMAP", wall_s],
    markers_wall_s = timings[step == "FindAllMarkers", wall_s],
    cluster_wall_s = timings[step == "FindClusters", wall_s],
    normalize_wall_s = timings[step == "NormalizeData", wall_s],
    neighbors_wall_s = timings[step == "FindNeighbors", wall_s]
  )
}

dt <- rbindlist(lapply(meta_files, read_meta))

# Filter to single-threaded Docker runs only, AND restrict to the three base
# BLAS variants tested on the BLAS axis. Without the second filter, runs from
# the ISA grid (MKL-AVX2, MKL-SSE4_2, MKL-AVX512) and coretype grid
# (OPENBLAS_PRESCOTT, OPENBLAS_NEHALEM, OPENBLAS_HASWELL, OPENBLAS_ZEN) get
# treated as additional BLAS levels, which over-counts the BLAS comparison.
# Symmetric with 17_compare_blas_exact.R, which hard-codes the same list.
# - _t1_ excludes the threading test (t2/t4)
# - env == "docker" keeps this a pure Docker BLAS comparison; host runs are
#   analyzed separately in 19_compare_host_vs_docker.R.
dt <- dt[grepl("_t1_", run_id) & env == "docker" &
         toupper(blas) %in% c("NETLIB", "OPENBLAS", "MKL")]

cat("\nLoaded", nrow(dt), "runs (single-threaded only)\n")
cat("BLAS implementations:", paste(unique(dt$blas), collapse = ", "), "\n")
cat("Datasets:", paste(unique(dt$dataset), collapse = ", "), "\n")
cat("Seeds:", min(dt$seed), "-", max(dt$seed), "\n\n")

# ---- 2. Cluster count comparison ----
cat("=" , rep("=", 70), "\n", sep = "")
cat("CLUSTER COUNT COMPARISON (same dataset + seed across BLAS)\n")
cat("=" , rep("=", 70), "\n", sep = "")

# Pivot: for each dataset+seed, compare n_clusters across BLAS
cluster_wide <- dcast(dt, dataset + seed ~ blas, value.var = "n_clusters")
blas_cols <- setdiff(names(cluster_wide), c("dataset", "seed"))

# Check if all BLAS give same cluster count
cluster_wide[, all_equal := apply(.SD, 1, function(x) length(unique(na.omit(x))) == 1), .SDcols = blas_cols]

for (ds in unique(cluster_wide$dataset)) {
  sub <- cluster_wide[dataset == ds]
  n_agree <- sum(sub$all_equal)
  n_total <- nrow(sub)
  cat(sprintf("\n  %s: %d/%d seeds have identical cluster counts across all BLAS\n", ds, n_agree, n_total))
  if (n_agree < n_total) {
    disagree <- sub[all_equal == FALSE]
    cat("  Disagreements:\n")
    print(disagree[, .SD, .SDcols = c("seed", blas_cols)])
  }
}

# ---- 3. Marker count comparison ----
cat("\n")
cat("=" , rep("=", 70), "\n", sep = "")
cat("MARKER COUNT COMPARISON (same dataset + seed across BLAS)\n")
cat("=" , rep("=", 70), "\n", sep = "")

marker_wide <- dcast(dt, dataset + seed ~ blas, value.var = "n_markers")
marker_wide[, all_equal := apply(.SD, 1, function(x) length(unique(na.omit(x))) == 1), .SDcols = blas_cols]

for (ds in unique(marker_wide$dataset)) {
  sub <- marker_wide[dataset == ds]
  n_agree <- sum(sub$all_equal)
  n_total <- nrow(sub)
  cat(sprintf("\n  %s: %d/%d seeds have identical marker counts across all BLAS\n", ds, n_agree, n_total))
}

# ---- 4. Timing comparison ----
cat("\n")
cat("=" , rep("=", 70), "\n", sep = "")
cat("TIMING COMPARISON (median wall seconds by BLAS and dataset)\n")
cat("=" , rep("=", 70), "\n", sep = "")

timing_summary <- dt[, .(
  median_total   = median(total_wall_s),
  sd_total       = sd(total_wall_s),
  median_pca     = median(pca_wall_s),
  median_markers = median(markers_wall_s),
  median_umap    = median(umap_wall_s),
  n_runs         = .N
), by = .(dataset, blas)]

setorder(timing_summary, dataset, blas)

for (ds in unique(timing_summary$dataset)) {
  cat(sprintf("\n  %s:\n", ds))
  sub <- timing_summary[dataset == ds]
  for (i in seq_len(nrow(sub))) {
    r <- sub[i]
    cat(sprintf("    %-12s  total=%6.1fs (sd=%.1f)  PCA=%5.1fs  markers=%5.1fs  UMAP=%5.1fs  [n=%d]\n",
                r$blas, r$median_total, r$sd_total, r$median_pca, r$median_markers, r$median_umap, r$n_runs))
  }
}

# ---- 5. Cell-level cluster assignment comparison ----
cat("\n")
cat("=" , rep("=", 70), "\n", sep = "")
cat("CELL-LEVEL CLUSTER ASSIGNMENT AGREEMENT\n")
cat("(Adjusted Rand Index between BLAS pairs, same dataset+seed)\n")
cat("=" , rep("=", 70), "\n", sep = "")

# Load mclust for ARI if available, otherwise use a simple implementation
ari_available <- requireNamespace("mclust", quietly = TRUE)
if (!ari_available) {
  # Simple ARI implementation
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
} else {
  adjustedRandIndex <- mclust::adjustedRandIndex
}

# For each dataset, pick 5 representative seeds and compare cluster assignments
blas_list <- sort(unique(dt$blas))
blas_pairs <- combn(blas_list, 2, simplify = FALSE)

ari_results <- list()

for (ds in unique(dt$dataset)) {
  seeds_to_check <- sort(unique(dt[dataset == ds, seed]))

  for (s in seeds_to_check) {
    for (pair in blas_pairs) {
      b1 <- pair[1]
      b2 <- pair[2]

      rid1 <- dt[dataset == ds & seed == s & blas == b1, run_id][1]
      rid2 <- dt[dataset == ds & seed == s & blas == b2, run_id][1]

      if (is.na(rid1) || is.na(rid2)) next

      rds1 <- file.path(runs_dir, rid1, paste0(rid1, ".rds"))
      rds2 <- file.path(runs_dir, rid2, paste0(rid2, ".rds"))

      if (!file.exists(rds1) || !file.exists(rds2)) next

      obj1 <- readRDS(rds1)
      obj2 <- readRDS(rds2)

      cl1 <- as.character(obj1@meta.data$seurat_clusters)
      cl2 <- as.character(obj2@meta.data$seurat_clusters)

      # Check exact match
      exact_match <- identical(cl1, cl2)
      ari <- adjustedRandIndex(cl1, cl2)

      ari_results[[length(ari_results) + 1]] <- data.table(
        dataset = ds, seed = s, blas1 = b1, blas2 = b2,
        exact_match = exact_match, ari = ari
      )
    }
  }
  cat(sprintf("  %s: processed %d seeds\n", ds, length(seeds_to_check)))
}

if (length(ari_results) > 0) {
  ari_dt <- rbindlist(ari_results)
  ari_dt[, pair := paste(blas1, "vs", blas2)]

  cat("\n  Summary by BLAS pair:\n")
  ari_summary <- ari_dt[, .(
    exact_matches = sum(exact_match),
    total         = .N,
    pct_exact     = round(100 * mean(exact_match), 1),
    mean_ari      = round(mean(ari), 6),
    min_ari       = round(min(ari), 6)
  ), by = .(pair)]

  for (i in seq_len(nrow(ari_summary))) {
    r <- ari_summary[i]
    cat(sprintf("    %-25s  exact=%d/%d (%5.1f%%)  mean_ARI=%.6f  min_ARI=%.6f\n",
                r$pair, r$exact_matches, r$total, r$pct_exact, r$mean_ari, r$min_ari))
  }

  # Per-dataset breakdown
  cat("\n  Per dataset:\n")
  ari_by_ds <- ari_dt[, .(
    exact_matches = sum(exact_match),
    total         = .N,
    pct_exact     = round(100 * mean(exact_match), 1),
    mean_ari      = round(mean(ari), 6)
  ), by = .(dataset, pair)]
  setorder(ari_by_ds, dataset, pair)

  for (ds in unique(ari_by_ds$dataset)) {
    cat(sprintf("\n    %s:\n", ds))
    sub <- ari_by_ds[dataset == ds]
    for (i in seq_len(nrow(sub))) {
      r <- sub[i]
      cat(sprintf("      %-25s  exact=%d/%d (%5.1f%%)  mean_ARI=%.6f\n",
                  r$pair, r$exact_matches, r$total, r$pct_exact, r$mean_ari))
    }
  }

  # Persist per-pair results so the Annoy comparison count is CSV-traceable
  # (parallel to 17_compare_blas_exact.R writing blas_exact_results.csv).
  out_dt <- ari_dt[, .(dataset, seed,
                       ref_blas = blas1, test_blas = blas2,
                       ari, exact_match)]
  fwrite(out_dt, csv_path("blas_annoy_results.csv"))
  cat(sprintf("\nResults saved to: %s\n", csv_path("blas_annoy_results.csv")))
}

cat("\n\nDone.\n")
