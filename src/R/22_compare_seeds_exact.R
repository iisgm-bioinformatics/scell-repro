#!/usr/bin/env Rscript
# =============================================================================
# 22_compare_seeds_exact.R — Seed variation: Annoy vs RANN disentanglement
# =============================================================================
# Purpose: determine whether Annoy's stochastic KNN contributes to the seed
# variation (ARI 0.81-1.0), or whether it is entirely Louvain.
#
# Method:
#   For each (dataset, seed), recluster with RANN (exact KNN, deterministic
#   given the PCA) + FindClusters with the pipeline's own random.seed.
#   Compare seed 1 (reference) against seeds 2-30 for both:
#     - Annoy layer (saved seurat_clusters)
#     - RANN layer (reclustered here)
#
# Interpretation:
#   RANN ARI ≈ Annoy ARI → Annoy adds no stochastic variation; all from Louvain
#   RANN ARI > Annoy ARI → Annoy approximation contributes variation
#
# Additionally checks whether RANN KNN graphs are identical across seeds
# (they should be, if PCA is seed-invariant in PCs 1-30).
#
# BLAS: MKL Docker t1 (arbitrary choice — BLAS is irrelevant for this test)
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

source(here::here("src/R/paths.R"))

runs_dir <- RUNS_DIR
datasets <- DATASETS
seeds    <- SEEDS
REF_SEED <- 1

DIMS    <- 30   # Must match config/experiment_params.yaml → pipeline.neighbors.dims
K_PARAM <- 20
RES     <- 0.8
ALG     <- 1

adjustedRandIndex <- function(x, y) {
  tab <- table(x, y)
  a   <- sum(choose(tab, 2))
  b   <- sum(choose(rowSums(tab), 2))
  cc  <- sum(choose(colSums(tab), 2))
  n   <- sum(tab); d <- choose(n, 2)
  expected <- b * cc / d; max_val <- (b + cc) / 2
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

run_id <- function(ds, seed) {
  sprintf("%s__docker_mkl_t1_s%03d_v540", ds, seed)
}
rds_for <- function(rid) file.path(runs_dir, rid, paste0(rid, ".rds"))

recluster_exact <- function(obj, seed) {
  obj <- FindNeighbors(obj, dims = 1:DIMS, k.param = K_PARAM,
                       nn.method = "rann", verbose = FALSE)
  obj <- FindClusters(obj, resolution = RES, algorithm = ALG,
                      random.seed = seed, verbose = FALSE)
  obj
}

cat("=======================================================================\n")
cat("SEED VARIATION: ANNOY vs RANN DISENTANGLEMENT\n")
cat("=======================================================================\n")
cat("BLAS: MKL Docker t1 | Reference seed:", REF_SEED, "\n")
cat("dims=1:", DIMS, " k=", K_PARAM, " res=", RES, "\n\n", sep = "")

results <- list()

for (ds in datasets) {
  cat("===", toupper(ds), "===\n\n")

  # --- Load and recluster reference ---
  rid_ref <- run_id(ds, REF_SEED)
  obj_ref <- readRDS(rds_for(rid_ref))
  cl_ref_annoy <- as.character(obj_ref$seurat_clusters)

  obj_ref_x <- recluster_exact(obj_ref, REF_SEED)
  cl_ref_rann <- as.character(obj_ref_x$seurat_clusters)
  # Save reference KNN graph (nn.idx) for graph-identity check
  knn_ref <- obj_ref_x@graphs$RNA_nn
  rm(obj_ref); gc(verbose = FALSE)

  total_cells <- length(cl_ref_annoy)
  knn_identical_count <- 0
  n_compared <- 0

  for (s in seeds) {
    if (s == REF_SEED) next

    rid_s <- run_id(ds, s)
    p_s   <- rds_for(rid_s)
    if (!file.exists(p_s)) next

    obj_s <- readRDS(p_s)

    # --- Annoy layer (saved) ---
    cl_s_annoy <- as.character(obj_s$seurat_clusters)
    ari_annoy  <- adjustedRandIndex(cl_ref_annoy, cl_s_annoy)
    nd_annoy   <- align_and_count_diff(cl_ref_annoy, cl_s_annoy)

    # --- RANN layer (reclustered with seed s) ---
    obj_s_x   <- recluster_exact(obj_s, s)
    cl_s_rann <- as.character(obj_s_x$seurat_clusters)
    ari_rann   <- adjustedRandIndex(cl_ref_rann, cl_s_rann)
    nd_rann    <- align_and_count_diff(cl_ref_rann, cl_s_rann)

    # --- KNN graph identity check ---
    knn_s <- obj_s_x@graphs$RNA_nn
    graphs_identical <- identical(as.matrix(knn_ref), as.matrix(knn_s))
    if (graphs_identical) knn_identical_count <- knn_identical_count + 1

    results[[length(results) + 1]] <- data.table(
      dataset = ds, seed = s,
      ari_annoy = ari_annoy, n_diff_annoy = nd_annoy,
      ari_rann  = ari_rann,  n_diff_rann  = nd_rann,
      knn_identical = graphs_identical
    )

    n_compared <- n_compared + 1
    rm(obj_s, obj_s_x, knn_s); gc(verbose = FALSE)
  }

  rm(obj_ref_x, knn_ref); gc(verbose = FALSE)

  # --- Per-dataset summary ---
  dt <- rbindlist(results[sapply(results, function(r) r$dataset[1] == ds)])
  cat(sprintf("  %d cells, %d seed comparisons (vs ref seed %d)\n",
              total_cells, n_compared, REF_SEED))
  cat(sprintf("  Annoy: ARI mean=%.4f  min=%.4f  max=%.4f  cells_diff mean=%.1f max=%d (%.2f%%)\n",
              mean(dt$ari_annoy), min(dt$ari_annoy), max(dt$ari_annoy),
              mean(dt$n_diff_annoy), max(dt$n_diff_annoy),
              100 * max(dt$n_diff_annoy) / total_cells))
  cat(sprintf("  RANN : ARI mean=%.4f  min=%.4f  max=%.4f  cells_diff mean=%.1f max=%d (%.2f%%)\n",
              mean(dt$ari_rann), min(dt$ari_rann), max(dt$ari_rann),
              mean(dt$n_diff_rann), max(dt$n_diff_rann),
              100 * max(dt$n_diff_rann) / total_cells))
  cat(sprintf("  KNN graphs identical across seeds: %d / %d\n\n",
              knn_identical_count, n_compared))
}

# --- Global summary ---
if (length(results) > 0) {
  dt_all <- rbindlist(results)

  cat("=======================================================================\n")
  cat("GLOBAL SUMMARY\n")
  cat("=======================================================================\n\n")

  cat(sprintf("Total comparisons: %d (4 datasets × 29 seeds)\n\n", nrow(dt_all)))

  cat(sprintf("Annoy: ARI mean=%.4f  min=%.4f  max=%.4f\n",
              mean(dt_all$ari_annoy), min(dt_all$ari_annoy), max(dt_all$ari_annoy)))
  cat(sprintf("RANN : ARI mean=%.4f  min=%.4f  max=%.4f\n",
              mean(dt_all$ari_rann), min(dt_all$ari_rann), max(dt_all$ari_rann)))

  cat(sprintf("\nKNN graphs identical across seeds: %d / %d\n",
              sum(dt_all$knn_identical), nrow(dt_all)))

  # Per-dataset Annoy vs RANN comparison
  cat("\nPer-dataset Annoy vs RANN (mean ARI):\n")
  for (ds in datasets) {
    sub <- dt_all[dataset == ds]
    diff <- mean(sub$ari_rann) - mean(sub$ari_annoy)
    cat(sprintf("  %-12s  Annoy=%.4f  RANN=%.4f  Δ=%+.4f\n",
                ds, mean(sub$ari_annoy), mean(sub$ari_rann), diff))
  }

  # Statistical test: paired Wilcoxon on ARI_rann vs ARI_annoy
  wt <- wilcox.test(dt_all$ari_rann, dt_all$ari_annoy, paired = TRUE)
  cat(sprintf("\nPaired Wilcoxon (RANN vs Annoy ARI): V=%.0f, p=%.4g\n", wt$statistic, wt$p.value))

  fwrite(dt_all, csv_path("seeds_annoy_vs_rann.csv"))
  fwrite(
    data.table(
      test       = "wilcoxon_paired",
      comparison = "ari_rann_vs_ari_annoy",
      n          = nrow(dt_all),
      statistic  = unname(wt$statistic),
      p_value    = wt$p.value
    ),
    csv_path("seeds_wilcoxon.csv")
  )
  cat("\nResults saved to:", csv_path("seeds_annoy_vs_rann.csv"), "\n")
  cat("Wilcoxon stats saved to:", csv_path("seeds_wilcoxon.csv"), "\n")
}

cat("\nDone.\n")
