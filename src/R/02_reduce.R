#!/usr/bin/env Rscript
# =============================================================================
# 02_reduce.R — RunPCA, RunUMAP
# =============================================================================

#' Run dimensionality reduction on a Seurat object
#'
#' @param obj Seurat object (preprocessed)
#' @param params Pipeline parameters list
#' @param seed Random seed
#' @param timings Existing timings list
#' @return List with: obj, timings
run_reduction <- function(obj, params, seed, timings = list()) {

  # --- RunPCA ---
  t0 <- proc.time()
  obj <- Seurat::RunPCA(
    obj,
    npcs     = params$pca$npcs,
    seed.use = seed,
    verbose  = FALSE
  )
  timings <- log_step_timing("RunPCA", t0, timings)

  # --- RunUMAP ---
  t0 <- proc.time()
  obj <- Seurat::RunUMAP(
    obj,
    dims        = 1:params$umap$dims,
    seed.use    = seed,
    n.neighbors = params$umap$n_neighbors,
    min.dist    = params$umap$min_dist,
    metric      = params$umap$metric,
    verbose     = FALSE
  )
  timings <- log_step_timing("RunUMAP", t0, timings)

  list(obj = obj, timings = timings)
}
