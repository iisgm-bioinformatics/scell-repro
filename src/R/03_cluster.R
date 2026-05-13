#!/usr/bin/env Rscript
# =============================================================================
# 03_cluster.R — FindNeighbors, FindClusters
# =============================================================================

#' Run clustering on a Seurat object
#'
#' @param obj Seurat object (with PCA computed)
#' @param params Pipeline parameters list
#' @param seed Random seed (for FindClusters if applicable)
#' @param timings Existing timings list
#' @return List with: obj, timings
run_clustering <- function(obj, params, seed, timings = list()) {

  # --- FindNeighbors ---
  t0 <- proc.time()
  obj <- Seurat::FindNeighbors(
    obj,
    dims    = 1:params$neighbors$dims,
    k.param = params$neighbors$k_param,
    verbose = FALSE
  )
  timings <- log_step_timing("FindNeighbors", t0, timings)

  # --- FindClusters ---
  t0 <- proc.time()
  obj <- Seurat::FindClusters(
    obj,
    resolution  = params$clusters$resolution,
    algorithm   = params$clusters$algorithm,
    random.seed = seed,
    verbose     = FALSE
  )
  timings <- log_step_timing("FindClusters", t0, timings)

  list(obj = obj, timings = timings)
}
