#!/usr/bin/env Rscript
# =============================================================================
# 04_markers.R — FindAllMarkers
# =============================================================================

#' Run marker gene detection on a Seurat object
#'
#' @param obj Seurat object (clustered)
#' @param params Pipeline parameters list
#' @param seed Random seed (passed to FindAllMarkers random.seed)
#' @param timings Existing timings list
#' @return List with: obj (markers stored in misc$markers), markers (data frame), timings
run_markers <- function(obj, params, seed, timings = list()) {

  t0 <- proc.time()
  markers <- Seurat::FindAllMarkers(
    obj,
    only.pos         = params$markers$only_pos,
    min.pct          = params$markers$min_pct,
    logfc.threshold  = params$markers$logfc_threshold,
    test.use         = params$markers$test_use,
    base             = params$markers$base,
    random.seed      = seed,
    verbose          = FALSE
  )
  timings <- log_step_timing("FindAllMarkers", t0, timings)

  # Store markers in the Seurat object's misc slot for later retrieval
  obj@misc$markers <- markers

  list(obj = obj, markers = markers, timings = timings)
}
