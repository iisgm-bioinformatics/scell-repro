#!/usr/bin/env Rscript
# =============================================================================
# 01_preprocess.R — NormalizeData, FindVariableFeatures, ScaleData
# =============================================================================
# This script is sourced by the master pipeline (05_run_pipeline.R).
# It expects: seurat_obj, params (from config)

#' Run preprocessing steps on a Seurat object
#'
#' @param obj Seurat object (raw counts loaded)
#' @param params Pipeline parameters list (from config)
#' @param timings Existing timings list to append to
#' @return List with: obj (processed Seurat object), timings (updated)
run_preprocess <- function(obj, params, timings = list()) {

  # --- NormalizeData ---
  t0 <- proc.time()
  obj <- Seurat::NormalizeData(
    obj,
    normalization.method = params$normalize$method,
    scale.factor         = params$normalize$scale_factor,
    verbose              = FALSE
  )
  timings <- log_step_timing("NormalizeData", t0, timings)

  # --- FindVariableFeatures ---
  t0 <- proc.time()
  obj <- Seurat::FindVariableFeatures(
    obj,
    selection.method = params$variable_features$selection_method,
    nfeatures        = params$variable_features$nfeatures,
    verbose          = FALSE
  )
  timings <- log_step_timing("FindVariableFeatures", t0, timings)

  # --- ScaleData ---
  t0 <- proc.time()
  obj <- Seurat::ScaleData(obj, verbose = FALSE)
  timings <- log_step_timing("ScaleData", t0, timings)

  list(obj = obj, timings = timings)
}
