# =============================================================================
# io.R — Save/load Seurat objects and results with embedded metadata
# =============================================================================

#' Save a Seurat object with run metadata
#'
#' Stores the Seurat object as RDS along with a companion JSON metadata file.
#'
#' @param seurat_obj Seurat object
#' @param output_dir Directory to save into
#' @param run_id Run identifier string
#' @param metadata Named list of run metadata (from capture_session_metadata)
#' @param step Optional step name (for stepwise saves)
save_run <- function(seurat_obj, output_dir, run_id, metadata = list(),
                     step = NULL) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  suffix <- if (!is.null(step)) paste0("_", step) else ""
  rds_path  <- file.path(output_dir, paste0(run_id, suffix, ".rds"))
  meta_path <- file.path(output_dir, paste0(run_id, suffix, "_meta.json"))

  saveRDS(seurat_obj, rds_path)
  message("[IO] Seurat object saved: ", rds_path)

  if (length(metadata) > 0) {
    jsonlite::write_json(metadata, meta_path, pretty = TRUE, auto_unbox = TRUE)
    message("[IO] Metadata saved: ", meta_path)
  }

  invisible(rds_path)
}

#' Load a Seurat object from a run directory
#'
#' @param output_dir Directory containing run files
#' @param run_id Run identifier string
#' @param step Optional step name
#' @return Seurat object
load_run <- function(output_dir, run_id, step = NULL) {
  suffix <- if (!is.null(step)) paste0("_", step) else ""
  rds_path <- file.path(output_dir, paste0(run_id, suffix, ".rds"))

  if (!file.exists(rds_path)) {
    stop("Run file not found: ", rds_path)
  }

  message("[IO] Loading: ", rds_path)
  readRDS(rds_path)
}

#' Save a data.frame/tibble as CSV with a header comment
#'
#' @param df Data frame to save
#' @param path Output CSV path
#' @param comment Optional comment string to prepend as # header
save_metrics_csv <- function(df, path, comment = NULL) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)

  if (!is.null(comment)) {
    writeLines(paste0("# ", comment), path)
    readr::write_csv(df, path, append = TRUE)
  } else {
    readr::write_csv(df, path)
  }
  message("[IO] Metrics saved: ", path)
}

#' Load a metrics CSV
#'
#' @param path CSV file path
#' @return Tibble
load_metrics_csv <- function(path) {
  readr::read_csv(path, comment = "#", show_col_types = FALSE)
}
