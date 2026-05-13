# =============================================================================
# logging.R — Session info, BLAS detection, and timing capture
# =============================================================================

library(jsonlite)

#' Capture full session metadata as a list
#'
#' Records R version, Seurat version, BLAS library, platform info, and
#' all loaded packages. Designed for JSON serialization.
#'
#' @param seed The seed used for this run
#' @param blas_name Name of the BLAS backend (from config)
#' @param threads Number of threads set
#' @param dataset_id Dataset identifier
#' @param extra Named list of additional metadata
#' @return Named list with session metadata
capture_session_metadata <- function(seed, blas_name, threads, dataset_id,
                                     extra = list()) {
  si <- sessionInfo()

  metadata <- list(
    timestamp    = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    hostname     = Sys.info()[["nodename"]],
    r_version    = paste(R.version$major, R.version$minor, sep = "."),
    platform     = R.version$platform,
    blas_library = si$BLAS,
    lapack_library = si$LAPACK,
    blas_name    = blas_name,
    threads      = threads,
    seed         = seed,
    dataset_id   = dataset_id,
    seurat_version = as.character(packageVersion("Seurat")),
    seuratobject_version = as.character(packageVersion("SeuratObject")),
    loaded_packages = sapply(si$otherPkgs, function(p) p$Version),
    extra        = extra
  )

  metadata
}

#' Save session metadata to JSON
#'
#' @param metadata List from capture_session_metadata()
#' @param output_path File path for the JSON output
save_session_log <- function(metadata, output_path) {
  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
  jsonlite::write_json(metadata, output_path, pretty = TRUE, auto_unbox = TRUE)
  message("[LOG] Session metadata saved to: ", output_path)
}

#' Timer utility: start timing
#'
#' @return proc.time() snapshot
timer_start <- function() {
  proc.time()
}

#' Timer utility: elapsed time since start
#'
#' @param start_time proc.time() snapshot from timer_start()
#' @return Named numeric vector (user, system, elapsed) in seconds
timer_elapsed <- function(start_time) {
  elapsed <- proc.time() - start_time
  c(user = elapsed[["user.self"]],
    system = elapsed[["sys.self"]],
    elapsed = elapsed[["elapsed"]])
}

#' Log a pipeline step timing
#'
#' @param step_name Name of the pipeline step
#' @param start_time proc.time() snapshot from timer_start()
#' @param timings_list Existing list to append to (or NULL to start fresh)
#' @return Updated timings list
log_step_timing <- function(step_name, start_time, timings_list = NULL) {
  elapsed <- timer_elapsed(start_time)
  entry <- list(
    step    = step_name,
    user_s  = elapsed[["user"]],
    sys_s   = elapsed[["system"]],
    wall_s  = elapsed[["elapsed"]]
  )

  if (is.null(timings_list)) {
    timings_list <- list()
  }
  timings_list[[length(timings_list) + 1]] <- entry
  message(sprintf("[TIMING] %s: %.2fs (wall)", step_name, elapsed[["elapsed"]]))

  timings_list
}
