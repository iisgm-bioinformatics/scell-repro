# =============================================================================
# paths.R — Centralised paths and pipeline grid (single source of truth)
# =============================================================================
# Source this file at the top of any analysis script:
#
#   source(here::here("src/R/paths.R"))
#
# What this file exposes:
#   * Output directory constants (RESULTS_DIR, RUNS_DIR, CSV_DIR, LOGS_DIR,
#     FIGURES_DIR)
#   * Pipeline grid: DATASETS (canonical order), SEEDS, DIMS_LEVELS
#   * Pipeline parameters used when stored runs are reclustered: PIPE_DIMS,
#     PIPE_K_PARAM, PIPE_RES, PIPE_ALG (from config/experiment_params.yaml)
#   * Helpers: csv_path(), log_path(), runs_path(), run_rds(),
#     stop_if_failed()
#
# Conventions:
#   * SEEDS is loaded from config/experiment_params.yaml.
#   * DATASETS is kept as an explicit literal here (canonical figure-facet
#     order) and validated against config/datasets.yaml so the two cannot
#     silently drift.
#   * Sourcing this file ensures that CSV_DIR / LOGS_DIR / FIGURES_DIR exist.
# =============================================================================

suppressPackageStartupMessages({
  library(here)
  library(yaml)
})

# --- Output directories ------------------------------------------------------
RESULTS_DIR <- here::here("results")
RUNS_DIR    <- file.path(RESULTS_DIR, "runs")     # one dir per pipeline run
CSV_DIR     <- file.path(RESULTS_DIR, "csv")      # aggregated analysis outputs
LOGS_DIR    <- file.path(RESULTS_DIR, "logs")     # per-script .log files
FIGURES_DIR <- file.path(RESULTS_DIR, "figures")  # publication TIFFs

for (.d in c(CSV_DIR, LOGS_DIR, FIGURES_DIR)) {
  dir.create(.d, recursive = TRUE, showWarnings = FALSE)
}
rm(.d)

# --- Pipeline grid -----------------------------------------------------------
# Canonical dataset list. Order is load-bearing for figure facets — keep stable.
# To add a dataset: also add it to config/datasets.yaml; the validation below
# will fail loudly if the two ever drift.
DATASETS    <- c("pbmc5k", "pbmc10k", "mouse_brain", "heart_e18")
# Larger datasets, run in the 14 configurations of the full grid and counted
# apart from it. LARGE_DATASET_SEEDS is set below, once SEEDS has been read.
LARGE_DATASETS      <- c("pbmc68k", "lung65k")
LARGE_DATASET       <- LARGE_DATASETS[1]   # default for scripts that take one
DIMS_LEVELS <- c(10, 20, 30, 40, 50)

# BLAS libraries of the Docker images, in the order used in tables and figures.
BLAS_LIBS <- c("netlib", "openblas", "mkl")

# dims levels at which stored runs are reclustered to compare the biological
# readout (marker genes, reference annotation).
DIMS_READOUT_LEVELS <- c(15, 20, 30, 40, 50)

# Two standardised variances closer than this count as tied at the
# variable-feature cut-off.
TIE_TOL <- 1e-9

local({
  cfg_dir   <- here::here("config")
  ds_yaml   <- yaml::read_yaml(file.path(cfg_dir, "datasets.yaml"))
  yaml_keys <- names(ds_yaml$datasets)
  if (!setequal(DATASETS, yaml_keys)) {
    stop("paths.R DATASETS and config/datasets.yaml are out of sync.\n",
         "  paths.R: ", paste(DATASETS, collapse = ", "), "\n",
         "  yaml   : ", paste(yaml_keys, collapse = ", "))
  }
  if (!all(LARGE_DATASETS %in% names(ds_yaml$supplementary_datasets))) {
    stop("paths.R LARGE_DATASETS are not all in config/datasets.yaml supplementary_datasets")
  }
  params <- yaml::read_yaml(file.path(cfg_dir, "experiment_params.yaml"))
  SEEDS  <<- as.integer(params$seeds)
  # Neighbour-graph and clustering parameters of the pipeline. Analysis scripts
  # that recluster stored runs take them from here, never from literals.
  PIPE_DIMS    <<- as.numeric(params$pipeline$neighbors$dims)
  PIPE_K_PARAM <<- as.numeric(params$pipeline$neighbors$k_param)
  PIPE_RES     <<- as.numeric(params$pipeline$clusters$resolution)
  PIPE_ALG     <<- as.numeric(params$pipeline$clusters$algorithm)
})

LARGE_DATASET_SEEDS <- SEEDS

# Scripts written for the four full-grid datasets that also take one of the
# larger datasets as an optional first argument use these two helpers. With no
# argument they behave, and name their outputs, as before.
large_dataset_arg <- function() {
  a <- commandArgs(trailingOnly = TRUE)
  if (length(a) == 0) return(NULL)
  if (!a[1] %in% LARGE_DATASETS) stop("Unknown supplementary dataset: ", a[1])
  a[1]
}
# File of an analysis written for the larger datasets (47, 53, 55, 56, 57):
# no suffix for the first one, _<dataset> for the others.
large_csv_name <- function(stem, ds) {
  sprintf("%s%s.csv", stem, if (ds == LARGE_DATASET) "" else paste0("_", ds))
}

# --- Convenience helpers -----------------------------------------------------
csv_path  <- function(name) file.path(CSV_DIR, name)
log_path  <- function(name) file.path(LOGS_DIR, name)
runs_path <- function(...) file.path(RUNS_DIR, ...)
# Stored Seurat object of one pipeline run, from its run ID.
run_rds   <- function(rid) file.path(RUNS_DIR, rid, paste0(rid, ".rds"))

# Stop if any task of a parallel::mclapply call failed.
stop_if_failed <- function(res) {
  failed <- sapply(res, inherits, "try-error")
  if (any(failed)) stop("Task(s) failed:\n", paste(unlist(res[failed]), collapse = "\n"))
  invisible(res)
}
