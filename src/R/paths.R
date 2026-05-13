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
#   * Helpers: csv_path(), log_path(), runs_path()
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
DIMS_LEVELS <- c(10, 20, 30, 40, 50)

local({
  cfg_dir   <- here::here("config")
  ds_yaml   <- yaml::read_yaml(file.path(cfg_dir, "datasets.yaml"))
  yaml_keys <- names(ds_yaml$datasets)
  if (!setequal(DATASETS, yaml_keys)) {
    stop("paths.R DATASETS and config/datasets.yaml are out of sync.\n",
         "  paths.R: ", paste(DATASETS, collapse = ", "), "\n",
         "  yaml   : ", paste(yaml_keys, collapse = ", "))
  }
  params <- yaml::read_yaml(file.path(cfg_dir, "experiment_params.yaml"))
  SEEDS  <<- as.integer(params$seeds)
})

# --- Convenience helpers -----------------------------------------------------
csv_path  <- function(name) file.path(CSV_DIR, name)
log_path  <- function(name) file.path(LOGS_DIR, name)
runs_path <- function(...) file.path(RUNS_DIR, ...)
