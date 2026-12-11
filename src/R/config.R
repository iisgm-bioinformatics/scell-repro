# =============================================================================
# config.R — Load experiment configuration from YAML
# =============================================================================

library(yaml)

#' Load experiment parameters from YAML config
#'
#' @param config_dir Path to config directory (default: "config")
#' @return List with experiment parameters and dataset definitions
load_config <- function(config_dir = here::here("config")) {
  params <- yaml::read_yaml(file.path(config_dir, "experiment_params.yaml"))
  datasets <- yaml::read_yaml(file.path(config_dir, "datasets.yaml"))

  config <- list(
    params = params,
    # Full-grid datasets plus the larger ones (counted apart from the grid)
    datasets = c(datasets$datasets, datasets$supplementary_datasets)
  )

  # Derive paths
  config$paths <- list(
    base     = here::here(),
    data     = here::here("data"),
    runs     = here::here(params$output$runs_dir),
    figures  = here::here(params$output$figures_dir),
    run_metadata = here::here(params$output$run_metadata_dir)
  )

  config
}

#' Build the output path for a single run
#'
#' @param dataset_id Dataset identifier (e.g., "pbmc10k")
#' @param blas BLAS backend name
#' @param threads Number of threads
#' @param seed Random seed
#' @param version Seurat version string
#' @param env "host" or "docker"
#' @param base_dir Base results directory
#' @return Character string with the run output directory path
run_output_path <- function(dataset_id, blas, threads, seed, version = "5.4.0",
                            env = "host", base_dir = "results/runs") {
  run_id <- sprintf("%s__%s_%s_t%d_s%03d_v%s",
                    dataset_id, env, tolower(blas), threads, seed,
                    gsub("\\.", "", version))
  file.path(base_dir, run_id)
}

#' Build a run ID string
#'
#' @inheritParams run_output_path
#' @return Character string run identifier
make_run_id <- function(dataset_id, blas, threads, seed, version = "5.4.0",
                        env = "host") {
  sprintf("%s__%s_%s_t%d_s%03d_v%s",
          dataset_id, env, tolower(blas), threads, seed,
          gsub("\\.", "", version))
}
