#!/usr/bin/env Rscript
# =============================================================================
# 05_run_pipeline.R — Master pipeline script (parametrized via CLI args)
# =============================================================================
# Usage:
#   Rscript src/R/05_run_pipeline.R \
#     --dataset pbmc10k \
#     --seed 42 \
#     --blas OPENBLAS \
#     --threads 1 \
#     --version 5.4.0 \
#     --env host
# =============================================================================

library(argparse)
library(Seurat)
library(here)

# --- Source pipeline modules ---
source(here("src", "R", "config.R"))
source(here("src", "R", "utils", "logging.R"))
source(here("src", "R", "utils", "blas_check.R"))
source(here("src", "R", "utils", "io.R"))
source(here("src", "R", "01_preprocess.R"))
source(here("src", "R", "02_reduce.R"))
source(here("src", "R", "03_cluster.R"))
source(here("src", "R", "04_markers.R"))

# --- Parse CLI arguments ---
parser <- ArgumentParser(description = "Run Seurat scRNA-seq pipeline")
parser$add_argument("--dataset",  required = TRUE, help = "Dataset ID (e.g., pbmc10k)")
parser$add_argument("--seed",     required = TRUE, type = "integer", help = "Random seed")
parser$add_argument("--blas",     required = TRUE, help = "BLAS backend name")
parser$add_argument("--threads",  required = TRUE, type = "integer", help = "Number of threads")
parser$add_argument("--version",  default = "5.4.0", help = "Seurat version tag")
parser$add_argument("--env",      default = "host", help = "Environment: host or docker")
args <- parser$parse_args()

# --- Setup ---
config <- load_config()
params <- config$params$pipeline
ds_config <- config$datasets[[args$dataset]]

if (is.null(ds_config)) {
  stop("Unknown dataset: ", args$dataset,
       ". Available: ", paste(names(config$datasets), collapse = ", "))
}

run_id <- make_run_id(args$dataset, args$blas, args$threads, args$seed,
                       args$version, args$env)
out_dir <- run_output_path(args$dataset, args$blas, args$threads, args$seed,
                            args$version, args$env)

message("=== Pipeline Start ===")
message("Run ID:   ", run_id)
message("Dataset:  ", ds_config$name)
message("Seed:     ", args$seed)
message("BLAS:     ", args$blas)
message("Threads:  ", args$threads)
message("Version:  ", args$version)
message("Env:      ", args$env)
message("Output:   ", out_dir)

# --- Verify BLAS ---
print_blas_summary()
verify_blas(args$blas, strict = FALSE)

# --- Load data ---
pipeline_start <- timer_start()
timings <- list()

# Datasets are 10x filtered HDF5 files, except those flagged `format: "mtx"`
# in config/datasets.yaml, which are 10x MEX directories.
is_mtx <- identical(ds_config$format, "mtx")
data_file <- file.path(config$paths$data,
                       paste0(ds_config$output_prefix,
                              if (is_mtx) "_filtered_mtx" else "_filtered.h5"))
if (!file.exists(data_file)) {
  stop("Data file not found: ", data_file, "\nSee docs/setup_guide.md for download instructions.")
}

t0 <- timer_start()
obj <- if (is_mtx) Seurat::Read10X(data_file) else Seurat::Read10X_h5(data_file)
obj <- Seurat::CreateSeuratObject(counts = obj, project = args$dataset,
                                   min.cells = 3, min.features = 200)
timings <- log_step_timing("LoadData", t0, timings)

message("Cells: ", ncol(obj), " | Genes: ", nrow(obj))

# --- Run pipeline steps ---
# 1. Preprocess
result <- run_preprocess(obj, params, timings)
obj <- result$obj; timings <- result$timings

# 2. Dimensionality reduction
result <- run_reduction(obj, params, args$seed, timings)
obj <- result$obj; timings <- result$timings

# 3. Clustering
result <- run_clustering(obj, params, args$seed, timings)
obj <- result$obj; timings <- result$timings

# 4. Markers
result <- run_markers(obj, params, args$seed, timings)
obj <- result$obj; timings <- result$timings
markers <- result$markers

# --- Save results ---
total_time <- timer_elapsed(pipeline_start)
timings <- log_step_timing("TotalPipeline", pipeline_start, timings)

# Session metadata
metadata <- capture_session_metadata(
  seed       = args$seed,
  blas_name  = args$blas,
  threads    = args$threads,
  dataset_id = args$dataset,
  extra      = list(
    run_id   = run_id,
    env      = args$env,
    seurat_version_arg = args$version,
    n_cells  = ncol(obj),
    n_genes  = nrow(obj),
    n_clusters = length(unique(Seurat::Idents(obj))),
    n_markers  = nrow(markers),
    timings  = timings
  )
)

# Save Seurat object + metadata
save_run(obj, out_dir, run_id, metadata)

# Save markers separately as CSV
markers_path <- file.path(out_dir, paste0(run_id, "_markers.csv"))
readr::write_csv(markers, markers_path)

# Save per-run provenance metadata
log_path <- file.path(config$paths$run_metadata, paste0(run_id, ".json"))
save_session_log(metadata, log_path)

message("\n=== Pipeline Complete ===")
message("Total wall time: ", round(total_time[["elapsed"]], 1), "s")
message("Clusters: ", length(unique(Seurat::Idents(obj))))
message("Markers:  ", nrow(markers), " genes")
