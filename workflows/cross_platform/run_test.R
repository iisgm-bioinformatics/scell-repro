#!/usr/bin/env Rscript
# =============================================================================
# run_test.R — Cross-platform reproducibility test (replaces run_test.sh)
# =============================================================================
# Works on macOS. Pure R — no bash required.
#
# Detects the native BLAS, then calls the standard pipeline (05_run_pipeline.R)
# with the detected BLAS name. Uses the SAME script as all other experiments.
#
# Usage:
#   Rscript workflows/cross_platform/run_test.R                   # pbmc10k, seed 1
#   Rscript workflows/cross_platform/run_test.R pbmc10k 1         # explicit
#   Rscript workflows/cross_platform/run_test.R pbmc5k 1          # different dataset
#
# Prerequisites:
#   1. Clone the repo and cd into it
#   2. Install R packages: Rscript workflows/cross_platform/restore_packages.R
#   3. Place dataset in data/<dataset>_filtered.h5
#
# Output:
#   results/runs/<dataset>__<os>_<blas>_t1_s<seed>_v540/
#     Same structure as all other pipeline runs (RDS + metadata JSON + markers)
#
# The run can then be compared on the Linux host using:
#   Rscript workflows/cross_platform/compare.R
# =============================================================================

# --- Parse arguments (positional) --------------------------------------------
cli_args <- commandArgs(trailingOnly = TRUE)
dataset  <- if (length(cli_args) >= 1) cli_args[1] else "pbmc10k"
seed     <- if (length(cli_args) >= 2) as.integer(cli_args[2]) else 1L

cat("=======================================================================\n")
cat("CROSS-PLATFORM REPRODUCIBILITY TEST\n")
cat("=======================================================================\n\n")

# --- Detect OS ----------------------------------------------------------------
os_name <- Sys.info()[["sysname"]]

env_label <- switch(os_name,
  "Darwin"  = "macos",
  "Linux"   = {
    cat("ERROR: This script is for macOS.\n")
    cat("On Linux, use the standard pipeline (workflows/run_single.sh).\n")
    quit(save = "no", status = 1)
  },
  {
    cat("ERROR: Unsupported OS:", os_name, "\n")
    quit(save = "no", status = 1)
  }
)

cat("OS:       ", env_label, " (", os_name, ")\n", sep = "")

# --- Detect BLAS (inline, same logic as detect_blas.R) ------------------------
blas_path <- sessionInfo()$BLAS

detect_blas <- function(os, path) {
  path_lower <- tolower(path)

  if (os == "Darwin") {
    if (grepl("veclib|accelerate", path_lower)) return("ACCELERATE")
    if (grepl("openblas", path_lower))          return("OPENBLAS")
    if (grepl("mkl", path_lower))               return("MKL")

    # libRblas.dylib may be a symlink
    if (grepl("librblas", path_lower)) {
      link_target <- tryCatch(Sys.readlink(path), error = function(e) "")
      if (nchar(link_target) > 0) {
        if (grepl("vecLib|Accelerate", link_target, ignore.case = TRUE))
          return("ACCELERATE")
        if (grepl("openblas", link_target, ignore.case = TRUE))
          return("OPENBLAS")
      }
      # On macOS, CRAN R ships linked to Accelerate by default.
      # libRblas may not be a symlink on ARM Macs but still uses Accelerate.
      return("ACCELERATE")
    }
  }

  return(NA_character_)
}

blas_name <- detect_blas(os_name, blas_path)

if (is.na(blas_name)) {
  cat("ERROR: Could not detect BLAS.\n")
  cat("  BLAS path reported by R: ", blas_path, "\n")
  cat("  Please report this path so detection can be added.\n")
  quit(save = "no", status = 1)
}

cat("BLAS:     ", blas_name, "\n")
cat("Dataset:  ", dataset, "\n")
cat("Seed:     ", seed, "\n\n")

# --- Verify dataset exists ----------------------------------------------------
# 10x HDF5 file, or a 10x MEX directory for the datasets flagged `format: "mtx"`
# in config/datasets.yaml.
data_file <- file.path("data", paste0(dataset, "_filtered.h5"))
data_dir  <- file.path("data", paste0(dataset, "_filtered_mtx"))

if (!file.exists(data_file) && !dir.exists(data_dir)) {
  cat("ERROR: Dataset file not found:", data_file, "\n\n")
  if (dataset == "pbmc10k") {
    cat("Download pbmc10k:\n")
    cat("  curl -L -o data/pbmc10k_filtered.h5 \\\n")
    cat("    'https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_10k_v3/pbmc_10k_v3_filtered_feature_bc_matrix.h5'\n")
  } else {
    cat("See config/datasets.yaml for download instructions.\n")
  }
  quit(save = "no", status = 1)
}

# --- Run the standard pipeline ------------------------------------------------
cat("Running pipeline (same script 05 as all other experiments)...\n\n")

pipeline_script <- file.path("src", "R", "05_run_pipeline.R")

if (!file.exists(pipeline_script)) {
  cat("ERROR: Pipeline script not found:", pipeline_script, "\n")
  cat("Make sure you are running from the project root (scell-repro/).\n")
  quit(save = "no", status = 1)
}

# Build the command — system() works on all platforms
seed_str <- as.character(seed)
cmd <- paste(
  shQuote(file.path(R.home("bin"), "Rscript")),
  shQuote(pipeline_script),
  "--dataset", shQuote(dataset),
  "--seed", seed_str,
  "--blas", shQuote(blas_name),
  "--threads", "1",
  "--version", "5.4.0",
  "--env", shQuote(env_label)
)

# The run is labelled single-thread, so the BLAS must run on one thread. Apple
# Accelerate does not read the OpenMP variables; it reads VECLIB_MAXIMUM_THREADS.
# The variables are set here and inherited by the pipeline process.
Sys.setenv(VECLIB_MAXIMUM_THREADS = "1", OMP_NUM_THREADS = "1",
           OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")

exit_code <- system(cmd)

if (exit_code != 0) {
  cat("\nERROR: Pipeline exited with code", exit_code, "\n")
  quit(save = "no", status = exit_code)
}

# --- Done ---------------------------------------------------------------------
blas_lower <- tolower(blas_name)
run_id <- sprintf("%s__%s_%s_t1_s%03d_v540", dataset, env_label, blas_lower, seed)

cat("\n=======================================================================\n")
cat("DONE\n")
cat("=======================================================================\n\n")
cat("Run ID:  ", run_id, "\n")
cat("Output:  ", file.path("results", "runs", run_id), "\n\n")
cat("To compare, copy the output directory to the Linux host and run:\n")
cat("  Rscript workflows/cross_platform/compare.R\n")
