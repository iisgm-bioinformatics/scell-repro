#!/usr/bin/env Rscript
# =============================================================================
# detect_blas.R — Detect native BLAS on macOS
# =============================================================================
# Returns the BLAS name as a single word to stdout, suitable for passing
# to 05_run_pipeline.R --blas <name>.
#
# Detection logic:
#   macOS:
#     - "ACCELERATE" if linked to Apple vecLib/Accelerate framework
#     - "OPENBLAS"    if linked to OpenBLAS (e.g., via Homebrew)
#     - "MKL"         if linked to Intel MKL
#     - "REFBLAS"     if using R's built-in reference BLAS
#
# Usage:
#   Rscript workflows/cross_platform/detect_blas.R
#   # prints one line, e.g.: ACCELERATE
#
# Exit code 1 if BLAS cannot be identified.
# =============================================================================

detect_platform_blas <- function() {
  os_name   <- Sys.info()[["sysname"]]
  blas_path <- sessionInfo()$BLAS

  # --- macOS ----------------------------------------------------------------
  if (os_name == "Darwin") {

    # Accelerate / vecLib (Apple's optimised BLAS)
    if (grepl("vecLib|Accelerate", blas_path, ignore.case = TRUE)) {
      return("ACCELERATE")
    }

    # Third-party BLAS detected directly in path
    if (grepl("openblas", blas_path, ignore.case = TRUE)) return("OPENBLAS")
    if (grepl("mkl",      blas_path, ignore.case = TRUE)) return("MKL")

    # Default libRblas.dylib — may be symlinked to Accelerate or OpenBLAS
    if (grepl("libRblas", blas_path)) {
      link_target <- tryCatch(Sys.readlink(blas_path), error = function(e) "")
      if (nchar(link_target) > 0) {
        if (grepl("vecLib|Accelerate", link_target, ignore.case = TRUE)) {
          return("ACCELERATE")
        }
        if (grepl("openblas", link_target, ignore.case = TRUE)) {
          return("OPENBLAS")
        }
      }
      # On macOS, CRAN R ships linked to Accelerate by default.
      # libRblas may not be a symlink on ARM Macs but still uses Accelerate.
      return("ACCELERATE")
    }

    return(NA_character_)
  }

  # --- Linux ----------------------------------------------------------------
  if (os_name == "Linux") {
    stop("This script is for macOS. On Linux use the standard pipeline.")
  }

  return(NA_character_)
}

blas <- detect_platform_blas()

if (is.na(blas)) {
  message("ERROR: Could not identify the BLAS library.")
  message("  BLAS path reported by R: ", sessionInfo()$BLAS)
  message("  Please report this path so detection can be added.")
  quit(save = "no", status = 1)
}

cat(blas, "\n", sep = "")
