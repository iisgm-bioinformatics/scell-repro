# =============================================================================
# blas_check.R — Detect and verify active BLAS/LAPACK backend
# =============================================================================

#' Get the current BLAS library path
#'
#' @return Character string with the BLAS library path
get_blas_library <- function() {
  sessionInfo()$BLAS
}

#' Get the current LAPACK library path
#'
#' @return Character string with the LAPACK library path
get_lapack_library <- function() {
  sessionInfo()$LAPACK
}

#' Detect BLAS backend name from library path
#'
#' @return Character string: "OPENBLAS", "NETLIB", "MKL", "ATLAS",
#'   "ACCELERATE", "REFBLAS", or "UNKNOWN"
detect_blas_name <- function() {
  blas_path <- tolower(get_blas_library())

  # sessionInfo()$BLAS reports the active FlexiBLAS backend directly, e.g.
  # "FlexiBLAS OPENBLAS-OPENMP" or "FlexiBLAS NETLIB" — parse it first.
  if (grepl("openblas", blas_path)) return("OPENBLAS")
  if (grepl("mkl", blas_path))      return("MKL")
  if (grepl("atlas", blas_path))    return("ATLAS")
  if (grepl("netlib", blas_path))   return("NETLIB")
  if (grepl("flexiblas", blas_path)) return("FLEXIBLAS-UNKNOWN")
  if (grepl("libblas", blas_path))  return("NETLIB")

  # macOS: Apple Accelerate / vecLib framework
  if (grepl("veclib|accelerate", blas_path)) return("ACCELERATE")

  # libRblas — may be a symlink (macOS CRAN R links to Accelerate)
  if (grepl("librblas|rblas", blas_path)) {
    link_target <- tryCatch(
      tolower(Sys.readlink(get_blas_library())),
      error = function(e) ""
    )
    if (nchar(link_target) > 0) {
      if (grepl("veclib|accelerate", link_target)) return("ACCELERATE")
      if (grepl("openblas", link_target))          return("OPENBLAS")
    }
    # On macOS, CRAN R ships linked to Accelerate by default.
    # libRblas may not be a symlink on ARM Macs but still uses Accelerate.
    os_name <- Sys.info()[["sysname"]]
    if (!is.null(os_name) && os_name == "Darwin") return("ACCELERATE")
    return("REFBLAS")
  }

  "UNKNOWN"
}

#' Verify that the active BLAS matches the expected backend
#'
#' @param expected Expected BLAS name (e.g., "OPENBLAS")
#' @param strict If TRUE, stop on mismatch; if FALSE, warn
#' @return Invisible TRUE if match, FALSE otherwise
verify_blas <- function(expected, strict = TRUE) {
  detected <- detect_blas_name()
  match <- identical(toupper(detected), toupper(expected))

  if (!match) {
    msg <- sprintf("BLAS mismatch: expected '%s', detected '%s' (path: %s)",
                   expected, detected, get_blas_library())
    if (strict) {
      stop(msg)
    } else {
      warning(msg)
    }
  } else {
    message(sprintf("[BLAS] Verified: %s (%s)", detected, get_blas_library()))
  }

  invisible(match)
}

#' Print a summary of BLAS/LAPACK configuration
print_blas_summary <- function() {
  cat("=== BLAS/LAPACK Configuration ===\n")
  cat("BLAS path:    ", get_blas_library(), "\n")
  cat("LAPACK path:  ", get_lapack_library(), "\n")
  cat("Detected:     ", detect_blas_name(), "\n")
  cat("OMP_THREADS:  ", Sys.getenv("OMP_NUM_THREADS", "unset"), "\n")
  cat("OPENBLAS_THR: ", Sys.getenv("OPENBLAS_NUM_THREADS", "unset"), "\n")
  cat("MKL_THREADS:  ", Sys.getenv("MKL_NUM_THREADS", "unset"), "\n")
  cat("=================================\n")
}
