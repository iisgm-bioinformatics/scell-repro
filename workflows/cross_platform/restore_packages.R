#!/usr/bin/env Rscript
# =============================================================================
# restore_packages.R — Install R packages for cross-platform test
# =============================================================================
# Adapted from src/R/restore-packages.R for macOS.
# Uses the project's renv.lock to pin exact package versions.
#
# Usage:
#   Rscript workflows/cross_platform/restore_packages.R
#
# Prerequisites:
#   macOS:
#     - Xcode Command Line Tools: xcode-select --install
#     - Homebrew (optional but recommended): brew install openssl libxml2 libgit2
# =============================================================================

os_name <- Sys.info()[["sysname"]]

cat("\n")
cat("================================================================================\n")
cat("CROSS-PLATFORM PACKAGE INSTALLATION\n")
cat("================================================================================\n\n")

# --- Platform-specific dependency instructions --------------------------------

if (os_name == "Darwin") {
  cat("Platform: macOS\n\n")
  cat("Required before proceeding:\n")
  cat("  1. Xcode Command Line Tools (provides C/C++/Fortran compilers):\n")
  cat("       xcode-select --install\n\n")
  cat("  2. System libraries via Homebrew (if not already installed):\n")
  cat("       brew install openssl libxml2 libgit2 glpk harfbuzz fribidi\n\n")
  cat("  If you don't use Homebrew, most of these are bundled with Xcode CLT\n")
  cat("  and R's macOS binary packages. Compilation from source may fail\n")
  cat("  without them.\n\n")

} else {
  cat("Platform: ", os_name, "\n")
  cat("This script is intended for macOS.\n")
  cat("On Linux, use: Rscript src/R/restore-packages.R\n\n")
  quit(save = "no", status = 1)
}

cat("================================================================================\n\n")

# --- Check R version against renv.lock ----------------------------------------

if (!file.exists("renv.lock")) {
  stop("renv.lock not found. Run this script from the project root (scell-repro/).")
}

current_r_version <- paste(R.version$major, R.version$minor, sep = ".")
cat("R version:    ", current_r_version, "\n")

tryCatch({
  lockfile_lines <- readLines("renv.lock", n = 50)
  version_line <- grep('"Version":', lockfile_lines, value = TRUE)[1]
  if (!is.na(version_line)) {
    required_r_version <- gsub('.*"Version": "([0-9.]+)".*', '\\1', version_line)
    cat("Lock requires: ", required_r_version, "\n")
    if (current_r_version != required_r_version) {
      cat("\nWARNING: R version mismatch.\n")
      cat("  Lockfile specifies R ", required_r_version, " but you have R ", current_r_version, ".\n", sep = "")
      cat("  Packages may not install correctly. Consider matching the R version.\n")
      cat("  Continuing anyway...\n")
    }
  }
}, error = function(e) {
  cat("  (Could not parse R version from lockfile)\n")
})

cat("\n")

# --- Install renv -------------------------------------------------------------

cat("================================================================================\n")
cat("INSTALLING renv\n")
cat("================================================================================\n\n")

if (!requireNamespace("renv", quietly = TRUE)) {
  cat("Installing renv from CRAN...\n")
  install.packages("renv", repos = "https://cloud.r-project.org/")
} else {
  cat("renv already installed\n")
}

library(renv)
cat("renv version: ", as.character(packageVersion("renv")), "\n\n")

# --- Activate and restore -----------------------------------------------------

cat("================================================================================\n")
cat("RESTORING PACKAGES FROM renv.lock\n")
cat("================================================================================\n\n")

options(renv.consent = TRUE)

if (!file.exists(".Rprofile") || !any(grepl("renv", readLines(".Rprofile", warn = FALSE)))) {
  cat("Activating renv for this project...\n")
  renv::activate()
}

cat("This may take 15-45 minutes on first run.\n")
cat("Packages will be downloaded and installed from CRAN/Bioconductor.\n\n")

start_time <- Sys.time()

tryCatch({
  renv::restore(
    prompt  = FALSE,
    library = .libPaths()[1],
    rebuild = FALSE
  )
  cat("\nPackage restoration completed successfully!\n")
}, error = function(e) {
  cat("\nERROR during package restoration:\n")
  cat("  ", conditionMessage(e), "\n\n")

  if (os_name == "Darwin") {
    cat("Troubleshooting for macOS:\n")
    cat("  1. Run: xcode-select --install\n")
    cat("  2. Run: brew install openssl libxml2 libgit2\n")
    cat("  3. If a specific package fails, try:\n")
    cat("     install.packages('<pkg>', type = 'binary')\n")
  }
  cat("\n")
  quit(save = "no", status = 1)
})

elapsed <- difftime(Sys.time(), start_time, units = "mins")

# --- Verify key packages -----------------------------------------------------

cat("\n")
cat("================================================================================\n")
cat("VERIFYING INSTALLATION\n")
cat("================================================================================\n\n")

# Only check packages needed for the pipeline (not analysis/visualization)
pipeline_packages <- c("Seurat", "SeuratObject", "argparse", "yaml",
                        "jsonlite", "here", "readr")

missing <- character(0)
for (pkg in pipeline_packages) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    cat(sprintf("  OK  %-20s %s\n", pkg, as.character(packageVersion(pkg))))
  } else {
    cat(sprintf("  MISSING  %-20s\n", pkg))
    missing <- c(missing, pkg)
  }
}

cat("\n")
cat("================================================================================\n")
cat("SUMMARY\n")
cat("================================================================================\n\n")
cat("Elapsed:       ", round(as.numeric(elapsed), 1), " minutes\n")
cat("R version:     ", current_r_version, "\n")
cat("Platform:      ", os_name, " (", R.version$arch, ")\n", sep = "")
cat("Library path:  ", .libPaths()[1], "\n")

if (length(missing) == 0) {
  cat("\nAll pipeline packages installed. Ready to run:\n\n")
  cat("  bash workflows/cross_platform/run_test.sh pbmc10k 1\n\n")
} else {
  cat("\nMISSING packages: ", paste(missing, collapse = ", "), "\n")
  cat("Try installing manually:\n")
  cat("  install.packages(c(\"", paste(missing, collapse = "\", \""), "\"))\n\n")
  quit(save = "no", status = 1)
}
