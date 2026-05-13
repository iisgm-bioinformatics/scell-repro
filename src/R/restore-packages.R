#!/usr/bin/env Rscript
################################################################################
# RESTORE R PACKAGES FROM renv.lock (NON-DESTRUCTIVE)
################################################################################
#
# This script safely restores R packages from the existing renv.lock file,
# or initializes a new renv environment from scratch if no lockfile exists.
#
# Usage:
#   Rscript src/R/restore-packages.R
#
# Or from R console:
#   source("src/R/restore-packages.R")
#
################################################################################

################################################################################
# STEP 0: SYSTEM DEPENDENCIES CHECK
################################################################################

cat("\n")
cat("================================================================================\n")
cat("SYSTEM DEPENDENCIES CHECK\n")
cat("================================================================================\n")
cat("\n")
cat("Before installing R packages, ensure system dependencies are installed:\n")
cat("\n")
cat("Debian/Ubuntu:\n")
cat("  sudo apt update && sudo apt install -y \\\n")
cat("    build-essential gfortran libcurl4-openssl-dev libssl-dev \\\n")
cat("    libxml2-dev libpng-dev libjpeg-dev libcairo2-dev \\\n")
cat("    libfontconfig1-dev harfbuzz-dev fribidi-dev libtiff-dev \\\n")
cat("    libfreetype6-dev libicu-dev libgit2-dev libglpk-dev\n")
cat("\n")
cat("RHEL/CentOS/AlmaLinux:\n")
cat("  sudo dnf groupinstall -y 'Development Tools'\n")
cat("  sudo dnf install -y \\\n")
cat("    gcc-gfortran libcurl-devel openssl-devel libxml2-devel \\\n")
cat("    cairo-devel libpng-devel libjpeg-turbo-devel fontconfig-devel \\\n")
cat("    harfbuzz-devel fribidi-devel libtiff-devel freetype-devel \\\n")
cat("    libicu-devel libgit2-devel glpk-devel\n")
cat("\n")
cat("================================================================================\n")
cat("\n")

# Prompt user to confirm system dependencies are installed
cat("Have you installed system dependencies? [y/N]: ")
response <- tolower(trimws(readLines("stdin", n = 1)))

if (response != "y" && response != "yes") {
  cat("\nPlease install system dependencies first, then re-run this script.\n")
  cat("Exiting...\n\n")
  quit(save = "no", status = 1)
}

################################################################################
# STEP 1: CHECK FOR renv.lock AND DETERMINE MODE
################################################################################

cat("\n")
cat("================================================================================\n")
cat("CHECKING PROJECT CONFIGURATION\n")
cat("================================================================================\n")
cat("\n")

RESTORE_MODE <- file.exists("renv.lock")

if (RESTORE_MODE) {
  cat("Found renv.lock\n")
  cat("  Mode: RESTORE (use existing lockfile)\n")
} else {
  cat("No renv.lock found\n")
  cat("  Mode: INITIALIZE (create new environment from scratch)\n")
  cat("\n")
  cat("This will:\n")
  cat("  1. Initialize a new renv project\n")
  cat("  2. Install required packages from CRAN/Bioconductor\n")
  cat("  3. Create a new renv.lock file\n")
  cat("\n")
  cat("Continue with initialization? [y/N]: ")
  response <- tolower(trimws(readLines("stdin", n = 1)))
  if (response != "y" && response != "yes") {
    cat("Exiting...\n\n")
    quit(save = "no", status = 0)
  }
}

cat("\n")

# Parse R version from lockfile (only in RESTORE mode)
if (RESTORE_MODE) {
  tryCatch({
    lockfile_lines <- readLines("renv.lock", n = 50)
    version_line <- grep('"Version":', lockfile_lines, value = TRUE)[1]
    if (!is.na(version_line)) {
      required_r_version <- gsub('.*"Version": "([0-9.]+)".*', '\\1', version_line)
    } else {
      required_r_version <- NULL
    }
  }, error = function(e) {
    required_r_version <- NULL
  })

  current_r_version <- paste(R.version$major, R.version$minor, sep = ".")

  if (!is.null(required_r_version)) {
    cat("  Required R version: ", required_r_version, "\n")
    cat("  Current R version:  ", current_r_version, "\n")

    if (current_r_version != required_r_version) {
      cat("\nWARNING: R version mismatch!\n")
      cat("  This may cause package installation issues.\n")
      cat("  Consider using R ", required_r_version, " for full compatibility.\n")
      cat("\nContinue anyway? [y/N]: ")
      response <- tolower(trimws(readLines("stdin", n = 1)))
      if (response != "y" && response != "yes") {
        cat("Exiting...\n\n")
        quit(save = "no", status = 1)
      }
    }
  } else {
    cat("  Current R version:  ", current_r_version, "\n")
    cat("  (Could not parse required version from lockfile)\n")
  }
} else {
  current_r_version <- paste(R.version$major, R.version$minor, sep = ".")
  cat("  Current R version:  ", current_r_version, "\n")
}

################################################################################
# STEP 2: INSTALL/LOAD renv
################################################################################

cat("\n")
cat("================================================================================\n")
cat("INSTALLING renv\n")
cat("================================================================================\n")
cat("\n")

if (!requireNamespace("renv", quietly = TRUE)) {
  cat("Installing renv from CRAN...\n")
  install.packages("renv", repos = "https://cloud.r-project.org/")
} else {
  cat("renv already installed\n")
}

library(renv)
cat("  renv version: ", as.character(packageVersion("renv")), "\n")

################################################################################
# STEP 3: ACTIVATE renv PROJECT
################################################################################

cat("\n")
cat("================================================================================\n")
cat("ACTIVATING renv PROJECT\n")
cat("================================================================================\n")
cat("\n")

# Set renv consent to avoid prompts
options(renv.consent = TRUE)

# Check if project is already activated
if (!renv:::renv_project_initialized(getwd())) {
  cat("Activating renv for this project...\n")
  renv::activate()
  cat("renv project activated\n")
} else {
  cat("renv project already activated\n")
}

################################################################################
# STEP 4A: RESTORE MODE - Restore from renv.lock
################################################################################

if (RESTORE_MODE) {
  cat("\n")
  cat("================================================================================\n")
  cat("RESTORING PACKAGES FROM renv.lock\n")
  cat("================================================================================\n")
  cat("\n")

  cat("This may take 30-60 minutes on first run...\n")
  cat("Packages will be compiled from source for reproducibility.\n\n")

  # Record start time
  start_time <- Sys.time()

  # Restore packages
  tryCatch({
    renv::restore(
      prompt = FALSE,           # Don't prompt for confirmation
      library = .libPaths()[1], # Install to project library
      rebuild = FALSE           # Don't force rebuild if already installed
    )

    cat("\nPackage restoration completed successfully!\n")

  }, error = function(e) {
    cat("\nERROR during package restoration:\n")
    cat("  ", conditionMessage(e), "\n")
    cat("\nTroubleshooting:\n")
    cat("  1. Check that all system dependencies are installed\n")
    cat("  2. Check your internet connection\n")
    cat("  3. Try running: renv::restore(prompt = FALSE) manually\n")
    cat("  4. Check for specific package errors in the output above\n\n")
    quit(save = "no", status = 1)
  })

  # Calculate elapsed time
  elapsed_time <- difftime(Sys.time(), start_time, units = "mins")
}

################################################################################
# STEP 4B: INITIALIZE MODE - Install packages from scratch
################################################################################

if (!RESTORE_MODE) {
  cat("\n")
  cat("================================================================================\n")
  cat("INITIALIZING NEW ENVIRONMENT\n")
  cat("================================================================================\n")
  cat("\n")

  cat("This may take 30-60 minutes...\n")
  cat("Installing packages from CRAN and Bioconductor.\n\n")

  # Record start time
  start_time <- Sys.time()

  # Initialize bare renv project with Bioconductor support
  cat("Initializing renv project...\n")
  renv::init(bare = TRUE, bioconductor = TRUE)
  renv::settings$snapshot.type("all")

  # ---------------------------------------------------------------------------
  # CRAN packages
  # ---------------------------------------------------------------------------
  # Pipeline core
  cran_pkgs <- c(
    "Seurat",          # scRNA-seq analysis framework
    "SeuratObject",    # Seurat data structures
    "argparse",        # CLI argument parsing for pipeline scripts
    "yaml",            # Read experiment_params.yaml / datasets.yaml
    "jsonlite",        # JSON session metadata serialization
    "here",            # Project-relative paths
    "readr",           # CSV I/O for metrics
    # Clustering metrics & analysis
    "aricode",         # ARI, NMI (clustering agreement)
    "FNN",             # Fast k-nearest neighbor search
    "cluster",         # Silhouette analysis
    "clustree",        # Resolution selection visualization
    # Statistical analysis (for analysis scripts)
    "lme4",            # Mixed-effects models (variance decomposition)
    "car",             # Type-III ANOVA
    "effectsize",      # Cohen's d, eta-squared
    "boot",            # Bootstrap confidence intervals
    # Visualization
    "ggplot2",         # Base plotting
    "patchwork",       # Multi-panel figure composition
    "ggrepel",         # Non-overlapping text labels
    "ggpubr",          # Publication-ready ggplot themes
    "ggsci",           # Journal color palettes
    "pheatmap",        # Heatmaps
    "RColorBrewer",    # Color palettes
    "viridis",         # Perceptually uniform palettes
    "cowplot",         # Plot grid composition
    "UpSetR",          # UpSet intersection plots
    # Manuscript
    "bookdown",        # R Markdown -> PDF book
    "knitr",           # Literate programming engine
    "rmarkdown",       # Document rendering
    # Utilities
    "BiocManager",     # Bioconductor package installer
    "remotes"          # GitHub package installer
  )

  # ---------------------------------------------------------------------------
  # Bioconductor packages
  # ---------------------------------------------------------------------------
  bioc_pkgs <- c(
    "ComplexHeatmap"   # Advanced heatmaps for divergence cascades
  )

  # ---------------------------------------------------------------------------
  # Install CRAN packages
  # ---------------------------------------------------------------------------
  cat("\n[1/3] Installing CRAN packages...\n")
  for (pkg in cran_pkgs) {
    cat("  Installing: ", pkg, "\n")
    tryCatch({
      renv::install(pkg, prompt = FALSE)
    }, error = function(e) {
      cat("  FAILED to install ", pkg, ": ", conditionMessage(e), "\n")
    })
  }

  # ---------------------------------------------------------------------------
  # Install Bioconductor packages
  # ---------------------------------------------------------------------------
  cat("\n[2/3] Installing Bioconductor packages...\n")
  library(BiocManager)
  for (pkg in bioc_pkgs) {
    cat("  Installing: ", pkg, "\n")
    tryCatch({
      BiocManager::install(pkg, update = FALSE, ask = FALSE)
    }, error = function(e) {
      cat("  FAILED to install ", pkg, ": ", conditionMessage(e), "\n")
    })
  }

  # ---------------------------------------------------------------------------
  # Snapshot
  # ---------------------------------------------------------------------------
  cat("\n[3/3] Creating renv.lock snapshot...\n")
  renv::snapshot(type = "all", prompt = FALSE)
  cat("Created renv.lock\n")

  # Calculate elapsed time
  elapsed_time <- difftime(Sys.time(), start_time, units = "mins")

  cat("\nPackage installation completed!\n")
}

################################################################################
# STEP 5: VERIFY INSTALLATION
################################################################################

cat("\n")
cat("================================================================================\n")
cat("VERIFYING INSTALLATION\n")
cat("================================================================================\n")
cat("\n")

# Key packages to verify (pipeline + analysis + visualization + manuscript)
key_packages <- c(
  # Pipeline core
  "Seurat", "SeuratObject", "argparse", "yaml", "jsonlite", "here", "readr",
  # Metrics
  "aricode", "FNN", "cluster", "clustree",
  # Statistics
  "lme4", "car", "effectsize", "boot",
  # Visualization
  "ggplot2", "patchwork", "ggrepel", "ggpubr", "ComplexHeatmap",
  # Manuscript
  "bookdown", "knitr", "rmarkdown"
)

cat("Checking key packages:\n")
missing_packages <- character(0)

for (pkg in key_packages) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    version <- as.character(packageVersion(pkg))
    cat(sprintf("  OK  %-20s %s\n", pkg, version))
  } else {
    cat(sprintf("  MISSING  %-20s NOT INSTALLED\n", pkg))
    missing_packages <- c(missing_packages, pkg)
  }
}

################################################################################
# STEP 6: FINAL REPORT
################################################################################

cat("\n")
cat("================================================================================\n")
cat("INSTALLATION SUMMARY\n")
cat("================================================================================\n")
cat("\n")

cat("Elapsed time:  ", round(elapsed_time, 1), " minutes\n")
cat("R version:     ", current_r_version, "\n")
cat("renv version:  ", as.character(packageVersion("renv")), "\n")
cat("Library path:  ", .libPaths()[1], "\n")

if (length(missing_packages) == 0) {
  cat("\nAll key packages installed successfully!\n")

  if (!RESTORE_MODE) {
    cat("\nCreated new renv.lock file\n")
    cat("  This file pins package versions for reproducibility.\n")
    cat("  Commit it to version control: git add renv.lock\n")
  }

  cat("\nNext steps:\n")
  cat("  1. Verify BLAS detection:  Rscript -e 'source(\"src/R/utils/blas_check.R\"); print_blas_summary()'\n")
  cat("  2. Download the 4 datasets manually from 10x Genomics into data/\n")
  cat("     (expected filenames and MD5s are listed in config/datasets.yaml)\n")
  cat("  3. Build Docker images:    bash containers/build.sh\n")
  cat("  4. Run an experiment grid: bash workflows/run_blas_containers.sh\n")
  cat("\n")
  quit(save = "no", status = 0)
} else {
  cat("\nWARNING: Some packages failed to install:\n")
  for (pkg in missing_packages) {
    cat("  - ", pkg, "\n")
  }
  cat("\nTry installing these packages manually:\n")
  cat("  renv::install(c(\"", paste(missing_packages, collapse = "\", \""), "\"))\n")
  cat("\n")
  quit(save = "no", status = 1)
}
