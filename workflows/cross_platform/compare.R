#!/usr/bin/env Rscript
# =============================================================================
# compare.R — Compare cross-platform runs against Linux reference
# =============================================================================
# Scans results/runs/ for macOS runs and compares each against the
# Linux Docker references (NETLIB, OPENBLAS, MKL) for the same dataset+seed.
#
# Reports: ARI, PCA Frobenius drift, per-PC max difference, sign flips.
#
# Usage:
#   Rscript workflows/cross_platform/compare.R 2>&1 | tee results/compare_cross_platform.log
#
# Output:
#   results/cross_platform_ari.csv
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

runs_dir <- "results/runs"

adjustedRandIndex <- function(x, y) {
  tab <- table(x, y)
  a <- sum(choose(tab, 2))
  b <- sum(choose(rowSums(tab), 2))
  c <- sum(choose(colSums(tab), 2))
  n <- sum(tab); d <- choose(n, 2)
  expected <- b * c / d; max_val <- (b + c) / 2
  if (max_val == expected) return(1)
  (a - expected) / (max_val - expected)
}

cat("=======================================================================\n")
cat("CROSS-PLATFORM COMPARISON\n")
cat("=======================================================================\n\n")

# Find cross-platform runs (macos_*)
all_runs <- list.dirs(runs_dir, recursive = FALSE, full.names = FALSE)
cross_runs <- grep("__macos_", all_runs, value = TRUE)

if (length(cross_runs) == 0) {
  stop("No macOS runs found in ", runs_dir, "/\n",
       "Run workflows/cross_platform/run_test.sh on macOS first,\n",
       "then copy the output directory here.")
}

cat("Found", length(cross_runs), "cross-platform run(s):\n")
for (r in cross_runs) cat("  ", r, "\n")
cat("\n")

# Parse run ID components
parse_run_id <- function(run_id) {
  # Format: dataset__env_blas_t1_sNNN_v540
  parts <- strsplit(run_id, "__")[[1]]
  dataset <- parts[1]
  rest <- parts[2]
  # Extract env (macos), blas, thread, seed
  m <- regmatches(rest, regexec("^(macos)_(.+)_t(\\d+)_s(\\d+)_v540$", rest))[[1]]
  if (length(m) < 5) return(NULL)
  list(dataset = dataset, env = m[2], blas = m[3], threads = as.integer(m[4]),
       seed = as.integer(m[5]))
}

ref_blas_list <- c("netlib", "openblas", "mkl")
results <- list()

for (cross_id in cross_runs) {
  parsed <- parse_run_id(cross_id)
  if (is.null(parsed)) {
    cat("SKIP: could not parse run ID:", cross_id, "\n")
    next
  }

  cross_rds <- file.path(runs_dir, cross_id, paste0(cross_id, ".rds"))
  if (!file.exists(cross_rds)) {
    cat("SKIP: RDS not found for", cross_id, "\n")
    next
  }

  obj_cross <- readRDS(cross_rds)

  # Read metadata for platform details
  meta_path <- file.path(runs_dir, cross_id, paste0(cross_id, "_meta.json"))
  meta <- if (file.exists(meta_path)) jsonlite::read_json(meta_path) else list()

  cat("===", cross_id, "===\n")
  cat("  Platform:  ", toupper(parsed$env), "\n")
  cat("  BLAS:      ", toupper(parsed$blas), "\n")
  if (!is.null(meta$r_version))  cat("  R version: ", meta$r_version, "\n")
  if (!is.null(meta$platform))   cat("  Arch:      ", meta$platform, "\n")
  cat("  Cells:     ", ncol(obj_cross), "\n")
  cat("  Clusters:  ", length(unique(Idents(obj_cross))), "\n\n")

  for (ref_blas in ref_blas_list) {
    ref_id  <- sprintf("%s__docker_%s_t1_s%03d_v540", parsed$dataset, ref_blas, parsed$seed)
    ref_rds <- file.path(runs_dir, ref_id, paste0(ref_id, ".rds"))

    if (!file.exists(ref_rds)) {
      cat(sprintf("  vs Linux %-8s  SKIP (not found)\n", toupper(ref_blas)))
      next
    }

    obj_ref <- readRDS(ref_rds)

    if (ncol(obj_ref) != ncol(obj_cross)) {
      cat(sprintf("  vs Linux %-8s  SKIP (cell count: %d vs %d)\n",
                  toupper(ref_blas), ncol(obj_ref), ncol(obj_cross)))
      rm(obj_ref); gc(verbose = FALSE)
      next
    }

    # --- Clustering ---
    ref_cl   <- as.character(obj_ref@meta.data$seurat_clusters)
    cross_cl <- as.character(obj_cross@meta.data$seurat_clusters)
    ari <- adjustedRandIndex(ref_cl, cross_cl)

    # --- PCA drift ---
    ref_pca   <- Embeddings(obj_ref, "pca")
    cross_pca <- Embeddings(obj_cross, "pca")

    signs <- sign(colSums(ref_pca * cross_pca))
    signs[signs == 0] <- 1
    cross_pca_aligned <- sweep(cross_pca, 2, signs, "*")

    n_sign_flips <- sum(signs == -1)
    frob_raw     <- sqrt(sum((ref_pca - cross_pca)^2))
    frob_aligned <- sqrt(sum((ref_pca - cross_pca_aligned)^2))

    pc_max_diff <- apply(abs(ref_pca - cross_pca_aligned), 2, max)
    max_diff_pc1_30  <- max(pc_max_diff[1:min(30, length(pc_max_diff))])
    max_diff_pc31_50 <- if (length(pc_max_diff) > 30) max(pc_max_diff[31:length(pc_max_diff)]) else 0
    worst_pc <- which.max(pc_max_diff)

    cat(sprintf("  vs Linux %-8s  ARI=%.6f  clusters=%d/%d  sign_flips=%d\n",
                toupper(ref_blas), ari,
                length(unique(cross_cl)), length(unique(ref_cl)),
                n_sign_flips))
    cat(sprintf("    PCA: frob_aligned=%.4e  max|D| PC1-30=%.3e  PC31-50=%.3e  worst=PC%d\n",
                frob_aligned, max_diff_pc1_30, max_diff_pc31_50, worst_pc))

    results[[length(results) + 1]] <- data.table(
      cross_run      = cross_id,
      platform       = parsed$env,
      platform_blas  = parsed$blas,
      r_version      = if (!is.null(meta$r_version)) meta$r_version else NA_character_,
      arch           = if (!is.null(meta$platform)) meta$platform else NA_character_,
      dataset        = parsed$dataset,
      seed           = parsed$seed,
      ref_blas       = ref_blas,
      ari            = ari,
      n_clusters_cp  = length(unique(cross_cl)),
      n_clusters_ref = length(unique(ref_cl)),
      sign_flips     = n_sign_flips,
      frob_raw       = frob_raw,
      frob_aligned   = frob_aligned,
      max_diff_pc1_30  = max_diff_pc1_30,
      max_diff_pc31_50 = max_diff_pc31_50,
      worst_pc       = worst_pc
    )

    rm(obj_ref); gc(verbose = FALSE)
  }
  cat("\n")

  rm(obj_cross); gc(verbose = FALSE)
}

# --- Summary -----------------------------------------------------------------
if (length(results) > 0) {
  dt <- rbindlist(results)

  cat("=======================================================================\n")
  cat("SUMMARY\n")
  cat("=======================================================================\n\n")

  for (plat in unique(dt$platform)) {
    sub <- dt[platform == plat]
    cat(sprintf("%s (%s, R %s):\n",
                toupper(plat), toupper(sub$platform_blas[1]),
                sub$r_version[1]))
    cat(sprintf("  ARI:  mean=%.6f  min=%.6f  max=%.6f  (n=%d comparisons)\n",
                mean(sub$ari), min(sub$ari), max(sub$ari), nrow(sub)))
    cat(sprintf("  PCA:  max|D| PC1-30=%.3e  PC31-50=%.3e\n",
                max(sub$max_diff_pc1_30), max(sub$max_diff_pc31_50)))
    cat("\n")
  }

  fwrite(dt, "results/cross_platform_ari.csv")
  cat("Saved: results/cross_platform_ari.csv\n")
} else {
  cat("No comparisons completed.\n")
}

cat("\nDone.\n")
