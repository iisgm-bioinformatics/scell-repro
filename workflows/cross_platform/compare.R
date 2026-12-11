#!/usr/bin/env Rscript
# =============================================================================
# compare.R — Compare cross-platform runs against Linux reference
# =============================================================================
# Scans results/runs/ for macOS runs and compares each against the
# Linux Docker references (NETLIB, OPENBLAS, MKL) for the same dataset+seed.
#
# Reports: ARI, PCA Frobenius drift, per-PC max difference, sign flips, and,
# against the NETLIB reference, where a difference in labels arises: the
# neighbour graph stored by each platform, Louvain repeated here on the graph
# of the other platform, the neighbour search repeated here on its PCA, and,
# when workflows/cross_platform/run_exact_knn.R was run on that platform, the
# clustering with exact neighbour search.
#
# Usage:
#   Rscript workflows/cross_platform/compare.R 2>&1 | tee results/compare_cross_platform.log
#
# Output:
#   results/cross_platform_ari.csv
#   results/csv/cross_platform_knn.csv
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

source(here::here("src/R/paths.R"))
source(here::here("src/R/utils/recluster.R"))

runs_dir <- "results/runs"

# k-nearest-neighbour graph of a Seurat object, and the number of
# cell-neighbour entries by which two such graphs differ (a neighbour replaced
# by another counts once).
nn_graph <- function(o) as(o@graphs[[grep("_nn$", names(o@graphs))[1]]], "CsparseMatrix")
nn_entries_differing <- function(a, b) sum(a != b[rownames(a), colnames(a)]) / 2
knn_rows <- list()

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
  cat("  Clusters:  ", length(unique(Idents(obj_cross))), "\n")
  # Thread setting: CPU time over wall time of RunPCA, the BLAS-heavy step.
  # About 1 means one thread; the Linux runs with 2 or 4 threads are above 1.2.
  for (tm in meta$extra$timings) {
    if (identical(tm$step, "RunPCA")) {
      cat(sprintf("  RunPCA CPU/wall: %.2f (requested threads: %s)\n",
                  (tm$user_s + tm$sys_s) / tm$wall_s, meta$threads))
    }
  }
  cat("\n")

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
    # Variable features: same set? same order? (the order decides the trailing PCs)
    hvg_cross <- SeuratObject::VariableFeatures(obj_cross)
    hvg_ref   <- SeuratObject::VariableFeatures(obj_ref)
    cat(sprintf("    Variable features: shared=%d/%d  same order=%s  positions differing=%d\n",
                length(intersect(hvg_cross, hvg_ref)), length(hvg_ref),
                identical(hvg_cross, hvg_ref), sum(hvg_cross != hvg_ref)))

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
      worst_pc       = worst_pc,
      hvg_shared     = length(intersect(hvg_cross, hvg_ref)),
      hvg_same_order = identical(hvg_cross, hvg_ref),
      hvg_positions_differing = if (length(hvg_cross) == length(hvg_ref)) sum(hvg_cross != hvg_ref) else NA_integer_
    )

    rm(obj_ref); gc(verbose = FALSE)
  }
  cat("\n")

  # --- Where does a difference in labels arise? (reference: Linux NETLIB) ----
  ref_id  <- sprintf("%s__docker_netlib_t1_s%03d_v540", parsed$dataset, parsed$seed)
  ref_rds <- file.path(runs_dir, ref_id, paste0(ref_id, ".rds"))
  if (file.exists(ref_rds)) {
    obj_ref  <- readRDS(ref_rds)
    cross_cl <- as.character(obj_cross@meta.data$seurat_clusters)
    ref_cl   <- as.character(obj_ref@meta.data$seurat_clusters)[match(colnames(obj_cross), colnames(obj_ref))]
    n_entries   <- length(nn_graph(obj_ref)@x)
    annoy_diff  <- nn_entries_differing(nn_graph(obj_cross), nn_graph(obj_ref))
    # Louvain run here on the graph the other platform stored
    lou <- FindClusters(obj_cross, resolution = PIPE_RES, algorithm = PIPE_ALG,
                        random.seed = parsed$seed, verbose = FALSE)
    ari_louvain_here <- adjustedRandIndex(as.character(Idents(lou)), cross_cl)
    # neighbour search and Louvain run here on the PCA the other platform stored
    rec <- recluster(obj_cross, parsed$seed, nn.method = "annoy")
    ari_search_here <- adjustedRandIndex(as.character(Idents(rec)), ref_cl)
    cat("  Localisation against Linux NETLIB (default approximate search, Annoy):\n")
    cat(sprintf("    stored neighbour graphs: %d of %d entries differ\n", annoy_diff, n_entries))
    cat(sprintf("    Louvain here on the %s graph vs %s labels: ARI=%.6f\n",
                parsed$env, parsed$env, ari_louvain_here))
    cat(sprintf("    neighbour search + Louvain here on the %s PCA vs Linux labels: ARI=%.6f\n",
                parsed$env, ari_search_here))
    row <- data.table(cross_run = cross_id, dataset = parsed$dataset, seed = parsed$seed,
                      ari_stored = adjustedRandIndex(cross_cl, ref_cl),
                      nn_entries = n_entries, annoy_entries_differing = annoy_diff,
                      ari_louvain_here_on_cross_graph = ari_louvain_here,
                      ari_search_here_on_cross_pca = ari_search_here,
                      ari_exact = NA_real_, exact_entries_differing = NA_real_,
                      ari_annoy_repeat_on_cross = NA_real_)
    # exact neighbour search, if it was run on the other platform
    chk_path <- file.path(runs_dir, cross_id, paste0(cross_id, "_knn_check.rds"))
    if (file.exists(chk_path)) {
      chk     <- readRDS(chk_path)
      ref_ex  <- recluster(obj_ref, parsed$seed, nn.method = "rann")
      ref_lab <- as.character(Idents(ref_ex))[match(names(chk$labels_rann), colnames(ref_ex))]
      row$ari_exact <- adjustedRandIndex(unname(chk$labels_rann), ref_lab)
      row$exact_entries_differing <- nn_entries_differing(chk$nn_rann, nn_graph(ref_ex))
      row$ari_annoy_repeat_on_cross <- adjustedRandIndex(
        unname(chk$labels_annoy)[match(colnames(obj_cross), names(chk$labels_annoy))], cross_cl)
      cat(sprintf("    exact search (RANN) on each platform: ARI=%.6f, %d of %d graph entries differ\n",
                  row$ari_exact, row$exact_entries_differing, n_entries))
      cat(sprintf("    Annoy repeated on %s vs its stored labels: ARI=%.6f\n",
                  parsed$env, row$ari_annoy_repeat_on_cross))
    } else {
      cat("    exact search on the other platform: not available (run_exact_knn.R)\n")
    }
    knn_rows[[length(knn_rows) + 1]] <- row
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
  fwrite(dt, csv_path("cross_platform_ari.csv"))
  cat("Saved: results/cross_platform_ari.csv\n")
  if (length(knn_rows) > 0) {
    fwrite(rbindlist(knn_rows), csv_path("cross_platform_knn.csv"))
    cat("Saved:", csv_path("cross_platform_knn.csv"), "\n")
  }
} else {
  cat("No comparisons completed.\n")
}

cat("\nDone.\n")
