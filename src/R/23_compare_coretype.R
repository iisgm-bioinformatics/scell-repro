#!/usr/bin/env Rscript
# =============================================================================
# 23_compare_coretype.R — OpenBLAS microarchitecture kernel comparison
# =============================================================================
# Compares clustering results when OpenBLAS uses different CPU-specific
# GEMM kernels (via OPENBLAS_CORETYPE). This simulates running on genuinely
# different hardware without changing machines.
#
# Coretypes tested:
#   PRESCOTT   — Pentium 4 era (SSE2 only, no FMA)
#   NEHALEM    — Intel ~2008 (SSE4.2)
#   HASWELL    — Intel ~2013 (AVX2 + FMA3)
#   SKYLAKEX   — Intel ~2017 (AVX-512, native CPU)
#   ZEN        — AMD Ryzen/EPYC (AVX2 + FMA3, AMD-specific)
#
# Reference: SKYLAKEX (native kernel on this machine)
#
# For each (dataset, coretype, seed) vs reference:
#   - Annoy ARI (saved seurat_clusters)
#   - RANN ARI (reclustered with dims=1:30)
#   - PCA Frobenius drift (sign-aligned, per-PC breakdown)
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

source(here::here("src/R/paths.R"))

runs_dir  <- RUNS_DIR
datasets  <- DATASETS
seeds     <- SEEDS
coretypes <- c("prescott", "nehalem", "haswell", "zen")
ref_ct    <- "native"  # existing openblas runs (auto-detected SKYLAKEX)

DIMS    <- 30   # Must match config/experiment_params.yaml → pipeline.neighbors.dims
K_PARAM <- 20
RES     <- 0.8
ALG     <- 1

adjustedRandIndex <- function(x, y) {
  tab <- table(x, y)
  a   <- sum(choose(tab, 2))
  b   <- sum(choose(rowSums(tab), 2))
  cc  <- sum(choose(colSums(tab), 2))
  n   <- sum(tab); d <- choose(n, 2)
  expected <- b * cc / d; max_val <- (b + cc) / 2
  if (max_val == expected) return(1)
  (a - expected) / (max_val - expected)
}

align_and_count_diff <- function(cl1, cl2) {
  tab <- table(cl2, cl1)
  mapping <- colnames(tab)[apply(tab, 1, which.max)]
  names(mapping) <- rownames(tab)
  cl2_aligned <- mapping[cl2]
  sum(cl1 != cl2_aligned)
}

recluster_exact <- function(obj, seed) {
  obj <- FindNeighbors(obj, dims = 1:DIMS, k.param = K_PARAM,
                       nn.method = "rann", verbose = FALSE)
  obj <- FindClusters(obj, resolution = RES, algorithm = ALG,
                      random.seed = seed, verbose = FALSE)
  obj
}

run_id <- function(ds, ct, seed) {
  if (ct == "native") {
    # Existing OpenBLAS runs (auto-detected SKYLAKEX kernel)
    sprintf("%s__docker_openblas_t1_s%03d_v540", ds, seed)
  } else {
    sprintf("%s__docker_openblas_%s_t1_s%03d_v540", ds, ct, seed)
  }
}

rds_for <- function(rid) file.path(runs_dir, rid, paste0(rid, ".rds"))

cat("=======================================================================\n")
cat("OPENBLAS CORETYPE COMPARISON\n")
cat("=======================================================================\n")
cat("Reference coretype: SKYLAKEX (native, existing openblas runs)\n")
cat("Test coretypes:", paste(toupper(setdiff(coretypes, ref_ct)), collapse = ", "), "\n")
cat("dims=1:", DIMS, " k=", K_PARAM, " res=", RES, "\n\n", sep = "")

results_annoy <- list()
results_rann  <- list()

for (ds in datasets) {
  cat("===", toupper(ds), "===\n\n")

  for (ct in coretypes) {
    if (ct == ref_ct) next

    ari_annoy <- numeric(0); nd_annoy <- numeric(0)
    ari_rann  <- numeric(0); nd_rann  <- numeric(0)
    n_cmp <- 0
    total_cells <- NA_integer_

    for (s in seeds) {
      rid_ref <- run_id(ds, ref_ct, s)
      rid_ct  <- run_id(ds, ct, s)
      p_ref   <- rds_for(rid_ref)
      p_ct    <- rds_for(rid_ct)
      if (!file.exists(p_ref) || !file.exists(p_ct)) next

      obj_ref <- readRDS(p_ref)
      obj_ct  <- readRDS(p_ct)
      if (is.na(total_cells)) total_cells <- ncol(obj_ref)

      # --- Annoy (saved) ---
      cl_ref_a <- as.character(obj_ref$seurat_clusters)
      cl_ct_a  <- as.character(obj_ct$seurat_clusters)
      ari_a    <- adjustedRandIndex(cl_ref_a, cl_ct_a)
      nd_a     <- align_and_count_diff(cl_ref_a, cl_ct_a)
      ari_annoy <- c(ari_annoy, ari_a)
      nd_annoy  <- c(nd_annoy, nd_a)

      results_annoy[[length(results_annoy) + 1]] <- data.table(
        dataset = ds, coretype = toupper(ct), seed = s,
        ari = ari_a, n_diff = nd_a
      )

      # --- RANN (reclustered) ---
      obj_ref_x <- recluster_exact(obj_ref, s)
      obj_ct_x  <- recluster_exact(obj_ct, s)
      cl_ref_r  <- as.character(obj_ref_x$seurat_clusters)
      cl_ct_r   <- as.character(obj_ct_x$seurat_clusters)
      ari_r     <- adjustedRandIndex(cl_ref_r, cl_ct_r)
      nd_r      <- align_and_count_diff(cl_ref_r, cl_ct_r)
      ari_rann  <- c(ari_rann, ari_r)
      nd_rann   <- c(nd_rann, nd_r)

      results_rann[[length(results_rann) + 1]] <- data.table(
        dataset = ds, coretype = toupper(ct), seed = s,
        ari = ari_r, n_diff = nd_r
      )

      n_cmp <- n_cmp + 1
      rm(obj_ref, obj_ct, obj_ref_x, obj_ct_x); gc(verbose = FALSE)
    }

    if (n_cmp > 0) {
      cat(sprintf("  %s vs %s (%d seeds, %d cells):\n",
                  toupper(ref_ct), toupper(ct), n_cmp, total_cells))
      cat(sprintf("    Annoy: ARI mean=%.6f min=%.6f  cells_diff mean=%.1f max=%d (%.2f%%)\n",
                  mean(ari_annoy), min(ari_annoy),
                  mean(nd_annoy), max(nd_annoy),
                  100 * max(nd_annoy) / total_cells))
      cat(sprintf("    RANN : ARI mean=%.6f min=%.6f  cells_diff mean=%.1f max=%d (%.2f%%)\n",
                  mean(ari_rann), min(ari_rann),
                  mean(nd_rann), max(nd_rann),
                  100 * max(nd_rann) / total_cells))
    } else {
      cat(sprintf("  %s vs %s: (no paired runs available)\n",
                  toupper(ref_ct), toupper(ct)))
    }
    cat("\n")
  }
}

# --- Global summary ---
if (length(results_annoy) > 0) {
  da <- rbindlist(results_annoy)
  dr <- rbindlist(results_rann)

  cat("=======================================================================\n")
  cat("GLOBAL SUMMARY\n")
  cat("=======================================================================\n\n")

  cat(sprintf("Total comparisons: %d\n\n", nrow(da)))

  for (ct in setdiff(toupper(coretypes), toupper(ref_ct))) {
    sa <- da[coretype == ct]
    sr <- dr[coretype == ct]
    if (nrow(sa) == 0) next
    cat(sprintf("%s vs %s:\n", toupper(ref_ct), ct))
    cat(sprintf("  Annoy: ARI mean=%.6f min=%.6f max=%.6f\n",
                mean(sa$ari), min(sa$ari), max(sa$ari)))
    cat(sprintf("  RANN : ARI mean=%.6f min=%.6f max=%.6f\n",
                mean(sr$ari), min(sr$ari), max(sr$ari)))
    cat("\n")
  }

  fwrite(da, csv_path("coretype_annoy.csv"))
  fwrite(dr, csv_path("coretype_rann.csv"))
  cat("Results saved to: results/coretype_annoy.csv, results/coretype_rann.csv\n")
}

# --- PCA drift (seed 1 only, all coretypes) ---
cat("\n")
cat("=======================================================================\n")
cat("PCA EMBEDDING DRIFT (seed s001, per-PC breakdown)\n")
cat("=======================================================================\n\n")

pca_rows <- list()
for (ds in datasets) {
  cat("---", toupper(ds), "---\n")

  rid_ref <- run_id(ds, ref_ct, 1)
  p_ref   <- rds_for(rid_ref)
  if (!file.exists(p_ref)) { cat("  (reference not found)\n\n"); next }
  obj_ref <- readRDS(p_ref)
  pca_ref <- Embeddings(obj_ref, "pca")

  for (ct in coretypes) {
    if (ct == ref_ct) next
    rid_ct <- run_id(ds, ct, 1)
    p_ct   <- rds_for(rid_ct)
    if (!file.exists(p_ct)) next
    obj_ct <- readRDS(p_ct)
    pca_ct <- Embeddings(obj_ct, "pca")

    # Sign alignment
    signs <- sign(colSums(pca_ref * pca_ct))
    signs[signs == 0] <- 1
    pca_ct_aligned <- sweep(pca_ct, 2, signs, "*")
    n_flipped <- sum(signs < 0)

    # Per-PC residual (aligned)
    per_pc_max <- apply(abs(pca_ref - pca_ct_aligned), 2, max)

    # Summary metrics
    frob_raw     <- sqrt(sum((pca_ref - pca_ct)^2))
    frob_aligned <- sqrt(sum((pca_ref - pca_ct_aligned)^2))
    max_abs_1_30 <- max(per_pc_max[1:30])
    max_abs_all  <- max(per_pc_max)
    worst_pc     <- which.max(per_pc_max)

    cat(sprintf("  %s vs %-10s  flips=%2d  frob_aligned=%10.4f  max|Δ| PCs1-30=%.3e  max|Δ| all=%.3e (PC%d)\n",
                toupper(ref_ct), toupper(ct), n_flipped, frob_aligned,
                max_abs_1_30, max_abs_all, worst_pc))

    pca_rows[[length(pca_rows) + 1]] <- data.table(
      dataset = ds, coretype = toupper(ct), seed = 1,
      n_flipped = n_flipped,
      frob_raw = frob_raw, frob_aligned = frob_aligned,
      max_abs_1_30 = max_abs_1_30, max_abs_all = max_abs_all,
      worst_pc = worst_pc
    )

    rm(obj_ct); gc(verbose = FALSE)
  }
  rm(obj_ref); gc(verbose = FALSE)
  cat("\n")
}

if (length(pca_rows) > 0) {
  fwrite(rbindlist(pca_rows), csv_path("coretype_pca_drift.csv"))
  cat("PCA drift saved to: results/coretype_pca_drift.csv\n")
}

cat("\nDone.\n")
