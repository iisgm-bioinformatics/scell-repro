#!/usr/bin/env Rscript
# =============================================================================
# 19_compare_host_vs_docker.R — Host vs Docker comparison (Annoy + RANN)
# =============================================================================
# For each (dataset, BLAS, seed), compares the host run against the Docker run
# with the SAME BLAS. Reports:
#   Layer 1 (Annoy)  — uses seurat_clusters as saved by the pipeline
#   Layer 2 (RANN)   — re-runs FindNeighbors(nn.method="rann") + FindClusters
#
# BLAS levels: NETLIB, OPENBLAS  (MKL only exists in Docker, so excluded)
# Datasets:    pbmc5k, pbmc10k, mouse_brain, heart_e18
# Threads:     t1 only
#
# Rationale: the Docker BLAS grid established that NETLIB vs OPENBLAS vs MKL
# are RANN-distinguishable at ARI ~0.91-0.92 on mouse_brain. The interesting
# question here is whether, holding BLAS fixed, the host and Docker stacks
# produce identical results or if there is residual host/container drift
# (different libc, dynamic linker, glibc math funcs, etc.).
# =============================================================================

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
  library(Seurat)
})

source(here::here("src/R/paths.R"))

runs_dir  <- RUNS_DIR
datasets  <- DATASETS
blas_list <- c("netlib", "openblas")
seeds     <- SEEDS

DIMS    <- 30   # Must match config/experiment_params.yaml → pipeline.neighbors.dims
K_PARAM <- 20
RES     <- 0.8
ALG     <- 1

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

run_id_for <- function(ds, env, blas, seed) {
  sp <- sprintf("%03d", seed)
  paste0(ds, "__", env, "_", blas, "_t1_s", sp, "_v540")
}

rds_for <- function(rid) file.path(runs_dir, rid, paste0(rid, ".rds"))

cat("=======================================================================\n")
cat("HOST vs DOCKER (same BLAS) — Annoy and RANN\n")
cat("=======================================================================\n\n")

results_annoy <- list()
results_rann  <- list()

for (ds in datasets) {
  cat("===", toupper(ds), "===\n\n")

  for (bl in blas_list) {
    ari_annoy <- numeric(0); nd_annoy <- numeric(0)
    ari_rann  <- numeric(0); nd_rann  <- numeric(0)
    cl_match_annoy <- 0; cl_match_rann <- 0
    n_cmp <- 0
    total_cells <- NA_integer_

    for (s in seeds) {
      rid_h <- run_id_for(ds, "host",   bl, s)
      rid_d <- run_id_for(ds, "docker", bl, s)
      p_h <- rds_for(rid_h)
      p_d <- rds_for(rid_d)
      if (!file.exists(p_h) || !file.exists(p_d)) next

      obj_h <- readRDS(p_h)
      obj_d <- readRDS(p_d)
      if (is.na(total_cells)) total_cells <- ncol(obj_h)

      # Layer 1 — Annoy (as saved)
      cl_h_a <- as.character(obj_h@meta.data$seurat_clusters)
      cl_d_a <- as.character(obj_d@meta.data$seurat_clusters)
      ari_a  <- adjustedRandIndex(cl_h_a, cl_d_a)
      nd_a   <- align_and_count_diff(cl_h_a, cl_d_a)
      k_h_a  <- length(unique(cl_h_a))
      k_d_a  <- length(unique(cl_d_a))
      if (k_h_a == k_d_a) cl_match_annoy <- cl_match_annoy + 1

      ari_annoy <- c(ari_annoy, ari_a)
      nd_annoy  <- c(nd_annoy,  nd_a)

      results_annoy[[length(results_annoy) + 1]] <- data.table(
        dataset = ds, blas = bl, seed = s,
        ari = ari_a, n_diff = nd_a,
        n_cl_host = k_h_a, n_cl_docker = k_d_a
      )

      # Layer 2 — RANN (re-cluster both)
      obj_h_x <- recluster_exact(obj_h, s)
      obj_d_x <- recluster_exact(obj_d, s)
      cl_h_r <- as.character(obj_h_x$seurat_clusters)
      cl_d_r <- as.character(obj_d_x$seurat_clusters)
      ari_r  <- adjustedRandIndex(cl_h_r, cl_d_r)
      nd_r   <- align_and_count_diff(cl_h_r, cl_d_r)
      k_h_r  <- length(unique(cl_h_r))
      k_d_r  <- length(unique(cl_d_r))
      if (k_h_r == k_d_r) cl_match_rann <- cl_match_rann + 1

      ari_rann <- c(ari_rann, ari_r)
      nd_rann  <- c(nd_rann,  nd_r)

      results_rann[[length(results_rann) + 1]] <- data.table(
        dataset = ds, blas = bl, seed = s,
        ari = ari_r, n_diff = nd_r,
        n_cl_host = k_h_r, n_cl_docker = k_d_r
      )

      n_cmp <- n_cmp + 1

      rm(obj_h, obj_d, obj_h_x, obj_d_x)
      gc(verbose = FALSE)
    }

    cat(sprintf("  host vs docker, BLAS=%s (%d seeds, %d cells):\n",
                toupper(bl), n_cmp, ifelse(is.na(total_cells), 0, total_cells)))
    if (n_cmp > 0) {
      cat(sprintf("    Annoy: ARI mean=%.6f min=%.6f  same_k=%d/%d  cells_diff mean=%.1f max=%d (%.2f%%)\n",
                  mean(ari_annoy), min(ari_annoy), cl_match_annoy, n_cmp,
                  mean(nd_annoy), max(nd_annoy),
                  100 * max(nd_annoy) / total_cells))
      cat(sprintf("    RANN : ARI mean=%.6f min=%.6f  same_k=%d/%d  cells_diff mean=%.1f max=%d (%.2f%%)\n",
                  mean(ari_rann), min(ari_rann), cl_match_rann, n_cmp,
                  mean(nd_rann), max(nd_rann),
                  100 * max(nd_rann) / total_cells))
    } else {
      cat("    (no paired host/docker runs available)\n")
    }
    cat("\n")
  }
}

# ---- Global summary + PCA drift ---------------------------------------------
if (length(results_annoy) > 0) {
  da <- rbindlist(results_annoy)
  dr <- rbindlist(results_rann)

  cat("=======================================================================\n")
  cat("GLOBAL SUMMARY\n")
  cat("=======================================================================\n\n")

  for (bl in blas_list) {
    sa <- da[blas == bl]
    sr <- dr[blas == bl]
    if (nrow(sa) == 0) next
    cat(sprintf("BLAS=%s (all datasets):\n", toupper(bl)))
    cat(sprintf("  Annoy: ARI mean=%.6f min=%.6f  cells_diff mean=%.1f max=%d\n",
                mean(sa$ari), min(sa$ari), mean(sa$n_diff), max(sa$n_diff)))
    cat(sprintf("  RANN : ARI mean=%.6f min=%.6f  cells_diff mean=%.1f max=%d\n",
                mean(sr$ari), min(sr$ari), mean(sr$n_diff), max(sr$n_diff)))
    cat("\n")
  }

  fwrite(da, csv_path("host_vs_docker_annoy.csv"))
  fwrite(dr, csv_path("host_vs_docker_rann.csv"))
  cat("Results saved to:\n")
  cat("  results/host_vs_docker_annoy.csv\n")
  cat("  results/host_vs_docker_rann.csv\n")
}

# ---- PCA Frobenius drift (host vs docker, same seed) ------------------------
cat("\n")
cat("=======================================================================\n")
cat("PCA EMBEDDING DRIFT (host vs docker, same BLAS, seed s001)\n")
cat("=======================================================================\n\n")

pca_rows <- list()
for (ds in datasets) {
  for (bl in blas_list) {
    rid_h <- run_id_for(ds, "host",   bl, 1)
    rid_d <- run_id_for(ds, "docker", bl, 1)
    p_h <- rds_for(rid_h); p_d <- rds_for(rid_d)
    if (!file.exists(p_h) || !file.exists(p_d)) next
    obj_h <- readRDS(p_h); obj_d <- readRDS(p_d)
    pca_h <- Embeddings(obj_h, "pca")
    pca_d <- Embeddings(obj_d, "pca")
    # Robust to sign flips per component
    signs <- sign(colSums(pca_h * pca_d))
    signs[signs == 0] <- 1
    pca_d_aligned <- sweep(pca_d, 2, signs, "*")
    frob_raw <- sqrt(sum((pca_h - pca_d)^2))
    frob_signed <- sqrt(sum((pca_h - pca_d_aligned)^2))
    max_abs <- max(abs(pca_h - pca_d_aligned))
    cat(sprintf("  %-12s %-9s  frob_raw=%10.4f  frob_sign_aligned=%10.4f  max|Δ|=%.3e\n",
                ds, toupper(bl), frob_raw, frob_signed, max_abs))
    pca_rows[[length(pca_rows) + 1]] <- data.table(
      dataset = ds, blas = bl, seed = 1,
      frob_raw = frob_raw, frob_signed = frob_signed, max_abs_diff = max_abs
    )
    rm(obj_h, obj_d); gc(verbose = FALSE)
  }
}
if (length(pca_rows) > 0) {
  fwrite(rbindlist(pca_rows), csv_path("host_vs_docker_pca_drift.csv"))
  cat("\nPCA drift saved to: results/host_vs_docker_pca_drift.csv\n")
}

cat("\nDone.\n")
