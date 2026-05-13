#!/usr/bin/env Rscript
# =============================================================================
# 15_compare_isa_exact.R — ISA comparison using EXACT KNN (RANN), not Annoy
# =============================================================================
# Critical finding: Seurat's default FindNeighbors uses Annoy (approximate),
# which masks ISA-induced numerical differences in PCA. Re-running with
# nn.method="rann" reveals the actual ISA effect.
# =============================================================================

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
  library(Seurat)
})

source(here::here("src/R/paths.R"))

runs_dir <- RUNS_DIR
datasets <- DATASETS
seeds    <- SEEDS
isa_levels <- c("sse4_2", "avx2", "avx512")
ref_isa    <- "avx512"

# --- ARI ---
adjustedRandIndex <- function(x, y) {
  tab <- table(x, y)
  a <- sum(choose(tab, 2))
  b <- sum(choose(rowSums(tab), 2))
  c <- sum(choose(colSums(tab), 2))
  n <- sum(tab)
  d <- choose(n, 2)
  expected <- b * c / d
  max_val <- (b + c) / 2
  if (max_val == expected) return(1)
  (a - expected) / (max_val - expected)
}

# --- Label-aligned cell diff ---
align_and_count_diff <- function(cl1, cl2) {
  tab <- table(cl2, cl1)
  mapping <- colnames(tab)[apply(tab, 1, which.max)]
  names(mapping) <- rownames(tab)
  cl2_aligned <- mapping[cl2]
  sum(cl1 != cl2_aligned)
}

# Re-run FindNeighbors and FindClusters with EXACT KNN (RANN) on stored PCA
recluster_exact <- function(obj, params) {
  obj <- FindNeighbors(obj, dims=1:params$dims, k.param=params$k_param,
                       nn.method="rann", verbose=FALSE)
  obj <- FindClusters(obj, resolution=params$resolution, algorithm=params$algorithm,
                       random.seed=params$seed, verbose=FALSE)
  obj
}

# Pipeline params (must match config)
params_default <- list(
  dims = 30, k_param = 20, resolution = 0.8, algorithm = 1, seed = 1  # dims must match config
)

cat("=======================================================================\n")
cat("ISA EFFECT WITH EXACT KNN (RANN, not Annoy)\n")
cat("=======================================================================\n\n")

results <- list()

for (ds in datasets) {
  cat("===", toupper(ds), "===\n\n")

  for (test_isa in setdiff(isa_levels, ref_isa)) {
    ari_vals <- numeric(0)
    n_diff_vals <- numeric(0)
    cl_count_match <- 0
    n_compared <- 0

    for (s in seeds) {
      sp <- sprintf("%03d", s)
      rid_ref  <- paste0(ds, "__docker_mkl-", ref_isa, "_t1_s", sp, "_v540")
      rid_test <- paste0(ds, "__docker_mkl-", test_isa, "_t1_s", sp, "_v540")

      rds_ref  <- file.path(runs_dir, rid_ref, paste0(rid_ref, ".rds"))
      rds_test <- file.path(runs_dir, rid_test, paste0(rid_test, ".rds"))

      if (!file.exists(rds_ref) || !file.exists(rds_test)) next

      obj_ref  <- readRDS(rds_ref)
      obj_test <- readRDS(rds_test)

      # Re-cluster both with exact KNN, using current seed
      params <- params_default
      params$seed <- s

      obj_ref_x  <- recluster_exact(obj_ref, params)
      obj_test_x <- recluster_exact(obj_test, params)

      cl_ref  <- as.character(obj_ref_x$seurat_clusters)
      cl_test <- as.character(obj_test_x$seurat_clusters)

      ari <- adjustedRandIndex(cl_ref, cl_test)
      nd  <- align_and_count_diff(cl_ref, cl_test)

      n_clu_ref  <- length(unique(cl_ref))
      n_clu_test <- length(unique(cl_test))
      if (n_clu_ref == n_clu_test) cl_count_match <- cl_count_match + 1

      ari_vals <- c(ari_vals, ari)
      n_diff_vals <- c(n_diff_vals, nd)
      n_compared <- n_compared + 1

      results[[length(results) + 1]] <- data.table(
        dataset = ds, seed = s, test_isa = test_isa,
        ari = ari, n_diff = nd, n_cl_ref = n_clu_ref, n_cl_test = n_clu_test
      )

      rm(obj_ref, obj_test, obj_ref_x, obj_test_x)
      gc(verbose = FALSE)
    }

    total_cells <- {
      sp1 <- sprintf("%03d", seeds[1])
      rid1 <- paste0(ds, "__docker_mkl-", ref_isa, "_t1_s", sp1, "_v540")
      ncol(readRDS(file.path(runs_dir, rid1, paste0(rid1, ".rds"))))
    }

    cat(sprintf("  AVX-512 vs %s (%d seeds, EXACT KNN):\n", toupper(test_isa), n_compared))
    if (n_compared > 0) {
      cat(sprintf("    ARI:     mean=%.6f  min=%.6f  max=%.6f\n",
                  mean(ari_vals), min(ari_vals), max(ari_vals)))
      cat(sprintf("    Same cluster count: %d/%d\n", cl_count_match, n_compared))
      cat(sprintf("    Cells differing (label-aligned): mean=%.1f  max=%d  (%.2f%% of %d)\n",
                  mean(n_diff_vals), max(n_diff_vals),
                  100 * max(n_diff_vals) / total_cells, total_cells))
    }
    cat("\n")
  }
}

# --- Global summary ---
if (length(results) > 0) {
  res_dt <- rbindlist(results)
  cat("=======================================================================\n")
  cat("GLOBAL SUMMARY (EXACT KNN)\n")
  cat("=======================================================================\n\n")

  for (ti in setdiff(isa_levels, ref_isa)) {
    sub <- res_dt[test_isa == ti]
    cat(sprintf("AVX-512 vs %s (all datasets):\n", toupper(ti)))
    cat(sprintf("  ARI:     mean=%.6f  min=%.6f\n", mean(sub$ari), min(sub$ari)))
    cat(sprintf("  Cells differing: mean=%.1f  max=%d\n", mean(sub$n_diff), max(sub$n_diff)))
    cat("\n")
  }

  cat("Compare to seed variability (12_compare_seeds_annoy.R):\n")
  cat("  pbmc5k seeds:      ARI mean 0.9946, max 172 cells differ (3.0%)\n")
  cat("  pbmc10k seeds:     ARI mean 0.9746, max 425 cells differ (3.7%)\n")
  cat("  mouse_brain seeds: ARI mean 0.9179, max 566 cells differ (10.6%)\n")

  # Persist per-pair RANN ARI results so the ISA exact-KNN comparison count
  # is CSV-traceable (parallel to 17_compare_blas_exact.R / blas_exact_results.csv).
  fwrite(res_dt, csv_path("isa_rann_results.csv"))
  cat(sprintf("\nResults saved to: %s\n", csv_path("isa_rann_results.csv")))
}

cat("\nDone.\n")
