#!/usr/bin/env Rscript
# =============================================================================
# 29_sensitivity_dims.R — Sensitivity of reproducibility to dims choice
# =============================================================================
# Addresses the question: does the number of PCs used for clustering affect
# whether numerical differences propagate to cluster assignments?
#
# Part 1: PCA variance profile — what does the elbow look like, and how many
#         PCs would a researcher typically select?
# Part 2: Recluster with RANN (exact KNN) at dims = 10, 20, 30, 40, 50 and
#         compare ARI for all 3 ordered BLAS pairs at each level
#         (MKL vs NETLIB, MKL vs OPENBLAS, NETLIB vs OPENBLAS).
# Part 3: Same as Part 2 but for ISA (MKL native vs SSE4.2/AVX2/AVX-512).
# Part 4: Same as Part 2 but for CORETYPE (OpenBLAS native vs
#         PRESCOTT/NEHALEM/HASWELL/ZEN).
#
# Uses existing RDS files (50 PCs already computed). No pipeline re-runs needed.
#
# Output:
#   results/sensitivity_dims_pca_variance.csv  (variance explained per PC)
#   results/sensitivity_dims_ari.csv           (ARI per dataset × BLAS × seed × dims)
#   results/sensitivity_dims_isa_ari.csv       (ARI per dataset × ISA × seed × dims)
#   results/sensitivity_dims_coretype_ari.csv  (ARI per dataset × coretype × seed × dims)
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

source(here::here("src/R/paths.R"))

runs_dir  <- RUNS_DIR
datasets  <- DATASETS
seeds     <- SEEDS
blas_list <- c("netlib", "openblas", "mkl")

# Variance profile uses the MKL run (variance is BLAS-independent up to
# numerical precision; any of the three BLAS would give the same numbers).
var_ref_blas <- "mkl"

# Part 2 enumerates all 3 ordered BLAS pairs so the CSV covers
# {mkl-vs-netlib, mkl-vs-openblas, netlib-vs-openblas}.
blas_pairs <- list(
  list(ref = "mkl",    test = "netlib"),
  list(ref = "mkl",    test = "openblas"),
  list(ref = "netlib", test = "openblas")
)

dims_levels <- c(10, 20, 30, 40, 50)
K_PARAM     <- 20   # Must match config/experiment_params.yaml
RES         <- 0.8
ALG         <- 1

run_id_for <- function(ds, bl, s) {
  sprintf("%s__docker_%s_t1_s%03d_v540", ds, bl, s)
}
rds_for <- function(rid) file.path(runs_dir, rid, paste0(rid, ".rds"))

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
cat("SENSITIVITY OF BLAS REPRODUCIBILITY TO DIMS CHOICE\n")
cat("=======================================================================\n\n")

# =========================================================================
# Part 1: PCA variance profile
# =========================================================================
cat("=== PART 1: PCA VARIANCE PROFILE ===\n\n")

var_results <- list()

for (ds in datasets) {
  # Use reference BLAS, seed 1 — variance profile is near-identical across BLAS
  rid <- run_id_for(ds, var_ref_blas, 1)
  rds_path <- rds_for(rid)

  if (!file.exists(rds_path)) {
    cat("  SKIP", ds, "— file not found\n")
    next
  }

  obj <- readRDS(rds_path)
  sdev <- Stdev(obj, reduction = "pca")  # standard deviations per PC
  var_explained <- sdev^2
  pct <- 100 * var_explained / sum(var_explained)
  cum_pct <- cumsum(pct)

  for (i in seq_along(sdev)) {
    var_results[[length(var_results) + 1]] <- data.table(
      dataset     = ds,
      pc          = i,
      sdev        = sdev[i],
      var_pct     = pct[i],
      cum_var_pct = cum_pct[i]
    )
  }

  cat(sprintf("  %s: cumulative variance at PC10=%.1f%%, PC20=%.1f%%, PC30=%.1f%%, PC40=%.1f%%, PC50=%.1f%%\n",
              ds, cum_pct[10], cum_pct[20], cum_pct[30], cum_pct[40], cum_pct[50]))

  rm(obj); gc(verbose = FALSE)
}
cat("\n")

var_dt <- rbindlist(var_results)
fwrite(var_dt, csv_path("sensitivity_dims_pca_variance.csv"))
cat("Saved: results/sensitivity_dims_pca_variance.csv\n\n")

# =========================================================================
# Part 2: ARI between BLAS at different dims levels
# =========================================================================
cat("=== PART 2: BLAS ARI BY DIMS LEVEL (RANN EXACT KNN) ===\n\n")

ari_results <- list()

for (ds in datasets) {
  cat("===", toupper(ds), "===\n")

  for (pair in blas_pairs) {
    ref_blas  <- pair$ref
    test_blas <- pair$test

    for (s in seeds) {
      rid_ref  <- run_id_for(ds, ref_blas, s)
      rid_test <- run_id_for(ds, test_blas, s)
      rds_ref  <- rds_for(rid_ref)
      rds_test <- rds_for(rid_test)

      if (!file.exists(rds_ref) || !file.exists(rds_test)) next

      obj_ref  <- readRDS(rds_ref)
      obj_test <- readRDS(rds_test)

      for (nd in dims_levels) {
        obj_r <- FindNeighbors(obj_ref, dims = 1:nd, k.param = K_PARAM,
                               nn.method = "rann", verbose = FALSE)
        obj_r <- FindClusters(obj_r, resolution = RES, algorithm = ALG,
                              random.seed = s, verbose = FALSE)

        obj_t <- FindNeighbors(obj_test, dims = 1:nd, k.param = K_PARAM,
                               nn.method = "rann", verbose = FALSE)
        obj_t <- FindClusters(obj_t, resolution = RES, algorithm = ALG,
                              random.seed = s, verbose = FALSE)

        cl_ref  <- as.character(obj_r$seurat_clusters)
        cl_test <- as.character(obj_t$seurat_clusters)

        ari <- adjustedRandIndex(cl_ref, cl_test)

        ari_results[[length(ari_results) + 1]] <- data.table(
          dataset   = ds,
          seed      = s,
          ref_blas  = ref_blas,
          test_blas = test_blas,
          dims      = nd,
          ari       = ari,
          n_cl_ref  = length(unique(cl_ref)),
          n_cl_test = length(unique(cl_test))
        )

        rm(obj_r, obj_t)
      }

      rm(obj_ref, obj_test); gc(verbose = FALSE)
    }

    # Summary for this pair
    sub <- rbindlist(ari_results[sapply(ari_results, function(r)
      r$dataset[1] == ds & r$ref_blas[1] == ref_blas & r$test_blas[1] == test_blas)])

    cat(sprintf("\n  %s vs %s:\n", toupper(ref_blas), toupper(test_blas)))
    for (nd in dims_levels) {
      s_nd <- sub[dims == nd]
      if (nrow(s_nd) > 0) {
        cat(sprintf("    dims=1:%d  ARI: mean=%.6f  min=%.6f  max=%.6f  (n=%d)\n",
                    nd, mean(s_nd$ari), min(s_nd$ari), max(s_nd$ari), nrow(s_nd)))
      }
    }
  }
  cat("\n")
}

ari_dt <- rbindlist(ari_results)

cat("=======================================================================\n")
cat("GLOBAL SUMMARY: ARI BY DIMS LEVEL\n")
cat("=======================================================================\n\n")

for (nd in dims_levels) {
  sub <- ari_dt[dims == nd]
  cat(sprintf("dims=1:%d (all datasets, all BLAS pairs, n=%d):\n", nd, nrow(sub)))
  cat(sprintf("  ARI: mean=%.6f  min=%.6f  max=%.6f\n",
              mean(sub$ari), min(sub$ari), max(sub$ari)))
  n_perfect <- sum(sub$ari == 1.0)
  cat(sprintf("  Perfect (ARI=1.0): %d / %d (%.1f%%)\n",
              n_perfect, nrow(sub), 100 * n_perfect / nrow(sub)))
  cat("\n")
}

fwrite(ari_dt, csv_path("sensitivity_dims_ari.csv"))
cat("Saved: results/sensitivity_dims_ari.csv\n")

# =========================================================================
# Part 3: ISA — ARI between ISA levels at different dims
# =========================================================================
cat("\n=== PART 3: ISA ARI BY DIMS LEVEL (RANN EXACT KNN) ===\n\n")

isa_ref   <- "mkl"          # native (AVX-512 on this CPU)
# Only the two non-trivial ISA pairs are reported. On this host (i9-10980XE
# with native AVX-512 dispatch), default-MKL and forced-MKL-AVX-512 execute
# the same code path, so the (mkl vs mkl-avx512) pair is bit-identical by
# construction (verified empirically: ARI = 1.000 in 120/120 reclusterings
# at every tested dims level). Including it inflated the per-factor
# perfect-rate reported in the dims-sensitivity Results without measuring
# any additional ISA-driven perturbation.
isa_tests <- c("mkl-sse4_2", "mkl-avx2")

isa_run_id <- function(ds, isa, s) {
  sprintf("%s__docker_%s_t1_s%03d_v540", ds, isa, s)
}

isa_results <- list()

for (ds in datasets) {
  cat("===", toupper(ds), "===\n")

  for (test_isa in isa_tests) {
    for (s in seeds) {
      rid_ref  <- isa_run_id(ds, isa_ref, s)
      rid_test <- isa_run_id(ds, test_isa, s)
      rds_ref  <- rds_for(rid_ref)
      rds_test <- rds_for(rid_test)

      if (!file.exists(rds_ref) || !file.exists(rds_test)) next

      obj_ref  <- readRDS(rds_ref)
      obj_test <- readRDS(rds_test)

      for (nd in dims_levels) {
        obj_r <- FindNeighbors(obj_ref, dims = 1:nd, k.param = K_PARAM,
                               nn.method = "rann", verbose = FALSE)
        obj_r <- FindClusters(obj_r, resolution = RES, algorithm = ALG,
                              random.seed = s, verbose = FALSE)

        obj_t <- FindNeighbors(obj_test, dims = 1:nd, k.param = K_PARAM,
                               nn.method = "rann", verbose = FALSE)
        obj_t <- FindClusters(obj_t, resolution = RES, algorithm = ALG,
                              random.seed = s, verbose = FALSE)

        cl_ref  <- as.character(obj_r$seurat_clusters)
        cl_test <- as.character(obj_t$seurat_clusters)

        ari <- adjustedRandIndex(cl_ref, cl_test)

        isa_results[[length(isa_results) + 1]] <- data.table(
          dataset  = ds,
          seed     = s,
          factor   = "ISA",
          ref      = isa_ref,
          test     = test_isa,
          dims     = nd,
          ari      = ari,
          n_cl_ref  = length(unique(cl_ref)),
          n_cl_test = length(unique(cl_test))
        )

        rm(obj_r, obj_t)
      }

      rm(obj_ref, obj_test); gc(verbose = FALSE)
    }

    # Summary for this pair
    sub <- rbindlist(isa_results[sapply(isa_results, function(r)
      r$dataset[1] == ds & r$test[1] == test_isa)])

    cat(sprintf("\n  MKL(native) vs %s:\n", toupper(test_isa)))
    for (nd in dims_levels) {
      s_nd <- sub[dims == nd]
      if (nrow(s_nd) > 0) {
        cat(sprintf("    dims=1:%d  ARI: mean=%.6f  min=%.6f  max=%.6f  (n=%d)\n",
                    nd, mean(s_nd$ari), min(s_nd$ari), max(s_nd$ari), nrow(s_nd)))
      }
    }
  }
  cat("\n")
}

isa_dt <- rbindlist(isa_results)

cat("=======================================================================\n")
cat("ISA SUMMARY: ARI BY DIMS LEVEL\n")
cat("=======================================================================\n\n")

for (nd in dims_levels) {
  sub <- isa_dt[dims == nd]
  cat(sprintf("dims=1:%d (all datasets, all ISA pairs, n=%d):\n", nd, nrow(sub)))
  cat(sprintf("  ARI: mean=%.6f  min=%.6f  max=%.6f\n",
              mean(sub$ari), min(sub$ari), max(sub$ari)))
  n_perfect <- sum(sub$ari == 1.0)
  cat(sprintf("  Perfect (ARI=1.0): %d / %d (%.1f%%)\n",
              n_perfect, nrow(sub), 100 * n_perfect / nrow(sub)))
  cat("\n")
}

fwrite(isa_dt, csv_path("sensitivity_dims_isa_ari.csv"))
cat("Saved: results/sensitivity_dims_isa_ari.csv\n")

# =========================================================================
# Part 4: CORETYPE — ARI between coretype levels at different dims
# =========================================================================
cat("\n=== PART 4: CORETYPE ARI BY DIMS LEVEL (RANN EXACT KNN) ===\n\n")

ct_ref   <- "openblas"      # native (SKYLAKEX on this CPU)
ct_tests <- c("openblas_prescott", "openblas_nehalem", "openblas_haswell", "openblas_zen")

ct_run_id <- function(ds, ct, s) {
  sprintf("%s__docker_%s_t1_s%03d_v540", ds, ct, s)
}

ct_results <- list()

for (ds in datasets) {
  cat("===", toupper(ds), "===\n")

  for (test_ct in ct_tests) {
    for (s in seeds) {
      rid_ref  <- ct_run_id(ds, ct_ref, s)
      rid_test <- ct_run_id(ds, test_ct, s)
      rds_ref  <- rds_for(rid_ref)
      rds_test <- rds_for(rid_test)

      if (!file.exists(rds_ref) || !file.exists(rds_test)) next

      obj_ref  <- readRDS(rds_ref)
      obj_test <- readRDS(rds_test)

      for (nd in dims_levels) {
        obj_r <- FindNeighbors(obj_ref, dims = 1:nd, k.param = K_PARAM,
                               nn.method = "rann", verbose = FALSE)
        obj_r <- FindClusters(obj_r, resolution = RES, algorithm = ALG,
                              random.seed = s, verbose = FALSE)

        obj_t <- FindNeighbors(obj_test, dims = 1:nd, k.param = K_PARAM,
                               nn.method = "rann", verbose = FALSE)
        obj_t <- FindClusters(obj_t, resolution = RES, algorithm = ALG,
                              random.seed = s, verbose = FALSE)

        cl_ref  <- as.character(obj_r$seurat_clusters)
        cl_test <- as.character(obj_t$seurat_clusters)

        ari <- adjustedRandIndex(cl_ref, cl_test)

        ct_results[[length(ct_results) + 1]] <- data.table(
          dataset  = ds,
          seed     = s,
          factor   = "CORETYPE",
          ref      = ct_ref,
          test     = test_ct,
          dims     = nd,
          ari      = ari,
          n_cl_ref  = length(unique(cl_ref)),
          n_cl_test = length(unique(cl_test))
        )

        rm(obj_r, obj_t)
      }

      rm(obj_ref, obj_test); gc(verbose = FALSE)
    }

    # Summary for this pair
    sub <- rbindlist(ct_results[sapply(ct_results, function(r)
      r$dataset[1] == ds & r$test[1] == test_ct)])

    ct_label <- sub("openblas_", "", test_ct)
    cat(sprintf("\n  NATIVE(SKYLAKEX) vs %s:\n", toupper(ct_label)))
    for (nd in dims_levels) {
      s_nd <- sub[dims == nd]
      if (nrow(s_nd) > 0) {
        cat(sprintf("    dims=1:%d  ARI: mean=%.6f  min=%.6f  max=%.6f  (n=%d)\n",
                    nd, mean(s_nd$ari), min(s_nd$ari), max(s_nd$ari), nrow(s_nd)))
      }
    }
  }
  cat("\n")
}

ct_dt <- rbindlist(ct_results)

cat("=======================================================================\n")
cat("CORETYPE SUMMARY: ARI BY DIMS LEVEL\n")
cat("=======================================================================\n\n")

for (nd in dims_levels) {
  sub <- ct_dt[dims == nd]
  cat(sprintf("dims=1:%d (all datasets, all CORETYPE pairs, n=%d):\n", nd, nrow(sub)))
  cat(sprintf("  ARI: mean=%.6f  min=%.6f  max=%.6f\n",
              mean(sub$ari), min(sub$ari), max(sub$ari)))
  n_perfect <- sum(sub$ari == 1.0)
  cat(sprintf("  Perfect (ARI=1.0): %d / %d (%.1f%%)\n",
              n_perfect, nrow(sub), 100 * n_perfect / nrow(sub)))
  cat("\n")
}

fwrite(ct_dt, csv_path("sensitivity_dims_coretype_ari.csv"))
cat("Saved: results/sensitivity_dims_coretype_ari.csv\n")

cat("\nDone.\n")
