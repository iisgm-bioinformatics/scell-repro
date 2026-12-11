#!/usr/bin/env Rscript
# =============================================================================
# 22_compare_seeds_exact.R — Seed variation: Annoy vs RANN disentanglement
# =============================================================================
# Purpose: determine whether Annoy's stochastic KNN contributes to the seed
# variation (ARI 0.81-1.0), or whether it is entirely Louvain.
#
# Method:
#   For each (dataset, seed), recluster with RANN (exact KNN, deterministic
#   given the PCA) + FindClusters with the pipeline's own random.seed.
#   Compare seed 1 (reference) against seeds 2-30 for both:
#     - Annoy layer (saved seurat_clusters)
#     - RANN layer (reclustered here)
#
# Interpretation:
#   RANN ARI ≈ Annoy ARI → Annoy adds no stochastic variation; all from Louvain
#   RANN ARI > Annoy ARI → Annoy approximation contributes variation
#
# Additionally checks whether RANN KNN graphs are identical across seeds
# (they should be, if PCA is seed-invariant in PCs 1-30).
#
# BLAS: MKL Docker t1 (arbitrary choice — BLAS is irrelevant for this test)
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

source(here::here("src/R/paths.R"))
source(here::here("src/R/utils/recluster.R"))
source(here::here("src/R/utils/metrics.R"))

# Optional argument: one of the larger datasets. The reclustering of those
# datasets is done by 56_large_dataset_seed_frob_annoy.R (Part A); with the
# argument this script only reads that table and applies the tests below to
# it, writing seeds_{equivalence,saturation,wilcoxon}_<dataset>.csv.
LARGE_ARG <- large_dataset_arg()
datasets <- if (is.null(LARGE_ARG)) DATASETS else LARGE_ARG
SUFFIX   <- if (is.null(LARGE_ARG)) "" else paste0("_", LARGE_ARG)
seeds    <- SEEDS
REF_SEED <- 1

DIMS    <- PIPE_DIMS
K_PARAM <- PIPE_K_PARAM
RES     <- PIPE_RES

align_and_count_diff <- function(cl1, cl2) {
  tab <- table(cl2, cl1)
  mapping <- colnames(tab)[apply(tab, 1, which.max)]
  names(mapping) <- rownames(tab)
  cl2_aligned <- mapping[cl2]
  sum(cl1 != cl2_aligned)
}

run_id <- function(ds, seed) {
  sprintf("%s__docker_mkl_t1_s%03d_v540", ds, seed)
}

cat("=======================================================================\n")
cat("SEED VARIATION: ANNOY vs RANN DISENTANGLEMENT\n")
cat("=======================================================================\n")
cat("BLAS: MKL Docker t1 | Reference seed:", REF_SEED, "\n")
cat("dims=1:", DIMS, " k=", K_PARAM, " res=", RES, "\n\n", sep = "")

results <- list()

for (ds in (if (is.null(LARGE_ARG)) datasets else character(0))) {
  cat("===", toupper(ds), "===\n\n")

  # --- Load and recluster reference ---
  rid_ref <- run_id(ds, REF_SEED)
  obj_ref <- readRDS(run_rds(rid_ref))
  cl_ref_annoy <- as.character(obj_ref$seurat_clusters)

  obj_ref_x <- recluster(obj_ref, REF_SEED)
  cl_ref_rann <- as.character(obj_ref_x$seurat_clusters)
  # Save reference KNN graph (nn.idx) for graph-identity check
  knn_ref <- obj_ref_x@graphs$RNA_nn
  rm(obj_ref); gc(verbose = FALSE)

  total_cells <- length(cl_ref_annoy)
  knn_identical_count <- 0
  n_compared <- 0

  for (s in seeds) {
    if (s == REF_SEED) next

    rid_s <- run_id(ds, s)
    p_s   <- run_rds(rid_s)
    if (!file.exists(p_s)) next

    obj_s <- readRDS(p_s)

    # --- Annoy layer (saved) ---
    cl_s_annoy <- as.character(obj_s$seurat_clusters)
    ari_annoy  <- adjustedRandIndex(cl_ref_annoy, cl_s_annoy)
    nd_annoy   <- align_and_count_diff(cl_ref_annoy, cl_s_annoy)

    # --- RANN layer (reclustered with seed s) ---
    obj_s_x   <- recluster(obj_s, s)
    cl_s_rann <- as.character(obj_s_x$seurat_clusters)
    ari_rann   <- adjustedRandIndex(cl_ref_rann, cl_s_rann)
    nd_rann    <- align_and_count_diff(cl_ref_rann, cl_s_rann)

    # --- KNN graph identity check ---
    knn_s <- obj_s_x@graphs$RNA_nn
    graphs_identical <- identical(as.matrix(knn_ref), as.matrix(knn_s))
    if (graphs_identical) knn_identical_count <- knn_identical_count + 1

    results[[length(results) + 1]] <- data.table(
      dataset = ds, seed = s,
      ari_annoy = ari_annoy, n_diff_annoy = nd_annoy,
      ari_rann  = ari_rann,  n_diff_rann  = nd_rann,
      knn_identical = graphs_identical
    )

    n_compared <- n_compared + 1
    rm(obj_s, obj_s_x, knn_s); gc(verbose = FALSE)
  }

  rm(obj_ref_x, knn_ref); gc(verbose = FALSE)

  # --- Per-dataset summary ---
  dt <- rbindlist(results[sapply(results, function(r) r$dataset[1] == ds)])
  cat(sprintf("  %d cells, %d seed comparisons (vs ref seed %d)\n",
              total_cells, n_compared, REF_SEED))
  cat(sprintf("  Annoy: ARI mean=%.4f  min=%.4f  max=%.4f  cells_diff mean=%.1f max=%d (%.2f%%)\n",
              mean(dt$ari_annoy), min(dt$ari_annoy), max(dt$ari_annoy),
              mean(dt$n_diff_annoy), max(dt$n_diff_annoy),
              100 * max(dt$n_diff_annoy) / total_cells))
  cat(sprintf("  RANN : ARI mean=%.4f  min=%.4f  max=%.4f  cells_diff mean=%.1f max=%d (%.2f%%)\n",
              mean(dt$ari_rann), min(dt$ari_rann), max(dt$ari_rann),
              mean(dt$n_diff_rann), max(dt$n_diff_rann),
              100 * max(dt$n_diff_rann) / total_cells))
  cat(sprintf("  KNN graphs identical across seeds: %d / %d\n\n",
              knn_identical_count, n_compared))
}

if (!is.null(LARGE_ARG)) {
  results <- list(fread(csv_path(large_csv_name("large_dataset_seeds_annoy_vs_rann", LARGE_ARG))))
  cat("Read", large_csv_name("large_dataset_seeds_annoy_vs_rann", LARGE_ARG), "\n")
}

# --- Global summary ---
if (length(results) > 0) {
  dt_all <- rbindlist(results)

  cat("=======================================================================\n")
  cat("GLOBAL SUMMARY\n")
  cat("=======================================================================\n\n")

  cat(sprintf("Total comparisons: %d (%d dataset%s × 29 seeds)\n\n", nrow(dt_all),
              length(datasets), if (length(datasets) > 1) "s" else ""))

  cat(sprintf("Annoy: ARI mean=%.4f  min=%.4f  max=%.4f\n",
              mean(dt_all$ari_annoy), min(dt_all$ari_annoy), max(dt_all$ari_annoy)))
  cat(sprintf("RANN : ARI mean=%.4f  min=%.4f  max=%.4f\n",
              mean(dt_all$ari_rann), min(dt_all$ari_rann), max(dt_all$ari_rann)))

  cat(sprintf("\nKNN graphs identical across seeds: %d / %d\n",
              sum(dt_all$knn_identical), nrow(dt_all)))

  # Per-dataset Annoy vs RANN comparison
  cat("\nPer-dataset Annoy vs RANN (mean ARI):\n")
  for (ds in datasets) {
    sub <- dt_all[dataset == ds]
    diff <- mean(sub$ari_rann) - mean(sub$ari_annoy)
    cat(sprintf("  %-12s  Annoy=%.4f  RANN=%.4f  Δ=%+.4f\n",
                ds, mean(sub$ari_annoy), mean(sub$ari_rann), diff))
  }

  # Statistical test: paired Wilcoxon on ARI_rann vs ARI_annoy
  wt <- wilcox.test(dt_all$ari_rann, dt_all$ari_annoy, paired = TRUE)
  cat(sprintf("\nPaired Wilcoxon (RANN vs Annoy ARI): V=%.0f, p=%.4g\n", wt$statistic, wt$p.value))

  # Equivalence assessment: a non-significant Wilcoxon does not establish
  # equivalence. Quantify the paired effect size with its 95% CI and test it
  # against a predefined margin (TOST, two one-sided t-tests).
  d         <- dt_all$ari_rann - dt_all$ari_annoy
  EQ_MARGIN <- 0.05   # SESOI on the ARI scale: far below the seed-to-seed
                      # variability (ARI floor ~0.79), so a back-end shift
                      # smaller than this is practically irrelevant.
  ci        <- t.test(d)$conf.int                                   # 95% CI of mean diff
  p_lower   <- t.test(d, mu = -EQ_MARGIN, alternative = "greater")$p.value
  p_upper   <- t.test(d, mu =  EQ_MARGIN, alternative = "less")$p.value
  p_tost    <- max(p_lower, p_upper)                                # equivalent if < 0.05
  ds_diffs  <- sapply(datasets, function(ds) {
    sub <- dt_all[dataset == ds]; mean(sub$ari_rann) - mean(sub$ari_annoy)
  })
  max_abs_ds_diff <- max(abs(ds_diffs))

  cat(sprintf("Paired effect size (RANN - Annoy ARI): mean=%+.4f  median=%+.4f\n",
              mean(d), median(d)))
  cat(sprintf("  95%% CI of mean paired diff: [%+.4f, %+.4f]\n", ci[1], ci[2]))
  cat(sprintf("  Largest per-dataset |mean diff|: %.4f\n", max_abs_ds_diff))
  cat(sprintf("  TOST equivalence at margin +/-%.2f ARI: p=%.4g (%s)\n",
              EQ_MARGIN, p_tost,
              if (p_tost < 0.05) "equivalent within margin" else "NOT equivalent within margin"))

  fwrite(
    data.table(
      comparison      = "ari_rann_vs_ari_annoy",
      n               = length(d),
      mean_diff       = mean(d),
      median_diff     = median(d),
      ci95_low        = ci[1],
      ci95_high       = ci[2],
      max_abs_ds_diff = max_abs_ds_diff,
      tost_margin     = EQ_MARGIN,
      tost_p          = p_tost,
      tost_equivalent = p_tost < 0.05
    ),
    csv_path(sprintf("seeds_equivalence%s.csv", SUFFIX))
  )

  # Saturation: does the seed-floor estimate stabilise before 30 seeds?
  # For each seed budget s, pool the seed-vs-reference comparisons available with
  # seeds 1..s and recompute the pooled floor estimate (exact RANN ARI). If the
  # running mean/SD plateau well before s=30, 30 seeds suffice to characterise
  # the typical floor. The running minimum is also tracked: it may keep dropping,
  # which is the honest caveat that 30 seeds do not bound the extreme worst case.
  sat <- rbindlist(lapply(2:max(seeds), function(s) {
    sub <- dt_all[seed <= s]
    data.table(seeds    = s,
               n        = nrow(sub),
               mean_ari = mean(sub$ari_rann),
               sd_ari   = sd(sub$ari_rann),
               min_ari  = min(sub$ari_rann))
  }))
  tail_sat   <- sat[seeds >= 20]
  mean_drift <- max(tail_sat$mean_ari) - min(tail_sat$mean_ari)
  sd_drift   <- max(tail_sat$sd_ari)   - min(tail_sat$sd_ari)
  min_drift  <- max(tail_sat$min_ari)  - min(tail_sat$min_ari)

  cat("\nSeed-floor saturation (pooled exact-RANN ARI vs seed budget):\n")
  for (s in c(5, 10, 15, 20, 25, 30)) {
    r <- sat[seeds == s]
    if (nrow(r))
      cat(sprintf("  %2d seeds (n=%3d): mean=%.4f  sd=%.4f  min=%.4f\n",
                  r$seeds, r$n, r$mean_ari, r$sd_ari, r$min_ari))
  }
  cat(sprintf("  Drift over seeds 20-30: mean=%.4f  sd=%.4f  min=%.4f\n",
              mean_drift, sd_drift, min_drift))

  fwrite(sat, csv_path(sprintf("seeds_saturation%s.csv", SUFFIX)))

  if (is.null(LARGE_ARG)) fwrite(dt_all, csv_path("seeds_annoy_vs_rann.csv"))
  fwrite(
    data.table(
      test       = "wilcoxon_paired",
      comparison = "ari_rann_vs_ari_annoy",
      n          = nrow(dt_all),
      statistic  = unname(wt$statistic),
      p_value    = wt$p.value
    ),
    csv_path(sprintf("seeds_wilcoxon%s.csv", SUFFIX))
  )
  if (is.null(LARGE_ARG)) cat("\nResults saved to:", csv_path("seeds_annoy_vs_rann.csv"), "\n")
  cat("Wilcoxon stats saved to:", csv_path(sprintf("seeds_wilcoxon%s.csv", SUFFIX)), "\n")
}

cat("\nDone.\n")
