#!/usr/bin/env Rscript
# =============================================================================
# 48_hvg_selection_across_blas.R — Variable-feature selection as a second entry
#                                  point of the arithmetic environment
# =============================================================================
# FindVariableFeatures(vst) fits a loess curve to the mean-variance relation
# and ranks genes by standardised variance. The fit goes through BLAS/LAPACK,
# so standardised variances differ between libraries at rounding level. That
# is harmless unless several genes are tied at the nfeatures cut-off, in which
# case rounding decides which of the tied genes are kept.
#
# Part 1  For every dataset (four primary + the large ones), seed-1 runs of the
#         three BLAS containers: overlap of the 2,000 selected features, largest
#         difference in standardised variance, and the size of the tie that
#         straddles the cut-off.
#         The two Tabula Muris Marrow configurations are added when their
#         rankings are available (39_marrow_gap_profile.R --hvg-only, once per
#         BLAS container).
# Part 2  Large datasets: cross-BLAS ARI with each library's own feature set
#         (from 47_large_dataset.R).
# Part 3  Large datasets with the feature set held fixed (NETLIB's; runs from
#         workflows/run_large_dataset_fixed_hvg.sh): labels, SNN graph and PCA
#         compared with the NETLIB run of the same seed.
#
# Parallelism: set SCELL_CORES for Part 3 (one task per seed).
#
# Outputs:
#   results/csv/hvg_across_blas.csv
#   results/csv/large_dataset_fixed_hvg.csv
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

source(here::here("src/R/paths.R"))
source(here::here("src/R/utils/metrics.R"))

blas_list  <- BLAS_LIBS
blas_pairs <- list(c("netlib", "openblas"), c("netlib", "mkl"), c("openblas", "mkl"))
N_CORES    <- as.integer(Sys.getenv("SCELL_CORES", "1"))

rds_for <- function(ds, bl, s) {
  rid <- sprintf("%s__docker_%s_t1_s%03d_v540", ds, bl, s)
  run_rds(rid)
}

cat("=======================================================================\n")
cat("VARIABLE-FEATURE SELECTION ACROSS BLAS LIBRARIES\n")
cat("=======================================================================\n")

# --- Part 1 ------------------------------------------------------------------
large_ds <- LARGE_DATASETS[sapply(LARGE_DATASETS, function(d)
  all(file.exists(sapply(blas_list, function(bl) rds_for(d, bl, 1)))))]
have_large <- length(large_ds) > 0
all_ds <- c(DATASETS, large_ds)

# One row per BLAS pair. `info` holds, per library: hvg (ordered selected
# features), sv (standardised variance, named by gene) and n_cells.
hvg_pair_rows <- function(ds, info) {
  nfeat <- length(info$netlib$hvg)
  # Tie at the cut-off, in the reference (NETLIB) ranking
  sv   <- sort(unname(info$netlib$sv), decreasing = TRUE)
  cut  <- sv[nfeat]
  tied <- abs(sv - cut) < TIE_TOL
  rbindlist(lapply(blas_pairs, function(pr) {
    a <- info[[pr[1]]]; b <- info[[pr[2]]]
    data.table(
      dataset = ds, n_cells = a$n_cells, ref_blas = pr[1], test_blas = pr[2],
      n_features = nfeat,
      n_shared = length(intersect(a$hvg, b$hvg)),
      same_order = identical(a$hvg, b$hvg),
      max_std_var_diff = max(abs(a$sv - b$sv[names(a$sv)])),
      n_tied_at_cutoff = sum(tied),
      n_tied_selected  = sum(tied[seq_len(nfeat)]),
      n_tied_excluded  = sum(tied[-seq_len(nfeat)]))
  }))
}

hvg_rows <- list()
for (ds in all_ds) {
  info <- lapply(blas_list, function(bl) {
    obj <- readRDS(rds_for(ds, bl, 1))
    hvf <- HVFInfo(obj)
    list(hvg = VariableFeatures(obj),
         sv = setNames(hvf$variance.standardized, rownames(hvf)), n_cells = ncol(obj))
  })
  names(info) <- blas_list
  hvg_rows[[length(hvg_rows) + 1]] <- hvg_pair_rows(ds, info)
  rm(info); gc(verbose = FALSE)
}

# Tabula Muris Marrow configurations (rankings stored per BLAS container)
marrow_dir <- file.path(RESULTS_DIR, "marrow_hvg")
for (ds in c("marrow_p72", "marrow_p72_p73")) {
  files <- file.path(marrow_dir, sprintf("%s__%s.rds", ds, blas_list))
  if (!all(file.exists(files))) { cat("SKIP", ds, ": rankings not found\n"); next }
  info <- lapply(files, function(f) { r <- readRDS(f); list(hvg = r$hvg, sv = r$std_var, n_cells = r$n_cells) })
  names(info) <- blas_list
  hvg_rows[[length(hvg_rows) + 1]] <- hvg_pair_rows(ds, info)
}
hvg <- rbindlist(hvg_rows)
cat("\n--- Part 1: selected variable features across BLAS (seed-1 runs) ---\n")
cat("n_tied_*: genes whose standardised variance equals that of the last selected gene\n")
cat("(NETLIB ranking); a tie with members on both sides of the cut-off can be broken\n")
cat("differently by rounding.\n")
print(hvg, digits = 3)

# --- Part 2 ------------------------------------------------------------------
for (ld in large_ds) {
  f <- csv_path(sprintf("large_dataset_ari%s.csv", if (ld == LARGE_DATASET) "" else paste0("_", ld)))
  if (!file.exists(f)) next
  la <- fread(f)
  cat("\n--- Part 2:", ld, "- each BLAS with its own feature set ---\n")
  print(la[, .(n = .N,
               ari1_annoy = sum(ari_annoy == 1), mean_ari_annoy = mean(ari_annoy), min_ari_annoy = min(ari_annoy),
               ari1_rann  = sum(ari_rann == 1),  mean_ari_rann  = mean(ari_rann),  min_ari_rann  = min(ari_rann)),
           by = .(ref_blas, test_blas)], digits = 4)
}

# --- Part 3 ------------------------------------------------------------------
fx_dir   <- file.path(RESULTS_DIR, "large_dataset_fixed_hvg")
fx_list  <- list()
for (ld in large_ds) {
  fx_files <- list.files(fx_dir, pattern = sprintf("^%s__.*\\.rds$", ld))
  if (length(fx_files) == 0) { cat("\nSKIP Part 3 for", ld, ": no fixed-feature runs\n"); next }
  seeds   <- sort(unique(as.integer(sub(".*_s(\\d{3})\\.rds$", "\\1", fx_files))))
  fx_blas <- sort(unique(sub(".*__([a-z]+)_s\\d{3}\\.rds$", "\\1", fx_files)))

  one_seed <- function(s) {
    ref <- readRDS(rds_for(ld, "netlib", s))
    ref_cl  <- setNames(as.character(ref$seurat_clusters), colnames(ref))
    ref_emb <- Embeddings(ref, "pca")[, 1:50, drop = FALSE]
    ref_snn <- ref@graphs$RNA_snn
    rm(ref); gc(verbose = FALSE)
    rbindlist(lapply(fx_blas, function(bl) {
      f <- file.path(fx_dir, sprintf("%s__%s_s%03d.rds", ld, bl, s))
      if (!file.exists(f)) return(NULL)
      r <- readRDS(f)
      d <- per_pc_drift(ref_emb, r$embeddings[rownames(ref_emb), 1:50, drop = FALSE])
      data.table(dataset = ld, seed = s, ref_blas = "netlib", test_blas = bl,
                 n_shared_hvg_own = r$n_shared_hvg,
                 ari = adjustedRandIndex(ref_cl, r$clusters[names(ref_cl)]),
                 snn_identical = identical(ref_snn, r$snn),
                 max_abs_pc1_30 = max(d[1:30]), max_abs_pc31_50 = max(d[31:50]))
    }))
  }
  res <- parallel::mclapply(seeds, one_seed, mc.cores = max(1, N_CORES), mc.preschedule = FALSE)
  stop_if_failed(res)
  fx_list[[ld]] <- rbindlist(res)

  cat("\n--- Part 3:", ld, "- feature set held fixed (NETLIB's), vs NETLIB run ---\n")
  print(fx_list[[ld]][, .(n = .N, own_features_shared = unique(n_shared_hvg_own),
               ari1 = sum(ari == 1), min_ari = min(ari),
               snn_identical = sum(snn_identical),
               max_abs_pc1_30 = max(max_abs_pc1_30), max_abs_pc31_50 = max(max_abs_pc31_50)),
           by = test_blas], digits = 4)
}
if (length(fx_list) > 0) {
  fx <- rbindlist(fx_list)
  fwrite(fx, csv_path("large_dataset_fixed_hvg.csv"))
}

fwrite(hvg, csv_path("hvg_across_blas.csv"))
cat("\nSaved hvg_across_blas.csv", if (exists("fx")) "and large_dataset_fixed_hvg.csv", "in", CSV_DIR, "\n")
cat("Done.\n")
