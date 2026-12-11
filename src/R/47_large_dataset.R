#!/usr/bin/env Rscript
# =============================================================================
# 47_large_dataset.R — BLAS invariance on a dataset above 50k cells
# =============================================================================
# Reduced replication of the BLAS axis on a supplementary large dataset
# (LARGE_DATASETS in paths.R; runs from workflows/run_large_dataset.sh):
# 3 BLAS x 30 seeds, same pipeline and parameters as the main grid.
#
# Usage: Rscript src/R/47_large_dataset.R [dataset]
#   default dataset: pbmc68k (68,579-cell PBMC); also lung65k (65,662 cells).
#   Output files of a non-default dataset carry the suffix _<dataset>.
#
# Per seed and BLAS pair (NETLIB-OpenBLAS, NETLIB-MKL, OpenBLAS-MKL):
#   * ARI of the stored (Annoy) clustering and of an exact-RANN reclustering
#   * byte identity of the SNN graph (Annoy as stored, RANN as rebuilt)
#   * sign-aligned PCA drift, per PC and by range (PC 1-30, PC 31-50)
# Plus the eigenvalue-gap profile and the per-PC drift x gap product, for
# comparison with the four primary datasets (34/35_eigenvalue_gap_*.R), and the
# seed-to-seed ARI among the seeds within each BLAS for context.
#
# Outputs:
#   results/csv/large_dataset_ari.csv         per seed x pair
#   results/csv/large_dataset_gap_drift.csv   per PC
#   results/csv/large_dataset_seed_ari.csv    seed pairs within BLAS
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

source(here::here("src/R/paths.R"))
source(here::here("src/R/utils/recluster.R"))
source(here::here("src/R/utils/metrics.R"))

.arg       <- commandArgs(trailingOnly = TRUE)
ds         <- if (length(.arg) >= 1) .arg[1] else LARGE_DATASET
if (!ds %in% LARGE_DATASETS) stop("Unknown supplementary dataset: ", ds)
SUFFIX     <- if (ds == LARGE_DATASET) "" else paste0("_", ds)
seeds      <- LARGE_DATASET_SEEDS
blas_list  <- BLAS_LIBS
blas_pairs <- list(c("netlib", "openblas"), c("netlib", "mkl"), c("openblas", "mkl"))

rds_for <- function(bl, s) {
  rid <- sprintf("%s__docker_%s_t1_s%03d_v540", ds, bl, s)
  run_rds(rid)
}

cat("=======================================================================\n")
cat("LARGE-DATASET BLAS REPLICATION:", ds, "\n")
cat("=======================================================================\n")

N_CORES <- as.integer(Sys.getenv("SCELL_CORES", "1"))

# One task per seed (exact KNN on ~68k cells takes minutes per run); set
# SCELL_CORES to process seeds concurrently (about 5 GB of memory per task).
process_seed <- function(s) {
  ari_rows <- list(); drift_rows <- list(); labels <- list(); lambda <- NULL; info <- NULL
  run <- list()
  for (bl in blas_list) {
    p <- rds_for(bl, s)
    if (!file.exists(p)) stop("Missing run: ", p)
    obj <- readRDS(p)
    if (bl == blas_list[1]) {
      lambda <- Stdev(obj, "pca")^2
      info <- c(cells = ncol(obj), genes = nrow(obj),
                clusters = length(unique(obj$seurat_clusters)))
    }
    xo <- recluster(obj, s)
    run[[bl]] <- list(
      emb       = Embeddings(obj, "pca")[, 1:50, drop = FALSE],
      cl_annoy  = as.character(obj$seurat_clusters),
      snn_annoy = obj@graphs$RNA_snn,
      cl_rann   = as.character(xo$seurat_clusters),
      snn_rann  = xo@graphs$RNA_snn)
    labels[[bl]] <- run[[bl]]$cl_annoy
    rm(obj, xo); gc(verbose = FALSE)
  }
  for (pr in blas_pairs) {
    a <- run[[pr[1]]]; b <- run[[pr[2]]]
    d <- per_pc_drift(a$emb, b$emb)
    ari_rows[[length(ari_rows) + 1]] <- data.table(
      dataset = ds, seed = s, ref_blas = pr[1], test_blas = pr[2],
      ari_annoy = adjustedRandIndex(a$cl_annoy, b$cl_annoy),
      ari_rann  = adjustedRandIndex(a$cl_rann,  b$cl_rann),
      snn_identical_annoy = identical(a$snn_annoy, b$snn_annoy),
      snn_identical_rann  = identical(a$snn_rann,  b$snn_rann),
      max_abs_pc1_30  = max(d[1:30]),
      max_abs_pc31_50 = max(d[31:50]))
    drift_rows[[length(drift_rows) + 1]] <- data.table(
      seed = s, pair = paste(pr, collapse = "_vs_"), pc = 1:50, max_abs = d)
  }
  message(sprintf("  seed %d done", s))
  list(ari = rbindlist(ari_rows), drift = rbindlist(drift_rows), labels = labels,
       lambda = lambda, info = info)
}

res <- parallel::mclapply(seeds, process_seed, mc.cores = max(1, N_CORES),
                          mc.preschedule = FALSE)
stop_if_failed(res)

ari_rows   <- lapply(res, `[[`, "ari")
drift_rows <- lapply(res, `[[`, "drift")
lambda     <- res[[1]]$lambda        # spectrum of the first seed, reference BLAS
seed_labels <- list()
for (i in seq_along(seeds)) for (bl in blas_list) {
  seed_labels[[bl]][[as.character(seeds[i])]] <- res[[i]]$labels[[bl]]
}
cat(sprintf("Cells: %d | genes: %d | clusters (seed %d, %s): %d\n\n",
            res[[1]]$info[["cells"]], res[[1]]$info[["genes"]], seeds[1], blas_list[1],
            res[[1]]$info[["clusters"]]))
rm(res); gc(verbose = FALSE)

ari   <- rbindlist(ari_rows)
drift <- rbindlist(drift_rows)

cat("\n--- Cross-BLAS comparisons (", nrow(ari), " = ", length(blas_pairs), " pairs x ",
    length(seeds), " seeds) ---\n", sep = "")
print(ari[, .(n = .N, ari1_annoy = sum(ari_annoy == 1), ari1_rann = sum(ari_rann == 1),
              snn_identical_annoy = sum(snn_identical_annoy),
              snn_identical_rann = sum(snn_identical_rann),
              max_abs_pc1_30 = max(max_abs_pc1_30), max_abs_pc31_50 = max(max_abs_pc31_50)),
          by = .(ref_blas, test_blas)], digits = 4)
cat(sprintf("\nARI = 1 (Annoy): %d/%d | ARI = 1 (RANN): %d/%d\n",
            sum(ari$ari_annoy == 1), nrow(ari), sum(ari$ari_rann == 1), nrow(ari)))
cat(sprintf("SNN byte-identical (Annoy): %d/%d | (RANN): %d/%d\n",
            sum(ari$snn_identical_annoy), nrow(ari), sum(ari$snn_identical_rann), nrow(ari)))
cat(sprintf("PCA drift max|delta|: PC 1-30 max = %.3g | PC 31-50 max = %.3g\n",
            max(ari$max_abs_pc1_30), max(ari$max_abs_pc31_50)))

# --- Eigenvalue-gap profile and drift x gap ---------------------------------
gap <- c(-diff(lambda), NA_real_)
gd  <- drift[, .(max_abs_drift_pooled = max(max_abs), n_comparisons = .N), by = pc]
gd[, `:=`(dataset = ds, lambda = lambda[pc], gap = gap[pc])]
gd[, drift_x_gap := max_abs_drift_pooled * gap]
setcolorder(gd, c("dataset", "pc", "lambda", "gap", "max_abs_drift_pooled",
                  "drift_x_gap", "n_comparisons"))

rng <- function(lo, hi) gd[pc >= lo & pc <= hi]
cat("\n--- Eigenvalue-gap profile ---\n")
for (r in list(c(1, 10), c(11, 30), c(31, 40), c(41, 49))) {
  x <- rng(r[1], r[2])
  cat(sprintf("  PC %2d-%2d: gap mean=%.4g min=%.4g | drift max=%.3g | drift x gap median=%.3g max=%.3g\n",
              r[1], r[2], mean(x$gap), min(x$gap), max(x$max_abs_drift_pooled),
              median(x$drift_x_gap), max(x$drift_x_gap)))
}
cat(sprintf("  Gap-collapse factor (mean gap PC 1-10 / PC 41-49): %.0fx\n",
            mean(rng(1, 10)$gap) / mean(rng(41, 49)$gap)))

# --- Seed-to-seed ARI within each BLAS (context for the invariance) ---------
seed_ari <- rbindlist(lapply(blas_list, function(bl) {
  pr <- combn(names(seed_labels[[bl]]), 2, simplify = FALSE)
  rbindlist(lapply(pr, function(p) data.table(
    dataset = ds, blas = bl, seed_a = as.integer(p[1]), seed_b = as.integer(p[2]),
    ari = adjustedRandIndex(seed_labels[[bl]][[p[1]]], seed_labels[[bl]][[p[2]]]))))
}))
cat(sprintf("\n--- Seed-to-seed ARI within BLAS (Annoy, C(%d,2) = %d pairs each) ---\n",
            length(seeds), choose(length(seeds), 2)))
print(seed_ari[, .(n = .N, mean = mean(ari), min = min(ari), max = max(ari)), by = blas],
      digits = 4)

fwrite(ari,      csv_path(sprintf("large_dataset_ari%s.csv", SUFFIX)))
fwrite(gd,       csv_path(sprintf("large_dataset_gap_drift%s.csv", SUFFIX)))
fwrite(seed_ari, csv_path(sprintf("large_dataset_seed_ari%s.csv", SUFFIX)))
cat(sprintf("\nSaved large_dataset_{ari,gap_drift,seed_ari}%s.csv in %s\n", SUFFIX, CSV_DIR))
cat("Done.\n")
