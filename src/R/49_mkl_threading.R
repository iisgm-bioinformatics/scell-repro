#!/usr/bin/env Rscript
# =============================================================================
# 49_mkl_threading.R — Threading factor with multi-threaded MKL
# =============================================================================
# The main threading grid uses OpenBLAS (13/18/27_*threading*.R). This script
# repeats the same comparisons for MKL: 1 thread (docker_mkl_t1, from the BLAS
# grid) against 2 and 4 threads (docker_mkl_t2 / _t4, from
# workflows/run_mkl_threading.sh), 4 datasets x 30 seeds.
#
# Part 1  Per (dataset, seed, thread count), t1 vs tN:
#           - stored labels (default Annoy): ARI, identical label vector,
#             marker-gene Jaccard, stored SNN graph identical;
#           - reclustered with exact RANN (dims = 1:30, pipeline parameters):
#             ARI, KNN graph identical;
#           - sign-aligned PCA max|delta| in PCs 1-30 and 31-50.
# Part 2  RunPCA CPU time / wall time by thread count, from the per-run
#         metadata: confirms that the requested thread counts took effect.
#
# Default mode (SCELL_THREAD_MODE=default): the same comparisons for the runs
# made with the thread count left to the library (one thread per core of the
# machine; workflows/run_default_threading.sh), in the OpenBLAS and in the MKL
# container, each against its 1-thread run. SCELL_DEFAULT_THREADS gives the
# thread count of the run IDs (default: the cores of this machine). The output
# files are default_threading_results*.csv and default_threading_effective*.csv,
# with a column for the library and, for every dataset, the variable features
# shared and whether their order is the same.
#
# Usage: Rscript src/R/49_mkl_threading.R [dataset]
#   Without an argument: the four full-grid datasets. With one of the larger
#   datasets (LARGE_DATASETS in paths.R; runs from
#   SCELL_DATASETS=<dataset> workflows/run_mkl_threading.sh) the same
#   comparisons are made on it and the output files carry the suffix
#   _<dataset>.
#
# Parallelism: set SCELL_CORES (one task per dataset x seed x thread count).
# A task holds two runs and their reclusterings in memory; on the larger
# datasets this is several GB per task and grows with the size of the stored
# run, so run_all.sh gives lung65k fewer cores than pbmc68k.
#
# Outputs (with the suffix _<dataset> for a larger dataset, whose results
# table also records the variable features shared and whether their order is
# the same):
#   results/csv/mkl_threading_results.csv
#   results/csv/mkl_threading_effective.csv
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(jsonlite)
})

source(here::here("src/R/paths.R"))
source(here::here("src/R/utils/recluster.R"))
source(here::here("src/R/utils/metrics.R"))

DEFAULT_MODE  <- Sys.getenv("SCELL_THREAD_MODE") == "default"
thread_counts <- if (DEFAULT_MODE)
  as.integer(Sys.getenv("SCELL_DEFAULT_THREADS", parallel::detectCores())) else c(2, 4)
blas_list     <- if (DEFAULT_MODE) c("openblas", "mkl") else "mkl"
OUT_PREFIX    <- if (DEFAULT_MODE) "default_threading" else "mkl_threading"
KEY           <- c(if (DEFAULT_MODE) "blas", "dataset", "threads")
KEY_POOLED    <- c(if (DEFAULT_MODE) "blas", "threads")
ref_threads   <- 1
N_CORES       <- as.integer(Sys.getenv("SCELL_CORES", "1"))

.arg <- commandArgs(trailingOnly = TRUE)
if (length(.arg) >= 1) {
  if (!.arg[1] %in% LARGE_DATASETS) stop("Unknown supplementary dataset: ", .arg[1])
  ds_list <- .arg[1]
  SUFFIX  <- paste0("_", .arg[1])
} else {
  ds_list <- DATASETS
  SUFFIX  <- ""
}

jaccard <- function(a, b) length(intersect(a, b)) / length(union(a, b))

# Same entries and names in two sparse graphs, without converting them to
# dense matrices (a dense cells x cells matrix of a larger dataset takes
# tens of GB).
same_graph <- function(A, B) {
  identical(dim(A), dim(B)) && identical(dimnames(A), dimnames(B)) &&
    Matrix::nnzero(A != B) == 0
}

run_id_for <- function(ds, tc, s, blas = "mkl") sprintf("%s__docker_%s_t%d_s%03d_v540", ds, blas, tc, s)
rds_for    <- function(rid) run_rds(rid)
mark_for   <- function(rid) file.path(RUNS_DIR, rid, paste0(rid, "_markers.csv"))

cat("=======================================================================\n")
if (DEFAULT_MODE) {
  cat("THREADING FACTOR AT THE DEFAULT OF THE LIBRARY (t1 vs t", thread_counts,
      "; OpenBLAS and MKL): ", paste(ds_list, collapse = ", "), "\n", sep = "")
} else
cat("THREADING FACTOR WITH MULTI-THREADED MKL (t1 vs t2, t4):", paste(ds_list, collapse = ", "), "\n")
cat("=======================================================================\n")

# --- Part 1 ------------------------------------------------------------------
tasks <- CJ(blas = blas_list, dataset = ds_list, seed = SEEDS, threads = thread_counts, sorted = FALSE)

one_task <- function(i) {
  ds <- tasks$dataset[i]; s <- tasks$seed[i]; tc <- tasks$threads[i]; bl <- tasks$blas[i]
  rid_ref <- run_id_for(ds, ref_threads, s, bl); rid_test <- run_id_for(ds, tc, s, bl)
  # an empty table when a run is absent; NULL is left to mean a lost worker
  if (!file.exists(rds_for(rid_ref)) || !file.exists(rds_for(rid_test))) return(data.table())
  a <- readRDS(rds_for(rid_ref)); b <- readRDS(rds_for(rid_test))

  cl_a <- as.character(a$seurat_clusters); cl_b <- as.character(b$seurat_clusters)
  ea <- Embeddings(a, "pca"); eb <- Embeddings(b, "pca")
  signs <- pc_signs(ea, eb)
  d <- abs(ea - sweep(eb, 2, signs, "*"))

  ax <- recluster(a, s); bx <- recluster(b, s)

  data.table(
    blas = bl, dataset = ds, seed = s, threads = tc,
    ari_annoy        = adjustedRandIndex(cl_a, cl_b),
    labels_identical = identical(cl_a, cl_b),
    marker_jaccard   = jaccard(unique(fread(mark_for(rid_ref))$gene),
                               unique(fread(mark_for(rid_test))$gene)),
    snn_identical    = identical(a@graphs$RNA_snn, b@graphs$RNA_snn),
    ari_rann         = adjustedRandIndex(as.character(ax$seurat_clusters),
                                         as.character(bx$seurat_clusters)),
    knn_identical    = same_graph(ax@graphs$RNA_nn, bx@graphs$RNA_nn),
    max_abs_pc1_30   = max(d[, 1:30]),
    max_abs_pc31_50  = max(d[, 31:50]),
    hvg_shared       = length(intersect(VariableFeatures(a), VariableFeatures(b))),
    hvg_same_order   = identical(VariableFeatures(a), VariableFeatures(b)))
}

res <- parallel::mclapply(seq_len(nrow(tasks)), one_task,
                          mc.cores = max(1, N_CORES), mc.preschedule = FALSE)
stop_if_failed(res)
lost <- sapply(res, is.null)
if (any(lost)) stop(sum(lost), " task(s) returned nothing (worker lost, e.g. out of memory); ",
                    "rerun with a lower SCELL_CORES")
dt <- rbindlist(res)
# The shared variable features and their order are reported for a larger
# dataset only; the table of the four full-grid datasets keeps its columns.
# In the default mode they are kept for every dataset, with the library.
if (!DEFAULT_MODE) dt[, blas := NULL]
if (SUFFIX == "" && !DEFAULT_MODE) dt[, c("hvg_shared", "hvg_same_order") := NULL]
cat("\nComparisons available:", nrow(dt), "of", nrow(tasks), "\n")

cat("\n--- Part 1a: clustering and graphs, t1 vs tN, by dataset ---\n")
print(dt[, .(n = .N,
             ari1_annoy = sum(ari_annoy == 1), min_ari_annoy = min(ari_annoy),
             labels_identical = sum(labels_identical),
             min_marker_jaccard = min(marker_jaccard),
             snn_identical = sum(snn_identical),
             ari1_rann = sum(ari_rann == 1), min_ari_rann = min(ari_rann),
             knn_identical = sum(knn_identical)),
         keyby = KEY], digits = 4)

cat("\nPooled over datasets:\n")
print(dt[, .(n = .N,
             ari1_annoy = sum(ari_annoy == 1), min_ari_annoy = min(ari_annoy),
             snn_identical = sum(snn_identical),
             ari1_rann = sum(ari_rann == 1), min_ari_rann = min(ari_rann),
             knn_identical = sum(knn_identical)),
         keyby = KEY_POOLED], digits = 4)
cat(sprintf("\nTOTAL: ARI = 1 in %d / %d (Annoy) and %d / %d (RANN); KNN identical %d / %d\n",
            sum(dt$ari_annoy == 1), nrow(dt), sum(dt$ari_rann == 1), nrow(dt),
            sum(dt$knn_identical), nrow(dt)))

cat("\n--- Part 1b: sign-aligned PCA max|delta|, t1 vs tN ---\n")
print(dt[, .(n = .N,
             n_nonzero_pc1_30 = sum(max_abs_pc1_30 > 0),
             median_pc1_30  = median(max_abs_pc1_30),  max_pc1_30  = max(max_abs_pc1_30),
             median_pc31_50 = median(max_abs_pc31_50), max_pc31_50 = max(max_abs_pc31_50)),
         keyby = KEY], digits = 3)
cat("\nPooled over datasets:\n")
print(dt[, .(n = .N,
             n_nonzero_pc1_30 = sum(max_abs_pc1_30 > 0),
             median_pc1_30  = median(max_abs_pc1_30),  max_pc1_30  = max(max_abs_pc1_30),
             median_pc31_50 = median(max_abs_pc31_50), max_pc31_50 = max(max_abs_pc31_50)),
         keyby = KEY_POOLED], digits = 3)

if (SUFFIX != "" || DEFAULT_MODE) {
  cat("\n--- Part 1c: variable features of t1 and tN (of 2,000), and PC 31-50 drift by order ---\n")
  print(dt[, .(n = .N, same_set = sum(hvg_shared == 2000), min_shared = min(hvg_shared),
               max_shared = max(hvg_shared), same_order = sum(hvg_same_order)),
           keyby = KEY])
  print(dt[, .(n = .N, min_pc31_50 = min(max_abs_pc31_50), max_pc31_50 = max(max_abs_pc31_50)),
           keyby = c(KEY, "hvg_same_order")], digits = 3)
}

# --- Part 2 ------------------------------------------------------------------
meta_dir <- file.path(RESULTS_DIR, "run_metadata")
meta <- rbindlist(lapply(blas_list, function(bl) rbindlist(lapply(c(ref_threads, thread_counts), function(tc) {
  rbindlist(lapply(ds_list, function(ds) rbindlist(lapply(SEEDS, function(s) {
    f <- file.path(meta_dir, paste0(run_id_for(ds, tc, s, bl), ".json"))
    if (!file.exists(f)) return(NULL)
    m  <- fromJSON(f)
    tm <- as.data.table(m$extra$timings)[step == "RunPCA"]
    data.table(blas = bl, dataset = ds, seed = s, threads = tc,
               blas_library = basename(m$blas_library),
               pca_user_s = tm$user_s, pca_wall_s = tm$wall_s)
  }))))
}))))
thr <- meta[, .(n_runs = .N,
                pca_wall_s_median     = median(pca_wall_s),
                pca_user_s_median     = median(pca_user_s),
                cpu_wall_ratio_median = median(pca_user_s / pca_wall_s),
                cpu_wall_ratio_min    = min(pca_user_s / pca_wall_s),
                cpu_wall_ratio_max    = max(pca_user_s / pca_wall_s)),
            keyby = KEY]
thr[, speedup_vs_t1 := pca_wall_s_median[threads == 1] / pca_wall_s_median,
    by = c(if (DEFAULT_MODE) "blas", "dataset")]
cat("\n--- Part 2: RunPCA CPU/wall ratio by thread count of the run ---\n")
cat("BLAS library recorded:", paste(unique(meta$blas_library), collapse = "; "), "\n")
cat("Note: the", if (DEFAULT_MODE) "default-thread" else "t2/t4", "runs were executed several at a time (see the launcher), the\n")
cat("t1 runs one at a time; wall times are therefore not a clean speed benchmark.\n")
print(thr, digits = 3)
cat("\nPooled over datasets:\n")
print(meta[, .(n_runs = .N, cpu_wall_ratio_median = median(pca_user_s / pca_wall_s),
               cpu_wall_ratio_min = min(pca_user_s / pca_wall_s),
               runs_ratio_above_1.2 = sum(pca_user_s / pca_wall_s > 1.2)),
           keyby = KEY_POOLED], digits = 3)

fwrite(dt,  csv_path(sprintf("%s_results%s.csv", OUT_PREFIX, SUFFIX)))
fwrite(thr, csv_path(sprintf("%s_effective%s.csv", OUT_PREFIX, SUFFIX)))
cat(sprintf("\nSaved %s_results%s.csv and %s_effective%s.csv in %s\n",
            OUT_PREFIX, SUFFIX, OUT_PREFIX, SUFFIX, CSV_DIR))
cat("Done.\n")
