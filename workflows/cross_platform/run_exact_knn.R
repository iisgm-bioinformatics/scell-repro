#!/usr/bin/env Rscript
# =============================================================================
# run_exact_knn.R — exact neighbour search on the cross-platform runs
# =============================================================================
# Run on the cross-platform machine (macOS) after run_test.R. The pipeline run
# stores the clustering obtained with Seurat's default approximate neighbour
# search (Annoy). This script takes the PCA stored in each cross-platform run
# and repeats FindNeighbors + FindClusters on that machine:
#   - with exact search (RANN), and
#   - with Annoy again, to check that the stored result is reproduced.
# Parameters and seed are those of the pipeline (src/R/utils/recluster.R).
#
# It lets compare.R tell, on the Linux side, whether a difference in labels
# between platforms comes from the approximate neighbour search.
#
# Usage (from the project root):
#   Rscript workflows/cross_platform/run_exact_knn.R
#
# Output, one small file per run, next to the run's RDS:
#   results/runs/<run_id>/<run_id>_knn_check.rds
#     labels_rann, labels_annoy   cluster labels (named by cell)
#     nn_rann, nn_annoy           k-nearest-neighbour graphs (sparse matrices)
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
})

source(here::here("src/R/paths.R"))
source(here::here("src/R/utils/recluster.R"))

# One BLAS thread, as in the pipeline run (no linear algebra of note is done
# here, but the setting is kept the same).
Sys.setenv(VECLIB_MAXIMUM_THREADS = "1", OMP_NUM_THREADS = "1",
           OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")

cross_runs <- grep("__macos_", list.dirs(RUNS_DIR, full.names = FALSE,
                                         recursive = FALSE), value = TRUE)
if (length(cross_runs) == 0) {
  cat("No cross-platform runs found in", RUNS_DIR, "\n")
  quit(save = "no", status = 1)
}

for (rid in cross_runs) {
  rds <- run_rds(rid)
  if (!file.exists(rds)) {
    cat("SKIP (no RDS):", rid, "\n")
    next
  }
  seed <- as.integer(sub(".*_s(\\d+)_v\\d+$", "\\1", rid))
  obj  <- readRDS(rds)
  stored <- as.character(obj@meta.data$seurat_clusters)

  out <- list(run_id = rid, seed = seed)
  for (nn in c("rann", "annoy")) {
    o <- recluster(obj, seed, nn.method = nn)
    out[[paste0("labels_", nn)]] <- setNames(as.character(Idents(o)), colnames(o))
    out[[paste0("nn_", nn)]]     <- as(o@graphs[[grep("_nn$", names(o@graphs))[1]]],
                                       "CsparseMatrix")
  }
  same_annoy <- identical(unname(out$labels_annoy), stored)
  cat(sprintf("%s: seed %d | clusters rann=%d annoy=%d | Annoy reproduces the stored labels: %s\n",
              rid, seed, length(unique(out$labels_rann)),
              length(unique(out$labels_annoy)), same_annoy))

  saveRDS(out, file.path(RUNS_DIR, rid, paste0(rid, "_knn_check.rds")))
}
cat("Done. Copy results/runs/*__macos_*/*_knn_check.rds to the Linux host.\n")
