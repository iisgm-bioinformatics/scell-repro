#!/usr/bin/env Rscript
# =============================================================================
# pca_hash.R — Per-run MD5 checksums for cross-host replication checks
# =============================================================================
# Reads the saved per-run Seurat objects from results/runs/ and reports MD5
# checksums per run. Numeric matrices are serialised deterministically
# (column-major double precision via writeBin); character vectors are written
# one element per line. No analysis is re-run; this is pure hashing.
#
# Two modes:
#
# 1. `all` (the mode used for the cross-host comparison). Every run stored in
#    results/runs/ is hashed (runs of other platforms, named *__macos_*, are
#    left out), and each line carries four hashes, of the 50-PC PCA embedding,
#    the cluster labels, the variable features in their order and the UMAP
#    embedding ("absent" if the run stores no UMAP):
#
#      docker run --rm -e SCELL_CORES=4 \
#        -v $(pwd)/results:/workspace/results:ro \
#        -v $(pwd)/workflows/cross_host/pca_hash.R:/tmp/pca_hash.R:ro \
#        -w /workspace \
#        scell-repro/r-openblas \
#        Rscript /tmp/pca_hash.R all \
#        > results/cross_host/run_md5_<hostname>.txt
#
#    Output columns:
#      <run_id> pca=<md5> labels=<md5> hvg=<md5> umap=<md5> dim=<n_cells>x<n_pcs>
#
#    SCELL_CORES sets the number of runs read at a time (default 1; a run of
#    the larger datasets takes about 6 GB). The files of two hosts are compared
#    with workflows/cross_host/compare_run_hashes.sh.
#
# 2. No argument (the earlier, smaller check). Only the PCA embedding of a
#    canonical subset of the grid is hashed: seed = 1; 4 datasets x (3 BLAS +
#    4 forced OpenBLAS coretypes) = 28 runs, all single-threaded. A run of the
#    subset that is not stored is reported as MISSING.
#
#      Rscript /tmp/pca_hash.R > results/cross_host/pca_md5_<hostname>.txt
#
#    Output columns:
#      <run_id> <md5> dim=<n_cells>x<n_pcs>
#
#    The files of two hosts are compared with diff.
#
# Cross-host predicted outcome: identical MD5 per run_id between any two
# physical Linux hosts that share the same OpenBLAS coretype dispatch
# (e.g., two Skylake-X-family CPUs both auto-selecting SKYLAKEX) and the
# same pinned Docker image.
# =============================================================================

suppressPackageStartupMessages(library(Seurat))

md5_num <- function(x) {
  f <- tempfile(); on.exit(unlink(f))
  writeBin(as.numeric(x), f)
  unname(tools::md5sum(f))
}
md5_chr <- function(x) {
  f <- tempfile(); on.exit(unlink(f))
  writeLines(as.character(x), f, useBytes = TRUE)
  unname(tools::md5sum(f))
}
rds_of <- function(id) file.path("results/runs", id, paste0(id, ".rds"))

if (identical(commandArgs(trailingOnly = TRUE)[1], "all")) {
  # ---- every stored run: PCA, labels, variable features, UMAP -------------
  ids <- sort(list.dirs("results/runs", full.names = FALSE, recursive = FALSE))
  ids <- ids[!grepl("__macos_", ids) & file.exists(rds_of(ids))]
  hash_run <- function(id) {
    obj <- readRDS(rds_of(id))
    pca <- Embeddings(obj, "pca")
    umap <- if ("umap" %in% Reductions(obj)) md5_num(Embeddings(obj, "umap")) else "absent"
    sprintf("%s pca=%s labels=%s hvg=%s umap=%s dim=%dx%d", id, md5_num(pca),
            md5_chr(obj$seurat_clusters), md5_chr(VariableFeatures(obj)), umap,
            nrow(pca), ncol(pca))
  }
  n_cores <- max(1L, as.integer(Sys.getenv("SCELL_CORES", "1")))
  out <- parallel::mclapply(ids, hash_run, mc.cores = n_cores, mc.preschedule = FALSE)
  bad <- !vapply(out, is.character, logical(1))
  if (any(bad)) stop("Hashing failed for: ", paste(ids[bad], collapse = ", "))
  writeLines(unlist(out))
  quit(save = "no")
}

# ---- canonical subset: PCA only ------------------------------------------
datasets   <- c("pbmc5k", "pbmc10k", "mouse_brain", "heart_e18")
blas_keys  <- c("netlib", "openblas", "mkl")
core_keys  <- c("prescott", "nehalem", "haswell", "zen")

ids <- c(
  as.vector(outer(datasets, blas_keys,
                  function(d, b) sprintf("%s__docker_%s_t1_s001_v540", d, b))),
  as.vector(outer(datasets, core_keys,
                  function(d, c) sprintf("%s__docker_openblas_%s_t1_s001_v540", d, c)))
)

for (id in ids) {
  p <- file.path("results/runs", id, paste0(id, ".rds"))
  if (!file.exists(p)) {
    cat(id, "MISSING\n")
    next
  }
  pca <- Embeddings(readRDS(p), "pca")
  tmpf <- tempfile()
  writeBin(as.numeric(pca), tmpf)
  cat(id, unname(tools::md5sum(tmpf)),
      sprintf("dim=%dx%d", nrow(pca), ncol(pca)), "\n")
  unlink(tmpf)
}
