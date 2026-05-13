#!/usr/bin/env Rscript
# =============================================================================
# pca_hash.R — Per-run PCA-matrix MD5 for cross-host replication checks
# =============================================================================
# Loads the saved per-run Seurat objects for a canonical subset of the grid
# (seed = 1; 4 datasets x 3 BLAS + 4 coretypes = 28 runs), extracts the 50-PC
# PCA embedding as a plain numeric matrix, serialises it deterministically
# (column-major double-precision via writeBin) and reports MD5 per run.
#
# The 28-run subset covers every PCA-perturbing factor in the env grid
# (3 BLAS at fixed t1 + 4 coretypes vs SkylakeX-native) at the canonical
# seed=1 anchor.
#
# Reads only from results/runs/. No analysis is re-run; this is pure
# hashing.
#
# Usage (run on each host independently, then diff the two outputs):
#
#   docker run --rm \
#     -v $(pwd)/results:/workspace/results:ro \
#     -v $(pwd)/workflows/cross_host/pca_hash.R:/tmp/pca_hash.R:ro \
#     -w /workspace \
#     scell-repro/r-openblas \
#     Rscript /tmp/pca_hash.R \
#     > results/cross_host/pca_md5_<hostname>.txt
#
# Output columns:
#   <run_id> <md5> dim=<n_cells>x<n_pcs>
#
# Cross-host predicted outcome: identical MD5 per run_id between any two
# physical Linux hosts that share the same OpenBLAS coretype dispatch
# (e.g., two Skylake-X-family CPUs both auto-selecting SKYLAKEX) and the
# same pinned Docker image.
# =============================================================================

suppressPackageStartupMessages(library(Seurat))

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
