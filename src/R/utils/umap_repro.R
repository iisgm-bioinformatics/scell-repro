# =============================================================================
# umap_repro.R — Reproducible UMAP across BLAS / ISA / coretype backends
# =============================================================================
# A Seurat UMAP layout is not bit-identical across BLAS backends even though the
# clustering is (ARI = 1.000). Two things differ in the PCA embedding that
# RunUMAP consumes:
#   1. Sign freedom: each principal component is defined only up to a sign, and
#      different backends may return +v or -v. RunUMAP uses the *signed*
#      embedding, so a flipped PC changes the layout.
#   2. Numerical drift: ~1e-11 differences in the embedding from non-associative
#      floating-point reduction order.
#
# Fixing a deterministic per-PC sign convention before RunUMAP removes source (1),
# the dominant, discrete source of layout divergence. Because the canonicalised
# embedding is then identical up to ~1e-11, a same-seed RunUMAP rebuilds the same
# neighbour graph and returns the same layout: in the cases verified here
# (mouse_brain and pbmc10k, netlib vs MKL at a fixed seed) the recipe turns a
# raw layout difference of up to ~16 units into a bit-identical UMAP.
#
# Two honest limits remain. (a) Determinism also requires a fixed seed.use AND
# single-threaded uwot: the parallel UMAP optimiser is not bitwise-deterministic,
# so set RCPP_PARALLEL_NUM_THREADS=1. (b) Source (2) is not removed: in principle
# the ~1e-11 drift could flip a near-degenerate nearest neighbour and perturb the
# layout, so bit-identity is not guaranteed for every dataset/seed. Treat this as
# a recipe that eliminates sign-driven irreproducibility, verified bit-identical
# on the tested cases, not a universal guarantee.
# =============================================================================

#' Deterministic per-PC sign vector for a PCA embedding
#'
#' @param emb numeric matrix, cells x PCs (e.g. Embeddings(obj, "pca")).
#' @param ref optional reference embedding of identical shape to align against.
#'   If supplied, signs are chosen so each column points the same way as `ref`
#'   (this is the alignment used by the study's diagnostic scripts). If NULL, a
#'   self-contained convention is used so two independent runs converge without
#'   sharing a reference: each PC is flipped so its largest-magnitude entry is
#'   positive (the convention used by scikit-learn's `svd_flip`).
#' @return numeric vector of +1 / -1, length ncol(emb).
pca_sign_vector <- function(emb, ref = NULL) {
  if (!is.null(ref)) {
    stopifnot(identical(dim(emb), dim(ref)))
    sgn <- sign(colSums(ref * emb))
  } else {
    sgn <- apply(emb, 2, function(v) sign(v[which.max(abs(v))]))
  }
  sgn[sgn == 0] <- 1
  sgn
}

#' Canonicalise the sign of each principal component
#'
#' @inheritParams pca_sign_vector
#' @return `emb` with deterministic per-PC signs applied.
canonicalise_pca_signs <- function(emb, ref = NULL) {
  sweep(emb, 2, pca_sign_vector(emb, ref = ref), "*")
}

#' Run UMAP on a Seurat object after canonicalising PCA signs
#'
#' Drop-in replacement for `Seurat::RunUMAP(obj, dims = dims, ...)` that first
#' fixes the PCA sign convention so the layout is reproducible across BLAS
#' backends. Only the `dims` columns that feed UMAP are canonicalised; matching
#' feature loadings are flipped too so the stored reduction stays internally
#' consistent.
#'
#' @param obj Seurat object that already has a `pca` reduction.
#' @param dims integer vector of PCs to use (must match the pipeline, e.g. 1:30).
#' @param ref_pca optional reference PCA embedding (cells x PCs) to align to;
#'   defaults to the self-contained convention (see [pca_sign_vector()]).
#' @param seed integer passed to `RunUMAP(seed.use = )`.
#' @param reduction name of the reduction to canonicalise (default "pca").
#' @param ... further arguments forwarded to `Seurat::RunUMAP`.
#' @return `obj` with a reproducible `umap` reduction.
reproducible_umap <- function(obj, dims = 1:30, ref_pca = NULL, seed = 42L,
                              reduction = "pca", ...) {
  red <- obj[[reduction]]
  emb <- red@cell.embeddings
  sgn <- pca_sign_vector(emb[, dims, drop = FALSE], ref = ref_pca)
  emb[, dims] <- sweep(emb[, dims, drop = FALSE], 2, sgn, "*")
  red@cell.embeddings <- emb

  ld <- red@feature.loadings
  if (!is.null(ld) && length(ld) > 0 && all(dims <= ncol(ld))) {
    ld[, dims] <- sweep(ld[, dims, drop = FALSE], 2, sgn, "*")
    red@feature.loadings <- ld
  }

  obj[[reduction]] <- red
  Seurat::RunUMAP(obj, dims = dims, reduction = reduction, seed.use = seed, ...)
}
