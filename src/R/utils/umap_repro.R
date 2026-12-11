# =============================================================================
# umap_repro.R — Reproducible UMAP across BLAS / ISA / coretype backends
# =============================================================================
# A Seurat UMAP layout is not always bit-identical across BLAS backends, even
# when the clustering is (ARI = 1.000). Two things differ in the PCA embedding
# that RunUMAP consumes:
#   1. Sign freedom: each principal component is defined only up to a sign, and
#      different backends may return +v or -v. RunUMAP uses the *signed*
#      embedding, so a flipped PC can change the layout.
#   2. Numerical drift: ~1e-11 differences in the embedding from non-associative
#      floating-point reduction order.
#
# Aligning the per-PC signs before RunUMAP removes source (1). What the study
# measured (three BLAS pairs per dataset, seed 1, alignment to a reference
# embedding): the three pairs of mouse_brain, which differed by up to ~16 units,
# became bit-identical; the two OpenBLAS pairs of pbmc10k and the three pairs of
# the 68k PBMC dataset still differed after alignment. Source (2) is not
# removed: a ~1e-11 difference can still change a nearest neighbour, so
# bit-identity is not guaranteed for every dataset and seed.
#
# A fixed seed.use is required. With it, the layout did not depend on the
# number of threads available to uwot in the study's test (1, 2 and 4 threads).
# The self-contained convention (no reference) was not tested separately.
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
