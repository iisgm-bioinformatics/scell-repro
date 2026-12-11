# =============================================================================
# recluster.R — Neighbour graph and clustering recomputed on a stored PCA
# =============================================================================
# Requires Seurat to be attached and src/R/paths.R to be sourced (PIPE_*).
# Defaults are the parameters of the pipeline; arguments exist for the
# analyses that vary one of them on purpose (dims, k.param, KNN back-end).

#' Recluster a stored Seurat object
#'
#' @param obj Seurat object with a "pca" reduction
#' @param seed Value of random.seed for FindClusters
#' @param dims Number of leading components used for the neighbour graph
#' @param k k.param of FindNeighbors
#' @param nn.method "rann" (exact) or "annoy" (Seurat default)
#' @return The object with graphs and seurat_clusters recomputed
recluster <- function(obj, seed, dims = PIPE_DIMS, k = PIPE_K_PARAM,
                      nn.method = "rann") {
  obj <- FindNeighbors(obj, dims = 1:dims, k.param = k,
                       nn.method = nn.method, verbose = FALSE)
  FindClusters(obj, resolution = PIPE_RES, algorithm = PIPE_ALG,
               random.seed = seed, verbose = FALSE)
}

#' Cluster the leading components of an embedding matrix (exact KNN)
#'
#' @param emb Cell x component matrix
#' @return Character vector of cluster labels
cluster_embedding <- function(emb, dims, seed) {
  g  <- FindNeighbors(emb[, 1:dims, drop = FALSE], k.param = PIPE_K_PARAM,
                      nn.method = "rann", verbose = FALSE)
  cl <- FindClusters(g$snn, resolution = PIPE_RES, algorithm = PIPE_ALG,
                     random.seed = seed, verbose = FALSE)
  as.character(cl[[1]])
}
