#!/usr/bin/env Rscript
# =============================================================================
# 43_louvain_dissociation.R — Separate Louvain stochasticity from upstream
#                             (PCA-seed / graph-construction) variability
# =============================================================================
# Purpose: in the pipeline a single integer seeds RunPCA (irlba start vector)
# and FindClusters (Louvain) at the same time, so the seed-control grid cannot
# by itself say which of the two produces the seed-to-seed ARI spread. This
# script varies them one at a time on the stored seed-control runs.
#
# Arms (per dataset, 30 seeds, all C(30,2) = 435 pairs each):
#   louvain_only   — the SNN graph is held fixed (the graph of the seed-1 run)
#                    and only FindClusters random.seed varies (1..30).
#   upstream_only  — the graph is rebuilt from each seed's stored PCA
#                    (PCA seed varies 1..30) and FindClusters random.seed is
#                    held fixed at 1.
#   both           — graph rebuilt from each seed's PCA and clustered with that
#                    same seed (the pipeline's own behaviour; reference arm).
# Each arm is run with the default approximate back-end (Annoy) and with the
# exact one (RANN). For the rebuilt graphs the SNN graph is also compared
# byte-for-byte against the seed-1 graph.
#
# Runs used: Docker NETLIB, single thread (the seed-control grid of
# 12_compare_seeds_annoy.R).
#
# Outputs:
#   results/csv/louvain_dissociation_pairs.csv    — one row per pair
#   results/csv/louvain_dissociation_summary.csv  — per dataset x knn x arm
#   results/csv/louvain_dissociation_graphs.csv   — SNN identity vs seed 1
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

source(here::here("src/R/paths.R"))
source(here::here("src/R/utils/metrics.R"))

datasets <- DATASETS
seeds    <- SEEDS
REF_SEED <- 1

DIMS    <- PIPE_DIMS
K_PARAM <- PIPE_K_PARAM
RES     <- PIPE_RES
ALG     <- PIPE_ALG
KNN_METHODS <- c("annoy", "rann")

run_id  <- function(ds, seed) sprintf("%s__docker_netlib_t1_s%03d_v540", ds, seed)

build_graph <- function(obj, knn) {
  FindNeighbors(obj, dims = 1:DIMS, k.param = K_PARAM,
                nn.method = knn, verbose = FALSE)
}
cluster <- function(obj, seed) {
  obj <- FindClusters(obj, resolution = RES, algorithm = ALG,
                      random.seed = seed, verbose = FALSE)
  as.character(obj$seurat_clusters)
}

pairwise <- function(labels) {
  ids <- names(labels)
  pr  <- combn(ids, 2, simplify = FALSE)
  rbindlist(lapply(pr, function(p) {
    data.table(seed_a = as.integer(p[1]), seed_b = as.integer(p[2]),
               ari = adjustedRandIndex(labels[[p[1]]], labels[[p[2]]]))
  }))
}

cat("=======================================================================\n")
cat("LOUVAIN vs UPSTREAM DISSOCIATION\n")
cat("=======================================================================\n")
cat("Runs: Docker NETLIB t1 | dims=1:", DIMS, " k=", K_PARAM, " res=", RES,
    " | seeds ", min(seeds), "-", max(seeds), "\n\n", sep = "")

pairs_all  <- list()
graphs_all <- list()

for (ds in datasets) {
  cat("===", toupper(ds), "===\n")

  labels <- list()   # labels[[knn]][[arm]][[seed]]
  for (knn in KNN_METHODS) {
    labels[[knn]] <- list(louvain_only = list(), upstream_only = list(), both = list())
  }

  # --- Reference run (seed 1): graph held fixed for the louvain_only arm ---
  obj_ref  <- readRDS(run_rds(run_id(ds, REF_SEED)))
  snn_ref  <- list()
  for (knn in KNN_METHODS) {
    g <- build_graph(obj_ref, knn)
    snn_ref[[knn]] <- g@graphs$RNA_snn
    for (s in seeds) {
      labels[[knn]]$louvain_only[[as.character(s)]] <- cluster(g, s)
    }
    rm(g)
  }
  # Sanity: the rebuilt Annoy graph must equal the graph stored by the pipeline
  stored_ok <- identical(as.matrix(obj_ref@graphs$RNA_snn), as.matrix(snn_ref$annoy))
  cat(sprintf("  rebuilt Annoy SNN identical to stored pipeline SNN (seed %d): %s\n",
              REF_SEED, stored_ok))
  rm(obj_ref); gc(verbose = FALSE)

  # --- Per-seed runs: graph rebuilt from each seed's PCA ---
  for (s in seeds) {
    p <- run_rds(run_id(ds, s))
    if (!file.exists(p)) { cat("  MISSING:", run_id(ds, s), "\n"); next }
    obj_s <- readRDS(p)
    for (knn in KNN_METHODS) {
      g <- build_graph(obj_s, knn)
      labels[[knn]]$upstream_only[[as.character(s)]] <- cluster(g, REF_SEED)
      labels[[knn]]$both[[as.character(s)]]          <- cluster(g, s)
      graphs_all[[length(graphs_all) + 1]] <- data.table(
        dataset = ds, knn = knn, seed = s,
        snn_identical_to_seed1 = identical(as.matrix(snn_ref[[knn]]),
                                           as.matrix(g@graphs$RNA_snn)))
      rm(g)
    }
    rm(obj_s); gc(verbose = FALSE)
  }

  for (knn in KNN_METHODS) for (arm in names(labels[[knn]])) {
    pw <- pairwise(labels[[knn]][[arm]])
    pw[, `:=`(dataset = ds, knn = knn, arm = arm)]
    pairs_all[[length(pairs_all) + 1]] <- pw
    cat(sprintf("  %-5s %-13s  pairs=%d  ARI mean=%.4f  min=%.4f  exact(ARI=1)=%d\n",
                knn, arm, nrow(pw), mean(pw$ari), min(pw$ari), sum(pw$ari == 1)))
  }
  cat("\n")
}

pairs  <- rbindlist(pairs_all)
graphs <- rbindlist(graphs_all)
setcolorder(pairs, c("dataset", "knn", "arm", "seed_a", "seed_b", "ari"))

summary_dt <- pairs[, .(n_pairs   = .N,
                        mean_ari  = mean(ari),
                        median_ari = median(ari),
                        min_ari   = min(ari),
                        n_exact   = sum(ari == 1)),
                    by = .(dataset, knn, arm)]

cat("=======================================================================\n")
cat("GLOBAL SUMMARY (pooled over datasets)\n")
cat("=======================================================================\n")
pooled <- pairs[, .(n_pairs = .N, mean_ari = mean(ari), min_ari = min(ari),
                    n_exact = sum(ari == 1)), by = .(knn, arm)]
print(pooled)

cat("\nSNN graph rebuilt from each seed's PCA, identical to the seed-1 graph:\n")
print(graphs[seed != REF_SEED, .(identical = sum(snn_identical_to_seed1), n = .N),
             by = .(dataset, knn)])

fwrite(pairs,      csv_path("louvain_dissociation_pairs.csv"))
fwrite(summary_dt, csv_path("louvain_dissociation_summary.csv"))
fwrite(graphs,     csv_path("louvain_dissociation_graphs.csv"))
cat("\nSaved: louvain_dissociation_{pairs,summary,graphs}.csv in", CSV_DIR, "\n")
cat("Done.\n")
