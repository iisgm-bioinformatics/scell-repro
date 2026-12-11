#!/usr/bin/env Rscript
# =============================================================================
# 57_large_dataset_k_louvain.R — two analyses of the full-grid datasets
# repeated on a dataset above 50k cells, from its stored runs
# =============================================================================
# Part K  (as 40_sensitivity_k.R) reclustering of the three BLAS runs of each
#         seed at k.param = 5, 10, 15, 20, 30, 50, with Annoy and with RANN,
#         and ARI of each BLAS pair.
# Part L  (as 43_louvain_dissociation.R) on the Docker NETLIB runs, with Annoy
#         and with RANN, all 435 seed pairs per arm:
#           louvain_only   graph of the seed-1 run, FindClusters seed 1..30
#           upstream_only  graph of each seed's PCA, FindClusters seed 1
#           both           graph of each seed's PCA, FindClusters with that seed
#         and identity of each seed's SNN graph to that of seed 1.
#
# The pipeline is not rerun. One task per seed loads each stored run once.
# Graphs are compared by checksum of their sparse representation, never as
# dense matrices.
#
# Usage: Rscript src/R/57_large_dataset_k_louvain.R [dataset] [seeds]
#   default dataset: pbmc68k; also lung65k. Output files of a non-default
#   dataset carry the suffix _<dataset>. Parallelism: SCELL_CORES.
#   seeds: comma-separated subset for a trial run (must include 1); its
#   output files carry the suffix _trial.
#
# Outputs (results/csv/):
#   large_dataset_k_ari.csv            per seed x BLAS pair x back-end x k
#                                      (columns of sensitivity_k_ari.csv, plus hvg_shared)
#   large_dataset_louvain_pairs.csv    per seed pair (columns of louvain_dissociation_pairs.csv)
#   large_dataset_louvain_summary.csv  per back-end x arm
#   large_dataset_louvain_graphs.csv   SNN identity to seed 1, per back-end x seed
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

source(here::here("src/R/paths.R"))
source(here::here("src/R/utils/recluster.R"))
source(here::here("src/R/utils/metrics.R"))

.arg    <- commandArgs(trailingOnly = TRUE)
ds      <- if (length(.arg) >= 1) .arg[1] else LARGE_DATASET
if (!ds %in% LARGE_DATASETS) stop("Unknown supplementary dataset: ", ds)
SUFFIX  <- if (ds == LARGE_DATASET) "" else paste0("_", ds)
seeds   <- LARGE_DATASET_SEEDS
REF_SEED <- 1
if (length(.arg) >= 2) {
  seeds  <- as.integer(strsplit(.arg[2], ",")[[1]])
  if (!REF_SEED %in% seeds) stop("A trial run must include seed ", REF_SEED)
  SUFFIX <- paste0(SUFFIX, "_trial")
}
N_CORES  <- as.integer(Sys.getenv("SCELL_CORES", "1"))
K_LEVELS <- c(5, 10, 15, 20, 30, 50)       # as in 40_sensitivity_k.R
BACKENDS <- c("annoy", "rann")
SEED_ARM <- "netlib"                       # as in 43_louvain_dissociation.R
blas_pairs <- list(c("mkl", "netlib"), c("mkl", "openblas"), c("netlib", "openblas"))

rds_for <- function(arm, s) run_rds(sprintf("%s__docker_%s_t1_s%03d_v540", ds, arm, s))
graph_md5 <- function(g) digest::digest(list(dim(g), g@i, g@p, g@x), algo = "md5")
labels_of <- function(obj, seed) {
  as.character(FindClusters(obj, resolution = PIPE_RES, algorithm = PIPE_ALG,
                            random.seed = seed, verbose = FALSE)$seurat_clusters)
}
build_graph <- function(obj, knn) {
  FindNeighbors(obj, dims = 1:PIPE_DIMS, k.param = PIPE_K_PARAM,
                nn.method = knn, verbose = FALSE)
}

cat("=======================================================================\n")
cat("k.param SENSITIVITY AND LOUVAIN / UPSTREAM DISSOCIATION:", ds, "\n")
cat("=======================================================================\n")
have <- sapply(BLAS_LIBS, function(a) sum(file.exists(sapply(seeds, function(s) rds_for(a, s)))))
cat("Runs found per BLAS (of", length(seeds), "seeds):\n")
print(data.table(blas = names(have), runs = unname(have)))
if (any(have < length(seeds))) stop("Stored runs missing for ", ds)

# --- Reference run (seed 1): graphs held fixed for the louvain_only arm ------
# Built once here; the per-seed tasks are forked and read them without copying.
obj_ref <- readRDS(rds_for(SEED_ARM, REF_SEED))
stored_snn_md5 <- graph_md5(obj_ref@graphs$RNA_snn)
ref_graph <- lapply(setNames(BACKENDS, BACKENDS), function(knn) build_graph(obj_ref, knn))
ref_md5   <- lapply(ref_graph, function(g) graph_md5(g@graphs$RNA_snn))
cat(sprintf("\nRebuilt Annoy SNN identical to the SNN stored by the pipeline (seed %d): %s\n",
            REF_SEED, identical(stored_snn_md5, ref_md5$annoy)))
rm(obj_ref); invisible(gc(verbose = FALSE))

process_seed <- function(s) {
  hvg <- list(); k_cl <- list()
  louv <- list(); graphs <- list()
  for (bl in BLAS_LIBS) {
    obj <- readRDS(rds_for(bl, s))
    hvg[[bl]] <- VariableFeatures(obj)
    # Part K
    for (knn in BACKENDS) for (k in K_LEVELS) {
      k_cl[[paste(bl, knn, k)]] <- as.character(
        recluster(obj, s, k = k, nn.method = knn)$seurat_clusters)
    }
    # Part L
    if (bl == SEED_ARM) for (knn in BACKENDS) {
      g <- build_graph(obj, knn)
      louv[[knn]] <- list(louvain_only  = labels_of(ref_graph[[knn]], s),
                          upstream_only = labels_of(g, REF_SEED),
                          both          = labels_of(g, s))
      graphs[[knn]] <- data.table(dataset = ds, knn = knn, seed = s,
        snn_identical_to_seed1 = identical(ref_md5[[knn]], graph_md5(g@graphs$RNA_snn)))
      rm(g)
    }
    rm(obj); gc(verbose = FALSE)
  }
  k_dt <- rbindlist(lapply(blas_pairs, function(bp) {
    rbindlist(lapply(BACKENDS, function(knn) rbindlist(lapply(K_LEVELS, function(k) {
      a <- k_cl[[paste(bp[1], knn, k)]]; b <- k_cl[[paste(bp[2], knn, k)]]
      data.table(dataset = ds, seed = s, ref_blas = bp[1], test_blas = bp[2],
                 backend = knn, k_param = k, ari = adjustedRandIndex(a, b),
                 n_cl_ref = length(unique(a)), n_cl_test = length(unique(b)),
                 hvg_shared = length(intersect(hvg[[bp[1]]], hvg[[bp[2]]])))
    }))))
  }))
  message(sprintf("  seed %d done", s))
  list(seed = s, k = k_dt, louv = louv, graphs = rbindlist(graphs))
}

res <- parallel::mclapply(seeds, process_seed, mc.cores = max(1, N_CORES),
                          mc.preschedule = FALSE)
stop_if_failed(res)
# A worker killed for lack of memory returns NULL, not an error.
if (any(sapply(res, is.null))) stop("Task(s) lost (NULL result): seeds ",
                                    paste(seeds[sapply(res, is.null)], collapse = ", "))
names(res) <- sapply(res, function(r) r$seed)

# --- Part K -------------------------------------------------------------------
k_dt <- rbindlist(lapply(res, `[[`, "k"))
setorder(k_dt, seed, ref_blas, test_blas, backend, k_param)
cat("\n--- Part K: ARI between BLAS libraries by k.param and back-end ---\n")
print(k_dt[, .(n = .N, ari1 = sum(ari == 1), mean_ari = mean(ari), min_ari = min(ari)),
           keyby = .(backend, k_param)], digits = 4)
cat("\n--- Part K: per BLAS pair ---\n")
print(k_dt[, .(n = .N, ari1 = sum(ari == 1), mean_ari = mean(ari), min_ari = min(ari),
               hvg_min_shared = min(hvg_shared)),
           keyby = .(ref_blas, test_blas, backend, k_param)], digits = 4)

# --- Part L -------------------------------------------------------------------
pairwise <- function(labels) {
  rbindlist(lapply(combn(names(labels), 2, simplify = FALSE), function(p) {
    data.table(seed_a = as.integer(p[1]), seed_b = as.integer(p[2]),
               ari = adjustedRandIndex(labels[[p[1]]], labels[[p[2]]]))
  }))
}
pairs_dt <- rbindlist(lapply(BACKENDS, function(knn) {
  rbindlist(lapply(c("louvain_only", "upstream_only", "both"), function(arm) {
    pw <- pairwise(lapply(res, function(r) r$louv[[knn]][[arm]]))
    pw[, `:=`(dataset = ds, knn = knn, arm = arm)]
    pw
  }))
}))
setcolorder(pairs_dt, c("dataset", "knn", "arm", "seed_a", "seed_b", "ari"))
summary_dt <- pairs_dt[, .(n_pairs = .N, mean_ari = mean(ari), median_ari = median(ari),
                           min_ari = min(ari), n_exact = sum(ari == 1)),
                       by = .(dataset, knn, arm)]
graphs_dt <- rbindlist(lapply(res, `[[`, "graphs"))
setorder(graphs_dt, knn, seed)
cat(sprintf("\n--- Part L: seed pairs, Docker %s runs ---\n", SEED_ARM))
print(summary_dt, digits = 4)
cat("\nSNN graph of each seed's PCA identical to the seed-1 graph:\n")
print(graphs_dt[seed != REF_SEED, .(identical = sum(snn_identical_to_seed1), n = .N),
                by = .(dataset, knn)])

fwrite(k_dt,       csv_path(sprintf("large_dataset_k_ari%s.csv", SUFFIX)))
fwrite(pairs_dt,   csv_path(sprintf("large_dataset_louvain_pairs%s.csv", SUFFIX)))
fwrite(summary_dt, csv_path(sprintf("large_dataset_louvain_summary%s.csv", SUFFIX)))
fwrite(graphs_dt,  csv_path(sprintf("large_dataset_louvain_graphs%s.csv", SUFFIX)))
cat(sprintf("\nSaved large_dataset_{k_ari,louvain_pairs,louvain_summary,louvain_graphs}%s.csv in %s\n",
            SUFFIX, CSV_DIR))
cat("Done.\n")
