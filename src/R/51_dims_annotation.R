#!/usr/bin/env Rscript
# =============================================================================
# 51_dims_annotation.R — dims levels against a reference cell-type annotation
# =============================================================================
# 45_dims_biology.R compares dims levels with each other because the four
# primary datasets have no reference annotation. The human lung dataset
# (lung65k; Travaglini et al. 2020) is distributed with the cell-type
# annotation of its authors, so here each dims level is compared with an
# external reference.
#
# Design: Docker NETLIB single-thread runs of lung65k, all 30 seeds, default
# Annoy back-end. Each stored object is reclustered at dims = 1:15, 1:20, 1:30,
# 1:40, 1:50 (k.param, resolution, algorithm and seed as in the pipeline) and
# the partition is compared with three levels of the authors' annotation:
#   free_annotation  57 cell types (the authors' own labels)
#   cell_type        46 Cell Ontology terms
#   compartment      4 compartments (immune, endothelial, epithelial, stromal)
#
# Reported per seed x dims level x annotation level:
#   ari              ARI between clusters and annotation
#   purity           fraction of cells whose label is the majority label of
#                    their cluster
#   types_recovered  number of labels that are the majority label of at least
#                    one cluster
#
# The annotation was produced by its authors with their own pipeline and is not
# a ground truth for this clustering; a resolution of 0.8 is not expected to
# return 57 clusters. The comparison shows whether one dims level agrees with
# the reference better than another.
#
# Parallelism: set SCELL_CORES (one task per seed).
#
# Outputs:
#   results/csv/dims_annotation.csv            per seed x dims x annotation
#   results/csv/dims_annotation_by_level.csv    per dims x annotation
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(yaml)
})

source(here::here("src/R/paths.R"))
source(here::here("src/R/utils/metrics.R"))

DATASET  <- "lung65k"
params   <- yaml::read_yaml(here::here("config", "experiment_params.yaml"))$pipeline
LEVELS   <- c("free_annotation", "cell_type", "compartment")
N_CORES  <- as.integer(Sys.getenv("SCELL_CORES", "1"))

rds_for <- function(s) {
  rid <- sprintf("%s__docker_netlib_t1_s%03d_v540", DATASET, s)
  run_rds(rid)
}

ann_file <- here::here("data", paste0(DATASET, "_filtered_mtx"), "annotation.tsv")
cat("=======================================================================\n")
cat("dims LEVELS AGAINST THE AUTHORS' ANNOTATION:", DATASET, "\n")
cat("=======================================================================\n")
if (!file.exists(ann_file) || !file.exists(rds_for(SEEDS[1]))) {
  cat("SKIP: annotation or runs of", DATASET, "not found\n")
  quit(save = "no")
}
ann <- fread(ann_file, sep = "\t", colClasses = "character")
cat("Annotated cells:", nrow(ann), "| labels per level:",
    paste(sprintf("%s = %d", LEVELS, sapply(LEVELS, function(l) uniqueN(ann[[l]]))),
          collapse = ", "), "\n\n")

process_seed <- function(s) {
  obj <- readRDS(rds_for(s))
  idx <- match(colnames(obj), ann$barcode)
  if (anyNA(idx)) stop("cells without annotation in seed ", s)
  rows <- list()
  for (dm in DIMS_READOUT_LEVELS) {
    o <- FindNeighbors(obj, dims = 1:dm, k.param = params$neighbors$k_param, verbose = FALSE)
    o <- FindClusters(o, resolution = params$clusters$resolution,
                      algorithm = params$clusters$algorithm,
                      random.seed = s, verbose = FALSE)
    cl <- as.character(o$seurat_clusters)
    for (lv in LEVELS) {
      lab <- ann[[lv]][idx]
      tab <- table(cl, lab)
      major <- colnames(tab)[apply(tab, 1, which.max)]
      rows[[length(rows) + 1]] <- data.table(
        dataset = DATASET, seed = s, dims = dm, level = lv,
        n_cells = length(cl), n_clusters = nrow(tab), n_labels = ncol(tab),
        ari = adjustedRandIndex(cl, lab),
        purity = sum(apply(tab, 1, max)) / sum(tab),
        types_recovered = uniqueN(major))
    }
  }
  message(sprintf("  seed %d done", s))
  rbindlist(rows)
}

res <- parallel::mclapply(SEEDS, process_seed, mc.cores = max(1, N_CORES),
                          mc.preschedule = FALSE)
stop_if_failed(res)
out <- rbindlist(res)
out[, level := factor(level, levels = LEVELS)]

summ <- out[, .(n_seeds = .N, n_labels = n_labels[1],
                n_clusters_range = paste(range(n_clusters), collapse = "-"),
                ari_mean = mean(ari), ari_min = min(ari), ari_max = max(ari),
                purity_mean = mean(purity), purity_min = min(purity),
                types_recovered_range = paste(range(types_recovered), collapse = "-")),
            keyby = .(level, dims)]
cat("\nPer annotation level x dims (30 seeds):\n")
print(summ, digits = 3)

# Is the difference between dims levels larger than the spread over seeds?
cat("\nPaired difference against dims = 1:", params$neighbors$dims,
    " (same seed), free_annotation:\n", sep = "")
w <- dcast(out[level == "free_annotation"], seed ~ dims, value.var = "ari")
ref <- as.character(params$neighbors$dims)
for (dm in setdiff(as.character(DIMS_READOUT_LEVELS), ref)) {
  d <- w[[dm]] - w[[ref]]
  cat(sprintf("  dims 1:%s minus 1:%s: mean %+.4f, range %+.4f to %+.4f, higher in %d/%d seeds\n",
              dm, ref, mean(d), min(d), max(d), sum(d > 0), length(d)))
}
cat(sprintf("  seed-to-seed SD of ARI at dims 1:%s: %.4f\n", ref, sd(w[[ref]])))

fwrite(out,  csv_path("dims_annotation.csv"))
fwrite(summ, csv_path("dims_annotation_by_level.csv"))
cat("\nSaved dims_annotation{,_by_level}.csv in", CSV_DIR, "\n")
cat("Done.\n")
