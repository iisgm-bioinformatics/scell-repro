#!/usr/bin/env Rscript
# =============================================================================
# 55_large_dataset_dims.R — sensitivity to dims on a dataset above 50k cells
# =============================================================================
# 29_sensitivity_dims.R reclusters the stored runs of the four full-grid
# datasets with exact neighbour search (RANN) at dims = 10, 20, 30, 40, 50 and
# compares the labels between settings of the BLAS, instruction-set and kernel
# factors. This script does the same on one of the two larger datasets
# (LARGE_DATASETS in paths.R), with the same pairs:
#
#   BLAS       MKL-NETLIB, MKL-OpenBLAS, NETLIB-OpenBLAS
#   ISA        MKL SSE4.2 and AVX2 against default MKL (AVX-512 on the CPU of
#              the study; forced AVX-512 runs the same code path)
#   Coretype   OpenBLAS Prescott, Nehalem, Haswell, Zen against the
#              auto-selected kernel
#
# It uses the stored runs (50 components); the pipeline is not rerun. Each run
# is reclustered once per dims level and the labels are reused in every pair
# it belongs to. For each pair the script also records whether the two runs
# selected the same variable features, because on pbmc68k some settings do not
# (53_large_dataset_factors.R) and their labels then differ at any dims.
#
# Usage: Rscript src/R/55_large_dataset_dims.R [dataset]
#   default dataset: pbmc68k; also lung65k. Output files of a non-default
#   dataset carry the suffix _<dataset>. Parallelism: SCELL_CORES (one task
#   per seed, about 6 GB of memory each).
#
# Outputs:
#   results/csv/large_dataset_dims.csv           per seed x pair x dims
#   results/csv/large_dataset_dims_by_pair.csv   per pair x dims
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
N_CORES <- as.integer(Sys.getenv("SCELL_CORES", "1"))

dims_levels <- c(10, 20, 30, 40, 50)

# Settings are written as in the run identifiers: docker_<setting>_t1.
pairs <- rbindlist(list(
  data.table(factor = "BLAS", ref = c("mkl", "mkl", "netlib"),
             test = c("netlib", "openblas", "openblas")),
  data.table(factor = "ISA", ref = "mkl", test = c("mkl-sse4_2", "mkl-avx2")),
  data.table(factor = "Coretype", ref = "openblas",
             test = sprintf("openblas_%s", c("prescott", "nehalem", "haswell", "zen")))))
arms <- unique(c(pairs$ref, pairs$test))

rds_for <- function(arm, s) run_rds(sprintf("%s__docker_%s_t1_s%03d_v540", ds, arm, s))

cat("=======================================================================\n")
cat("SENSITIVITY TO DIMS ON A LARGER DATASET:", ds, "\n")
cat("=======================================================================\n")
have <- sapply(arms, function(a) sum(file.exists(sapply(seeds, function(s) rds_for(a, s)))))
cat("Runs found per setting (of", length(seeds), "seeds):\n")
print(data.table(setting = names(have), runs = unname(have)))
if (all(have == 0)) {
  cat("SKIP: no runs of", ds, "\n")
  quit(save = "no")
}

process_seed <- function(s) {
  run <- list()
  for (arm in arms) {
    p <- rds_for(arm, s)
    if (!file.exists(p)) next
    obj <- readRDS(p)
    cl  <- lapply(dims_levels, function(nd)
      as.character(recluster(obj, s, dims = nd)$seurat_clusters))
    names(cl) <- dims_levels
    run[[arm]] <- list(cl = cl, hvg = VariableFeatures(obj))
    rm(obj); gc(verbose = FALSE)
  }
  rows <- list()
  for (i in seq_len(nrow(pairs))) {
    a <- run[[pairs$ref[i]]]; b <- run[[pairs$test[i]]]
    if (is.null(a) || is.null(b)) next
    for (nd in as.character(dims_levels)) {
      rows[[length(rows) + 1]] <- data.table(
        dataset = ds, seed = s, factor = pairs$factor[i],
        ref = pairs$ref[i], test = pairs$test[i], dims = as.integer(nd),
        ari = adjustedRandIndex(a$cl[[nd]], b$cl[[nd]]),
        n_cl_ref = length(unique(a$cl[[nd]])), n_cl_test = length(unique(b$cl[[nd]])),
        hvg_shared = length(intersect(a$hvg, b$hvg)))
    }
  }
  message(sprintf("  seed %d done", s))
  rbindlist(rows)
}

res <- parallel::mclapply(seeds, process_seed, mc.cores = max(1, N_CORES),
                          mc.preschedule = FALSE)
stop_if_failed(res)
out <- rbindlist(res)
out[, factor := factor(factor, levels = unique(pairs$factor))]
setorder(out, factor, ref, test, seed, dims)

by_pair <- out[, .(n = .N, ari1 = sum(ari == 1), mean_ari = mean(ari), min_ari = min(ari),
                   hvg_min_shared = min(hvg_shared)),
               keyby = .(dataset, factor, ref, test, dims)]
cat("\n--- Per pair and dims level (n seeds compared) ---\n")
print(by_pair, digits = 4, nrows = 200)

out[, same_features := hvg_shared == max(hvg_shared)]
cat("\n--- Per dims level, pairs that selected the same variable features ---\n")
print(out[same_features == TRUE, .(comparisons = .N, ari1 = sum(ari == 1),
          mean_ari = mean(ari), min_ari = min(ari)), keyby = dims], digits = 4)
if (any(!out$same_features)) {
  cat("\n--- Per dims level, pairs whose variable features differ ---\n")
  print(out[same_features == FALSE, .(comparisons = .N, ari1 = sum(ari == 1),
            mean_ari = mean(ari), min_ari = min(ari)), keyby = dims], digits = 4)
}
out[, same_features := NULL]

fwrite(out,     csv_path(sprintf("large_dataset_dims%s.csv", SUFFIX)))
fwrite(by_pair, csv_path(sprintf("large_dataset_dims_by_pair%s.csv", SUFFIX)))
cat(sprintf("\nSaved large_dataset_dims{,_by_pair}%s.csv in %s\n", SUFFIX, CSV_DIR))
cat("Done.\n")
