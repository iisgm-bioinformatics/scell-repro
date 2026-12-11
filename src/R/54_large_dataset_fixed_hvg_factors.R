#!/usr/bin/env Rscript
# =============================================================================
# 54_large_dataset_fixed_hvg_factors.R — larger dataset, instruction-set,
# kernel and MKL-threading settings with the variable-feature set held fixed
# =============================================================================
# 53_large_dataset_factors.R compares the settings of the five factors on a
# larger dataset, each with the variable features it selects itself. This
# script reads the runs in which a setting was given the features of its
# reference arm (workflows/run_large_dataset_fixed_hvg_factors.sh) and compares
# them with the stored run of that reference arm:
#
#   MKL SSE4.2                                   against MKL AVX-512
#   OpenBLAS Prescott, Nehalem, Haswell, Zen     against auto-selected OpenBLAS
#   MKL with 2 and 4 threads                     against single-thread MKL
#
# Both sides of a comparison use the default (Annoy) neighbour search, as the
# stored runs do.
#
# With SCELL_THREAD_MODE=default the script compares instead the runs of MKL
# with the thread count left to the library (label mkl_tdefault) against
# single-thread MKL, and writes files of its own
# (large_dataset_fixed_hvg_default_threads{,_by_pair}.csv).
#
# Usage: Rscript src/R/54_large_dataset_fixed_hvg_factors.R [dataset]
#   default dataset: pbmc68k. Parallelism: SCELL_CORES (one task per seed).
#
# Per seed and setting: ARI, identity of the shared-nearest-neighbour graph,
# sign-aligned PCA drift (PC 1-30, PC 31-50), and the number of features the
# setting shares with its reference when it selects its own.
#
# Outputs:
#   results/csv/large_dataset_fixed_hvg_factors.csv           per seed x setting
#   results/csv/large_dataset_fixed_hvg_factors_by_pair.csv   per setting
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

source(here::here("src/R/paths.R"))
source(here::here("src/R/utils/metrics.R"))

.arg    <- commandArgs(trailingOnly = TRUE)
ds      <- if (length(.arg) >= 1) .arg[1] else LARGE_DATASET
if (!ds %in% LARGE_DATASETS) stop("Unknown supplementary dataset: ", ds)
SUFFIX  <- if (ds == LARGE_DATASET) "" else paste0("_", ds)
seeds   <- LARGE_DATASET_SEEDS
N_CORES <- as.integer(Sys.getenv("SCELL_CORES", "1"))

pairs <- rbindlist(list(
  data.table(factor = "ISA", ref = "docker_mkl-avx512_t1", test = "mkl-sse4_2"),
  data.table(factor = "Coretype", ref = "docker_openblas_t1",
             test = sprintf("openblas_%s", c("prescott", "nehalem", "haswell", "zen"))),
  data.table(factor = "Threading (MKL)", ref = "docker_mkl_t1",
             test = c("mkl_t2", "mkl_t4"))))
DEFAULT_MODE <- Sys.getenv("SCELL_THREAD_MODE") == "default"
OUT_STEM <- if (DEFAULT_MODE) "large_dataset_fixed_hvg_default_threads" else "large_dataset_fixed_hvg_factors"
if (DEFAULT_MODE)
  pairs <- data.table(factor = "Threading (MKL)", ref = "docker_mkl_t1", test = "mkl_tdefault")

fx_dir <- file.path(RESULTS_DIR, "large_dataset_fixed_hvg_factors")
fx_for  <- function(test, s) file.path(fx_dir, sprintf("%s__%s_s%03d.rds", ds, test, s))
ref_for <- function(arm, s) run_rds(sprintf("%s__%s_s%03d_v540", ds, arm, s))

cat("=======================================================================\n")
cat("FIXED VARIABLE FEATURES, INSTRUCTION-SET AND KERNEL FACTORS:", ds, "\n")
cat("=======================================================================\n")
have <- sapply(pairs$test, function(t) sum(file.exists(sapply(seeds, function(s) fx_for(t, s)))))
cat("Fixed-feature runs found per setting (of", length(seeds), "seeds):\n")
print(data.table(setting = names(have), runs = unname(have)))
if (all(have == 0)) {
  cat("SKIP: no fixed-feature runs of", ds, "\n")
  quit(save = "no")
}

process_seed <- function(s) {
  rows <- list()
  for (arm in unique(pairs$ref)) {
    p <- ref_for(arm, s)
    if (!file.exists(p)) next
    ref <- readRDS(p)
    ref_cl  <- setNames(as.character(ref$seurat_clusters), colnames(ref))
    ref_emb <- Embeddings(ref, "pca")[, 1:50, drop = FALSE]
    ref_snn <- ref@graphs$RNA_snn
    rm(ref); gc(verbose = FALSE)
    for (i in which(pairs$ref == arm)) {
      f <- fx_for(pairs$test[i], s)
      if (!file.exists(f)) next
      r <- readRDS(f)
      stopifnot(identical(r$ref_arm, arm))
      d <- per_pc_drift(ref_emb, r$embeddings[rownames(ref_emb), 1:50, drop = FALSE])
      rows[[length(rows) + 1]] <- data.table(
        dataset = ds, factor = pairs$factor[i], ref = arm, test = pairs$test[i], seed = s,
        n_shared_hvg_own = r$n_shared_hvg,
        ari = adjustedRandIndex(ref_cl, r$clusters[names(ref_cl)]),
        snn_identical = identical(ref_snn, r$snn),
        max_abs_pc1_30 = max(d[1:30]), max_abs_pc31_50 = max(d[31:50]))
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

by_pair <- out[, .(n = .N, own_features_shared = min(n_shared_hvg_own),
                   ari1 = sum(ari == 1), mean_ari = mean(ari), min_ari = min(ari),
                   snn_identical = sum(snn_identical),
                   max_abs_pc1_30 = max(max_abs_pc1_30),
                   max_abs_pc31_50 = max(max_abs_pc31_50)),
               keyby = .(dataset, factor, ref, test)]
cat("\n--- Per setting, features of the reference arm imposed (n seeds compared) ---\n")
print(by_pair, digits = 4)
cat(sprintf("\nAll settings: ARI = 1 in %d/%d comparisons | SNN graph identical in %d/%d\n",
            sum(out$ari == 1), nrow(out), sum(out$snn_identical), nrow(out)))

fwrite(out,     csv_path(sprintf("%s%s.csv", OUT_STEM, SUFFIX)))
fwrite(by_pair, csv_path(sprintf("%s_by_pair%s.csv", OUT_STEM, SUFFIX)))
cat(sprintf("\nSaved %s{,_by_pair}%s.csv in %s\n", OUT_STEM, SUFFIX, CSV_DIR))
cat("Done.\n")
