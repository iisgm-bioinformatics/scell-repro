#!/usr/bin/env Rscript
# =============================================================================
# 46_config_and_threads.R — Configuration inventory, run accounting and
#                           confirmation that requested thread counts took effect
# =============================================================================
# Everything here is read from what the runs recorded about themselves
# (results/run_metadata/*.json) and from the comparison CSVs; nothing is typed
# in by hand except the mapping from a run-ID suffix to the experimental factor
# and its dispatch setting (which is how the launchers in workflows/ name runs).
#
# Part 1  One row per executed configuration: environment, BLAS/LAPACK library
#         recorded by R, R and Seurat versions, instruction-set / kernel
#         setting, threads, number of unique pipeline executions.
# Part 2  Per experimental factor: unique executions, executions reused from
#         another grid, reference configuration, and the number of pairwise
#         comparisons per KNN back-end (counted from the comparison CSVs).
# Part 3  Threading: CPU time / wall time of RunPCA by requested thread count.
#         A ratio above 1 and a falling wall time show that the BLAS actually
#         ran multi-threaded; the non-zero PCA drift between thread counts
#         (threading_pca_drift_by_range.csv) is the numerical counterpart.
#
# Part 4  The same inventory for the two larger datasets (LARGE_DATASETS), one
#         row per dataset and configuration, with the run times of RunPCA and
#         of the whole pipeline and the CPU/wall ratio of RunPCA. Written to
#         a file of its own, so that the files of Parts 1-3 describe the full
#         grid only. Skipped if no run of a larger dataset is present.
#
# Outputs:
#   results/csv/config_inventory.csv
#   results/csv/run_accounting.csv
#   results/csv/threading_effective.csv
#   results/csv/config_inventory_large.csv
# =============================================================================

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
})

source(here::here("src/R/paths.R"))

meta_dir <- file.path(RESULTS_DIR, "run_metadata")

# --- Run-ID suffix -> factor / setting (naming used by workflows/run_*.sh) ---
CONFIGS <- rbindlist(list(
  data.table(config = "docker_netlib_t1",   factor = "BLAS",      setting = "NETLIB (reference BLAS/LAPACK)"),
  data.table(config = "docker_openblas_t1", factor = "BLAS",      setting = "OpenBLAS, kernel auto-selected (SKYLAKEX)"),
  data.table(config = "docker_mkl_t1",      factor = "BLAS",      setting = "MKL, instruction set auto-selected"),
  data.table(config = "docker_mkl-sse4_2_t1", factor = "ISA",     setting = "MKL_ENABLE_INSTRUCTIONS=SSE4_2"),
  data.table(config = "docker_mkl-avx2_t1",   factor = "ISA",     setting = "MKL_ENABLE_INSTRUCTIONS=AVX2"),
  data.table(config = "docker_mkl-avx512_t1", factor = "ISA",     setting = "MKL_ENABLE_INSTRUCTIONS=AVX512"),
  data.table(config = "docker_openblas_prescott_t1", factor = "Coretype", setting = "OPENBLAS_CORETYPE=PRESCOTT"),
  data.table(config = "docker_openblas_nehalem_t1",  factor = "Coretype", setting = "OPENBLAS_CORETYPE=NEHALEM"),
  data.table(config = "docker_openblas_haswell_t1",  factor = "Coretype", setting = "OPENBLAS_CORETYPE=HASWELL"),
  data.table(config = "docker_openblas_zen_t1",      factor = "Coretype", setting = "OPENBLAS_CORETYPE=ZEN"),
  data.table(config = "docker_openblas_t2", factor = "Threading", setting = "OpenBLAS, 2 threads"),
  data.table(config = "docker_openblas_t4", factor = "Threading", setting = "OpenBLAS, 4 threads"),
  data.table(config = "host_netlib_t1",     factor = "Host vs Docker", setting = "Host R, FlexiBLAS NETLIB"),
  data.table(config = "host_openblas_t1",   factor = "Host vs Docker", setting = "Host R, FlexiBLAS OPENBLAS-OPENMP")
))

# --- Per-factor design: reference configuration(s), reused runs, CSVs --------
FACTORS <- list(
  BLAS = list(reference = "all three pairs: NETLIB-OpenBLAS, NETLIB-MKL, OpenBLAS-MKL",
              reused = character(0),
              csv = c(annoy = "blas_annoy_results.csv", rann = "blas_exact_results.csv")),
  ISA = list(reference = "MKL AVX512, native (vs SSE4_2 and vs AVX2)",
             reused = character(0),
             csv = c(annoy = "isa_annoy_results.csv", rann = "isa_rann_results.csv")),
  Coretype = list(reference = "OpenBLAS auto-selected kernel (docker_openblas_t1)",
                  reused = "docker_openblas_t1",
                  csv = c(annoy = "coretype_annoy.csv", rann = "coretype_rann.csv")),
  Threading = list(reference = "OpenBLAS 1 thread (docker_openblas_t1)",
                   reused = "docker_openblas_t1",
                   csv = c(annoy = "threading_annoy_results.csv", rann = "threading_exact_results.csv")),
  `Host vs Docker` = list(reference = "matching container (docker_netlib_t1, docker_openblas_t1)",
                          reused = c("docker_netlib_t1", "docker_openblas_t1"),
                          csv = c(annoy = "host_vs_docker_annoy.csv", rann = "host_vs_docker_rann.csv"))
)

# --- Read every per-run metadata JSON ---------------------------------------
files <- list.files(meta_dir, pattern = "_v540\\.json$", full.names = TRUE)
meta <- rbindlist(lapply(files, function(f) {
  d  <- fromJSON(f)
  id <- sub("\\.json$", "", basename(f))
  tm <- as.data.table(d$extra$timings)
  pca <- tm[step == "RunPCA"]
  tot <- tm[step == "TotalPipeline"]
  data.table(
    run_id  = id,
    dataset = d$dataset_id,
    config  = sub("_s\\d{3}_v540$", "", sub("^.*?__", "", id, perl = TRUE)),
    seed    = d$seed,
    threads = d$threads,
    blas_library   = d$blas_library,
    lapack_library = d$lapack_library,
    r_version      = d$r_version,
    seurat_version = d$seurat_version,
    platform       = d$platform,
    pca_user_s = pca$user_s, pca_wall_s = pca$wall_s,
    total_wall_s = if (nrow(tot)) tot$wall_s[1] else NA_real_)
}))
meta_large <- meta[dataset %in% LARGE_DATASETS & config %in% CONFIGS$config]
meta <- meta[dataset %in% DATASETS & config %in% CONFIGS$config]
meta[, total_wall_s := NULL]

cat("=======================================================================\n")
cat("CONFIGURATION INVENTORY AND RUN ACCOUNTING\n")
cat("=======================================================================\n")
cat("Metadata files read (main grid):", nrow(meta), "\n\n")

# --- Part 1: configuration inventory ----------------------------------------
inv <- meta[, .(n_runs = .N,
                n_datasets = uniqueN(dataset),
                n_seeds = uniqueN(seed),
                threads = paste(unique(threads), collapse = "/"),
                blas_library   = paste(unique(basename(blas_library)), collapse = "; "),
                lapack_library = paste(unique(basename(lapack_library)), collapse = "; "),
                r_version      = paste(unique(r_version), collapse = "; "),
                seurat_version = paste(unique(seurat_version), collapse = "; "),
                platform       = paste(unique(platform), collapse = "; ")),
            by = config]
inv <- merge(CONFIGS, inv, by = "config", sort = FALSE)
inv[, environment := fifelse(grepl("^host", config), "host", "Docker")]
cat("--- Part 1: one row per executed configuration ---\n")
print(inv[, .(factor, config, setting, environment, threads, n_runs, blas_library,
              r_version, seurat_version)])
cat(sprintf("\nUnique pipeline executions in the main grid: %d\n", sum(inv$n_runs)))

# --- Part 2: run accounting per factor --------------------------------------
acc <- rbindlist(lapply(names(FACTORS), function(fn) {
  fd   <- FACTORS[[fn]]
  own  <- inv[factor == fn]
  n_cmp <- sapply(fd$csv, function(f) nrow(fread(csv_path(f))))
  data.table(
    factor            = fn,
    configurations    = paste(own$config, collapse = ", "),
    unique_executions = sum(own$n_runs),
    reused_runs       = if (length(fd$reused)) sum(inv[config %in% fd$reused]$n_runs) else 0L,
    reused_from       = paste(fd$reused, collapse = ", "),
    reference         = fd$reference,
    comparisons_annoy = n_cmp[["annoy"]],
    comparisons_rann  = n_cmp[["rann"]],
    comparisons_total = sum(n_cmp))
}))
cat("\n--- Part 2: unique executions, reused runs and comparisons per factor ---\n")
print(acc[, .(factor, unique_executions, reused_runs, reused_from,
              comparisons_annoy, comparisons_rann, comparisons_total)])
cat(sprintf("\nTotals: unique executions = %d | environmental comparisons = %d\n",
            sum(acc$unique_executions), sum(acc$comparisons_total)))

n_seed_runs  <- inv[config == "docker_netlib_t1"]$n_runs
n_seed_pairs <- uniqueN(meta$dataset) * choose(uniqueN(meta$seed), 2)
cat(sprintf("Seed-control grid: %d runs, all reused from the BLAS grid (docker_netlib_t1); C(%d,2) x %d datasets = %d pairs\n",
            n_seed_runs, uniqueN(meta$seed), uniqueN(meta$dataset), n_seed_pairs))
acc <- rbind(acc, data.table(
  factor = "Seed control", configurations = "docker_netlib_t1",
  unique_executions = 0L, reused_runs = n_seed_runs, reused_from = "docker_netlib_t1",
  reference = "all seed pairs within dataset",
  comparisons_annoy = n_seed_pairs, comparisons_rann = NA_integer_,
  comparisons_total = n_seed_pairs))

# --- Part 3: were the requested thread counts effective? --------------------
thr <- meta[config %in% c("docker_openblas_t1", "docker_openblas_t2", "docker_openblas_t4"),
            .(n_runs = .N,
              pca_wall_s_median     = median(pca_wall_s),
              pca_user_s_median     = median(pca_user_s),
              cpu_wall_ratio_median = median(pca_user_s / pca_wall_s),
              cpu_wall_ratio_min    = min(pca_user_s / pca_wall_s),
              cpu_wall_ratio_max    = max(pca_user_s / pca_wall_s)),
            keyby = .(dataset, threads)]
thr[, speedup_vs_t1 := pca_wall_s_median[threads == 1] / pca_wall_s_median, by = dataset]
cat("\n--- Part 3: RunPCA CPU/wall ratio by requested thread count (OpenBLAS container) ---\n")
print(thr, digits = 3)
pooled_thr <- meta[config %in% c("docker_openblas_t1", "docker_openblas_t2", "docker_openblas_t4"),
                   .(n_runs = .N, cpu_wall_ratio_median = median(pca_user_s / pca_wall_s),
                     cpu_wall_ratio_min = min(pca_user_s / pca_wall_s),
                     runs_ratio_above_1.2 = sum(pca_user_s / pca_wall_s > 1.2)),
                   keyby = threads]
cat("\nPooled over datasets:\n"); print(pooled_thr, digits = 3)

drift <- fread(csv_path("threading_pca_drift_by_range.csv"))
cat("\nPCA drift between thread counts (sign-aligned max|delta|, t1 vs tN):\n")
print(drift[, .(n = .N, n_nonzero = sum(max_abs > 0), median = median(max_abs), max = max(max_abs)),
            keyby = .(threads, pc_range)], digits = 3)

fwrite(inv, csv_path("config_inventory.csv"))
fwrite(acc, csv_path("run_accounting.csv"))
fwrite(thr, csv_path("threading_effective.csv"))
cat("\nSaved config_inventory.csv, run_accounting.csv, threading_effective.csv in", CSV_DIR, "\n")

# --- Part 4: the two larger datasets ----------------------------------------
if (nrow(meta_large) > 0) {
  invl <- meta_large[, .(n_runs = .N,
                         n_seeds = uniqueN(seed),
                         threads = paste(unique(threads), collapse = "/"),
                         blas_library   = paste(unique(basename(blas_library)), collapse = "; "),
                         lapack_library = paste(unique(basename(lapack_library)), collapse = "; "),
                         r_version      = paste(unique(r_version), collapse = "; "),
                         seurat_version = paste(unique(seurat_version), collapse = "; "),
                         platform       = paste(unique(platform), collapse = "; "),
                         pca_wall_s_median     = median(pca_wall_s),
                         cpu_wall_ratio_median = median(pca_user_s / pca_wall_s),
                         cpu_wall_ratio_min    = min(pca_user_s / pca_wall_s),
                         cpu_wall_ratio_max    = max(pca_user_s / pca_wall_s),
                         total_wall_min_median = median(total_wall_s) / 60),
                     by = .(dataset, config)]
  invl <- merge(CONFIGS, invl, by = "config", sort = FALSE)
  invl[, environment := fifelse(grepl("^host", config), "host", "Docker")]
  invl <- invl[order(match(dataset, LARGE_DATASETS), match(config, CONFIGS$config))]
  cat("\n--- Part 4: larger datasets, one row per dataset and configuration ---\n")
  print(invl[, .(dataset, factor, config, threads, n_runs, blas_library, r_version,
                 seurat_version, pca_wall_s_median, cpu_wall_ratio_median,
                 total_wall_min_median)], digits = 3)
  cat("\nPlatform strings recorded by the runs of the larger datasets:\n")
  print(meta_large[, .N, keyby = .(environment = fifelse(grepl("^host", config), "host", "Docker"), platform)])
  cat(sprintf("\nPipeline executions of the larger datasets: %d (%s)\n", sum(invl$n_runs),
              paste(invl[, sum(n_runs), by = dataset][, sprintf("%s %d", dataset, V1)], collapse = ", ")))
  fwrite(invl, csv_path("config_inventory_large.csv"))
  cat("Saved config_inventory_large.csv\n")

  # Parts 2 and 3 for the larger datasets: run accounting per dataset and
  # factor (comparisons counted from the table of 53_large_dataset_factors.R)
  # and CPU/wall ratio of RunPCA by thread count in the OpenBLAS container.
  fac_in_53 <- c(BLAS = "BLAS", ISA = "ISA", Coretype = "Coretype", Threading = "Threading",
                 `Host vs Docker` = "Host-Docker")
  accl <- rbindlist(lapply(intersect(LARGE_DATASETS, unique(invl$dataset)), function(d) {
    f53 <- csv_path(large_csv_name("large_dataset_factors", d))
    n53 <- if (file.exists(f53)) fread(f53)[, .N, by = factor] else NULL
    il  <- invl[dataset == d]
    rbindlist(lapply(names(FACTORS), function(fn) {
      fd  <- FACTORS[[fn]]
      own <- il[factor == fn]
      nc  <- if (is.null(n53)) NA_integer_ else sum(n53[factor == fac_in_53[[fn]]]$N)
      data.table(dataset = d, factor = fn,
                 configurations    = paste(own$config, collapse = ", "),
                 unique_executions = sum(own$n_runs),
                 reused_runs       = if (length(fd$reused)) sum(il[config %in% fd$reused]$n_runs) else 0L,
                 reused_from       = paste(fd$reused, collapse = ", "),
                 reference         = fd$reference,
                 comparisons_annoy = nc, comparisons_rann = nc, comparisons_total = 2L * nc)
    }))
  }))
  cat("\n--- Larger datasets: unique executions, reused runs and comparisons per factor ---\n")
  print(accl[, .(dataset, factor, unique_executions, reused_runs, reused_from,
                 comparisons_annoy, comparisons_rann, comparisons_total)])
  print(accl[, .(unique_executions = sum(unique_executions), comparisons_total = sum(comparisons_total)),
             by = dataset])
  thrl <- meta_large[config %in% c("docker_openblas_t1", "docker_openblas_t2", "docker_openblas_t4"),
                     .(n_runs = .N,
                       pca_wall_s_median     = median(pca_wall_s),
                       pca_user_s_median     = median(pca_user_s),
                       cpu_wall_ratio_median = median(pca_user_s / pca_wall_s),
                       cpu_wall_ratio_min    = min(pca_user_s / pca_wall_s),
                       cpu_wall_ratio_max    = max(pca_user_s / pca_wall_s)),
                     keyby = .(dataset, threads)]
  thrl[, speedup_vs_t1 := pca_wall_s_median[threads == 1] / pca_wall_s_median, by = dataset]
  cat("\n--- Larger datasets: RunPCA CPU/wall ratio by requested thread count (OpenBLAS container) ---\n")
  print(thrl, digits = 3)
  fwrite(accl, csv_path("run_accounting_large.csv"))
  fwrite(thrl, csv_path("threading_effective_large.csv"))
  cat("Saved run_accounting_large.csv, threading_effective_large.csv\n")
} else {
  cat("\nSKIP Part 4: no runs of the larger datasets\n")
}
cat("Done.\n")
