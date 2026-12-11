#!/usr/bin/env Rscript
# =============================================================================
# 44_npcs_convergence.R — Does the tail-PC drift depend on how many components
#                         are computed, or on solver convergence?
# =============================================================================
# The cross-BLAS PCA drift concentrates in the last computed components
# (PC 41-50 of npcs = 50). Two readings are possible:
#   (a) solver edge effect — the trailing vectors of a truncated Lanczos
#       (irlba) decomposition are the least converged, so the drift would move
#       to the new edge when more components are requested, and shrink under a
#       tighter tolerance or a full SVD;
#   (b) data property — eigenvalue gaps are small there, so the drift stays at
#       the same PCs whatever the solver settings.
#
# Input: results/npcs_convergence/*.rds from workflows/run_npcs_convergence.sh
#   conditions: npcs50 (pipeline), npcs80, npcs100, npcs50_tight, full_svd
#   4 datasets x 3 BLAS x 30 seeds.
#
# Part 1  cross-BLAS per-PC drift (sign-aligned max|delta|) per condition.
# Part 2  within-BLAS solver error: default-tolerance irlba (npcs 50/80/100)
#         vs tight-tolerance irlba, PCs 1-50.
# Part 4  position and width of the unstable trailing band.
# Part 3  cross-BLAS ARI when the first 30 / 40 / 50 PCs are retained for the
#         neighbour graph (exact RANN, k = 20, Louvain res 0.8, seed = run seed).
#
# Outputs (results/csv/):
#   npcs_convergence_drift.csv          per dataset/seed/condition/pair/PC
#   npcs_convergence_drift_summary.csv  by PC range
#   npcs_convergence_solver.csv         default vs tight tolerance, by PC range
#   npcs_convergence_ari.csv            cross-BLAS ARI per condition and dims
#   npcs_convergence_band.csv           first unstable PC per dataset and setting
#   npcs_convergence_timing.csv         RunPCA wall time per BLAS and setting
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

source(here::here("src/R/paths.R"))
source(here::here("src/R/utils/recluster.R"))
source(here::here("src/R/utils/metrics.R"))

# Without argument: the four full-grid datasets. With one of the larger
# datasets as argument: that dataset alone, from results/npcs_convergence_large,
# and every output file carries the suffix _<dataset>.
.arg <- commandArgs(trailingOnly = TRUE)
if (length(.arg) >= 1) {
  if (!.arg[1] %in% LARGE_DATASETS) stop("Unknown supplementary dataset: ", .arg[1])
  in_dir   <- file.path(RESULTS_DIR, "npcs_convergence_large")
  datasets <- .arg[1]
  SUFFIX   <- paste0("_", .arg[1])
  FILE_PATTERN <- sprintf("^%s__.*\\.rds$", .arg[1])
} else {
  in_dir   <- file.path(RESULTS_DIR, "npcs_convergence")
  datasets <- DATASETS
  SUFFIX   <- ""
  FILE_PATTERN <- "\\.rds$"
}
blas_list  <- BLAS_LIBS
blas_pairs <- list(c("netlib", "openblas"), c("netlib", "mkl"), c("openblas", "mkl"))
conditions <- c("npcs50", "npcs80", "npcs100", "npcs50_tight", "full_svd")
DIMS_TEST  <- c(30, 40, 50)
N_CORES <- as.integer(Sys.getenv("SCELL_CORES", "1"))

# Per-PC sign-aligned max|delta| over the PCs both embeddings share
per_pc_drift <- function(ea, eb) {
  k  <- min(ncol(ea), ncol(eb))
  ea <- ea[, 1:k, drop = FALSE]; eb <- eb[, 1:k, drop = FALSE]
  signs <- pc_signs(ea, eb)
  apply(abs(ea - sweep(eb, 2, signs, "*")), 2, max)
}

pc_range <- function(pc) {
  cut(pc, breaks = c(0, 30, 40, 50, 80, 100),
      labels = c("PC1-30", "PC31-40", "PC41-50", "PC51-80", "PC81-100"))
}

load_run <- function(ds, blas, seed, cond) {
  p <- file.path(in_dir, sprintf("%s__%s_s%03d__%s.rds", ds, blas, seed, cond))
  if (!file.exists(p)) return(NULL)
  readRDS(p)
}


# -----------------------------------------------------------------------------
# Other environmental factors (SCELL_NPCS_MODE=factors)
# -----------------------------------------------------------------------------
# The same five solver settings computed under the instruction-set, kernel and
# threading settings (workflows/run_npcs_convergence_factors.sh). Each setting
# is compared, component by component, with its single-thread reference of the
# same library: the stored run of the BLAS experiment above, or the AVX-512 run
# for the instruction sets. Per-component differences only (Part 1); the
# clustering of Part 3 is not repeated here. Output files of their own:
#   npcs_convergence_factors_drift<suffix>.csv          per seed/setting/condition/PC
#   npcs_convergence_factors_drift_summary<suffix>.csv  by PC range
if (identical(Sys.getenv("SCELL_NPCS_MODE"), "factors")) {
  fac_dir <- file.path(RESULTS_DIR, "npcs_convergence_factors")
  fpairs <- rbindlist(list(
    data.table(factor = "ISA", test = c("mkl-sse4_2", "mkl-avx2"), blas = "mkl", ref = "mkl-avx512"),
    data.table(factor = "ISA", test = "mkl-avx512", blas = "mkl", ref = "t1"),
    data.table(factor = "Coretype", blas = "openblas", ref = "t1",
               test = paste0("openblas_", c("prescott", "nehalem", "haswell", "zen"))),
    data.table(factor = "Threading (OpenBLAS)", blas = "openblas", ref = "t1",
               test = paste0("openblas_", c("t2", "t4", "tdefault"))),
    data.table(factor = "Threading (MKL)", blas = "mkl", ref = "t1",
               test = paste0("mkl_", c("t2", "t4", "tdefault")))), use.names = TRUE)
  fac_file <- function(label, blas, ds, s, cond)
    file.path(fac_dir, label, sprintf("%s__%s_s%03d__%s.rds", ds, blas, s, cond))
  ref_file <- function(ref, blas, ds, s, cond)
    if (ref == "t1") file.path(in_dir, sprintf("%s__%s_s%03d__%s.rds", ds, blas, s, cond))
    else fac_file(ref, blas, ds, s, cond)
  # SCELL_SEEDS restricts the seeds (trial on the first finished runs)
  fseeds <- if (nzchar(Sys.getenv("SCELL_SEEDS"))) as.integer(strsplit(Sys.getenv("SCELL_SEEDS"), ",")[[1]]) else 1:30

  cat("=======================================================================\n")
  cat("NPCS / SOLVER-CONVERGENCE ANALYSIS: OTHER ENVIRONMENTAL FACTORS\n")
  cat("=======================================================================\n")
  cat("Datasets:", paste(datasets, collapse = ", "), "\n")
  avail <- CJ(ds = datasets, i = seq_len(nrow(fpairs)), sorted = FALSE)
  avail[, n_files := mapply(function(d, i) sum(file.exists(unlist(lapply(conditions, function(cn)
    sapply(fseeds, function(s) fac_file(fpairs$test[i], fpairs$blas[i], d, s, cn)))))), ds, i)]
  avail[, test := fpairs$test[i]]
  cat("Stored decompositions per dataset and setting (expected",
      length(fseeds) * length(conditions), "):\n")
  print(dcast(avail, test ~ ds, value.var = "n_files"))
  if (any(avail$n_files != length(fseeds) * length(conditions)))
    stop("Incomplete runs: every setting needs ", length(fseeds), " seeds x ",
         length(conditions), " solver settings")

  factors_one <- function(ds, s) {
    out <- list(); cache <- list()
    get <- function(path) {
      if (is.null(cache[[path]])) cache[[path]] <<- readRDS(path)$embeddings
      cache[[path]]
    }
    for (cond in conditions) {
      for (i in seq_len(nrow(fpairs))) {
        ea <- get(ref_file(fpairs$ref[i], fpairs$blas[i], ds, s, cond))
        eb <- readRDS(fac_file(fpairs$test[i], fpairs$blas[i], ds, s, cond))$embeddings
        stopifnot(identical(rownames(ea), rownames(eb)))
        d <- per_pc_drift(ea, eb)
        out[[length(out) + 1]] <- data.table(
          dataset = ds, seed = s, factor = fpairs$factor[i], test = fpairs$test[i],
          ref = fpairs$ref[i], condition = cond, pc = seq_along(d), max_abs = d)
      }
      cache <- list()
    }
    message(sprintf("  processed %s seed %d", ds, s))
    rbindlist(out)
  }
  tasks <- CJ(ds = datasets, s = fseeds, sorted = FALSE)
  res <- parallel::mclapply(seq_len(nrow(tasks)),
                            function(i) factors_one(tasks$ds[i], tasks$s[i]),
                            mc.cores = max(1, N_CORES), mc.preschedule = FALSE)
  stop_if_failed(res)
  if (any(sapply(res, is.null))) stop("Task(s) lost (NULL result)")
  fd <- rbindlist(res)
  fd[, range := pc_range(pc)]
  fd[, dataset := factor(dataset, levels = datasets)]
  fd[, factor := factor(factor, levels = unique(fpairs$factor))]
  fd[, test := factor(test, levels = fpairs$test)]
  fd[, condition := factor(condition, levels = conditions)]
  stopifnot(nrow(fd[, .N, by = .(dataset, seed, test, condition)]) ==
              length(datasets) * length(fseeds) * nrow(fpairs) * length(conditions))

  # Per seed: largest difference in the range; then over seeds
  per_seed <- fd[, .(max_abs = max(max_abs)), by = .(dataset, factor, test, ref, condition, range, seed)]
  fsum <- per_seed[, .(n_seeds = .N, median_max_abs = median(max_abs), max_max_abs = max(max_abs),
                       n_seeds_above_1e6 = sum(max_abs > 1e-6)),
                   keyby = .(dataset, factor, test, ref, condition, range)]

  cat("\n--- Largest difference with the reference, by setting, solver setting and PC range ---\n")
  for (ds in datasets) {
    cat("\nDataset:", ds, "\n")
    print(dcast(fsum[dataset == ds], factor + test + condition ~ range, value.var = "max_max_abs"),
          digits = 3, nrows = 500)
  }
  cat("\n--- Seeds (of", length(fseeds), ") with a difference above 1e-6, by PC range ---\n")
  for (ds in datasets) {
    cat("\nDataset:", ds, "\n")
    print(dcast(fsum[dataset == ds], factor + test + condition ~ range, value.var = "n_seeds_above_1e6"),
          nrows = 500)
  }
  cat("\n--- Pooled over datasets and settings of a factor (max) ---\n")
  print(dcast(fsum[, .(v = max(max_max_abs)), by = .(factor, condition, range)],
              factor + condition ~ range, value.var = "v"), digits = 3, nrows = 500)

  fwrite(fd,   csv_path(sprintf("npcs_convergence_factors_drift%s.csv", SUFFIX)))
  fwrite(fsum, csv_path(sprintf("npcs_convergence_factors_drift_summary%s.csv", SUFFIX)))
  cat(sprintf("\nSaved npcs_convergence_factors_{drift,drift_summary}%s.csv in %s\n", SUFFIX, CSV_DIR))
  cat("Done.\n")
  quit(save = "no")
}

files <- list.files(in_dir, pattern = FILE_PATTERN)
seeds <- sort(unique(as.integer(sub(".*_s(\\d{3})__.*", "\\1", files))))

cat("=======================================================================\n")
cat("NPCS / SOLVER-CONVERGENCE ANALYSIS\n")
cat("=======================================================================\n")
cat("Input files:", length(files), "| seeds:", paste(seeds, collapse = ","), "\n\n")

process_one <- function(ds, s) {
  drift_all <- list(); solver_all <- list(); ari_all <- list()
  runs <- list()
  for (cond in conditions) for (bl in blas_list) {
    runs[[cond]][[bl]] <- load_run(ds, bl, s, cond)
  }

  for (cond in conditions) {
    if (any(sapply(blas_list, function(bl) is.null(runs[[cond]][[bl]])))) next

    # --- Part 1: cross-BLAS drift ---
    for (pr in blas_pairs) {
      ra <- runs[[cond]][[pr[1]]]; rb <- runs[[cond]][[pr[2]]]
      d  <- per_pc_drift(ra$embeddings, rb$embeddings)
      lam <- ra$sdev^2
      drift_all[[length(drift_all) + 1]] <- data.table(
        dataset = ds, seed = s, condition = cond,
        pair = paste(pr, collapse = "_vs_"), pc = seq_along(d),
        max_abs = d, lambda = lam[seq_along(d)],
        gap = c(-diff(lam), NA_real_)[seq_along(d)])
    }

    # --- Part 3: cross-BLAS ARI at several dims ---
    for (dm in DIMS_TEST) {
      cl <- lapply(blas_list, function(bl) cluster_embedding(runs[[cond]][[bl]]$embeddings, dm, s))
      names(cl) <- blas_list
      for (pr in blas_pairs) {
        ari_all[[length(ari_all) + 1]] <- data.table(
          dataset = ds, seed = s, condition = cond, dims = dm,
          pair = paste(pr, collapse = "_vs_"),
          ari = adjustedRandIndex(cl[[pr[1]]], cl[[pr[2]]]))
      }
    }
  }

  # --- Part 2: solver error within each BLAS, against the tight-tolerance run ---
  # Reference is npcs50_tight (same matrix, same algorithm, converged). The full
  # SVD is not used as reference here: Seurat's approx = FALSE path goes through
  # prcomp(), which re-centres the scaled matrix, so its embedding differs from
  # the irlba ones for a reason unrelated to solver convergence.
  for (bl in blas_list) {
    ref <- runs[["npcs50_tight"]][[bl]]
    if (is.null(ref)) next
    for (cond in c("npcs50", "npcs80", "npcs100")) {
      r <- runs[[cond]][[bl]]
      if (is.null(r)) next
      d <- per_pc_drift(ref$embeddings, r$embeddings)[1:50]
      solver_all[[length(solver_all) + 1]] <- data.table(
        dataset = ds, seed = s, blas = bl, condition = cond, pc = 1:50,
        max_abs_vs_tight = d,
        rel_sdev_diff = abs(r$sdev[1:50] - ref$sdev[1:50]) / ref$sdev[1:50])
    }
  }
  message(sprintf("  processed %s seed %d", ds, s))
  list(drift = rbindlist(drift_all), solver = rbindlist(solver_all), ari = rbindlist(ari_all))
}

# One task per (dataset, seed); set SCELL_CORES to run them concurrently.
tasks <- CJ(ds = datasets, s = seeds, sorted = FALSE)
res <- parallel::mclapply(seq_len(nrow(tasks)),
                          function(i) process_one(tasks$ds[i], tasks$s[i]),
                          mc.cores = max(1, N_CORES))
stop_if_failed(res)
# A worker killed for lack of memory returns NULL, not an error.
if (any(sapply(res, is.null))) stop("Task(s) lost (NULL result)")
drift_all  <- lapply(res, `[[`, "drift")
solver_all <- lapply(res, `[[`, "solver")
ari_all    <- lapply(res, `[[`, "ari")

drift  <- rbindlist(drift_all)
solver <- rbindlist(solver_all)
ari    <- rbindlist(ari_all)
drift[,  range := pc_range(pc)]
solver[, range := pc_range(pc)]
drift[,  dataset := factor(dataset, levels = datasets)]
solver[, dataset := factor(dataset, levels = datasets)]
ari[,    dataset := factor(dataset, levels = datasets)]
drift[,  condition := factor(condition, levels = conditions)]
solver[, condition := factor(condition, levels = conditions)]
ari[,    condition := factor(condition, levels = conditions)]

drift_sum <- drift[, .(n = .N, median_max_abs = median(max_abs), max_max_abs = max(max_abs)),
                   keyby = .(dataset, condition, range)]
solver_sum <- solver[, .(n = .N, median_max_abs = median(max_abs_vs_tight),
                         max_max_abs = max(max_abs_vs_tight),
                         max_rel_sdev_diff = max(rel_sdev_diff)),
                     keyby = .(dataset, condition, range)]
ari_sum <- ari[, .(n = .N, n_exact = sum(ari == 1), mean_ari = mean(ari), min_ari = min(ari)),
               keyby = .(condition, dims)]

cat("\n--- Part 1: cross-BLAS drift, pooled over datasets (max of per-PC max|delta|) ---\n")
print(dcast(drift[, .(v = max(max_abs)), by = .(condition, range)],
            condition ~ range, value.var = "v"), digits = 3)
cat("\n--- Part 1: cross-BLAS drift, pooled over datasets (median) ---\n")
print(dcast(drift[, .(v = median(max_abs)), by = .(condition, range)],
            condition ~ range, value.var = "v"), digits = 3)
cat("\n--- Part 1 by dataset (max) ---\n")
print(dcast(drift_sum, dataset + condition ~ range, value.var = "max_max_abs"), digits = 3)

cat("\n--- Part 2: irlba at default tolerance vs tight tolerance, within BLAS, pooled (max / median) ---\n")
print(dcast(solver[, .(v = max(max_abs_vs_tight)), by = .(condition, range)],
            condition ~ range, value.var = "v"), digits = 3)
print(dcast(solver[, .(v = median(max_abs_vs_tight)), by = .(condition, range)],
            condition ~ range, value.var = "v"), digits = 3)
cat("Largest relative sdev difference vs tight tolerance, by condition and range:\n")
print(dcast(solver[, .(v = max(rel_sdev_diff)), by = .(condition, range)],
            condition ~ range, value.var = "v"), digits = 3)

cat("\n--- Part 3: cross-BLAS ARI (RANN) by condition and retained dims ---\n")
print(ari_sum)
cat("\nPart 3 by dataset, dims = 50:\n")
print(dcast(ari[dims == 50, .(v = sprintf("%d/%d (min %.3f)", sum(ari == 1), .N, min(ari))),
                by = .(dataset, condition)], dataset ~ condition, value.var = "v"))

# --- Part 4: where does the unstable trailing band start? --------------------
# For each dataset and solver setting: the first PC whose cross-BLAS drift
# (max over seeds and pairs) exceeds 1e-6, and how many computed PCs lie from
# there to the last one.
BAND_THRESHOLD <- 1e-6
n_computed <- c(npcs50 = 50, npcs80 = 80, npcs100 = 100, npcs50_tight = 50, full_svd = 50)
band <- drift[, .(max_abs = max(max_abs)), by = .(dataset, condition, pc)][
  , .(first_unstable_pc = if (any(max_abs > BAND_THRESHOLD)) min(pc[max_abs > BAND_THRESHOLD]) else NA_integer_,
      n_unstable_pcs    = sum(max_abs > BAND_THRESHOLD)),
  keyby = .(dataset, condition)]
band[, n_computed := n_computed[as.character(condition)]]
band[, band_width := n_computed - first_unstable_pc + 1L]
cat("\n--- Part 4: trailing band with cross-BLAS drift >", BAND_THRESHOLD, "---\n")
print(band)

# --- Part 5: cost of each solver setting (RunPCA wall time, single thread) ---
timing <- rbindlist(lapply(files, function(f) {
  r <- readRDS(file.path(in_dir, f))
  data.table(dataset = r$dataset, blas = tolower(r$blas), seed = r$seed,
             condition = r$condition, wall_s = r$wall_s)
}))
timing[, condition := factor(condition, levels = conditions)]
timing[, rel_to_npcs50 := wall_s / wall_s[condition == "npcs50"], by = .(dataset, blas, seed)]
timing_sum <- timing[, .(n = .N, wall_s_median = median(wall_s),
                         rel_to_npcs50_median = median(rel_to_npcs50)),
                     keyby = .(blas, condition)]
cat("\n--- Part 5: RunPCA wall time by solver setting (relative to npcs50, same run) ---\n")
print(timing_sum, digits = 3)
cat("Pooled over BLAS:\n")
print(timing[, .(n = .N, rel_to_npcs50_median = median(rel_to_npcs50),
                 rel_min = min(rel_to_npcs50), rel_max = max(rel_to_npcs50)),
             keyby = condition], digits = 3)

out_csv <- function(stem) csv_path(sprintf("npcs_convergence_%s%s.csv", stem, SUFFIX))
fwrite(timing_sum, out_csv("timing"))
fwrite(band,       out_csv("band"))
fwrite(drift,      out_csv("drift"))
fwrite(drift_sum,  out_csv("drift_summary"))
fwrite(solver_sum, out_csv("solver"))
fwrite(ari,        out_csv("ari"))
cat(sprintf("\nSaved npcs_convergence_{timing,band,drift,drift_summary,solver,ari}%s.csv in %s\n",
            SUFFIX, CSV_DIR))
cat("Done.\n")
