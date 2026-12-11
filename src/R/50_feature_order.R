#!/usr/bin/env Rscript
# =============================================================================
# 50_feature_order.R — Order of the variable features and the tail PCA drift
# =============================================================================
# FindVariableFeatures returns the selected genes ordered by standardised
# variance, a value that differs between arithmetic environments at rounding
# level. Near-tied genes can therefore come out in a different order even when
# the selected set is the same, and RunPCA passes the scaled matrix to the
# truncated solver with its rows in that order.
#
# Part 1  Stored runs of the main grid (and the multi-threaded MKL runs): for
#         every environmental pair (same dataset and seed), is the feature set
#         the same, is the order the same, and how large is the sign-aligned
#         PCA drift in PCs 1-30 and 41-50?
# Part 2  PCA recomputed in the three BLAS containers with the feature order
#         of each library imposed (workflows/run_feature_order.sh):
#           2a  control: library's own order reproduces the stored embedding;
#           2b  same order, different library  (3 orders x 3 library pairs);
#           2c  same library, different order  (3 libraries x 3 order pairs).
#         For 2b and 2c: PCA drift and ARI after clustering on dims = 1:30 and
#         1:50 (RANN, pipeline parameters).
# Part 3  Same library, the OpenBLAS or MKL order against the NETLIB order,
#         with the start vector of the solver as drawn by default and with it
#         permuted so that every gene keeps the entry it has under the NETLIB
#         order (workflows/feature_order/run_startvec.R). Tests whether the
#         starting point of the iteration explains the effect of the order.
#
# Parallelism: set SCELL_CORES (one task per dataset x seed).
#
# Usage: Rscript src/R/50_feature_order.R [dataset]
#   without argument: the four full-grid datasets. With pbmc68k or lung65k:
#   that dataset alone, from results/feature_order_large/
#   (workflows/run_large_dataset_pca_experiment.sh); the output files then
#   carry the suffix _<dataset>. In the 68k PBMC dataset the libraries do not
#   all select the same feature set, so an imposed "order" there is an
#   imposed list (column same_set of the first table).
#
# Outputs:
#   results/csv/feature_order_stored_pairs.csv
#   results/csv/feature_order_imposed.csv
#   results/csv/feature_order_startvec.csv
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

source(here::here("src/R/paths.R"))
source(here::here("src/R/utils/recluster.R"))
source(here::here("src/R/utils/metrics.R"))

N_CORES   <- as.integer(Sys.getenv("SCELL_CORES", "1"))
DIMS_TEST <- c(30, 50)
LIBS      <- BLAS_LIBS
LIB_PAIRS <- list(c("netlib", "openblas"), c("netlib", "mkl"), c("openblas", "mkl"))

.arg <- commandArgs(trailingOnly = TRUE)
LARGE_ARG <- if (length(.arg) >= 1) .arg[1] else NULL
if (!is.null(LARGE_ARG) && !LARGE_ARG %in% LARGE_DATASETS) stop("Unknown supplementary dataset: ", LARGE_ARG)
SUFFIX <- if (is.null(LARGE_ARG)) "" else paste0("_", LARGE_ARG)

rds_for <- function(ds, cfg, s) {
  rid <- sprintf("%s__%s_s%03d_v540", ds, cfg, s)
  run_rds(rid)
}
run_tasks <- function(tasks, fun) {
  res <- parallel::mclapply(seq_len(nrow(tasks)), function(i) fun(tasks$dataset[i], tasks$seed[i]),
                            mc.cores = max(1, N_CORES), mc.preschedule = FALSE)
  stop_if_failed(res)
  # A worker killed for lack of memory returns NULL, as does a task whose
  # runs are missing; on a larger dataset neither is expected.
  if (!is.null(LARGE_ARG) && any(sapply(res, is.null))) stop("Task(s) without result")
  rbindlist(res)
}

cat("=======================================================================\n")
cat("ORDER OF THE VARIABLE FEATURES AND TAIL PCA DRIFT\n")
cat("=======================================================================\n")

tasks <- if (is.null(LARGE_ARG)) CJ(dataset = DATASETS, seed = SEEDS, sorted = FALSE) else
  CJ(dataset = LARGE_ARG, seed = LARGE_DATASET_SEEDS, sorted = FALSE)

# --- Part 1 ------------------------------------------------------------------
PAIRS <- rbindlist(list(
  data.table(factor = "BLAS", ref = "docker_netlib_t1",   test = "docker_openblas_t1"),
  data.table(factor = "BLAS", ref = "docker_netlib_t1",   test = "docker_mkl_t1"),
  data.table(factor = "BLAS", ref = "docker_openblas_t1", test = "docker_mkl_t1"),
  data.table(factor = "ISA",  ref = "docker_mkl-avx512_t1", test = "docker_mkl-sse4_2_t1"),
  data.table(factor = "ISA",  ref = "docker_mkl-avx512_t1", test = "docker_mkl-avx2_t1"),
  data.table(factor = "Coretype", ref = "docker_openblas_t1",
             test = paste0("docker_openblas_", c("prescott", "nehalem", "haswell", "zen"), "_t1")),
  data.table(factor = "Threading (OpenBLAS)", ref = "docker_openblas_t1",
             test = c("docker_openblas_t2", "docker_openblas_t4")),
  data.table(factor = "Threading (MKL)", ref = "docker_mkl_t1",
             test = c("docker_mkl_t2", "docker_mkl_t4")),
  data.table(factor = "Host vs Docker", ref = c("host_netlib_t1", "host_openblas_t1"),
             test = c("docker_netlib_t1", "docker_openblas_t1"))
))
FACTOR_ORDER <- unique(PAIRS$factor)
CONFIGS <- unique(c(PAIRS$ref, PAIRS$test))

stored_one <- function(ds, s) {
  info <- lapply(CONFIGS, function(cfg) {
    f <- rds_for(ds, cfg, s)
    if (!file.exists(f)) return(NULL)
    o  <- readRDS(f)
    hv <- HVFInfo(o)
    list(hvg = VariableFeatures(o),
         sv  = setNames(hv$variance.standardized, rownames(hv)),
         emb = Embeddings(o, "pca")[, 1:50, drop = FALSE])
  })
  names(info) <- CONFIGS
  rbindlist(lapply(seq_len(nrow(PAIRS)), function(i) {
    a <- info[[PAIRS$ref[i]]]; b <- info[[PAIRS$test[i]]]
    if (is.null(a) || is.null(b)) return(NULL)
    d <- per_pc_drift(a$emb, b$emb[rownames(a$emb), , drop = FALSE])
    same_set <- setequal(a$hvg, b$hvg)
    data.table(dataset = ds, seed = s, factor = PAIRS$factor[i],
               ref = PAIRS$ref[i], test = PAIRS$test[i],
               same_set = same_set, same_order = identical(a$hvg, b$hvg),
               n_positions_differing = if (same_set) sum(a$hvg != b$hvg) else NA_integer_,
               max_std_var_diff = max(abs(a$sv - b$sv[names(a$sv)])),
               max_abs_pc1_30 = max(d[1:30]), max_abs_pc31_40 = max(d[31:40]),
               max_abs_pc41_50 = max(d[41:50]))
  }))
}
st <- run_tasks(tasks, stored_one)
st[, factor := factor(factor, levels = FACTOR_ORDER)]

cat("\n--- Part 1: stored runs, every environmental pair (same dataset and seed) ---\n")
cat("Comparisons:", nrow(st), "| same feature set in", sum(st$same_set), "\n")
cat("\nBy factor and by whether the feature ORDER is the same:\n")
print(st[, .(n = .N,
             median_positions_differing = as.double(median(n_positions_differing)),
             max_std_var_diff = max(max_std_var_diff),
             max_pc1_30 = max(max_abs_pc1_30),
             median_pc41_50 = median(max_abs_pc41_50),
             min_pc41_50 = min(max_abs_pc41_50), max_pc41_50 = max(max_abs_pc41_50)),
         keyby = .(factor, same_order)], digits = 3)
cat("\nPooled over factors, by feature order:\n")
print(st[, .(n = .N, max_pc1_30 = max(max_abs_pc1_30),
             median_pc41_50 = median(max_abs_pc41_50),
             min_pc41_50 = min(max_abs_pc41_50), max_pc41_50 = max(max_abs_pc41_50),
             n_pc41_50_above_1e6 = sum(max_abs_pc41_50 > 1e-6)),
         keyby = same_order], digits = 3)
cat("\nPairs with the same order, by dataset and factor (count of all pairs):\n")
print(dcast(st[, .(v = sprintf("%d/%d", sum(same_order), .N)), by = .(factor, dataset)],
            factor ~ dataset, value.var = "v"))
fwrite(st, csv_path(sprintf("feature_order_stored_pairs%s.csv", SUFFIX)))

# --- Part 2 ------------------------------------------------------------------
fo_dir <- file.path(RESULTS_DIR, if (is.null(LARGE_ARG)) "feature_order" else "feature_order_large")
fo_file <- function(ds, lib, s, ord) file.path(fo_dir, sprintf("%s__%s_s%03d__order-%s.rds", ds, lib, s, ord))

if (dir.exists(fo_dir) && length(list.files(fo_dir, pattern = "\\.rds$")) > 0) {
  imposed_one <- function(ds, s) {
    combos <- CJ(lib = LIBS, ord = LIBS, sorted = FALSE)
    have <- file.exists(mapply(fo_file, ds, combos$lib, s, combos$ord))
    if (!all(have)) return(NULL)
    emb <- lapply(seq_len(nrow(combos)), function(i) readRDS(fo_file(ds, combos$lib[i], s, combos$ord[i]))$embeddings)
    names(emb) <- paste(combos$lib, combos$ord, sep = "|")
    cl <- lapply(emb, function(e) lapply(DIMS_TEST, function(d) cluster_embedding(e, d, s)))
    cmp <- function(k1, k2, kind, lib_a, lib_b, ord_a, ord_b) {
      d <- per_pc_drift(emb[[k1]], emb[[k2]])
      data.table(dataset = ds, seed = s, kind = kind,
                 lib_a = lib_a, lib_b = lib_b, order_a = ord_a, order_b = ord_b,
                 max_abs_pc1_30 = max(d[1:30]), max_abs_pc41_50 = max(d[41:50]),
                 ari_dims30 = adjustedRandIndex(cl[[k1]][[1]], cl[[k2]][[1]]),
                 ari_dims50 = adjustedRandIndex(cl[[k1]][[2]], cl[[k2]][[2]]))
    }
    out <- list()
    # 2a control: own order vs the stored pipeline embedding
    for (lib in LIBS) {
      stored <- Embeddings(readRDS(rds_for(ds, sprintf("docker_%s_t1", lib), s)), "pca")[, 1:50]
      e <- emb[[paste(lib, lib, sep = "|")]]
      out[[length(out) + 1]] <- data.table(
        dataset = ds, seed = s, kind = "control_own_order_vs_stored",
        lib_a = lib, lib_b = lib, order_a = lib, order_b = "stored",
        max_abs_pc1_30 = max(abs(e[, 1:30] - stored[rownames(e), 1:30])),
        max_abs_pc41_50 = max(abs(e[, 41:50] - stored[rownames(e), 41:50])),
        ari_dims30 = NA_real_, ari_dims50 = NA_real_)
    }
    # 2b same order, different library
    for (ord in LIBS) for (pr in LIB_PAIRS)
      out[[length(out) + 1]] <- cmp(paste(pr[1], ord, sep = "|"), paste(pr[2], ord, sep = "|"),
                                    "same_order_different_library", pr[1], pr[2], ord, ord)
    # 2c same library, different order
    for (lib in LIBS) for (pr in LIB_PAIRS)
      out[[length(out) + 1]] <- cmp(paste(lib, pr[1], sep = "|"), paste(lib, pr[2], sep = "|"),
                                    "same_library_different_order", lib, lib, pr[1], pr[2])
    rbindlist(out)
  }
  im <- run_tasks(tasks, imposed_one)

  cat("\n--- Part 2a: control, library's own order vs stored pipeline embedding ---\n")
  print(im[kind == "control_own_order_vs_stored",
           .(n = .N, n_bit_identical = sum(max_abs_pc1_30 == 0 & max_abs_pc41_50 == 0),
             max_diff = max(pmax(max_abs_pc1_30, max_abs_pc41_50))), keyby = lib_a], digits = 3)

  summ <- function(d, by) d[, .(n = .N,
                                max_pc1_30 = max(max_abs_pc1_30),
                                median_pc41_50 = median(max_abs_pc41_50), max_pc41_50 = max(max_abs_pc41_50),
                                ari1_dims30 = sum(ari_dims30 == 1),
                                ari1_dims50 = sum(ari_dims50 == 1), min_ari_dims50 = min(ari_dims50)),
                            keyby = by]
  cat("\n--- Part 2b: SAME feature order, DIFFERENT library ---\n")
  print(summ(im[kind == "same_order_different_library"], "dataset"), digits = 3)
  cat("Pooled:\n")
  print(summ(im[kind == "same_order_different_library"], "kind")[, -"kind"], digits = 3)
  cat("\n--- Part 2c: SAME library, DIFFERENT feature order ---\n")
  print(summ(im[kind == "same_library_different_order"], "dataset"), digits = 3)
  cat("By library computing the PCA:\n")
  print(summ(im[kind == "same_library_different_order"], "lib_a"), digits = 3)
  cat("Pooled:\n")
  print(summ(im[kind == "same_library_different_order"], "kind")[, -"kind"], digits = 3)
  fwrite(im, csv_path(sprintf("feature_order_imposed%s.csv", SUFFIX)))
} else {
  cat("\nSKIP Part 2: no imposed-order runs in", fo_dir, "\n")
}

# --- Part 3 ------------------------------------------------------------------
sv_file <- function(ds, lib, s, ord) file.path(fo_dir, sprintf("%s__%s_s%03d__startvec-%s.rds", ds, lib, s, ord))
REF_ORDER <- "netlib"
if (dir.exists(fo_dir) && length(list.files(fo_dir, pattern = "startvec-.*\\.rds$")) > 0) {
  startvec_one <- function(ds, s) {
    out <- list()
    for (lib in LIBS) {
      need <- c(fo_file(ds, lib, s, LIBS), sv_file(ds, lib, s, LIBS))
      if (!all(file.exists(need))) next
      ref    <- readRDS(fo_file(ds, lib, s, REF_ORDER))$embeddings
      cl_ref <- cluster_embedding(ref, 50, s)
      ctrl   <- readRDS(sv_file(ds, lib, s, REF_ORDER))$embeddings
      for (ord in setdiff(LIBS, REF_ORDER)) {
        def <- readRDS(fo_file(ds, lib, s, ord))$embeddings   # default start vector
        mat <- readRDS(sv_file(ds, lib, s, ord))$embeddings   # start vector matched
        dd <- per_pc_drift(ref, def); dm <- per_pc_drift(ref, mat)
        out[[length(out) + 1]] <- data.table(
          dataset = ds, seed = s, lib = lib, order = ord,
          control_identical = identical(ref, ctrl),
          default_pc1_30 = max(dd[1:30]), default_pc41_50 = max(dd[41:50]),
          matched_pc1_30 = max(dm[1:30]), matched_pc41_50 = max(dm[41:50]),
          ari50_default = adjustedRandIndex(cl_ref, cluster_embedding(def, 50, s)),
          ari50_matched = adjustedRandIndex(cl_ref, cluster_embedding(mat, 50, s)))
      }
    }
    if (length(out)) rbindlist(out) else NULL
  }
  sv <- run_tasks(tasks, startvec_one)
  cat("\n--- Part 3: other feature order vs the NETLIB order, same library ---\n")
  cat("default: start vector as drawn by the solver | matched: start vector permuted so\n")
  cat("that every gene keeps the entry it has under the NETLIB order\n")
  # one control per dataset x seed x library (it is repeated in the rows of both orders)
  ctl <- unique(sv[, .(dataset, seed, lib, control_identical)])
  cat("Control (NETLIB order, start vector passed explicitly = default RunPCA): bit-identical in",
      sum(ctl$control_identical), "of", nrow(ctl), "\n")
  ssum <- function(by) sv[, .(n = .N,
                              default_max_pc41_50 = max(default_pc41_50),
                              matched_max_pc1_30 = max(matched_pc1_30),
                              matched_median_pc41_50 = median(matched_pc41_50),
                              matched_max_pc41_50 = max(matched_pc41_50),
                              ari1_dims50_default = sum(ari50_default == 1),
                              ari1_dims50_matched = sum(ari50_matched == 1),
                              min_ari_dims50_matched = min(ari50_matched)), keyby = by]
  print(ssum("dataset"), digits = 3)
  cat("By library computing the PCA:\n")
  print(ssum("lib"), digits = 3)
  sv[, all := "all"]
  cat("Pooled:\n")
  print(ssum("all")[, -"all"], digits = 3)
  sv[, all := NULL]
  fwrite(sv, csv_path(sprintf("feature_order_startvec%s.csv", SUFFIX)))
} else {
  cat("\nSKIP Part 3: no start-vector runs in", fo_dir, "\n")
}

cat("\nSaved feature_order_stored_pairs.csv", if (exists("im")) "and feature_order_imposed.csv",
    if (exists("sv")) "and feature_order_startvec.csv", "in", CSV_DIR,
    if (nzchar(SUFFIX)) paste0("(suffix ", SUFFIX, ")"), "\n")
cat("Done.\n")
