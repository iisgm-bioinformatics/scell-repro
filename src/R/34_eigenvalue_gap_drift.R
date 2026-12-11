#!/usr/bin/env Rscript
# =============================================================================
# 34_eigenvalue_gap_drift.R — Davis-Kahan: per-PC drift vs eigenvalue gap
# =============================================================================
# Tests the mechanism asserted throughout the paper: that BLAS / ISA / coretype
# perturbations produce eigenvector drift that scales as ~1/gap_i, where
# gap_i = lambda_i - lambda_{i+1}. This is the Davis-Kahan inequality applied
# to the empirical perturbation; the prediction is that drift × gap is
# approximately constant in i (= ||perturbation||_op).
#
# For each environmental factor (BLAS, ISA, coretype) and each dataset, we
# compute per-PC sign-aligned max|Δ| across all seeds and pair comparisons,
# then join with eigenvalue gaps from results/sensitivity_dims_pca_variance.csv.
#
# Outputs:
#   results/eigenvalue_gap_drift.csv
#     columns: dataset, factor, pc, lambda, gap, max_abs_drift_pooled,
#              n_comparisons
#   results/logs/34_eigenvalue_gap_drift.log
#     captured stdout when invoked as
#       Rscript src/R/34_eigenvalue_gap_drift.R \
#         > results/logs/34_eigenvalue_gap_drift.log 2>&1
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

source(here::here("src/R/paths.R"))
source(here::here("src/R/utils/metrics.R"))

# Optional argument: one of the larger datasets. Its spectrum is read from the
# table of 47_large_dataset.R, the output carries the suffix _<dataset>, and
# pairs whose two runs selected different variable features are pooled apart
# (column `features`), because their PCAs are of different matrices.
LARGE_ARG <- large_dataset_arg()
datasets <- if (is.null(LARGE_ARG)) DATASETS else LARGE_ARG
SUFFIX   <- if (is.null(LARGE_ARG)) "" else paste0("_", LARGE_ARG)
seeds    <- SEEDS

run_id_for <- function(ds, suffix, s) {
  sprintf("%s__%s_s%03d_v540", ds, suffix, s)
}


# Load the 50-PC embedding once per (dataset, key, seed) and cache.
# Each matrix is ~cells * 50 doubles, a few MB; 30 seeds * 3-5 keys * 4 datasets
# fits comfortably in memory.
load_emb <- function(ds, key, s, suffix_fn) {
  rid <- run_id_for(ds, suffix_fn(key), s)
  path <- run_rds(rid)
  if (!file.exists(path)) return(NULL)
  obj <- readRDS(path)
  em <- Embeddings(obj, "pca")[, 1:50, drop = FALSE]
  if (!is.null(LARGE_ARG)) attr(em, "hvg") <- sort(VariableFeatures(obj))
  em
}

# =============================================================================
# Per-factor configurations
# =============================================================================
# BLAS: docker_<blas>_t1
suffix_blas <- function(blas) sprintf("docker_%s_t1", blas)
blas_keys   <- BLAS_LIBS
blas_pairs  <- combn(blas_keys, 2, simplify = FALSE)

# ISA: docker_mkl-<isa>_t1 with reference docker_mkl_t1 (mkl native).
# Note the dash separator and the literal "sse4_2" key for SSE 4.2.
suffix_isa <- function(isa) {
  if (isa == "native") "docker_mkl_t1"
  else sprintf("docker_mkl-%s_t1", isa)
}
# The c("native","avx512") pair is omitted: on the Cascade Lake-X host
# default-MKL already dispatches AVX-512, so it is bit-identical to the
# forced AVX-512 run and contributes only zeros to the running max.
isa_keys  <- c("native", "sse4_2", "avx2")
isa_pairs <- list(c("native","sse4_2"), c("native","avx2"))

# Coretype: docker_openblas_<core>_t1 with reference docker_openblas_t1 (skylakex)
suffix_core <- function(core) {
  if (core == "skylakex") "docker_openblas_t1"
  else sprintf("docker_openblas_%s_t1", core)
}
core_keys  <- c("skylakex", "prescott", "nehalem", "haswell", "zen")
core_pairs <- list(c("skylakex","prescott"), c("skylakex","nehalem"),
                   c("skylakex","haswell"),  c("skylakex","zen"))

# =============================================================================
# Compute per-PC pooled max|Δ| for one factor
# =============================================================================
compute_factor <- function(factor_name, keys, pairs, suffix_fn) {
  cat("\n=======================================================================\n")
  cat("FACTOR:", factor_name, "\n")
  cat("=======================================================================\n")

  out <- list()

  for (ds in datasets) {
    cat("\n---", toupper(ds), "---\n")

    # Cache embeddings: list of [[key]] -> [[seed]] matrix
    cache <- vector("list", length(keys))
    names(cache) <- keys
    for (k in keys) {
      cache[[k]] <- vector("list", length(seeds))
      names(cache[[k]]) <- as.character(seeds)
    }

    # Load every embedding we will need exactly once
    n_loaded <- 0
    for (k in keys) {
      for (s in seeds) {
        em <- tryCatch(load_emb(ds, k, s, suffix_fn), error = function(e) NULL)
        if (!is.null(em)) {
          cache[[k]][[as.character(s)]] <- em
          n_loaded <- n_loaded + 1
        }
      }
    }
    cat(sprintf("  Loaded %d embeddings (%d keys x %d seeds)\n",
                n_loaded, length(keys), length(seeds)))

    # Per-PC running max across all (pair, seed) comparisons
    pc_max <- numeric(50)
    n_comp <- 0L
    pc_max_diff <- numeric(50)      # larger datasets: pairs with different features
    n_comp_diff <- 0L

    for (pp in pairs) {
      a_key <- pp[1]; b_key <- pp[2]
      for (s in seeds) {
        ea <- cache[[a_key]][[as.character(s)]]
        eb <- cache[[b_key]][[as.character(s)]]
        if (is.null(ea) || is.null(eb)) next
        d_pc <- per_pc_drift(ea, eb)
        if (!is.null(LARGE_ARG) && !identical(attr(ea, "hvg"), attr(eb, "hvg"))) {
          pc_max_diff <- pmax(pc_max_diff, d_pc)
          n_comp_diff <- n_comp_diff + 1L
          next
        }
        pc_max <- pmax(pc_max, d_pc)
        n_comp <- n_comp + 1L
      }
    }
    cat(sprintf("  %d pair-comparisons aggregated\n", n_comp))

    out[[length(out) + 1]] <- data.table(
      dataset = ds, factor = factor_name,
      pc = 1:50, max_abs_drift_pooled = pc_max,
      n_comparisons = n_comp
    )
    if (!is.null(LARGE_ARG)) {
      cat(sprintf("  of which %d between runs with the same variable features, %d with different ones\n",
                  n_comp, n_comp_diff))
      out[[length(out)]][, features := "same"]
      if (n_comp_diff > 0) out[[length(out) + 1]] <- data.table(
        dataset = ds, factor = factor_name,
        pc = 1:50, max_abs_drift_pooled = pc_max_diff,
        n_comparisons = n_comp_diff, features = "different")
      if (n_comp == 0) out[[length(out) - (n_comp_diff > 0)]] <- NULL
    }

    # Free this dataset's cache before moving on
    rm(cache); gc(verbose = FALSE)
  }

  rbindlist(out)
}

# =============================================================================
# Run
# =============================================================================
cat("=======================================================================\n")
cat("EIGENVALUE-GAP DRIFT ANALYSIS\n")
cat("=======================================================================\n")
cat("Loading sdev / lambda / gap from sensitivity_dims_pca_variance.csv ...\n")

if (is.null(LARGE_ARG)) {
variance_dt <- fread(csv_path("sensitivity_dims_pca_variance.csv"))[order(dataset, pc)]
variance_dt[, lambda := sdev^2]
variance_dt[, gap    := lambda - shift(lambda, type = "lead"), by = dataset]
} else {
  variance_dt <- fread(csv_path(large_csv_name("large_dataset_gap_drift", LARGE_ARG)))[
    , .(dataset, pc, lambda, gap)]
}

# Compute drift per factor
res_blas <- compute_factor("BLAS",     blas_keys, blas_pairs, suffix_blas)
res_isa  <- compute_factor("ISA",      isa_keys,  isa_pairs,  suffix_isa)
res_core <- compute_factor("Coretype", core_keys, core_pairs, suffix_core)

drift_dt <- rbindlist(list(res_blas, res_isa, res_core))

# Join with eigenvalues + gap
out_dt <- merge(drift_dt,
                variance_dt[, .(dataset, pc, lambda, gap)],
                by = c("dataset", "pc"), all.x = TRUE)
setcolorder(out_dt, c("dataset","factor","pc","lambda","gap",
                      "max_abs_drift_pooled","n_comparisons"))

fwrite(out_dt, csv_path(sprintf("eigenvalue_gap_drift%s.csv", SUFFIX)))

cat("\n=======================================================================\n")
cat("SUMMARY: drift x gap (Davis-Kahan invariant)\n")
cat("=======================================================================\n")

# For PCs where gap is well-defined (1..49), compute drift x gap and report
# its variation across the spectrum: if Davis-Kahan holds, this should be
# roughly bounded by the operator-norm of the perturbation.
summary_dt <- out_dt[!is.na(gap) & gap > 0]
summary_dt[, drift_x_gap := max_abs_drift_pooled * gap]

# By factor x dataset, report the spread of drift x gap across PC 1..49
print(summary_dt[, .(
  min_drift_x_gap = min(drift_x_gap),
  med_drift_x_gap = median(drift_x_gap),
  max_drift_x_gap = max(drift_x_gap),
  ratio_max_min   = max(drift_x_gap) / min(drift_x_gap)
), by = .(factor, dataset)][order(factor, dataset)])

cat("\nSaved: results/eigenvalue_gap_drift.csv\n")
cat("Done.\n")
