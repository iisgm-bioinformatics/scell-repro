#!/usr/bin/env Rscript
# =============================================================================
# 31_umap_blas_diagnostic.R — Diagnostic numbers cited by fig7 documentation
# =============================================================================
# Regenerates the two logs referenced from results/figures/README.md and
# results/figures/fig7_umap_blas_explained.md:
#
#   results/umap_blas_diagnosis.log
#     PBMC5K, seed = 1, one-shot numbers: ARI between cluster labels,
#     PCA[1:30] sign flips / max|Δ| / Frobenius (sign-aligned), and UMAP
#     pairwise-distance correlation on 5,000 sampled cells — for
#     netlib vs openblas and netlib vs mkl.
#
#   results/umap_blas_label_check.log
#     All four datasets, seed = 1: are the Louvain labels cell-by-cell
#     identical between netlib and openblas / mkl? Printed as
#     "identical? TRUE/FALSE" plus the netlib × mkl contingency matrix
#     (diagonal if labels match exactly).
#
# Sources: RDS files from the BLAS grid runs at
# `results/runs/<ds>__docker_<blas>_t1_s001_v540/`.
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(aricode)
})

source(here::here("src/R/paths.R"))
source(here::here("src/R/utils/umap_repro.R"))

run_dir   <- RUNS_DIR
datasets  <- DATASETS
blas_list <- c("netlib", "openblas", "mkl")
seed_id   <- 1

load_run <- function(ds, bl) {
  rid <- sprintf("%s__docker_%s_t1_s%03d_v540", ds, bl, seed_id)
  readRDS(file.path(run_dir, rid, paste0(rid, ".rds")))
}

ids_of <- function(obj) as.integer(as.character(Idents(obj)))

pca_stats <- function(ref, test, ndims = 30) {
  p_ref <- Embeddings(ref,  "pca")[, 1:ndims, drop = FALSE]
  p_tst <- Embeddings(test, "pca")[, 1:ndims, drop = FALSE]
  # Align test PCA signs to the reference run (shared helper, src/R/utils/umap_repro.R)
  sgn   <- pca_sign_vector(p_tst, ref = p_ref)
  p_aln <- sweep(p_tst, 2, sgn, "*")
  list(
    n_flip  = sum(sgn == -1),
    max_abs = max(abs(p_ref - p_aln)),
    frob    = sqrt(sum((p_ref - p_aln)^2))
  )
}

umap_dist_corr <- function(ref, test, n = 5000, rng_seed = 42L) {
  u_ref <- Embeddings(ref,  "umap")
  u_tst <- Embeddings(test, "umap")
  nc <- nrow(u_ref)
  set.seed(rng_seed)
  idx <- sample.int(nc, min(n, nc))
  cor(as.vector(dist(u_ref[idx, ])), as.vector(dist(u_tst[idx, ])))
}

# --- umap_blas_diagnosis.log (PBMC5K only) -----------------------------------
diag_log <- log_path("umap_blas_diagnosis.log")
con_d <- file(diag_log, open = "w")
sink(con_d)

obj_n <- load_run("pbmc5k", "netlib")
obj_o <- load_run("pbmc5k", "openblas")
obj_m <- load_run("pbmc5k", "mkl")

id_n <- ids_of(obj_n); id_o <- ids_of(obj_o); id_m <- ids_of(obj_m)

cat(sprintf("ARI netlib vs openblas = %.6f\n", aricode::ARI(id_n, id_o)))
cat(sprintf("ARI netlib vs mkl      = %.6f\n", aricode::ARI(id_n, id_m)))

s_no <- pca_stats(obj_n, obj_o)
s_nm <- pca_stats(obj_n, obj_m)
cat(sprintf("PCA[1:30] netlib vs openblas  sign_flips=%2d  max|Δ|=%.3e  frob=%.3e\n",
            s_no$n_flip, s_no$max_abs, s_no$frob))
cat(sprintf("PCA[1:30] netlib vs mkl       sign_flips=%2d  max|Δ|=%.3e  frob=%.3e\n",
            s_nm$n_flip, s_nm$max_abs, s_nm$frob))

cat(sprintf("UMAP netlib vs openblas  corr(pairwise_dist, n=5000 sampled) = %.4f\n",
            umap_dist_corr(obj_n, obj_o)))
cat(sprintf("UMAP netlib vs mkl       corr(pairwise_dist, n=5000 sampled) = %.4f\n",
            umap_dist_corr(obj_n, obj_m)))

sink(); close(con_d)
rm(obj_n, obj_o, obj_m, id_n, id_o, id_m); invisible(gc(verbose = FALSE))

# --- umap_blas_label_check.log (all 4 datasets) ------------------------------
label_log <- log_path("umap_blas_label_check.log")
con_l <- file(label_log, open = "w")
sink(con_l)

for (ds in datasets) {
  cat(sprintf("==== %s ====\n", toupper(ds)))
  objs <- lapply(blas_list, function(b) load_run(ds, b))
  names(objs) <- blas_list
  ids <- lapply(objs, ids_of)

  cat(sprintf("  netlib vs openblas: identical labels? %s \n",
              identical(ids$netlib, ids$openblas)))
  cat(sprintf("  netlib vs mkl:      identical labels? %s \n",
              identical(ids$netlib, ids$mkl)))
  cat("  contingency netlib x mkl (rows=netlib, cols=mkl):\n")
  print(table(netlib = ids$netlib, mkl = ids$mkl))
  cat("\n")

  rm(objs, ids); invisible(gc(verbose = FALSE))
}

sink(); close(con_l)

cat("[LOG]", diag_log, "\n")
cat("[LOG]", label_log, "\n")
cat("Done.\n")
