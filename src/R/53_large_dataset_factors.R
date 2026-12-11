#!/usr/bin/env Rscript
# =============================================================================
# 53_large_dataset_factors.R — the five environmental factors on a dataset
# above 50k cells
# =============================================================================
# 47_large_dataset.R covers the BLAS factor on the two larger datasets
# (LARGE_DATASETS in paths.R). This script applies to them the comparisons of
# all five factors of the full grid, with the same pairs and reference arms:
#
#   BLAS          NETLIB-OpenBLAS, NETLIB-MKL, OpenBLAS-MKL
#   ISA           MKL SSE4.2 and AVX2 against MKL AVX-512
#   Coretype      OpenBLAS Prescott, Nehalem, Haswell, Zen against the
#                 auto-selected kernel
#   Threading     OpenBLAS 2 and 4 threads against 1
#   Host-Docker   host NETLIB and host OpenBLAS against the matching container
#
# Runs come from the launchers of the full grid with SCELL_DATASETS set to the
# dataset (run_isa_comparison.sh, run_coretype_comparison.sh,
# run_threading_test.sh, run_host_vs_docker.sh) and from run_large_dataset.sh.
# A pair is compared for the seeds in which both runs exist; pairs with no
# runs are reported as absent.
#
# Usage: Rscript src/R/53_large_dataset_factors.R [dataset]
#   default dataset: pbmc68k; also lung65k. Output files of a non-default
#   dataset carry the suffix _<dataset>. Parallelism: SCELL_CORES (one task
#   per seed, about 6 GB of memory each).
#
# Per seed and pair:
#   * ARI of the stored (Annoy) clustering and of an exact-RANN reclustering
#   * identity of the shared-nearest-neighbour graph (Annoy as stored, RANN
#     as rebuilt)
#   * sign-aligned PCA drift by range (PC 1-30, PC 31-50)
#   * variable features: number shared, and whether their order is the same
#
# Outputs:
#   results/csv/large_dataset_factors.csv           per seed x pair
#   results/csv/large_dataset_factors_by_pair.csv   per pair
#   results/csv/large_dataset_factors_detail.csv    per seed x pair: cells with a
#       different label and cluster counts (Annoy, RANN), components flipped,
#       Frobenius and mean drift and the worst component by range, as in the
#       per-factor tables of the full-grid datasets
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

# Arms are written as in the run identifiers: <env>_<blas>_t<threads>.
pairs <- rbindlist(list(
  data.table(factor = "BLAS",
             ref  = c("docker_netlib_t1", "docker_netlib_t1", "docker_openblas_t1"),
             test = c("docker_openblas_t1", "docker_mkl_t1", "docker_mkl_t1")),
  data.table(factor = "ISA", ref = "docker_mkl-avx512_t1",
             test = c("docker_mkl-sse4_2_t1", "docker_mkl-avx2_t1")),
  data.table(factor = "Coretype", ref = "docker_openblas_t1",
             test = sprintf("docker_openblas_%s_t1",
                            c("prescott", "nehalem", "haswell", "zen"))),
  data.table(factor = "Threading", ref = "docker_openblas_t1",
             test = c("docker_openblas_t2", "docker_openblas_t4")),
  data.table(factor = "Host-Docker",
             ref  = c("docker_netlib_t1", "docker_openblas_t1"),
             test = c("host_netlib_t1", "host_openblas_t1"))))
arms <- unique(c(pairs$ref, pairs$test))

rds_for <- function(arm, s) run_rds(sprintf("%s__%s_s%03d_v540", ds, arm, s))

cat("=======================================================================\n")
cat("FIVE FACTORS ON A LARGER DATASET:", ds, "\n")
cat("=======================================================================\n")
have <- sapply(arms, function(a) sum(file.exists(sapply(seeds, function(s) rds_for(a, s)))))
cat("Runs found per arm (of", length(seeds), "seeds):\n")
print(data.table(arm = names(have), runs = unname(have)))
if (all(have == 0)) {
  cat("SKIP: no runs of", ds, "\n")
  quit(save = "no")
}

# Cells whose label differs after matching every cluster of the second
# partition to the cluster of the first that holds most of its cells (as in
# the scripts of the full-grid datasets).
align_and_count_diff <- function(cl1, cl2) {
  tab <- table(cl2, cl1)
  mapping <- colnames(tab)[apply(tab, 1, which.max)]
  names(mapping) <- rownames(tab)
  sum(cl1 != mapping[cl2])
}
# Drift of the sign-aligned embeddings over a range of components (columns of
# the *_pca_drift_by_range.csv tables of the full-grid datasets).
range_drift <- function(ea, eb_al, pcs) {
  d <- ea[, pcs, drop = FALSE] - eb_al[, pcs, drop = FALSE]
  per_pc <- apply(abs(d), 2, max)
  list(max_abs = max(abs(d)), frob = sqrt(sum(d^2)), mean_abs = mean(abs(d)),
       worst_pc = pcs[which.max(per_pc)], worst_pc_max = max(per_pc))
}

process_seed <- function(s) {
  run <- list()
  for (arm in arms) {
    p <- rds_for(arm, s)
    if (!file.exists(p)) next
    obj <- readRDS(p)
    xo  <- recluster(obj, s)
    run[[arm]] <- list(
      emb       = Embeddings(obj, "pca")[, 1:50, drop = FALSE],
      cl_annoy  = as.character(obj$seurat_clusters),
      snn_annoy = obj@graphs$RNA_snn,
      cl_rann   = as.character(xo$seurat_clusters),
      snn_rann  = xo@graphs$RNA_snn,
      hvg       = VariableFeatures(obj))
    rm(obj, xo); gc(verbose = FALSE)
  }
  rows <- list(); detail <- list()
  for (i in seq_len(nrow(pairs))) {
    a <- run[[pairs$ref[i]]]; b <- run[[pairs$test[i]]]
    if (is.null(a) || is.null(b)) next
    d <- per_pc_drift(a$emb, b$emb)
    sg    <- pc_signs(a$emb, b$emb)
    eb_al <- sweep(b$emb, 2, sg, "*")
    lo <- range_drift(a$emb, eb_al, 1:30); hi <- range_drift(a$emb, eb_al, 31:50)
    detail[[length(detail) + 1]] <- data.table(
      dataset = ds, factor = pairs$factor[i], ref = pairs$ref[i], test = pairs$test[i], seed = s,
      n_diff_annoy = align_and_count_diff(a$cl_annoy, b$cl_annoy),
      n_diff_rann  = align_and_count_diff(a$cl_rann,  b$cl_rann),
      n_cl_ref_annoy = length(unique(a$cl_annoy)), n_cl_test_annoy = length(unique(b$cl_annoy)),
      n_cl_ref_rann  = length(unique(a$cl_rann)),  n_cl_test_rann  = length(unique(b$cl_rann)),
      n_pc_flipped = sum(sg == -1),
      raw_max      = max(abs(a$emb - b$emb)),
      frob_raw     = sqrt(sum((a$emb - b$emb)^2)),
      frob_aligned = sqrt(sum((a$emb - eb_al)^2)),
      frob_pc1_30 = lo$frob, mean_abs_pc1_30 = lo$mean_abs,
      worst_pc_pc1_30 = lo$worst_pc, worst_pc_max_pc1_30 = lo$worst_pc_max,
      frob_pc31_50 = hi$frob, mean_abs_pc31_50 = hi$mean_abs,
      worst_pc_pc31_50 = hi$worst_pc, worst_pc_max_pc31_50 = hi$worst_pc_max)
    rows[[length(rows) + 1]] <- data.table(
      dataset = ds, factor = pairs$factor[i], ref = pairs$ref[i], test = pairs$test[i],
      seed = s,
      ari_annoy = adjustedRandIndex(a$cl_annoy, b$cl_annoy),
      ari_rann  = adjustedRandIndex(a$cl_rann,  b$cl_rann),
      snn_identical_annoy = identical(a$snn_annoy, b$snn_annoy),
      snn_identical_rann  = identical(a$snn_rann,  b$snn_rann),
      max_abs_pc1_30  = max(d[1:30]),
      max_abs_pc31_50 = max(d[31:50]),
      hvg_shared      = length(intersect(a$hvg, b$hvg)),
      hvg_same_order  = identical(a$hvg, b$hvg))
  }
  message(sprintf("  seed %d done", s))
  list(rows = rbindlist(rows), detail = rbindlist(detail))
}

res <- parallel::mclapply(seeds, process_seed, mc.cores = max(1, N_CORES),
                          mc.preschedule = FALSE)
stop_if_failed(res)
# A worker killed for lack of memory returns NULL, not an error.
if (any(sapply(res, is.null))) stop("Task(s) lost (NULL result): seeds ",
                                    paste(seeds[sapply(res, is.null)], collapse = ", "))
out    <- rbindlist(lapply(res, `[[`, "rows"))
detail <- rbindlist(lapply(res, `[[`, "detail"))
out[, factor := factor(factor, levels = unique(pairs$factor))]

by_pair <- out[, .(n = .N,
                   ari1_annoy = sum(ari_annoy == 1), mean_ari_annoy = mean(ari_annoy),
                   min_ari_annoy = min(ari_annoy),
                   ari1_rann = sum(ari_rann == 1), min_ari_rann = min(ari_rann),
                   snn_identical_annoy = sum(snn_identical_annoy),
                   snn_identical_rann = sum(snn_identical_rann),
                   max_abs_pc1_30 = max(max_abs_pc1_30),
                   max_abs_pc31_50 = max(max_abs_pc31_50),
                   hvg_same_set = sum(hvg_shared == 2000),
                   hvg_min_shared = min(hvg_shared),
                   hvg_same_order = sum(hvg_same_order)),
               keyby = .(dataset, factor, ref, test)]
cat("\n--- Per pair (n seeds compared) ---\n")
print(by_pair, digits = 4)

absent <- pairs[!paste(ref, test) %in% paste(by_pair$ref, by_pair$test)]
if (nrow(absent) > 0) {
  cat("\nPairs with no runs to compare:\n")
  print(absent)
}

cat("\n--- Per factor ---\n")
print(out[, .(comparisons = .N, ari1_annoy = sum(ari_annoy == 1),
              ari1_rann = sum(ari_rann == 1),
              snn_identical_rann = sum(snn_identical_rann),
              min_ari_annoy = min(ari_annoy), min_ari_rann = min(ari_rann)),
          keyby = factor], digits = 4)
cat(sprintf("\nAll factors: ARI = 1 (Annoy) in %d/%d comparisons | (RANN) in %d/%d | exact SNN graph identical in %d/%d\n",
            sum(out$ari_annoy == 1), nrow(out), sum(out$ari_rann == 1), nrow(out),
            sum(out$snn_identical_rann), nrow(out)))

cat("\n--- Further metrics per factor (cells with a different label, cluster counts, drift detail) ---\n")
print(detail[, .(comparisons = .N,
                 max_n_diff_annoy = max(n_diff_annoy), max_n_diff_rann = max(n_diff_rann),
                 same_n_clusters_annoy = sum(n_cl_ref_annoy == n_cl_test_annoy),
                 same_n_clusters_rann = sum(n_cl_ref_rann == n_cl_test_rann),
                 pc_flipped_min = min(n_pc_flipped), pc_flipped_max = max(n_pc_flipped),
                 frob_pc1_30_max = max(frob_pc1_30), frob_pc31_50_max = max(frob_pc31_50)),
             keyby = .(factor = factor(factor, levels = unique(pairs$factor)))], digits = 3)
fwrite(detail,  csv_path(sprintf("large_dataset_factors_detail%s.csv", SUFFIX)))
fwrite(out,     csv_path(sprintf("large_dataset_factors%s.csv", SUFFIX)))
fwrite(by_pair, csv_path(sprintf("large_dataset_factors_by_pair%s.csv", SUFFIX)))
cat(sprintf("\nSaved large_dataset_factors{,_by_pair,_detail}%s.csv in %s\n", SUFFIX, CSV_DIR))
cat("Done.\n")
