#!/usr/bin/env Rscript
# =============================================================================
# 56_large_dataset_seed_frob_annoy.R — three analyses of the full-grid datasets
# repeated on a dataset above 50k cells, from its stored runs
# =============================================================================
# Part A  (as 22_compare_seeds_exact.R) seed 1 against seeds 2-30 in the MKL
#         container, with the stored clustering (Annoy) and with an exact-RANN
#         reclustering at the dims of the pipeline; identity of the exact
#         neighbour graph across seeds.
# Part B  (as 21_compare_blas_pca_drift.R) sign-aligned Frobenius distance and
#         largest absolute difference between the PCA embeddings of each pair
#         of BLAS libraries, per seed, over the 50 stored components.
# Part C  (as 38_dims50_annoy.R) reclustering at dims = 1:50 with Annoy for
#         the BLAS, instruction-set and kernel pairs of 55_large_dataset_dims.R,
#         which holds the same comparison with RANN.
#
# The pipeline is not rerun. One task per seed loads each stored run once.
#
# Usage: Rscript src/R/56_large_dataset_seed_frob_annoy.R [dataset]
#   default dataset: pbmc68k; also lung65k. Output files of a non-default
#   dataset carry the suffix _<dataset>. Parallelism: SCELL_CORES.
#
# Outputs (results/csv/):
#   large_dataset_seeds_annoy_vs_rann.csv   per seed (columns of seeds_annoy_vs_rann.csv)
#   large_dataset_blas_pca_drift.csv        per seed x BLAS pair (columns of blas_pca_drift.csv,
#                                           plus hvg_shared)
#   large_dataset_dims50_annoy.csv          per seed x pair (columns of
#                                           sensitivity_dims_annoy_ari.csv, plus hvg_shared)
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
REF_SEED  <- 1
SEED_ARM  <- "mkl"      # as in 22_compare_seeds_exact.R
DIMS_TAIL <- 50

# Settings are written as in the run identifiers: docker_<setting>_t1.
pairs <- rbindlist(list(
  data.table(factor = "BLAS", ref = c("mkl", "mkl", "openblas"),
             test = c("netlib", "openblas", "netlib")),
  data.table(factor = "ISA", ref = "mkl", test = c("mkl-sse4_2", "mkl-avx2")),
  data.table(factor = "Coretype", ref = "openblas",
             test = sprintf("openblas_%s", c("prescott", "nehalem", "haswell", "zen")))))
arms       <- unique(c(pairs$ref, pairs$test))
blas_pairs <- combn(BLAS_LIBS, 2, simplify = FALSE)

rds_for <- function(arm, s) run_rds(sprintf("%s__docker_%s_t1_s%03d_v540", ds, arm, s))

cat("=======================================================================\n")
cat("SEED FLOOR (ANNOY / RANN), FROBENIUS DRIFT AND ANNOY AT dims = 1:50:", ds, "\n")
cat("=======================================================================\n")
have <- sapply(arms, function(a) sum(file.exists(sapply(seeds, function(s) rds_for(a, s)))))
cat("Runs found per setting (of", length(seeds), "seeds):\n")
print(data.table(setting = names(have), runs = unname(have)))
if (any(have < length(seeds))) stop("Stored runs missing for ", ds)

# Checksum of a sparse neighbour graph (indices and values), to compare graphs
# between tasks without holding them.
graph_md5 <- function(g) digest::digest(list(dim(g), g@i, g@p, g@x), algo = "md5")

process_seed <- function(s) {
  emb <- list(); tail_cl <- list(); hvg <- list(); seed_part <- NULL
  for (arm in arms) {
    obj <- readRDS(rds_for(arm, s))
    hvg[[arm]] <- VariableFeatures(obj)
    if (arm %in% BLAS_LIBS) emb[[arm]] <- Embeddings(obj, "pca")
    if (arm == SEED_ARM) {
      x <- recluster(obj, s)                       # RANN, dims of the pipeline
      seed_part <- list(annoy = as.character(obj$seurat_clusters),
                        rann  = as.character(x$seurat_clusters),
                        knn   = graph_md5(x@graphs$RNA_nn))
      rm(x)
    }
    tail_cl[[arm]] <- as.character(
      recluster(obj, s, dims = DIMS_TAIL, nn.method = "annoy")$seurat_clusters)
    rm(obj); gc(verbose = FALSE)
  }

  frob <- rbindlist(lapply(blas_pairs, function(bp) {
    ea <- emb[[bp[1]]]; eb <- emb[[bp[2]]]
    signs <- pc_signs(ea, eb)
    eb_al <- sweep(eb, 2, signs, "*")
    data.table(dataset = ds, seed = s, blas1 = bp[1], blas2 = bp[2],
               raw_max = max(abs(ea - eb)),
               aligned_max = max(abs(ea - eb_al)),
               aligned_frob = sqrt(sum((ea - eb_al)^2)),
               n_pc_flipped = sum(signs == -1),
               hvg_shared = length(intersect(hvg[[bp[1]]], hvg[[bp[2]]])))
  }))

  tail <- rbindlist(lapply(seq_len(nrow(pairs)), function(i) {
    a <- tail_cl[[pairs$ref[i]]]; b <- tail_cl[[pairs$test[i]]]
    data.table(dataset = ds, factor = pairs$factor[i],
               ref_key = pairs$ref[i], test_key = pairs$test[i], seed = s,
               dims = DIMS_TAIL, ari = adjustedRandIndex(a, b),
               n_cl_ref = length(unique(a)), n_cl_test = length(unique(b)),
               hvg_shared = length(intersect(hvg[[pairs$ref[i]]], hvg[[pairs$test[i]]])))
  }))
  message(sprintf("  seed %d done", s))
  list(seed = s, seed_part = seed_part, frob = frob, tail = tail)
}

res <- parallel::mclapply(seeds, process_seed, mc.cores = max(1, N_CORES),
                          mc.preschedule = FALSE)
stop_if_failed(res)
# A worker killed for lack of memory returns NULL, not an error.
if (any(sapply(res, is.null))) stop("Task(s) lost (NULL result): seeds ",
                                    paste(seeds[sapply(res, is.null)], collapse = ", "))
names(res) <- sapply(res, function(r) r$seed)

# --- Part A: seed 1 against the other seeds ----------------------------------
align_and_count_diff <- function(cl1, cl2) {
  tab <- table(cl2, cl1)
  mapping <- colnames(tab)[apply(tab, 1, which.max)]
  names(mapping) <- rownames(tab)
  sum(cl1 != mapping[cl2])
}
ref <- res[[as.character(REF_SEED)]]$seed_part
seed_dt <- rbindlist(lapply(setdiff(seeds, REF_SEED), function(s) {
  x <- res[[as.character(s)]]$seed_part
  data.table(dataset = ds, seed = s,
             ari_annoy = adjustedRandIndex(ref$annoy, x$annoy),
             n_diff_annoy = align_and_count_diff(ref$annoy, x$annoy),
             ari_rann = adjustedRandIndex(ref$rann, x$rann),
             n_diff_rann = align_and_count_diff(ref$rann, x$rann),
             knn_identical = identical(ref$knn, x$knn))
}))
cat(sprintf("\n--- Part A: seed %d against the others, %s container (n = %d) ---\n",
            REF_SEED, SEED_ARM, nrow(seed_dt)))
print(seed_dt[, .(annoy_mean = mean(ari_annoy), annoy_min = min(ari_annoy),
                  rann_mean = mean(ari_rann), rann_min = min(ari_rann),
                  mean_diff_annoy_minus_rann = mean(ari_annoy - ari_rann),
                  knn_identical = sum(knn_identical))], digits = 4)

# --- Part B: Frobenius distance between BLAS libraries -----------------------
frob_dt <- rbindlist(lapply(res, `[[`, "frob"))
setorder(frob_dt, blas1, blas2, seed)
cat("\n--- Part B: PCA embeddings between BLAS libraries (50 components) ---\n")
print(frob_dt[, .(n = .N, frob_mean = mean(aligned_frob), frob_max = max(aligned_frob),
                  aligned_max = max(aligned_max),
                  flips_min = min(n_pc_flipped), flips_max = max(n_pc_flipped),
                  hvg_min_shared = min(hvg_shared)),
              keyby = .(blas1, blas2)], digits = 3)

# --- Part C: Annoy at dims = 1:50 ---------------------------------------------
tail_dt <- rbindlist(lapply(res, `[[`, "tail"))
tail_dt[, factor := factor(factor, levels = unique(pairs$factor))]
setorder(tail_dt, factor, ref_key, test_key, seed)
cat("\n--- Part C: Annoy at dims = 1:50, per pair ---\n")
print(tail_dt[, .(n = .N, ari1 = sum(ari == 1), mean_ari = mean(ari), min_ari = min(ari),
                  hvg_min_shared = min(hvg_shared)),
              keyby = .(factor, ref_key, test_key)], digits = 4)
cat("\n--- Part C: per factor ---\n")
print(tail_dt[, .(n = .N, ari1 = sum(ari == 1), mean_ari = mean(ari), min_ari = min(ari)),
              keyby = factor], digits = 4)
cat(sprintf("\nPooled: %d of %d comparisons with ARI = 1; mean %.4f, minimum %.4f\n",
            sum(tail_dt$ari == 1), nrow(tail_dt), mean(tail_dt$ari), min(tail_dt$ari)))

fwrite(seed_dt, csv_path(sprintf("large_dataset_seeds_annoy_vs_rann%s.csv", SUFFIX)))
fwrite(frob_dt, csv_path(sprintf("large_dataset_blas_pca_drift%s.csv", SUFFIX)))
fwrite(tail_dt, csv_path(sprintf("large_dataset_dims50_annoy%s.csv", SUFFIX)))
cat(sprintf("\nSaved large_dataset_{seeds_annoy_vs_rann,blas_pca_drift,dims50_annoy}%s.csv in %s\n",
            SUFFIX, CSV_DIR))
cat("Done.\n")
