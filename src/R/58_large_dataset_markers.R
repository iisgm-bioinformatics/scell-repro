#!/usr/bin/env Rscript
# =============================================================================
# 58_large_dataset_markers.R — overlap of marker-gene sets on a dataset above
# 50k cells, from the marker tables stored by its runs
# =============================================================================
# The pipeline stores the table of significant markers of every run. For the
# four full-grid datasets their overlap is computed by 12_compare_seeds_annoy.R
# (all seed pairs), 13_compare_threading_annoy.R and 14_compare_isa.R (each
# setting against its reference). This script computes the same quantity, the
# Jaccard index of the sets of marker genes of two runs, on one of the two
# larger datasets:
#   Part F  each of the 13 pairs of the five factors (those of
#           53_large_dataset_factors.R), per seed;
#   Part S  all 435 seed pairs among the NETLIB-container runs, with the
#           number of cells whose label differs (as seeds_pairwise_annoy.csv).
# Nothing is rerun: the stored marker tables are read, and for Part S the
# labels of the 30 NETLIB runs. For each pair of Part F the script also records whether the two runs
# selected the same variable features (from large_dataset_factors*.csv).
#
# Usage: Rscript src/R/58_large_dataset_markers.R [dataset]
#   default dataset: pbmc68k; also lung65k. Output files of a non-default
#   dataset carry the suffix _<dataset>.
#
# Outputs (results/csv/):
#   large_dataset_marker_jaccard.csv         per seed x pair
#   large_dataset_marker_jaccard_seeds.csv   per seed pair (NETLIB container)
# =============================================================================

suppressPackageStartupMessages({library(SeuratObject); library(data.table)})
source(here::here("src/R/paths.R"))

# Cells whose label differs after matching every cluster of the second
# partition to the cluster of the first that holds most of its cells.
align_and_count_diff <- function(cl1, cl2) {
  tab <- table(cl2, cl1)
  mapping <- colnames(tab)[apply(tab, 1, which.max)]
  names(mapping) <- rownames(tab)
  sum(cl1 != mapping[cl2])
}

.arg   <- commandArgs(trailingOnly = TRUE)
ds     <- if (length(.arg) >= 1) .arg[1] else LARGE_DATASET
if (!ds %in% LARGE_DATASETS) stop("Unknown supplementary dataset: ", ds)
SUFFIX <- if (ds == LARGE_DATASET) "" else paste0("_", ds)
seeds  <- LARGE_DATASET_SEEDS
SEED_ARM <- "docker_netlib_t1"            # as in 12_compare_seeds_annoy.R

# Pairs and reference arms of 53_large_dataset_factors.R.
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
arms <- unique(c(pairs$ref, pairs$test, SEED_ARM))

markers_file <- function(arm, s) {
  rid <- sprintf("%s__%s_s%03d_v540", ds, arm, s)
  file.path(RUNS_DIR, rid, paste0(rid, "_markers.csv"))
}
jaccard <- function(a, b) length(intersect(a, b)) / length(union(a, b))

cat("=======================================================================\n")
cat("MARKER-GENE OVERLAP ON A LARGER DATASET:", ds, "\n")
cat("=======================================================================\n")
have <- sapply(arms, function(a) sum(file.exists(sapply(seeds, function(s) markers_file(a, s)))))
cat("Marker tables found per arm (of", length(seeds), "seeds):\n")
print(data.table(arm = names(have), tables = unname(have)))
if (any(have < length(seeds))) stop("Marker tables missing for ", ds)

# Sets of marker genes, one per arm and seed (as in 12, 13, 14: the genes of
# the stored table of significant markers).
genes <- lapply(setNames(arms, arms), function(a)
  lapply(setNames(seeds, seeds), function(s) unique(fread(markers_file(a, s))$gene)))

# --- Part F: the 13 pairs of the five factors --------------------------------
fac <- fread(csv_path(large_csv_name("large_dataset_factors", ds)))[
  , .(factor, ref, test, seed, hvg_shared)]
jf <- rbindlist(lapply(seq_len(nrow(pairs)), function(i) rbindlist(lapply(seeds, function(s) {
  a <- genes[[pairs$ref[i]]][[as.character(s)]]; b <- genes[[pairs$test[i]]][[as.character(s)]]
  data.table(dataset = ds, factor = pairs$factor[i], ref = pairs$ref[i], test = pairs$test[i],
             seed = s, jaccard = jaccard(a, b), n_ref = length(a), n_test = length(b))
}))))
jf <- merge(jf, fac, by = c("factor", "ref", "test", "seed"), all.x = TRUE, sort = FALSE)
if (anyNA(jf$hvg_shared)) stop("Pairs absent from the table of 53_large_dataset_factors.R")
setcolorder(jf, c("dataset", "factor", "ref", "test", "seed", "jaccard", "n_ref", "n_test", "hvg_shared"))
jf[, features := ifelse(hvg_shared == max(hvg_shared), "same", "different")]
cat("\n--- Part F: marker-gene Jaccard per pair (30 seeds) ---\n")
print(jf[, .(n = .N, identical = sum(jaccard == 1), mean = mean(jaccard), min = min(jaccard),
             hvg_shared_min = min(hvg_shared)),
         by = .(factor, ref, test)], digits = 4)
cat("\n--- Part F: by factor and by whether the variable features are the same ---\n")
print(jf[, .(n = .N, identical = sum(jaccard == 1), mean = mean(jaccard), min = min(jaccard)),
         by = .(factor, features)], digits = 4)
cat("\n--- Part F: pooled ---\n")
print(jf[, .(n = .N, identical = sum(jaccard == 1), mean = mean(jaccard), min = min(jaccard)),
         by = features], digits = 4)

# --- Part S: all seed pairs, NETLIB container ---------------------------------
g <- genes[[SEED_ARM]]
labels <- lapply(setNames(seeds, seeds), function(s) {
  rid <- sprintf("%s__%s_s%03d_v540", ds, SEED_ARM, s)
  as.character(readRDS(run_rds(rid))$seurat_clusters)
})
js <- rbindlist(lapply(combn(as.character(seeds), 2, simplify = FALSE), function(p)
  data.table(dataset = ds, seed_a = as.integer(p[1]), seed_b = as.integer(p[2]),
             jaccard = jaccard(g[[p[1]]], g[[p[2]]]),
             n_diff = align_and_count_diff(labels[[p[1]]], labels[[p[2]]]))))
core <- Reduce(intersect, g)
cat(sprintf("\n--- Part S: %d seed pairs, %s ---\n", nrow(js), SEED_ARM))
cat(sprintf("Pairwise Jaccard: mean %.4f, min %.4f, max %.4f\n",
            mean(js$jaccard), min(js$jaccard), max(js$jaccard)))
cat(sprintf("Cells with a different label: median %d, max %d (of %d)\n",
            as.integer(median(js$n_diff)), max(js$n_diff), length(labels[[1]])))
cat(sprintf("Marker genes per seed: %d to %d; present in all %d seeds: %d\n",
            min(lengths(g)), max(lengths(g)), length(g), length(core)))

fwrite(jf[, -"features"], csv_path(sprintf("large_dataset_marker_jaccard%s.csv", SUFFIX)))
fwrite(js, csv_path(sprintf("large_dataset_marker_jaccard_seeds%s.csv", SUFFIX)))
cat(sprintf("\nSaved large_dataset_marker_jaccard{,_seeds}%s.csv in %s\n", SUFFIX, CSV_DIR))
cat("Done.\n")
