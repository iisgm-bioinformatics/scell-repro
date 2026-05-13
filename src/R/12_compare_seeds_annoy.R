#!/usr/bin/env Rscript
# =============================================================================
# 12_compare_seeds_annoy.R — Evaluate variability across random seeds (Annoy)
# =============================================================================
# For a fixed BLAS (NETLIB Docker), compares all 30 seeds pairwise per dataset.
# Metrics: cluster count stability, ARI, marker overlap (Jaccard), PCA Frobenius.
# =============================================================================

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
  library(Seurat)
})

source(here::here("src/R/paths.R"))

# --- Config ---
runs_dir <- RUNS_DIR
blas     <- "netlib"
env      <- "docker"
datasets <- DATASETS
seeds    <- SEEDS

# --- ARI implementation ---
adjustedRandIndex <- function(x, y) {
  tab <- table(x, y)
  a <- sum(choose(tab, 2))
  b <- sum(choose(rowSums(tab), 2))
  c <- sum(choose(colSums(tab), 2))
  n <- sum(tab)
  d <- choose(n, 2)
  expected <- b * c / d
  max_val <- (b + c) / 2
  if (max_val == expected) return(1)
  (a - expected) / (max_val - expected)
}

# --- Jaccard for marker gene lists ---
jaccard <- function(a, b) {
  length(intersect(a, b)) / length(union(a, b))
}

# =============================================================================
cat("=======================================================================\n")
cat("SEED VARIABILITY ANALYSIS\n")
cat("Fixed: BLAS=NETLIB, env=docker, threads=1, Seurat 5.4.0\n")
cat("=======================================================================\n\n")

for (ds in datasets) {
  cat("===", toupper(ds), "===\n\n")

  # Load all 30 runs
  objects  <- list()
  meta_all <- list()
  markers_all <- list()

  for (s in seeds) {
    sp  <- sprintf("%03d", s)
    rid <- paste0(ds, "__", env, "_", blas, "_t1_s", sp, "_v540")
    rds_path  <- file.path(runs_dir, rid, paste0(rid, ".rds"))
    meta_path <- file.path(runs_dir, rid, paste0(rid, "_meta.json"))
    mark_path <- file.path(runs_dir, rid, paste0(rid, "_markers.csv"))

    if (!file.exists(rds_path)) {
      cat("  MISSING:", rid, "\n")
      next
    }

    objects[[sp]]  <- readRDS(rds_path)
    meta_all[[sp]] <- fromJSON(meta_path)
    markers_all[[sp]] <- fread(mark_path)
  }

  seed_ids <- names(objects)
  n <- length(seed_ids)
  cat("  Loaded:", n, "seeds\n\n")

  # --- 1. Cluster count variability ---
  cluster_counts <- sapply(seed_ids, function(sp) {
    length(unique(objects[[sp]]@meta.data$seurat_clusters))
  })
  cat("  CLUSTER COUNTS:\n")
  cat("    Range:", min(cluster_counts), "-", max(cluster_counts), "\n")
  cat("    Mean:", round(mean(cluster_counts), 1), " SD:", round(sd(cluster_counts), 2), "\n")
  cat("    Unique values:", paste(sort(unique(cluster_counts)), collapse = ", "), "\n")
  tab <- table(cluster_counts)
  for (i in seq_along(tab)) {
    cat("      k=", names(tab)[i], ": ", tab[i], "/", n, " seeds\n", sep = "")
  }
  cat("\n")

  # --- Helper: align labels by majority vote, then count real mismatches ---
  align_and_count_diff <- function(cl1, cl2) {
    # For each label in cl2, find the most common label in cl1
    tab <- table(cl2, cl1)
    mapping <- colnames(tab)[apply(tab, 1, which.max)]
    names(mapping) <- rownames(tab)
    cl2_aligned <- mapping[cl2]
    sum(cl1 != cl2_aligned)
  }

  # --- 2. Pairwise ARI ---
  pairs <- combn(seed_ids, 2, simplify = FALSE)
  ari_vals <- numeric(length(pairs))
  n_diff_vals <- numeric(length(pairs))

  for (i in seq_along(pairs)) {
    s1 <- pairs[[i]][1]
    s2 <- pairs[[i]][2]
    cl1 <- as.character(objects[[s1]]@meta.data$seurat_clusters)
    cl2 <- as.character(objects[[s2]]@meta.data$seurat_clusters)
    ari_vals[i] <- adjustedRandIndex(cl1, cl2)
    n_diff_vals[i] <- align_and_count_diff(cl1, cl2)
  }

  cat("  PAIRWISE ARI (", length(pairs), " pairs):\n", sep = "")
  cat("    Mean:   ", round(mean(ari_vals), 6), "\n")
  cat("    Median: ", round(median(ari_vals), 6), "\n")
  cat("    Min:    ", round(min(ari_vals), 6), "\n")
  cat("    Max:    ", round(max(ari_vals), 6), "\n")
  cat("    SD:     ", round(sd(ari_vals), 6), "\n")
  cat("    Exact matches (ARI=1): ", sum(ari_vals == 1), "/", length(pairs), "\n")

  total_cells <- ncol(objects[[seed_ids[1]]])
  cat("    Cells differing (label-aligned): mean=", round(mean(n_diff_vals), 1),
      " max=", max(n_diff_vals),
      " (", round(100 * max(n_diff_vals) / total_cells, 2), "% of ", total_cells, " cells)\n", sep = "")
  cat("\n")

  # --- 3. Marker gene overlap (Jaccard) ---
  # Top markers per seed (all significant)
  marker_genes <- lapply(seed_ids, function(sp) {
    unique(markers_all[[sp]]$gene)
  })
  names(marker_genes) <- seed_ids

  marker_counts <- sapply(marker_genes, length)
  cat("  MARKER GENES:\n")
  cat("    Count range: ", min(marker_counts), "-", max(marker_counts), "\n")
  cat("    Mean:", round(mean(marker_counts), 1), " SD:", round(sd(marker_counts), 1), "\n")

  # Pairwise Jaccard
  jacc_vals <- numeric(length(pairs))
  for (i in seq_along(pairs)) {
    s1 <- pairs[[i]][1]
    s2 <- pairs[[i]][2]
    jacc_vals[i] <- jaccard(marker_genes[[s1]], marker_genes[[s2]])
  }

  cat("    Pairwise Jaccard:\n")
  cat("      Mean:   ", round(mean(jacc_vals), 4), "\n")
  cat("      Min:    ", round(min(jacc_vals), 4), "\n")
  cat("      Max:    ", round(max(jacc_vals), 4), "\n")

  # Core markers (present in all 30 seeds)
  all_genes <- unique(unlist(marker_genes))
  gene_freq <- sapply(all_genes, function(g) {
    sum(sapply(marker_genes, function(mg) g %in% mg))
  })
  core_100  <- sum(gene_freq == n)
  core_90   <- sum(gene_freq >= 0.9 * n)
  core_50   <- sum(gene_freq >= 0.5 * n)

  cat("    Core markers (in all 30 seeds):  ", core_100, "/", length(all_genes), "\n")
  cat("    Stable markers (>=90% seeds):    ", core_90, "/", length(all_genes), "\n")
  cat("    Common markers (>=50% seeds):    ", core_50, "/", length(all_genes), "\n")
  cat("\n")

  # --- 4. PCA embedding comparison (vs seed 001 as reference) ---
  # Different irlba seeds converge to the same subspace but with different
  # per-component sign conventions. A raw Frobenius distance would be
  # dominated by sign flips, NOT by real numerical drift, and would inflate
  # by orders of magnitude. Align signs per component before measuring.
  ref_sp <- "001"
  ref_pca <- Embeddings(objects[[ref_sp]], "pca")

  frob_raw     <- numeric(0)
  frob_aligned <- numeric(0)
  max_abs      <- numeric(0)
  for (sp in seed_ids) {
    if (sp == ref_sp) next
    other_pca <- Embeddings(objects[[sp]], "pca")

    # Per-component sign alignment (cheapest fix that handles flips)
    signs <- sign(colSums(ref_pca * other_pca))
    signs[signs == 0] <- 1
    other_aligned <- sweep(other_pca, 2, signs, "*")

    frob_raw     <- c(frob_raw,     sqrt(sum((ref_pca - other_pca)^2)))
    frob_aligned <- c(frob_aligned, sqrt(sum((ref_pca - other_aligned)^2)))
    max_abs      <- c(max_abs,      max(abs(ref_pca - other_aligned)))
  }

  cat("  PCA EMBEDDING DRIFT (vs seed 001):\n")
  cat("    Frobenius (raw, sign-confounded):  mean=", round(mean(frob_raw), 2),
      " range=[", round(min(frob_raw), 2), ", ", round(max(frob_raw), 2), "]\n", sep = "")
  cat("    Frobenius (sign-aligned):          mean=", round(mean(frob_aligned), 4),
      " range=[", round(min(frob_aligned), 4), ", ", round(max(frob_aligned), 4), "]\n", sep = "")
  cat("    Max |Δ| (per-cell, per-PC):        mean=", format(mean(max_abs), digits = 3, scientific = TRUE),
      " max=", format(max(max_abs), digits = 3, scientific = TRUE), "\n", sep = "")
  cat("\n")

  # Clean up memory
  rm(objects, markers_all, marker_genes)
  gc(verbose = FALSE)
}

cat("=======================================================================\n")
cat("Done.\n")
