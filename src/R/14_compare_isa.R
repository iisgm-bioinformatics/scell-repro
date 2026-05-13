#!/usr/bin/env Rscript
# =============================================================================
# 14_compare_isa.R — Compare results across CPU instruction sets (ISA)
# =============================================================================
# Uses MKL runs with forced SSE4.2, AVX2, AVX-512 to evaluate whether
# different SIMD instruction sets produce different clustering outcomes.
# Also compares numerical PCA differences and sign-flip patterns.
# =============================================================================

suppressPackageStartupMessages({
  library(jsonlite)
  library(data.table)
  library(Seurat)
})

source(here::here("src/R/paths.R"))

runs_dir <- RUNS_DIR
datasets <- DATASETS
seeds    <- SEEDS
isa_levels <- c("sse4_2", "avx2", "avx512")
ref_isa    <- "avx512"  # reference = native ISA of this CPU

# --- ARI ---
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

# --- Jaccard ---
jaccard <- function(a, b) {
  length(intersect(a, b)) / length(union(a, b))
}

# --- Label-aligned cell diff ---
align_and_count_diff <- function(cl1, cl2) {
  tab <- table(cl2, cl1)
  mapping <- colnames(tab)[apply(tab, 1, which.max)]
  names(mapping) <- rownames(tab)
  cl2_aligned <- mapping[cl2]
  sum(cl1 != cl2_aligned)
}

cat("=======================================================================\n")
cat("ISA (INSTRUCTION SET) EFFECT ANALYSIS\n")
cat("Comparing SSE4.2 vs AVX2 vs AVX-512 (MKL Docker, single-thread)\n")
cat("Reference ISA: AVX-512 (native to this CPU)\n")
cat("=======================================================================\n\n")

# =============================================================================
# Part 1: Clustering comparison
# =============================================================================
cat("=== PART 1: CLUSTERING AGREEMENT ===\n\n")

all_results <- list()

for (ds in datasets) {
  cat("---", toupper(ds), "---\n\n")

  for (test_isa in setdiff(isa_levels, ref_isa)) {
    ari_vals     <- numeric(0)
    n_diff_vals  <- numeric(0)
    jacc_vals    <- numeric(0)
    cluster_same <- 0
    missing      <- 0

    for (s in seeds) {
      sp <- sprintf("%03d", s)
      rid_ref  <- paste0(ds, "__docker_mkl-", ref_isa, "_t1_s", sp, "_v540")
      rid_test <- paste0(ds, "__docker_mkl-", test_isa, "_t1_s", sp, "_v540")

      rds_ref  <- file.path(runs_dir, rid_ref, paste0(rid_ref, ".rds"))
      rds_test <- file.path(runs_dir, rid_test, paste0(rid_test, ".rds"))
      mark_ref  <- file.path(runs_dir, rid_ref, paste0(rid_ref, "_markers.csv"))
      mark_test <- file.path(runs_dir, rid_test, paste0(rid_test, "_markers.csv"))

      if (!file.exists(rds_ref) || !file.exists(rds_test)) {
        missing <- missing + 1
        next
      }

      obj_ref  <- readRDS(rds_ref)
      obj_test <- readRDS(rds_test)

      cl_ref  <- as.character(obj_ref$seurat_clusters)
      cl_test <- as.character(obj_test$seurat_clusters)

      ari <- adjustedRandIndex(cl_ref, cl_test)
      nd  <- align_and_count_diff(cl_ref, cl_test)
      ari_vals    <- c(ari_vals, ari)
      n_diff_vals <- c(n_diff_vals, nd)

      if (identical(cl_ref, cl_test)) cluster_same <- cluster_same + 1

      # Marker Jaccard
      g_ref  <- unique(fread(mark_ref)$gene)
      g_test <- unique(fread(mark_test)$gene)
      jacc_vals <- c(jacc_vals, jaccard(g_ref, g_test))

      all_results[[length(all_results) + 1]] <- data.table(
        dataset = ds, seed = s, test_isa = test_isa,
        ari = ari, n_differ = nd, jaccard = jacc_vals[length(jacc_vals)]
      )

      rm(obj_ref, obj_test)
    }

    n_compared <- length(ari_vals)
    total_cells <- if (n_compared > 0) {
      sp1 <- sprintf("%03d", seeds[1])
      rid1 <- paste0(ds, "__docker_mkl-", ref_isa, "_t1_s", sp1, "_v540")
      ncol(readRDS(file.path(runs_dir, rid1, paste0(rid1, ".rds"))))
    } else 0

    cat(sprintf("  AVX-512 vs %s (%d seeds, %d missing):\n", toupper(test_isa), n_compared, missing))
    if (n_compared > 0) {
      cat(sprintf("    ARI:     mean=%.6f  min=%.6f  max=%.6f\n",
                  mean(ari_vals), min(ari_vals), max(ari_vals)))
      cat(sprintf("    Exact:   %d/%d seeds identical clusters\n", cluster_same, n_compared))
      cat(sprintf("    Cells:   mean=%.1f  max=%d differ (%.2f%% of %d)\n",
                  mean(n_diff_vals), max(n_diff_vals),
                  100 * max(n_diff_vals) / max(total_cells, 1), total_cells))
      cat(sprintf("    Jaccard: mean=%.4f  min=%.4f\n", mean(jacc_vals), min(jacc_vals)))
    }
    cat("\n")
    gc(verbose = FALSE)
  }
}

# =============================================================================
# Part 2: Numerical PCA comparison
# =============================================================================
cat("=== PART 2: NUMERICAL PCA DIFFERENCES ===\n\n")

for (ds in datasets) {
  cat("---", toupper(ds), "(seed 001) ---\n")

  sp <- "001"
  pca_list <- list()

  for (isa in isa_levels) {
    rid <- paste0(ds, "__docker_mkl-", isa, "_t1_s", sp, "_v540")
    rds <- file.path(runs_dir, rid, paste0(rid, ".rds"))
    if (!file.exists(rds)) {
      cat("  MISSING:", rid, "\n")
      next
    }
    obj <- readRDS(rds)
    pca_list[[isa]] <- Embeddings(obj, "pca")
    rm(obj); gc(verbose = FALSE)
  }

  for (test_isa in setdiff(names(pca_list), ref_isa)) {
    if (is.null(pca_list[[ref_isa]])) next

    pca_ref  <- pca_list[[ref_isa]]
    pca_test <- pca_list[[test_isa]]

    # Per-PC correlation to detect sign flips
    n_pcs <- ncol(pca_ref)
    cors <- sapply(1:n_pcs, function(pc) cor(pca_ref[,pc], pca_test[,pc]))
    n_flips <- sum(cors < -0.999)
    n_diff  <- sum(abs(cors) < 0.999)

    # After sign correction
    pca_corrected <- pca_test
    for (pc in 1:n_pcs) {
      if (cors[pc] < 0) pca_corrected[,pc] <- -pca_corrected[,pc]
    }
    diff <- pca_ref - pca_corrected

    cat(sprintf("\n  AVX-512 vs %s:\n", toupper(test_isa)))
    cat(sprintf("    Sign-flipped PCs:     %d / %d\n", n_flips, n_pcs))
    cat(sprintf("    Non-trivially diff:   %d / %d\n", n_diff, n_pcs))
    cat(sprintf("    After sign correction:\n"))
    cat(sprintf("      Max absolute diff:  %.2e\n", max(abs(diff))))
    cat(sprintf("      Mean absolute diff: %.2e\n", mean(abs(diff))))
    cat(sprintf("      Frobenius norm:     %.6f\n", sqrt(sum(diff^2))))
    cat(sprintf("      Bit-identical:      %s\n", identical(pca_ref, pca_corrected)))

    # Which PCs have sign flips?
    if (n_flips > 0) {
      flipped_pcs <- which(cors < -0.999)
      cat(sprintf("      Flipped PCs: %s\n", paste(flipped_pcs, collapse=", ")))
    }
  }
  cat("\n")
}

# =============================================================================
# Part 3: KNN graph comparison
# =============================================================================
cat("=== PART 3: KNN GRAPH DISTANCE INVARIANCE ===\n\n")
cat("(Verifying that PCA differences don't affect neighbor distances)\n\n")

for (ds in datasets) {
  sp <- "001"

  obj_list <- list()
  for (isa in c(ref_isa, "sse4_2")) {
    rid <- paste0(ds, "__docker_mkl-", isa, "_t1_s", sp, "_v540")
    rds <- file.path(runs_dir, rid, paste0(rid, ".rds"))
    if (file.exists(rds)) obj_list[[isa]] <- readRDS(rds)
  }

  if (length(obj_list) == 2) {
    # Compare the SNN graphs
    snn_ref  <- obj_list[[ref_isa]]@graphs$RNA_snn
    snn_test <- obj_list[["sse4_2"]]@graphs$RNA_snn

    snn_identical <- identical(snn_ref, snn_test)

    # Also compare NN graphs
    nn_ref  <- obj_list[[ref_isa]]@graphs$RNA_nn
    nn_test <- obj_list[["sse4_2"]]@graphs$RNA_nn
    nn_identical <- identical(nn_ref, nn_test)

    cat(sprintf("  %s (seed 001, AVX-512 vs SSE4.2):\n", toupper(ds)))
    cat(sprintf("    KNN graph identical:  %s\n", nn_identical))
    cat(sprintf("    SNN graph identical:  %s\n", snn_identical))

    if (!snn_identical) {
      diff_entries <- sum(snn_ref != snn_test)
      total_entries <- length(snn_ref@x)
      cat(sprintf("    SNN entries differ:   %d / %d (%.4f%%)\n",
                  diff_entries, total_entries, 100 * diff_entries / total_entries))
    }
  }

  rm(obj_list); gc(verbose = FALSE)
}

# =============================================================================
# Summary
# =============================================================================
cat("\n=======================================================================\n")
cat("SUMMARY\n")
cat("=======================================================================\n\n")

if (length(all_results) > 0) {
  res_dt <- rbindlist(all_results)

  for (isa in setdiff(isa_levels, ref_isa)) {
    sub <- res_dt[test_isa == isa]
    cat(sprintf("AVX-512 vs %s (all datasets):\n", toupper(isa)))
    cat(sprintf("  ARI:     mean=%.6f  min=%.6f\n", mean(sub$ari), min(sub$ari)))
    cat(sprintf("  Exact:   %d/%d identical\n", sum(sub$n_differ == 0), nrow(sub)))
    cat(sprintf("  Jaccard: mean=%.4f  min=%.4f\n", mean(sub$jaccard), min(sub$jaccard)))
    cat("\n")
  }

  cat("For comparison — seed variability (from 12_compare_seeds_annoy.R):\n")
  cat("  pbmc5k ARI mean=0.9946, mouse_brain ARI mean=0.9179\n")

  # Persist per-pair results so the Annoy comparison count is CSV-traceable
  # (parallel to 15_compare_isa_exact.R writing isa_rann_results.csv).
  fwrite(res_dt, csv_path("isa_annoy_results.csv"))
  cat(sprintf("\nResults saved to: %s\n",
              csv_path("isa_annoy_results.csv")))
}

cat("\nDone.\n")
