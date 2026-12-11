#!/usr/bin/env Rscript
# =============================================================================
# 45_dims_biology.R — Is the biological read-out preserved across dims levels?
# =============================================================================
# The dims sweep (29_sensitivity_dims.R) asks whether two *environments* agree
# at a given dims level. This script asks a different question, in a single
# fixed environment: how much does the clustering itself — partition, cluster
# count, marker genes — change when dims changes? "Numerically safe" does not
# by itself mean "biologically equivalent".
#
# Design: Docker NETLIB single-thread runs, all 30 seeds, default Annoy back-end.
# Each stored object is reclustered at dims = 1:15, 1:20, 1:30, 1:40, 1:50
# (k.param, resolution, algorithm and seed as in the pipeline) and markers are
# recomputed with the pipeline's FindAllMarkers settings. dims = 1:30 is the
# reference level.
#
# Reported per dataset x seed x dims level (vs the 1:30 reference):
#   n_clusters          number of clusters
#   ari_vs_ref          ARI of the partition against dims = 1:30
#   marker_jaccard      Jaccard of the significant marker-gene sets
#   top10_jaccard       Jaccard of the union of top-10 markers per cluster
#   matched_cell_jacc   mean, over reference clusters, of the best cell-set
#                       Jaccard with any cluster at this level
#   matched_top10_frac  mean, over reference clusters, of the fraction of its
#                       top-10 markers found among the top-10 of its best match
#   canonical_found     how many of a fixed list of lineage markers are
#                       significant cluster markers at this level
#
# Fold changes (files of their own): every reference cluster is paired with its
# best-matching cluster at each level, and the log2 fold change of the genes
# that are significant markers of both is compared. Per dataset x seed x dims,
# pooled over the pairs of clusters: number of shared marker genes, Spearman
# and Pearson correlation of the two log2 fold changes, median and 90th
# percentile of their absolute difference; per pair of clusters, the same with
# the cell-set Jaccard of the pair. A fold change is computed against the rest
# of the cells of its own partition, so the two values of a gene are not
# computed against the same groups unless the partitions coincide.
#
# No reference cell-type annotation exists for these datasets, so agreement is
# measured between dims levels and against known lineage markers, not against
# ground truth.
#
# Parallelism: set SCELL_CORES (default 1) to process (dataset, seed) tasks
# concurrently.
#
# Outputs:
#   results/csv/dims_biology.csv            per dataset x seed x dims
#   results/csv/dims_biology_summary.csv    per dataset x dims (mean over seeds)
#   results/csv/dims_biology_canonical.csv  per dataset x seed x dims x gene
#   results/csv/dims_foldchange.csv           per dataset x seed x dims
#   results/csv/dims_foldchange_clusters.csv  per dataset x seed x dims x reference cluster
#   results/csv/dims_foldchange_summary.csv   per dataset x dims (mean over seeds)
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(yaml)
})

source(here::here("src/R/paths.R"))
source(here::here("src/R/utils/metrics.R"))

params   <- yaml::read_yaml(here::here("config", "experiment_params.yaml"))$pipeline
# Optional arguments: [dataset] one of the larger datasets (outputs with the
# suffix _<dataset>); [seeds] a comma-separated subset for a trial run (outputs
# with the further suffix _trial).
LARGE_ARG <- large_dataset_arg()
datasets <- if (is.null(LARGE_ARG)) DATASETS else LARGE_ARG
SUFFIX   <- if (is.null(LARGE_ARG)) "" else paste0("_", LARGE_ARG)
seeds    <- SEEDS
.arg <- commandArgs(trailingOnly = TRUE)
if (!is.null(LARGE_ARG) && length(.arg) >= 2) {
  seeds  <- as.integer(strsplit(.arg[2], ",")[[1]])
  SUFFIX <- paste0(SUFFIX, "_trial")
}
REF_DIMS <- params$neighbors$dims
N_CORES  <- as.integer(Sys.getenv("SCELL_CORES", "1"))

# Lineage markers commonly used to annotate each tissue.
CANONICAL <- list(
  pbmc5k  = c("CD3E", "CD4", "CD8A", "IL7R", "CCR7", "MS4A1", "CD79A", "CD14", "LYZ",
              "FCGR3A", "NKG7", "GNLY", "FCER1A", "PPBP", "LILRA4"),
  pbmc10k = c("CD3E", "CD4", "CD8A", "IL7R", "CCR7", "MS4A1", "CD79A", "CD14", "LYZ",
              "FCGR3A", "NKG7", "GNLY", "FCER1A", "PPBP", "LILRA4"),
  mouse_brain = c("Neurod2", "Neurod6", "Slc17a6", "Gad1", "Gad2", "Eomes", "Top2a",
                  "Sox2", "Hes5", "Aldoc", "Reln", "Olig2", "Cx3cr1", "Cldn5", "Tbr1"),
  heart_e18 = c("Tnnt2", "Myl7", "Myl2", "Nppa", "Pecam1", "Cdh5", "Col1a1", "Postn",
                "Upk3b", "Rgs5", "C1qa", "Hba-a1", "Top2a", "Npr3", "Tcf21")
)

CANONICAL$pbmc68k <- CANONICAL$pbmc10k      # same tissue, same lineage markers
# Lung and blood: 15 genes, each checked against the authors' annotation of the
# dataset (expressed in the annotated type or compartment and not across the others).
CANONICAL$lung65k <- c("EPCAM", "SFTPA1", "AGER", "KRT5", "MUC5B",       # epithelial
                       "CLDN5", "ACKR1", "GJA5",                        # endothelial
                       "COL1A2", "MYH11",                               # stromal
                       "PTPRC", "CD3E", "CD79A", "NKG7", "MARCO")       # immune
if (!all(datasets %in% names(CANONICAL)))
  stop("No lineage markers defined for: ", paste(setdiff(datasets, names(CANONICAL)), collapse = ", "))
jaccard <- function(a, b) length(intersect(a, b)) / length(union(a, b))

rds_for <- function(ds, s) {
  rid <- sprintf("%s__docker_netlib_t1_s%03d_v540", ds, s)
  run_rds(rid)
}

top10_by_cluster <- function(mk) {
  mk <- as.data.table(mk)[p_val_adj < 0.05]
  setorder(mk, cluster, -avg_log2FC)
  split(mk[, head(.SD, 10), by = cluster]$gene,
        mk[, head(.SD, 10), by = cluster]$cluster)
}

analyse_level <- function(obj, dm, seed) {
  obj <- FindNeighbors(obj, dims = 1:dm, k.param = params$neighbors$k_param, verbose = FALSE)
  obj <- FindClusters(obj, resolution = params$clusters$resolution,
                      algorithm = params$clusters$algorithm,
                      random.seed = seed, verbose = FALSE)
  mk <- FindAllMarkers(obj,
                       only.pos        = params$markers$only_pos,
                       min.pct         = params$markers$min_pct,
                       logfc.threshold = params$markers$logfc_threshold,
                       test.use        = params$markers$test_use,
                       base            = params$markers$base,
                       random.seed     = seed, verbose = FALSE)
  list(clusters = setNames(as.character(obj$seurat_clusters), colnames(obj)),
       markers  = mk)
}

# log2 fold change of the significant markers of one cluster, by gene
sig_fc <- function(mk, cl) {
  m <- mk[mk$cluster == cl & mk$p_val_adj < 0.05, c("gene", "avg_log2FC")]
  setNames(m$avg_log2FC, m$gene)
}
cor_or_na <- function(x, y, method)
  if (length(x) >= 3 && sd(x) > 0 && sd(y) > 0) cor(x, y, method = method) else NA_real_

process_task <- function(ds, s) {
  rows <- list(); canon <- list(); fc_rows <- list(); fc_clu <- list()
  {
    obj <- readRDS(rds_for(ds, s))
    lev <- lapply(DIMS_READOUT_LEVELS, function(dm) analyse_level(obj, dm, s))
    names(lev) <- DIMS_READOUT_LEVELS
    genes_in_data <- rownames(obj)
    rm(obj); gc(verbose = FALSE)

    ref      <- lev[[as.character(REF_DIMS)]]
    ref_sig  <- unique(ref$markers$gene[ref$markers$p_val_adj < 0.05])
    ref_top  <- top10_by_cluster(ref$markers)
    ref_cells <- split(names(ref$clusters), ref$clusters)

    for (dm in DIMS_READOUT_LEVELS) {
      cur     <- lev[[as.character(dm)]]
      cur_sig <- unique(cur$markers$gene[cur$markers$p_val_adj < 0.05])
      cur_top <- top10_by_cluster(cur$markers)
      cur_cells <- split(names(cur$clusters), cur$clusters)

      # Best-matching cluster at this level for every reference cluster
      match <- lapply(names(ref_cells), function(rc) {
        jj <- sapply(cur_cells, function(cc) jaccard(ref_cells[[rc]], cc))
        best <- names(jj)[which.max(jj)]
        c(cell_jacc = max(jj),
          top10_frac = if (length(ref_top[[rc]]) == 0) NA_real_ else
            length(intersect(ref_top[[rc]], cur_top[[best]])) / length(ref_top[[rc]]))
      })
      match <- do.call(rbind, match)

      # Fold changes of the markers shared by each reference cluster and its match
      fc_pairs <- lapply(names(ref_cells), function(rc) {
        jj   <- sapply(cur_cells, function(cc) jaccard(ref_cells[[rc]], cc))
        best <- names(jj)[which.max(jj)]
        a <- sig_fc(ref$markers, rc); b <- sig_fc(cur$markers, best)
        g <- intersect(names(a), names(b))
        list(clu = data.table(dataset = ds, seed = s, dims = dm, ref_cluster = rc,
                              matched_cluster = best, cell_jacc = max(jj),
                              n_markers_ref = length(a), n_markers_matched = length(b),
                              n_shared = length(g),
                              fc_spearman = cor_or_na(a[g], b[g], "spearman"),
                              fc_pearson  = cor_or_na(a[g], b[g], "pearson"),
                              fc_median_absdiff = if (length(g)) median(abs(a[g] - b[g])) else NA_real_),
             a = unname(a[g]), b = unname(b[g]))
      })
      fa <- unlist(lapply(fc_pairs, `[[`, "a")); fb <- unlist(lapply(fc_pairs, `[[`, "b"))
      fc_clu[[length(fc_clu) + 1]] <- rbindlist(lapply(fc_pairs, `[[`, "clu"))
      fc_rows[[length(fc_rows) + 1]] <- data.table(
        dataset = ds, seed = s, dims = dm,
        n_ref_clusters    = length(ref_cells),
        n_shared_markers  = length(fa),
        frac_ref_markers_shared = length(fa) / sum(sapply(names(ref_cells), function(rc) length(sig_fc(ref$markers, rc)))),
        fc_spearman       = cor_or_na(fa, fb, "spearman"),
        fc_pearson        = cor_or_na(fa, fb, "pearson"),
        fc_median_absdiff = median(abs(fa - fb)),
        fc_p90_absdiff    = unname(quantile(abs(fa - fb), 0.9)),
        fc_max_absdiff    = max(abs(fa - fb)))

      canon_hit <- CANONICAL[[ds]] %in% cur_sig
      rows[[length(rows) + 1]] <- data.table(
        dataset = ds, seed = s, dims = dm,
        n_clusters         = length(cur_cells),
        ari_vs_ref         = adjustedRandIndex(ref$clusters, cur$clusters[names(ref$clusters)]),
        n_markers          = length(cur_sig),
        marker_jaccard     = jaccard(ref_sig, cur_sig),
        top10_jaccard      = jaccard(unique(unlist(ref_top)), unique(unlist(cur_top))),
        matched_cell_jacc  = mean(match[, "cell_jacc"]),
        min_cell_jacc      = min(match[, "cell_jacc"]),
        matched_top10_frac = mean(match[, "top10_frac"], na.rm = TRUE),
        canonical_found    = sum(canon_hit),
        canonical_total    = length(canon_hit))
      canon[[length(canon) + 1]] <- data.table(
        dataset = ds, seed = s, dims = dm, gene = CANONICAL[[ds]],
        in_data = CANONICAL[[ds]] %in% genes_in_data,
        is_marker = canon_hit)
    }
    message(sprintf("[%s] seed %d done", ds, s))
  }
  list(rows = rbindlist(rows), canon = rbindlist(canon),
       fc = rbindlist(fc_rows), fc_clu = rbindlist(fc_clu))
}

cat("=======================================================================\n")
cat("BIOLOGICAL READ-OUT ACROSS dims LEVELS (fixed environment)\n")
cat("=======================================================================\n")
cat("Runs: Docker NETLIB t1, Annoy | seeds ", paste(range(seeds), collapse = "-"),
    " | dims levels: ", paste(DIMS_READOUT_LEVELS, collapse = ", "),
    " | reference dims = 1:", REF_DIMS, "\n\n", sep = "")

tasks <- CJ(ds = datasets, s = seeds, sorted = FALSE)
res <- parallel::mclapply(seq_len(nrow(tasks)),
                          function(i) process_task(tasks$ds[i], tasks$s[i]),
                          mc.cores = max(1, N_CORES), mc.preschedule = FALSE)
stop_if_failed(res)
# A worker killed for lack of memory returns NULL, not an error.
if (any(sapply(res, is.null))) stop("Task(s) lost (NULL result): ",
  paste(sprintf("%s seed %d", tasks$ds, tasks$s)[sapply(res, is.null)], collapse = ", "))
out   <- rbindlist(lapply(res, `[[`, "rows"))
canon <- rbindlist(lapply(res, `[[`, "canon"))
out[, dataset := factor(dataset, levels = datasets)]

summ <- out[, .(n_seeds = .N,
                n_clusters_range = paste(range(n_clusters), collapse = "-"),
                ari_vs_ref_mean  = mean(ari_vs_ref),
                ari_vs_ref_min   = min(ari_vs_ref),
                marker_jaccard   = mean(marker_jaccard),
                top10_jaccard    = mean(top10_jaccard),
                matched_cell_jacc  = mean(matched_cell_jacc),
                min_cell_jacc      = min(min_cell_jacc),
                matched_top10_frac = mean(matched_top10_frac),
                canonical_found  = paste(range(canonical_found), collapse = "-"),
                canonical_total  = canonical_total[1]),
            keyby = .(dataset, dims)]

cat("Per dataset x dims (mean over seeds; reference = dims 1:", REF_DIMS, "):\n", sep = "")
print(summ, digits = 3)

cat("\nCanonical markers never recovered as a cluster marker at some level:\n")
miss <- canon[, .(found_in = sum(is_marker), n = .N), by = .(dataset, dims, gene)][found_in < n]
if (nrow(miss)) print(miss) else cat("  none\n")

fwrite(out,   csv_path(sprintf("dims_biology%s.csv", SUFFIX)))
fwrite(summ,  csv_path(sprintf("dims_biology_summary%s.csv", SUFFIX)))
fwrite(canon, csv_path(sprintf("dims_biology_canonical%s.csv", SUFFIX)))
cat("\nSaved dims_biology{,_summary,_canonical}.csv in", CSV_DIR, "\n")

# --- fold changes of shared markers between matched clusters -----------------
fc     <- rbindlist(lapply(res, `[[`, "fc"))
fc_clu <- rbindlist(lapply(res, `[[`, "fc_clu"))
fc[, dataset := factor(dataset, levels = datasets)]
fc_summ <- fc[, .(n_seeds = .N,
                  n_shared_markers  = mean(n_shared_markers),
                  frac_ref_markers_shared = mean(frac_ref_markers_shared),
                  fc_spearman_mean  = mean(fc_spearman),
                  fc_spearman_min   = min(fc_spearman),
                  fc_pearson_mean   = mean(fc_pearson),
                  fc_pearson_min    = min(fc_pearson),
                  fc_median_absdiff = mean(fc_median_absdiff),
                  fc_p90_absdiff    = mean(fc_p90_absdiff),
                  fc_max_absdiff    = max(fc_max_absdiff)),
              keyby = .(dataset, dims)]
cat("\nFold changes of the markers shared by matched clusters (log2; pooled over the\n",
    "pairs of clusters of a run, then mean over seeds; reference = dims 1:", REF_DIMS, "):\n", sep = "")
print(fc_summ, digits = 3)

# by how well the two clusters of a pair coincide
fc_clu[, match_class := cut(cell_jacc, c(0, 0.5, 0.8, 0.95, 1), include.lowest = TRUE)]
cat("\nPer pair of clusters, by cell-set Jaccard of the pair (levels other than the reference):\n")
print(fc_clu[dims != REF_DIMS,
             .(n_pairs = .N, n_shared = mean(n_shared),
               fc_spearman = mean(fc_spearman, na.rm = TRUE),
               fc_pearson  = mean(fc_pearson, na.rm = TRUE),
               fc_median_absdiff = mean(fc_median_absdiff, na.rm = TRUE)),
             keyby = .(dataset, match_class)], digits = 3)

fwrite(fc,      csv_path(sprintf("dims_foldchange%s.csv", SUFFIX)))
fwrite(fc_clu[, !"match_class"], csv_path(sprintf("dims_foldchange_clusters%s.csv", SUFFIX)))
fwrite(fc_summ, csv_path(sprintf("dims_foldchange_summary%s.csv", SUFFIX)))
cat("\nSaved dims_foldchange{,_clusters,_summary}.csv in", CSV_DIR, "\n")
cat("Done.\n")
