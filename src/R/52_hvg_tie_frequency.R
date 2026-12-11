#!/usr/bin/env Rscript
# =============================================================================
# 52_hvg_tie_frequency.R — How often does a tie split the feature selection?
# =============================================================================
# On pbmc68k a group of genes with the same standardised variance straddles
# the cut-off of the 2,000 variable features, and one BLAS library selected 6
# different genes (48_hvg_selection_across_blas.R). This script asks how
# common that situation is in the six datasets of the study.
#
# Part 1  Full datasets (stored NETLIB seed-1 runs). Genes are ranked by
#         standardised variance as FindVariableFeatures does. A cut-off n is
#         "split by a tie" when the n-th and (n+1)-th genes have the same value
#         (difference below TIE_TOL). Reported: how many genes share their
#         value with another gene, the cut-offs between 500 and 5,000 that are
#         split by a tie, the smallest such cut-off, and how sparse the genes
#         at the pipeline cut-off (2,000) are.
# Part 2  Random subsamples of cells (workflows/run_hvg_ties.sh; 30 subsamples
#         per dataset and size, three BLAS libraries). Per subsample: is the
#         2,000 cut-off split by a tie, do the three libraries select the same
#         set, and in the same order?
#
# Outputs:
#   results/csv/hvg_tie_scan.csv          per dataset (Part 1)
#   results/csv/hvg_tie_subsamples.csv    per dataset x size x subsample
#   results/csv/hvg_tie_subsamples_by_size.csv
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

source(here::here("src/R/paths.R"))

NFEAT     <- yaml::read_yaml(here::here("config", "experiment_params.yaml"))$pipeline$variable_features$nfeatures
CUT_RANGE <- 500:5000
LIBS      <- BLAS_LIBS
N_CORES   <- as.integer(Sys.getenv("SCELL_CORES", "1"))

rds_for <- function(ds, bl, s) {
  rid <- sprintf("%s__docker_%s_t1_s%03d_v540", ds, bl, s)
  run_rds(rid)
}
# TRUE at position n when the n-th and (n+1)-th ranked genes are tied
split_by_tie <- function(sv_sorted) c(abs(diff(sv_sorted)) < TIE_TOL, FALSE)

cat("=======================================================================\n")
cat("FREQUENCY OF TIES AT THE VARIABLE-FEATURE CUT-OFF\n")
cat("=======================================================================\n")

# --- Part 1 ------------------------------------------------------------------
all_ds <- c(DATASETS, LARGE_DATASETS)
all_ds <- all_ds[file.exists(sapply(all_ds, rds_for, bl = "netlib", s = 1))]
scan <- rbindlist(lapply(all_ds, function(ds) {
  obj <- readRDS(rds_for(ds, "netlib", 1))
  hvf <- HVFInfo(obj)
  det <- Matrix::rowSums(GetAssayData(obj, layer = "counts") > 0)[rownames(hvf)]
  o   <- order(hvf$variance.standardized, decreasing = TRUE)
  sv  <- hvf$variance.standardized[o]; det <- det[o]
  spl <- split_by_tie(sv)
  in_tie <- spl | c(FALSE, head(spl, -1))
  rng <- CUT_RANGE[CUT_RANGE < length(sv)]
  cut_tied <- abs(sv - sv[NFEAT]) < TIE_TOL
  data.table(dataset = ds, n_cells = ncol(obj), n_genes = length(sv),
             median_umi_per_cell = median(obj$nCount_RNA),
             genes_detected_in_10_cells_or_fewer = sum(det <= 10),
             genes_in_a_tie = sum(in_tie),
             cutoffs_scanned = length(rng),
             cutoffs_split_by_tie = sum(spl[rng]),
             smallest_cutoff_split = if (any(spl[rng])) min(rng[spl[rng]]) else NA_integer_,
             std_var_at_cutoff = sv[NFEAT],
             split_at_pipeline_cutoff = spl[NFEAT],
             n_tied_at_cutoff = sum(cut_tied),
             median_cells_detected_at_cutoff = median(det[(NFEAT - 49):(NFEAT + 50)]),
             max_cells_detected_in_tie_at_cutoff = if (sum(cut_tied) > 1) max(det[cut_tied]) else NA_real_)
}))
cat("\n--- Part 1: full datasets (NETLIB ranking, seed-1 run) ---\n")
cat("genes_in_a_tie: genes whose standardised variance equals that of another gene\n")
cat(sprintf("cutoffs_split_by_tie: values of nfeatures in %d-%d whose last selected gene is tied\n",
            min(CUT_RANGE), max(CUT_RANGE)))
cat("with the first excluded one\n")
print(scan[, .(dataset, n_cells, n_genes, median_umi_per_cell,
               genes_detected_in_10_cells_or_fewer, genes_in_a_tie)], digits = 4)
print(scan[, .(dataset, cutoffs_scanned, cutoffs_split_by_tie,
               pct_split = round(100 * cutoffs_split_by_tie / cutoffs_scanned, 1),
               smallest_cutoff_split, split_at_pipeline_cutoff, n_tied_at_cutoff)], digits = 4)
print(scan[, .(dataset, std_var_at_cutoff, median_cells_detected_at_cutoff,
               max_cells_detected_in_tie_at_cutoff)], digits = 4)
fwrite(scan, csv_path("hvg_tie_scan.csv"))

# --- Part 2 ------------------------------------------------------------------
sub_dir <- file.path(RESULTS_DIR, "hvg_ties")
files <- list.files(sub_dir, pattern = "__netlib_s[0-9]+\\.rds$")
if (length(files) == 0) {
  cat("\nSKIP Part 2: no subsample runs in", sub_dir, "\n")
} else {
  key <- as.data.table(tstrsplit(sub("\\.rds$", "", files), "__", fixed = TRUE))
  setnames(key, c("dataset", "size", "tail"))
  key[, `:=`(size = as.integer(sub("^n", "", size)),
             seed = as.integer(sub("^netlib_s", "", tail)), tail = NULL)]
  one <- function(i) {
    ds <- key$dataset[i]; n <- key$size[i]; s <- key$seed[i]
    f <- file.path(sub_dir, sprintf("%s__n%d__%s_s%03d.rds", ds, n, LIBS, s))
    if (!all(file.exists(f))) return(NULL)
    r <- lapply(f, readRDS); names(r) <- LIBS
    sv <- sort(r$netlib$std_var, decreasing = TRUE)
    tied <- abs(sv - sv[NFEAT]) < TIE_TOL
    pairs <- combn(LIBS, 2, simplify = FALSE)
    shared <- sapply(pairs, function(p) length(intersect(r[[p[1]]]$hvg, r[[p[2]]]$hvg)))
    same_o <- sapply(pairs, function(p) identical(r[[p[1]]]$hvg, r[[p[2]]]$hvg))
    data.table(dataset = ds, size = n, seed = s, n_genes = r$netlib$n_genes,
               split_at_cutoff = split_by_tie(sv)[NFEAT],
               n_tied_at_cutoff = sum(tied),
               n_tied_excluded = sum(tied[-seq_len(NFEAT)]),
               min_shared = min(shared), same_set_all = all(shared == NFEAT),
               same_order_all = all(same_o),
               max_std_var_diff = max(sapply(pairs, function(p)
                 max(abs(r[[p[1]]]$std_var - r[[p[2]]]$std_var[names(r[[p[1]]]$std_var)])))))
  }
  res <- parallel::mclapply(seq_len(nrow(key)), one, mc.cores = max(1, N_CORES),
                            mc.preschedule = FALSE)
  stop_if_failed(res)
  sub <- rbindlist(res)
  sub[, dataset := factor(dataset, levels = all_ds)]
  ssum <- sub[, .(n_subsamples = .N,
                  n_genes_median = as.double(median(n_genes)),
                  cutoff_split_by_tie = sum(split_at_cutoff),
                  sets_differ_between_blas = sum(!same_set_all),
                  min_shared = min(min_shared),
                  order_differs_between_blas = sum(!same_order_all),
                  max_std_var_diff = max(max_std_var_diff)),
              keyby = .(dataset, size)]
  cat("\n--- Part 2: subsamples of cells, selection repeated under three BLAS ---\n")
  cat("cutoff_split_by_tie: subsamples whose 2,000th and 2,001st genes are tied (NETLIB)\n")
  cat("sets_differ_between_blas: subsamples in which the three libraries do not select\n")
  cat("the same 2,000 genes\n")
  print(ssum, digits = 3)
  cat("\nAgreement between the two columns (subsamples):\n")
  print(sub[, .N, keyby = .(split_at_cutoff, sets_differ = !same_set_all)])
  cat(sprintf("\nTOTAL: sets differ in %d of %d subsamples; cut-off split by a tie in %d\n",
              sum(!sub$same_set_all), nrow(sub), sum(sub$split_at_cutoff)))
  fwrite(sub,  csv_path("hvg_tie_subsamples.csv"))
  fwrite(ssum, csv_path("hvg_tie_subsamples_by_size.csv"))
}
cat("\nSaved hvg_tie_*.csv in", CSV_DIR, "\n")
cat("Done.\n")
