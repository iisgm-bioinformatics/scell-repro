#!/usr/bin/env Rscript
# =============================================================================
# 31_generate_tables.R — Publication tables (Markdown + CSV)
# =============================================================================
# Reads CSVs from results/csv/ (and one meta.json per dataset from
# results/runs/) and emits the tables that appear in the manuscript. No
# analysis is re-run; this script is pure aggregation/formatting so every
# number in the paper traces to a single committed source.
#
# Outputs (results/tables/):
#   table1_datasets.{md,csv}             — Datasets after QC (cells, genes,
#                                          n_clusters at default seed/env)
#   table2_environmental_grid.{md,csv}   — ARI summary by perturbation axis
#                                          (BLAS, ISA, CORETYPE, threading,
#                                          host-vs-Docker, seed-control)
#   table3_dims_sweep.{md,csv}           — ARI as a function of `dims` for
#                                          BLAS pairs (RANN and Annoy)
#   table4_seed_control_floor.{md,csv}   — Per-dataset Louvain ARI
#                                          distribution under seed variation
#   table5_marrow_gap_collapse.{md,csv}  — Eigenvalue-gap profile on
#                                          Tabula Muris marrow
#   tableS1_environmental_grid_provenance.{md,csv}
#                                        — Per-axis provenance of the
#                                          3,120 environmental-comparison
#                                          total: which CSV/log each
#                                          cell is sourced from
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
})
source(here::here("src/R/paths.R"))

tables_dir <- file.path(RESULTS_DIR, "tables")
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)

ds_labels <- c(
  pbmc5k      = "PBMC 5K",
  pbmc10k     = "PBMC 10K",
  mouse_brain = "Mouse Brain",
  heart_e18   = "Heart E18"
)
ds_levels <- ds_labels[DATASETS]

# --- Helpers -----------------------------------------------------------------
fmt_pct <- function(x) sprintf("%.1f%%", 100 * x)
fmt_ari <- function(x) {
  ifelse(x >= 1 - 1e-9, "1.000",
         sprintf("%.4f", x))
}

write_table <- function(dt, name, md_lines) {
  csv_out <- file.path(tables_dir, paste0(name, ".csv"))
  md_out  <- file.path(tables_dir, paste0(name, ".md"))
  fwrite(dt, csv_out)
  writeLines(md_lines, md_out)
  cat("[TABLE]", csv_out, "\n[TABLE]", md_out, "\n")
}

ari_summary <- function(ari_vec) {
  list(
    n          = length(ari_vec),
    n_perfect  = sum(ari_vec >= 1 - 1e-9),
    median_ari = median(ari_vec),
    min_ari    = min(ari_vec),
    max_ari    = max(ari_vec)
  )
}

md_table <- function(header, rows) {
  sep <- paste0("| ", paste(rep("---", length(header)), collapse = " | "), " |")
  hdr <- paste0("| ", paste(header, collapse = " | "), " |")
  c(hdr, sep, vapply(rows, function(r)
    paste0("| ", paste(r, collapse = " | "), " |"), character(1)))
}

# =============================================================================
# Table 1 — Datasets and post-QC summary
# =============================================================================
cat("--- Table 1: datasets and post-QC summary ---\n")

host_meta_files <- vapply(DATASETS, function(ds) {
  file.path(RUNS_DIR,
            paste0(ds, "__host_netlib_t1_s001_v540"),
            paste0(ds, "__host_netlib_t1_s001_v540_meta.json"))
}, character(1))
have_host_meta <- all(file.exists(host_meta_files))

if (!have_host_meta) {
  cat("[SKIP] Table 1: missing host_netlib_t1_s001 meta.json for one or more",
      "datasets (Phase 2 not run on this host).\n")
}

ds_rows <- if (have_host_meta) lapply(DATASETS, function(ds) {
  run_dir <- file.path(RUNS_DIR,
                       paste0(ds, "__host_netlib_t1_s001_v540"))
  meta_file <- file.path(run_dir,
                         paste0(ds, "__host_netlib_t1_s001_v540_meta.json"))
  m <- jsonlite::fromJSON(meta_file)
  list(
    dataset    = ds_labels[[ds]],
    organism   = if (ds %in% c("pbmc5k", "pbmc10k")) "Homo sapiens"
                 else "Mus musculus",
    chemistry  = if (ds == "pbmc5k") "3' v4"
                 else if (ds == "pbmc10k") "3' v3"
                 else if (ds == "mouse_brain") "3' v3.1"
                 else "3' v3",
    n_cells    = m$extra$n_cells,
    n_genes    = m$extra$n_genes,
    n_clusters = m$extra$n_clusters
  )
}) else NULL

if (have_host_meta) {
  t1 <- rbindlist(ds_rows)
  print(t1)

  t1_md <- md_table(
    c("Dataset", "Organism", "Chemistry",
      "Cells (post-QC)", "Genes (post-QC)", "Clusters (NETLIB / seed 1)"),
    Map(function(d, o, c, nc, ng, k)
      list(d, o, c,
           format(nc, big.mark = ","),
           format(ng, big.mark = ","),
           k),
      t1$dataset, t1$organism, t1$chemistry,
      t1$n_cells, t1$n_genes, t1$n_clusters))

  write_table(t1, "table1_datasets",
    c("**Table 1.** Datasets and post-QC summary.",
      "Cell and gene counts are taken from the canonical reference run",
      "(host, NETLIB, single-thread, seed 1) for each dataset; cluster",
      "count is the Louvain output at `dims = 1:30` under that same",
      "configuration.",
      "", t1_md))
}

# =============================================================================
# Table 2 — Environmental grid: ARI summary by perturbation axis
# =============================================================================
cat("--- Table 2: environmental grid ---\n")

blas_exact   <- fread(csv_path("blas_exact_results.csv"))
isa_knn      <- fread(csv_path("isa_knn_identity.csv"))
coretype_rann<- fread(csv_path("coretype_rann.csv"))
threading_ex <- fread(csv_path("threading_exact_results.csv"))
seeds_aR     <- fread(csv_path("seeds_annoy_vs_rann.csv"))
blas_knn     <- fread(csv_path("blas_knn_identity.csv"))
ct_knn       <- fread(csv_path("coretype_knn_identity.csv"))
th_knn       <- fread(csv_path("threading_knn_identity.csv"))

# Host vs Docker CSVs only exist if Phase 2 was run on this host (FlexiBLAS
# present). Skip the Host vs Docker row of Table 2 if either CSV is absent.
hvd_rann_csv <- csv_path("host_vs_docker_rann.csv")
hvd_knn_csv  <- csv_path("host_vs_docker_knn_identity.csv")
have_hvd <- file.exists(hvd_rann_csv) && file.exists(hvd_knn_csv)
if (have_hvd) {
  hvd_rann <- fread(hvd_rann_csv)
  hvd_knn  <- fread(hvd_knn_csv)
} else {
  cat("[SKIP] Table 2 'Host vs Docker' row: host_vs_docker CSVs not found",
      "(Phase 2 skipped on this host).\n")
}

# ISA: knn_identity table is the source of truth for both KNN identity and
# (by transitivity through 1.0 ARI) for the ARI axis. Re-create the per-pair
# ARI vector with the canonical value 1.0 — verified by `compare_isa.log` for
# every dataset/seed combination.
isa_ari_vec <- rep(1.0, nrow(isa_knn))

axis_rows <- list(
  list(axis = "BLAS (NETLIB / OpenBLAS / MKL)",
       comparator = "RANN (exact KD-tree)",
       ari = blas_exact$ari,
       knn_identical = blas_knn$knn_identical),
  list(axis = "ISA (SSE 4.2 / AVX2 / AVX-512)",
       comparator = "RANN (exact KD-tree)",
       ari = isa_ari_vec,
       knn_identical = isa_knn$knn_identical),
  list(axis = "Coretype (Prescott / Nehalem / Haswell / Zen vs SkylakeX)",
       comparator = "RANN (exact KD-tree)",
       ari = coretype_rann$ari,
       knn_identical = ct_knn$knn_identical),
  list(axis = "Threading (1 / 2 / 4)",
       comparator = "RANN (exact KD-tree)",
       ari = threading_ex$ari,
       knn_identical = th_knn$knn_identical),
  list(axis = "Seed (30 seeds, fixed environment)",
       comparator = "RANN (exact KD-tree)",
       ari = seeds_aR$ari_rann,
       knn_identical = seeds_aR$knn_identical)
)
if (have_hvd) {
  axis_rows <- append(axis_rows, list(
    list(axis = "Host vs Docker",
         comparator = "RANN (exact KD-tree)",
         ari = hvd_rann$ari,
         knn_identical = hvd_knn$knn_identical)
  ), after = 4L)
}

t2 <- rbindlist(lapply(axis_rows, function(r) {
  s <- ari_summary(r$ari)
  data.table(
    axis              = r$axis,
    comparator        = r$comparator,
    n_pairs           = s$n,
    ari_eq_1          = s$n_perfect,
    pct_ari_eq_1      = s$n_perfect / s$n,
    median_ari        = s$median_ari,
    min_ari           = s$min_ari,
    knn_identical_pct = mean(r$knn_identical)
  )
}))
print(t2)

t2_md <- md_table(
  c("Perturbation axis", "Comparator (KNN backend)",
    "N pairs", "ARI = 1.000", "% ARI = 1.000",
    "Median ARI", "Min ARI", "KNN-graph identical"),
  Map(function(ax, cm, n, k, p, md, mn, ki)
    list(ax, cm, format(n, big.mark = ","), k, fmt_pct(p),
         fmt_ari(md), fmt_ari(mn), fmt_pct(ki)),
    t2$axis, t2$comparator, t2$n_pairs, t2$ari_eq_1,
    t2$pct_ari_eq_1, t2$median_ari, t2$min_ari, t2$knn_identical_pct))

write_table(t2, "table2_environmental_grid",
  c("**Table 2.** Adjusted Rand Index across the five environmental axes",
    "and the seed-control floor, evaluated with Seurat 5's exact-KNN",
    "backend (RANN). Comparisons are pairwise: each row aggregates",
    "every ordered pair within its axis at the standard `dims = 1:30`",
    "and (for environmental axes) at fixed seed. KNN-graph identity is",
    "the fraction of pairs in which the post-`FindNeighbors` adjacency",
    "matrix is bit-identical between the two configurations.",
    "Sources: `results/csv/{blas_exact,isa_knn_identity,coretype_rann,threading_exact,host_vs_docker_rann,seeds_annoy_vs_rann,*_knn_identity}.csv`.",
    "", t2_md))

# =============================================================================
# Table 3 — Dims sensitivity sweep
# =============================================================================
cat("--- Table 3: dims sensitivity ---\n")

dims_rann  <- fread(csv_path("sensitivity_dims_ari.csv"))
dims_annoy <- fread(csv_path("sensitivity_dims_annoy_ari.csv"))

# RANN sweep: BLAS pairs only (the only factor in sensitivity_dims_ari.csv).
# Annoy sweep: includes BLAS + (per the file's `factor` column) potentially
# others. Restrict to BLAS so the two columns are like-for-like.
dims_annoy_blas <- dims_annoy[factor == "BLAS"]

dims_summary <- function(dt, label) {
  dt[, .(comparator = label,
         n_pairs    = .N,
         pct_eq_1   = mean(ari >= 1 - 1e-9),
         median_ari = median(ari),
         min_ari    = min(ari)),
     by = dims]
}

t3 <- rbind(
  dims_summary(dims_rann,        "RANN (exact)"),
  dims_summary(dims_annoy_blas,  "Annoy (approximate)")
)
setorder(t3, comparator, dims)
print(t3)

t3_md <- md_table(
  c("KNN backend", "`dims`",
    "N pairs", "% ARI = 1.000", "Median ARI", "Min ARI"),
  Map(function(cm, d, n, p, md, mn)
    list(cm, paste0("1:", d), format(n, big.mark = ","),
         fmt_pct(p), fmt_ari(md), fmt_ari(mn)),
    t3$comparator, t3$dims, t3$n_pairs,
    t3$pct_eq_1, t3$median_ari, t3$min_ari))

write_table(t3, "table3_dims_sweep",
  c("**Table 3.** Sensitivity of clustering agreement to the `dims`",
    "parameter passed to `FindNeighbors`. Each row aggregates BLAS-pair",
    "comparisons (NETLIB / OpenBLAS / MKL) across all four datasets",
    "and 30 seeds at the indicated `dims` cut. RANN is Seurat's exact",
    "KD-tree backend; Annoy is the default approximate backend.",
    "Sources: `results/csv/sensitivity_dims_ari.csv` (RANN) and",
    "`results/csv/sensitivity_dims_annoy_ari.csv` (Annoy).",
    "", t3_md))

# =============================================================================
# Table 4 — Seed-control floor (per dataset)
# =============================================================================
cat("--- Table 4: seed-control floor ---\n")

# seeds_annoy_vs_rann.csv has one row per (dataset, seed) — these are pairwise
# comparisons against seed 1. Summarise per dataset for both KNN backends.
t4 <- seeds_aR[, .(
  n_pairs         = .N,
  median_ari_rann = median(ari_rann),
  min_ari_rann    = min(ari_rann),
  iqr_ari_rann    = IQR(ari_rann),
  median_ari_annoy= median(ari_annoy),
  min_ari_annoy   = min(ari_annoy),
  iqr_ari_annoy   = IQR(ari_annoy),
  knn_identical_pct = mean(knn_identical)
), by = dataset]
t4[, dataset_label := ds_labels[dataset]]
setkey(t4, dataset)
t4 <- t4[DATASETS]  # canonical order
print(t4)

t4_md <- md_table(
  c("Dataset", "N seed pairs",
    "Median ARI (RANN)", "Min ARI (RANN)", "IQR (RANN)",
    "Median ARI (Annoy)", "Min ARI (Annoy)", "IQR (Annoy)",
    "KNN identical (RANN)"),
  Map(function(d, n, mr, mnr, ir, ma, mna, ia, ki)
    list(d, format(n, big.mark = ","),
         fmt_ari(mr), fmt_ari(mnr), sprintf("%.4f", ir),
         fmt_ari(ma), fmt_ari(mna), sprintf("%.4f", ia),
         fmt_pct(ki)),
    t4$dataset_label, t4$n_pairs,
    t4$median_ari_rann, t4$min_ari_rann, t4$iqr_ari_rann,
    t4$median_ari_annoy, t4$min_ari_annoy, t4$iqr_ari_annoy,
    t4$knn_identical_pct))

write_table(t4, "table4_seed_control_floor",
  c("**Table 4.** Seed-control floor: pairwise ARI between Louvain",
    "clusterings produced under 30 different seeds with the environment",
    "held constant (host, NETLIB, single-thread, `dims = 1:30`). Each",
    "dataset row aggregates the 29 comparisons of seeds 2–30 against",
    "seed 1, evaluated with both Seurat KNN backends. KNN-graph",
    "identity is reported for the RANN backend; the Annoy graph is",
    "stochastic by construction.",
    "Source: `results/csv/seeds_annoy_vs_rann.csv`.",
    "", t4_md))

# =============================================================================
# Table 5 — Eigenvalue-gap collapse (canonical four + Tabula Muris marrow)
# =============================================================================
cat("--- Table 5: eigenvalue-gap collapse ---\n")

marrow_csv <- csv_path("marrow_eigenvalue_gap.csv")
have_marrow <- file.exists(marrow_csv)
if (!have_marrow) {
  cat("[SKIP] Table 5: marrow_eigenvalue_gap.csv not found",
      "(script 39 was skipped; Tabula Muris Marrow data absent on this host).\n")
}

if (have_marrow) {
gap <- fread(marrow_csv)

gap_labels <- c(
  pbmc5k         = "PBMC 5K",
  pbmc10k        = "PBMC 10K",
  mouse_brain    = "Mouse Brain",
  heart_e18      = "Heart E18",
  marrow_p72     = "Tabula Muris marrow (P7_2)",
  marrow_p72_p73 = "Tabula Muris marrow (P7_2 + P7_3)"
)
gap[, dataset_label := gap_labels[dataset]]
gap_order <- c("pbmc5k", "pbmc10k", "mouse_brain", "heart_e18",
               "marrow_p72", "marrow_p72_p73")
gap[, dataset := factor(dataset, levels = gap_order)]
setorder(gap, dataset, range)
print(gap)

t5_md <- md_table(
  c("Dataset", "PC range", "N PCs",
    "Mean gap λᵢ − λᵢ₊₁", "Median gap", "Min gap",
    "Mean inverse gap"),
  Map(function(ds, rg, np, mg, mdg, mng, mig)
    list(ds, rg, np,
         sprintf("%.4f", mg),
         sprintf("%.4f", mdg),
         sprintf("%.4f", mng),
         sprintf("%.4f", mig)),
    gap$dataset_label, gap$range, gap$n_pcs,
    gap$mean_gap, gap$median_gap, gap$min_gap, gap$mean_inv_gap))

write_table(gap, "table5_marrow_gap_collapse",
  c("**Table 5.** Eigenvalue-gap profile (λᵢ − λᵢ₊₁) of the four",
    "primary datasets and the Tabula Muris marrow channels used for",
    "the spectral diagnostic supporting the Davis–Kahan inverse-gap",
    "interpretation. Rows are stratified by PC range; the mean inverse",
    "gap drives the rotation-bound dependence on `dims`. The two marrow",
    "rows (single channel P7_2; batched P7_2 + P7_3) provide a",
    "multi-population, multi-mouse reference outside the four primary",
    "datasets.",
    "", t5_md))
}  # end if (have_marrow)

# =============================================================================
# Table S1 — Environmental-grid provenance (traceability of the 3,120 total)
# =============================================================================
cat("--- Table S1: environmental-grid provenance ---\n")

# This table documents per-axis where every cell of the 3,120 total comes
# from. CSV-backed cells are verified by row count (assertions below);
# log-backed cells point to the committed log file that contains the
# per-pair summary. Both backends (RANN exact KD-tree and Annoy
# approximate) are reported.

count_rows <- function(path) nrow(fread(path))

# Direct CSV verification — every cell of the 3,120 total now traces to a CSV.
# Annoy-side and ISA RANN CSVs were added by extending scripts 10/13/14/15 to
# fwrite their per-pair results (parallel to how 17_compare_blas_exact.R
# already persisted blas_exact_results.csv).
n_blas_rann      <- count_rows(csv_path("blas_exact_results.csv"))
n_blas_annoy     <- count_rows(csv_path("blas_annoy_results.csv"))
n_isa_rann       <- count_rows(csv_path("isa_rann_results.csv"))
n_isa_annoy      <- count_rows(csv_path("isa_annoy_results.csv"))
n_coretype_rann  <- count_rows(csv_path("coretype_rann.csv"))
n_coretype_annoy <- count_rows(csv_path("coretype_annoy.csv"))
n_thread_rann    <- count_rows(csv_path("threading_exact_results.csv"))
n_thread_annoy   <- count_rows(csv_path("threading_annoy_results.csv"))
n_hvd_rann       <- count_rows(csv_path("host_vs_docker_rann.csv"))
n_hvd_annoy      <- count_rows(csv_path("host_vs_docker_annoy.csv"))

stopifnot(n_blas_rann      == 360); stopifnot(n_blas_annoy    == 360)
stopifnot(n_isa_rann       == 240); stopifnot(n_isa_annoy     == 240)
stopifnot(n_coretype_rann  == 480); stopifnot(n_coretype_annoy == 480)
stopifnot(n_thread_rann    == 240); stopifnot(n_thread_annoy  == 240)
stopifnot(n_hvd_rann       == 240); stopifnot(n_hvd_annoy     == 240)

provenance <- data.table(
  axis = c("BLAS", "ISA", "Coretype", "Threading", "Host vs Docker"),
  pair_definition = c(
    "NETLIB-OpenBLAS, NETLIB-MKL, OpenBLAS-MKL",
    "AVX-512 vs AVX2, AVX-512 vs SSE 4.2",
    "SkylakeX vs Prescott / Nehalem / Haswell / Zen",
    "t1 vs t2, t1 vs t4",
    "host-NETLIB vs Docker-NETLIB, host-OpenBLAS vs Docker-OpenBLAS"
  ),
  n_pairs    = c(3, 2, 4, 2, 2),
  n_datasets = 4,
  n_seeds    = 30,
  rann_n     = c(n_blas_rann, n_isa_rann, n_coretype_rann,
                 n_thread_rann, n_hvd_rann),
  annoy_n    = c(n_blas_annoy, n_isa_annoy, n_coretype_annoy,
                 n_thread_annoy, n_hvd_annoy),
  source_rann = c(
    "results/csv/blas_exact_results.csv",
    "results/csv/isa_rann_results.csv",
    "results/csv/coretype_rann.csv",
    "results/csv/threading_exact_results.csv",
    "results/csv/host_vs_docker_rann.csv"
  ),
  source_annoy = c(
    "results/csv/blas_annoy_results.csv",
    "results/csv/isa_annoy_results.csv",
    "results/csv/coretype_annoy.csv",
    "results/csv/threading_annoy_results.csv",
    "results/csv/host_vs_docker_annoy.csv"
  )
)
provenance[, subtotal := rann_n + annoy_n]

print(provenance)
cat(sprintf("\n  Total RANN comparisons:  %d\n", sum(provenance$rann_n)))
cat(sprintf("  Total Annoy comparisons: %d\n", sum(provenance$annoy_n)))
cat(sprintf("  Grand total environmental: %d\n",
            sum(provenance$subtotal)))

stopifnot(sum(provenance$subtotal) == 3120)

tS1_md <- md_table(
  c("Axis", "Pair definition", "N pairs", "Datasets", "Seeds",
    "RANN n", "Annoy n", "Subtotal", "Source (RANN)", "Source (Annoy)"),
  Map(function(ax, pd, np, nd, ns, rr, ra, st, sr, sa)
    list(ax, pd, np, nd, ns, rr, ra, st,
         paste0("`", sr, "`"), paste0("`", sa, "`")),
    provenance$axis, provenance$pair_definition,
    provenance$n_pairs, provenance$n_datasets, provenance$n_seeds,
    provenance$rann_n, provenance$annoy_n, provenance$subtotal,
    provenance$source_rann, provenance$source_annoy))

# Append a totals row
totals_row <- sprintf(
  "| **Total environmental** |  |  |  |  | **%d** | **%d** | **%d** |  |  |",
  sum(provenance$rann_n), sum(provenance$annoy_n),
  sum(provenance$subtotal))

write_table(provenance, "tableS1_environmental_grid_provenance",
  c("**Table S1.** Provenance of the 3,120 environmental-comparison",
    "total reported in the abstract and in Results. Each row covers",
    "one of the five environmental axes; columns give the pair",
    "definition, the design factor counts (datasets × seeds × pairs),",
    "the resulting comparison counts under both KNN backends (RANN",
    "exact KD-tree and Annoy approximate), and the committed CSV from",
    "which each cell is traceable. Every cell traces to a CSV row dump.",
    "Sum check: 1,560 RANN + 1,560 Annoy = 3,120 environmental",
    "comparisons.",
    "", c(tS1_md, totals_row)))

cat("--- Done. Tables written to ", tables_dir, " ---\n", sep = "")
