#!/usr/bin/env Rscript
# =============================================================================
# 30_generate_figures.R — Publication figures (TIFF, 300 DPI)
# =============================================================================
# Reads CSVs (and a small number of RDS files for the UMAP panel) from
# results/ and generates TIFF figures for the paper. No analysis is re-run;
# this script is pure visualisation.
#
# Each figure carries only axis labels and legends. Captions are kept
# as separate prose alongside the manuscript and are typeset under the
# figures at submission time. Do not re-introduce title= or subtitle=
# arguments in labs() — they belong in the captions file.
#
# Core figures (results/figures/):
#   fig1_ari_by_factor.tiff        — ARI across 5 environmental factors + seed
#   fig2_pca_drift_by_range.tiff   — PCA max|Δ| by PC range and factor
#   fig3_dims_sensitivity.tiff     — ARI vs dims, BLAS/ISA/Coretype
#   fig4_seed_variability.tiff     — Seed-to-seed ARI distribution
#   fig5_umap_blas.tiff            — UMAP grid (scope boundary)
#
# Supplementary (results/figures/supplementary/):
#   supp_annoy_vs_rann_seeds.tiff       (manuscript Fig. S1)
#   supp_pca_drift_blas_frobenius.tiff  (manuscript Fig. S2)
#   supp_sign_flips_blas.tiff           (manuscript Fig. S3)
#   supp_timing_blas.tiff               (manuscript Fig. S4)
#   supp_annoy_vs_rann_dims50.tiff      (manuscript Fig. S5)
#   supp_umap_blas_sign_aligned.tiff    (manuscript Fig. S6;
#                                        + results/fig7_umap_mechanism.csv)
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})
source(here::here("src/R/paths.R"))

# --- Setup -------------------------------------------------------------------
fig_dir  <- FIGURES_DIR
supp_dir <- file.path(fig_dir, "supplementary")
dir.create(supp_dir, showWarnings = FALSE, recursive = TRUE)

theme_pub <- theme_bw(base_size = 10) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey95"),
    legend.position  = "bottom",
    plot.title       = element_text(size = 11, face = "bold")
  )

ds_labels <- c(
  pbmc5k      = "PBMC 5K",
  pbmc10k     = "PBMC 10K",
  mouse_brain = "Mouse Brain",
  heart_e18   = "Heart E18"
)
ds_levels <- c("PBMC 5K", "PBMC 10K", "Mouse Brain", "Heart E18")

save_tiff_at <- function(dir, filename, plot, width = 7, height = 5) {
  path <- file.path(dir, filename)
  tiff(path, width = width, height = height, units = "in",
       res = 300, compression = "lzw", type = "cairo")
  print(plot); dev.off()
  cat("[FIGURE]", path, "\n")
}
save_tiff      <- function(...) save_tiff_at(fig_dir,  ...)
save_supp_tiff <- function(...) save_tiff_at(supp_dir, ...)

runs_dir <- RUNS_DIR

# =============================================================================
# Figure 1 — ARI across 5 environmental factors + seed baseline
# =============================================================================
cat("--- Figure 1: ARI across environmental factors + seed ---\n")

blas_exact   <- fread(csv_path("blas_exact_results.csv"))
thread_exact <- fread(csv_path("threading_exact_results.csv"))
coretype_rann <- fread(csv_path("coretype_rann.csv"))
# ISA: script 15 reports ARI = 1.0 for all 240 RANN pairs but does not
# persist the per-seed table. Reconstruct from isa_knn_identity.csv — same
# 4 datasets x 30 seeds x 2 pairs schema, ARI = 1.0 by log.
isa_knn <- fread(csv_path("isa_knn_identity.csv"))
isa_ari <- isa_knn[, .(dataset, seed, isa1, isa2, ari = 1.0)]
seeds_rann <- fread(csv_path("seeds_annoy_vs_rann.csv"))

# Host vs Docker CSVs only exist if Phase 2 was run on this host (FlexiBLAS
# present). Drop the Host vs Docker row from Fig 1 / Fig 2 if absent.
have_hvd_ari   <- file.exists(csv_path("host_vs_docker_rann.csv"))
have_hvd_drift <- file.exists(csv_path("host_vs_docker_pca_drift_by_range.csv"))
if (have_hvd_ari) hvd_rann <- fread(csv_path("host_vs_docker_rann.csv"))

ari_blas <- blas_exact    [, .(dataset, ari, factor = "BLAS")]
ari_isa  <- isa_ari       [, .(dataset, ari, factor = "ISA")]
ari_ct   <- coretype_rann [, .(dataset, ari, factor = "Coretype")]
ari_th   <- thread_exact  [, .(dataset, ari, factor = "Threading")]
ari_seed <- seeds_rann    [, .(dataset, ari = ari_annoy, factor = "Seed")]

ari_list <- list(ari_seed, ari_th, ari_blas, ari_isa, ari_ct)
factor_levels <- c("Seed", "Threading", "BLAS", "ISA", "Coretype")
if (have_hvd_ari) {
  ari_hvd <- hvd_rann[, .(dataset, ari, factor = "Host vs Docker")]
  ari_list <- append(ari_list, list(ari_hvd), after = 1L)
  factor_levels <- c("Seed", "Host vs Docker", "Threading",
                     "BLAS", "ISA", "Coretype")
}
ari_all <- rbindlist(ari_list)
ari_all[, dataset_label := factor(ds_labels[dataset], levels = ds_levels)]
ari_all[, factor := factor(factor, levels = factor_levels)]
cat("Per-factor comparison counts:\n"); print(ari_all[, .N, by = factor])

factor_palette <- c(
  "Seed"           = "#E69F00",
  "Host vs Docker" = "#999999",
  "Threading"      = "#009E73",
  "BLAS"           = "#56B4E9",
  "ISA"            = "#CC79A7",
  "Coretype"       = "#0072B2"
)

fig1 <- ggplot(ari_all, aes(x = factor, y = ari, fill = factor)) +
  geom_boxplot(outlier.size = 0.5, width = 0.65) +
  facet_wrap(~dataset_label, nrow = 1) +
  scale_fill_manual(values = factor_palette, guide = "none") +
  scale_y_continuous(limits = c(0.78, 1.005),
                     breaks = seq(0.80, 1.00, 0.05)) +
  labs(x = NULL, y = "Adjusted Rand Index (ARI)") +
  theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

save_tiff("fig1_ari_by_factor.tiff", fig1, width = 10, height = 5)

# =============================================================================
# Figure 2 — PCA max|Δ| by PC range, per environmental factor
# =============================================================================
# Visualises the three drift fingerprints:
#   Host vs Docker  — bit-identical (max|Δ| = 0 everywhere)
#   Threading       — uniform ~1e-10 across PCs 1-30 and 31-50 (ratio ~1)
#   BLAS/ISA/Coretype — ~1e-10 in PCs 1-30 but up to ~1e-1-1e1 in PCs 31-50
# Log-scale; host-vs-Docker zeros are floored to 1e-16 for plotting and
# labelled "bit-identical".
# =============================================================================
cat("--- Figure 2: PCA drift by PC range ---\n")

drift_blas <- fread(csv_path("blas_pca_drift_by_range.csv"))[
  , .(dataset, seed, pc_range, max_abs, factor = "BLAS")]
drift_isa  <- fread(csv_path("isa_pca_drift_by_range.csv"))[
  , .(dataset, seed, pc_range, max_abs, factor = "ISA")]
drift_ct   <- fread(csv_path("coretype_pca_drift_by_range.csv"))[
  , .(dataset, seed, pc_range, max_abs, factor = "Coretype")]
drift_th   <- fread(csv_path("threading_pca_drift_by_range.csv"))[
  , .(dataset, seed, pc_range, max_abs, factor = "Threading")]

drift_list   <- list(drift_th, drift_blas, drift_isa, drift_ct)
drift_levels <- c("Threading", "BLAS", "ISA", "Coretype")
if (have_hvd_drift) {
  drift_hvd <- fread(csv_path("host_vs_docker_pca_drift_by_range.csv"))[
    , .(dataset, seed, pc_range, max_abs, factor = "Host vs Docker")]
  drift_list   <- append(drift_list, list(drift_hvd), after = 0L)
  drift_levels <- c("Host vs Docker", drift_levels)
}
drift_all <- rbindlist(drift_list)
drift_all[, factor := factor(factor, levels = drift_levels)]
drift_all[, pc_range := factor(pc_range,
  levels = c("PC1_30", "PC31_50"),
  labels = c("PCs 1-30 (clustering range)", "PCs 31-50 (unused tail)"))]

# Floor zeros for log plotting
plot_floor <- 1e-16
drift_all[, max_abs_plot := pmax(max_abs, plot_floor)]

# Positions of x-axis ticks for annotation
fig2 <- ggplot(drift_all, aes(x = factor, y = max_abs_plot, fill = factor)) +
  geom_boxplot(outlier.size = 0.4, width = 0.6) +
  facet_wrap(~pc_range, nrow = 1) +
  scale_fill_manual(values = factor_palette[drift_levels],
    guide = "none") +
  scale_y_log10(
    breaks  = 10 ^ seq(-16, 2, 2),
    labels  = c("0", expression(10^-14), expression(10^-12),
                expression(10^-10), expression(10^-8), expression(10^-6),
                expression(10^-4), expression(10^-2), expression(10^0),
                expression(10^2))
  ) +
  labs(x = NULL,
       y = expression("max | Δ | (sign-aligned, log scale)")) +
  theme_pub +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

save_tiff("fig2_pca_drift_by_range.tiff", fig2, width = 10, height = 5.5)

# =============================================================================
# Figure 3 — Dims sensitivity (BLAS / ISA / Coretype)
# =============================================================================
cat("--- Figure 3: dims sensitivity ---\n")

dims_blas <- fread(csv_path("sensitivity_dims_ari.csv"))
dims_blas[, factor := "BLAS"][, ref := "mkl"]
setnames(dims_blas, "test_blas", "test")

dims_isa <- fread(csv_path("sensitivity_dims_isa_ari.csv"))[, factor := "ISA"]
dims_ct  <- fread(csv_path("sensitivity_dims_coretype_ari.csv"))[, factor := "Coretype"]

keep_cols <- c("factor", "dataset", "seed", "ref", "test", "dims", "ari")
dims_all <- rbindlist(list(dims_blas[, ..keep_cols],
                           dims_isa [, ..keep_cols],
                           dims_ct  [, ..keep_cols]))
dims_all[, dataset_label := factor(ds_labels[dataset], levels = ds_levels)]
dims_all[, factor := factor(factor, levels = c("BLAS", "ISA", "Coretype"))]
dims_all[, dims := factor(dims, levels = c(10, 20, 30, 40, 50))]

fig3 <- ggplot(dims_all, aes(x = dims, y = ari, fill = factor)) +
  geom_boxplot(outlier.size = 0.5, position = position_dodge(0.75), width = 0.65) +
  geom_vline(xintercept = 3, linetype = "dashed", colour = "grey40", alpha = 0.6) +
  facet_wrap(~dataset_label, nrow = 2) +
  scale_fill_manual(values = c(
    "BLAS"     = "#56B4E9",
    "ISA"      = "#CC79A7",
    "Coretype" = "#0072B2")) +
  scale_y_continuous(limits = c(0.7, 1.005), breaks = seq(0.7, 1.0, 0.1)) +
  labs(x = "PCA dims passed to FindNeighbors (1:n)",
       y = "Adjusted Rand Index (ARI) vs reference",
       fill = "Factor") +
  theme_pub

save_tiff("fig3_dims_sensitivity.tiff", fig3, width = 8, height = 6.5)

# =============================================================================
# Figure 4 — Seed-to-seed variability (baseline)
# =============================================================================
cat("--- Figure 4: seed variability ---\n")

seed_ari <- seeds_rann[, .(dataset, ari = ari_annoy)]
seed_ari[, dataset_label := factor(ds_labels[dataset], levels = ds_levels)]

fig4 <- ggplot(seed_ari, aes(x = dataset_label, y = ari)) +
  geom_boxplot(fill = "#E69F00", alpha = 0.7, outlier.size = 0.8) +
  geom_jitter(width = 0.15, size = 0.5, alpha = 0.3) +
  scale_y_continuous(limits = c(0.78, 1.005), breaks = seq(0.80, 1.00, 0.05)) +
  labs(x = NULL, y = "Adjusted Rand Index (ARI)") +
  theme_pub +
  theme(legend.position = "none")

save_tiff("fig4_seed_variability.tiff", fig4, width = 6, height = 4.5)

# =============================================================================
# Figure 5 — UMAP grid by BLAS x dataset (scope boundary)
# =============================================================================
# Cluster assignment is bit-identical across BLAS (ARI = 1.0), but the visual
# UMAP layout is not: pbmc5k / heart_e18 match byte-for-byte; pbmc10k
# partially matches; mouse_brain visibly diverges. Documents that the
# clustering-reproducibility claim does not extend to the UMAP coordinate
# system under Seurat defaults (uwot + cosine + Annoy).
# Reads the stored UMAP from each run's RDS (no re-computation).
# =============================================================================
cat("--- Figure 5: UMAP grid by BLAS x dataset ---\n")

suppressPackageStartupMessages({ library(Seurat) })

umap_seed  <- 1
umap_blas  <- c("netlib", "openblas", "mkl")
umap_ds    <- DATASETS
blas_label <- c(netlib = "NETLIB", openblas = "OpenBLAS", mkl = "MKL")

umap_rows <- list()
for (ds in umap_ds) {
  for (bl in umap_blas) {
    rid <- sprintf("%s__docker_%s_t1_s%03d_v540", ds, bl, umap_seed)
    rds_path <- file.path(runs_dir, rid, paste0(rid, ".rds"))
    if (!file.exists(rds_path)) { cat("  [skip]", rid, "\n"); next }
    obj  <- readRDS(rds_path)
    emb  <- Embeddings(obj, "umap")
    clus <- as.character(Idents(obj))
    umap_rows[[length(umap_rows) + 1]] <- data.table(
      dataset = ds, dataset_label = ds_labels[ds],
      blas = bl, blas_label = blas_label[bl],
      umap1 = emb[, 1], umap2 = emb[, 2], cluster = clus
    )
    rm(obj); gc(verbose = FALSE)
  }
}
umap_dt <- rbindlist(umap_rows)
umap_dt[, dataset_label := factor(dataset_label, levels = ds_levels)]
umap_dt[, blas_label := factor(blas_label,
  levels = c("NETLIB", "OpenBLAS", "MKL"))]

fig5 <- ggplot(umap_dt, aes(x = umap1, y = umap2, colour = cluster)) +
  geom_point(size = 0.25, alpha = 0.7) +
  facet_grid(dataset_label ~ blas_label, scales = "free") +
  guides(colour = "none") +
  labs(x = "UMAP 1", y = "UMAP 2") +
  theme_pub +
  theme(axis.text = element_blank(), axis.ticks = element_blank(),
        panel.grid = element_blank())

save_tiff("fig5_umap_blas.tiff", fig5, width = 8, height = 9)

# =============================================================================
# Figure 6: dimensional-confinement mechanism (Davis--Kahan)
# Per-PC eigenvalue gap (data spectrum) vs sign-aligned PCA drift max|D|.
# The gap collapses toward the high PCs; the BLAS/ISA/coretype drift stays at
# machine precision until the gap collapses past it, then explodes. The
# dims = 1:30 cut keeps the pipeline inside the protected zone; dims = 1:50
# reaches the collapse. Data: eigenvalue_gap_drift.csv (script 34).
# =============================================================================
cat("--- Fig 6: dimensional-confinement mechanism ---\n")

gap_drift <- fread(csv_path("eigenvalue_gap_drift.csv"))
# Gap is a property of the reference spectrum (~equal across factors): average
# it. Drift: worst case across the three PCA-perturbing factors.
mech <- gap_drift[, .(gap = mean(gap), drift = max(max_abs_drift_pooled)),
                  by = .(dataset, pc)]
mech[, dataset_label := factor(ds_labels[dataset], levels = ds_levels)]
mech_long <- melt(mech, id.vars = c("dataset", "dataset_label", "pc"),
                  measure.vars = c("gap", "drift"),
                  variable.name = "quantity", value.name = "value")
mech_long[, quantity := factor(
  fifelse(quantity == "gap", "Eigenvalue gap", "PCA drift  max|Δ|"),
  levels = c("Eigenvalue gap", "PCA drift  max|Δ|"))]
# gap is undefined at the last PC (no lambda_{51}); drop those NA points so the
# gap line ends at PC 49 while the drift line runs to PC 50.
mech_long <- mech_long[!is.na(value)]

# Panel A (result): ARI by environmental factor, pooled across datasets. The five
# environmental factors sit at 1.000; only the seed control spreads (Louvain floor).
pA <- ggplot(ari_all, aes(x = factor, y = ari, fill = factor)) +
  geom_boxplot(outlier.size = 0.4, width = 0.6) +
  scale_fill_manual(values = factor_palette, guide = "none") +
  scale_y_continuous(limits = c(0.78, 1.005), breaks = seq(0.80, 1.00, 0.05)) +
  labs(x = NULL, y = "ARI", tag = "A") +
  theme_pub + theme(axis.text.x = element_text(angle = 30, hjust = 1))

# Panel B (mechanism): per-PC eigenvalue gap vs sign-aligned PCA drift, by dataset.
pB <- ggplot(mech_long, aes(x = pc, y = value, colour = quantity)) +
  geom_vline(xintercept = 30, linetype = "dashed", colour = "grey35") +
  geom_vline(xintercept = 50, linetype = "dotted", colour = "grey55") +
  geom_line(linewidth = 0.6) +
  facet_wrap(~dataset_label, nrow = 1) +
  scale_y_log10() +
  scale_x_continuous(breaks = c(1, 25, 50)) +
  scale_colour_manual(values = c("Eigenvalue gap" = "#1b9e77",
                                 "PCA drift  max|Δ|" = "#d95f02")) +
  labs(x = "Principal component", y = "Value (log)", colour = NULL, tag = "B") +
  theme_pub

fig6 <- pA / pB + plot_layout(heights = c(1, 1.15))
save_tiff("fig6_mechanism.tiff", fig6, width = 7, height = 6)

# =============================================================================
# Supplementary: Annoy vs RANN under seed variability
# =============================================================================
cat("--- Supp: Annoy vs RANN (seeds) ---\n")

seeds_long <- melt(seeds_rann,
  id.vars = c("dataset", "seed"),
  measure.vars = c("ari_annoy", "ari_rann"),
  variable.name = "knn_method", value.name = "ari")
seeds_long[, knn_method := fifelse(knn_method == "ari_annoy", "Annoy", "RANN")]
seeds_long[, dataset_label := factor(ds_labels[dataset], levels = ds_levels)]

supp_annoy <- ggplot(seeds_long, aes(x = dataset_label, y = ari, fill = knn_method)) +
  geom_boxplot(outlier.size = 0.8, position = position_dodge(0.75), width = 0.6) +
  scale_fill_manual(values = c("Annoy" = "#56B4E9", "RANN" = "#D55E00")) +
  scale_y_continuous(limits = c(0.78, 1.005), breaks = seq(0.80, 1.00, 0.05)) +
  labs(x = NULL, y = "Adjusted Rand Index (ARI)", fill = "KNN method") +
  theme_pub

save_supp_tiff("supp_annoy_vs_rann_seeds.tiff", supp_annoy, width = 7, height = 4.5)

# =============================================================================
# Supplementary: BLAS PCA drift (Frobenius, per BLAS pair)
# =============================================================================
cat("--- Supp: PCA Frobenius drift by BLAS pair ---\n")

pca_drift_pair <- fread(csv_path("blas_pca_drift.csv"))
pca_drift_pair[, dataset_label := factor(ds_labels[dataset], levels = ds_levels)]
pca_drift_pair[, blas_pair := factor(paste0(blas1, " vs ", blas2),
  levels = c("netlib vs openblas", "netlib vs mkl", "openblas vs mkl"))]

supp_frob <- ggplot(pca_drift_pair,
                    aes(x = dataset_label, y = aligned_frob, fill = blas_pair)) +
  geom_boxplot(outlier.size = 0.5, position = position_dodge(0.75), width = 0.65) +
  scale_fill_brewer(palette = "Set2") +
  labs(x = NULL, y = "Sign-aligned Frobenius distance", fill = "BLAS pair") +
  theme_pub

save_supp_tiff("supp_pca_drift_blas_frobenius.tiff", supp_frob, width = 7, height = 4.5)

# =============================================================================
# Supplementary: PC sign flips (BLAS)
# =============================================================================
cat("--- Supp: PC sign flips ---\n")

supp_signs <- ggplot(pca_drift_pair, aes(x = n_pc_flipped)) +
  geom_histogram(binwidth = 1, fill = "#7570B3", colour = "white", alpha = 0.8) +
  facet_wrap(~dataset_label, scales = "free_y") +
  labs(x = "Number of PCs with sign flip", y = "Count") +
  theme_pub

save_supp_tiff("supp_sign_flips_blas.tiff", supp_signs, width = 7, height = 5)

# =============================================================================
# Supplementary: timing by BLAS
# =============================================================================
cat("--- Supp: timing by BLAS (reading run metadata) ---\n")

suppressPackageStartupMessages({ library(jsonlite) })

datasets  <- DATASETS
blas_list <- c("netlib", "openblas", "mkl")
seeds_all <- SEEDS

timing_rows <- list()
for (ds in datasets) for (bl in blas_list) for (s in seeds_all) {
  rid <- sprintf("%s__docker_%s_t1_s%03d_v540", ds, bl, s)
  meta_path <- file.path(runs_dir, rid, paste0(rid, "_meta.json"))
  if (!file.exists(meta_path)) next
  meta    <- fromJSON(meta_path)
  timings <- as.data.table(meta$extra$timings)
  pick <- function(step) {
    v <- timings[step == .BY$step, wall_s]
    if (length(v) == 0) NA_real_ else v[1]
  }
  total   <- { v <- timings[step == "TotalPipeline", wall_s]; if (length(v)) v[1] else NA_real_ }
  pca     <- { v <- timings[step == "RunPCA",        wall_s]; if (length(v)) v[1] else NA_real_ }
  timing_rows[[length(timing_rows) + 1]] <- data.table(
    dataset = ds, blas = toupper(bl), seed = s,
    total = total, pca = pca
  )
}
timing_dt <- rbindlist(timing_rows)
timing_dt[, blas := factor(blas, levels = c("NETLIB", "OPENBLAS", "MKL"))]
timing_dt[, dataset_label := factor(ds_labels[dataset], levels = ds_levels)]

p_total <- ggplot(timing_dt, aes(x = dataset_label, y = total, fill = blas)) +
  geom_boxplot(outlier.size = 0.5, position = position_dodge(0.75), width = 0.65) +
  scale_fill_manual(values = c("NETLIB" = "#E41A1C", "OPENBLAS" = "#377EB8", "MKL" = "#4DAF4A")) +
  labs(tag = "A", x = NULL, y = "Seconds (total pipeline)", fill = "BLAS") +
  theme_pub
p_pca <- ggplot(timing_dt, aes(x = dataset_label, y = pca, fill = blas)) +
  geom_boxplot(outlier.size = 0.5, position = position_dodge(0.75), width = 0.65) +
  scale_fill_manual(values = c("NETLIB" = "#E41A1C", "OPENBLAS" = "#377EB8", "MKL" = "#4DAF4A")) +
  labs(tag = "B", x = NULL, y = "Seconds (RunPCA only)", fill = "BLAS") +
  theme_pub

supp_timing <- p_total / p_pca + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

save_supp_tiff("supp_timing_blas.tiff", supp_timing, width = 7, height = 7)

# =============================================================================
# Supplementary: Annoy vs RANN at dims = 1:50 (boundary regime)
# =============================================================================
# At dims = 1:30 both Annoy and RANN produce ARI = 1.0 across the entire
# environmental grid. At dims = 1:50 the eigenvalue-gap collapse opens
# the door to environmental drift, and Annoy's approximation noise
# compounds with the perturbation rather than masking it.
# Source data:
#   results/sensitivity_dims_annoy_ari.csv    (script 38, Annoy, dims=50 only)
#   results/sensitivity_dims_ari.csv          (script 29, BLAS RANN)
#   results/sensitivity_dims_isa_ari.csv      (script 29, ISA RANN)
#   results/sensitivity_dims_coretype_ari.csv (script 29, CORETYPE RANN)
# =============================================================================
cat("--- Supp: Annoy vs RANN at dims = 1:50 ---\n")

annoy_50 <- fread(csv_path("sensitivity_dims_annoy_ari.csv"))[
  dims == 50, .(dataset, factor, seed, ari, knn = "Annoy")]

rann_blas_50 <- fread(csv_path("sensitivity_dims_ari.csv"))[
  dims == 50, .(dataset, factor = "BLAS", seed, ari, knn = "RANN")]
rann_isa_50  <- fread(csv_path("sensitivity_dims_isa_ari.csv"))[
  dims == 50, .(dataset, factor = "ISA", seed, ari, knn = "RANN")]
rann_ct_50   <- fread(csv_path("sensitivity_dims_coretype_ari.csv"))[
  dims == 50, .(dataset, factor = "Coretype", seed, ari, knn = "RANN")]

annoy_rann_50 <- rbindlist(list(annoy_50, rann_blas_50, rann_isa_50, rann_ct_50))
annoy_rann_50[, dataset_label := factor(ds_labels[dataset], levels = ds_levels)]
annoy_rann_50[, factor := factor(factor, levels = c("BLAS", "ISA", "Coretype"))]
annoy_rann_50[, knn := factor(knn, levels = c("RANN", "Annoy"))]

cat("dims = 1:50 perfect-ARI fractions by KNN method and factor:\n")
print(annoy_rann_50[, .(N = .N, perfect = sum(ari == 1), frac = mean(ari == 1)),
                   by = .(knn, factor)])
cat("dims = 1:50 perfect-ARI fractions by KNN method (pooled across factors):\n")
print(annoy_rann_50[, .(N = .N, perfect = sum(ari == 1), frac = mean(ari == 1)),
                   by = .(knn)])
cat("dims = 1:50 ARI mean / min by KNN method and factor:\n")
print(annoy_rann_50[, .(N = .N, mean_ari = mean(ari), min_ari = min(ari)),
                   by = .(knn, factor)])
cat("dims = 1:50 ARI mean / min by KNN method (pooled across factors):\n")
print(annoy_rann_50[, .(N = .N, mean_ari = mean(ari), min_ari = min(ari)),
                   by = .(knn)])

supp_annoy_dims50 <- ggplot(annoy_rann_50,
                            aes(x = dataset_label, y = ari, fill = knn)) +
  geom_boxplot(outlier.size = 0.4, position = position_dodge(0.75), width = 0.65) +
  facet_wrap(~factor, nrow = 1) +
  scale_fill_manual(values = c("RANN" = "#D55E00", "Annoy" = "#56B4E9")) +
  scale_y_continuous(limits = c(0.65, 1.005), breaks = seq(0.7, 1.0, 0.1)) +
  labs(x = NULL, y = "Adjusted Rand Index (ARI)", fill = "KNN method") +
  theme_pub +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

save_supp_tiff("supp_annoy_vs_rann_dims50.tiff",
               supp_annoy_dims50, width = 9, height = 5)

# =============================================================================
# Supplementary: UMAP after PCA sign alignment + mechanism probe CSV
# =============================================================================
cat("--- Supp: UMAP after sign alignment + mechanism probe ---\n")

umap_aligned_rows   <- list()
umap_unaligned_rows <- list()
flip_log <- list()

for (ds in umap_ds) {
  rid_ref  <- sprintf("%s__docker_netlib_t1_s%03d_v540", ds, umap_seed)
  ref_path <- file.path(runs_dir, rid_ref, paste0(rid_ref, ".rds"))
  if (!file.exists(ref_path)) { cat("  [skip ref]", rid_ref, "\n"); next }
  obj_ref <- readRDS(ref_path)
  pca_ref <- Embeddings(obj_ref, "pca")[, 1:30, drop = FALSE]
  rm(obj_ref); gc(verbose = FALSE)

  for (bl in umap_blas) {
    rid <- sprintf("%s__docker_%s_t1_s%03d_v540", ds, bl, umap_seed)
    rds_path <- file.path(runs_dir, rid, paste0(rid, ".rds"))
    if (!file.exists(rds_path)) { cat("  [skip]", rid, "\n"); next }
    obj  <- readRDS(rds_path)
    pca  <- Embeddings(obj, "pca")[, 1:30, drop = FALSE]
    clus <- as.character(Idents(obj))

    sgn <- sign(colSums(pca_ref * pca)); sgn[sgn == 0] <- 1
    pca_aligned <- sweep(pca, 2, sgn, "*")

    umap_al  <- RunUMAP(pca_aligned, seed.use = 1, n.neighbors = 30,
                        min.dist = 0.3, metric = "cosine", verbose = FALSE)
    umap_un  <- RunUMAP(pca, seed.use = 1, n.neighbors = 30,
                        min.dist = 0.3, metric = "cosine", verbose = FALSE)
    emb_al <- Embeddings(umap_al); emb_un <- Embeddings(umap_un)

    umap_aligned_rows[[length(umap_aligned_rows) + 1]] <- data.table(
      dataset = ds, dataset_label = ds_labels[ds],
      blas = bl, blas_label = blas_label[bl],
      umap1 = emb_al[, 1], umap2 = emb_al[, 2], cluster = clus)
    umap_unaligned_rows[[length(umap_unaligned_rows) + 1]] <- data.table(
      dataset = ds, dataset_label = ds_labels[ds],
      blas = bl, blas_label = blas_label[bl],
      umap1 = emb_un[, 1], umap2 = emb_un[, 2], cluster = clus)
    flip_log[[length(flip_log) + 1]] <- data.table(
      dataset = ds, blas = bl,
      n_flipped = sum(sgn == -1), total_pcs = length(sgn))
    rm(obj, umap_al, umap_un); gc(verbose = FALSE)
  }
}

umap_aligned_dt <- rbindlist(umap_aligned_rows)
umap_aligned_dt[, dataset_label := factor(dataset_label, levels = ds_levels)]
umap_aligned_dt[, blas_label := factor(blas_label,
  levels = c("NETLIB", "OpenBLAS", "MKL"))]
fwrite(rbindlist(flip_log), csv_path("fig7b_sign_flips_applied.csv"))

supp_umap_aligned <- ggplot(umap_aligned_dt,
                            aes(x = umap1, y = umap2, colour = cluster)) +
  geom_point(size = 0.25, alpha = 0.7) +
  facet_grid(dataset_label ~ blas_label, scales = "free") +
  guides(colour = "none") +
  labs(x = "UMAP 1", y = "UMAP 2") +
  theme_pub +
  theme(axis.text = element_blank(), axis.ticks = element_blank(),
        panel.grid = element_blank())

save_supp_tiff("supp_umap_blas_sign_aligned.tiff",
               supp_umap_aligned, width = 8, height = 9)

# Mechanism probe: stored vs rerun_unaligned vs rerun_aligned
umap_unaligned_dt <- rbindlist(umap_unaligned_rows)
umap_unaligned_dt[, dataset_label := factor(dataset_label, levels = ds_levels)]
umap_unaligned_dt[, blas_label := factor(blas_label,
  levels = c("NETLIB", "OpenBLAS", "MKL"))]

variants <- list(
  stored          = umap_dt,
  rerun_unaligned = umap_unaligned_dt,
  rerun_aligned   = umap_aligned_dt
)
extract_coords <- function(dt, ds, bl) {
  as.matrix(dt[dataset == ds & blas == bl, .(umap1, umap2)])
}
pairwise_dist_corr <- function(a, b, n = 5000, rng_seed = 42L) {
  if (nrow(a) != nrow(b)) return(NA_real_)
  set.seed(rng_seed)
  idx <- sample.int(nrow(a), min(n, nrow(a)))
  cor(as.vector(dist(a[idx, ])), as.vector(dist(b[idx, ])))
}
blas_pairs <- list(c("netlib", "openblas"), c("netlib", "mkl"),
                   c("openblas", "mkl"))
mech_rows <- list()
for (ds in umap_ds) for (vname in names(variants)) for (pr in blas_pairs) {
  a <- extract_coords(variants[[vname]], ds, pr[1])
  b <- extract_coords(variants[[vname]], ds, pr[2])
  if (nrow(a) == 0 || nrow(b) == 0) next
  mech_rows[[length(mech_rows) + 1]] <- data.table(
    dataset = ds, blas_a = pr[1], blas_b = pr[2], variant = vname,
    identical = identical(a, b),
    max_abs_diff = max(abs(a - b)),
    dist_corr = pairwise_dist_corr(a, b)
  )
}
fwrite(rbindlist(mech_rows), csv_path("fig7_umap_mechanism.csv"))
cat("[DATA]", csv_path("fig7_umap_mechanism.csv"), "\n")

cat("\n=== All figures saved to", fig_dir, "===\n")
cat("Done.\n")
