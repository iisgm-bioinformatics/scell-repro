#!/usr/bin/env Rscript
# =============================================================================
# 39_marrow_gap_profile.R — Tabula Muris Marrow eigenvalue-gap diagnostic
# =============================================================================
# Tests whether the eigenvalue-gap structure that protects clustering from
# environmental perturbation (per the Davis-Kahan inverse-gap argument)
# generalises to a multi-population, multi-mouse tissue: Tabula Muris Marrow
# droplet (14 annotated cell types across 2 channels, 4,112 raw barcodes).
#
# Apples-to-apples with results/csv/sensitivity_dims_pca_variance.csv:
#   * Reuses run_preprocess() from 01_preprocess.R bit-for-bit.
#   * Same params loaded from config/experiment_params.yaml.
#   * Single thread (threads=1, MKL_THREADING_LAYER=SEQUENTIAL), in the
#     container chosen by workflows/run_all.sh (OpenBLAS).
#   * Same seed=1 used by 29_sensitivity_dims.R for the variance reference.
#
# Two configurations isolate the batch component:
#   * marrow_p72       : single channel (mouse 3-F-56) — structurally
#                        equivalent to the four single-channel main datasets.
#   * marrow_p72_p73   : both channels merged via Read10X with prefixed
#                        barcodes — adds inter-mouse batch variance.
#
# The merged configuration has genes tied at the variable-feature cut-off, so
# its selected feature set, and with it the spectrum in the third significant
# figure, depends on the BLAS library; the single-channel one does not. To
# document this the script has a second mode:
#   Rscript src/R/39_marrow_gap_profile.R --hvg-only <netlib|openblas|mkl>
# which stops after FindVariableFeatures and stores the ranking of both
# configurations in results/marrow_hvg/. run_all.sh calls it once per BLAS
# container; 48_hvg_selection_across_blas.R compares the three.
#
# Outputs:
#   results/csv/marrow_pca_variance.csv     per-PC sdev for both configs
#   results/csv/marrow_eigenvalue_gap.csv   gap summary by range, Marrow vs main 4
#   results/logs/39_marrow_gap_profile.log  captured stdout
#   results/marrow_hvg/<config>__<blas>.rds (mode --hvg-only)
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
  library(here)
})

source(here::here("src/R/paths.R"))
source(here::here("src/R/config.R"))
source(here::here("src/R/utils/logging.R"))
source(here::here("src/R/01_preprocess.R"))

config <- load_config()
params <- config$params$pipeline

SEED      <- 1
cli       <- commandArgs(trailingOnly = TRUE)
HVG_ONLY  <- length(cli) == 2 && cli[1] == "--hvg-only"
HVG_LIB   <- if (HVG_ONLY) tolower(cli[2]) else NA_character_
HVG_DIR   <- file.path(RESULTS_DIR, "marrow_hvg")
DATA_DIR  <- here::here("data/tabula_muris_marrow")
P72_DIR   <- file.path(DATA_DIR, "Marrow-10X_P7_2")
P73_DIR   <- file.path(DATA_DIR, "Marrow-10X_P7_3")

# --- Pipeline up to RunPCA ---------------------------------------------------
# Mirrors 05_run_pipeline.R lines 78-93 exactly: same min.cells, min.features,
# same run_preprocess(), same RunPCA call signature.
run_pipeline_up_to_pca <- function(counts, project_name, seed, params) {
  cat(sprintf("\n--- %s ---\n", project_name))
  cat(sprintf("  Raw counts: %d genes x %d cells\n", nrow(counts), ncol(counts)))

  obj <- CreateSeuratObject(
    counts       = counts,
    project      = project_name,
    min.cells    = 3,
    min.features = 200
  )
  cat(sprintf("  After QC (min.cells=3, min.features=200): %d genes x %d cells\n",
              nrow(obj), ncol(obj)))

  result <- run_preprocess(obj, params, timings = list())
  obj <- result$obj

  if (HVG_ONLY) {
    dir.create(HVG_DIR, recursive = TRUE, showWarnings = FALSE)
    hvf <- HVFInfo(obj)
    out <- file.path(HVG_DIR, sprintf("%s__%s.rds", project_name, HVG_LIB))
    saveRDS(list(dataset = project_name, blas = HVG_LIB, n_cells = ncol(obj),
                 hvg = VariableFeatures(obj),
                 std_var = setNames(hvf$variance.standardized, rownames(hvf))), out)
    cat(sprintf("  Saved variable-feature ranking: %s\n", basename(out)))
    return(invisible(NULL))
  }

  obj <- Seurat::RunPCA(
    obj,
    npcs     = params$pca$npcs,
    seed.use = seed,
    verbose  = FALSE
  )
  cat(sprintf("  RunPCA(npcs=%d, seed.use=%d) complete\n",
              params$pca$npcs, seed))
  obj
}

# --- Variance row builder ----------------------------------------------------
variance_row <- function(obj, label) {
  sdev <- Stdev(obj, reduction = "pca")
  pct  <- 100 * sdev^2 / sum(sdev^2)
  data.table(
    dataset     = label,
    pc          = seq_along(sdev),
    sdev        = sdev,
    var_pct     = pct,
    cum_var_pct = cumsum(pct)
  )
}

cat("=======================================================================\n")
cat("MARROW EIGENVALUE-GAP DIAGNOSTIC (apples-to-apples vs main 4 datasets)\n")
cat("=======================================================================\n")
cat("Pipeline params (from config/experiment_params.yaml):\n")
cat(sprintf("  Normalize:  %s, scale_factor=%d\n",
            params$normalize$method, params$normalize$scale_factor))
cat(sprintf("  HVG:        %s, nfeatures=%d\n",
            params$variable_features$selection_method,
            params$variable_features$nfeatures))
cat(sprintf("  PCA:        npcs=%d, seed.use=%d\n",
            params$pca$npcs, SEED))
cat(sprintf("  QC:         min.cells=3, min.features=200 (no mt%% / nFeature bounds)\n"))
cat(sprintf("  BLAS env:   OMP/MKL/OPENBLAS_NUM_THREADS=%s, MKL_THREADING_LAYER=%s\n",
            Sys.getenv("MKL_NUM_THREADS", "?"),
            Sys.getenv("MKL_THREADING_LAYER", "?")))

# --- Config A: single channel ------------------------------------------------
cat("\n=== CONFIG A: marrow_p72 (single channel, mouse 3-F-56) ===\n")
counts_a <- Read10X(data.dir = P72_DIR)
obj_a    <- run_pipeline_up_to_pca(counts_a, "marrow_p72", SEED, params)

# --- Config B: merged two channels -------------------------------------------
cat("\n=== CONFIG B: marrow_p72_p73 (merged 2 channels, 2 mice) ===\n")
counts_b <- Read10X(data.dir = c(
  P7_2 = P72_DIR,
  P7_3 = P73_DIR
))
obj_b    <- run_pipeline_up_to_pca(counts_b, "marrow_p72_p73", SEED, params)

if (HVG_ONLY) {
  cat("\nMode --hvg-only: stopped after FindVariableFeatures.\nDone.\n")
  quit(save = "no")
}

# --- Save per-PC variance ----------------------------------------------------
var_dt <- rbind(
  variance_row(obj_a, "marrow_p72"),
  variance_row(obj_b, "marrow_p72_p73")
)
fwrite(var_dt, csv_path("marrow_pca_variance.csv"))
cat(sprintf("\nSaved: %s\n", csv_path("marrow_pca_variance.csv")))

# --- Combine with main 4 and compute gap profile -----------------------------
cat("\n=== GAP PROFILE: Marrow vs main 4 datasets ===\n")
main_var_path <- csv_path("sensitivity_dims_pca_variance.csv")
if (!file.exists(main_var_path)) {
  stop("Reference variance CSV not found at: ", main_var_path,
       "\nExpected to find pbmc5k/pbmc10k/mouse_brain/heart_e18 sdev rows.")
}
main_var <- fread(main_var_path)
all_var  <- rbind(main_var, var_dt)

# Gap = lambda_i - lambda_{i+1} per dataset, where lambda = sdev^2.
# Same definition as 35_eigenvalue_gap_collapse.R.
all_var[, lambda := sdev^2]
all_var[, gap    := lambda - shift(lambda, type = "lead"), by = dataset]

ranges <- list(
  "PC 1-10"  = 1:10,
  "PC 11-30" = 11:30,
  "PC 31-40" = 31:40,
  "PC 41-49" = 41:49
)

summarise_range <- function(dt, range_label, pcs) {
  sub <- dt[pc %in% pcs & !is.na(gap) & gap > 0]
  data.table(
    range        = range_label,
    n_pcs        = nrow(sub),
    mean_gap     = mean(sub$gap),
    median_gap   = median(sub$gap),
    min_gap      = min(sub$gap),
    mean_inv_gap = mean(1 / sub$gap)
  )
}

gap_summary <- all_var[, {
  rbindlist(lapply(names(ranges), function(r)
    summarise_range(.SD, r, ranges[[r]])))
}, by = dataset]

cat("\nGap summary by range (mean_gap, median_gap, min_gap, mean_inv_gap):\n")
print(gap_summary)

fwrite(gap_summary, csv_path("marrow_eigenvalue_gap.csv"))
cat(sprintf("\nSaved: %s\n", csv_path("marrow_eigenvalue_gap.csv")))

# --- Collapse factor comparison ----------------------------------------------
collapse <- dcast(gap_summary, dataset ~ range, value.var = "mean_gap")
setnames(collapse, c("dataset", "g_1_10", "g_11_30", "g_31_40", "g_41_49"))
collapse[, collapse_factor := round(g_1_10 / g_41_49, 0)]
cat("\nCollapse factor (mean gap PC 1-10 / mean gap PC 41-49):\n")
print(collapse[, .(dataset,
                   mean_gap_1_10  = round(g_1_10, 3),
                   mean_gap_11_30 = round(g_11_30, 3),
                   mean_gap_31_40 = round(g_31_40, 4),
                   mean_gap_41_49 = round(g_41_49, 4),
                   collapse_factor)])

# --- Per-PC gap dump for Marrow + minimum across main 4 ----------------------
cat("\n=== PER-PC GAP: Marrow vs min across main 4 datasets ===\n")
cat("(Critical check: in the elbow zone PC 11-25, does Marrow's gap fall\n")
cat(" below the smallest gap among the four main datasets?)\n\n")

main_datasets   <- c("pbmc5k", "pbmc10k", "mouse_brain", "heart_e18")
marrow_datasets <- c("marrow_p72", "marrow_p72_p73")

per_pc_gap <- dcast(all_var[!is.na(gap)],
                    pc ~ dataset, value.var = "gap")

# Compute per-PC minimum across the 4 main datasets
per_pc_gap[, min_main4 := apply(.SD, 1, min, na.rm = TRUE),
           .SDcols = main_datasets]

# Print PCs 1..50 with a flag when Marrow falls below min_main4
print_cols <- c("pc", main_datasets, marrow_datasets, "min_main4")
cat("Per-PC gap (full 50-PC dump):\n")
print(per_pc_gap[, ..print_cols])

cat("\nPCs where marrow_p72 gap < min(main 4) gap:\n")
flagged_a <- per_pc_gap[marrow_p72 < min_main4,
                        .(pc, marrow_p72, min_main4,
                          ratio = round(marrow_p72 / min_main4, 3))]
if (nrow(flagged_a) == 0) {
  cat("  (none - marrow_p72 stays above the main-4 floor)\n")
} else {
  print(flagged_a)
}

cat("\nPCs where marrow_p72_p73 gap < min(main 4) gap:\n")
flagged_b <- per_pc_gap[marrow_p72_p73 < min_main4,
                        .(pc, marrow_p72_p73, min_main4,
                          ratio = round(marrow_p72_p73 / min_main4, 3))]
if (nrow(flagged_b) == 0) {
  cat("  (none - marrow_p72_p73 stays above the main-4 floor)\n")
} else {
  print(flagged_b)
}

cat("\nDone.\n")
