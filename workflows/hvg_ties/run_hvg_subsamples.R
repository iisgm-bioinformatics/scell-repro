#!/usr/bin/env Rscript
# =============================================================================
# run_hvg_subsamples.R — Variable-feature selection on random subsamples
# =============================================================================
# On one of six datasets (pbmc68k) a tie at the selection cut-off made one BLAS
# library select 6 different variable features. To see how often that happens,
# this runner repeats the selection step of the pipeline on random subsamples
# of the cells of every dataset:
#
#   all six datasets          5,000 cells
#   the two large datasets    also 20,000 and 50,000 cells
#
# with 30 subsamples per size (the 30 seeds of the study, used here to draw the
# cells; the same cells are drawn in every container). Each subsample is
# treated as a dataset of its own: genes are filtered again (min.cells = 3),
# then NormalizeData and FindVariableFeatures run with the pipeline parameters.
# Nothing downstream of the selection is computed.
#
# Run inside each BLAS container (see workflows/run_hvg_ties.sh):
#   Rscript workflows/hvg_ties/run_hvg_subsamples.R --blas NETLIB
#
# Output: results/hvg_ties/<dataset>__n<cells>__<blas>_s<seed>.rds
#         (ranked variable features and the standardised variance of all genes)
# =============================================================================

suppressPackageStartupMessages({
  library(argparse)
  library(Seurat)
  library(here)
})

source(here("src", "R", "config.R"))
source(here("src", "R", "utils", "blas_check.R"))
source(here("src", "R", "paths.R"))

parser <- ArgumentParser(description = "Variable-feature selection on cell subsamples")
parser$add_argument("--blas",  required = TRUE)
parser$add_argument("--seeds", default = paste(SEEDS, collapse = ","))
args <- parser$parse_args()

config  <- load_config()
params  <- config$params$pipeline
ds_yaml <- yaml::read_yaml(here("config", "datasets.yaml"))
ds_all  <- c(ds_yaml$datasets, ds_yaml$supplementary_datasets)
seeds   <- as.integer(strsplit(args$seeds, ",")[[1]])
N_CORES <- as.integer(Sys.getenv("SCELL_CORES", "1"))

SIZES_ALL   <- 5000
SIZES_LARGE <- c(20000, 50000)

out_dir <- here("results", "hvg_ties")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

print_blas_summary()
verify_blas(args$blas, strict = FALSE)

for (ds in c(DATASETS, LARGE_DATASETS)) {
  cfg    <- ds_all[[ds]]
  is_mtx <- identical(cfg$format, "mtx")
  data_file <- file.path(config$paths$data,
                         paste0(cfg$output_prefix, if (is_mtx) "_filtered_mtx" else "_filtered.h5"))
  if (!file.exists(data_file)) { message("[SKIP] ", ds, ": data not found"); next }
  counts <- if (is_mtx) Seurat::Read10X(data_file) else Seurat::Read10X_h5(data_file)
  # Cells that pass the pipeline filter; subsamples are drawn from these.
  full   <- Seurat::CreateSeuratObject(counts = counts, project = ds,
                                       min.cells = 3, min.features = 200)
  cells  <- colnames(full)
  counts <- counts[, cells]
  rm(full); gc(verbose = FALSE)
  sizes <- c(SIZES_ALL, if (ds %in% LARGE_DATASETS) SIZES_LARGE)
  sizes <- sizes[sizes <= length(cells)]
  message(sprintf("%s: %d cells; subsample sizes: %s", ds, length(cells),
                  paste(sizes, collapse = ", ")))

  tasks <- expand.grid(size = sizes, seed = seeds)
  res <- parallel::mclapply(seq_len(nrow(tasks)), function(i) {
    n <- tasks$size[i]; s <- tasks$seed[i]
    out <- file.path(out_dir, sprintf("%s__n%d__%s_s%03d.rds", ds, n, tolower(args$blas), s))
    if (file.exists(out)) return("skip")
    set.seed(s)
    keep <- sort(sample.int(length(cells), n))
    obj <- Seurat::CreateSeuratObject(counts = counts[, keep], project = ds, min.cells = 3)
    obj <- Seurat::NormalizeData(obj, normalization.method = params$normalize$method,
                                 scale.factor = params$normalize$scale_factor, verbose = FALSE)
    obj <- Seurat::FindVariableFeatures(obj,
                                        selection.method = params$variable_features$selection_method,
                                        nfeatures = params$variable_features$nfeatures,
                                        verbose = FALSE)
    hvf <- HVFInfo(obj)
    saveRDS(list(dataset = ds, blas = args$blas, seed = s, n_cells = ncol(obj),
                 n_genes = nrow(obj), hvg = VariableFeatures(obj),
                 std_var = setNames(hvf$variance.standardized, rownames(hvf)),
                 n_cells_detected = Matrix::rowSums(GetAssayData(obj, layer = "counts") > 0)),
            out)
    "done"
  }, mc.cores = max(1, N_CORES), mc.preschedule = FALSE)
  failed <- sapply(res, inherits, "try-error")
  if (any(failed)) stop("Task(s) failed in ", ds, ":\n", paste(unlist(res[failed]), collapse = "\n"))
  message(sprintf("[DONE] %s: %d computed, %d skipped", ds, sum(res == "done"), sum(res == "skip")))
  rm(counts); gc(verbose = FALSE)
}
