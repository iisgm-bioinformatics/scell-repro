#!/usr/bin/env Rscript
# =============================================================================
# run_pca.R — PCA-only runs for the npcs / solver-convergence experiment
# =============================================================================
# Preprocesses one dataset exactly as the main pipeline does (01_preprocess.R,
# config/experiment_params.yaml) and then computes the PCA under several solver
# settings, for several seeds, inside whichever BLAS container it is run in:
#
#   npcs50         RunPCA(npcs = 50)                 pipeline setting (reference)
#   npcs80         RunPCA(npcs = 80)
#   npcs100        RunPCA(npcs = 100)
#   npcs50_tight   RunPCA(npcs = 50, tol = 1e-10, maxit = 10000)   tighter irlba
#   full_svd       RunPCA(npcs = 50, approx = FALSE)  full (non-iterative) SVD
#
# Only the cell embeddings and standard deviations are stored (no UMAP, no
# clustering): clustering is done downstream by src/R/44_npcs_convergence.R.
#
# Usage (inside a container, see workflows/run_npcs_convergence.sh):
#   Rscript workflows/npcs_convergence/run_pca.R --dataset pbmc5k --blas NETLIB
#
# Output: results/<out-subdir>/<dataset>__<blas>_s<seed>__<condition>.rds
#   (out-subdir: npcs_convergence by default; the larger datasets use
#   npcs_convergence_large, see workflows/run_npcs_convergence.sh)
# =============================================================================

suppressPackageStartupMessages({
  library(argparse)
  library(Seurat)
  library(here)
})

source(here("src", "R", "config.R"))
source(here("src", "R", "utils", "logging.R"))
source(here("src", "R", "utils", "blas_check.R"))
source(here("src", "R", "01_preprocess.R"))

parser <- ArgumentParser(description = "PCA-only runs for the npcs experiment")
parser$add_argument("--dataset", required = TRUE)
parser$add_argument("--blas",    required = TRUE)
parser$add_argument("--seeds",   default = paste(1:30, collapse = ","))
parser$add_argument("--out-subdir", default = "npcs_convergence", dest = "out_subdir")
args <- parser$parse_args()

config    <- load_config()
params    <- config$params$pipeline
ds_config <- config$datasets[[args$dataset]]
if (is.null(ds_config)) stop("Unknown dataset: ", args$dataset)
seeds <- as.integer(strsplit(args$seeds, ",")[[1]])

out_dir <- here("results", args$out_subdir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

print_blas_summary()
verify_blas(args$blas, strict = FALSE)

CONDITIONS <- list(
  npcs50       = list(npcs = params$pca$npcs),
  npcs80       = list(npcs = 80),
  npcs100      = list(npcs = 100),
  npcs50_tight = list(npcs = params$pca$npcs, tol = 1e-10, maxit = 10000),
  full_svd     = list(npcs = params$pca$npcs, approx = FALSE)
)

# The larger datasets are stored as Matrix Market directories, as in the pipeline.
is_mtx <- identical(ds_config$format, "mtx")
data_file <- file.path(config$paths$data,
                       paste0(ds_config$output_prefix, if (is_mtx) "_filtered_mtx" else "_filtered.h5"))
obj <- if (is_mtx) Seurat::Read10X(data_file) else Seurat::Read10X_h5(data_file)
obj <- Seurat::CreateSeuratObject(counts = obj, project = args$dataset,
                                  min.cells = 3, min.features = 200)
obj <- run_preprocess(obj, params)$obj
message("Cells: ", ncol(obj), " | Genes: ", nrow(obj))

for (s in seeds) for (cond in names(CONDITIONS)) {
  out <- file.path(out_dir, sprintf("%s__%s_s%03d__%s.rds",
                                    args$dataset, tolower(args$blas), s, cond))
  if (file.exists(out)) { message("[SKIP] ", basename(out)); next }
  t0  <- proc.time()
  red <- do.call(Seurat::RunPCA,
                 c(list(object = obj, seed.use = s, verbose = FALSE), CONDITIONS[[cond]]))
  el  <- (proc.time() - t0)[["elapsed"]]
  saveRDS(list(dataset = args$dataset, blas = args$blas, seed = s, condition = cond,
               settings   = CONDITIONS[[cond]],
               embeddings = Embeddings(red, "pca"),
               sdev       = Stdev(red, "pca"),
               wall_s     = el),
          out)
  message(sprintf("[DONE] %s  (%.1fs)", basename(out), el))
}
