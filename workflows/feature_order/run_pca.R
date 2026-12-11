#!/usr/bin/env Rscript
# =============================================================================
# run_pca.R — PCA with the order of the variable features imposed
# =============================================================================
# FindVariableFeatures returns the selected genes ordered by standardised
# variance. That value differs between BLAS libraries at rounding level, so
# near-tied genes can come out in a different order, and RunPCA passes the
# scaled matrix to the solver with its rows in that order.
#
# This runner preprocesses one dataset exactly as the main pipeline does and
# then computes the pipeline PCA (npcs and solver defaults unchanged) three
# times per seed, with the variable features in the order found by each of the
# three BLAS libraries in the main grid (read from the stored seed-1 runs; the
# order does not depend on the seed):
#
#   order-netlib | order-openblas | order-mkl
#
# Run inside each BLAS container, this gives every (library, order)
# combination, which separates the effect of the library that computes the PCA
# from the effect of the feature order.
#
# Usage (inside a container, see workflows/run_feature_order.sh):
#   Rscript workflows/feature_order/run_pca.R --dataset pbmc5k --blas NETLIB
#
# Output: results/feature_order/<dataset>__<blas>_s<seed>__order-<lib>.rds
#   (--out-subdir sets another subdirectory of results/, for the larger datasets)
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

parser <- ArgumentParser(description = "PCA with imposed variable-feature order")
parser$add_argument("--dataset", required = TRUE)
parser$add_argument("--blas",    required = TRUE)
parser$add_argument("--seeds",   default = paste(1:30, collapse = ","))
parser$add_argument("--out-subdir", default = "feature_order", dest = "out_subdir")
args <- parser$parse_args()

config    <- load_config()
params    <- config$params$pipeline
ds_config <- config$datasets[[args$dataset]]
if (is.null(ds_config)) stop("Unknown dataset: ", args$dataset)
seeds <- as.integer(strsplit(args$seeds, ",")[[1]])
ORDER_LIBS <- c("netlib", "openblas", "mkl")

out_dir <- here("results", args$out_subdir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

print_blas_summary()
verify_blas(args$blas, strict = FALSE)

is_mtx    <- identical(ds_config$format, "mtx")   # the larger datasets
data_file <- file.path(config$paths$data,
                       paste0(ds_config$output_prefix, if (is_mtx) "_filtered_mtx" else "_filtered.h5"))
obj <- if (is_mtx) Seurat::Read10X(data_file) else Seurat::Read10X_h5(data_file)
obj <- Seurat::CreateSeuratObject(counts = obj, project = args$dataset,
                                  min.cells = 3, min.features = 200)
obj <- run_preprocess(obj, params)$obj
message("Cells: ", ncol(obj), " | Genes: ", nrow(obj))

# Feature order of each library, from the stored main-grid runs
stored_order <- lapply(ORDER_LIBS, function(lib) {
  rid <- sprintf("%s__docker_%s_t1_s001_v540", args$dataset, lib)
  VariableFeatures(readRDS(here("results", "runs", rid, paste0(rid, ".rds"))))
})
names(stored_order) <- ORDER_LIBS
own <- VariableFeatures(obj)
# A library may select a different SET of features (68k PBMC dataset). The
# object is then scaled again on the stored list of that library, as the runs
# with a fixed feature list do (workflows/large_dataset/run_fixed_hvg.R).
obj_for <- list()
for (lib in ORDER_LIBS) {
  same_set <- setequal(own, stored_order[[lib]])
  if (same_set) {
    obj_for[[lib]] <- obj
    message(sprintf("Order of %-8s vs order computed here: identical = %s, positions differing = %d",
                    lib, identical(own, stored_order[[lib]]), sum(own != stored_order[[lib]])))
  } else {
    if (!is_mtx) stop("Variable-feature set differs from the stored ", lib, " run")
    x <- obj
    VariableFeatures(x) <- stored_order[[lib]]
    obj_for[[lib]] <- Seurat::ScaleData(x, verbose = FALSE)
    rm(x)
    message(sprintf("List of %-8s vs list computed here: %d of %d features shared; scaled again",
                    lib, length(intersect(own, stored_order[[lib]])), length(own)))
  }
}

for (s in seeds) for (lib in ORDER_LIBS) {
  out <- file.path(out_dir, sprintf("%s__%s_s%03d__order-%s.rds",
                                    args$dataset, tolower(args$blas), s, lib))
  if (file.exists(out)) { message("[SKIP] ", basename(out)); next }
  red <- Seurat::RunPCA(obj_for[[lib]], features = stored_order[[lib]], npcs = params$pca$npcs,
                        seed.use = s, verbose = FALSE)
  saveRDS(list(dataset = args$dataset, blas = args$blas, seed = s, order = lib,
               order_is_own = identical(own, stored_order[[lib]]),
               embeddings = Embeddings(red, "pca"),
               sdev       = Stdev(red, "pca")),
          out)
  message("[DONE] ", basename(out))
}
