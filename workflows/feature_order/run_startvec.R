#!/usr/bin/env Rscript
# =============================================================================
# run_startvec.R — PCA with a different feature order and a matched start vector
# =============================================================================
# run_pca.R shows that the last computed components depend on the order of the
# variable features. This runner tests one explanation. RunPCA calls
# set.seed(seed.use) and irlba then draws its starting vector with
# rnorm(number of features): entry j of the vector multiplies the j-th feature.
# When the features come in another order, the same vector is applied to a
# permuted matrix, i.e. the iteration starts from a different point.
#
# For each seed, with the NETLIB order as reference:
#   start-default  NETLIB order, start vector drawn here and passed explicitly
#                  (control: must reproduce the default RunPCA of run_pca.R)
#   start-matched  OpenBLAS order and MKL order, with the start vector permuted
#                  so that every gene keeps the entry it has under the NETLIB
#                  order (same problem, same starting point, rows permuted)
#
# If the starting point explains the order effect, the start-matched
# embeddings agree with the NETLIB-order embedding to rounding level in all
# components, whereas the default ones (run_pca.R) do not.
#
# Usage (inside a container, see workflows/run_feature_order.sh):
#   Rscript workflows/feature_order/run_startvec.R --dataset pbmc5k --blas NETLIB
#
# Output: results/feature_order/<dataset>__<blas>_s<seed>__startvec-<lib>.rds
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

parser <- ArgumentParser(description = "PCA with imposed feature order and matched start vector")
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

REF <- "netlib"
for (s in seeds) {
  set.seed(s)                                  # as RunPCA does with seed.use
  v_ref <- rnorm(length(stored_order[[REF]]))  # as irlba does when v is NULL
  for (lib in ORDER_LIBS) {
    out <- file.path(out_dir, sprintf("%s__%s_s%03d__startvec-%s.rds",
                                      args$dataset, tolower(args$blas), s, lib))
    if (file.exists(out)) { message("[SKIP] ", basename(out)); next }
    # entry of each gene under the reference order, moved to its position here
    v <- v_ref[match(stored_order[[lib]], stored_order[[REF]])]
    # features absent from the reference list (a library that selects another
    # set) take, in order, the entries of the reference features absent here
    if (anyNA(v)) v[is.na(v)] <- v_ref[!stored_order[[REF]] %in% stored_order[[lib]]]
    red <- Seurat::RunPCA(obj_for[[lib]], features = stored_order[[lib]], npcs = params$pca$npcs,
                          seed.use = s, v = v, verbose = FALSE)
    saveRDS(list(dataset = args$dataset, blas = args$blas, seed = s, order = lib,
                 start_reference = REF,
                 embeddings = Embeddings(red, "pca"),
                 sdev       = Stdev(red, "pca")),
            out)
    message("[DONE] ", basename(out))
  }
}
