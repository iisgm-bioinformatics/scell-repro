#!/usr/bin/env Rscript
# =============================================================================
# run_fixed_hvg.R — Large dataset with the variable-feature set held fixed
# =============================================================================
# On the large dataset the BLAS libraries can select slightly different sets of
# variable features: standardised variances differ between libraries at the
# 1e-12 level, and when several genes are tied at the nfeatures cut-off that is
# enough to change which of them are kept. This script separates that effect
# from the PCA: it runs the pipeline in the current BLAS container but with the
# variable-feature set taken from a reference BLAS run, so that every library
# decomposes the same matrix.
#
# Steps are the pipeline's own (01_preprocess.R parameters); only the feature
# set passed to ScaleData / RunPCA is replaced. Per seed it stores the cluster
# labels and the PCA embedding.
#
# Usage (inside a container, see workflows/run_large_dataset_fixed_hvg.sh):
#   Rscript workflows/large_dataset/run_fixed_hvg.R --blas OPENBLAS \
#       --ref-blas NETLIB --seeds 1,2,3
#
# Output: results/large_dataset_fixed_hvg/<dataset>__<blas>_s<seed>.rds
#
# For the instruction-set and kernel factors
# (workflows/run_large_dataset_fixed_hvg_factors.sh) the container is started
# with MKL_ENABLE_INSTRUCTIONS or OPENBLAS_CORETYPE and three more options
# apply: --ref-arm names the stored run whose features are imposed (as in the
# run identifiers, e.g. docker_mkl-avx512_t1), --label the setting under test
# (used in the output file name) and --out-subdir the directory under results/.
# =============================================================================

suppressPackageStartupMessages({
  library(argparse)
  library(Seurat)
  library(here)
})

source(here("src", "R", "config.R"))
source(here("src", "R", "paths.R"))
source(here("src", "R", "utils", "logging.R"))
source(here("src", "R", "utils", "blas_check.R"))

parser <- ArgumentParser(description = "Large dataset with a fixed variable-feature set")
parser$add_argument("--dataset",  default = LARGE_DATASET)
parser$add_argument("--blas",     required = TRUE)
parser$add_argument("--ref-blas", default = "NETLIB", dest = "ref_blas")
parser$add_argument("--seeds",    default = paste(LARGE_DATASET_SEEDS, collapse = ","))
parser$add_argument("--ref-arm",    default = NULL, dest = "ref_arm")
parser$add_argument("--label",      default = NULL)
parser$add_argument("--out-subdir", default = "large_dataset_fixed_hvg", dest = "out_subdir")
args <- parser$parse_args()

config    <- load_config()
params    <- config$params$pipeline
ds        <- args$dataset
if (!ds %in% LARGE_DATASETS) stop("Unknown supplementary dataset: ", ds)
ds_config <- config$datasets[[ds]]
seeds     <- as.integer(strsplit(args$seeds, ",")[[1]])

ref_arm <- if (is.null(args$ref_arm)) sprintf("docker_%s_t1", tolower(args$ref_blas)) else args$ref_arm
label   <- if (is.null(args$label)) tolower(args$blas) else args$label
out_dir <- here("results", args$out_subdir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

print_blas_summary()
verify_blas(args$blas, strict = FALSE)
message(sprintf("Setting under test: %s | features of: %s | MKL_ENABLE_INSTRUCTIONS='%s' OPENBLAS_CORETYPE='%s'",
                label, ref_arm, Sys.getenv("MKL_ENABLE_INSTRUCTIONS"), Sys.getenv("OPENBLAS_CORETYPE")))

# Reference feature set: the variable features of the reference-BLAS run
# (selection does not depend on the seed, so seed 1 is used).
ref_id  <- sprintf("%s__%s_s001_v540", ds, ref_arm)
ref_hvg <- VariableFeatures(readRDS(file.path(RUNS_DIR, ref_id, paste0(ref_id, ".rds"))))

obj <- Seurat::Read10X(file.path(config$paths$data, paste0(ds_config$output_prefix, "_filtered_mtx")))
obj <- Seurat::CreateSeuratObject(counts = obj, project = ds, min.cells = 3, min.features = 200)
obj <- Seurat::NormalizeData(obj, normalization.method = params$normalize$method,
                             scale.factor = params$normalize$scale_factor, verbose = FALSE)
obj <- Seurat::FindVariableFeatures(obj, selection.method = params$variable_features$selection_method,
                                    nfeatures = params$variable_features$nfeatures, verbose = FALSE)
own_hvg <- VariableFeatures(obj)
message(sprintf("Own vs reference variable features: %d shared of %d",
                length(intersect(own_hvg, ref_hvg)), length(ref_hvg)))

VariableFeatures(obj) <- ref_hvg
obj <- Seurat::ScaleData(obj, verbose = FALSE)

for (s in seeds) {
  out <- file.path(out_dir, sprintf("%s__%s_s%03d.rds", ds, label, s))
  if (file.exists(out)) { message("[SKIP] ", basename(out)); next }
  x <- Seurat::RunPCA(obj, npcs = params$pca$npcs, seed.use = s, verbose = FALSE)
  x <- Seurat::FindNeighbors(x, dims = 1:params$neighbors$dims,
                             k.param = params$neighbors$k_param, verbose = FALSE)
  x <- Seurat::FindClusters(x, resolution = params$clusters$resolution,
                            algorithm = params$clusters$algorithm,
                            random.seed = s, verbose = FALSE)
  saveRDS(list(dataset = ds, blas = args$blas, ref_blas = args$ref_blas, seed = s,
               label = label, ref_arm = ref_arm,
               n_shared_hvg = length(intersect(own_hvg, ref_hvg)),
               clusters   = setNames(as.character(x$seurat_clusters), colnames(x)),
               embeddings = Embeddings(x, "pca"),
               snn        = x@graphs$RNA_snn),
          out)
  message("[DONE] ", basename(out))
  rm(x); gc(verbose = FALSE)
}
