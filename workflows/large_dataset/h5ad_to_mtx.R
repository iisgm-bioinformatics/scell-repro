#!/usr/bin/env Rscript
# =============================================================================
# h5ad_to_mtx.R — Convert the raw counts of an AnnData .h5ad file to 10x MEX
# =============================================================================
# The human lung dataset (Travaglini et al. 2020; Zenodo record 7904640) is
# distributed as an AnnData file. This script writes its raw integer counts
# (/raw/X, CSR) as a 10x-style directory (matrix.mtx, genes.tsv, barcodes.tsv)
# so that the unmodified pipeline can read it with Seurat::Read10X, like the
# other dataset flagged `format: "mtx"` in config/datasets.yaml.
#
# No cell or gene is filtered here; genes are named by /raw/var/feature_name.
# The cell annotation of the authors is written alongside as annotation.tsv
# (barcode, free_annotation, cell_type, compartment, tissue, donor_id); it is
# not read by the pipeline, only by src/R/51_dims_annotation.R.
#
# Usage (inside any of the containers):
#   Rscript workflows/large_dataset/h5ad_to_mtx.R <in.h5ad> <out_dir>
#   Rscript workflows/large_dataset/h5ad_to_mtx.R <in.h5ad> <out_dir> annotation-only
# =============================================================================

suppressPackageStartupMessages({
  library(hdf5r)
  library(Matrix)
})

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 2:3) stop("Usage: h5ad_to_mtx.R <in.h5ad> <out_dir> [annotation-only]")
annotation_only <- length(args) == 3 && args[3] == "annotation-only"
f <- H5File$new(args[1], mode = "r")
out_dir <- args[2]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

categorical <- function(g) g[["categories"]][][g[["codes"]][] + 1L]

obs      <- f[["obs"]]
barcodes <- obs[[h5attr(obs, "_index")]][]
stopifnot(!anyDuplicated(barcodes))
ann_cols <- c("free_annotation", "cell_type", "compartment", "tissue", "donor_id")
ann <- data.frame(barcode = barcodes,
                  lapply(setNames(ann_cols, ann_cols), function(n) categorical(obs[[n]])))
write.table(ann, file.path(out_dir, "annotation.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE)
cat(sprintf("Wrote annotation of %d cells (%d free_annotation labels) to %s\n",
            nrow(ann), length(unique(ann$free_annotation)), out_dir))
if (annotation_only) quit(save = "no")

x <- f[["raw/X"]]
stopifnot(identical(h5attr(x, "encoding-type"), "csr_matrix"))
shape <- h5attr(x, "shape")                       # cells x genes
vals  <- x[["data"]][]
stopifnot(all(vals == round(vals)))               # raw integer counts
# CSR of (cells x genes) is the CSC of its transpose (genes x cells)
m <- sparseMatrix(i = x[["indices"]][] + 1L, p = x[["indptr"]][], x = as.numeric(vals),
                  dims = c(shape[2], shape[1]))

genes_id   <- f[["raw/var/feature_id"]][]
genes_name <- categorical(f[["raw/var/feature_name"]])
stopifnot(length(genes_id) == nrow(m), length(barcodes) == ncol(m))

writeMM(m, file.path(out_dir, "matrix.mtx"))
write.table(data.frame(genes_id, genes_name), file.path(out_dir, "genes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
writeLines(barcodes, file.path(out_dir, "barcodes.tsv"))
cat(sprintf("Wrote %d genes x %d cells, %d non-zero counts, to %s\n",
            nrow(m), ncol(m), length(vals), out_dir))
