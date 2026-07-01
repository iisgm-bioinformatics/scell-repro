#!/usr/bin/env Rscript
# =============================================================================
# 42_generate_supp_tables.R — Per-dataset supplementary tables (S2-S9)
# =============================================================================
# Fills the per-dataset detail tables that the main-text summary tables expand,
# from the committed per-comparison CSVs in results/csv/. Emits, per table:
#   * results/csv/<name>_summary.csv   (the machine-readable summary)
#   * results/tables/supp/<name>.tex   (a LaTeX tabular body to paste/inspect)
#   * results/tables/supp/<name>.md    (the markdown twin)
# and prints each table to the log for verification.
#
# Tables:
#   blas_summary   isa_summary   coretype_summary   threading_summary
#   host_docker_summary   dims_sensitivity   davis_kahan   marrow_gap
#
# All counts are over 4 datasets x 30 seeds. ARI=1 / KNN-identical counts are
# out of 30 per (dataset, pair). Frobenius is the mean sign-aligned residual.
# =============================================================================

suppressPackageStartupMessages(library(data.table))
source(here::here("src/R/paths.R"))

OUT <- file.path(RESULTS_DIR, "tables", "supp")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

DS_ORDER <- DATASETS
ds_factor <- function(x) factor(x, levels = DS_ORDER)
rd <- function(name) fread(csv_path(name))

# --- formatting helpers ------------------------------------------------------
frac  <- function(k, n) sprintf("%d/%d", as.integer(k), as.integer(n))
g2    <- function(x) ifelse(x == 0, "0", formatC(x, format = "g", digits = 2))
knn_true <- function(v) sum(toupper(as.character(v)) == "TRUE")

# Emit a data.frame as LaTeX tabular body + markdown + summary CSV.
emit <- function(df, name, align, header) {
  fwrite(df, file.path(CSV_DIR, paste0(name, "_summary.csv")))
  # LaTeX
  texrow <- function(r) paste(paste(gsub("_", "\\\\_", r), collapse = " & "), "\\\\")
  tex <- c(sprintf("\\begin{tabular}{%s}", align), "\\toprule",
           paste(paste(header, collapse = " & "), "\\\\"), "\\midrule",
           apply(df, 1, texrow),
           "\\botrule", "\\end{tabular}")
  writeLines(tex, file.path(OUT, paste0(name, ".tex")))
  # Markdown
  md <- c(paste("|", paste(header, collapse = " | "), "|"),
          paste("|", paste(rep("---", length(header)), collapse = " | "), "|"),
          apply(df, 1, function(r) paste("|", paste(r, collapse = " | "), "|")))
  writeLines(md, file.path(OUT, paste0(name, ".md")))
  cat("\n===", name, "===\n"); print(df, row.names = FALSE)
  invisible(df)
}

# =============================================================================
# Invariance tables (S2-S6): generic builder
# =============================================================================
# annoy/rann: data.table(dataset, pair, ari)
# knn       : data.table(dataset, pair, knn_identical)
# frob      : data.table(dataset, pair, frob)
# pair_levels: ordered character vector of pair labels
invariance_table <- function(annoy, rann, knn, frob, pair_levels) {
  a <- annoy[, .(ari1_a = sum(ari == 1), n_a = .N), by = .(dataset, pair)]
  r <- rann[,  .(ari1_r = sum(ari == 1), n_r = .N), by = .(dataset, pair)]
  k <- knn[,   .(knn_id = knn_true(knn_identical), n_k = .N), by = .(dataset, pair)]
  f <- frob[,  .(frob_mean = mean(frob)), by = .(dataset, pair)]
  m <- Reduce(function(x, y) merge(x, y, by = c("dataset", "pair"), all = TRUE),
              list(a, r, k, f))
  m <- m[order(ds_factor(dataset), match(pair, pair_levels))]
  data.frame(
    Dataset       = m$dataset,
    Pair          = m$pair,
    `ARI=1 (Annoy)` = frac(m$ari1_a, m$n_a),
    `ARI=1 (RANN)`  = frac(m$ari1_r, m$n_r),
    `KNN ident.`    = frac(m$knn_id, m$n_k),
    `mean ||D||_F`  = g2(m$frob_mean),
    check.names = FALSE)
}
INV_ALIGN  <- "llcccc"
INV_HEADER <- c("Dataset", "Pair", "ARI$=$1 (Annoy)", "ARI$=$1 (RANN)",
                "KNN ident.", "mean $\\lVert\\Delta\\rVert_F$")

# --- S2: BLAS ----------------------------------------------------------------
blas_ord <- c("netlib", "openblas", "mkl")
blas_lab <- c(netlib = "NETLIB", openblas = "OpenBLAS", mkl = "MKL")
pl <- function(a, b) {
  a <- tolower(a); b <- tolower(b)
  p <- mapply(function(x, y) {
    v <- c(x, y)[order(match(c(x, y), blas_ord))]
    paste(blas_lab[v[1]], blas_lab[v[2]], sep = " vs ")
  }, a, b)
  unname(p)
}
blas_pairs <- c("NETLIB vs OpenBLAS", "NETLIB vs MKL", "OpenBLAS vs MKL")
ba <- rd("blas_annoy_results.csv")[, .(dataset, pair = pl(ref_blas, test_blas), ari)]
br <- rd("blas_exact_results.csv")[, .(dataset, pair = pl(ref_blas, test_blas), ari)]
bk <- rd("blas_knn_identity.csv")[, .(dataset, pair = pl(blas1, blas2), knn_identical)]
bf <- rd("blas_pca_drift.csv")[, .(dataset, pair = pl(blas1, blas2), frob = aligned_frob)]
emit(invariance_table(ba, br, bk, bf, blas_pairs), "blas_summary", INV_ALIGN, INV_HEADER)

# --- S3: ISA (test vs AVX-512 reference) ------------------------------------
isa_lab <- c(avx2 = "AVX-512 vs AVX2", sse4_2 = "AVX-512 vs SSE4.2")
isa_pairs <- unname(isa_lab[c("avx2", "sse4_2")])
ia <- rd("isa_annoy_results.csv")[, .(dataset, pair = isa_lab[test_isa], ari)]
ir <- rd("isa_rann_results.csv")[, .(dataset, pair = isa_lab[test_isa], ari)]
ik <- rd("isa_knn_identity.csv")[, .(dataset, pair = isa_lab[isa2], knn_identical)]
# ISA Frobenius: combine the two PC ranges per (dataset,seed,pair) in quadrature
ifr <- rd("isa_pca_drift_by_range.csv")
ifr <- ifr[, .(frob = sqrt(sum(frob^2))), by = .(dataset, seed, pair = isa_lab[isa2])]
emit(invariance_table(ia, ir, ik, ifr[, .(dataset, pair, frob)], isa_pairs),
     "isa_summary", INV_ALIGN, INV_HEADER)

# --- S4: coretype (test vs native SKYLAKEX) ---------------------------------
ct_lab <- c(PRESCOTT = "SkylakeX vs Prescott", NEHALEM = "SkylakeX vs Nehalem",
            HASWELL = "SkylakeX vs Haswell", ZEN = "SkylakeX vs Zen")
ct_pairs <- unname(ct_lab[c("PRESCOTT", "NEHALEM", "HASWELL", "ZEN")])
ca <- rd("coretype_annoy.csv")[, .(dataset, pair = ct_lab[coretype], ari)]
cr <- rd("coretype_rann.csv")[, .(dataset, pair = ct_lab[coretype], ari)]
ck <- rd("coretype_knn_identity.csv")[, .(dataset, pair = ct_lab[toupper(coretype)], knn_identical)]
cf <- rd("coretype_pca_drift.csv")[, .(dataset, pair = ct_lab[coretype], frob = frob_aligned)]
emit(invariance_table(ca, cr, ck, cf, ct_pairs), "coretype_summary", INV_ALIGN, INV_HEADER)

# --- S5: threading (tN vs t1) ------------------------------------------------
th_lab <- c(`2` = "t1 vs t2", `4` = "t1 vs t4")
th_pairs <- unname(th_lab[c("2", "4")])
ta <- rd("threading_annoy_results.csv")[, .(dataset, pair = th_lab[as.character(threads)], ari)]
tr <- rd("threading_exact_results.csv")[, .(dataset, pair = th_lab[as.character(threads)], ari)]
tk <- rd("threading_knn_identity.csv")[, .(dataset, pair = th_lab[as.character(threads)], knn_identical)]
tf <- rd("threading_pca_drift.csv")[, .(dataset, pair = th_lab[as.character(threads)], frob = aligned_frob)]
emit(invariance_table(ta, tr, tk, tf, th_pairs), "threading_summary", INV_ALIGN, INV_HEADER)

# --- S6: host vs Docker (per BLAS) ------------------------------------------
hd_lab <- c(netlib = "host vs Docker (NETLIB)", openblas = "host vs Docker (OpenBLAS)")
hd_pairs <- unname(hd_lab[c("netlib", "openblas")])
ha <- rd("host_vs_docker_annoy.csv")[, .(dataset, pair = hd_lab[blas], ari)]
hr <- rd("host_vs_docker_rann.csv")[, .(dataset, pair = hd_lab[blas], ari)]
hk <- rd("host_vs_docker_knn_identity.csv")[, .(dataset, pair = hd_lab[blas], knn_identical)]
hf <- rd("host_vs_docker_pca_drift.csv")[, .(dataset, pair = hd_lab[blas], frob = frob_signed)]
emit(invariance_table(ha, hr, hk, hf, hd_pairs), "host_docker_summary", INV_ALIGN, INV_HEADER)

# =============================================================================
# S7: per-pair perfect-ARI fractions at dims = 1:50 (RANN + Annoy)
# =============================================================================
# Robust level extraction from keys like "mkl-avx2", "openblas_haswell", "netlib"
isa_pair_of <- function(x) {
  out <- rep(NA_character_, length(x))
  out[grepl("avx2", x, ignore.case = TRUE)] <- isa_pairs[1]
  out[grepl("sse4", x, ignore.case = TRUE)] <- isa_pairs[2]
  out
}
ct_pair_of <- function(x) {
  out <- rep(NA_character_, length(x))
  for (k in names(ct_lab)) out[grepl(k, x, ignore.case = TRUE)] <- ct_lab[[k]]
  out
}
blas_tok <- function(x) {
  out <- rep(NA_character_, length(x))
  for (k in c("netlib", "openblas", "mkl")) out[grepl(k, x, ignore.case = TRUE)] <- k
  out
}
perfect <- function(dt) dt[dims == 50, .(perfect = sum(ari == 1), n = .N), by = pair]
# RANN: BLAS (sensitivity_dims_ari) + ISA + coretype
r_blas <- rd("sensitivity_dims_ari.csv")[, .(pair = pl(ref_blas, test_blas), dims, ari)]
r_isa  <- rd("sensitivity_dims_isa_ari.csv")[, .(pair = isa_pair_of(test), dims, ari)]
r_ct   <- rd("sensitivity_dims_coretype_ari.csv")[, .(pair = ct_pair_of(test), dims, ari)]
rann_p <- rbindlist(list(perfect(r_blas), perfect(r_isa), perfect(r_ct)))
# Annoy: all factors in one CSV (pair from ref_key/test_key)
an <- rd("sensitivity_dims_annoy_ari.csv")
mk_pair <- function(factor, ref_key, test_key) {
  out <- character(length(factor))
  bi <- factor == "BLAS";     out[bi] <- pl(blas_tok(ref_key[bi]), blas_tok(test_key[bi]))
  ii <- factor == "ISA";      out[ii] <- isa_pair_of(test_key[ii])
  ci <- factor == "Coretype"; out[ci] <- ct_pair_of(test_key[ci])
  out
}
an[, pair := mk_pair(factor, ref_key, test_key)]
annoy_p <- perfect(an[, .(pair, dims, ari)])
dims_pair_order <- c(blas_pairs, isa_pairs, ct_pairs)
m7 <- merge(rann_p[, .(pair, rann = frac(perfect, n))],
            annoy_p[, .(pair, annoy = frac(perfect, n))], by = "pair", all = TRUE)
m7 <- m7[order(match(pair, dims_pair_order))]
s7 <- data.frame(Pair = m7$pair, `RANN perfect` = m7$rann,
                 `Annoy perfect` = m7$annoy, check.names = FALSE)
emit(s7, "dims_sensitivity", "lcc",
     c("Pair", "RANN ARI$=$1 / $n$", "Annoy ARI$=$1 / $n$"))

# =============================================================================
# S8: Davis-Kahan regime-stratified drift x gap (full precision)
# =============================================================================
gd <- rd("eigenvalue_gap_drift.csv")
gd[, product := max_abs_drift_pooled * gap]
gd[, range := fcase(pc <= 10, "PC 1-10", pc <= 30, "PC 11-30",
                    pc <= 40, "PC 31-40", pc <= 49, "PC 41-49", default = NA_character_)]
gd <- gd[!is.na(range)]
s8 <- gd[, .(min = min(product), median = median(product),
             p99 = quantile(product, 0.99), max = max(product)),
         by = .(factor, range)]
range_ord <- c("PC 1-10", "PC 11-30", "PC 31-40", "PC 41-49")
s8 <- s8[order(match(factor, c("BLAS", "ISA", "Coretype")), match(range, range_ord))]
s8d <- data.frame(Factor = s8$factor, Range = s8$range,
                  Min = g2(s8$min), Median = g2(s8$median),
                  `99th pct` = g2(s8$p99), Max = g2(s8$max), check.names = FALSE)
emit(s8d, "davis_kahan", "llcccc",
     c("Factor", "PC range", "Min", "Median", "99th pct", "Max"))

# =============================================================================
# S9: Marrow eigenvalue-gap profile (full precision)
# =============================================================================
mg <- rd("marrow_eigenvalue_gap.csv")
mg_lab <- c(pbmc5k = "pbmc5k", pbmc10k = "pbmc10k", mouse_brain = "mouse_brain",
            heart_e18 = "heart_e18", marrow_p72 = "Marrow (single)",
            marrow_p72_p73 = "Marrow (merged)")
mg_ord <- names(mg_lab)
mg <- mg[order(match(dataset, mg_ord),
               match(range, c("PC 1-10", "PC 11-30", "PC 31-40", "PC 41-49")))]
s9 <- data.frame(
  Dataset = mg_lab[mg$dataset], `PC range` = mg$range,
  `mean gap` = formatC(mg$mean_gap, format = "f", digits = 4),
  `median gap` = formatC(mg$median_gap, format = "f", digits = 4),
  `min gap` = formatC(mg$min_gap, format = "f", digits = 4),
  `mean 1/gap` = formatC(mg$mean_inv_gap, format = "f", digits = 2),
  check.names = FALSE)
emit(s9, "marrow_gap", "llcccc",
     c("Dataset", "PC range", "mean gap", "median gap", "min gap", "mean $1/$gap"))

# =============================================================================
# Verification against published numbers
# =============================================================================
cat("\n=== VERIFICATION ===\n")
pc40 <- gd[range %in% c("PC 1-10", "PC 11-30", "PC 31-40")]
cat(sprintf("Davis-Kahan PC1-40 pooled: median=%.2e (paper 2e-12), 99pct=%.2e (paper 9e-11)\n",
            median(pc40$product), quantile(pc40$product, 0.99)))
pc49 <- gd[range == "PC 41-49"]
cat(sprintf("Davis-Kahan PC41-49 pooled: 99pct=%.2e (paper 4e-3)\n",
            quantile(pc49$product, 0.99)))
cat("Done.\n")
