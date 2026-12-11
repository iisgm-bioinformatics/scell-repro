#!/usr/bin/env Rscript
# =============================================================================
# 42_generate_supp_tables.R — Supplementary tables
# =============================================================================
# Builds the supplementary tables from the per-comparison CSVs in results/csv/
# (written by the analysis scripts). Emits, per table:
#   * results/csv/<name>_summary.csv   (the machine-readable summary)
#   * results/tables/supp/<name>.tex   (a LaTeX tabular body to paste/inspect)
#   * results/tables/supp/<name>.md    (the markdown twin)
# and prints each table to the log for verification.
#
# Tables: the per-dataset invariance summaries of the five factors
# (blas_summary, isa_summary, coretype_summary, threading_summary,
# host_docker_summary), dims_sensitivity, davis_kahan, marrow_gap, and one
# table per later section of this file (configurations, MKL threading, feature
# order, solver settings, variable features, larger datasets, macOS, UMAP).
#
# In the invariance summaries ARI=1 / KNN-identical counts are out of 30 per
# (dataset, pair). Frobenius is the sign-aligned residual: its mean over the
# 30 seeds for BLAS, ISA and threading; seed 1 for coretype and host-Docker,
# whose drift tables hold one seed.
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

# A long column header is set on several lines (LaTeX output only), so that the
# width of a column follows its values and wide tables stay legible. Words are
# kept whole; a formula ($...$) or a command with its argument (\\cmd{...}) counts
# as one word.
wrap_header <- function(h, width = 13) {
  vapply(h, function(x) {
    tok <- regmatches(x, gregexpr("\\$[^$]*\\$[^ ]*|\\\\[A-Za-z]+\\{[^}]*\\}[^ ]*|[^ ]+", x))[[1]]
    if (length(tok) < 2 || nchar(x) <= width) return(x)
    lines <- character(0); cur <- ""
    for (t in tok) {
      if (cur == "") cur <- t
      else if (nchar(cur) + 1 + nchar(t) <= width) cur <- paste(cur, t)
      else { lines <- c(lines, cur); cur <- t }
    }
    lines <- c(lines, cur)
    if (length(lines) == 1) x else sprintf("\\shortstack{%s}", paste(lines, collapse = "\\\\"))
  }, character(1), USE.NAMES = FALSE)
}

# Emit a data.frame as LaTeX tabular body + markdown + summary CSV.
# csv_df: rows written to <name>_summary.csv when the table also holds rows of
# the larger datasets (those go to <name>_large_summary.csv), so that the
# summary of the full-grid datasets does not depend on which larger-dataset
# analyses have been run.
emit <- function(df, name, align, header, csv_df = df, large_df = NULL) {
  fwrite(csv_df, file.path(CSV_DIR, paste0(name, "_summary.csv")))
  if (!is.null(large_df)) fwrite(large_df, file.path(CSV_DIR, paste0(name, "_large_summary.csv")))
  # In the LaTeX and markdown tables (not in the CSV) integers and counts of
  # the form k/n are written with a thousands separator, as in the text.
  thousands <- function(r, sep) {
    r <- as.character(r)
    # integers separated by "/", alone or followed by a bracket: "1150 (25.5%)"
    # (a decimal part stays with the tail: "2364.5" -> "2,364.5")
    m <- regmatches(r, regexec("^(\\s*[0-9]+(?:\\s*/\\s*[0-9]+)*)((?:\\.[0-9]+)?\\s*(?:\\(.*\\))?\\s*)$", r, perl = TRUE))
    hit <- lengths(m) == 3
    head <- vapply(m[hit], `[`, "", 2); tail <- vapply(m[hit], `[`, "", 3)
    r[hit] <- paste0(gsub("([0-9])(?=([0-9]{3})+(?![0-9]))", paste0("\\1", sep), head, perl = TRUE),
                     tail)
    # a range with equal bounds ("21--21") is written as the single value
    r <- sub("^(\\s*)([0-9.]+)--\\2(\\s*)$", "\\1\\2\\3", r)
    r
  }
  # LaTeX
  texrow <- function(r) paste(paste(gsub("_", "\\\\_", thousands(r, "{,}")), collapse = " & "), "\\\\")
  tex <- c(sprintf("\\begin{tabular}{%s}", align), "\\toprule",
           paste(paste(wrap_header(header), collapse = " & "), "\\\\"), "\\midrule",
           apply(df, 1, texrow),
           "\\botrule", "\\end{tabular}")
  writeLines(tex, file.path(OUT, paste0(name, ".tex")))
  # Markdown
  md <- c(paste("|", paste(header, collapse = " | "), "|"),
          paste("|", paste(rep("---", length(header)), collapse = " | "), "|"),
          apply(df, 1, function(r) paste("|", paste(thousands(r, ","), collapse = " | "), "|")))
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
INV_HEADER_SEED1 <- c(INV_HEADER[1:5], "$\\lVert\\Delta\\rVert_F$, seed~1")

# --- S2: BLAS ----------------------------------------------------------------
blas_ord <- BLAS_LIBS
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
emit(invariance_table(ca, cr, ck, cf, ct_pairs), "coretype_summary", INV_ALIGN, INV_HEADER_SEED1)

# --- S5: threading (tN vs t1) ------------------------------------------------
th_lab <- c(`2` = "t1 vs t2", `4` = "t1 vs t4")
th_pairs <- unname(th_lab[c("2", "4")])
ta <- rd("threading_annoy_results.csv")[, .(dataset, pair = th_lab[as.character(threads)], ari)]
tr <- rd("threading_exact_results.csv")[, .(dataset, pair = th_lab[as.character(threads)], ari)]
tk <- rd("threading_knn_identity.csv")[, .(dataset, pair = th_lab[as.character(threads)], knn_identical)]
# Frobenius norm over PCs 1-50 from the two ranges of 27_verify_threading_knn_pca.R
tf <- rd("threading_pca_drift_by_range.csv")[, .(frob = sqrt(sum(frob^2))), by = .(dataset, seed, threads)][
  , .(dataset, pair = th_lab[as.character(threads)], frob)]
emit(invariance_table(ta, tr, tk, tf, th_pairs), "threading_summary", INV_ALIGN, INV_HEADER)

# --- S6: host vs Docker (per BLAS) ------------------------------------------
hd_lab <- c(netlib = "host vs Docker (NETLIB)", openblas = "host vs Docker (OpenBLAS)")
hd_pairs <- unname(hd_lab[c("netlib", "openblas")])
ha <- rd("host_vs_docker_annoy.csv")[, .(dataset, pair = hd_lab[blas], ari)]
hr <- rd("host_vs_docker_rann.csv")[, .(dataset, pair = hd_lab[blas], ari)]
hk <- rd("host_vs_docker_knn_identity.csv")[, .(dataset, pair = hd_lab[blas], knn_identical)]
hf <- rd("host_vs_docker_pca_drift.csv")[, .(dataset, pair = hd_lab[blas], frob = frob_signed)]
emit(invariance_table(ha, hr, hk, hf, hd_pairs), "host_docker_summary", INV_ALIGN, INV_HEADER_SEED1)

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
  for (k in BLAS_LIBS) out[grepl(k, x, ignore.case = TRUE)] <- k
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
# larger datasets (34 with a dataset argument): one block each; the pairs of a
# dataset that selected different variable features are kept apart
gl_file  <- function(ds) sprintf("eigenvalue_gap_drift_%s.csv", ds)
gl_avail <- LARGE_DATASETS[file.exists(csv_path(gl_file(LARGE_DATASETS)))]
dk_head  <- c("Factor", "PC range", "Min", "Median", "99th pct", "Max")
if (length(gl_avail) == 0) {
  emit(s8d, "davis_kahan", "llcccc", dk_head)
} else {
  gl <- rbindlist(lapply(gl_avail, function(ds) rd(gl_file(ds))))
  gl[, product := max_abs_drift_pooled * gap]
  gl[, range := fcase(pc <= 10, "PC 1-10", pc <= 30, "PC 11-30",
                      pc <= 40, "PC 31-40", pc <= 49, "PC 41-49", default = NA_character_)]
  gl <- gl[!is.na(range)]
  sl <- gl[, .(min = min(product), median = median(product),
               p99 = quantile(product, 0.99), max = max(product)),
           by = .(dataset, features, factor, range)]
  sl <- sl[order(match(dataset, LARGE_DATASETS), match(features, c("same", "different")),
                 match(factor, c("BLAS", "ISA", "Coretype")), match(range, range_ord))]
  dk_large <- data.frame(Datasets = sl$dataset, `Variable features` = sl$features,
                         Factor = sl$factor, Range = sl$range,
                         Min = g2(sl$min), Median = g2(sl$median),
                         `99th pct` = g2(sl$p99), Max = g2(sl$max), check.names = FALSE)
  dk_small <- cbind(Datasets = "Four full-grid, pooled", `Variable features` = "same", s8d)
  emit(rbind(dk_small, dk_large), "davis_kahan", "llllcccc",
       c("Datasets", "Variable features of the pair", dk_head),
       csv_df = s8d, large_df = dk_large)
}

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
# larger datasets (35 with a dataset argument): same columns
gc_file  <- function(ds) sprintf("eigenvalue_gap_collapse_%s.csv", ds)
gc_avail <- LARGE_DATASETS[file.exists(csv_path(gc_file(LARGE_DATASETS)))]
s9_large <- NULL
if (length(gc_avail) > 0) {
  gc <- rbindlist(lapply(gc_avail, function(ds) rd(gc_file(ds))))
  gc <- gc[order(match(dataset, LARGE_DATASETS),
                 match(range, c("PC 1-10", "PC 11-30", "PC 31-40", "PC 41-49")))]
  s9_large <- data.frame(
    Dataset = gc$dataset, `PC range` = gc$range,
    `mean gap` = formatC(gc$mean_gap, format = "f", digits = 4),
    `median gap` = formatC(gc$median_gap, format = "f", digits = 4),
    `min gap` = formatC(gc$min_gap, format = "f", digits = 4),
    `mean 1/gap` = formatC(gc$mean_inv_gap, format = "f", digits = 2),
    check.names = FALSE)
  # collapse factor of each dataset (mean gap PC 1-10 / mean gap PC 41-49), for the text
  cat("\nCollapse factor, larger datasets:\n")
  print(gc[, .(collapse = mean_gap[range == "PC 1-10"] / mean_gap[range == "PC 41-49"]),
           by = dataset])
}
emit(rbind(s9, s9_large), "marrow_gap", "llcccc",
     c("Dataset", "PC range", "mean gap", "median gap", "min gap", "mean $1/$gap"),
     csv_df = s9, large_df = s9_large)

# =============================================================================
# Tables of the further analyses. Each is built only if its input CSV exists,
# so the script still runs on a checkout without those analyses.
# =============================================================================
have <- function(...) all(file.exists(csv_path(c(...))))
f3 <- function(x) formatC(x, format = "f", digits = 3)
f2 <- function(x) formatC(x, format = "f", digits = 2)
sci <- function(x) ifelse(x == 0, "0", formatC(x, format = "e", digits = 1))

# --- Configuration inventory (46) -------------------------------------------
if (have("config_inventory.csv")) {
  ci <- rd("config_inventory.csv")
  emit(data.frame(Factor = ci$factor, Setting = ci$setting, Environment = ci$environment,
                  Threads = ci$threads, `BLAS library` = ci$blas_library,
                  `LAPACK library` = ci$lapack_library,
                  Runs = ci$n_runs, check.names = FALSE),
       "config_inventory", "lllllrr",
       c("Factor", "Setting", "Environment", "Threads", "BLAS library (as reported by R)",
         "LAPACK library (as reported by R)", "Runs"))
}

# --- Configurations and run times of the larger datasets (46) ----------------
if (have("config_inventory_large.csv")) {
  cl <- rd("config_inventory_large.csv")
  emit(data.frame(Dataset = cl$dataset, Factor = cl$factor, Setting = cl$setting,
                  Threads = cl$threads, `BLAS library` = cl$blas_library,
                  Runs = cl$n_runs,
                  `RunPCA wall (s)` = formatC(cl$pca_wall_s_median, format = "f", digits = 1),
                  `CPU/wall` = sprintf("%s (%s--%s)", f2(cl$cpu_wall_ratio_median),
                                       f2(cl$cpu_wall_ratio_min), f2(cl$cpu_wall_ratio_max)),
                  `Pipeline wall (min)` = formatC(cl$total_wall_min_median, format = "f", digits = 1),
                  check.names = FALSE),
       "config_inventory_large", "lllllrrrr",
       c("Dataset", "Factor", "Setting", "Threads", "BLAS library (as reported by R)", "Runs",
         "\\texttt{RunPCA} wall time (s)", "CPU/wall, median (range)", "Pipeline wall time (min)"))
}

# --- Run accounting (46) -----------------------------------------------------
if (have("run_accounting.csv")) {
  ra <- rd("run_accounting.csv")
  emit(data.frame(Factor = ra$factor, `Unique executions` = ra$unique_executions,
                  `Reused runs` = ra$reused_runs, `Reused from` = ra$reused_from,
                  Reference = ra$reference,
                  `Comparisons (Annoy)` = ra$comparisons_annoy,
                  `Comparisons (RANN)` = ifelse(is.na(ra$comparisons_rann), "---",
                                                as.character(ra$comparisons_rann)),
                  check.names = FALSE),
       "run_accounting", "lrrllrr",
       c("Factor", "Unique executions", "Reused runs", "Reused from", "Reference",
         "Comparisons (Annoy)", "Comparisons (RANN)"))
}

# --- Threading effectiveness (46) -------------------------------------------
if (have("threading_effective.csv")) {
  te <- rd("threading_effective.csv")
  te <- te[order(ds_factor(dataset), threads)]
  emit(data.frame(Dataset = te$dataset, Threads = te$threads, Runs = te$n_runs,
                  `RunPCA wall (s)` = f2(te$pca_wall_s_median),
                  `CPU/wall` = f2(te$cpu_wall_ratio_median),
                  `CPU/wall range` = sprintf("%s--%s", f2(te$cpu_wall_ratio_min),
                                             f2(te$cpu_wall_ratio_max)),
                  `Speed-up` = f2(te$speedup_vs_t1), check.names = FALSE),
       "threading_effective", "lrrrrrr",
       c("Dataset", "Threads", "Runs", "RunPCA wall (s), median", "CPU/wall, median",
         "CPU/wall, range", "Speed-up vs 1 thread"))
}

# --- Threading with multi-threaded MKL (49) ---------------------------------
if (have("mkl_threading_results.csv") && have("mkl_threading_effective.csv")) {
  mr <- rd("mkl_threading_results.csv")
  me <- rd("mkl_threading_effective.csv")
  # the larger datasets (49 with a dataset argument), after the four of the grid
  for (ds in LARGE_DATASETS) {
    fr <- sprintf("mkl_threading_results_%s.csv", ds)
    fe <- sprintf("mkl_threading_effective_%s.csv", ds)
    if (have(fr) && have(fe)) {
      mr <- rbind(mr, rd(fr), fill = TRUE)
      me <- rbind(me, rd(fe), fill = TRUE)
    }
  }
  ms <- mr[, .(n = .N, a1 = sum(ari_annoy == 1), r1 = sum(ari_rann == 1),
               knn = sum(knn_identical),
               lo = max(max_abs_pc1_30), hi = max(max_abs_pc31_50)),
           by = .(dataset, threads)]
  ms <- merge(ms, me[, .(dataset, threads, cpu = cpu_wall_ratio_median)],
              by = c("dataset", "threads"))
  ms <- ms[order(match(dataset, c(DS_ORDER, LARGE_DATASETS)), threads)]
  mt_df <- function(x) data.frame(Dataset = x$dataset, Threads = x$threads,
                  `CPU/wall` = f2(x$cpu),
                  Annoy = frac(x$a1, x$n), RANN = frac(x$r1, x$n),
                  KNN = frac(x$knn, x$n),
                  lo = g2(x$lo), hi = g2(x$hi), check.names = FALSE)
  mkl_df <- mt_df(ms)
  tex_df <- cbind(Dataset = mkl_df$Dataset, Library = "MKL", mkl_df[, -1], stringsAsFactors = FALSE)
  # Thread count left to the library (49 in default mode), OpenBLAS and MKL:
  # rows after those of each dataset in the LaTeX table, and a CSV of their own.
  if (have("default_threading_results.csv") && have("default_threading_effective.csv")) {
    dr <- rd("default_threading_results.csv"); de <- rd("default_threading_effective.csv")
    for (ds in LARGE_DATASETS) {
      fr <- sprintf("default_threading_results_%s.csv", ds)
      fe <- sprintf("default_threading_effective_%s.csv", ds)
      if (have(fr) && have(fe)) { dr <- rbind(dr, rd(fr), fill = TRUE); de <- rbind(de, rd(fe), fill = TRUE) }
    }
    dsum <- dr[, .(n = .N, a1 = sum(ari_annoy == 1), r1 = sum(ari_rann == 1),
                   knn = sum(knn_identical),
                   lo = max(max_abs_pc1_30), hi = max(max_abs_pc31_50),
                   same_set = sum(hvg_shared == 2000), same_order = sum(hvg_same_order)),
               by = .(blas, dataset, threads)]
    dsum <- merge(dsum, de[, .(blas, dataset, threads, cpu = cpu_wall_ratio_median)],
                  by = c("blas", "dataset", "threads"))
    dsum <- dsum[order(match(dataset, c(DS_ORDER, LARGE_DATASETS)), match(blas, c("mkl", "openblas")))]
    lib <- c(mkl = "MKL", openblas = "OpenBLAS")[dsum$blas]
    ddf <- mt_df(dsum)
    fwrite(cbind(Dataset = ddf$Dataset, Library = lib, ddf[, -1],
                 `Same features` = frac(dsum$same_set, dsum$n),
                 `Same order` = frac(dsum$same_order, dsum$n)),
           file.path(CSV_DIR, "default_threading_summary.csv"))
    ddf$Threads <- "default"
    tex_df$Threads <- as.character(tex_df$Threads)
    tex_df <- rbind(tex_df, cbind(Dataset = ddf$Dataset, Library = lib, ddf[, -1], stringsAsFactors = FALSE))
    tex_df <- tex_df[order(match(tex_df$Dataset, c(DS_ORDER, LARGE_DATASETS))), ]   # stable: MKL 2, 4, default, OpenBLAS default
  }
  emit(tex_df, "mkl_threading", "llrrrrrrr",
       c("Dataset", "Library", "Threads", "CPU/wall, median", "ARI = 1 (Annoy)", "ARI = 1 (RANN)",
         "KNN identical", "PC 1--30 max $|\\Delta|$", "PC 31--50 max $|\\Delta|$"),
       csv_df = mkl_df)
}

# --- Order of the variable features (50) -------------------------------------
if (have("feature_order_stored_pairs.csv", "feature_order_imposed.csv")) {
  fo <- rd("feature_order_stored_pairs.csv")
  # larger datasets (50 with a dataset argument): files with the suffix _<dataset>
  fo_large <- function(stem) {
    ds <- LARGE_DATASETS[sapply(LARGE_DATASETS, function(d) have(sprintf("%s_%s.csv", stem, d)))]
    if (length(ds) == 0) return(NULL)
    rbindlist(lapply(ds, function(d) rd(sprintf("%s_%s.csv", stem, d))), fill = TRUE)
  }
  all_ds <- c(DS_ORDER, LARGE_DATASETS)
  fac_levels <- c("BLAS", "ISA", "Coretype", "Threading (OpenBLAS)", "Threading (MKL)",
                  "Host vs Docker")
  fo_sum <- function(x, by) {
    x <- copy(x)[, ss := same_set]      # same_set may be a grouping column
    fs <- x[, .(n = .N, same_set_n = sum(ss),
                pos = as.numeric(median(n_positions_differing)), sv = max(max_std_var_diff),
                lo = max(max_abs_pc1_30), med = median(max_abs_pc41_50),
                hi = max(max_abs_pc41_50)),
            by = by]
    fs[order(match(factor, fac_levels), same_order)]
  }
  fo_df <- function(fs) data.frame(Factor = fs$factor,
                  Order = ifelse(fs$same_order, "same", "different"),
                  Pairs = fs$n, `Same set` = frac(fs$same_set_n, fs$n),
                  Positions = ifelse(is.na(fs$pos), "---",
                                     formatC(fs$pos, format = "f", digits = 1)),
                  `Std var` = g2(fs$sv), lo = g2(fs$lo), med = g2(fs$med), hi = g2(fs$hi),
                  check.names = FALSE)
  fo_head <- c("Factor", "Feature order", "Pairs", "Same 2{,}000 genes",
               "Positions differing, median", "Std. variance max $|\\Delta|$",
               "PC 1--30 max $|\\Delta|$", "PC 41--50 median $|\\Delta|$",
               "PC 41--50 max $|\\Delta|$")
  fs <- fo_sum(fo, c("factor", "same_order"))
  fl <- fo_large("feature_order_stored_pairs")
  if (is.null(fl)) {
    emit(fo_df(fs), "feature_order_pairs", "llrrrrrrr", fo_head)
  } else {
    # pairs that selected different variable features are kept apart (no position count)
    ls <- fo_sum(fl, c("dataset", "factor", "same_set", "same_order"))
    ls <- ls[order(match(dataset, LARGE_DATASETS), match(factor, fac_levels), -same_set,
                   same_order)]
    small <- cbind(Datasets = "Four full-grid, pooled", fo_df(fs))
    large <- cbind(Datasets = ls$dataset, fo_df(ls))
    emit(rbind(small, large), "feature_order_pairs", "lllrrrrrrr", c("Datasets", fo_head),
         csv_df = fo_df(fs), large_df = large)
  }

  fi <- rbind(rd("feature_order_imposed.csv"), fo_large("feature_order_imposed"), fill = TRUE)[
    kind != "control_own_order_vs_stored"]
  # In a larger dataset the lists of two libraries may hold different genes
  # (same_set of the stored BLAS pairs): those comparisons are kept apart.
  lib_of <- function(x) sub("^docker_(.*)_t1$", "\\1", x)
  fo_same <- if (is.null(fl)) NULL else
    fl[factor == "BLAS", .(same = all(same_set)),
       by = .(dataset, pk = mapply(function(a, b) paste(sort(c(a, b)), collapse = "+"),
                                    lib_of(ref), lib_of(test)))]
  fo_label <- function(dataset, a, b) {
    out <- dataset
    if (is.null(fo_same)) return(out)
    k <- mapply(function(x, y) paste(sort(c(x, y)), collapse = "+"), a, b)
    q <- data.table(dataset = dataset, pk = k)   # built outside [ ]: fo_same has a column dataset
    m <- fo_same[q, on = c("dataset", "pk")]$same
    mixed <- dataset %in% fo_same[, .(mixed = !all(same)), by = dataset][mixed == TRUE]$dataset
    out[mixed & a != b] <- paste0(dataset, ifelse(m, ", same features",
                                                  ", different features"))[mixed & a != b]
    out
  }
  fo_rank <- function(lab) match(sub(",.*$", "", lab), all_ds) + 0.5 * grepl("different", lab)
  fi[, dataset := fo_label(dataset, order_a, order_b)]
  kind_lab <- c(same_order_different_library = "Same order, different library",
                same_library_different_order = "Same library, different order")
  is <- fi[, .(n = .N, lo = max(max_abs_pc1_30), hi = max(max_abs_pc41_50),
               a30 = sum(ari_dims30 == 1), a50 = sum(ari_dims50 == 1),
               mn = min(ari_dims50)),
           by = .(kind, dataset)]
  is <- is[order(match(kind, names(kind_lab)), fo_rank(dataset))]
  idf <- data.frame(Comparison = kind_lab[is$kind], Dataset = is$dataset,
                    lo = g2(is$lo), hi = g2(is$hi),
                    a30 = frac(is$a30, is$n), a50 = frac(is$a50, is$n),
                    mn = formatC(is$mn, format = "f", digits = 3), check.names = FALSE)
  il <- sub(",.*$", "", is$dataset) %in% LARGE_DATASETS
  emit(idf, "feature_order_imposed", "llrrrrr",
       c("Comparison", "Dataset", "PC 1--30 max $|\\Delta|$", "PC 41--50 max $|\\Delta|$",
         "ARI $= 1$, \\texttt{dims = 1:30}", "ARI $= 1$, \\texttt{dims = 1:50}",
         "Min ARI, \\texttt{dims = 1:50}"),
       csv_df = idf[!il, ], large_df = if (any(il)) idf[il, ])
}

# --- Start vector of the solver (50, Part 3) ---------------------------------
if (have("feature_order_startvec.csv")) {
  sv <- rd("feature_order_startvec.csv")
  for (d in LARGE_DATASETS) if (have(sprintf("feature_order_startvec_%s.csv", d)))
    sv <- rbind(sv, rd(sprintf("feature_order_startvec_%s.csv", d)), fill = TRUE)
  if (exists("fo_label")) sv[, dataset := fo_label(dataset, order, rep("netlib", .N))]
  ss <- sv[, .(n = .N, dmed = median(default_pc41_50), dmax = max(default_pc41_50),
               mlo = max(matched_pc1_30), mmax = max(matched_pc41_50),
               ad = sum(ari50_default == 1), am = sum(ari50_matched == 1)),
           by = dataset]
  ss <- ss[order(match(sub(",.*$", "", dataset), c(DS_ORDER, LARGE_DATASETS)),
                 grepl("different", dataset))]
  sdf <- data.frame(Dataset = ss$dataset, n = ss$n, dmed = g2(ss$dmed), dmax = g2(ss$dmax),
                    mlo = g2(ss$mlo), mmax = g2(ss$mmax),
                    ad = frac(ss$ad, ss$n), am = frac(ss$am, ss$n), check.names = FALSE)
  sl <- sub(",.*$", "", ss$dataset) %in% LARGE_DATASETS
  emit(sdf, "feature_order_startvec", "lrrrrrrr",
       c("Dataset", "Comparisons", "Default start: PC 41--50 median $|\\Delta|$",
         "Default start: PC 41--50 max $|\\Delta|$", "Matched start: PC 1--30 max $|\\Delta|$",
         "Matched start: PC 41--50 max $|\\Delta|$",
         "Default start: ARI $= 1$, \\texttt{dims = 1:50}",
         "Matched start: ARI $= 1$, \\texttt{dims = 1:50}"),
       csv_df = sdf[!sl, ], large_df = if (any(sl)) sdf[sl, ])
}

# --- dims levels against a reference annotation (51) -------------------------
if (have("dims_annotation_by_level.csv")) {
  da <- rd("dims_annotation_by_level.csv")
  lv_lab <- c(free_annotation = "Authors' labels", cell_type = "Cell Ontology terms",
              compartment = "Compartments")
  da <- da[order(match(level, names(lv_lab)), dims)]
  emit(data.frame(Level = lv_lab[da$level], Labels = da$n_labels,
                  dims = sprintf("1:%d", da$dims), Clusters = gsub("-", "--", da$n_clusters_range),
                  ari = f3(da$ari_mean),
                  rng = sprintf("%s--%s", f3(da$ari_min), f3(da$ari_max)),
                  pur = f3(da$purity_mean), rec = gsub("-", "--", da$types_recovered_range),
                  check.names = FALSE),
       "dims_annotation", "lrlrrrrr",
       c("Annotation level", "Labels", "\\texttt{dims}", "Clusters", "ARI, mean",
         "ARI, range", "Purity, mean", "Labels recovered"))
}

# --- Ties at the variable-feature cut-off (52) -------------------------------
if (have("hvg_tie_scan.csv", "hvg_tie_subsamples_by_size.csv")) {
  ts <- rd("hvg_tie_scan.csv")
  ts <- ts[order(match(dataset, c(DS_ORDER, LARGE_DATASETS)))]
  emit(data.frame(Dataset = ts$dataset, Cells = ts$n_cells, Genes = ts$n_genes,
                  tied = ts$genes_in_a_tie,
                  split = sprintf("%d (%.1f\\%%)", ts$cutoffs_split_by_tie,
                                  100 * ts$cutoffs_split_by_tie / ts$cutoffs_scanned),
                  first = ts$smallest_cutoff_split,
                  at = ifelse(ts$split_at_pipeline_cutoff, "yes", "no"),
                  det = formatC(ts$median_cells_detected_at_cutoff, format = "f", digits = 1),
                  check.names = FALSE),
       "hvg_tie_scan", "lrrrrrlr",
       c("Dataset", "Cells", "Genes", "Genes in a tie", "Cut-offs split by a tie (of 4{,}501)",
         "Smallest split cut-off", "Split at 2{,}000", "Cells detecting a gene near the cut-off, median"))

  tb <- rd("hvg_tie_subsamples_by_size.csv")
  tb <- tb[order(match(dataset, c(DS_ORDER, LARGE_DATASETS)), size)]
  emit(data.frame(Dataset = tb$dataset, Cells = tb$size,
                  genes = formatC(floor(tb$n_genes_median + 0.5), format = "f", digits = 0),  # half up
                  split = frac(tb$cutoff_split_by_tie, tb$n_subsamples),
                  differ = frac(tb$sets_differ_between_blas, tb$n_subsamples),
                  shared = tb$min_shared,
                  ord = frac(tb$order_differs_between_blas, tb$n_subsamples),
                  sv = g2(tb$max_std_var_diff), check.names = FALSE),
       "hvg_tie_subsamples", "lrrrrrrr",
       c("Dataset", "Cells drawn", "Genes, median", "Cut-off split by a tie",
         "Selected set differs between BLAS", "Min genes shared",
         "Order differs between BLAS", "Std. variance max $|\\Delta|$"))
}

# --- Louvain dissociation (43) ----------------------------------------------
if (have("louvain_dissociation_summary.csv")) {
  ld <- rd("louvain_dissociation_summary.csv")
  # larger datasets (57): same columns
  ll_file <- function(ds) sprintf("large_dataset_louvain_summary%s.csv",
                                  if (ds == LARGE_DATASET) "" else paste0("_", ds))
  ll_avail <- LARGE_DATASETS[sapply(LARGE_DATASETS, function(ds) have(ll_file(ds)))]
  ld <- rbindlist(c(list(ld), lapply(ll_avail, function(ds) rd(ll_file(ds)))), use.names = TRUE)
  arm_lab <- c(louvain_only = "Graph fixed, Louvain seed varies",
               upstream_only = "PCA seed varies, Louvain seed fixed",
               both = "Both vary (pipeline)")
  ld <- ld[order(match(dataset, c(DS_ORDER, LARGE_DATASETS)), match(knn, c("annoy", "rann")),
                 match(arm, names(arm_lab)))]
  knn_lab <- c(annoy = "Annoy", rann = "RANN")
  ldf <- data.frame(Dataset = ld$dataset, KNN = knn_lab[ld$knn], Arm = arm_lab[ld$arm],
                    `Mean ARI` = f3(ld$mean_ari), `Min ARI` = f3(ld$min_ari),
                    `ARI=1` = frac(ld$n_exact, ld$n_pairs), check.names = FALSE)
  is_large <- ld$dataset %in% LARGE_DATASETS
  emit(ldf, "louvain_arms", "lllrrr",
       c("Dataset", "KNN", "What varies", "Mean ARI", "Min ARI", "Pairs with ARI $= 1$"),
       csv_df = ldf[!is_large, ], large_df = if (any(is_large)) ldf[is_large, ])
}

# --- npcs / solver convergence (44) -----------------------------------------
if (have("npcs_convergence_drift_summary.csv", "npcs_convergence_ari.csv")) {
  nd <- rd("npcs_convergence_drift_summary.csv")
  na_all <- rd("npcs_convergence_ari.csv")
  # larger datasets (44 with a dataset argument): files with the suffix _<dataset>
  np_avail <- LARGE_DATASETS[sapply(LARGE_DATASETS, function(ds)
    have(sprintf("npcs_convergence_drift_summary_%s.csv", ds),
         sprintf("npcs_convergence_ari_%s.csv", ds)))]
  # BLAS pairs of a larger dataset that selected different variable features
  # (hvg_shared of 56) are kept apart: their PCAs are of different matrices.
  pair_key <- function(a, b) mapply(function(x, y) paste(sort(c(x, y)), collapse = "+"), a, b)
  np_large <- character(0)
  for (ds in np_avail) {
    d <- rd(sprintf("npcs_convergence_drift_%s.csv", ds))
    a <- rd(sprintf("npcs_convergence_ari_%s.csv", ds))
    hv_file <- sprintf("large_dataset_blas_pca_drift%s.csv",
                       if (ds == LARGE_DATASET) "" else paste0("_", ds))
    lab <- function(pair) rep(ds, length(pair))
    if (have(hv_file)) {
      hv <- rd(hv_file)[, .(shared = min(hvg_shared)), by = .(blas1, blas2)]
      same <- setNames(hv$shared == max(hv$shared), pair_key(hv$blas1, hv$blas2))
      if (!all(same)) lab <- function(pair) {
        k <- vapply(strsplit(pair, "_vs_"), function(x) paste(sort(x), collapse = "+"), "")
        paste0(ds, ifelse(same[k], ", same features", ", different features"))
      }
    }
    d[, dataset := lab(pair)]; a[, dataset := lab(pair)]
    np_large <- c(np_large, sort(unique(d$dataset), decreasing = TRUE))   # "same" first
    nd <- rbind(nd, d[, .(max_max_abs = max(max_abs)), by = .(dataset, condition, range)],
                fill = TRUE)
    na_all <- rbind(na_all, a, fill = TRUE)
  }
  np_order <- c(DS_ORDER, np_large)
  cond_lab <- c(npcs50 = "npcs = 50 (pipeline)", npcs80 = "npcs = 80", npcs100 = "npcs = 100",
                npcs50_tight = "npcs = 50, tol 1e-10", full_svd = "full SVD")
  ranges <- c("PC1-30", "PC31-40", "PC41-50", "PC51-80", "PC81-100")
  w <- dcast(nd[, .(v = max(max_max_abs)), by = .(dataset, condition, range)],
             dataset + condition ~ range, value.var = "v")
  w <- w[order(match(dataset, np_order), match(condition, names(cond_lab)))]
  cell <- function(col) if (col %in% names(w)) ifelse(is.na(w[[col]]), "---", sci(w[[col]])) else "---"
  na <- na_all[dims == 50,
          .(a = sprintf("%d/%d", sum(ari == 1), .N)), by = .(dataset, condition)]
  w <- merge(w, na, by = c("dataset", "condition"), sort = FALSE)
  w <- w[order(match(dataset, np_order), match(condition, names(cond_lab)))]
  ndf <- data.frame(Dataset = w$dataset, Solver = cond_lab[as.character(w$condition)],
                    `PC 1-30` = cell("PC1-30"), `PC 31-40` = cell("PC31-40"),
                    `PC 41-50` = cell("PC41-50"), `PC 51-80` = cell("PC51-80"),
                    `PC 81-100` = cell("PC81-100"), `ARI=1 at dims 1:50` = w$a,
                    check.names = FALSE)
  is_large <- w$dataset %in% np_large
  emit(ndf, "npcs_convergence", "llrrrrrr",
       c("Dataset", "Solver setting", "PC 1--30", "PC 31--40", "PC 41--50", "PC 51--80",
         "PC 81--100", "ARI $= 1$, \\texttt{dims = 1:50}"),
       csv_df = ndf[!is_large, ], large_df = if (any(is_large)) ndf[is_large, ])
}

# --- npcs / solver convergence under the other factors (44, factors mode) -----
# Per-component differences only (no reclustering). One row per dataset and
# factor: the largest difference over the settings of the factor and the seeds.
# The AVX-512 setting against the unrestricted MKL run is left out (same code
# path, difference exactly 0 in the log of 44).
if (have("npcs_convergence_factors_drift_summary.csv")) {
  nf <- rd("npcs_convergence_factors_drift_summary.csv")
  nf_avail <- LARGE_DATASETS[sapply(LARGE_DATASETS, function(ds)
    have(sprintf("npcs_convergence_factors_drift_summary_%s.csv", ds)))]
  nf_large <- character(0)
  for (ds in nf_avail) {
    d <- rd(sprintf("npcs_convergence_factors_drift_summary_%s.csv", ds))
    # Settings whose variable features differ from those of their reference
    # give PCAs of different matrices: there the full decomposition, which has
    # no solver tolerance, differs in PCs 1-30 as well. They get rows of their own.
    dif <- d[condition == "full_svd" & range == "PC1-30", .(different = max_max_abs > 1e-6), by = test]
    lab <- rep(ds, nrow(d))
    if (any(dif$different)) {
      lab <- paste0(ds, ifelse(dif$different[match(d$test, dif$test)],
                               ", different features", ", same features"))
      cat("\n", ds, ": settings with different variable features: ",
          paste(dif[different == TRUE, test], collapse = ", "), "\n", sep = "")
    }
    d[, dataset := lab]
    nf_large <- c(nf_large, sort(unique(lab), decreasing = TRUE))   # "same" first
    nf <- rbind(nf, d, fill = TRUE)
  }
  nf <- nf[!(test == "mkl-avx512")]
  fac_lab <- c(ISA = "Instruction set", Coretype = "Kernel",
               `Threading (OpenBLAS)` = "Threads, OpenBLAS", `Threading (MKL)` = "Threads, MKL")
  nf_order <- c(DS_ORDER, nf_large)
  mx <- function(cond, rng) {
    v <- nf[condition == cond & range %in% rng, .(v = max(max_max_abs)), by = .(dataset, factor)]
    setNames(v$v, paste(v$dataset, v$factor))
  }
  keys <- unique(nf[, .(dataset, factor)])
  keys <- keys[order(match(dataset, nf_order), match(factor, names(fac_lab)))]
  k <- paste(keys$dataset, keys$factor)
  nfdf <- data.frame(Dataset = keys$dataset, Factor = unname(fac_lab[as.character(keys$factor)]),
                     `PC 1-40, npcs 50`  = sci(mx("npcs50", c("PC1-30", "PC31-40"))[k]),
                     `PC 41-50, npcs 50` = sci(mx("npcs50", "PC41-50")[k]),
                     `PC 41-50, npcs 80` = sci(mx("npcs80", "PC41-50")[k]),
                     `PC 41-50, npcs 100` = sci(mx("npcs100", "PC41-50")[k]),
                     `PC 41-50, tol 1e-10` = sci(mx("npcs50_tight", "PC41-50")[k]),
                     `PC 41-50, full SVD` = sci(mx("full_svd", "PC41-50")[k]),
                     `PC 51-80, npcs 80` = sci(mx("npcs80", "PC51-80")[k]),
                     check.names = FALSE)
  is_large <- keys$dataset %in% nf_large
  emit(nfdf, "npcs_convergence_factors", "llrrrrrrr",
       c("Dataset", "Factor", "PC 1--40, npcs = 50", "PC 41--50, npcs = 50", "PC 41--50, npcs = 80",
         "PC 41--50, npcs = 100", "PC 41--50, tol 1e-10", "PC 41--50, full SVD", "PC 51--80, npcs = 80"),
       csv_df = nfdf[!is_large, ], large_df = if (any(is_large)) nfdf[is_large, ])
}

# --- Biological read-out across dims (45) -----------------------------------
if (have("dims_biology_summary.csv")) {
  db <- rd("dims_biology_summary.csv")
  # larger datasets (45 with a dataset argument): same columns
  dbl_file  <- function(ds) sprintf("dims_biology_summary_%s.csv", ds)
  dbl_avail <- LARGE_DATASETS[file.exists(csv_path(dbl_file(LARGE_DATASETS)))]
  db <- rbindlist(c(list(db), lapply(dbl_avail, function(ds) rd(dbl_file(ds)))), use.names = TRUE)
  db <- db[order(match(dataset, c(DS_ORDER, LARGE_DATASETS)), dims)]
  db_large <- db$dataset %in% LARGE_DATASETS
  dbf <- data.frame(Dataset = db$dataset, dims = sprintf("1:%d", db$dims),
                  Clusters = gsub("-", "--", db$n_clusters_range),
                  `ARI vs 1:30` = f3(db$ari_vs_ref_mean),
                  `Marker Jaccard` = f3(db$marker_jaccard),
                  `Top-10 Jaccard` = f3(db$top10_jaccard),
                  `Matched cells` = f3(db$matched_cell_jacc),
                  `Matched top-10` = f3(db$matched_top10_frac),
                  Canonical = sprintf("%s/%d",
                                      vapply(strsplit(db$canonical_found, "-"), function(r)
                                        if (r[1] == r[2]) r[1] else paste(r, collapse = "--"), ""),
                                      db$canonical_total),
                  check.names = FALSE)
  # Fold changes between matched clusters (files of their own, written by 45).
  # They are columns of the LaTeX table only: the summary CSVs of this table
  # keep their columns.
  fcl_file <- function(ds) sprintf("dims_foldchange_summary_%s.csv", ds)
  hdr <- c("Dataset", "\\texttt{dims}", "Clusters", "ARI vs 1:30", "Marker Jaccard",
           "Top-10 Jaccard", "Cluster match (cells)", "Cluster match (top-10)", "Lineage markers")
  tabf <- dbf; align <- "llrrrrrrr"
  if (have("dims_foldchange_summary.csv") && all(file.exists(csv_path(fcl_file(dbl_avail))))) {
    fcs <- rbindlist(c(list(rd("dims_foldchange_summary.csv")),
                       lapply(dbl_avail, function(ds) rd(fcl_file(ds)))), use.names = TRUE)
    i <- match(paste(db$dataset, db$dims), paste(fcs$dataset, fcs$dims))
    stopifnot(!anyNA(i))
    tabf[["Markers shared"]] <- f3(fcs$frac_ref_markers_shared[i])
    tabf[["FC Spearman"]]    <- f3(fcs$fc_spearman_mean[i])
    tabf[["FC median diff"]] <- f3(fcs$fc_median_absdiff[i])
    hdr <- c(hdr, "Markers shared", "Fold change (Spearman)", "Fold change (median diff.)")
    align <- paste0(align, "rrr")
  }
  emit(tabf, "dims_readout", align, hdr,
       csv_df = dbf[!db_large, ], large_df = if (any(db_large)) dbf[db_large, ])
}

# --- Variable-feature selection across BLAS (48) ----------------------------
if (have("hvg_across_blas.csv")) {
  hv <- rd("hvg_across_blas.csv")
  lab <- function(a, b) sprintf("%s vs %s", toupper(a), toupper(b))
  hv[, pair := lab(ref_blas, test_blas)]
  hw <- dcast(hv, dataset + n_cells + n_tied_at_cutoff + n_tied_selected + n_tied_excluded ~ pair,
              value.var = "n_shared")
  md <- hv[, .(d = max(max_std_var_diff),
               ord = paste(ifelse(same_order, "yes", "no"), collapse = " / ")), by = dataset]
  hw <- merge(hw, md, by = "dataset")
  hw <- hw[order(match(dataset, c(DS_ORDER, LARGE_DATASETS)))]
  pairs <- c("NETLIB vs OPENBLAS", "NETLIB vs MKL", "OPENBLAS vs MKL")
  marrow_lab <- c(marrow_p72 = "Marrow (single)", marrow_p72_p73 = "Marrow (merged)")
  hw[, dataset_lab := ifelse(dataset %in% names(marrow_lab), marrow_lab[dataset], dataset)]
  emit(data.frame(Dataset = hw$dataset_lab, Cells = format(hw$n_cells, big.mark = ","),
                  `N-O` = hw[[pairs[1]]], `N-M` = hw[[pairs[2]]], `O-M` = hw[[pairs[3]]],
                  `max diff` = sci(hw$d), `Same order` = hw$ord,
                  Tied = ifelse(hw$n_tied_at_cutoff > 1,
                                sprintf("%d (%d in, %d out)", hw$n_tied_at_cutoff,
                                        hw$n_tied_selected, hw$n_tied_excluded), "none"),
                  check.names = FALSE),
       "hvg_across_blas", "lrrrrrll",
       c("Dataset", "Cells", "NETLIB--OpenBLAS", "NETLIB--MKL", "OpenBLAS--MKL",
         "Largest difference in standardised variance",
         "Same order (N--O / N--M / O--M)", "Genes tied at the cut-off"))
}

# --- Large datasets: own and fixed feature sets (47, 48) --------------------
if (have("large_dataset_ari.csv")) {
  ari_file <- function(ds) if (ds == LARGE_DATASET) "large_dataset_ari.csv" else
    sprintf("large_dataset_ari_%s.csv", ds)
  large_avail <- LARGE_DATASETS[sapply(LARGE_DATASETS, function(ds) have(ari_file(ds)))]
  la <- rbindlist(lapply(large_avail, function(ds) rd(ari_file(ds))))
  own <- la[, .(set = "own", n = .N, a = sum(ari_annoy == 1), amean = mean(ari_annoy),
                amin = min(ari_annoy), r = sprintf("%d/%d", sum(ari_rann == 1), .N),
                g = sum(snn_identical_annoy), d30 = max(max_abs_pc1_30),
                d50 = max(max_abs_pc31_50)),
            by = .(dataset, ref_blas, test_blas)]
  if (have("large_dataset_fixed_hvg.csv")) {
    fx <- rd("large_dataset_fixed_hvg.csv")
    fxs <- fx[, .(set = "fixed (NETLIB's)", n = .N, a = sum(ari == 1), amean = mean(ari),
                  amin = min(ari), r = "---", g = sum(snn_identical),
                  d30 = max(max_abs_pc1_30), d50 = max(max_abs_pc31_50)),
              by = .(dataset, ref_blas, test_blas)]
    own <- rbind(own, fxs)
  }
  own <- own[order(match(dataset, LARGE_DATASETS), match(set, c("own", "fixed (NETLIB's)")))]
  emit(data.frame(Dataset = own$dataset,
                  Pair = sprintf("%s vs %s", blas_lab[tolower(own$ref_blas)],
                                 blas_lab[tolower(own$test_blas)]),
                  `Feature set` = own$set,
                  `ARI=1 (Annoy)` = frac(own$a, own$n), `Mean ARI` = f3(own$amean),
                  `Min ARI` = f3(own$amin), `ARI=1 (RANN)` = own$r,
                  `SNN ident.` = frac(own$g, own$n),
                  `PC 1-30` = sci(own$d30), `PC 31-50` = sci(own$d50), check.names = FALSE),
       "large_dataset", "lllrrrrrrr",
       c("Dataset", "BLAS pair", "Feature set", "ARI $= 1$ (Annoy)", "Mean ARI", "Min ARI",
         "ARI $= 1$ (RANN)", "SNN identical", "$\\max|\\Delta|$ PC 1--30",
         "$\\max|\\Delta|$ PC 31--50"))
}

# --- Check on another architecture (workflows/cross_platform/compare.R) ------
if (have("cross_platform_knn.csv") && have("cross_platform_ari.csv")) {
  ca <- rd("cross_platform_ari.csv"); ck <- rd("cross_platform_knn.csv")
  if ("hvg_shared" %in% names(ca)) {
    all_ds <- c(DS_ORDER, LARGE_DATASETS)
    cs <- ca[, .(cells = NA_integer_,
                 hvg = paste(hvg_shared[match(BLAS_LIBS, ref_blas)], collapse = " / "),
                 d30 = max(max_diff_pc1_30), d50 = max(max_diff_pc31_50)), by = dataset]
    cs <- merge(cs, ck, by = "dataset")
    cs <- cs[order(match(dataset, all_ds))]
    emit(data.frame(Dataset = cs$dataset, `Shared features` = cs$hvg,
                    `PC 1-30` = sci(cs$d30), `PC 31-50` = sci(cs$d50),
                    `ARI (Annoy)` = f3(cs$ari_stored),
                    `Graph (Annoy)` = sprintf("%s of %s",
                                              trimws(format(cs$annoy_entries_differing, big.mark = ",")),
                                              trimws(format(cs$nn_entries, big.mark = ","))),
                    `ARI (exact)` = f3(cs$ari_exact),
                    `Graph (exact)` = trimws(format(cs$exact_entries_differing, big.mark = ",")),
                    check.names = FALSE),
         "cross_platform", "llrrrrrr",
         c("Dataset", "Features shared (N / O / M)",
           "PC 1--30", "PC 31--50", "ARI (Annoy)",
           "Entries differing (Annoy)", "ARI (exact)",
           "Entries (exact)"))
  }
}

# --- Neighbourhood size (40) -------------------------------------------------
if (have("sensitivity_k_ari.csv")) {
  sk <- rd("sensitivity_k_ari.csv")
  ks <- sk[, .(n = .N, a1 = sum(ari == 1), amin = min(ari)), keyby = .(k_param, backend)]
  kw <- dcast(ks, k_param ~ backend, value.var = c("n", "a1", "amin"))
  k_df <- function(kw) data.frame(k = kw$k_param,
                  Annoy = frac(kw$a1_annoy, kw$n_annoy), `Min (Annoy)` = f3(kw$amin_annoy),
                  RANN = frac(kw$a1_rann, kw$n_rann), `Min (RANN)` = f3(kw$amin_rann),
                  check.names = FALSE)
  k_head <- c("\\texttt{k.param}", "ARI $= 1$ (Annoy)", "Min ARI (Annoy)", "ARI $= 1$ (RANN)",
              "Min ARI (RANN)")
  # larger datasets (57): one block of rows each, after the pooled full-grid block
  lk_file <- function(ds) sprintf("large_dataset_k_ari%s.csv",
                                  if (ds == LARGE_DATASET) "" else paste0("_", ds))
  lk_avail <- LARGE_DATASETS[sapply(LARGE_DATASETS, function(ds) have(lk_file(ds)))]
  if (length(lk_avail) == 0) {
    emit(k_df(kw), "sensitivity_k", "rrrrr", k_head)
  } else {
    lk <- rbindlist(lapply(lk_avail, function(ds) rd(lk_file(ds))))
    # BLAS pairs that selected different variable features are kept apart
    lk[, hvg := ifelse(hvg_shared == max(hvg_shared), "same", "different")]
    lw <- dcast(lk[, .(n = .N, a1 = sum(ari == 1), amin = min(ari)),
                   keyby = .(dataset, hvg, k_param, backend)],
                dataset + hvg + k_param ~ backend, value.var = c("n", "a1", "amin"))
    lw <- lw[order(match(dataset, LARGE_DATASETS), match(hvg, c("same", "different")), k_param)]
    small <- cbind(Datasets = "Four full-grid, pooled", `Variable features` = "same", k_df(kw))
    large <- cbind(Datasets = lw$dataset, `Variable features` = lw$hvg, k_df(lw))
    emit(rbind(small, large), "sensitivity_k", "llrrrrr",
         c("Datasets", "Variable features of the pair", k_head),
         csv_df = k_df(kw), large_df = large)
  }
}

# --- UMAP layouts across BLAS (31_umap_blas_diagnostic.R) --------------------
if (have("fig7_umap_mechanism.csv")) {
  um <- rd("fig7_umap_mechanism.csv")
  # the two larger datasets, written by the same script to a file of their own
  if (have("umap_mechanism_large.csv")) um <- rbind(um, rd("umap_mechanism_large.csv"), fill = TRUE)
  uw <- dcast(um, dataset + blas_a + blas_b ~ variant, value.var = c("identical", "max_abs_diff"))
  uw <- uw[order(match(dataset, c(DS_ORDER, LARGE_DATASETS)))]
  yn <- function(v) ifelse(v, "yes", "no")
  emit(data.frame(Dataset = uw$dataset,
                  Pair = sprintf("%s vs %s", blas_lab[tolower(uw$blas_a)],
                                 blas_lab[tolower(uw$blas_b)]),
                  Stored = yn(uw$identical_stored), `Max stored` = g2(uw$max_abs_diff_stored),
                  Aligned = yn(uw$identical_rerun_aligned),
                  `Max aligned` = g2(uw$max_abs_diff_rerun_aligned), check.names = FALSE),
       "umap_pairs", "llrrrr",
       c("Dataset", "BLAS pair", "Identical layout, as stored", "Largest coordinate difference",
         "Identical after sign alignment", "Largest difference after alignment"))
}

# --- Large datasets: the five factors of the full grid (53) ------------------
if (have("large_dataset_factors_by_pair.csv")) {
  bp_file <- function(ds) if (ds == LARGE_DATASET) "large_dataset_factors_by_pair.csv" else
    sprintf("large_dataset_factors_by_pair_%s.csv", ds)
  bp_avail <- LARGE_DATASETS[sapply(LARGE_DATASETS, function(ds) have(bp_file(ds)))]
  bp <- rbindlist(lapply(bp_avail, function(ds) rd(bp_file(ds))))
  arm_lab <- c("docker_netlib_t1" = "NETLIB", "docker_openblas_t1" = "OpenBLAS",
               "docker_mkl_t1" = "MKL", "docker_mkl-avx512_t1" = "MKL AVX-512",
               "docker_mkl-sse4_2_t1" = "MKL SSE4.2", "docker_mkl-avx2_t1" = "MKL AVX2",
               "docker_openblas_prescott_t1" = "Prescott", "docker_openblas_nehalem_t1" = "Nehalem",
               "docker_openblas_haswell_t1" = "Haswell", "docker_openblas_zen_t1" = "Zen",
               "docker_openblas_t2" = "2 threads", "docker_openblas_t4" = "4 threads",
               "host_netlib_t1" = "host NETLIB", "host_openblas_t1" = "host OpenBLAS")
  fac_levels <- c("BLAS", "ISA", "Coretype", "Threading", "Host-Docker")
  # mean sign-aligned Frobenius distance (the column of the full-grid invariance
  # tables) and marker-gene sets, from the per-seed tables of 53 and 58
  per_seed <- function(stem) {
    f <- sapply(bp_avail, function(ds) large_csv_name(stem, ds))
    if (!all(file.exists(csv_path(f)))) return(NULL)
    rbindlist(lapply(f, rd))
  }
  det <- per_seed("large_dataset_factors_detail"); mj <- per_seed("large_dataset_marker_jaccard")
  bp_extra <- !is.null(det) && !is.null(mj)
  if (bp_extra) {
    bp <- merge(bp, det[, .(frob_mean = mean(frob_aligned)), by = .(dataset, factor, ref, test)],
                by = c("dataset", "factor", "ref", "test"), all.x = TRUE, sort = FALSE)
    bp <- merge(bp, mj[, .(markers_same = sum(jaccard == 1), jacc_min = min(jaccard)),
                       by = .(dataset, factor, ref, test)],
                by = c("dataset", "factor", "ref", "test"), all.x = TRUE, sort = FALSE)
    if (anyNA(bp$frob_mean) || anyNA(bp$markers_same)) stop("large_dataset_factors: pair without per-seed rows")
  }
  bp <- bp[order(match(dataset, LARGE_DATASETS), match(factor, fac_levels))]
  bpf <- data.frame(Dataset = bp$dataset, Factor = sub("Host-Docker", "Host vs Docker", bp$factor),
                  Setting = arm_lab[bp$test], Reference = arm_lab[bp$ref],
                  `ARI=1 (Annoy)` = frac(bp$ari1_annoy, bp$n),
                  `Min ARI (Annoy)` = f3(bp$min_ari_annoy),
                  `ARI=1 (RANN)` = frac(bp$ari1_rann, bp$n),
                  `SNN ident. (RANN)` = frac(bp$snn_identical_rann, bp$n),
                  `PC 1-30` = sci(bp$max_abs_pc1_30), `PC 31-50` = sci(bp$max_abs_pc31_50),
                  `Same features` = frac(bp$hvg_same_set, bp$n),
                  `Same order` = frac(bp$hvg_same_order, bp$n), check.names = FALSE)
  bp_head <- c("Dataset", "Factor", "Setting", "Reference", "ARI $= 1$ (Annoy)", "Min ARI (Annoy)",
               "ARI $= 1$ (RANN)", "SNN identical (RANN)", "$\\max|\\Delta|$ PC 1--30",
               "$\\max|\\Delta|$ PC 31--50", "Same variable features", "Same feature order")
  if (!bp_extra) {
    emit(bpf, "large_dataset_factors", "llllrrrrrrrr", bp_head)
  } else {
    # the summary CSV keeps its columns; the two added columns go to a file of their own
    bpx <- data.frame(`Mean Frobenius` = g2(bp$frob_mean),
                      `Marker sets identical` = frac(bp$markers_same, bp$n),
                      `Min marker Jaccard` = f3(bp$jacc_min), check.names = FALSE)
    emit(cbind(bpf[, 1:10], bpx, bpf[, 11:12]), "large_dataset_factors", "llllrrrrrrrrrrr",
         c(bp_head[1:10], "mean $\\lVert\\Delta\\rVert_F$", "Marker sets identical",
           "Min marker Jaccard", bp_head[11:12]),
         csv_df = bpf, large_df = cbind(bpf[, 1:4], bpx))
  }
}

# --- Large dataset: features of the reference arm imposed, ISA, kernel and MKL threads (54)
if (have("large_dataset_fixed_hvg_factors_by_pair.csv")) {
  fx <- rd("large_dataset_fixed_hvg_factors_by_pair.csv")
  fx_lab <- c("mkl-sse4_2" = "MKL SSE4.2", "openblas_prescott" = "Prescott",
              "openblas_nehalem" = "Nehalem", "openblas_haswell" = "Haswell",
              "openblas_zen" = "Zen", "mkl_t2" = "MKL 2 threads",
              "mkl_t4" = "MKL 4 threads", "mkl_tdefault" = "MKL default threads",
              "docker_mkl-avx512_t1" = "MKL AVX-512",
              "docker_openblas_t1" = "OpenBLAS", "docker_mkl_t1" = "MKL 1 thread")
  fx <- fx[order(match(factor, c("ISA", "Coretype", "Threading (MKL)")), match(test, names(fx_lab)))]
  fx_df <- function(fx) data.frame(Dataset = fx$dataset, Factor = fx$factor,
                  Setting = fx_lab[fx$test], `Features of` = fx_lab[fx$ref],
                  `Own features shared` = format(fx$own_features_shared, big.mark = ","),
                  `ARI=1` = frac(fx$ari1, fx$n), `SNN ident.` = frac(fx$snn_identical, fx$n),
                  `PC 1-30` = sci(fx$max_abs_pc1_30), `PC 31-50` = sci(fx$max_abs_pc31_50),
                  check.names = FALSE)
  fx_csv <- fx_df(fx)
  # MKL with the thread count left to the library (54 in default mode): a row
  # after the others in the LaTeX table; the summary CSV keeps its rows.
  fx_tex <- if (have("large_dataset_fixed_hvg_default_threads_by_pair.csv"))
    rbind(fx_csv, fx_df(rd("large_dataset_fixed_hvg_default_threads_by_pair.csv"))) else fx_csv
  emit(fx_tex, csv_df = fx_csv,
       "large_dataset_fixed_hvg_factors", "llllrrrrr",
       c("Dataset", "Factor", "Setting", "Features of", "Own features shared",
         "ARI $= 1$", "SNN identical", "$\\max|\\Delta|$ PC 1--30", "$\\max|\\Delta|$ PC 31--50"))
}

# --- Large datasets: sensitivity to dims (55) --------------------------------
if (have("large_dataset_dims_by_pair.csv")) {
  dp_file <- function(ds) if (ds == LARGE_DATASET) "large_dataset_dims_by_pair.csv" else
    sprintf("large_dataset_dims_by_pair_%s.csv", ds)
  dp_avail <- LARGE_DATASETS[sapply(LARGE_DATASETS, function(ds) have(dp_file(ds)))]
  dp <- rbindlist(lapply(dp_avail, function(ds) rd(dp_file(ds))))
  dp[, cell := sprintf("%d/%d (%s)", ari1, n, f3(min_ari))]
  dw <- dcast(dp, dataset + factor + ref + test + hvg_min_shared ~ dims, value.var = "cell")
  dp_lab <- c("netlib" = "NETLIB", "openblas" = "OpenBLAS", "mkl" = "MKL",
              "mkl-sse4_2" = "MKL SSE4.2", "mkl-avx2" = "MKL AVX2",
              "openblas_prescott" = "Prescott", "openblas_nehalem" = "Nehalem",
              "openblas_haswell" = "Haswell", "openblas_zen" = "Zen")
  dw <- dw[order(match(dataset, LARGE_DATASETS), match(factor, c("BLAS", "ISA", "Coretype")),
                 match(ref, names(dp_lab)), match(test, names(dp_lab)))]
  emit(data.frame(Dataset = dw$dataset, Factor = dw$factor,
                  Setting = dp_lab[dw$test], Reference = dp_lab[dw$ref],
                  `Features shared` = format(dw$hvg_min_shared, big.mark = ","),
                  `10` = dw[["10"]], `20` = dw[["20"]], `30` = dw[["30"]],
                  `40` = dw[["40"]], `50` = dw[["50"]], check.names = FALSE),
       "large_dataset_dims", "llllrrrrrr",
       c("Dataset", "Factor", "Setting", "Reference", "Features shared",
         "\\texttt{1:10}", "\\texttt{1:20}", "\\texttt{1:30}", "\\texttt{1:40}", "\\texttt{1:50}"))
}

# --- scanpy: BLAS libraries and numba CPU targets (src/py/scanpy_blas_compare.py)
if (have("scanpy_blas_pairs.csv", "scanpy_seed_summary.csv", "scanpy_blas_runs.csv")) {
  # The larger datasets come from a run of the comparison of their own
  # (argument "large"): files with the suffix _large, rows after the others.
  sp_large <- have("scanpy_blas_pairs_large.csv", "scanpy_seed_summary_large.csv", "scanpy_blas_runs_large.csv")
  sp_rd <- function(stem) if (sp_large) rbind(rd(paste0(stem, ".csv")), rd(paste0(stem, "_large.csv"))) else rd(paste0(stem, ".csv"))
  sp <- sp_rd("scanpy_blas_pairs")
  cl <- c("all_default", "all_approx", "all_exact", "cut30_default", "cut30_approx", "cut30_exact")
  ss <- sp[, c(list(n = .N, hvg = sum(hvg_shared == 2000 & hvg_same_order),
                    pca_id = sum(pca_identical),
                    pca_max = max(max_abs_pc1_30, max_abs_pc31_40, max_abs_pc41_50)),
               setNames(lapply(cl, function(k) sum(get(paste0("ari_", k)) == 1)), cl),
               list(min_ari = min(sapply(cl, function(k) min(get(paste0("ari_", k))))))),
           by = .(dataset, factor)]
  cells <- sp_rd("scanpy_blas_runs")[, .(n_cells = n_cells[1]), by = dataset]
  seed <- sp_rd("scanpy_seed_summary")[clustering == "all_default", .(dataset, seed_mean = mean_ari)]
  ss <- merge(merge(ss, cells, by = "dataset"), seed, by = "dataset")
  ss <- ss[order(match(dataset, c(DS_ORDER, LARGE_DATASETS)), match(factor, c("BLAS", "numba target")))]
  fac_lab <- c(BLAS = "BLAS library", `numba target` = "Compiled CPU target")
  spl <- ss$dataset %in% LARGE_DATASETS
  spf <- data.frame(Dataset = ss$dataset, Cells = format(ss$n_cells, big.mark = ","),
                  Factor = fac_lab[ss$factor],
                  `Same features` = frac(ss$hvg, ss$n), `PCA identical` = frac(ss$pca_id, ss$n),
                  `PCA max` = sci(ss$pca_max),
                  `all default` = frac(ss$all_default, ss$n), `all approx` = frac(ss$all_approx, ss$n),
                  `all exact` = frac(ss$all_exact, ss$n),
                  `30 default` = frac(ss$cut30_default, ss$n), `30 approx` = frac(ss$cut30_approx, ss$n),
                  `30 exact` = frac(ss$cut30_exact, ss$n),
                  `Min ARI` = f3(ss$min_ari), `Seed ARI` = f3(ss$seed_mean), check.names = FALSE)
  emit(spf, "scanpy_factors", "lrlrrrrrrrrrrr",
       c("Dataset", "Cells", "Factor", "Same variable features, same order", "PCA identical",
         "PCA $\\max|\\Delta|$", "50 PCs, default", "50 PCs, approx.", "50 PCs, exact",
         "30 PCs, default", "30 PCs, approx.", "30 PCs, exact", "Min ARI",
         "Mean ARI, two seeds"),
       csv_df = spf[!spl, ], large_df = if (any(spl)) spf[spl, ])
}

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
