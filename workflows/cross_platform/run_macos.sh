#!/usr/bin/env bash
# =============================================================================
# run_macos.sh — the whole macOS check in one command
# =============================================================================
# Run on the Mac, from the project root, after the R packages are installed
# (workflows/cross_platform/restore_packages.R; see HOWTO.md):
#
#   bash workflows/cross_platform/run_macos.sh          # four full-grid datasets
#   bash workflows/cross_platform/run_macos.sh large    # also the two larger ones
#
# The two larger datasets need about 3 GB of disk for the input files and, per
# the Linux runs, up to about 14 GB of memory during a run.
#
# Steps:
#   1. checks that R is linked to Apple Accelerate;
#   2. downloads the datasets that are missing and verifies their MD5
#      checksums against config/datasets.yaml (the larger two are extracted or
#      converted to a 10x MEX directory, as docs/setup_guide.md describes);
#   3. runs the pipeline once per dataset (seed 1, one BLAS thread);
#   4. repeats neighbour search and clustering on the stored PCA with exact
#      search (RANN) and with Annoy.
#
# Output, to copy to the Linux host for workflows/cross_platform/compare.R:
#   results/runs/<dataset>__macos_accelerate_t1_s001_v540/   (one per dataset;
#     about 0.1 GB each, about 0.7 GB for each of the larger two)
#   results/logs/macos_<dataset>.log
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/../.."

DATASETS="pbmc10k pbmc5k mouse_brain heart_e18"
[ "${1:-}" = "large" ] && DATASETS="$DATASETS pbmc68k lung65k"
SEED=1
mkdir -p data results/logs

echo "== 1. BLAS =="
BLAS="$(Rscript workflows/cross_platform/detect_blas.R 2>/dev/null | tail -n 1)"
echo "Detected: $BLAS"
if [ "$BLAS" != "ACCELERATE" ]; then
  echo "ERROR: R is not linked to Apple Accelerate (see HOWTO.md, step 6)."
  exit 1
fi

echo "== 2. Datasets =="
md5_of() { if command -v md5sum >/dev/null; then md5sum "$1" | cut -d' ' -f1; else md5 -q "$1"; fi; }
# address, checksums and format recorded in the dataset manifest
manifest() {
  Rscript -e 'a <- commandArgs(TRUE); y <- yaml::read_yaml("config/datasets.yaml"); x <- c(y$datasets, y$supplementary_datasets)[[a[1]]]; f <- function(v) if (is.null(v)) "-" else v; cat("MANIFEST", x$url, x$md5, f(x$format), f(x$md5_mtx), "\n")' "$1" 2>/dev/null | grep '^MANIFEST'
}
check_md5() {  # file, expected
  got="$(md5_of "$1")"
  if [ "$got" != "$2" ]; then
    echo "ERROR: checksum of $1 is $got, expected $2"
    exit 1
  fi
}
for d in $DATASETS; do
  line="$(manifest "$d")"
  url="$(echo "$line" | cut -d' ' -f2)"; want="$(echo "$line" | cut -d' ' -f3)"
  format="$(echo "$line" | cut -d' ' -f4)"; want_mtx="$(echo "$line" | cut -d' ' -f5)"
  if [ "$format" != "mtx" ]; then
    file="data/${d}_filtered.h5"
    [ -f "$file" ] || curl -L --fail -o "$file" "$url"
    check_md5 "$file" "$want"
  else
    # distributed as an archive (pbmc68k) or an AnnData file (lung65k); the
    # pipeline reads the 10x MEX directory made from it
    dir="data/${d}_filtered_mtx"
    if [ ! -f "$dir/matrix.mtx" ]; then
      mkdir -p "data/${d}_download" "$dir"
      if [ "$d" = "lung65k" ]; then
        src="data/${d}_download/local.h5ad"
        [ -f "$src" ] || curl -L --fail -o "$src" "$url"
        check_md5 "$src" "$want"
        Rscript workflows/large_dataset/h5ad_to_mtx.R "$src" "$dir" 2>&1 | { grep -v 'out-of-sync' || true; }
      else
        src="data/${d}_download/${d}.tar.gz"
        [ -f "$src" ] || curl -L --fail -o "$src" "$url"
        check_md5 "$src" "$want"
        tar xzf "$src" -C "$dir" --strip-components=2
      fi
    fi
    check_md5 "$dir/matrix.mtx" "$want_mtx"
  fi
  echo "$d: checksum OK"
done

echo "== 3. Pipeline runs (seed $SEED, one BLAS thread) =="
for d in $DATASETS; do
  Rscript workflows/cross_platform/run_test.R "$d" "$SEED" > "results/logs/macos_$d.log" 2>&1 \
    || { echo "ERROR: run of $d failed, see results/logs/macos_$d.log"; exit 1; }
  echo "$d: done"
done

echo "== 4. Exact neighbour search on the stored runs =="
Rscript workflows/cross_platform/run_exact_knn.R 2>&1 | { grep -v 'out-of-sync' || true; }

echo
echo "Finished. Copy to the Linux host:"
echo "  results/runs/*__macos_accelerate_t1_s$(printf '%03d' "$SEED")_v540/"
echo "  results/logs/macos_*.log"
