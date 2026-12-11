#!/usr/bin/env bash
# =============================================================================
# run_large_dataset_fixed_hvg.sh — Large dataset, variable features held fixed
# =============================================================================
# Re-runs PCA and clustering on a supplementary dataset (first argument, default
# pbmc68k; also lung65k) in the OpenBLAS and MKL containers with
# the variable-feature set of the NETLIB run, for all 30 seeds (60 runs), to
# separate differences in feature selection from differences in the PCA.
# Five containers per BLAS (six seeds each) run concurrently.
# Requires the NETLIB runs of workflows/run_large_dataset.sh.
# Analysed by src/R/48_hvg_selection_across_blas.R.
# =============================================================================
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$PROJECT_DIR"
DATASET="${1:-pbmc68k}"
SUFFIX=""; [ "$DATASET" = "pbmc68k" ] || SUFFIX="_${DATASET}"
mkdir -p results/logs results/large_dataset_fixed_hvg

DOCKER_OPTS="-v ${PROJECT_DIR}/data:/workspace/data:ro \
             -v ${PROJECT_DIR}/src:/workspace/src:ro \
             -v ${PROJECT_DIR}/config:/workspace/config:ro \
             -v ${PROJECT_DIR}/workflows:/workspace/workflows:ro \
             -v ${PROJECT_DIR}/results:/workspace/results \
             -w /workspace"

image_for_blas() {
  case "$1" in
    OPENBLAS) echo "scell-repro/r-openblas" ;;
    MKL)      echo "scell-repro/r-mkl"      ;;
    *) echo "[ERROR] Unknown BLAS: $1" >&2; exit 1 ;;
  esac
}

pids=()
for BLAS in OPENBLAS MKL; do
  IMAGE="$(image_for_blas "$BLAS")"
  LOGFILE="results/logs/large_dataset_fixed_hvg${SUFFIX}_$(echo "$BLAS" | tr '[:upper:]' '[:lower:]').log"
  for CHUNK in "1,2,3,4,5,6" "7,8,9,10,11,12" "13,14,15,16,17,18" "19,20,21,22,23,24" "25,26,27,28,29,30"; do
    docker run --rm $DOCKER_OPTS \
        -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
        -e MKL_THREADING_LAYER=SEQUENTIAL \
        "$IMAGE" \
        Rscript workflows/large_dataset/run_fixed_hvg.R \
            --dataset "$DATASET" --blas "$BLAS" --ref-blas NETLIB --seeds "$CHUNK" \
        >> "$LOGFILE" 2>&1 &
    pids+=($!)
  done
done
fail=0
for pid in "${pids[@]}"; do wait "$pid" || fail=$((fail + 1)); done
echo "Fixed-HVG large-dataset runs complete; failed containers: $fail; $(date)"
