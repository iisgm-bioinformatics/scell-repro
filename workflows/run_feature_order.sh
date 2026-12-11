#!/usr/bin/env bash
# =============================================================================
# run_feature_order.sh — PCA with the variable-feature order imposed
# =============================================================================
# 4 datasets x 3 BLAS containers; inside each container 30 seeds x 3 feature
# orders (the order found by NETLIB, by OpenBLAS and by MKL in the main grid)
# = 1,080 PCAs with the pipeline settings, followed by the same 1,080 with the
# start vector of the solver matched to the NETLIB order (run_startvec.R).
# Finished PCAs are skipped on re-launch. Single-threaded, like the main BLAS
# grid. Requires the stored seed-1 runs of the BLAS grid. Analysed by
# src/R/50_feature_order.R.
#
# Extra datasets can be passed as arguments:
#   bash workflows/run_feature_order.sh pbmc5k pbmc10k
# =============================================================================
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$PROJECT_DIR"

if [ "$#" -gt 0 ]; then
  DATASETS=("$@")
else
  DATASETS=("pbmc10k" "mouse_brain" "pbmc5k" "heart_e18")
fi
BLAS_LIST=("NETLIB" "OPENBLAS" "MKL")
SEEDS="$(seq -s, 1 30)"
LOGFILE="results/logs/feature_order_runs.log"
mkdir -p results/logs results/feature_order

DOCKER_OPTS="-v ${PROJECT_DIR}/data:/workspace/data:ro \
             -v ${PROJECT_DIR}/src:/workspace/src:ro \
             -v ${PROJECT_DIR}/config:/workspace/config:ro \
             -v ${PROJECT_DIR}/workflows:/workspace/workflows:ro \
             -v ${PROJECT_DIR}/results:/workspace/results \
             -w /workspace"

image_for_blas() {
  case "$1" in
    NETLIB)   echo "scell-repro/r-netlib"   ;;
    OPENBLAS) echo "scell-repro/r-openblas" ;;
    MKL)      echo "scell-repro/r-mkl"      ;;
    *) echo "[ERROR] Unknown BLAS: $1" >&2; exit 1 ;;
  esac
}

echo "=== feature order runs: $(date) ===" | tee -a "$LOGFILE"
# The 12 (BLAS, dataset) containers are independent and single-threaded, so
# they are launched concurrently; each writes its own log.
pids=()
for BLAS in "${BLAS_LIST[@]}"; do
  IMAGE="$(image_for_blas "$BLAS")"
  for DATASET in "${DATASETS[@]}"; do
    JOBLOG="results/logs/feature_order_${DATASET}_$(echo "$BLAS" | tr '[:upper:]' '[:lower:]').log"
    echo "[RUN] $DATASET / $BLAS -> $JOBLOG" | tee -a "$LOGFILE"
    docker run --rm $DOCKER_OPTS \
        -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
        -e MKL_THREADING_LAYER=SEQUENTIAL \
        "$IMAGE" \
        bash -c "Rscript workflows/feature_order/run_pca.R \
                     --dataset $DATASET --blas $BLAS --seeds $SEEDS && \
                 Rscript workflows/feature_order/run_startvec.R \
                     --dataset $DATASET --blas $BLAS --seeds $SEEDS" \
        >> "$JOBLOG" 2>&1 &
    pids+=($!)
  done
done
fail=0
for pid in "${pids[@]}"; do wait "$pid" || fail=$((fail + 1)); done
echo "=== feature order runs complete; failed: $fail; $(date) ===" | tee -a "$LOGFILE"
