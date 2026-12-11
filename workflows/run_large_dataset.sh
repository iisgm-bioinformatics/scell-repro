#!/usr/bin/env bash
# =============================================================================
# run_large_dataset.sh — Reduced BLAS grid on the supplementary large dataset
# =============================================================================
# One supplementary dataset x 3 BLAS (NETLIB / OpenBLAS / MKL) x 30 seeds = 90
# runs of the unmodified pipeline (05_run_pipeline.R), single-threaded.
# Dataset: first argument, default pbmc68k (68,579 cells); also lung65k
# (65,662 cells).
# Two workers per BLAS (odd and even seeds): six workers, all concurrent by
# default. SCELL_LARGE_JOBS limits how many run at once (memory: one run of a
# large dataset needs several GB).
# Analysed by src/R/47_large_dataset.R.
#
# Requires data/<dataset>_filtered_mtx/ (see config/datasets.yaml for the URL).
#
# Usage: bash workflows/run_large_dataset.sh [dataset]
# =============================================================================
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$PROJECT_DIR"

DATASET="${1:-pbmc68k}"
SEEDS=($(seq 1 30))
BLAS_LIST=("NETLIB" "OPENBLAS" "MKL")
RSCRIPT_CMD="Rscript /workspace/src/R/05_run_pipeline.R"
mkdir -p results/logs

if [ ! -d "data/${DATASET}_filtered_mtx" ]; then
  echo "[ERROR] data/${DATASET}_filtered_mtx not found" >&2; exit 1
fi

DOCKER_OPTS="-v ${PROJECT_DIR}/data:/workspace/data:ro \
             -v ${PROJECT_DIR}/src:/workspace/src:ro \
             -v ${PROJECT_DIR}/config:/workspace/config:ro \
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

run_blas() {
  local BLAS="$1"
  local PARITY="$2"   # 1 = odd seeds, 0 = even seeds
  local IMAGE; IMAGE="$(image_for_blas "$BLAS")"
  local SUFFIX=""; [ "$DATASET" = "pbmc68k" ] || SUFFIX="_${DATASET}"
  local LOGFILE="results/logs/large_dataset${SUFFIX}_$(echo "$BLAS" | tr '[:upper:]' '[:lower:]').log"
  for SEED in "${SEEDS[@]}"; do
    [ $((SEED % 2)) -eq "$PARITY" ] || continue
    printf -v seed_pad "%03d" "$SEED"
    local run_id="${DATASET}__docker_$(echo "$BLAS" | tr '[:upper:]' '[:lower:]')_t1_s${seed_pad}_v540"
    local out_dir="results/runs/${run_id}"
    if [[ -f "${out_dir}/${run_id}.rds" && -f "${out_dir}/${run_id}_meta.json" ]]; then
      echo "[SKIP] ${run_id}" | tee -a "$LOGFILE"; continue
    fi
    echo "[RUN] ${run_id}  $(date)" | tee -a "$LOGFILE"
    docker run --rm $DOCKER_OPTS \
        -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
        -e MKL_THREADING_LAYER=SEQUENTIAL \
        "$IMAGE" \
        $RSCRIPT_CMD --dataset "$DATASET" --seed "$SEED" --blas "$BLAS" \
            --threads 1 --version 5.4.0 --env docker \
        >> "$LOGFILE" 2>&1 || echo "[FAIL] ${run_id} (see $LOGFILE)" | tee -a "$LOGFILE"
  done
}

MAX_JOBS="${SCELL_LARGE_JOBS:-6}"
for BLAS in "${BLAS_LIST[@]}"; do
  for PARITY in 1 0; do
    while [ "$(jobs -rp | wc -l)" -ge "$MAX_JOBS" ]; do wait -n; done
    run_blas "$BLAS" "$PARITY" &
  done
done
wait
echo "Large-dataset runs complete: $(date)"
