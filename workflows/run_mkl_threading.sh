#!/usr/bin/env bash
# =============================================================================
# run_mkl_threading.sh — Threading factor repeated with multi-threaded MKL
# =============================================================================
# The main threading grid (run_threading_test.sh) uses OpenBLAS; MKL runs in
# the main grid are single-threaded (MKL_THREADING_LAYER=SEQUENTIAL). This
# launcher runs the unmodified pipeline in the MKL container with 2 and 4
# threads: 4 datasets x 30 seeds x 2 thread counts = 240 runs. The 1-thread
# reference runs (docker_mkl_t1) already exist from run_blas_containers.sh.
#
# Threading layer: GNU (libgomp), the layer Intel documents for programs built
# with GCC, as R and its packages are in this image.
#
# These runs are outside the main 1,680-run grid and its 3,120 comparisons.
# Three workers per thread count run concurrently (18 BLAS threads in total).
# Analysed by src/R/49_mkl_threading.R.
#
# Optional environment variables:
#   SCELL_DATASETS  space-separated datasets instead of the four full-grid ones
#                   (e.g. "pbmc68k" for one of the larger datasets)
#   SCELL_WORKERS   concurrent workers per thread count (default 3)
#   SCELL_LOG_TAG   tag added to the name of the log files
# =============================================================================
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$PROJECT_DIR"

IMAGE="scell-repro/r-mkl"
DATASETS=("pbmc5k" "pbmc10k" "mouse_brain" "heart_e18")
[ -n "${SCELL_DATASETS:-}" ] && read -r -a DATASETS <<< "$SCELL_DATASETS"
SEEDS=($(seq 1 30))
THREAD_COUNTS=(2 4)
WORKERS="${SCELL_WORKERS:-3}"
LOG_TAG="${SCELL_LOG_TAG:+_${SCELL_LOG_TAG}}"
RSCRIPT_CMD="Rscript /workspace/src/R/05_run_pipeline.R"
mkdir -p results/logs

DOCKER_OPTS="-v ${PROJECT_DIR}/data:/workspace/data:ro \
             -v ${PROJECT_DIR}/src:/workspace/src:ro \
             -v ${PROJECT_DIR}/config:/workspace/config:ro \
             -v ${PROJECT_DIR}/results:/workspace/results \
             -w /workspace"

run_worker() {
  local THREADS="$1"
  local SLOT="$2"     # 0 .. WORKERS-1; the worker takes seeds with seed % WORKERS == SLOT
  local LOGFILE="results/logs/mkl_threading${LOG_TAG}_t${THREADS}.log"
  for DATASET in "${DATASETS[@]}"; do
    for SEED in "${SEEDS[@]}"; do
      [ $((SEED % WORKERS)) -eq "$SLOT" ] || continue
      printf -v seed_pad "%03d" "$SEED"
      local run_id="${DATASET}__docker_mkl_t${THREADS}_s${seed_pad}_v540"
      local out_dir="results/runs/${run_id}"
      if [[ -f "${out_dir}/${run_id}.rds" && -f "${out_dir}/${run_id}_meta.json" ]]; then
        echo "[SKIP] ${run_id}" | tee -a "$LOGFILE"; continue
      fi
      echo "[RUN] ${run_id}  $(date)" | tee -a "$LOGFILE"
      docker run --rm $DOCKER_OPTS \
          -e OMP_NUM_THREADS="$THREADS" -e MKL_NUM_THREADS="$THREADS" \
          -e MKL_THREADING_LAYER=GNU -e MKL_DYNAMIC=FALSE \
          "$IMAGE" \
          $RSCRIPT_CMD --dataset "$DATASET" --seed "$SEED" --blas MKL \
              --threads "$THREADS" --version 5.4.0 --env docker \
          >> "$LOGFILE" 2>&1 || echo "[FAIL] ${run_id} (see $LOGFILE)" | tee -a "$LOGFILE"
    done
  done
}

for THREADS in "${THREAD_COUNTS[@]}"; do
  for SLOT in $(seq 0 $((WORKERS - 1))); do
    run_worker "$THREADS" "$SLOT" &
  done
done
wait
echo "MKL threading runs complete: $(date)"
