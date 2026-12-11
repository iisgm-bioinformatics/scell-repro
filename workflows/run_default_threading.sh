#!/usr/bin/env bash
# =============================================================================
# run_default_threading.sh — Threading factor at the default of the library
# =============================================================================
# The threading grids (run_threading_test.sh for OpenBLAS, run_mkl_threading.sh
# for MKL) set 2 and 4 threads. A user who sets nothing gets the default of the
# library: one thread per core that the process can see. This launcher runs the
# unmodified pipeline in the OpenBLAS and MKL containers with the thread
# variables removed from the environment (the images set them to 1), so that
# each library chooses its own thread count: 4 datasets x 30 seeds x 2
# libraries = 240 runs. The run ID carries the number of cores of the machine
# (docker_openblas_t<cores>, docker_mkl_t<cores>); the 1-thread reference runs
# already exist from run_blas_containers.sh.
#
# MKL keeps MKL_THREADING_LAYER=GNU, the layer Intel documents for programs
# built with GCC; MKL_DYNAMIC and the thread counts are left at their defaults.
#
# These runs are outside the main 1,680-run grid and its 3,120 comparisons.
# Several runs go at a time (SCELL_WORKERS), each with every core visible, so
# the cores are oversubscribed and wall times are not a speed benchmark.
# Analysed by src/R/49_mkl_threading.R in its "default" mode.
#
# Optional environment variables:
#   SCELL_DATASETS  space-separated datasets instead of the four full-grid ones
#   SCELL_WORKERS   concurrent runs (default 3)
#   SCELL_MEMORY    memory cap per container (default 8g; a run of a larger
#                   dataset needs more: see workflows/run_all.sh)
#   SCELL_SEEDS     seeds (default 1..30)
#   SCELL_LOG_TAG   tag added to the name of the log files
# =============================================================================
set -uo pipefail

PROJECT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$PROJECT_DIR"

DATASETS=("pbmc5k" "pbmc10k" "mouse_brain" "heart_e18")
[ -n "${SCELL_DATASETS:-}" ] && read -r -a DATASETS <<< "$SCELL_DATASETS"
SEEDS=($(seq 1 30))
[ -n "${SCELL_SEEDS:-}" ] && read -r -a SEEDS <<< "$SCELL_SEEDS"
WORKERS="${SCELL_WORKERS:-3}"
MEM="${SCELL_MEMORY:-8g}"
CORES="$(nproc)"
LOG_TAG="${SCELL_LOG_TAG:+_${SCELL_LOG_TAG}}"
mkdir -p results/logs

run_one() {
  local DATASET="$1" BLAS="$2" SEED="$3"
  local blas_lc; blas_lc="$(echo "$BLAS" | tr 'A-Z' 'a-z')"
  local LOGFILE="results/logs/default_threading${LOG_TAG}_${blas_lc}.log"
  local run_id; run_id=$(printf '%s__docker_%s_t%d_s%03d_v540' "$DATASET" "$blas_lc" "$CORES" "$SEED")
  local out_dir="results/runs/${run_id}"
  if [[ -f "${out_dir}/${run_id}.rds" && -f "${out_dir}/${run_id}_meta.json" ]]; then
    echo "[SKIP] ${run_id}" >> "$LOGFILE"; return 0
  fi
  echo "[RUN] ${run_id}  $(date)" >> "$LOGFILE"
  local extra=()
  [ "$BLAS" = MKL ] && extra=(-e MKL_THREADING_LAYER=GNU)
  docker run --rm --memory "$MEM" --memory-swap "$MEM" \
      -v "${PROJECT_DIR}/data:/workspace/data:ro" -v "${PROJECT_DIR}/src:/workspace/src:ro" \
      -v "${PROJECT_DIR}/config:/workspace/config:ro" -v "${PROJECT_DIR}/results:/workspace/results" \
      -w /workspace "${extra[@]}" "scell-repro/r-${blas_lc}" \
      env -u OMP_NUM_THREADS -u OPENBLAS_NUM_THREADS -u MKL_NUM_THREADS -u MKL_DYNAMIC \
      Rscript /workspace/src/R/05_run_pipeline.R --dataset "$DATASET" --seed "$SEED" --blas "$BLAS" \
          --threads "$CORES" --version 5.4.0 --env docker \
      > "results/logs/default_threading/${run_id}.log" 2>&1 \
    || echo "[FAIL] ${run_id} (see results/logs/default_threading/${run_id}.log)" >> "$LOGFILE"
}

mkdir -p results/logs/default_threading
echo "[$(date '+%F %T')] default-thread runs: ${DATASETS[*]}; ${CORES} cores visible; ${WORKERS} at a time; cap ${MEM}"
for DATASET in "${DATASETS[@]}"; do
  for BLAS in OPENBLAS MKL; do
    for SEED in "${SEEDS[@]}"; do
      run_one "$DATASET" "$BLAS" "$SEED" &
      while [ "$(jobs -rp | wc -l)" -ge "$WORKERS" ]; do wait -n; done
    done
  done
done
wait
echo "[$(date '+%F %T')] Default-thread runs complete"
