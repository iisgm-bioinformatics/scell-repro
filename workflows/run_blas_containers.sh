#!/usr/bin/env bash
# =============================================================================
# run_blas_containers.sh — Run BLAS comparison experiments via Docker
# =============================================================================
# Runs: NETLIB, OpenBLAS, MKL in Docker containers (single-threaded).
# 4 datasets × 3 BLAS × 30 seeds = 360 runs.
# =============================================================================
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$PROJECT_DIR"

DATASETS=("pbmc10k" "mouse_brain" "pbmc5k" "heart_e18")
SEEDS=($(seq 1 30))
RSCRIPT_CMD="Rscript /workspace/src/R/05_run_pipeline.R"
LOGFILE="results/logs/blas_docker.log"
mkdir -p results/logs

# Common Docker run options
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

BLAS_LIST=("NETLIB" "OPENBLAS" "MKL")
TOTAL=$(( ${#DATASETS[@]} * ${#BLAS_LIST[@]} * ${#SEEDS[@]} ))

echo "========================================"  | tee -a "$LOGFILE"
echo "  Docker BLAS Comparison Runs"             | tee -a "$LOGFILE"
echo "  Total runs: $TOTAL"                      | tee -a "$LOGFILE"
echo "  Log: $LOGFILE"                           | tee -a "$LOGFILE"
echo "  $(date)"                                 | tee -a "$LOGFILE"
echo "========================================"  | tee -a "$LOGFILE"

run_counter=0
fail_counter=0
skip_counter=0
start_time=$(date +%s)

for BLAS in "${BLAS_LIST[@]}"; do
  IMAGE="$(image_for_blas "$BLAS")"
  for DATASET in "${DATASETS[@]}"; do
    for SEED in "${SEEDS[@]}"; do
      run_counter=$((run_counter + 1))
      printf -v seed_pad "%03d" "$SEED"
      run_id="${DATASET}__docker_$(echo "$BLAS" | tr '[:upper:]' '[:lower:]')_t1_s${seed_pad}_v540"
      out_dir="results/runs/${run_id}"

      # Skip if already completed
      if [[ -f "${out_dir}/${run_id}.rds" && -f "${out_dir}/${run_id}_meta.json" ]]; then
        skip_counter=$((skip_counter + 1))
        echo "[SKIP ${run_counter}/${TOTAL}] ${run_id}" | tee -a "$LOGFILE"
        continue
      fi

      echo "[RUN ${run_counter}/${TOTAL}] $DATASET / $BLAS / t1 / s${SEED}" | tee -a "$LOGFILE"

      # MKL t1 requires SEQUENTIAL threading layer
      if [[ "$BLAS" == "MKL" ]]; then
        MKL_LAYER_ENV=(-e MKL_THREADING_LAYER=SEQUENTIAL)
      else
        MKL_LAYER_ENV=()
      fi

      if docker run --rm \
          $DOCKER_OPTS \
          -e OMP_NUM_THREADS=1 \
          -e OPENBLAS_NUM_THREADS=1 \
          -e MKL_NUM_THREADS=1 \
          "${MKL_LAYER_ENV[@]}" \
          "$IMAGE" \
          $RSCRIPT_CMD \
              --dataset "$DATASET" --seed "$SEED" --blas "$BLAS" \
              --threads 1 --version 5.4.0 --env docker \
          >> "$LOGFILE" 2>&1; then
        :
      else
        fail_counter=$((fail_counter + 1))
        echo "[FAIL ${run_counter}/${TOTAL}] $run_id (see $LOGFILE)" | tee -a "$LOGFILE"
      fi
    done
  done
done

elapsed=$(( $(date +%s) - start_time ))
echo ""                                          | tee -a "$LOGFILE"
echo "========================================"  | tee -a "$LOGFILE"
echo "  Docker BLAS runs complete"               | tee -a "$LOGFILE"
echo "  Total:   $run_counter"                   | tee -a "$LOGFILE"
echo "  Skipped: $skip_counter"                  | tee -a "$LOGFILE"
echo "  Failed:  $fail_counter"                  | tee -a "$LOGFILE"
echo "  Elapsed: $((elapsed / 60)) min"          | tee -a "$LOGFILE"
echo "========================================"  | tee -a "$LOGFILE"
