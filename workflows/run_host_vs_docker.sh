#!/usr/bin/env bash
# =============================================================================
# run_host_vs_docker.sh — Host runs for host-vs-Docker comparison
# =============================================================================
# Runs exactly the configurations needed to compare host vs Docker:
#   - NETLIB  t1 x 4 datasets x 30 seeds = 120 runs
#   - OPENBLAS t1 x 4 datasets x 30 seeds = 120 runs
# Total: 240 runs on the host via FlexiBLAS.
#
# Matches Docker runs at results/runs/<dataset>__docker_<blas>_t1_s<seed>_v540
# with same (dataset, blas, seed) at results/runs/<dataset>__host_<blas>_t1_...
#
# Threading (t2/t4) on host is NOT tested because Docker results already
# showed threading has zero effect on clustering (ARI=1.0 with both Annoy
# and RANN).
# =============================================================================
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$PROJECT_DIR"

# The datasets, seeds, libraries and log name can be restricted through the
# environment (SCELL_DATASETS, SCELL_SEEDS, SCELL_HOST_BLAS, SCELL_LOG_TAG),
# e.g. to run the two larger datasets or to split the work over several
# concurrent launchers. Without them the launcher runs the four full-grid
# datasets, seeds 1 to 30 and both libraries.
DATASETS=(${SCELL_DATASETS:-pbmc5k pbmc10k mouse_brain heart_e18})
SEEDS=(${SCELL_SEEDS:-$(seq 1 30)})
BLAS_LIST=(${SCELL_HOST_BLAS:-NETLIB OPENBLAS})

LOG_DIR="${PROJECT_DIR}/results"
MAIN_LOG="${LOG_DIR}/host_runs${SCELL_LOG_TAG:+_$SCELL_LOG_TAG}.log"
mkdir -p "$LOG_DIR"

total=$(( ${#DATASETS[@]} * ${#SEEDS[@]} * ${#BLAS_LIST[@]} ))
echo "========================================"
echo "  Host runs: host vs Docker comparison"
echo "  Total runs: $total"
echo "  Log: $MAIN_LOG"
echo "========================================"

run_counter=0
fail_counter=0
start_time=$(date +%s)

for BLAS in "${BLAS_LIST[@]}"; do
  for DATASET in "${DATASETS[@]}"; do
    for SEED in "${SEEDS[@]}"; do
      run_counter=$((run_counter + 1))
      printf -v seed_pad "%03d" "$SEED"
      run_id="${DATASET}__host_$(echo "$BLAS" | tr '[:upper:]' '[:lower:]')_t1_s${seed_pad}_v540"
      out_dir="results/runs/${run_id}"

      # Skip if already completed successfully
      if [[ -f "${out_dir}/${run_id}.rds" && -f "${out_dir}/${run_id}_meta.json" ]]; then
        echo "[SKIP ${run_counter}/${total}] ${run_id} (already exists)"
        continue
      fi

      echo "[RUN ${run_counter}/${total}] $DATASET / $BLAS / t1 / s${SEED}"
      if ./workflows/run_single.sh "$DATASET" "$SEED" "$BLAS" 1 5.4.0 host \
          >> "$MAIN_LOG" 2>&1; then
        :
      else
        fail_counter=$((fail_counter + 1))
        echo "[FAIL ${run_counter}/${total}] $run_id (see $MAIN_LOG)"
      fi
    done
  done
done

elapsed=$(( $(date +%s) - start_time ))
echo ""
echo "========================================"
echo "  Host runs complete"
echo "  Total:   $run_counter"
echo "  Failed:  $fail_counter"
echo "  Elapsed: $((elapsed / 60)) min"
echo "========================================"
