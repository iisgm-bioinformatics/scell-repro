#!/usr/bin/env bash
# =============================================================================
# run_large_dataset_pca_experiment.sh — PCA-only experiments on a larger dataset
# =============================================================================
# Runs, for a dataset above 50k cells, the PCA-only runs of one of two
# experiments of the full-grid datasets, in the three BLAS containers:
#
#   solver         npcs = 50, 80, 100, tight tolerance and full SVD
#                  (workflows/npcs_convergence/run_pca.R; analysed by
#                  src/R/44_npcs_convergence.R <dataset>)
#   feature_order  PCA with the feature list of each BLAS library imposed, and
#                  again with the start vector matched
#                  (workflows/feature_order/run_pca.R and run_startvec.R;
#                  analysed by src/R/50_feature_order.R <dataset>)
#
# One container per (BLAS, seed): the memory of an R process that runs many
# seeds of these datasets grows from seed to seed. Finished PCAs are skipped
# on re-launch. Single-threaded, like the main BLAS grid.
#
# Usage: bash workflows/run_large_dataset_pca_experiment.sh <solver|feature_order> <dataset>
# Settings:
#   SCELL_LARGE_JOBS        containers at a time (default 6)
#   SCELL_LARGE_RUN_MEMORY  memory limit of each container (default 14g)
#   SCELL_LARGE_SEEDS       comma-separated seeds (default 1..30)
# =============================================================================
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$PROJECT_DIR"
EXPERIMENT="${1:?usage: run_large_dataset_pca_experiment.sh <solver|feature_order> <dataset>}"
DATASET="${2:?usage: run_large_dataset_pca_experiment.sh <solver|feature_order> <dataset>}"
JOBS="${SCELL_LARGE_JOBS:-6}"
MEMORY="${SCELL_LARGE_RUN_MEMORY:-14g}"
SEEDS="${SCELL_LARGE_SEEDS:-$(seq -s, 1 30)}"

case "$EXPERIMENT" in
  solver)        OUT_SUBDIR="npcs_convergence_large" ;;
  feature_order) OUT_SUBDIR="feature_order_large" ;;
  *) echo "[ERROR] Unknown experiment: $EXPERIMENT" >&2; exit 1 ;;
esac
mkdir -p results/logs "results/$OUT_SUBDIR"
export PROJECT_DIR EXPERIMENT DATASET MEMORY OUT_SUBDIR

run_one() {  # BLAS seed
  local BLAS="$1" SEED="$2" b
  b="$(echo "$BLAS" | tr '[:upper:]' '[:lower:]')"
  local common="--dataset $DATASET --blas $BLAS --seeds $SEED --out-subdir $OUT_SUBDIR"
  local cmd
  if [ "$EXPERIMENT" = "solver" ]; then
    cmd="Rscript workflows/npcs_convergence/run_pca.R $common"
  else
    cmd="Rscript workflows/feature_order/run_pca.R $common && Rscript workflows/feature_order/run_startvec.R $common"
  fi
  local log="results/logs/${EXPERIMENT}_${DATASET}_${b}_s$(printf %03d "$SEED").log"
  if docker run --rm --memory "$MEMORY" --memory-swap "$MEMORY" \
       -v "${PROJECT_DIR}/data:/workspace/data:ro" -v "${PROJECT_DIR}/src:/workspace/src:ro" \
       -v "${PROJECT_DIR}/config:/workspace/config:ro" -v "${PROJECT_DIR}/workflows:/workspace/workflows:ro" \
       -v "${PROJECT_DIR}/results:/workspace/results" -w /workspace \
       -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
       -e MKL_THREADING_LAYER=SEQUENTIAL \
       "scell-repro/r-$b" bash -c "$cmd" >> "$log" 2>&1; then
    echo "[OK]   $EXPERIMENT $DATASET $BLAS seed $SEED"
  else
    echo "[FAIL] $EXPERIMENT $DATASET $BLAS seed $SEED (see $log)"
    return 1
  fi
}
export -f run_one

echo "=== $EXPERIMENT runs, $DATASET: $JOBS containers at a time, $MEMORY each; $(date) ==="
fail=0
for BLAS in NETLIB OPENBLAS MKL; do
  for SEED in ${SEEDS//,/ }; do echo "$BLAS $SEED"; done
done | xargs -P "$JOBS" -L 1 bash -c 'run_one "$0" "$1"' || fail=1
echo "=== $EXPERIMENT runs, $DATASET complete; failures: $fail; $(date) ==="
exit "$fail"
