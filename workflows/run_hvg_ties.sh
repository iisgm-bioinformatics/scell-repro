#!/usr/bin/env bash
# =============================================================================
# run_hvg_ties.sh — Variable-feature selection on cell subsamples, 3 BLAS
# =============================================================================
# Runs workflows/hvg_ties/run_hvg_subsamples.R in the three BLAS containers:
# six datasets (the two large ones if their data are present), subsamples of
# 5,000 cells (all) and of 20,000 and 50,000 cells (large datasets), 30
# subsamples each = 300 selections per container. Only NormalizeData and
# FindVariableFeatures are computed. Single BLAS thread, like the main grid;
# each container processes several subsamples at a time (SCELL_HVG_CORES,
# default 4).
# Analysed by src/R/52_hvg_tie_frequency.R.
# =============================================================================
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$PROJECT_DIR"
mkdir -p results/logs results/hvg_ties
LOGFILE="results/logs/hvg_ties_runs.log"

DOCKER_OPTS="-v ${PROJECT_DIR}/data:/workspace/data:ro \
             -v ${PROJECT_DIR}/src:/workspace/src:ro \
             -v ${PROJECT_DIR}/config:/workspace/config:ro \
             -v ${PROJECT_DIR}/workflows:/workspace/workflows:ro \
             -v ${PROJECT_DIR}/results:/workspace/results \
             -w /workspace"

echo "=== hvg tie runs: $(date) ===" | tee -a "$LOGFILE"
pids=()
for BLAS in NETLIB OPENBLAS MKL; do
  IMAGE="scell-repro/r-$(echo "$BLAS" | tr '[:upper:]' '[:lower:]')"
  JOBLOG="results/logs/hvg_ties_$(echo "$BLAS" | tr '[:upper:]' '[:lower:]').log"
  echo "[RUN] $BLAS -> $JOBLOG" | tee -a "$LOGFILE"
  docker run --rm $DOCKER_OPTS \
      -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
      -e MKL_THREADING_LAYER=SEQUENTIAL -e SCELL_CORES="${SCELL_HVG_CORES:-4}" \
      "$IMAGE" \
      Rscript workflows/hvg_ties/run_hvg_subsamples.R --blas "$BLAS" \
      >> "$JOBLOG" 2>&1 &
  pids+=($!)
done
fail=0
for pid in "${pids[@]}"; do wait "$pid" || fail=$((fail + 1)); done
echo "=== hvg tie runs complete; failed: $fail; $(date) ===" | tee -a "$LOGFILE"
exit "$fail"
