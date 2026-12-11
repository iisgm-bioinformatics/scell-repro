#!/usr/bin/env bash
# =============================================================================
# run_test.sh — Run cross-platform reproducibility test
# =============================================================================
# Detects the native BLAS, then calls the standard pipeline (05_run_pipeline.R)
# with the detected BLAS name. Uses the SAME script as all other experiments.
#
# Usage:
#   bash workflows/cross_platform/run_test.sh                   # pbmc10k, seed 1
#   bash workflows/cross_platform/run_test.sh pbmc10k 1         # explicit
#   bash workflows/cross_platform/run_test.sh pbmc5k 1          # different dataset
#
# Prerequisites:
#   1. Clone the repo and cd into it
#   2. Install R packages: Rscript src/R/restore-packages.R
#   3. Place dataset in data/<dataset>_filtered.h5
#
# Output:
#   results/runs/<dataset>__<os>_<blas>_t1_s<seed>_v540/
#     Same structure as all other pipeline runs (RDS + metadata JSON + markers)
#
# The run can then be compared on the Linux host using:
#   Rscript workflows/cross_platform/compare.R
# =============================================================================

set -euo pipefail

DATASET="${1:-pbmc10k}"
SEED="${2:-1}"

echo "======================================================================="
echo "CROSS-PLATFORM REPRODUCIBILITY TEST"
echo "======================================================================="
echo ""

# --- Detect OS ---------------------------------------------------------------
OS_NAME="$(uname -s)"
case "$OS_NAME" in
  Darwin)  ENV_LABEL="macos"   ;;
  Linux)
    echo "ERROR: This script is for macOS."
    echo "On Linux, use the standard pipeline (workflows/run_single.sh)."
    exit 1
    ;;
  *)
    echo "ERROR: Unsupported OS: $OS_NAME"
    exit 1
    ;;
esac

echo "OS:       $ENV_LABEL ($OS_NAME)"

# --- Detect BLAS via R -------------------------------------------------------
BLAS_NAME=$(Rscript workflows/cross_platform/detect_blas.R)
BLAS_EXIT=$?

if [ $BLAS_EXIT -ne 0 ] || [ -z "$BLAS_NAME" ]; then
  echo "ERROR: Could not detect BLAS. Run detect_blas.R manually for details."
  exit 1
fi

# Lowercase for run ID
BLAS_LOWER=$(echo "$BLAS_NAME" | tr '[:upper:]' '[:lower:]')

echo "BLAS:     $BLAS_NAME"
echo "Dataset:  $DATASET"
echo "Seed:     $SEED"
echo ""

# --- Verify dataset exists ---------------------------------------------------
DATA_FILE="data/${DATASET}_filtered.h5"
DATA_DIR="data/${DATASET}_filtered_mtx"   # datasets distributed as 10x MEX
if [ ! -f "$DATA_FILE" ] && [ ! -d "$DATA_DIR" ]; then
  echo "ERROR: Dataset file not found: $DATA_FILE"
  echo ""
  if [ "$DATASET" = "pbmc10k" ]; then
    echo "Download pbmc10k:"
    echo "  curl -L -o data/pbmc10k_filtered.h5 \\"
    echo "    'https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_10k_v3/pbmc_10k_v3_filtered_feature_bc_matrix.h5'"
  else
    echo "See config/datasets.yaml for download instructions."
  fi
  exit 1
fi

# --- Run the standard pipeline -----------------------------------------------
echo "Running pipeline (same script 05 as all other experiments)..."
echo ""

# The run is labelled single-thread, so the BLAS must run on one thread. Apple
# Accelerate does not read the OpenMP variables; it reads VECLIB_MAXIMUM_THREADS.
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

Rscript src/R/05_run_pipeline.R \
  --dataset "$DATASET" \
  --seed "$SEED" \
  --blas "$BLAS_NAME" \
  --threads 1 \
  --version 5.4.0 \
  --env "$ENV_LABEL"

echo ""
echo "======================================================================="
echo "DONE"
echo "======================================================================="

RUN_ID="${DATASET}__${ENV_LABEL}_${BLAS_LOWER}_t1_s$(printf '%03d' "$SEED")_v540"
echo ""
echo "Run ID:  $RUN_ID"
echo "Output:  results/runs/$RUN_ID/"
echo ""
echo "To compare, copy the output directory to the Linux host and run:"
echo "  Rscript workflows/cross_platform/compare.R"
