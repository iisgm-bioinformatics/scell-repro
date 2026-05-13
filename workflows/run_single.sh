#!/usr/bin/env bash
# =============================================================================
# run_single.sh — Execute a single pipeline run with specified parameters
# =============================================================================
# Usage:
#   ./workflows/run_single.sh <dataset> <seed> <blas> <threads> [version] [env]
#
# Example:
#   ./workflows/run_single.sh pbmc10k 42 OPENBLAS 1 5.4.0 host
# =============================================================================
set -euo pipefail

DATASET="${1:?Usage: run_single.sh <dataset> <seed> <blas> <threads> [version] [env]}"
SEED="${2:?Missing seed}"
BLAS="${3:?Missing blas}"
THREADS="${4:?Missing threads}"
VERSION="${5:-5.4.0}"
ENV="${6:-host}"

# Host R binary (FlexiBLAS-linked). Overridable via env var for portability
# to hosts where R 4.5.3 is installed elsewhere.
RSCRIPT="${RSCRIPT:-/opt/R/4.5.3/bin/Rscript}"
PROJECT_DIR="$(cd "$(dirname "$0")/.." && pwd)"

# Set thread environment variables
export OMP_NUM_THREADS="$THREADS"
export OPENBLAS_NUM_THREADS="$THREADS"
export MKL_NUM_THREADS="$THREADS"

# Set FlexiBLAS backend if on host
if [[ "$ENV" == "host" ]]; then
    case "$BLAS" in
        NETLIB)
            export FLEXIBLAS="NETLIB"
            ;;
        OPENBLAS)
            export FLEXIBLAS="OPENBLAS-OPENMP"
            ;;
        *)
            echo "[ERROR] Unknown host BLAS: $BLAS (expected NETLIB or OPENBLAS)"
            exit 1
            ;;
    esac
    echo "[BLAS] FlexiBLAS set to: $FLEXIBLAS"
fi

echo "=============================================="
echo "  Dataset:  $DATASET"
echo "  Seed:     $SEED"
echo "  BLAS:     $BLAS"
echo "  Threads:  $THREADS"
echo "  Version:  $VERSION"
echo "  Env:      $ENV"
echo "=============================================="

cd "$PROJECT_DIR"

"$RSCRIPT" src/R/05_run_pipeline.R \
    --dataset "$DATASET" \
    --seed "$SEED" \
    --blas "$BLAS" \
    --threads "$THREADS" \
    --version "$VERSION" \
    --env "$ENV"
