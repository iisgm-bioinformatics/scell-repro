#!/usr/bin/env bash
# =============================================================================
# build.sh — Build all Docker images for scell-repro
# =============================================================================
# Must be run from project root, or it will cd there automatically.
# Uses project root as build context so Dockerfiles can COPY renv.lock.
# =============================================================================
set -euo pipefail

# Always work from project root
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PROJECT_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
cd "$PROJECT_DIR"

# Verify renv.lock exists
if [ ! -f "renv.lock" ]; then
    echo "[ERROR] renv.lock not found in project root."
    echo "  Run: Rscript src/R/restore-packages.R"
    exit 1
fi

IMAGES=(
    "r-openblas"
    "r-netlib"
    "r-mkl"
)

echo "========================================"
echo "  Building Docker images"
echo "  Build context: $PROJECT_DIR"
echo "========================================"

for IMG in "${IMAGES[@]}"; do
    echo ""
    echo "--- Building scell-repro/$IMG ---"
    docker build \
        -t "scell-repro/$IMG" \
        -f "containers/Dockerfile.$IMG" \
        .
    echo "[OK] scell-repro/$IMG built."
done

echo ""
echo "========================================"
echo "  All images built. Listing:"
echo "========================================"
docker images | grep scell-repro
