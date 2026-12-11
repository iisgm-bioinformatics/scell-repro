#!/usr/bin/env bash
# =============================================================================
# run_isa_comparison.sh — Compare effect of CPU instruction set on results
# =============================================================================
# Uses MKL_ENABLE_INSTRUCTIONS to force SSE4.2, AVX2, AVX-512 on the same CPU.
# This simulates running on different CPU architectures without needing
# different physical machines.
#
# Runs: 3 ISAs × 4 datasets × 30 seeds = 360 runs (MKL Docker image)
# =============================================================================
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$PROJECT_DIR"

# The datasets, seeds can be restricted through the environment
# (SCELL_DATASETS, SCELL_SEEDS), e.g. to run the two larger
# datasets or to split the work over several concurrent launchers. Without
# them the launcher runs the four full-grid datasets and seeds 1 to 30.
DATASETS=(${SCELL_DATASETS:-pbmc5k pbmc10k mouse_brain heart_e18})
SEEDS=(${SCELL_SEEDS:-$(seq 1 30)})
ISA_LEVELS=("SSE4_2" "AVX2" "AVX512")
IMAGE="scell-repro/r-mkl"

DOCKER_OPTS="-v ${PROJECT_DIR}/data:/workspace/data:ro \
             -v ${PROJECT_DIR}/src:/workspace/src:ro \
             -v ${PROJECT_DIR}/config:/workspace/config:ro \
             -v ${PROJECT_DIR}/results:/workspace/results \
             -w /workspace"

TOTAL=$((${#ISA_LEVELS[@]} * ${#DATASETS[@]} * ${#SEEDS[@]}))
COUNT=0
FAILED=0

echo "========================================"
echo "  ISA Comparison: SSE4.2 vs AVX2 vs AVX-512"
echo "  $TOTAL total runs"
echo "  $(date)"
echo "========================================"

for ISA in "${ISA_LEVELS[@]}"; do
    for DATASET in "${DATASETS[@]}"; do
        for SEED in "${SEEDS[@]}"; do
            SEED_PAD=$(printf "%03d" "$SEED")
            # Use ISA in the BLAS name so run_id is unique per ISA
            BLAS_NAME="MKL-${ISA}"
            RUN_ID="${DATASET}__docker_mkl-${ISA,,}_t1_s${SEED_PAD}_v540"
            COUNT=$((COUNT + 1))

            # Skip if already done
            if [ -f "results/runs/${RUN_ID}/${RUN_ID}_meta.json" ]; then
                echo "[$COUNT/$TOTAL] SKIP $RUN_ID (exists)"
                continue
            fi

            echo "[$COUNT/$TOTAL] $RUN_ID"

            # Run pipeline with ISA-tagged BLAS name (verify_blas is non-strict)
            if ! docker run --rm \
                $DOCKER_OPTS \
                -e MKL_ENABLE_INSTRUCTIONS="$ISA" \
                -e OMP_NUM_THREADS=1 \
                -e MKL_NUM_THREADS=1 \
                "$IMAGE" \
                Rscript /workspace/src/R/05_run_pipeline.R \
                    --dataset "$DATASET" --seed "$SEED" --blas "$BLAS_NAME" \
                    --threads 1 --version 5.4.0 --env docker 2>&1 | tail -3; then
                FAILED=$((FAILED + 1))
                echo "  FAILED"
            else
                echo "  OK ($(date +%H:%M:%S))"
            fi
        done
    done
done

echo ""
echo "=== DONE: $TOTAL runs, $FAILED failed — $(date) ==="
