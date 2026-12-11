#!/usr/bin/env bash
# =============================================================================
# run_threading_test.sh — Test BLAS multi-threading effect on reproducibility
# =============================================================================
# Runs the pipeline with 2 and 4 threads on the OpenBLAS-openmp Docker image.
# The 1-thread runs already exist from the BLAS grid.
#
# 4 datasets x 30 seeds x 2 thread counts = 240 runs
# =============================================================================
# Usage:
#   bash workflows/run_threading_test.sh
# =============================================================================
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
IMAGE="scell-repro/r-openblas"
# The datasets, seeds and log name can be restricted through the environment
# (SCELL_DATASETS, SCELL_SEEDS, SCELL_LOG_TAG), e.g. to run the two larger
# datasets or to split the work over several concurrent launchers. Without
# them the launcher runs the four full-grid datasets and seeds 1 to 30.
DATASETS=(${SCELL_DATASETS:-pbmc5k pbmc10k mouse_brain heart_e18})
SEEDS=${SCELL_SEEDS:-$(seq 1 30)}
THREAD_COUNTS=(2 4)
LOGFILE="$PROJECT_DIR/results/logs/threading_test${SCELL_LOG_TAG:+_$SCELL_LOG_TAG}.log"
mkdir -p "$PROJECT_DIR/results/logs"

DOCKER_BASE="-v $PROJECT_DIR/data:/workspace/data:ro \
             -v $PROJECT_DIR/src:/workspace/src:ro \
             -v $PROJECT_DIR/config:/workspace/config:ro \
             -v $PROJECT_DIR/results:/workspace/results \
             -w /workspace"

TOTAL_EXPECTED=$(( ${#DATASETS[@]} * $(echo $SEEDS | wc -w) * ${#THREAD_COUNTS[@]} ))

echo "=== Threading test started: $(date) ===" | tee "$LOGFILE"
echo "Image: $IMAGE" | tee -a "$LOGFILE"
echo "Thread counts: ${THREAD_COUNTS[*]}" | tee -a "$LOGFILE"
echo "Expected runs: $TOTAL_EXPECTED" | tee -a "$LOGFILE"
echo "" | tee -a "$LOGFILE"

TOTAL=0
FAILED=0

for THREADS in "${THREAD_COUNTS[@]}"; do
    for DATASET in "${DATASETS[@]}"; do
        for SEED in $SEEDS; do
            TOTAL=$((TOTAL + 1))
            SEED_PAD=$(printf "%03d" "$SEED")
            RUN_ID="${DATASET}__docker_openblas_t${THREADS}_s${SEED_PAD}_v540"

            # Skip if already completed
            META="$PROJECT_DIR/results/runs/${RUN_ID}/${RUN_ID}_meta.json"
            if [ -f "$META" ]; then
                echo "[$TOTAL/$TOTAL_EXPECTED] $RUN_ID — already exists, skipping" | tee -a "$LOGFILE"
                continue
            fi

            echo "[$TOTAL/$TOTAL_EXPECTED] $RUN_ID ..." | tee -a "$LOGFILE"

            if docker run --rm \
                $DOCKER_BASE \
                -e OMP_NUM_THREADS="$THREADS" \
                -e OPENBLAS_NUM_THREADS="$THREADS" \
                "$IMAGE" \
                Rscript src/R/05_run_pipeline.R \
                    --dataset "$DATASET" --seed "$SEED" --blas OPENBLAS \
                    --threads "$THREADS" --version 5.4.0 --env docker \
                >> "$LOGFILE" 2>&1; then
                echo "  OK ($(date +%H:%M:%S))" | tee -a "$LOGFILE"
            else
                FAILED=$((FAILED + 1))
                echo "  FAILED ($(date +%H:%M:%S))" | tee -a "$LOGFILE"
            fi
        done
    done
done

echo "" | tee -a "$LOGFILE"
echo "=== DONE: $TOTAL runs, $FAILED failed — $(date) ===" | tee -a "$LOGFILE"
