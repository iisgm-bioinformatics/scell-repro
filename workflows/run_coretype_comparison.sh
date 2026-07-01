#!/usr/bin/env bash
# =============================================================================
# run_coretype_comparison.sh — Run OpenBLAS with different CPU microarch kernels
# =============================================================================
# Uses OPENBLAS_CORETYPE to force OpenBLAS to use a specific CPU kernel
# (different GEMM implementations, different vectorisation strategies)
# regardless of the actual CPU. This simulates running on different hardware.
#
# Coretypes:
#   PRESCOTT   — Pentium 4 / old Xeon (SSE2 only, no FMA)
#   NEHALEM    — Intel ~2008 (SSE4.2)
#   HASWELL    — Intel ~2013 (AVX2 + FMA3)
#   SKYLAKEX   — Intel ~2017 (AVX-512, native on this machine)
#   ZEN        — AMD Ryzen/EPYC (AVX2 + FMA3, AMD implementation)
# =============================================================================
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$PROJECT_DIR"

DATASETS=("pbmc5k" "pbmc10k" "mouse_brain" "heart_e18")
SEEDS=($(seq 1 30))
# SKYLAKEX excluded: existing openblas runs already use the native SKYLAKEX kernel
CORETYPES=("PRESCOTT" "NEHALEM" "HASWELL" "ZEN")
IMAGE="scell-repro/r-openblas"
RSCRIPT_CMD="Rscript /workspace/src/R/05_run_pipeline.R"

DOCKER_OPTS="-v ${PROJECT_DIR}/data:/workspace/data:ro \
             -v ${PROJECT_DIR}/src:/workspace/src:ro \
             -v ${PROJECT_DIR}/config:/workspace/config:ro \
             -v ${PROJECT_DIR}/results:/workspace/results \
             -w /workspace"

LOGFILE="results/logs/coretype_runs.log"
mkdir -p results/logs

echo "========================================" | tee -a "$LOGFILE"
echo "  OpenBLAS CORETYPE Comparison Runs"     | tee -a "$LOGFILE"
echo "  $(date)"                                | tee -a "$LOGFILE"
echo "========================================" | tee -a "$LOGFILE"

TOTAL=0
SKIPPED=0
RAN=0

for CORETYPE in "${CORETYPES[@]}"; do
    # BLAS name encodes coretype: openblas_haswell, openblas_zen, etc.
    BLAS_NAME="OPENBLAS_${CORETYPE}"

    for DATASET in "${DATASETS[@]}"; do
        for SEED in "${SEEDS[@]}"; do
            SEED_PAD=$(printf "%03d" "$SEED")
            RUN_ID="${DATASET}__docker_${BLAS_NAME,,}_t1_s${SEED_PAD}_v540"
            RUN_DIR="results/runs/${RUN_ID}"
            TOTAL=$((TOTAL + 1))

            # Skip if already completed
            if [ -f "${RUN_DIR}/${RUN_ID}.rds" ]; then
                SKIPPED=$((SKIPPED + 1))
                continue
            fi

            echo "[CORETYPE] $DATASET / $CORETYPE / s$SEED_PAD" | tee -a "$LOGFILE"

            docker run --rm \
                $DOCKER_OPTS \
                -e OMP_NUM_THREADS=1 \
                -e OPENBLAS_NUM_THREADS=1 \
                -e OPENBLAS_CORETYPE="$CORETYPE" \
                "$IMAGE" \
                $RSCRIPT_CMD \
                    --dataset "$DATASET" \
                    --seed "$SEED" \
                    --blas "$BLAS_NAME" \
                    --threads 1 \
                    --version 5.4.0 \
                    --env docker \
                2>&1 | tee -a "$LOGFILE"

            RAN=$((RAN + 1))
        done
    done
done

echo "" | tee -a "$LOGFILE"
echo "[DONE] Total=$TOTAL  Ran=$RAN  Skipped=$SKIPPED" | tee -a "$LOGFILE"
echo "[DONE] $(date)" | tee -a "$LOGFILE"
