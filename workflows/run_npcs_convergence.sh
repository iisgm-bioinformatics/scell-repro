#!/usr/bin/env bash
# =============================================================================
# run_npcs_convergence.sh — PCA-only runs for the npcs / solver-convergence test
# =============================================================================
# 4 datasets x 3 BLAS containers; inside each container 30 seeds x 5 solver
# settings (npcs = 50 / 80 / 100, tighter irlba tolerance, full SVD) = 1,800 PCAs.
# Single-threaded, like the main BLAS grid. Analysed by
# src/R/44_npcs_convergence.R.
#
# Extra datasets can be passed as arguments:
#   bash workflows/run_npcs_convergence.sh pbmc5k pbmc10k
# =============================================================================
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$PROJECT_DIR"

if [ "$#" -gt 0 ]; then
  DATASETS=("$@")
else
  DATASETS=("pbmc10k" "mouse_brain" "pbmc5k" "heart_e18")
fi
BLAS_LIST=("NETLIB" "OPENBLAS" "MKL")
SEEDS="$(seq -s, 1 30)"
# Optional settings, for the larger datasets (defaults reproduce the runs of
# the four full-grid datasets):
#   SCELL_NPCS_OUT     subdirectory of results/ for the output
#   SCELL_NPCS_CHUNKS  containers per (BLAS, dataset), each with a share of the seeds
#   SCELL_NPCS_MEMORY  memory limit of each container (e.g. 12g)
OUT_SUBDIR="${SCELL_NPCS_OUT:-npcs_convergence}"
CHUNKS="${SCELL_NPCS_CHUNKS:-1}"
MEM_OPTS=""
[ -n "${SCELL_NPCS_MEMORY:-}" ] && MEM_OPTS="--memory ${SCELL_NPCS_MEMORY} --memory-swap ${SCELL_NPCS_MEMORY}"
LOGFILE="results/logs/npcs_convergence_runs.log"
mkdir -p results/logs "results/$OUT_SUBDIR"

DOCKER_OPTS="-v ${PROJECT_DIR}/data:/workspace/data:ro \
             -v ${PROJECT_DIR}/src:/workspace/src:ro \
             -v ${PROJECT_DIR}/config:/workspace/config:ro \
             -v ${PROJECT_DIR}/workflows:/workspace/workflows:ro \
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

echo "=== npcs convergence runs: $(date) ===" | tee -a "$LOGFILE"
# The 12 (BLAS, dataset) containers are independent and single-threaded, so
# they are launched concurrently; each writes its own log.
pids=()
for BLAS in "${BLAS_LIST[@]}"; do
  IMAGE="$(image_for_blas "$BLAS")"
  for DATASET in "${DATASETS[@]}"; do
    for CHUNK in $(seq 1 "$CHUNKS"); do
      # seeds CHUNK, CHUNK + CHUNKS, ... (all 30 when CHUNKS = 1)
      CHUNK_SEEDS="$(seq -s, "$CHUNK" "$CHUNKS" 30)"
      CSUF=""; [ "$CHUNKS" -gt 1 ] && CSUF="_part${CHUNK}"
      JOBLOG="results/logs/npcs_convergence_${DATASET}_$(echo "$BLAS" | tr '[:upper:]' '[:lower:]')${CSUF}.log"
      echo "[RUN] $DATASET / $BLAS seeds $CHUNK_SEEDS -> $JOBLOG" | tee -a "$LOGFILE"
      docker run --rm $MEM_OPTS $DOCKER_OPTS \
          -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
          -e MKL_THREADING_LAYER=SEQUENTIAL \
          "$IMAGE" \
          Rscript workflows/npcs_convergence/run_pca.R \
              --dataset "$DATASET" --blas "$BLAS" --seeds "$CHUNK_SEEDS" \
              --out-subdir "$OUT_SUBDIR" \
          >> "$JOBLOG" 2>&1 &
      pids+=($!)
    done
  done
done
fail=0
for pid in "${pids[@]}"; do wait "$pid" || fail=$((fail + 1)); done
echo "=== npcs convergence runs complete; failed: $fail; $(date) ===" | tee -a "$LOGFILE"
