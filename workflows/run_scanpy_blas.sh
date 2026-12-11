#!/usr/bin/env bash
# =============================================================================
# run_scanpy_blas.sh — supplementary experiment with scanpy
# =============================================================================
# Runs src/py/scanpy_blas_run.py for the four full-grid datasets and the seeds
# of the study in five configurations:
#   BLAS library      py-netlib, py-openblas, py-mkl   (numba target: native)
#   numba CPU target  py-openblas with NUMBA_CPU_NAME = generic, haswell
# Each run is one container with a memory cap. Runs whose output exists are
# skipped, so the script can be relaunched.
#
# Usage: bash workflows/run_scanpy_blas.sh
#   SCELL_SEEDS     seeds to run            (default: 1..30)
#   SCELL_DATASETS  datasets                (default: the four full-grid ones)
#   SCELL_JOBS      containers at a time    (default: 12)
#   SCELL_MEMORY    memory cap per container (default: 8g)
#   SCELL_CONFIGS   configurations as <blas>:<numba target> (default: the five)
# Measured cost: about 2.4 min per run with 2 cores (pbmc10k, four clusterings).
# Images: build with
#   docker build -f containers/Dockerfile.py-blas --build-arg BLAS_IMPL=<blas> \
#     -t scell-repro/py-<blas> .
# =============================================================================
set -uo pipefail
cd "$(dirname "$0")/.."

SEEDS="${SCELL_SEEDS:-$(seq 1 30)}"
DATASETS="${SCELL_DATASETS:-pbmc5k pbmc10k mouse_brain heart_e18}"
JOBS="${SCELL_JOBS:-12}"
CONFIGS="${SCELL_CONFIGS:-netlib:native openblas:native mkl:native openblas:generic openblas:haswell}"
MEM="${SCELL_MEMORY:-8g}"
mkdir -p results/scanpy results/logs/scanpy
# package list of each image, written when it was built
for blas in $(for c in $CONFIGS; do echo "${c%%:*}"; done | sort -u); do
  docker run --rm --memory 2g --cpus 1 "scell-repro/py-$blas" cat /tmp/conda_list.txt \
    > "results/logs/py_${blas}_conda_list.txt"
done

run_one() {
  local ds="$1" blas="$2" target="$3" seed="$4"
  local tag; tag=$(printf '%s__py_%s_%s_s%03d' "$ds" "$blas" "$target" "$seed")
  [ -f "results/scanpy/$tag.npz" ] && return 0
  local extra=()
  [ "$target" != native ] && extra=(-e "NUMBA_CPU_NAME=$target")
  docker run --rm --user "$(id -u):$(id -g)" --memory "$MEM" --memory-swap "$MEM" --cpus 2 \
    -v "$PWD/data:/workspace/data:ro" -v "$PWD/src:/workspace/src:ro" \
    -v "$PWD/results:/workspace/results" -w /workspace -e HOME=/tmp \
    -e "SCELL_BLAS=$blas" -e "SCELL_NUMBA=$target" "${extra[@]}" \
    "scell-repro/py-$blas" python src/py/scanpy_blas_run.py "$ds" "$seed" \
    > "results/logs/scanpy/$tag.log" 2>&1
  local rc=$?
  [ $rc -ne 0 ] && echo "[$(date '+%F %T')] FAILED $tag (exit $rc)"
  return 0
}

echo "[$(date '+%F %T')] scanpy runs: datasets: $DATASETS; configurations: $CONFIGS; jobs at a time: $JOBS"
for ds in $DATASETS; do
  for cfg in $CONFIGS; do
    for seed in $SEEDS; do
      run_one "$ds" "${cfg%%:*}" "${cfg##*:}" "$seed" &
      while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do wait -n; done
    done
  done
done
wait
n=$(ls results/scanpy/*.npz 2>/dev/null | wc -l)
echo "[$(date '+%F %T')] SCANPY RUNS DONE: $n outputs in results/scanpy"
