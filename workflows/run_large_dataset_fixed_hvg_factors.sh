#!/usr/bin/env bash
# =============================================================================
# run_large_dataset_fixed_hvg_factors.sh — Large dataset, variable features
# held fixed, instruction-set, kernel and MKL-threading settings
# =============================================================================
# workflows/run_large_dataset_fixed_hvg.sh imposes the variable features of the
# NETLIB run on the OpenBLAS and MKL containers. This launcher does the same
# for the settings whose own selection differs from that of their reference
# arm on pbmc68k:
#
#   MKL SSE4.2                                   features of MKL AVX-512
#   OpenBLAS Prescott, Nehalem, Haswell, Zen     features of auto-selected OpenBLAS
#   MKL with 2 and 4 threads                     features of single-thread MKL
#   MKL with the thread count left to the library   features of single-thread MKL
#     (label mkl_tdefault: the thread variables are removed from the
#     environment, as in workflows/run_default_threading.sh)
#
# 30 seeds per setting (240 runs). Each setting runs in SCELL_FIXED_CHUNKS
# containers at once (default 2, i.e. fourteen containers in total; about
# 12 GB of memory each, limited to SCELL_FIXED_MEMORY, default 24g).
# SCELL_FIXED_SETTINGS (space-separated labels) restricts the launch to some
# settings. Requires the stored runs of the reference arms.
# Analysed by src/R/54_large_dataset_fixed_hvg_factors.R.
#
# Usage: bash workflows/run_large_dataset_fixed_hvg_factors.sh [dataset]
#   default dataset: pbmc68k
# =============================================================================
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$PROJECT_DIR"
DATASET="${1:-pbmc68k}"
CHUNKS="${SCELL_FIXED_CHUNKS:-2}"
MEMORY="${SCELL_FIXED_MEMORY:-24g}"
ONLY=" ${SCELL_FIXED_SETTINGS:-} "
SUBDIR="large_dataset_fixed_hvg_factors"
mkdir -p results/logs "results/$SUBDIR"

DOCKER_OPTS="-v ${PROJECT_DIR}/data:/workspace/data:ro \
             -v ${PROJECT_DIR}/src:/workspace/src:ro \
             -v ${PROJECT_DIR}/config:/workspace/config:ro \
             -v ${PROJECT_DIR}/workflows:/workspace/workflows:ro \
             -v ${PROJECT_DIR}/results:/workspace/results \
             -w /workspace"

# seeds 1..30 split into $CHUNKS comma-separated lists
seed_chunks() {
  local i c
  for c in $(seq 1 "$CHUNKS"); do
    local list=""
    for i in $(seq 1 30); do
      [ $(( (i - 1) % CHUNKS + 1 )) -eq "$c" ] && list="${list:+$list,}$i"
    done
    echo "$list"
  done
}

# label | image | BLAS name | environment (comma-separated, added to the
# single-thread defaults and overriding them) | reference arm
MKL_T="MKL_THREADING_LAYER=GNU,MKL_DYNAMIC=FALSE"
SETTINGS="
mkl-sse4_2|scell-repro/r-mkl|MKL|MKL_ENABLE_INSTRUCTIONS=SSE4_2|docker_mkl-avx512_t1
openblas_prescott|scell-repro/r-openblas|OPENBLAS|OPENBLAS_CORETYPE=PRESCOTT|docker_openblas_t1
openblas_nehalem|scell-repro/r-openblas|OPENBLAS|OPENBLAS_CORETYPE=NEHALEM|docker_openblas_t1
openblas_haswell|scell-repro/r-openblas|OPENBLAS|OPENBLAS_CORETYPE=HASWELL|docker_openblas_t1
openblas_zen|scell-repro/r-openblas|OPENBLAS|OPENBLAS_CORETYPE=ZEN|docker_openblas_t1
mkl_t2|scell-repro/r-mkl|MKL|OMP_NUM_THREADS=2,MKL_NUM_THREADS=2,$MKL_T|docker_mkl_t1
mkl_t4|scell-repro/r-mkl|MKL|OMP_NUM_THREADS=4,MKL_NUM_THREADS=4,$MKL_T|docker_mkl_t1
mkl_tdefault|scell-repro/r-mkl|MKL|MKL_THREADING_LAYER=GNU,THREADS=DEFAULT|docker_mkl_t1
"

pids=()
for LINE in $SETTINGS; do
  IFS='|' read -r LABEL IMAGE BLAS ENVVARS REFARM <<< "$LINE"
  if [ "$ONLY" != "  " ] && [[ "$ONLY" != *" $LABEL "* ]]; then continue; fi
  ENV_OPTS=""
  UNSET=""
  for KV in ${ENVVARS//,/ }; do
    if [ "$KV" = "THREADS=DEFAULT" ]; then
      UNSET="env -u OMP_NUM_THREADS -u OPENBLAS_NUM_THREADS -u MKL_NUM_THREADS -u MKL_DYNAMIC"
    else
      ENV_OPTS="$ENV_OPTS -e $KV"
    fi
  done
  LOGFILE="results/logs/${SUBDIR}_${DATASET}_${LABEL}.log"
  for CHUNK in $(seed_chunks); do
    docker run --rm --memory "$MEMORY" --memory-swap "$MEMORY" $DOCKER_OPTS \
        -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
        -e MKL_THREADING_LAYER=SEQUENTIAL $ENV_OPTS \
        "$IMAGE" \
        $UNSET Rscript workflows/large_dataset/run_fixed_hvg.R \
            --dataset "$DATASET" --blas "$BLAS" --ref-arm "$REFARM" \
            --label "$LABEL" --out-subdir "$SUBDIR" --seeds "$CHUNK" \
        >> "$LOGFILE" 2>&1 &
    pids+=($!)
  done
done
fail=0
for pid in "${pids[@]}"; do wait "$pid" || fail=$((fail + 1)); done
echo "Fixed-HVG runs of the instruction-set, kernel and MKL-threading settings complete; failed containers: $fail; $(date)"
[ "$fail" -eq 0 ]
