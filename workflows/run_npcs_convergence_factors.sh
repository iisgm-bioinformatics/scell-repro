#!/usr/bin/env bash
# =============================================================================
# run_npcs_convergence_factors.sh — solver-convergence PCA runs under the
#                                   instruction-set, kernel and threading factors
# =============================================================================
# Repeats the PCA-only runs of workflows/run_npcs_convergence.sh (npcs = 50, 80,
# 100, tight tolerance, full SVD; workflows/npcs_convergence/run_pca.R) under
# the settings of the other environmental factors, on the six datasets:
#
#   instruction set  MKL with SSE4.2, AVX2 and AVX-512
#   kernel           OpenBLAS with PRESCOTT, NEHALEM, HASWELL and ZEN
#   threading        OpenBLAS and MKL with 2 and 4 threads and with the thread
#                    count left at the default of the library
#
# 13 settings x 6 datasets x 30 seeds x 5 solver settings = 11,700 PCAs. The
# reference of each comparison is the single-thread run of the same library
# from run_npcs_convergence.sh / run_large_dataset_pca_experiment.sh.
#
# Full-grid datasets: one container per (setting, dataset) with the 30 seeds.
# Larger datasets: one container per (setting, dataset, seed), because the
# memory of an R process grows from seed to seed. Finished PCAs are skipped on
# re-launch. Settings with a fixed thread count run first, in two pools (larger
# and full-grid datasets); the default-thread settings, which use every core,
# run afterwards, a few containers at a time.
#
# Output: results/npcs_convergence_factors/<setting>/<dataset>__<blas>_s<seed>__<condition>.rds
# Logs:   results/logs/npcs_convergence_factors/
#
# Settings (measured: peak 2.8 GB per seed on the full-grid datasets, 12.6 GB
# on the larger ones):
#   SCELL_DATASETS          datasets (default: the six)
#   SCELL_SETTINGS          labels of the settings to run (default: all)
#   SCELL_SEEDS             comma-separated seeds (default 1..30)
#   SCELL_JOBS_LARGE        containers at a time, larger datasets (default 6)
#   SCELL_JOBS_SMALL        containers at a time, full-grid datasets (default 2)
#   SCELL_JOBS_DEFAULT      containers at a time, default-thread settings (default 2)
#   SCELL_MEMORY_LARGE      memory limit per container, larger datasets (default 16g)
#   SCELL_MEMORY_SMALL      memory limit per container, full-grid datasets (default 8g)
# =============================================================================
set -uo pipefail

PROJECT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$PROJECT_DIR"

DATASETS="${SCELL_DATASETS:-pbmc5k pbmc10k mouse_brain heart_e18 lung65k pbmc68k}"
SEEDS="${SCELL_SEEDS:-$(seq -s, 1 30)}"
JOBS_LARGE="${SCELL_JOBS_LARGE:-6}"
JOBS_SMALL="${SCELL_JOBS_SMALL:-2}"
JOBS_DEFAULT="${SCELL_JOBS_DEFAULT:-2}"
MEMORY_LARGE="${SCELL_MEMORY_LARGE:-16g}"
MEMORY_SMALL="${SCELL_MEMORY_SMALL:-8g}"
OUT_ROOT="npcs_convergence_factors"
LOG_DIR="results/logs/npcs_convergence_factors"
mkdir -p "$LOG_DIR" "results/$OUT_ROOT"

# label|image|BLAS|environment (comma-separated; THREADS=DEFAULT removes the
# thread variables that the images set to 1)
MKL_T="MKL_THREADING_LAYER=GNU,MKL_DYNAMIC=FALSE"
ALL_SETTINGS="
mkl-sse4_2|scell-repro/r-mkl|MKL|MKL_ENABLE_INSTRUCTIONS=SSE4_2
mkl-avx2|scell-repro/r-mkl|MKL|MKL_ENABLE_INSTRUCTIONS=AVX2
mkl-avx512|scell-repro/r-mkl|MKL|MKL_ENABLE_INSTRUCTIONS=AVX512
openblas_prescott|scell-repro/r-openblas|OPENBLAS|OPENBLAS_CORETYPE=PRESCOTT
openblas_nehalem|scell-repro/r-openblas|OPENBLAS|OPENBLAS_CORETYPE=NEHALEM
openblas_haswell|scell-repro/r-openblas|OPENBLAS|OPENBLAS_CORETYPE=HASWELL
openblas_zen|scell-repro/r-openblas|OPENBLAS|OPENBLAS_CORETYPE=ZEN
openblas_t2|scell-repro/r-openblas|OPENBLAS|OMP_NUM_THREADS=2,OPENBLAS_NUM_THREADS=2
openblas_t4|scell-repro/r-openblas|OPENBLAS|OMP_NUM_THREADS=4,OPENBLAS_NUM_THREADS=4
mkl_t2|scell-repro/r-mkl|MKL|OMP_NUM_THREADS=2,MKL_NUM_THREADS=2,$MKL_T
mkl_t4|scell-repro/r-mkl|MKL|OMP_NUM_THREADS=4,MKL_NUM_THREADS=4,$MKL_T
openblas_tdefault|scell-repro/r-openblas|OPENBLAS|THREADS=DEFAULT
mkl_tdefault|scell-repro/r-mkl|MKL|MKL_THREADING_LAYER=GNU,THREADS=DEFAULT
"
WANTED=" ${SCELL_SETTINGS:-} "
CONDITIONS="npcs50 npcs80 npcs100 npcs50_tight full_svd"
export PROJECT_DIR OUT_ROOT LOG_DIR CONDITIONS MEMORY_LARGE MEMORY_SMALL

is_large() { case "$1" in pbmc68k|lung65k) return 0 ;; *) return 1 ;; esac; }

# All PCAs of a job already stored?
job_done() {  # label blas dataset seeds
  local b s c
  b="$(echo "$2" | tr '[:upper:]' '[:lower:]')"
  for s in ${4//,/ }; do
    for c in $CONDITIONS; do
      [ -f "results/$OUT_ROOT/$1/$3__${b}_s$(printf %03d "$s")__$c.rds" ] || return 1
    done
  done
  return 0
}

run_job() {  # label image blas env dataset seeds memory
  local LABEL="$1" IMAGE="$2" BLAS="$3" ENVS="$4" DATASET="$5" JSEEDS="$6" MEMORY="$7"
  local ENV_OPTS="" UNSET="" kv tag log
  for kv in ${ENVS//,/ }; do
    if [ "$kv" = "THREADS=DEFAULT" ]; then
      UNSET="env -u OMP_NUM_THREADS -u OPENBLAS_NUM_THREADS -u MKL_NUM_THREADS -u MKL_DYNAMIC"
    else
      ENV_OPTS="$ENV_OPTS -e $kv"
    fi
  done
  tag="${LABEL}__${DATASET}"
  case "$JSEEDS" in *,*) ;; *) tag="${tag}_s$(printf %03d "$JSEEDS")" ;; esac
  log="$LOG_DIR/$tag.log"
  if docker run --rm --memory "$MEMORY" --memory-swap "$MEMORY" \
       -v "${PROJECT_DIR}/data:/workspace/data:ro" -v "${PROJECT_DIR}/src:/workspace/src:ro" \
       -v "${PROJECT_DIR}/config:/workspace/config:ro" -v "${PROJECT_DIR}/workflows:/workspace/workflows:ro" \
       -v "${PROJECT_DIR}/results:/workspace/results" -w /workspace \
       -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
       -e MKL_THREADING_LAYER=SEQUENTIAL $ENV_OPTS \
       "$IMAGE" $UNSET Rscript workflows/npcs_convergence/run_pca.R \
         --dataset "$DATASET" --blas "$BLAS" --seeds "$JSEEDS" \
         --out-subdir "$OUT_ROOT/$LABEL" >> "$log" 2>&1; then
    echo "[OK]   $tag $(date '+%F %T')"
  else
    echo "[FAIL] $tag (see $log) $(date '+%F %T')"
    return 1
  fi
}
export -f run_job

# Job lines "label image blas env dataset seeds memory" for one class of
# settings (fixed | default) and one class of datasets (large | small).
jobs_for() {  # thread-class dataset-class
  local line LABEL IMAGE BLAS ENVS ds s cls
  while IFS='|' read -r LABEL IMAGE BLAS ENVS; do
    [ -z "$LABEL" ] && continue
    [ "$WANTED" != "  " ] && [[ "$WANTED" != *" $LABEL "* ]] && continue
    cls=fixed; [[ "$ENVS" == *THREADS=DEFAULT* ]] && cls=default
    [ "$cls" = "$1" ] || continue
    for ds in $DATASETS; do
      if is_large "$ds"; then
        [ "$2" = large ] || continue
        for s in ${SEEDS//,/ }; do
          job_done "$LABEL" "$BLAS" "$ds" "$s" || echo "$LABEL $IMAGE $BLAS $ENVS $ds $s $MEMORY_LARGE"
        done
      else
        [ "$2" = small ] || continue
        job_done "$LABEL" "$BLAS" "$ds" "$SEEDS" || echo "$LABEL $IMAGE $BLAS $ENVS $ds $SEEDS $MEMORY_SMALL"
      fi
    done
  done <<< "$ALL_SETTINGS"
}

pool() {  # jobs-at-a-time  (job lines on stdin)
  xargs -r -P "$1" -L 1 bash -c 'run_job "$0" "$1" "$2" "$3" "$4" "$5" "$6"'
}

echo "=== solver-convergence runs under the other factors; $(date) ==="
fail=0
echo "--- fixed thread counts: $JOBS_LARGE (larger) + $JOBS_SMALL (full-grid) containers at a time"
jobs_for fixed large | pool "$JOBS_LARGE" & p1=$!
jobs_for fixed small | pool "$JOBS_SMALL" & p2=$!
wait "$p1" || fail=1
wait "$p2" || fail=1
echo "--- default thread counts: $JOBS_DEFAULT containers at a time; $(date)"
{ jobs_for default small; jobs_for default large; } | pool "$JOBS_DEFAULT" || fail=1
echo "=== complete; failures: $fail; $(date) ==="
exit "$fail"
