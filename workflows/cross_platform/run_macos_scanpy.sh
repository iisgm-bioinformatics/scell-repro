#!/usr/bin/env bash
# =============================================================================
# run_macos_scanpy.sh — the scanpy experiment on macOS, native, in one command
# =============================================================================
# Run on the Mac (Apple Silicon), from the project root:
#
#   bash workflows/cross_platform/run_macos_scanpy.sh
#
# Repeats, without containers, the runs of workflows/run_scanpy_blas.sh that
# use the native compilation target of numba, to compare a CPU of another
# architecture with the Linux hosts: four full-grid datasets, 30 seeds, and
# two BLAS libraries, OpenBLAS (the library of the Linux reference runs) and
# Apple Accelerate (120 runs each).
#
# Steps:
#   1. finds mamba, micromamba or conda, or downloads micromamba into
#      local/macos/ (nothing is installed outside the project);
#   2. creates one environment per BLAS library in local/macos/, with the
#      package versions of the Linux images (containers/Dockerfile.py-blas);
#   3. downloads the datasets that are missing and checks their MD5 against
#      config/datasets.yaml;
#   4. runs src/py/scanpy_blas_run.py, one process per run, one thread each;
#   5. writes the checksums of the runs (src/py/scanpy_run_md5.py).
# Runs whose output exists are skipped, so the script can be relaunched.
#
#   SCELL_JOBS   runs at a time (default: 6; a run takes about 1.5 GB)
#   SCELL_SEEDS  seeds          (default: 1..30)
#   SCELL_BLAS_LIST  libraries  (default: "openblas accelerate")
#
# Output, to copy to the Linux host for src/py/scanpy_host_compare.py:
#   results/scanpy/                                (about 0.2 GB per library)
#   results/cross_host/scanpy_md5_macos.txt
#   results/logs/scanpy_macos_env_<blas>.txt       (packages and BLAS in use)
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/../.."
ROOT="$PWD"

JOBS="${SCELL_JOBS:-6}"
SEEDS="${SCELL_SEEDS:-$(seq 1 30)}"
BLAS_LIST="${SCELL_BLAS_LIST:-openblas accelerate}"
DATASETS="pbmc5k pbmc10k mouse_brain heart_e18"
WORK="$ROOT/local/macos"
mkdir -p "$WORK" data results/scanpy results/logs/scanpy results/cross_host

if [ "$(uname -s)" != "Darwin" ] || [ "$(uname -m)" != "arm64" ]; then
  echo "ERROR: this script is for macOS on Apple Silicon (found $(uname -s) $(uname -m))."
  exit 1
fi

echo "== 1. Package manager =="
# an existing mamba, micromamba or conda is used (also the Miniforge one, which
# a non-interactive shell does not have on its PATH); otherwise micromamba is
# downloaded into the project
MAMBA=""
for c in mamba micromamba conda; do
  if command -v "$c" >/dev/null 2>&1; then MAMBA="$(command -v "$c")"; break; fi
done
if [ -z "$MAMBA" ]; then
  for c in "$HOME/miniforge3/bin/mamba" "$HOME/miniforge3/condabin/mamba" "$HOME/miniforge3/bin/conda"; do
    if [ -x "$c" ]; then MAMBA="$c"; break; fi
  done
fi
if [ -z "$MAMBA" ]; then
  MAMBA="$WORK/bin/micromamba"
  if [ ! -x "$MAMBA" ]; then
    curl -L --fail https://micro.mamba.pm/api/micromamba/osx-arm64/latest | tar -xj -C "$WORK" bin/micromamba
  fi
  export MAMBA_ROOT_PREFIX="$WORK/mamba_root"
fi
echo "Using $MAMBA ($("$MAMBA" --version | head -n 1))"

echo "== 2. Environments =="
# versions of the Linux images; only the BLAS/LAPACK library differs
for blas in $BLAS_LIST; do
  env="$WORK/env-$blas"
  if [ ! -x "$env/bin/python" ]; then
    "$MAMBA" create -y -p "$env" -c conda-forge \
      "python=3.13" "scanpy=1.13.0" "anndata=0.13.4" "numpy=2.5.5" "scipy=1.18.1" \
      "pandas=3.1.2" "scikit-learn=1.9.1" "numba=0.68.1" "llvmlite=0.50.0" \
      "pynndescent=0.8.0" "umap-learn=0.6.0" "leidenalg=0.12.0" "libleidenalg=0.13.0" \
      "python-igraph=1.0.0" "igraph=1.0.1" \
      "libblas=*=*$blas" "liblapack=*=*$blas" h5py pyyaml threadpoolctl
  fi
  { "$MAMBA" list -p "$env"
    "$env/bin/python" -c "import numpy; numpy.show_config()"
    "$env/bin/python" -c "import llvmlite.binding as b; print('numba native target:', b.get_host_cpu_name())"
  } > "results/logs/scanpy_macos_env_$blas.txt" 2>&1
  echo "$blas: environment ready ($(grep 'numba native target' "results/logs/scanpy_macos_env_$blas.txt"))"
done
PY0="$WORK/env-$(echo $BLAS_LIST | cut -d' ' -f1)/bin/python"

echo "== 3. Datasets =="
for d in $DATASETS; do
  line="$("$PY0" -c "import sys, yaml; x = yaml.safe_load(open('config/datasets.yaml'))['datasets'][sys.argv[1]]; print(x['url'], x['md5'])" "$d")"
  url="${line% *}"; want="${line##* }"
  file="data/${d}_filtered.h5"
  [ -f "$file" ] || curl -L --fail -o "$file" "$url"
  got="$(md5 -q "$file")"
  if [ "$got" != "$want" ]; then
    echo "ERROR: checksum of $file is $got, expected $want"
    exit 1
  fi
  echo "$d: checksum OK"
done

echo "== 4. Runs ($JOBS at a time) =="
export ROOT WORK
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMBA_NUM_THREADS=1
export PYTHONHASHSEED=0 NUMBA_CACHE_DIR="$WORK/numba_cache"
unset NUMBA_CPU_NAME || true
for blas in $BLAS_LIST; do for d in $DATASETS; do for s in $SEEDS; do echo "$blas $d $s"; done; done; done |
  xargs -P "$JOBS" -L 1 bash -c '
    tag=$(printf "%s__py_%s_native_s%03d" "$2" "$1" "$3")
    [ -f "$ROOT/results/scanpy/$tag.npz" ] && exit 0
    SCELL_BLAS="$1" SCELL_NUMBA=native "$WORK/env-$1/bin/python" -W ignore \
      "$ROOT/src/py/scanpy_blas_run.py" "$2" "$3" > "$ROOT/results/logs/scanpy/$tag.log" 2>&1 \
      || echo "FAILED $tag (see results/logs/scanpy/$tag.log)"
    exit 0' _
n=$(ls results/scanpy/*.npz 2>/dev/null | wc -l | tr -d ' ')
echo "Outputs in results/scanpy: $n"

echo "== 5. Checksums =="
"$PY0" src/py/scanpy_run_md5.py > results/cross_host/scanpy_md5_macos.txt
echo
echo "Finished. Copy to the Linux host:"
echo "  results/scanpy/"
echo "  results/cross_host/scanpy_md5_macos.txt"
echo "  results/logs/scanpy_macos_env_*.txt"
