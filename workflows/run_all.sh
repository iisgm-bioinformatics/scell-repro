#!/usr/bin/env bash
# =============================================================================
# run_all.sh — Master orchestration script for the entire scell-repro project
# =============================================================================
# Runs all pipeline grids and all comparison analyses sequentially.
# Designed to be launched in background on a fresh machine:
#
#   nohup bash workflows/run_all.sh > results/logs/run_all.log 2>&1 &
#
# Every grid has skip-if-exists logic, so the script is safe to resume
# after interruption. Re-running skips completed runs and picks up where
# it left off.
#
# Total runs (4 datasets): ~1680 pipeline runs + ~29 analysis scripts
# Estimated time: 24-48 hours depending on hardware
#
# -----------------------------------------------------------------------------
# Requirements on any Linux host:
#   - docker (BuildKit not required)
#   - Docker images tagged scell-repro/r-netlib, scell-repro/r-openblas,
#     scell-repro/r-mkl already present (docker image pull/load beforehand;
#     the Dockerfiles and build.sh live under containers/).
#   - Datasets at data/{pbmc5k,pbmc10k,mouse_brain,heart_e18}_filtered.h5.
#
# Optional (only needed for Phase 2 host-vs-docker):
#   - R 4.5.3 linked to FlexiBLAS on the host.
#   - If installed at a non-default location, export RSCRIPT before running,
#     e.g.: RSCRIPT=/usr/local/bin/Rscript bash workflows/run_all.sh
#
# If host R / FlexiBLAS is unavailable the Phase 2 grid is skipped cleanly;
# everything else (including cross-platform compare) runs inside Docker.
# =============================================================================
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$PROJECT_DIR"

# Ensure result subdirectories exist before any `tee` or analysis writes.
# Mirrors the dir.create() calls in src/R/paths.R so Phase 3 logging works
# on a clean checkout.
mkdir -p results/csv results/logs results/figures results/runs

# Host R binary (used for Phase 2 host-vs-docker only). Override via env var
# on hosts where R is installed elsewhere than /opt/R/4.5.3/bin/.
RSCRIPT="${RSCRIPT:-/opt/R/4.5.3/bin/Rscript}"

# Mounts for every docker run in this script. workflows/ is mounted so that
# workflows/cross_platform/compare.R can execute in a container when host R
# is unavailable.
DOCKER_OPTS="-v ${PROJECT_DIR}/data:/workspace/data:ro \
             -v ${PROJECT_DIR}/src:/workspace/src:ro \
             -v ${PROJECT_DIR}/config:/workspace/config:ro \
             -v ${PROJECT_DIR}/workflows:/workspace/workflows:ro \
             -v ${PROJECT_DIR}/results:/workspace/results \
             -w /workspace"

# Thread environment passed to every Phase 3 / Phase 4 analysis that this
# script invokes through `run_analysis()`. Scripts that re-run BLAS (e.g.
# 39_marrow_gap_profile.R) need single-threaded execution to be
# bit-reproducible across hosts; scripts that only consume saved RDS
# embeddings are unaffected. The Phase 1 / Phase 2 grid scripts
# (run_blas_containers.sh, run_threading_test.sh, ...) set their own
# thread environment per-run and are not affected by this variable.
THREAD_ENV="-e OMP_NUM_THREADS=1 \
            -e OPENBLAS_NUM_THREADS=1 \
            -e MKL_NUM_THREADS=1 \
            -e MKL_THREADING_LAYER=SEQUENTIAL"

log() {
  echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"
}

# =============================================================================
# Phase 0: Preflight checks
# =============================================================================
log "=== PHASE 0: PREFLIGHT CHECKS ==="

# Check Docker is installed and usable
if ! command -v docker > /dev/null 2>&1; then
  log "ERROR: docker not found on PATH. Install Docker before running this script."
  exit 1
fi
if ! docker info > /dev/null 2>&1; then
  log "ERROR: 'docker info' failed. Ensure the Docker daemon is running and the"
  log "       current user has permission to talk to it (add to 'docker' group"
  log "       or run with sudo)."
  exit 1
fi
log "Docker runtime: OK"

# Check Docker images
for img in scell-repro/r-netlib scell-repro/r-openblas scell-repro/r-mkl; do
  if ! docker image inspect "$img" > /dev/null 2>&1; then
    log "ERROR: Docker image $img not found."
    log "       Build with: bash containers/build.sh"
    log "       Or load a pre-built image: docker load -i <image>.tar"
    exit 1
  fi
done
log "Docker images: OK"

# Check datasets
DATASETS=("pbmc5k" "pbmc10k" "mouse_brain" "heart_e18")
for ds in "${DATASETS[@]}"; do
  if [ ! -f "data/${ds}_filtered.h5" ]; then
    log "ERROR: Missing dataset data/${ds}_filtered.h5"
    exit 1
  fi
done
log "Datasets: OK"

# Check Tabula Muris Marrow (optional — used only for the generalisation
# diagnostic in Phase 4, script 39). On hosts without it we skip 39 cleanly
# and run everything else.
SKIP_MARROW=1
MARROW_DIR="data/tabula_muris_marrow"
if [ -d "$MARROW_DIR/Marrow-10X_P7_2" ] && [ -d "$MARROW_DIR/Marrow-10X_P7_3" ]; then
  SKIP_MARROW=0
  log "Tabula Muris Marrow: OK"
else
  log "NOTE: $MARROW_DIR/Marrow-10X_P7_{2,3} not found — Phase 4 Marrow gap"
  log "      profile (script 39) will be skipped. See README for download."
fi

# Check host R + FlexiBLAS (optional — used only for Phase 2 host-vs-docker).
# On hosts without R/FlexiBLAS we skip Phase 2 and still run everything else.
SKIP_HOST=1
if [ ! -x "$RSCRIPT" ]; then
  log "NOTE: Host Rscript not found at $RSCRIPT — Phase 2 (host-vs-docker) will be skipped."
  log "      If you want Phase 2 on this host, install R 4.5.3 + FlexiBLAS and"
  log "      re-run with e.g. RSCRIPT=/path/to/Rscript bash workflows/run_all.sh"
else
  BLAS_CHECK=$("$RSCRIPT" -e 'cat(sessionInfo()$BLAS)' 2>/dev/null || echo "")
  if [[ "$BLAS_CHECK" == *"FlexiBLAS"* ]]; then
    SKIP_HOST=0
    log "Host R + FlexiBLAS: OK ($RSCRIPT)"
  else
    log "NOTE: Host R is not linked to FlexiBLAS ($BLAS_CHECK)."
    log "      Phase 2 (host-vs-docker) will be skipped on this host."
  fi
fi

log ""

# =============================================================================
# Phase 1: Docker pipeline runs
# =============================================================================
log "=== PHASE 1: DOCKER PIPELINE RUNS ==="

# 1a. BLAS grid (NETLIB + OpenBLAS + MKL, t1, 30 seeds, 4 datasets = 360 runs)
log "--- 1a: BLAS grid (360 runs) ---"
bash workflows/run_blas_containers.sh

# 1b. Threading grid (OpenBLAS t2/t4, 30 seeds, 4 datasets = 240 runs)
log "--- 1b: Threading grid (240 runs) ---"
bash workflows/run_threading_test.sh

# 1c. ISA grid (MKL SSE4.2/AVX2/AVX512, 30 seeds, 4 datasets = 360 runs)
log "--- 1c: ISA grid (360 runs) ---"
bash workflows/run_isa_comparison.sh

# 1d. CORETYPE grid (OpenBLAS 4 coretypes, 30 seeds, 4 datasets = 480 runs)
log "--- 1d: CORETYPE grid (480 runs) ---"
bash workflows/run_coretype_comparison.sh

log ""

# =============================================================================
# Phase 2: Host pipeline runs
# =============================================================================
if [ "$SKIP_HOST" -eq 0 ]; then
  log "=== PHASE 2: HOST PIPELINE RUNS ==="

  # 2a. Host vs Docker grid (NETLIB + OpenBLAS, 30 seeds, 4 datasets = 240 runs)
  log "--- 2a: Host vs Docker grid (240 runs) ---"
  bash workflows/run_host_vs_docker.sh
else
  log "=== PHASE 2: SKIPPED (no FlexiBLAS) ==="
fi

log ""

# =============================================================================
# Phase 3: Comparison analyses
# =============================================================================
log "=== PHASE 3: COMPARISON ANALYSES ==="

run_analysis() {
  local script="$1"
  local logfile="$2"
  local image="${3:-scell-repro/r-openblas}"

  log "Running: $script"
  docker run --rm $DOCKER_OPTS $THREAD_ENV \
    "$image" \
    Rscript "$script" 2>&1 | tee "results/logs/$logfile"
  log "Done: $script"
}

# Layer 1: Annoy (default KNN)
log "--- Layer 1: Annoy analyses ---"
run_analysis "src/R/10_compare_blas_annoy.R"       "compare_blas_annoy.log"
run_analysis "src/R/12_compare_seeds_annoy.R" "compare_seeds_annoy.log"
run_analysis "src/R/13_compare_threading_annoy.R"  "compare_threading_annoy.log"
run_analysis "src/R/14_compare_isa.R"        "compare_isa.log"       "scell-repro/r-mkl"

# Layer 2: RANN (exact KNN)
log "--- Layer 2: RANN analyses ---"
run_analysis "src/R/15_compare_isa_exact.R"       "compare_isa_exact.log"       "scell-repro/r-mkl"
run_analysis "src/R/17_compare_blas_exact.R"      "compare_blas_exact.log"
run_analysis "src/R/18_compare_threading_exact.R"  "compare_threading_exact.log"
run_analysis "src/R/22_compare_seeds_exact.R"      "compare_seeds_exact.log"

# Combined analyses (Annoy + RANN + PCA drift)
log "--- Combined analyses ---"
if [ "$SKIP_HOST" -eq 0 ]; then
  run_analysis "src/R/19_compare_host_vs_docker.R"      "compare_host_vs_docker.log"
else
  log "SKIP: src/R/19_compare_host_vs_docker.R (no host runs available)"
fi
run_analysis "src/R/23_compare_coretype.R"               "compare_coretype.log"
run_analysis "src/R/21_compare_blas_pca_drift.R"         "compare_blas_pca_drift.log"

# Verification scripts (KNN identity + PCA drift decomposition by PC range)
log "--- Verification analyses ---"
run_analysis "src/R/25_verify_blas_knn_pca.R"       "compare_verify_blas_knn_pca.log"
run_analysis "src/R/26_verify_seeds_knn_pca.R"      "verify_seeds_knn_pca.log"        "scell-repro/r-netlib"
run_analysis "src/R/27_verify_threading_knn_pca.R"  "compare_verify_threading_knn_pca.log"
run_analysis "src/R/28_verify_isa_knn_pca.R"        "compare_verify_isa_knn_pca.log"  "scell-repro/r-mkl"
run_analysis "src/R/32_verify_coretype_knn_pca.R"   "compare_verify_coretype_knn_pca.log"
if [ "$SKIP_HOST" -eq 0 ]; then
  run_analysis "src/R/33_verify_host_vs_docker_pca.R" "compare_verify_host_vs_docker_pca.log"
else
  log "SKIP: src/R/33_verify_host_vs_docker_pca.R (no host runs available)"
fi

# UMAP thread determinism
log "--- UMAP thread determinism ---"
run_analysis "src/R/24_umap_thread_determinism.R"  "umap_thread_determinism.log"

# UMAP BLAS diagnostic (writes its own two logs: umap_blas_diagnosis.log and
# umap_blas_label_check.log). Cited from results/figures/README.md.
log "--- UMAP BLAS diagnostic (pbmc5k diagnostics + all-datasets label check) ---"
log "Running: src/R/31_umap_blas_diagnostic.R"
docker run --rm $DOCKER_OPTS $THREAD_ENV \
  scell-repro/r-openblas \
  Rscript src/R/31_umap_blas_diagnostic.R
log "Done: src/R/31_umap_blas_diagnostic.R"

# Dims sensitivity (reclusterings at dims 10–50 for BLAS, ISA, CORETYPE)
log "--- Dims sensitivity ---"
run_analysis "src/R/29_sensitivity_dims.R"  "sensitivity_dims.log"

# k.param sensitivity (reclusterings at k = 5, 10, 15, 20, 30, 50 for BLAS,
# at fixed dims = 1:30, both Annoy and RANN). Robustness check that the
# headline ARI = 1.0 result is not specific to k = 20.
log "--- k.param sensitivity ---"
run_analysis "src/R/40_sensitivity_k.R"  "40_sensitivity_k.log"

# Failure-rate upper bound. Reads N from the committed environmental
# comparison CSVs (all written above) and turns the zero-discordance
# observation into a Clopper-Pearson upper confidence bound on the true
# discordance rate. Must run after every environmental comparison CSV exists.
log "--- Failure-rate upper bound (zero-discordance Clopper-Pearson) ---"
run_analysis "src/R/41_failure_rate_bound.R"  "failure_rate_bound.log"

# =============================================================================
# Phase 4: Post-hoc analyses (Davis–Kahan + dims=1:50 break structure)
# =============================================================================
# These scripts consume the per-PC variance CSV produced by 29 (Part 1) and
# the per-RDS objects in results/runs/. They are not part of the main grid
# but produce numbers cited from the manuscript Discussion / Results.
log "=== PHASE 4: POST-HOC ANALYSES ==="

# 34 (Davis-Kahan per-PC drift × gap) and 35 (eigenvalue-gap collapse profile)
# both consume sensitivity_dims_pca_variance.csv from 29. 36 then summarises
# 34's output by PC range and must run after 34.
run_analysis "src/R/34_eigenvalue_gap_drift.R"          "34_eigenvalue_gap_drift.log"
run_analysis "src/R/35_eigenvalue_gap_collapse.R"       "35_eigenvalue_gap_collapse.log"
run_analysis "src/R/36_eigenvalue_gap_drift_summary.R"  "36_eigenvalue_gap_drift_summary.log"

# 37 reconstructs the cluster vectors at dims=1:50 to characterise the
# structure of the break (RANN). 38 repeats the dims=1:50 sweep under Annoy.
run_analysis "src/R/37_dims50_break_structure.R"        "37_dims50_break_structure.log"
run_analysis "src/R/38_dims50_annoy.R"                  "38_dims50_annoy.log"

# 39 (Tabula Muris Marrow eigenvalue-gap diagnostic) consumes
# data/tabula_muris_marrow/Marrow-10X_P7_{2,3} and the per-PC variance CSV
# from 29. Skipped cleanly if the Marrow data directory is absent.
log "--- Marrow gap profile ---"
if [ "$SKIP_MARROW" -eq 0 ]; then
  run_analysis "src/R/39_marrow_gap_profile.R"          "39_marrow_gap_profile.log"
else
  log "SKIP: src/R/39_marrow_gap_profile.R (no Tabula Muris Marrow data)"
fi

# Cross-platform (requires macOS runs to be copied here).
# Runs inside Docker now that workflows/ is mounted, so there is no host R
# dependency on the Linux side.
log "--- Cross-platform ---"
CROSS_RUNS=$(find results/runs -maxdepth 1 -name '*__macos_*' 2>/dev/null | head -1)
if [ -n "$CROSS_RUNS" ]; then
  run_analysis "workflows/cross_platform/compare.R" "compare_cross_platform.log"
else
  log "SKIP: cross_platform/compare.R (no macOS runs)"
fi

# Figures
log "--- Figures ---"
run_analysis "src/R/30_generate_figures.R"  "generate_figures.log"

# Tables (consume the same CSVs as figures + meta.json from canonical
# host_netlib_t1_s001 runs for Table 1, plus marrow gap CSV from script
# 39 for Table 5). Must run after Phase 4 so Tables 5 and S1 have their
# inputs available. Sub-tables whose inputs are absent (Table 1 with no
# host runs, Table 5 with no Marrow data) are skipped with a warning
# inside 31_generate_tables.R rather than aborting the whole script.
log "--- Tables ---"
run_analysis "src/R/31_generate_tables.R"  "31_generate_tables.log"

# Per-dataset supplementary tables (S2-S9): summaries computed from the same
# per-comparison CSVs plus the Davis-Kahan and Marrow gap outputs. Must run
# after 34/36 (Davis-Kahan) and 39 (Marrow) so all inputs exist.
run_analysis "src/R/42_generate_supp_tables.R"  "42_generate_supp_tables.log"

log ""
log "=== ALL DONE ==="
log "Results in: results/csv/*.csv and results/logs/*.log"
log "$(date)"
