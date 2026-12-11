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
# Total: 1,680 pipeline runs of the full grid (4 datasets), the further runs of
# the launchers called below (multi-threaded MKL, larger datasets, solver
# settings, feature order, subsamples) and the analysis scripts.
# Estimated time: several days, depending on hardware and on the limits below
#
# -----------------------------------------------------------------------------
# Requirements on any Linux host:
#   - docker (BuildKit not required)
#   - Docker images tagged scell-repro/r-netlib, scell-repro/r-openblas,
#     scell-repro/r-mkl already present (docker image pull/load beforehand;
#     the Dockerfiles and build.sh live under containers/).
#   - Datasets at data/{pbmc5k,pbmc10k,mouse_brain,heart_e18}_filtered.h5.
#     Optional: the two larger datasets (data/<name>_filtered_mtx) and the
#     Tabula Muris Marrow data; their steps are skipped when absent.
#
# Optional (only needed for Phase 2 host-vs-docker):
#   - R 4.5.3 linked to FlexiBLAS on the host.
#   - If installed at a non-default location, export RSCRIPT before running,
#     e.g.: RSCRIPT=/usr/local/bin/Rscript bash workflows/run_all.sh
#
# If host R / FlexiBLAS is unavailable the Phase 2 grid is skipped cleanly;
# everything else (including cross-platform compare) runs inside Docker.
#
# Optional limits for hosts with fewer cores or less memory (unset = no limit;
# they change how many tasks run at once, never a result):
#   SCELL_MAX_CORES    upper limit of the cores given to any analysis script
#   SCELL_LARGE_CORES  upper limit for the analyses that load the large datasets
#   SCELL_LARGE_JOBS   concurrent pipeline runs of a large dataset (default 6)
#   SCELL_HVG_CORES    subsamples processed at a time per container (default 4)
#   SCELL_MEMORY       memory limit of each analysis container (default: 80%
#                      of the host's memory), so that an analysis that asks
#                      for more is stopped instead of exhausting the host
#
# Resuming after an interruption: every analysis step that finishes leaves a
# marker under results/logs/.done/. With SCELL_RESUME=1 the steps that have a
# marker are skipped, so a run stopped half-way continues where it stopped.
# Without it every analysis step is run again.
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

# run_analysis <script> <logfile> [image] [cores] [script args...]
#   image  container that runs the script (default: scell-repro/r-openblas)
#   cores  value of SCELL_CORES for scripts that parallelise over runs
#          (default: unset, the script runs serially)
# large_cores <n>: n, or SCELL_LARGE_CORES if that is set and smaller.
large_cores() {
  local n="$1"
  if [ -n "${SCELL_LARGE_CORES:-}" ] && [ "$SCELL_LARGE_CORES" -lt "$n" ]; then n="$SCELL_LARGE_CORES"; fi
  echo "$n"
}

run_analysis() {
  local script="$1"
  local logfile="$2"
  local image="${3:-scell-repro/r-openblas}"
  local cores="${4:-}"
  shift $(( $# < 4 ? $# : 4 ))
  if [ -n "$cores" ] && [ -n "${SCELL_MAX_CORES:-}" ] && [ "$cores" -gt "$SCELL_MAX_CORES" ]; then
    cores="$SCELL_MAX_CORES"
  fi
  local cores_env=""
  [ -n "$cores" ] && cores_env="-e SCELL_CORES=$cores"
  local mem="${SCELL_MEMORY:-$(awk '/^MemTotal:/ {printf "%dm", $2 * 0.8 / 1024}' /proc/meminfo)}"

  local marker="results/logs/.done/$logfile"
  if [ "${SCELL_RESUME:-0}" = "1" ] && [ -f "$marker" ]; then
    log "SKIP (finished in an earlier invocation): $script $*"
    return 0
  fi
  rm -f "$marker"
  log "Running: $script $*"
  docker run --rm --memory "$mem" --memory-swap "$mem" $DOCKER_OPTS $THREAD_ENV $cores_env \
    "$image" \
    Rscript "$script" "$@" 2>&1 | tee "results/logs/$logfile"
  mkdir -p results/logs/.done && date '+%F %T' > "$marker"
  log "Done: $script $*"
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
log "--- Zero-discordance count + reference Clopper-Pearson calculation ---"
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
# from 29. Skipped cleanly if the Marrow data directory is absent. It is first
# run once per BLAS container up to FindVariableFeatures (--hvg-only), so that
# 48 can compare the feature selection of the three libraries.
log "--- Marrow gap profile ---"
if [ "$SKIP_MARROW" -eq 0 ]; then
  for LIB in netlib openblas mkl; do
    run_analysis "src/R/39_marrow_gap_profile.R"  "39_marrow_hvg_${LIB}.log"  "scell-repro/r-${LIB}"  ""  --hvg-only "$LIB"
  done
  run_analysis "src/R/39_marrow_gap_profile.R"          "39_marrow_gap_profile.log"
else
  log "SKIP: src/R/39_marrow_gap_profile.R (no Tabula Muris Marrow data)"
fi

# --- Analyses of mechanism and scope ---------------------------------------
# 43: separates Louvain stochasticity from upstream (PCA-seed) variability on
#     the stored seed-control runs (graph fixed / clustering seed fixed).
run_analysis "src/R/43_louvain_dissociation.R"  "43_louvain_dissociation.log"  "scell-repro/r-netlib"

# 44: npcs = 50 / 80 / 100, tighter irlba tolerance and full SVD. Needs the
#     PCA-only runs (4 datasets x 3 BLAS x 30 seeds x 5 solver settings).
log "--- npcs / solver convergence ---"
bash workflows/run_npcs_convergence.sh
run_analysis "src/R/44_npcs_convergence.R"  "44_npcs_convergence.log"  "scell-repro/r-openblas"  20

# 45: partition, cluster count and marker genes across dims levels in a fixed
#     environment (biological read-out, not environmental invariance).
#     Measured with the fold-change comparison: 31 GB peak and 75 min with
#     6 tasks; 12 tasks need more than 40 GB.
run_analysis "src/R/45_dims_biology.R"  "45_dims_biology.log"  "scell-repro/r-netlib"  12

# 46: configuration inventory, unique/reused run accounting and confirmation
#     that the requested thread counts took effect (from run_metadata JSONs).
run_analysis "src/R/46_config_and_threads.R"  "46_config_and_threads.log"

# 47: BLAS factor on the supplementary large datasets (pbmc68k and lung65k,
#     3 BLAS x 30 seeds each). A dataset is skipped cleanly if its data
#     directory is absent. Output files of lung65k carry the suffix _lung65k.
for LARGE in pbmc68k lung65k; do
  log "--- Large dataset ($LARGE) ---"
  if [ -d "data/${LARGE}_filtered_mtx" ]; then
    LSUF=""; [ "$LARGE" = "pbmc68k" ] || LSUF="_${LARGE}"
    bash workflows/run_large_dataset.sh "$LARGE"
    run_analysis "src/R/47_large_dataset.R"  "47_large_dataset${LSUF}.log"  "scell-repro/r-openblas"  "$(large_cores 10)" "$LARGE"
    # Same dataset with the variable-feature set held fixed (NETLIB's), to
    # separate differences in feature selection from differences in the PCA.
    bash workflows/run_large_dataset_fixed_hvg.sh "$LARGE"
    # 53: the other factors of the full grid on the same dataset (instruction
    #     set, kernel, threads, host), with the launchers of the full grid.
    SCELL_DATASETS="$LARGE" bash workflows/run_isa_comparison.sh
    SCELL_DATASETS="$LARGE" SCELL_LOG_TAG="$LARGE" bash workflows/run_coretype_comparison.sh
    SCELL_DATASETS="$LARGE" SCELL_LOG_TAG="$LARGE" bash workflows/run_threading_test.sh
    if [ "$SKIP_HOST" -eq 0 ]; then
      SCELL_DATASETS="$LARGE" SCELL_LOG_TAG="$LARGE" bash workflows/run_host_vs_docker.sh
    fi
    run_analysis "src/R/53_large_dataset_factors.R"  "53_large_dataset_factors${LSUF}.log"  "scell-repro/r-openblas"  "$(large_cores 10)" "$LARGE"
    # 55: reclusterings at dims 10-50 (RANN) for the BLAS, instruction-set and
    #     kernel factors, as 29 does on the four full-grid datasets.
    run_analysis "src/R/55_large_dataset_dims.R"  "55_large_dataset_dims${LSUF}.log"  "scell-repro/r-openblas"  "$(large_cores 10)" "$LARGE"
    # 56: seed 1 against the other seeds with Annoy and RANN, Frobenius distance
    #     between BLAS libraries and Annoy at dims = 1:50, as 22, 21 and 38 do
    #     on the four full-grid datasets. Each task loads nine stored runs in
    #     turn; fewer tasks at a time on lung65k, whose runs are larger.
    if [ "$LARGE" = "lung65k" ]; then L56_CORES=8; else L56_CORES=10; fi
    run_analysis "src/R/56_large_dataset_seed_frob_annoy.R"  "56_large_dataset_seed_frob_annoy${LSUF}.log"  "scell-repro/r-openblas"  "$(large_cores $L56_CORES)" "$LARGE"
    # 40 and 43 on the same dataset: k.param sensitivity of the BLAS pairs and
    #     Louvain seed against PCA seed, from the stored runs. Measured: about
    #     7 GB (pbmc68k) and 8.5 GB (lung65k) per task; 22 h with 9 tasks at a
    #     time on pbmc68k (exact search costs about 10 min per clustering
    #     there), 3 h with 8 on lung65k.
    run_analysis "src/R/57_large_dataset_k_louvain.R"  "57_large_dataset_k_louvain${LSUF}.log"  "scell-repro/r-openblas"  "$(large_cores $L56_CORES)" "$LARGE"
    # Analyses of the full-grid datasets that take the dataset as an argument,
    #     from the stored runs: marker-gene overlap (as 12, 13, 14; reads the
    #     stored marker tables), tests of the seed floor on the table of 56,
    #     the reference binomial bound, UMAP by thread count, seed KNN identity
    #     and PCA drift by range, and drift x eigenvalue gap for the three
    #     factors (34 needs the spectrum written by 47). 24, 26 and 34 are
    #     serial; 26 takes about 3 GB and 34 about 5 GB.
    run_analysis "src/R/58_large_dataset_markers.R"  "58_large_dataset_markers${LSUF}.log"  "scell-repro/r-openblas"  ""  "$LARGE"
    run_analysis "src/R/22_compare_seeds_exact.R"  "compare_seeds_exact_${LARGE}.log"  "scell-repro/r-openblas"  ""  "$LARGE"
    run_analysis "src/R/41_failure_rate_bound.R"  "failure_rate_bound_${LARGE}.log"  "scell-repro/r-openblas"  ""  "$LARGE"
    run_analysis "src/R/24_umap_thread_determinism.R"  "umap_thread_determinism_${LARGE}.log"  "scell-repro/r-openblas"  ""  "$LARGE"
    run_analysis "src/R/26_verify_seeds_knn_pca.R"  "verify_seeds_knn_pca_${LARGE}.log"  "scell-repro/r-openblas"  ""  "$LARGE"
    run_analysis "src/R/34_eigenvalue_gap_drift.R"  "34_eigenvalue_gap_drift_${LARGE}.log"  "scell-repro/r-openblas"  ""  "$LARGE"
    run_analysis "src/R/36_eigenvalue_gap_drift_summary.R"  "36_eigenvalue_gap_drift_summary_${LARGE}.log"  "scell-repro/r-openblas"  ""  "$LARGE"
    run_analysis "src/R/35_eigenvalue_gap_collapse.R"  "35_eigenvalue_gap_collapse_${LARGE}.log"  "scell-repro/r-openblas"  ""  "$LARGE"
    # 37 on the same dataset: structure of the dims = 1:50 break, 300 exact
    #     reclusterings as parallel tasks (about 8 GB each).
    run_analysis "src/R/37_dims50_break_structure.R"  "37_dims50_break_structure_${LARGE}.log"  "scell-repro/r-openblas"  "$(large_cores $L56_CORES)"  "$LARGE"
    # 45 on the same dataset: clusters and markers across dims levels. Measured
    #     on pbmc68k: 10 min and 7.4 GB per seed; on lung65k: 34 min and 17.6 GB
    #     per seed, hence fewer tasks at a time.
    # Measured: lung65k 76 GB peak and 4 h with 4 tasks; pbmc68k 42 GB peak
    # and 64 min with 5 tasks (about 8.5 GB per task).
    if [ "$LARGE" = "lung65k" ]; then L45_CORES=4; else L45_CORES=10; fi
    run_analysis "src/R/45_dims_biology.R"  "45_dims_biology_${LARGE}.log"  "scell-repro/r-netlib"  "$(large_cores $L45_CORES)"  "$LARGE"
    # 44 and 50 on the same dataset: PCA-only runs (one container per BLAS
    #     and seed), then the analysis. Solver settings: 450 PCAs; feature
    #     list of each library imposed, and start vector matched: 540 PCAs.
    #     Measured on pbmc68k / lung65k: PCA runs 7 h / 5 h and 21 h / 4 h
    #     (six and two containers at a time); 44 takes 39 h / 4.5 h and 50
    #     takes 18 h / 5 h, both under 30 GB.
    bash workflows/run_large_dataset_pca_experiment.sh solver "$LARGE"
    run_analysis "src/R/44_npcs_convergence.R"  "44_npcs_convergence_${LARGE}.log"  "scell-repro/r-openblas"  "$(large_cores $L56_CORES)" "$LARGE"
    bash workflows/run_large_dataset_pca_experiment.sh feature_order "$LARGE"
    run_analysis "src/R/50_feature_order.R"  "50_feature_order_${LARGE}.log"  "scell-repro/r-openblas"  "$(large_cores $L56_CORES)" "$LARGE"
    # 49 on the same dataset: multi-threaded MKL (2 and 4 threads, 60 runs).
    SCELL_DATASETS="$LARGE" SCELL_LOG_TAG="$LARGE" bash workflows/run_mkl_threading.sh
    #     Each task holds two runs and their reclusterings; the stored runs
    #     of lung65k are 2.7 times the size of those of pbmc68k, hence fewer
    #     tasks at a time.
    if [ "$LARGE" = "lung65k" ]; then MKLTHR_CORES=4; else MKLTHR_CORES=10; fi
    run_analysis "src/R/49_mkl_threading.R"  "49_mkl_threading_${LARGE}.log"  "scell-repro/r-openblas"  "$(large_cores $MKLTHR_CORES)" "$LARGE"
    # 49, default mode: OpenBLAS and MKL with the thread count left to the
    #     library (60 runs). Measured peak per run: 8.0 GB (pbmc68k), 14.1 GB
    #     (lung65k); the analysis takes 1 h 45 min and 25 min.
    if [ "$LARGE" = "lung65k" ]; then DEFTHR_WORKERS=3; DEFTHR_MEM=20g; else DEFTHR_WORKERS=2; DEFTHR_MEM=12g; fi
    SCELL_DATASETS="$LARGE" SCELL_LOG_TAG="$LARGE" SCELL_WORKERS="$DEFTHR_WORKERS" SCELL_MEMORY="$DEFTHR_MEM" \
      bash workflows/run_default_threading.sh
    DOCKER_OPTS="$DOCKER_OPTS -e SCELL_THREAD_MODE=default" \
      run_analysis "src/R/49_mkl_threading.R"  "49_default_threading_${LARGE}.log"  "scell-repro/r-openblas"  "$(large_cores $MKLTHR_CORES)" "$LARGE"
    # 54: instruction-set, kernel and MKL-threading settings with the variable
    #     features of their reference arm imposed (240 runs). Only pbmc68k: on lung65k
    #     every configuration selects the same features.
    if [ "$LARGE" = "pbmc68k" ]; then
      bash workflows/run_large_dataset_fixed_hvg_factors.sh "$LARGE"
      run_analysis "src/R/54_large_dataset_fixed_hvg_factors.R"  "54_large_dataset_fixed_hvg_factors.log"  "scell-repro/r-openblas"  "$(large_cores 10)" "$LARGE"
      # The launcher also runs MKL with the thread count left to the library
      # (30 runs, 26 min with two containers, under 7 GB each); compared here.
      DOCKER_OPTS="$DOCKER_OPTS -e SCELL_THREAD_MODE=default" \
        run_analysis "src/R/54_large_dataset_fixed_hvg_factors.R"  "54_large_dataset_fixed_hvg_default_threads.log"  "scell-repro/r-openblas"  "$(large_cores 10)" "$LARGE"
    fi
  else
    log "SKIP: large dataset (data/${LARGE}_filtered_mtx not found)"
  fi
done

# 44, factors mode: the five solver settings of 44 under the instruction-set,
#     kernel and threading settings (13 settings x 30 seeds x 5 solver
#     settings per dataset, 11,700 PCAs on the six datasets; measured: 40 h
#     with six and two containers at a time). Per-component comparison with
#     the single-thread reference of the same library, no reclustering; the
#     analysis takes about 15 min per container (8 GB starves the workers on
#     the larger datasets, 32 GB does not).
log "--- npcs / solver convergence under the other factors (11,700 PCAs) ---"
NPF_DATASETS="pbmc5k pbmc10k mouse_brain heart_e18"
for LARGE in pbmc68k lung65k; do
  [ -d "data/${LARGE}_filtered_mtx" ] && NPF_DATASETS="$NPF_DATASETS $LARGE"
done
SCELL_DATASETS="$NPF_DATASETS" bash workflows/run_npcs_convergence_factors.sh
DOCKER_OPTS="$DOCKER_OPTS -e SCELL_NPCS_MODE=factors" \
  run_analysis "src/R/44_npcs_convergence.R"  "44_npcs_convergence_factors.log"  "scell-repro/r-openblas"  10
for LARGE in pbmc68k lung65k; do
  if [ -d "data/${LARGE}_filtered_mtx" ]; then
    DOCKER_OPTS="$DOCKER_OPTS -e SCELL_NPCS_MODE=factors" SCELL_MEMORY=32g \
      run_analysis "src/R/44_npcs_convergence.R"  "44_npcs_convergence_factors_${LARGE}.log"  "scell-repro/r-openblas"  "$(large_cores 10)" "$LARGE"
  fi
done

# 48: variable-feature selection across BLAS (all datasets) and the large
#     dataset with the feature set held fixed. Parts that need the large
#     dataset are skipped inside the script if it is absent.
run_analysis "src/R/48_hvg_selection_across_blas.R"  "48_hvg_selection_across_blas.log"  "scell-repro/r-openblas"  "$(large_cores 10)"

# 49: threading factor repeated with multi-threaded MKL (2 and 4 threads,
#     4 datasets x 30 seeds = 240 runs outside the main grid).
log "--- MKL threading (240 runs) ---"
bash workflows/run_mkl_threading.sh
run_analysis "src/R/49_mkl_threading.R"  "49_mkl_threading.log"  "scell-repro/r-openblas"  12
# 49, default mode: OpenBLAS and MKL with the thread count left to the library
#     (one thread per core of the machine; 240 runs outside the main grid,
#     peak 3.7 GB per run), each compared with its 1-thread run.
log "--- Threads at the default of the library (240 runs) ---"
bash workflows/run_default_threading.sh
DOCKER_OPTS="$DOCKER_OPTS -e SCELL_THREAD_MODE=default" \
  run_analysis "src/R/49_mkl_threading.R"  "49_default_threading.log"  "scell-repro/r-openblas"  12

# 50: order of the variable features vs tail PCA drift, on the stored runs and
#     with the order imposed in the three BLAS containers (1,080 PCAs), and
#     again with the start vector of the solver matched (1,080 PCAs).
log "--- Variable-feature order ---"
bash workflows/run_feature_order.sh
run_analysis "src/R/50_feature_order.R"  "50_feature_order.log"  "scell-repro/r-openblas"  12

# 51: dims levels against the authors' cell-type annotation (lung65k only;
#     the script skips itself if the dataset or its annotation is absent).
run_analysis "src/R/51_dims_annotation.R"  "51_dims_annotation.log"  "scell-repro/r-netlib"  "$(large_cores 10)"

# 52: frequency of ties at the variable-feature cut-off: scan of the stored
#     runs and selection repeated on cell subsamples in the three BLAS
#     containers (30 subsamples per dataset and size).
log "--- Variable-feature ties ---"
bash workflows/run_hvg_ties.sh
run_analysis "src/R/52_hvg_tie_frequency.R"  "52_hvg_tie_frequency.log"  "scell-repro/r-openblas"  "$(large_cores 12)"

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

# Supplementary experiment with scanpy (three BLAS libraries and three numba
# CPU targets; 600 runs, about 2.5 min each with 2 cores). It needs the Python
# images of containers/Dockerfile.py-blas and is run only when they exist.
if docker image inspect scell-repro/py-netlib scell-repro/py-openblas scell-repro/py-mkl > /dev/null 2>&1; then
  log "--- scanpy under three BLAS libraries and three numba targets ---"
  bash workflows/run_scanpy_blas.sh 2>&1 | tee results/logs/run_scanpy_blas.log
  docker run --rm --user "$(id -u):$(id -g)" --memory 16g --memory-swap 16g \
    -v "$PWD/src:/workspace/src:ro" -v "$PWD/results:/workspace/results" -w /workspace -e HOME=/tmp \
    scell-repro/py-openblas python -W ignore src/py/scanpy_blas_compare.py \
    2>&1 | tee results/logs/scanpy_blas_compare.log
  # The same five configurations on the larger datasets (150 runs each), with
  # a comparison of their own (outputs with the suffix _large). Measured per
  # run: lung65k 9.8 GB and about 7 min (8 at a time: 2.4 h in all); pbmc68k
  # 5.5 GB and about 17 min (14 at a time: 3.3 h in all).
  SP_LARGE=1
  for LARGE in lung65k pbmc68k; do
    if [ -d "data/${LARGE}_filtered_mtx" ]; then
      if [ "$LARGE" = "lung65k" ]; then SP_JOBS=8; SP_MEM=14g; else SP_JOBS=14; SP_MEM=8g; fi
      SCELL_DATASETS="$LARGE" SCELL_JOBS="$SP_JOBS" SCELL_MEMORY="$SP_MEM" \
        bash workflows/run_scanpy_blas.sh 2>&1 | tee "results/logs/run_scanpy_blas_${LARGE}.log"
    else
      SP_LARGE=0; log "SKIP: scanpy on ${LARGE} (data/${LARGE}_filtered_mtx not found)"
    fi
  done
  if [ "$SP_LARGE" = 1 ]; then
    docker run --rm --user "$(id -u):$(id -g)" --memory 24g --memory-swap 24g \
      -v "$PWD/src:/workspace/src:ro" -v "$PWD/results:/workspace/results" -w /workspace -e HOME=/tmp \
      scell-repro/py-openblas python -W ignore src/py/scanpy_blas_compare.py large \
      2>&1 | tee results/logs/scanpy_blas_compare_large.log
  fi
else
  log "SKIP: scanpy experiment (images scell-repro/py-* not built)"
fi

# Figures
log "--- Figures ---"
run_analysis "src/R/30_generate_figures.R"  "generate_figures.log"

# Tables (consume the same CSVs as figures + meta.json from canonical
# host_netlib_t1_s001 runs, plus the marrow gap CSV from script 39). Must run
# after Phase 4 so that their inputs are available. Sub-tables whose inputs
# are absent (no host runs, no Marrow data) are skipped with a warning inside
# 31_generate_tables.R rather than aborting the whole script.
log "--- Tables ---"
run_analysis "src/R/31_generate_tables.R"  "31_generate_tables.log"

# Supplementary tables: summaries computed from the same
# per-comparison CSVs plus the Davis-Kahan and Marrow gap outputs. Must run
# after 34/36 (Davis-Kahan) and 39 (Marrow) so all inputs exist.
run_analysis "src/R/42_generate_supp_tables.R"  "42_generate_supp_tables.log"

log ""
log "=== ALL DONE ==="
log "Results in: results/csv/*.csv, results/tables/, results/figures/ and results/logs/*.log"
log "$(date)"
