# Setup Guide — scell-repro

This document is the operational companion to the project [README](../README.md). The README answers *what* and *why*; this guide answers *how*: how to install everything from scratch on a Linux server, how to verify the environment, how to launch experiments, and how to extend the project.

> **Naming convention.** Throughout this document we use absolute paths under `/path/to/scell-repro` where they appear in the repository, but the project is fully self-contained and can be cloned anywhere. Substitute your own clone directory accordingly.

---

## 1. Prerequisites

### Hardware
- Linux x86_64 host with at least:
  - **CPU**: 8+ cores recommended (the experiment grids are embarrassingly parallel)
  - **RAM**: 16 GB minimum, 32 GB+ recommended
  - **Disk**: ~250 GB free for the full grid (the per-run `.rds` files are large; the runs of the four full-grid datasets take about 220 GB, and those of the two larger datasets about 440 GB more)
- A CPU that supports at least SSE4.2; AVX2 and AVX-512 capability are required to reproduce the ISA experiments
- Docker support (Docker Engine 20+)

### Operating system
The reference environment is **AlmaLinux 10**, but any modern Linux x86_64 distribution should work. The Docker images are pinned to AlmaLinux 10 internally so the inside of the container is reproducible regardless of the host distribution.

### Software dependencies on the host

| Component | Version used | Purpose |
|---|---|---|
| R | 4.5.3 | Pipeline runtime on host |
| [rig](https://github.com/r-lib/rig) | latest | R version manager (avoids polluting system R) |
| FlexiBLAS | 3.4.2 with `NETLIB` and `OPENBLAS-OPENMP` backends | Runtime BLAS switching on host |
| Docker Engine | 20+ | Container runtime for Docker BLAS variants |
| Git | any recent | Source control |

R is expected to live at `/opt/R/4.5.3/bin/Rscript` (the path produced by `rig install 4.5.3`). All scripts in this repo hardcode that path; if your installation lives elsewhere, edit `workflows/run_single.sh` accordingly.

---

## 2. Installing the host environment

### 2.1 Install R via `rig`

```bash
# Install rig itself (one-time, follow the official instructions)
# https://github.com/r-lib/rig

# Then install R 4.5.3
rig install 4.5.3
rig default 4.5.3

# Verify
/opt/R/4.5.3/bin/R --version
```

### 2.2 Install FlexiBLAS with the required backends

On AlmaLinux / RHEL family:

```bash
sudo dnf install flexiblas flexiblas-netlib flexiblas-openblas-openmp
```

Verify the backends are available and that R sees FlexiBLAS:

```bash
flexiblas list
# expected output includes:
#   System-wide:
#     NETLIB
#     OPENBLAS-OPENMP

# Check that R is linked against FlexiBLAS
/opt/R/4.5.3/bin/Rscript -e 'sessionInfo()$BLAS'
# expected: "FlexiBLAS <something>"
```

If the second command does not mention FlexiBLAS, R was built against a fixed BLAS and cannot switch backends at runtime; the host experiments cannot be reproduced as designed.

### 2.3 Verify runtime backend switching

The `FLEXIBLAS` environment variable selects the backend per process:

```bash
FLEXIBLAS=NETLIB           /opt/R/4.5.3/bin/Rscript -e 'sessionInfo()$BLAS'
# expected: "FlexiBLAS NETLIB"

FLEXIBLAS=OPENBLAS-OPENMP  /opt/R/4.5.3/bin/Rscript -e 'sessionInfo()$BLAS'
# expected: "FlexiBLAS OPENBLAS-OPENMP"
```

These two strings are exactly what `src/R/utils/blas_check.R` parses to identify the active backend, so this check is also a validation that the BLAS verification logic will work.

### 2.4 Install Docker

Follow the official Docker Engine installation guide for your distribution. After installation:

- Make sure your user is in the `docker` group (or use `sudo` for every Docker command).
- If you are short on space in `/var/lib/docker`, configure Docker's `data-root` to a larger volume. On the reference machine this is set in `/etc/docker/daemon.json`.

---

## 3. Cloning the repository and restoring R packages

```bash
git clone git@github.com:iisgm-bioinformatics/scell-repro.git
cd scell-repro

# Restore the exact R package versions used by the project
/opt/R/4.5.3/bin/Rscript -e 'renv::restore()'
```

`renv::restore()` reads `renv.lock` and installs every package into a project-local library under `renv/library/`. It does not touch your system R or any other R project.

This step can take 20–60 minutes depending on whether binaries are available; some packages (e.g. `Matrix`, `igraph`, `Seurat`) compile from source on the first install.

If `renv::restore()` fails because of missing system dependencies (typical culprits: `libxml2-devel`, `openssl-devel`, `libcurl-devel`, `harfbuzz-devel`, `fribidi-devel`, `libgit2-devel`), install them with `dnf` and re-run.

---

## 4. Building the Docker images

The three Docker images are built with a single helper script:

```bash
bash containers/build.sh
```

This produces:

| Image | BLAS | Built by |
|---|---|---|
| `scell-repro/r-netlib` | NETLIB (single-threaded reference) | `containers/Dockerfile.r-netlib` |
| `scell-repro/r-openblas` | OpenBLAS-openmp (multi-threaded) | `containers/Dockerfile.r-openblas` |
| `scell-repro/r-mkl` | Intel MKL (multi-threaded, supports SSE4.2/AVX2/AVX-512) | `containers/Dockerfile.r-mkl` |

All three images share the same base layer:

- AlmaLinux 10
- R 4.5.3 (built from source, identical to the host R version)
- Seurat 5.4.0 with SeuratObject 5.4.0 (identical to host)
- The same project mounted at `/workspace`

Build time on the first run is roughly 30–45 minutes per image because Seurat and its dependencies are compiled from source. Subsequent rebuilds are much faster thanks to Docker layer caching.

Verify after build:

```bash
docker images | grep scell-repro
# expected:
#   scell-repro/r-netlib    latest
#   scell-repro/r-openblas  latest
#   scell-repro/r-mkl       latest
```

### Notes on the MKL image
- The image contains a small symlink fix in `/opt/intel/oneapi/mkl` so that R can resolve `libmkl_rt.so` at runtime; see comments in `containers/Dockerfile.r-mkl`.
- For the t1 case, the MKL grid scripts set `MKL_THREADING_LAYER=SEQUENTIAL` to force the single-threaded path. For multi-threaded runs they use `MKL_THREADING_LAYER=GNU`.
- The `ISA` experiments rely on the `MKL_ENABLE_INSTRUCTIONS` environment variable to force MKL onto a specific instruction set (`SSE4_2`, `AVX2`, `AVX512`).

### Notes on the OpenBLAS image
- OpenBLAS in AlmaLinux ships under multiple names: the OpenMP-threaded variant is `libopenblaso.so` (not `libopenblas.so`). The Dockerfile installs and links against the OpenMP variant explicitly. The image is named `r-openblas` for brevity, but internally it is the OpenMP build.

---

## 5. Downloading the datasets

The four full-grid datasets are public files of 10x Genomics and can be downloaded without an account. The pipeline reads each one as `data/<output_prefix>_filtered.h5`. URLs and MD5 checksums are also in `config/datasets.yaml`.

| Dataset ID | 10x Genomics dataset | Expected filename | MD5 |
|---|---|---|---|
| `pbmc10k` | "10k PBMCs from a Healthy Donor (v3 chemistry)" | `pbmc10k_filtered.h5` | `563fb0c8cae8a4410a26ac62bd2a3c1f` |
| `pbmc5k` | "5k Human PBMCs (Donor 1)" | `pbmc5k_filtered.h5` | `9945e1b94d62375d4b845ac8cc2bbae9` |
| `mouse_brain` | "5k Mouse E18 Combined Cortex, Hippocampus and Subventricular Zone Cells" | `mouse_brain_filtered.h5` | `04a0c4a7cf54fdb0fab0f2271af04603` |
| `heart_e18` | "10k Heart Cells from an E18 mouse (v3 chemistry)" | `heart_e18_filtered.h5` | `e878037dc364d0f1c1aa3845e8a5f7c2` |

```bash
mkdir -p data
B=https://cf.10xgenomics.com/samples/cell-exp
curl -L -o data/pbmc10k_filtered.h5     $B/3.0.0/pbmc_10k_v3/pbmc_10k_v3_filtered_feature_bc_matrix.h5
curl -L -o data/pbmc5k_filtered.h5      $B/9.0.0/5k_Human_Donor1_PBMC_3p_gem-x_5k_Human_Donor1_PBMC_3p_gem-x/5k_Human_Donor1_PBMC_3p_gem-x_5k_Human_Donor1_PBMC_3p_gem-x_count_sample_filtered_feature_bc_matrix.h5
curl -L -o data/mouse_brain_filtered.h5 $B/6.0.0/SC3_v3_NextGem_DI_Neurons_5K_SC3_v3_NextGem_DI_Neurons_5K/SC3_v3_NextGem_DI_Neurons_5K_SC3_v3_NextGem_DI_Neurons_5K_count_sample_feature_bc_matrix.h5
curl -L -o data/heart_e18_filtered.h5   $B/3.0.0/heart_10k_v3/heart_10k_v3_filtered_feature_bc_matrix.h5
```

Verify the MD5s after downloading:

```bash
md5sum data/*.h5
```

Each MD5 should match the table above. If they do not, the dataset version is different and downstream comparisons against the reference results may not be exactly reproducible.

### Optional: large datasets (68k PBMC and 65k lung)

The BLAS factor is also replicated on two datasets above 50,000 cells. The first is "Fresh 68k PBMCs (Donor A)" (Zheng et al. 2017; 68,579 cells). It is distributed as a 10x MEX archive, not HDF5, and is read from the directory `data/pbmc68k_filtered_mtx/`:

```bash
curl -L -o /tmp/pbmc68k.tar.gz \
  https://cf.10xgenomics.com/samples/cell-exp/1.1.0/fresh_68k_pbmc_donor_a/fresh_68k_pbmc_donor_a_filtered_gene_bc_matrices.tar.gz
md5sum /tmp/pbmc68k.tar.gz        # 0c8c546cbadc8ea8eb45be6cfe040852
mkdir -p data/pbmc68k_filtered_mtx
tar xzf /tmp/pbmc68k.tar.gz -C data/pbmc68k_filtered_mtx --strip-components=2
```

The second is the droplet (10x) part of the human lung cell atlas (Travaglini et al. 2020; 65,662 cells of lung and matched blood from three donors). It is distributed as an AnnData file (Zenodo record 7904640). Its raw counts are written to a 10x MEX directory, `data/lung65k_filtered_mtx/`, with a helper that runs inside any of the containers and filters nothing:

```bash
mkdir -p data/lung65k_download data/lung65k_filtered_mtx
curl -L -o data/lung65k_download/local.h5ad \
  https://zenodo.org/api/records/7904640/files/local.h5ad/content
md5sum data/lung65k_download/local.h5ad   # 1c459fce6fd4aa1a9fa4a87e1ccfab70
docker run --rm -v "$PWD/data:/workspace/data" -v "$PWD/workflows:/workspace/workflows:ro" \
  -w /workspace scell-repro/r-openblas \
  Rscript workflows/large_dataset/h5ad_to_mtx.R \
        data/lung65k_download/local.h5ad data/lung65k_filtered_mtx
```

The conversion also writes `annotation.tsv` (the authors' cell-type labels per barcode), which `src/R/51_dims_annotation.R` compares with the clusters at five `dims` levels.

`workflows/run_all.sh` skips either replication if its directory is absent. With a directory present, `workflows/run_large_dataset.sh <dataset>` (`pbmc68k` by default, or `lung65k`) launches 90 runs (3 BLAS × 30 seeds, about 10 minutes each), `src/R/47_large_dataset.R <dataset>` analyses them, and `workflows/run_large_dataset_fixed_hvg.sh <dataset>` repeats PCA and clustering with the variable-feature list of the NETLIB run imposed.

---

## 6. Smoke test — one run end-to-end

Before launching any experiment grid, run a single pipeline invocation to confirm the entire chain works:

```bash
./workflows/run_single.sh pbmc5k 1 NETLIB 1 5.4.0 host
```

Expected output (abridged):

```
=== Pipeline Start ===
Run ID:   pbmc5k__host_netlib_t1_s001_v540
...
=== BLAS/LAPACK Configuration ===
BLAS path:     FlexiBLAS NETLIB
LAPACK path:   FlexiBLAS NETLIB
Detected:      NETLIB
...
[BLAS] Verified: NETLIB (FlexiBLAS NETLIB)
...
=== Pipeline Complete ===
Total wall time: ~70s
```

After completion you should find:

```
results/runs/pbmc5k__host_netlib_t1_s001_v540/
  ├── pbmc5k__host_netlib_t1_s001_v540.rds
  ├── pbmc5k__host_netlib_t1_s001_v540_meta.json
  └── pbmc5k__host_netlib_t1_s001_v540_markers.csv
```

If the BLAS line reports the wrong backend, fix it before launching any grid: every comparison in the project depends on `blas_check.R` correctly identifying the active library.

For a Docker smoke test, the equivalent invocation is:

```bash
docker run --rm \
  -v $PWD/data:/workspace/data:ro \
  -v $PWD/src:/workspace/src:ro \
  -v $PWD/config:/workspace/config:ro \
  -v $PWD/results:/workspace/results \
  -w /workspace \
  -e OMP_NUM_THREADS=1 \
  -e OPENBLAS_NUM_THREADS=1 \
  -e MKL_NUM_THREADS=1 \
  scell-repro/r-openblas \
  Rscript /workspace/src/R/05_run_pipeline.R \
    --dataset pbmc5k --seed 1 --blas OPENBLAS \
    --threads 1 --version 5.4.0 --env docker
```

---

## 7. Running experiment grids

All grids are bash scripts under `workflows/`. Every script:

- Iterates over the relevant factor combinations
- Skips runs that already have an `.rds` + `_meta.json` pair on disk (idempotent / resumable)
- Logs all R output to a dedicated `results/<grid>.log` file
- Prints a per-run progress line to stdout

The canonical entry point is `workflows/run_all.sh`, which invokes every
grid in the correct order, skips runs already on disk, and then runs the
analysis scripts on the completed data. It is the script used to produce
the results reported in the manuscript and is idempotent — re-running it
after an interruption picks up where it stopped.

```bash
bash workflows/run_all.sh
```

If you prefer to launch individual grids, the breakdown is:

```bash
# 1. BLAS in Docker (3 BLAS × 4 datasets × 30 seeds × t1 = 360 runs)
bash workflows/run_blas_containers.sh

# 2. Threading in Docker (OpenBLAS t2/t4 × 4 datasets × 30 seeds = 240 runs)
bash workflows/run_threading_test.sh

# 3. ISA in Docker (3 ISA × 4 datasets × 30 seeds, MKL = 360 runs)
bash workflows/run_isa_comparison.sh

# 4. Coretype in Docker (4 coretypes × 4 datasets × 30 seeds, OpenBLAS = 480 runs)
bash workflows/run_coretype_comparison.sh

# 5. Host vs Docker (NETLIB + OpenBLAS host runs × 4 datasets × 30 seeds = 240 runs)
bash workflows/run_host_vs_docker.sh
```

Total: 1,680 unique runs across all grids (+ cross-platform runs imported
from macOS, if available).

You can launch multiple grids in parallel as long as the resulting `run_id`s do not overlap (each grid uses a distinct combination of dataset / env / BLAS / threads, so they never collide). Each grid writes to its own log file in `results/`. Multiple host grids run as independent R processes; environment variables are per-process.

For running grids unattended (in the background, surviving shell disconnects):

```bash
nohup bash workflows/run_blas_containers.sh > /dev/null 2>&1 &
```

(or use `tmux` / `screen`).

---

## 8. Comparison analyses

Once the runs are on disk, the comparison scripts in `src/R/` aggregate them and produce CSV summaries plus per-script log files.

```bash
# Layer 1 — Annoy default (the reproducibility most users see)
/opt/R/4.5.3/bin/Rscript src/R/10_compare_blas_annoy.R
/opt/R/4.5.3/bin/Rscript src/R/12_compare_seeds_annoy.R
/opt/R/4.5.3/bin/Rscript src/R/13_compare_threading_annoy.R
/opt/R/4.5.3/bin/Rscript src/R/14_compare_isa.R

# Layer 2 — RANN exact KNN (real numerical effects)
/opt/R/4.5.3/bin/Rscript src/R/15_compare_isa_exact.R
/opt/R/4.5.3/bin/Rscript src/R/17_compare_blas_exact.R
/opt/R/4.5.3/bin/Rscript src/R/18_compare_threading_exact.R
```

Layer 2 scripts re-run `FindNeighbors` with `nn.method = "rann"` on the saved Seurat objects in `results/runs/`, so they require the corresponding `.rds` files to be present.

Outputs land in `results/`:

- `blas_exact_results.csv`, `threading_exact_results.csv`, etc.
- Per-script logs `results/<analysis>_analysis.log`

---

## 9. Extending the project

### Adding a new dataset

1. Download the `.h5` file from 10x and place it in `data/<id>_filtered.h5`.
2. Add an entry in `config/datasets.yaml`:

   ```yaml
   my_dataset:
     name: "Friendly name"
     description: "..."
     organism: "..."
     cells_approx: 0
     complexity: "low|medium|high"
     purpose: "..."
     chemistry: "..."
     url: "https://..."
     md5: "..."
     output_prefix: "my_dataset"
   ```

3. Verify the smoke test:

   ```bash
   ./workflows/run_single.sh my_dataset 1 NETLIB 1 5.4.0 host
   ```

4. Either reuse an existing grid script (if your factor combinations are the same) or copy one of the existing grid scripts under `workflows/` (e.g. `run_blas_containers.sh` or `run_isa_comparison.sh`) as a template, change the `DATASETS=` array and the log filename.

### Adding a new host BLAS

1. Install the corresponding FlexiBLAS backend (e.g. `flexiblas-blis`).
2. Edit `workflows/run_single.sh` and add a `case` arm that exports the appropriate `FLEXIBLAS` value.
3. Add the new BLAS name to `config/experiment_params.yaml` under `blas: host:`.
4. Add the BLAS name to the relevant grid scripts and to `src/R/utils/blas_check.R` if its `sessionInfo()$BLAS` string is different.

### Adding a new Docker BLAS

1. Create a new `containers/Dockerfile.r-<name>` modeled on the existing ones, replacing the BLAS install step.
2. Add the build step to `containers/build.sh`.
3. Update `config/experiment_params.yaml` and the Docker grid scripts as above.

---

## 10. Troubleshooting

### `BLAS mismatch: expected 'X', detected 'Y'`
Usually means the host R was not built against FlexiBLAS, or the `FLEXIBLAS` environment variable was not exported to the R process. Verify with:

```bash
FLEXIBLAS=NETLIB /opt/R/4.5.3/bin/Rscript -e 'sessionInfo()$BLAS'
```

If this does not say `"FlexiBLAS NETLIB"`, the host R cannot switch backends and the host experiments will not be reproducible.

### Docker `no space left on device`
Configure Docker to use a different `data-root`. Edit `/etc/docker/daemon.json`:

```json
{
  "data-root": "/path/to/larger/volume/docker"
}
```

Then `systemctl restart docker`.

### `renv::restore()` errors out compiling a package
Look at the missing system dependency in the build error and install it with your package manager. Common ones on RHEL family:

```bash
sudo dnf install libxml2-devel openssl-devel libcurl-devel \
                 harfbuzz-devel fribidi-devel libgit2-devel \
                 freetype-devel libpng-devel libtiff-devel libjpeg-turbo-devel \
                 cairo-devel libXt-devel
```

### A run produced unexpected results
1. Check `results/runs/<run_id>/<run_id>_meta.json`. The `blas_library` field should match the BLAS that was supposed to be used.
2. Re-run with `-x` on the bash script to see the exact `Rscript` invocation:
   ```bash
   bash -x ./workflows/run_single.sh <args>
   ```
3. Compare the smoke test output above against your output line by line.

### A grid script reports `[FAIL]` for some runs
The R output for the failed run is in `results/<grid>.log`. Search for the run_id in that file to see the R error. The grid script will continue past the failure; you can re-launch the grid afterwards and the skip-if-exists logic will only retry the failed runs.

---

## 11. Where to look next

- The project [README](../README.md) explains the scientific question, the central two-layer finding (Annoy vs RANN), the experimental design, and the current status.
- The single source of truth for pipeline parameters is `config/experiment_params.yaml`.
- The single source of truth for dataset metadata is `config/datasets.yaml`.
- The pipeline driver is `src/R/05_run_pipeline.R`; reading it top-to-bottom is the fastest way to understand what every run actually does.
- The `src/R/utils/` directory contains the four helpers most often touched: `blas_check.R`, `io.R`, `logging.R`, `metrics.R`.
