# HOWTO: Cross-platform reproducibility test

Step-by-step instructions for running the Seurat pipeline on macOS,
then comparing results against the Linux Docker references.

---

## macOS

### 1. Install R 4.5.3

Download and install from CRAN:
https://cran.r-project.org/bin/macosx/

Choose the installer matching your architecture:
- Apple Silicon (M1/M2/M3/M4): `R-4.5.3-arm64.pkg`
- Intel Mac: `R-4.5.3-x86_64.pkg`

Verify from Terminal:

```bash
Rscript --version
# R scripting front-end version 4.5.3 (...)
```

### 2. Install system dependencies

Install Xcode Command Line Tools (provides the C/C++/Fortran compilers
that R needs to compile packages from source):

```bash
xcode-select --install
```

Optionally install Homebrew dependencies (only needed if some packages
fail to compile):

```bash
brew install openssl libxml2 libgit2 glpk harfbuzz fribidi
```

### 3. Clone and set up

```bash
git clone <repo-url>
cd scell-repro
```

### 4. Install R packages

```bash
Rscript workflows/cross_platform/restore_packages.R
```

This uses `renv` to install the exact package versions pinned in
`renv.lock`. First run takes 15-45 minutes.

### One command for steps 5 to 8

Once the packages are installed (step 4), the rest of the macOS side can be
run in one go:

```bash
bash workflows/cross_platform/run_macos.sh
```

With the argument `large` it also covers the two larger datasets (about 3 GB
of input files; a run needs up to about 14 GB of memory):

```bash
bash workflows/cross_platform/run_macos.sh large
```

It checks that R is linked to Accelerate, downloads the datasets that are
missing and verifies their checksums, runs the pipeline once (seed 1) on each
dataset (the four full-grid ones, or all six with `large`) and repeats the
neighbour search with exact search. It stops with a message at
the first step that fails. Steps 5 to 8 below describe the same actions one by
one.

### 5. Download the datasets

The check covers the six datasets at seed 1. The commands below fetch the four
full-grid datasets; the two larger ones are distributed in other formats and
are downloaded, verified and converted by `run_macos.sh large`. Addresses and
checksums are those of `config/datasets.yaml`.

```bash
mkdir -p data
B=https://cf.10xgenomics.com/samples/cell-exp
curl -L -o data/pbmc10k_filtered.h5     "$B/3.0.0/pbmc_10k_v3/pbmc_10k_v3_filtered_feature_bc_matrix.h5"
curl -L -o data/pbmc5k_filtered.h5      "$B/9.0.0/5k_Human_Donor1_PBMC_3p_gem-x_5k_Human_Donor1_PBMC_3p_gem-x/5k_Human_Donor1_PBMC_3p_gem-x_5k_Human_Donor1_PBMC_3p_gem-x_count_sample_filtered_feature_bc_matrix.h5"
curl -L -o data/mouse_brain_filtered.h5 "$B/6.0.0/SC3_v3_NextGem_DI_Neurons_5K_SC3_v3_NextGem_DI_Neurons_5K/SC3_v3_NextGem_DI_Neurons_5K_SC3_v3_NextGem_DI_Neurons_5K_count_sample_feature_bc_matrix.h5"
curl -L -o data/heart_e18_filtered.h5   "$B/3.0.0/heart_10k_v3/heart_10k_v3_filtered_feature_bc_matrix.h5"

md5 -q data/pbmc10k_filtered.h5 data/pbmc5k_filtered.h5 data/mouse_brain_filtered.h5 data/heart_e18_filtered.h5
```

Expected checksums, in that order:

```
563fb0c8cae8a4410a26ac62bd2a3c1f
9945e1b94d62375d4b845ac8cc2bbae9
04a0c4a7cf54fdb0fab0f2271af04603
e878037dc364d0f1c1aa3845e8a5f7c2
```

### 6. Check your BLAS

```bash
Rscript workflows/cross_platform/detect_blas.R
# Must print: ACCELERATE
```

The replicate reported in the paper is the one with Apple Accelerate. R from
CRAN ships its own reference BLAS and uses Accelerate only when
`libRblas.dylib` is linked to `libRblas.vecLib.dylib`; reinstalling or updating
R resets that link. If the script prints anything else, the run measures a
different BLAS and gets a different run ID.

### 7. Run the test

```bash
for d in pbmc10k pbmc5k mouse_brain heart_e18; do
  Rscript workflows/cross_platform/run_test.R "$d" 1 2>&1 | tee "macos_$d.log"
done
```

Add `pbmc68k lung65k` to the list once their input directories exist
(`data/<name>_filtered_mtx/`).

This calls the same `src/R/05_run_pipeline.R` used by all experiments, with
the BLAS limited to one thread (`VECLIB_MAXIMUM_THREADS=1` for Accelerate; the
script sets it). Each run goes to
`results/runs/<dataset>__macos_accelerate_t1_s001_v540/`.

Runtime: a few minutes per dataset.

### 8. Exact neighbour search on the stored runs

```bash
Rscript workflows/cross_platform/run_exact_knn.R
```

For every macOS run in `results/runs/`, this repeats the neighbour search and
the clustering on the stored PCA, with exact search (RANN) and with the default
approximate search (Annoy), and writes `<run_id>_knn_check.rds` (under 2 MB)
next to the run. The comparison on the Linux host uses it to tell whether a
difference in labels between platforms comes from the approximate search. It
takes a few seconds per run.

### 9. Transfer results to Linux

Copy the run directories into `results/runs/` of the project on the Linux
host. If runs with the same ID already exist there, copy to a separate
directory first and keep the earlier ones.

```bash
scp -r results/runs/*__macos_*_t1_s001_v540 macos_*.log \
  user@linux-host:/path/to/staging/
```

---

## On the Linux host (after transferring results)

Compare cross-platform runs against the three Linux Docker references
(NETLIB, OpenBLAS, MKL):

The comparison runs in a project container, as the other analyses do
(`workflows/run_all.sh` calls it when macOS runs are present):

```bash
Rscript workflows/cross_platform/compare.R 2>&1 | tee results/logs/compare_cross_platform.log
```

The log also gives, for each run, the CPU-to-wall ratio check of the thread
setting and the comparison of the variable features.

Output: `results/cross_platform_ari.csv` with ARI, PCA Frobenius drift,
sign flips, and per-PC max differences for each comparison.

---

## Expected results

Based on the eigenvalue-gap mechanism demonstrated across three BLAS
libraries, three ISA levels, and four CPU microarchitecture kernels:

- **ARI = 1.0** if `dims = 1:30` (PCs 1-30 are well-separated for
  pbmc10k on all tested BLAS backends)
- **PCA drift**: different algorithmic lineage from NETLIB/OpenBLAS/MKL
  for Apple Accelerate, so absolute magnitude is dataset-dependent
- **Sign flips**: expected on some PCs (standard eigenvector
  indeterminacy, does not affect downstream results)

## Troubleshooting

### macOS: "library not found" during package install

Install the missing system library via Homebrew:

```bash
brew install <library-name>
```

Common ones: `openssl`, `libxml2`, `libgit2`, `hdf5`.

### macOS: HDF5 / hdf5r fails to install

```bash
brew install hdf5
Rscript -e 'install.packages("hdf5r", configure.args="--with-hdf5=$(brew --prefix hdf5)/bin/h5cc")'
```

### "here" package can't find project root

Make sure you're running from the project root directory (where `.git/`
and `renv.lock` are located):

```bash
cd /path/to/scell-repro
Rscript workflows/cross_platform/run_test.R
```

### BLAS detection returns unexpected value

Run `detect_blas.R` to see what R reports:

```bash
Rscript workflows/cross_platform/detect_blas.R
```

If it fails, check the raw BLAS path:

```bash
Rscript -e 'cat(sessionInfo()$BLAS, "\n")'
```

Report the path so detection can be added.
