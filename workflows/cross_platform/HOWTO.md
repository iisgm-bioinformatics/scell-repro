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

### 5. Download the dataset

```bash
mkdir -p data
curl -L -o data/pbmc10k_filtered.h5 \
  'https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_10k_v3/pbmc_10k_v3_filtered_feature_bc_matrix.h5'
```

### 6. Check your BLAS

```bash
Rscript workflows/cross_platform/detect_blas.R
# Expected output: ACCELERATE  (macOS CRAN R links to Apple Accelerate)
```

If it says REFBLAS, your R is using the unoptimised reference BLAS.
This is fine for the test (we're comparing results, not benchmarking).

### 7. Run the test

```bash
Rscript workflows/cross_platform/run_test.R pbmc10k 1
```

This calls the same `src/R/05_run_pipeline.R` used by all experiments.
Output goes to `results/runs/pbmc10k__macos_accelerate_t1_s001_v540/`.

Runtime: ~5-15 minutes depending on your Mac.

### 8. Transfer results to Linux

```bash
scp -r results/runs/pbmc10k__macos_*_t1_s001_v540 \
  user@linux-host:/path/to/scell-repro/results/runs/
```

---

## On the Linux host (after transferring results)

Compare cross-platform runs against the three Linux Docker references
(NETLIB, OpenBLAS, MKL):

```bash
Rscript workflows/cross_platform/compare.R 2>&1 | tee results/compare_cross_platform.log
```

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
