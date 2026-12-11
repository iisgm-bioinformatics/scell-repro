# Cross-platform reproducibility test

Verify that the Seurat pipeline produces identical results on macOS
(Apple Silicon, Accelerate BLAS) compared to the Linux reference.

## On the laptop (macOS)

```bash
git clone <repo-url> && cd scell-repro

# Install packages (uses renv.lock):
Rscript workflows/cross_platform/restore_packages.R

# Download dataset (pbmc10k has direct URL):
curl -L -o data/pbmc10k_filtered.h5 \
  'https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_10k_v3/pbmc_10k_v3_filtered_feature_bc_matrix.h5'

# Run the test (pure R):
Rscript workflows/cross_platform/run_test.R pbmc10k 1
```

Output lands in `results/runs/<dataset>__macos_<blas>_t1_s001_v540/`.

## Transfer results back

Copy the run directory to the Linux host:

```bash
scp -r results/runs/<run_id> user@linux-host:/path/to/scell-repro/results/runs/
```

## On the Linux host

```bash
Rscript workflows/cross_platform/compare.R 2>&1 | tee results/compare_cross_platform.log
```

## Files

| File | Purpose |
|------|---------|
| `run_macos.sh` | The whole macOS side in one command (BLAS check, datasets, one run per dataset, exact-search check): the four full-grid datasets, or all six with the argument `large` |
| `restore_packages.R` | Install R packages from renv.lock (macOS instructions) |
| `detect_blas.R` | Detect native BLAS on macOS (outputs one word) |
| `run_test.R` | Cross-platform wrapper: detects BLAS, calls `src/R/05_run_pipeline.R` |
| `run_test.sh` | Bash convenience wrapper for macOS (same logic as run_test.R) |
| `run_exact_knn.R` | On macOS: repeat neighbour search and clustering on the stored PCA with exact search (RANN) and with Annoy |
| `compare.R` | Compare macOS runs against Linux Docker references, and locate where a difference in labels arises |

## Detailed instructions

See [HOWTO.md](HOWTO.md) for step-by-step setup on macOS, including
troubleshooting for common installation problems.

## Prerequisites

### macOS
- R 4.5.3 (from CRAN: https://cran.r-project.org/)
- Xcode Command Line Tools: `xcode-select --install`
