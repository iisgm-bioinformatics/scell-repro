# scell-repro

**Does the linear-algebra environment change scRNA-seq clustering results?**

This repository holds the code of a benchmark of the Seurat 5 single-sample clustering workflow (normalise → variable features → PCA → neighbour graph → Louvain) under different numerical environments: the same code and the same data, run with different BLAS libraries, CPU instruction sets, kernels, thread counts and hosts. It contains the pipeline, the launchers of every grid of runs, the analysis scripts, the container recipes and the pinned package versions.

**What was tested.** Five environmental factors, varied one at a time: BLAS library, CPU instruction set, OpenBLAS kernel, BLAS thread count, and host against container (settings in section 2). A separate seed-control grid keeps the environment fixed and varies only the random seed (1–30); it gives the scale against which an environmental effect is read.

**How it was measured.** Every run is stored. Comparisons are made between pairs of stored runs that share dataset and seed and differ in exactly one environmental setting: adjusted Rand index (ARI) between the two sets of cluster labels, identity of the neighbour graph, and the difference between the two PCA embeddings after sign alignment, for PCs 1–30 (used for clustering) and PCs 31–50 (not used). Each comparison is made with Seurat's default approximate neighbour search (Annoy) and with exact search (RANN).

## 1. Summary of findings

The figures below are those of the article that this code accompanies; the tables of the article are produced by `src/R/31_generate_tables.R` and `src/R/42_generate_supp_tables.R`.

- **Four full-grid datasets, pipeline setting (`dims = 1:30`).** All 3,120 environmental comparisons gave ARI = 1.000. Labels varied only with the seed (ARI 0.81–1.000 over 1,740 seed pairs), and that variation came from Louvain: varying only the PCA seed changed no label.
- **Where the environments differ.** Beyond rounding, the PCA differed only in its last few computed components, which `dims = 1:30` does not use. Labels stayed identical up to `dims = 1:40` and differed at `dims = 1:50` (minimum ARI 0.69).
- **Origin.** Rounding reorders near-tied variable features, and the truncated PCA solver (`irlba`), stopped at its default tolerance, returns trailing components that depend on that order. Imposing the feature order, computing more components or tightening the tolerance restored identical labels at `dims = 1:50`.
- **Two larger datasets.** In the 68,579-cell PBMC dataset the reordering crossed the selection cut-off: some configurations selected different variable features (6–14 of 2,000) and their labels differed (mean ARI 0.90–0.91) until the feature list was fixed. The 65,662-cell lung dataset gave identical labels.
- **Other machines.** A second Linux host reproduced 2,100 of 2,100 runs checksum for checksum. A limited check on one macOS machine (one seed) gave identical labels with exact neighbour search wherever the same variable features were selected, and differences with Annoy in two datasets.
- **scanpy.** In a small supplementary experiment the BLAS library did not change scanpy's labels either; the CPU target for which its approximate neighbour search is compiled did.

Scope: one configuration (log-normalisation, `dims = 1:30`, Louvain). SCTransform, integration methods and other tools were not tested, and UMAP coordinates are not bit-identical across BLAS libraries (section 5).

## 2. Experimental design

### Datasets

| ID | Source | Organism | Cells | Role |
|---|---|---|---|---|
| `pbmc5k` | 10x Genomics | *H. sapiens* | 5,697 | full grid |
| `pbmc10k` | 10x Genomics | *H. sapiens* | 11,537 | full grid |
| `mouse_brain` | 10x Genomics | *M. musculus* | 5,354 | full grid |
| `heart_e18` | 10x Genomics | *M. musculus* | 6,877 | full grid |
| `pbmc68k` | 10x Genomics (Zheng et al. 2017) | *H. sapiens* | 68,551 (68,579 before filtering) | larger dataset |
| `lung65k` | Travaglini et al. 2020 | *H. sapiens* | 65,662 | larger dataset |

All are public. Download addresses and MD5 checksums are in `config/datasets.yaml`. The four full-grid datasets carry the grid below (14 configurations × 30 seeds = 420 runs each, 1,680 in total). The two larger datasets were run in the same 14 configurations (420 runs each) and carry the same analyses. A seventh dataset, Tabula Muris Marrow (droplet), is used only for an eigenvalue-gap diagnostic.

### Grid of the four full-grid datasets

| Factor | Settings and how they are set | Runs | Comparisons |
|---|---|---|---|
| BLAS library | NETLIB, OpenBLAS, Intel MKL: one Docker image each, single thread | 360 | 720 |
| Instruction set | SSE4.2, AVX2, AVX-512: `MKL_ENABLE_INSTRUCTIONS` in the MKL image | 360 | 480 |
| OpenBLAS kernel | PRESCOTT, NEHALEM, HASWELL, ZEN against the auto-selected SKYLAKEX: `OPENBLAS_CORETYPE` in the OpenBLAS image | 480 | 960 |
| BLAS threads | 2 and 4 against 1: `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS` in the OpenBLAS image | 240 | 480 |
| Host vs Docker | host R through FlexiBLAS (NETLIB, OpenBLAS) against the matching container | 240 | 480 |
| **Total** | | **1,680** | **3,120** |
| Seed control | all seed pairs among the NETLIB container runs | 0 (reused) | 1,740 |

Environmental comparisons are counted over both neighbour searches (half Annoy, half RANN). The coretype, threading and host rows reuse runs of the BLAS row as their reference. The seed-control grid needs no run of its own: it compares the 30 NETLIB container runs of each dataset with one another, 435 pairs per dataset.

### Further experiments

Counted apart from the 1,680 runs above; each has its launcher and analysis script (section 3).

- **Threads with MKL, and at the library default**: MKL with 2 and 4 threads (240 runs; 60 per larger dataset), and OpenBLAS and MKL with the thread variables unset (240 runs; 60 per larger dataset).
- **Cut of the PCA (`dims`)**: stored runs reclustered with RANN at `dims = 1:10`, `1:20`, `1:30`, `1:40`, `1:50` for the BLAS, instruction-set and kernel pairs, and with Annoy at `1:50`.
- **Neighbourhood size**: the BLAS comparisons repeated at `k.param` = 5, 10, 15, 20, 30, 50.
- **Louvain seed against PCA seed**: the two varied separately on the seed-control runs.
- **Number of computed components and solver tolerance**: PCA recomputed with `npcs` = 50, 80, 100, a tighter `irlba` tolerance and a full SVD, in the three BLAS images and under the instruction-set, kernel and threading settings.
- **Order and selection of the variable features**: order compared across the stored runs; PCA recomputed with an imposed order and with a matched starting vector; the larger datasets run with an imposed feature list; frequency of ties at the selection cut-off, on full datasets and on subsamples of cells.
- **Read-out across `dims`**: clusters, marker genes and their fold changes at `dims = 1:15` to `1:50` in one fixed environment; for `lung65k`, also against the cell-type annotation of its authors.
- **Eigenvalue gaps**: gap profile per dataset and the product of drift and gap per component (Davis–Kahan bound).
- **UMAP**: layouts across thread counts and across BLAS libraries.
- **scanpy**: the BLAS factor with scanpy 1.13.0 in three images of their own, plus the CPU target of numba (`NUMBA_CPU_NAME`: native, generic, haswell), on the six datasets.
- **Other machines**: a second Linux host (section 4.5) and a macOS check (section 4.4).

### Pipeline (parameters in `config/experiment_params.yaml`)

```
Read10X_h5 / Read10X -> CreateSeuratObject(min.cells = 3, min.features = 200)
  -> NormalizeData(LogNormalize, scale.factor = 10000)
  -> FindVariableFeatures(vst, nfeatures = 2000)
  -> ScaleData
  -> RunPCA(npcs = 50)
  -> RunUMAP(dims = 1:30)
  -> FindNeighbors(dims = 1:30, k.param = 20)
  -> FindClusters(resolution = 0.8, algorithm = 1 [Louvain])
  -> FindAllMarkers(wilcox, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
```

The same seed is passed explicitly to `RunPCA`, `RunUMAP` and `FindClusters`.

## 3. Repository layout

```
scell-repro/
├── config/
│   ├── datasets.yaml                # datasets: URLs and MD5 checksums
│   └── experiment_params.yaml       # pipeline parameters and seeds
├── containers/
│   ├── Dockerfile.r-netlib          # AlmaLinux 10 + R 4.5.3 + reference BLAS
│   ├── Dockerfile.r-openblas        # same, with OpenBLAS (OpenMP build)
│   ├── Dockerfile.r-mkl             # same, with Intel MKL
│   ├── Dockerfile.py-blas           # Python + scanpy with one BLAS (build argument BLAS_IMPL)
│   └── build.sh                     # builds the three R images
├── src/R/
│   ├── 01_preprocess.R              # normalise, variable features, scale
│   ├── 02_reduce.R                  # PCA + UMAP
│   ├── 03_cluster.R                 # FindNeighbors + Louvain
│   ├── 04_markers.R                 # FindAllMarkers
│   ├── 05_run_pipeline.R            # one run (--dataset --seed --blas --threads --version --env)
│   ├── config.R                     # YAML loader, run-ID generator
│   ├── paths.R                      # paths, datasets, seeds, pipeline parameters
│   ├── restore-packages.R           # renv restore helper
│   ├── 10_compare_blas_annoy.R      # BLAS, Annoy
│   ├── 12_compare_seeds_annoy.R     # seeds, Annoy
│   ├── 13_compare_threading_annoy.R # OpenBLAS threads, Annoy
│   ├── 14_compare_isa.R             # instruction set, Annoy
│   ├── 15_compare_isa_exact.R       # instruction set, RANN
│   ├── 17_compare_blas_exact.R      # BLAS, RANN
│   ├── 18_compare_threading_exact.R # OpenBLAS threads, RANN
│   ├── 19_compare_host_vs_docker.R  # host vs Docker
│   ├── 21_compare_blas_pca_drift.R  # Frobenius distance between BLAS embeddings
│   ├── 22_compare_seeds_exact.R     # seeds, Annoy against RANN
│   ├── 23_compare_coretype.R        # OpenBLAS kernel
│   ├── 24_umap_thread_determinism.R # UMAP across thread counts
│   ├── 25_verify_blas_knn_pca.R     # BLAS: graph identity, drift by PC range
│   ├── 26_verify_seeds_knn_pca.R    # seeds: same
│   ├── 27_verify_threading_knn_pca.R # threads: same
│   ├── 28_verify_isa_knn_pca.R      # instruction set: same
│   ├── 29_sensitivity_dims.R        # dims 1:10 to 1:50, RANN
│   ├── 30_generate_figures.R        # figures
│   ├── 31_generate_tables.R         # tables of the article (Markdown + CSV)
│   ├── 31_umap_blas_diagnostic.R    # UMAP across BLAS, diagnostic logs
│   ├── 32_verify_coretype_knn_pca.R # kernel: graph identity, drift by PC range
│   ├── 33_verify_host_vs_docker_pca.R # host vs Docker: same
│   ├── 34_eigenvalue_gap_drift.R    # drift × eigenvalue gap per component
│   ├── 35_eigenvalue_gap_collapse.R # eigenvalue-gap profile per dataset
│   ├── 36_eigenvalue_gap_drift_summary.R # summary of 34 by PC range
│   ├── 37_dims50_break_structure.R  # which cells and clusters change at dims = 1:50
│   ├── 38_dims50_annoy.R            # dims = 1:50 with Annoy
│   ├── 39_marrow_gap_profile.R      # gap profile of Tabula Muris Marrow
│   ├── 40_sensitivity_k.R           # k.param sensitivity of the BLAS comparisons
│   ├── 41_failure_rate_bound.R      # count of discordant pairs, reference binomial bound
│   ├── 42_generate_supp_tables.R    # supplementary tables (CSV, LaTeX, Markdown)
│   ├── 43_louvain_dissociation.R    # Louvain seed against PCA seed
│   ├── 44_npcs_convergence.R        # npcs, tolerance, full SVD; SCELL_NPCS_MODE=factors for the other factors
│   ├── 45_dims_biology.R            # clusters, markers and fold changes across dims
│   ├── 46_config_and_threads.R      # configuration inventory, run counts, effective threads
│   ├── 47_large_dataset.R           # BLAS factor, larger datasets
│   ├── 48_hvg_selection_across_blas.R # variable features across BLAS; fixed feature list
│   ├── 49_mkl_threading.R           # MKL threads; SCELL_THREAD_MODE=default for the library default
│   ├── 50_feature_order.R           # feature order against tail drift; imposed order; start vector
│   ├── 51_dims_annotation.R         # dims levels against the authors' annotation (lung65k)
│   ├── 52_hvg_tie_frequency.R       # ties at the variable-feature cut-off
│   ├── 53_large_dataset_factors.R   # the five factors, larger datasets
│   ├── 54_large_dataset_fixed_hvg_factors.R # pbmc68k: other factors with a fixed feature list
│   ├── 55_large_dataset_dims.R      # dims sensitivity, larger datasets
│   ├── 56_large_dataset_seed_frob_annoy.R # seeds, Frobenius distance, Annoy at dims = 1:50, larger datasets
│   ├── 57_large_dataset_k_louvain.R # k.param and Louvain/PCA seed, larger datasets
│   ├── 58_large_dataset_markers.R   # marker-gene overlap, larger datasets
│   └── utils/
│       ├── blas_check.R             # detects the BLAS in use
│       ├── io.R                     # save/load runs and metadata
│       ├── logging.R                # timing, session information
│       ├── metrics.R                # ARI, sign alignment, per-PC drift
│       ├── recluster.R              # reclustering of stored runs with the pipeline parameters
│       └── umap_repro.R             # UMAP after sign alignment of the PCA
├── src/py/
│   ├── scanpy_blas_run.py           # one scanpy run (one BLAS, one numba target)
│   ├── scanpy_blas_compare.py       # comparisons of the scanpy runs (`large`: larger datasets)
│   ├── scanpy_run_md5.py            # checksums of the scanpy runs of one host
│   └── scanpy_host_compare.py       # scanpy runs of two hosts, run by run
├── workflows/
│   ├── run_all.sh                   # every grid and every analysis, in order
│   ├── run_single.sh                # one run on the host
│   ├── run_blas_containers.sh       # BLAS grid (360 runs)
│   ├── run_threading_test.sh        # OpenBLAS with 2 and 4 threads (240 runs)
│   ├── run_isa_comparison.sh        # instruction sets (360 runs)
│   ├── run_coretype_comparison.sh   # OpenBLAS kernels (480 runs)
│   ├── run_host_vs_docker.sh        # host runs (240 runs)
│   ├── run_mkl_threading.sh         # MKL with 2 and 4 threads (240 runs)
│   ├── run_default_threading.sh     # OpenBLAS and MKL, thread variables unset (240 runs)
│   ├── run_npcs_convergence.sh      # PCA under five solver settings (1,800 PCAs)
│   ├── run_npcs_convergence_factors.sh # same, under the other factors (11,700 PCAs, six datasets)
│   ├── run_feature_order.sh         # PCA with imposed feature order (1,080 PCAs), then with matched start vector
│   ├── run_hvg_ties.sh              # variable features on subsamples of cells (900 selections)
│   ├── run_large_dataset.sh         # larger dataset, 3 BLAS × 30 seeds (90 runs)
│   ├── run_large_dataset_fixed_hvg.sh # same, feature list of NETLIB imposed (60 runs)
│   ├── run_large_dataset_fixed_hvg_factors.sh # pbmc68k: other factors with the list of their reference (240 runs)
│   ├── run_large_dataset_pca_experiment.sh # larger dataset: solver (450 PCAs) or feature-order (540 PCAs) runs
│   ├── run_scanpy_blas.sh           # scanpy: 3 BLAS and 3 numba targets (600 runs; larger datasets via SCELL_DATASETS)
│   ├── npcs_convergence/run_pca.R   # PCA under one solver setting
│   ├── feature_order/               # run_pca.R (imposed order), run_startvec.R (matched start vector)
│   ├── hvg_ties/run_hvg_subsamples.R # variable features on subsamples
│   ├── large_dataset/               # run_fixed_hvg.R; h5ad_to_mtx.R (AnnData counts -> 10x MEX, lung65k)
│   ├── cross_platform/              # macOS check
│   │   ├── HOWTO.md, README.md      # step-by-step instructions, overview
│   │   ├── run_macos.sh             # the whole macOS side in one command
│   │   ├── run_macos_scanpy.sh      # the scanpy experiment on macOS, without containers
│   │   ├── restore_packages.R       # renv restore on macOS
│   │   ├── detect_blas.R            # BLAS detection
│   │   ├── run_test.R, run_test.sh  # one pipeline run with the detected BLAS
│   │   ├── run_exact_knn.R          # exact neighbour search on the stored macOS runs
│   │   └── compare.R                # macOS runs against the Linux references
│   └── cross_host/                  # comparison of two Linux hosts
│       ├── HOWTO.md                 # protocol
│       ├── pca_hash.R               # per-run MD5 (`all`: every stored run; no argument: PCA of 28 seed-1 runs)
│       ├── compare_run_hashes.sh    # per-run MD5 files of two hosts
│       └── compare_csvs.sh          # byte comparison of the analysis tables of two hosts
├── docs/setup_guide.md              # installation and operation, step by step
├── renv.lock, renv/, .Rprofile      # pinned R packages (renv)
└── LICENSE
```

Two folders are created locally and are not part of the repository: `data/` (input files, downloaded by the user) and `results/` (written by the workflows: `runs/` with one folder per run, `csv/`, `logs/`, `figures/`, `tables/`, `scanpy/`, `cross_host/`).

Runs are named `{dataset}__{env}_{blas}_t{threads}_s{seed}_v{version}`, for example `pbmc10k__docker_openblas_t1_s001_v540` (Docker, OpenBLAS, 1 thread, seed 1, Seurat 5.4.0), `pbmc10k__host_netlib_t1_s015_v540`, `pbmc10k__macos_accelerate_t1_s001_v540`. Each run folder holds the Seurat object (`.rds`), its metadata (`_meta.json`) and its markers (`_markers.csv`).

## 4. How to reproduce

`docs/setup_guide.md` gives the installation step by step, a smoke test and troubleshooting. In short:

### 4.1 Requirements

- Linux x86_64 with Docker. A CPU with AVX-512 is needed for the instruction-set factor.
- Only for the Host vs Docker factor: R 4.5.3 linked to FlexiBLAS with the `NETLIB` and `OPENBLAS-OPENMP` back-ends, at `/opt/R/4.5.3/bin/Rscript` or wherever the variable `RSCRIPT` points. Without it `run_all.sh` skips that factor.
- Disk: the stored runs of the six datasets take about 790 GB.

### 4.2 Setup

```bash
git clone https://github.com/iisgm-bioinformatics/scell-repro.git
cd scell-repro

# R images: pull the pre-built ones and tag them with the local names the
# workflows expect (recommended: building from source needs Bioconductor 3.22,
# which is now archived)
for img in r-netlib r-openblas r-mkl; do
  docker pull ghcr.io/iisgm-bioinformatics/scell-repro/$img:latest
  docker tag  ghcr.io/iisgm-bioinformatics/scell-repro/$img:latest scell-repro/$img:latest
done
# or build them (R and every package compiled from source, from renv.lock):
# bash containers/build.sh

# Optional: images of the scanpy experiment (pull and tag, or build)
for blas in netlib openblas mkl; do
  docker pull ghcr.io/iisgm-bioinformatics/scell-repro/py-$blas:latest
  docker tag  ghcr.io/iisgm-bioinformatics/scell-repro/py-$blas:latest scell-repro/py-$blas:latest
  # docker build -f containers/Dockerfile.py-blas --build-arg BLAS_IMPL=$blas -t scell-repro/py-$blas .
done

# Optional: R packages on the host (Host vs Docker factor)
Rscript src/R/restore-packages.R
```

Data, under `data/` (commands in `docs/setup_guide.md`, section 5):

- The four full-grid datasets as `data/<id>_filtered.h5`. They are required.
- Optional: `data/pbmc68k_filtered_mtx/` and `data/lung65k_filtered_mtx/` (10x MEX directories; the lung dataset is converted with `workflows/large_dataset/h5ad_to_mtx.R`).
- Optional: the two Tabula Muris Marrow droplet channels (Schaum et al. 2018, distributed through figshare) as `data/tabula_muris_marrow/Marrow-10X_P7_2/` and `data/tabula_muris_marrow/Marrow-10X_P7_3/`.

`run_all.sh` skips the steps whose optional data or images are absent.

### 4.3 Run

Everything, in order (runs, then analyses, figures and tables):

```bash
mkdir -p results/logs
nohup bash workflows/run_all.sh > results/logs/run_all.log 2>&1 &
```

Runs that exist are skipped, so the script can be launched again after an interruption; with `SCELL_RESUME=1` the analysis steps that already finished are skipped as well. On a machine with fewer cores or less memory, `SCELL_MAX_CORES`, `SCELL_LARGE_CORES`, `SCELL_LARGE_JOBS`, `SCELL_HVG_CORES` and `SCELL_MEMORY` limit how many tasks run at once (described at the top of the script). They change no result.

Or one grid at a time:

```bash
bash workflows/run_blas_containers.sh      # 3 BLAS × 4 datasets × 30 seeds
bash workflows/run_threading_test.sh       # OpenBLAS, 2 and 4 threads
bash workflows/run_isa_comparison.sh       # 3 instruction sets, MKL
bash workflows/run_coretype_comparison.sh  # 4 kernels, OpenBLAS
bash workflows/run_host_vs_docker.sh       # host NETLIB and OpenBLAS
bash workflows/run_large_dataset.sh lung65k                     # BLAS factor on a larger dataset
SCELL_DATASETS=lung65k bash workflows/run_isa_comparison.sh     # another factor on it
```

The analysis scripts read the stored runs and write to `results/csv/` and `results/logs/`. `run_all.sh` runs each of them in a container; its function `run_analysis` shows the exact call.

### 4.4 macOS check

On the Mac (R 4.5.3 from CRAN, linked to Apple Accelerate):

```bash
git clone https://github.com/iisgm-bioinformatics/scell-repro.git && cd scell-repro
Rscript workflows/cross_platform/restore_packages.R
bash workflows/cross_platform/run_macos.sh          # four full-grid datasets, seed 1
bash workflows/cross_platform/run_macos.sh large    # also the two larger ones
```

Then copy the `results/runs/*__macos_*` folders to the Linux machine and run `workflows/cross_platform/compare.R` there (`run_all.sh` does it when such runs are present). It writes `results/cross_platform_ari.csv` and `results/csv/cross_platform_knn.csv`. Details in `workflows/cross_platform/HOWTO.md`.

`bash workflows/cross_platform/run_macos_scanpy.sh` repeats the scanpy runs with the native numba target, without containers; it creates its environments inside `local/macos/` in the project folder.

In the study this was a check of limited scope: one MacBook Pro (Apple M4 Pro), one seed per dataset, not a repetition of the grid. In the five datasets where Accelerate selected the same variable features as the Linux libraries, PCs 1–30 agreed with each Linux reference to within 4 × 10⁻¹¹ and exact neighbour search gave identical labels. With Annoy the labels were identical in three of them and differed in `mouse_brain` (ARI 0.931) and `lung65k` (ARI 0.935). In `pbmc68k` Accelerate selected its own set of variable features and the labels differed.

### 4.5 Second Linux host

Two hosts that hold runs made with the same images are compared at two levels (protocol in `workflows/cross_host/HOWTO.md`):

```bash
# On each host: MD5 of the PCA embedding, the cluster labels, the ordered
# variable features and the UMAP coordinates of every stored run
mkdir -p results/cross_host
docker run --rm -e SCELL_CORES=4 \
  -v $(pwd)/results:/workspace/results:ro \
  -v $(pwd)/workflows/cross_host/pca_hash.R:/tmp/pca_hash.R:ro \
  -w /workspace scell-repro/r-openblas \
  Rscript /tmp/pca_hash.R all 2>/dev/null > results/cross_host/run_md5_$(hostname -s).txt

# On one host, with the file of the other copied next to its own: runs
bash workflows/cross_host/compare_run_hashes.sh \
  results/cross_host/run_md5_<host1>.txt results/cross_host/run_md5_<host2>.txt

# Analysis tables, with the results/csv of the other host copied to /tmp/peer_csv
bash workflows/cross_host/compare_csvs.sh /tmp/peer_csv
```

In the study the first host (Intel Core i9-10980XE) was compared with a second one (Intel Xeon W-2133); OpenBLAS selects the `SKYLAKEX` kernel on both. 2,100 runs were made on both hosts (the 1,680 of the full grid, the 240 of MKL with 2 and 4 threads and the 90 BLAS-factor runs of each larger dataset), and the four checksums were identical in all of them. The other runs (1,140) were made on the first host only.

## 5. Technical notes

- **Seeds in Seurat.** Seurat's stochastic steps set their own seed by default (`seed.use = 42` in `RunPCA` and `RunUMAP`, `random.seed = 0` in `FindClusters`), so a preceding call to `set.seed()` does not change their result. The pipeline passes the seed through those arguments.
- **BLAS detection.** `src/R/utils/blas_check.R` reads `sessionInfo()$BLAS`, which names the active FlexiBLAS back-end on the host; on macOS it follows the `libRblas` link to recognise Accelerate. The pipeline stops if the library in use is not the one requested.
- **OpenBLAS kernels.** `OPENBLAS_CORETYPE` makes OpenBLAS use the kernel written for another CPU. The Haswell and Zen settings gave bit-identical embeddings, so the four settings exercise three arithmetic paths besides the reference.
- **Threads.** The images set the BLAS thread variables to 1. Multi-threaded MKL uses `MKL_THREADING_LAYER=GNU`; single-threaded MKL uses `SEQUENTIAL`.
- **UMAP.** Seurat does not pass a thread count to `uwot`; the tests set it with `RCPP_PARALLEL_NUM_THREADS`. With a fixed `seed.use`, the layout did not depend on the thread count (1, 2, 4). Across BLAS libraries the layout is not always bit-identical even when the labels are, because components can come out with opposite sign; `src/R/utils/umap_repro.R` aligns the signs to a reference before `RunUMAP`, which removes that source but not differences of rounding size in the PCA.
- **Run isolation.** Each run writes only to its own folder, so several launchers can run at the same time.

## 6. Software versions

| Component | Version |
|---|---|
| R | 4.5.3 |
| Seurat, SeuratObject | 5.4.0 |
| irlba | 2.3.7 |
| RcppAnnoy / RANN | 0.0.23 / 2.6.2 |
| OS of the R images | AlmaLinux 10 |
| OpenBLAS / Intel oneAPI MKL (study images) | 0.3.29 / 2025.3 |
| Host of the study | AlmaLinux 10.1, FlexiBLAS 3.4.2, Intel Core i9-10980XE (Cascade Lake-X, 18 cores, AVX-512) |
| Second host | Intel Xeon W-2133 (Skylake-W, AVX-512) |
| scanpy experiment | Python 3.13, scanpy 1.13.0 |

Every R package is pinned in `renv.lock`, which the three R images and the host share.

## 7. Team and licence

Project developed in the Bioinformatics group at IISGM (Madrid).

**Maintainer**: Antonio C. Picornell Company (`antonio.picornell@iisgm.com`)

Code released under the GNU General Public License v3 (`LICENSE`).

## 8. References

Selected; the full bibliography is in the article.

- Hao, Y. *et al.* (2024). Dictionary learning for integrative, multimodal and scalable single-cell analysis. *Nature Biotechnology* 42: 293–304 (Seurat v5).
- Blondel, V. D. *et al.* (2008). Fast unfolding of communities in large networks. *Journal of Statistical Mechanics* 2008: P10008 (Louvain).
- Hubert, L. & Arabie, P. (1985). Comparing partitions. *Journal of Classification* 2: 193–218 (adjusted Rand index).
- Davis, C. & Kahan, W. M. (1970). The rotation of eigenvectors by a perturbation. III. *SIAM Journal on Numerical Analysis* 7: 1–46.
- Baglama, J. & Reichel, L. (2005). Augmented implicitly restarted Lanczos bidiagonalization methods. *SIAM Journal on Scientific Computing* 27: 19–42 (irlba).
- Wolf, F. A., Angerer, P. & Theis, F. J. (2018). SCANPY: large-scale single-cell gene expression data analysis. *Genome Biology* 19: 15.
- Sturm, G. (2021). leiden and umap not reproducible on different CPUs. GitHub issue #2014, scverse/scanpy.
- Zheng, G. X. Y. *et al.* (2017). Massively parallel digital transcriptional profiling of single cells. *Nature Communications* 8: 14049 (`pbmc68k`).
- Travaglini, K. J. *et al.* (2020). A molecular cell atlas of the human lung from single-cell RNA sequencing. *Nature* 587: 619–625 (`lung65k`).
- The Tabula Muris Consortium (2018). Single-cell transcriptomics of 20 mouse organs creates a Tabula Muris. *Nature* 562: 367–372 (Marrow droplet data).
