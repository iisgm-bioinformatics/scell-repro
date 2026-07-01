# scell-repro

**Does the computational environment change scRNA-seq clustering results?**

The same dataset analysed on different machines can produce slightly different cluster labels. We wanted to find out whether this matters for the standard Seurat 5 clustering pipeline (normalise → variable features → PCA → KNN → Louvain), and if so, which exact step is responsible.

### What we tested

Five **environmental factors**, varied one at a time on the same code, same data:

| Factor | Levels |
|---|---|
| BLAS library | NETLIB / OpenBLAS / Intel MKL |
| CPU instruction set (ISA) | SSE 4.2 / AVX2 / AVX-512 |
| CPU microarchitecture kernel | PRESCOTT / NEHALEM / HASWELL / ZEN |
| BLAS thread count | 1 / 2 / 4 |
| Host vs Docker | Bare metal vs container |

Plus a separate **seed-control grid**: environment fixed, only the random seed (1–30) varies. This measures how much the pipeline naturally moves run-to-run *without* any environmental change — the noise floor any real environmental effect would have to cross to be visible.

### How we measured

For each environmental factor, we run the full pipeline for every (dataset × level × seed) cell and compare every pair of runs that differ in *exactly* that factor (same dataset, same seed, different BLAS — for example). The score is **Adjusted Rand Index (ARI)** between the two cluster labellings: ARI = 1.0 means the two partitions are identical; ARI < 1.0 means cells got assigned to different clusters between runs.

The seed-control grid does the opposite comparison: same dataset, same environment, different seed.

The full design is **3,120 environmental comparisons** + **1,740 seed-control comparisons** across 4 public 10x Genomics datasets, run with both approximate (Annoy) and exact (RANN) nearest-neighbour search.

---

## 1. Answer

The result is **asymmetric**:

- **Environment matters: zero.** ARI = 1.0 in *every one* of the 3,120 environmental comparisons. Changing the BLAS library, instruction set, microarchitecture, thread count, or container does not move a single cell.
- **Seed matters: a lot.** ARI = 0.81–1.0 in the 1,740 seed-control comparisons. Louvain's stochastic initialisation is the *only* source of clustering variability in this workflow.

| Factor | What varies | Comparisons | ARI (Annoy) | ARI (RANN) |
|---|---|---|---|---|
| BLAS library | NETLIB / OpenBLAS / MKL | 720 | 1.0 | 1.0 |
| ISA | SSE4.2 / AVX2 / AVX-512 | 480 | 1.0 | 1.0 |
| CPU microarch kernel | PRESCOTT / NEHALEM / HASWELL / ZEN vs native | 960 | 1.0 | 1.0 |
| BLAS threading | 1, 2, 4 threads | 480 | 1.0 | 1.0 |
| Host vs Docker | Bare metal vs container | 480 | 1.0 | 1.0 |
| Cross-platform (macOS) | MacBook Pro (Apple M4 Pro) + Accelerate vs Linux Docker (`pbmc10k`, seed 1, 1 thread) | 3 | 1.0 | 1.0 |
| Seeds (control) | 1–30, environment constant | 1,740 | 0.81–1.0 | 0.79–1.0 |

Both pre-registered expectations hold: (i) Louvain seed is the only stochastic source that survives the deterministic downstream operations, and (ii) BLAS-level numerical drift exists in `RunPCA` but is filtered out by the `dims = 1:30` gate before reaching the clustering graph. Section 2 explains the mechanism. UMAP embeddings are also bit-identical across 1, 2, and 4 threads (12/12 pairs).

A separate eigenvalue-gap diagnostic on Tabula Muris Marrow droplet (Schaum et al. 2018; 14 cell types, two mouse channels, 1,975 / 4,103 cells post-QC; `39_marrow_gap_profile.R`) confirms that the gap structure that protects `dims = 1:30` is preserved on a more biologically complex substrate: PC 11–30 mean gaps on Marrow (0.71 single-channel / 0.69 merged) are *wider* than on every primary dataset (0.23–0.46), so the safe regime is not specific to the four 10x grids.

### The `dims` gate

The sole pipeline parameter that can break this invariance is `dims` in `FindNeighbors`. BLAS drift enters the pipeline at exactly one point — `RunPCA` — and shows a stark regime boundary:

| PC range | max abs diff (worst case) | Frobenius (median) |
|----------|---------------------------|--------------------|
| PC 1–30  | ~10^-10                   | ~10^-10            |
| PC 31–50 | ~10^-1                    | ~10^-2             |

When `dims` is set within the safe regime (1:30 or 1:40 for these datasets), the KNN graph is bit-identical between environments (verified: 360/360 graphs identical across BLAS pairs, 116/116 across seeds, 240/240 across threading, 240/240 across ISA, 480/480 across coretypes, 240/240 across host vs Docker), making all downstream parameters (`resolution`, `k.param`, `prune.SNN`, `algorithm`) irrelevant to environmental reproducibility.

The sensitivity analysis (6,000 reclusterings with exact RANN) confirms this: dims = 1:10 through 1:40 produce ARI = 1.0 in every one of 4,800 comparisons across BLAS, ISA, and CORETYPE (1,200 per dims level). At dims = 1:50 invariance breaks on all three factors — pooled 740/1,200 perfect (61.7%), ARI mean 0.979, minimum 0.720 on mouse_brain (ISA MKL vs MKL-AVX2), worse than Louvain's own seed variability floor of 0.81.

A separate 1,200-reclustering grid at dims = 1:50 with the default Annoy backend (`38_dims50_annoy.R`) confirms the boundary is real and not a RANN artefact: Annoy is *more* fragile than RANN at the boundary, not less (perfect 365/1,200 = 30.4%, mean ARI 0.954, minimum 0.692). Approximation noise compounds with the eigenvalue-gap perturbation when the unstable PCs 31–50 enter the KNN distance computation.

### Practical implication

Fixing `FindClusters(random.seed = s)` is the only reproducibility measure needed for standard Seurat clustering. Forcing single-threaded execution, using exact PCA, or matching BLAS libraries across machines is unnecessary.

### Contrast with scanpy / pynndescent

The closest comparable result in the field is the CPU-dependent clustering reported in scanpy (Sturm 2023, scverse/scanpy issue #2014): identical pipeline, Intel vs AMD CPU, different Leiden clusters; the workaround `NUMBA_CPU_NAME=generic` restores identity. The mechanism is JIT-compiled per-CPU machine code inside `pynndescent` — the approximate-KNN search is itself perturbed by the host CPU. Seurat differs structurally: PCA goes through `irlba` and BLAS / LAPACK (non-bit-reproducible across libraries), but `FindNeighbors` (Annoy or RANN) is *not* JIT-compiled. The arithmetic perturbation enters upstream of the KNN graph, where the `dims = 1:30` gate excludes it before any neighbour distance is computed. The location of the perturbation within the pipeline — upstream of a spectral filter that excludes it, vs directly inside the KNN search — is the architectural property that decides whether environmental non-determinism reaches the cluster labels.

---

## 2. Conceptual framework

The asymmetric outcome — Louvain seed produces variability, environmental factors do not — is the *predicted* result of four ideas, not a happy accident. Each idea corresponds to a quantity that a committed script computes. This section is the minimum vocabulary needed to follow the manuscript and the analysis scripts.

### 2.1 Louvain stochasticity — the noise floor

**What Louvain does.** It walks through cells one at a time, asking each one "are you better off in your current cluster, or should you move to a neighbour's cluster?". It picks whichever choice improves *modularity* (a global cohesion score for the partition).

**Why it is random.** The order in which the algorithm visits cells is randomised. Visiting Alice before Bob lets Alice settle first, which influences Bob's decision. Different visit orders converge to different — but all locally optimal — partitions.

**Consequence.** Run the same pipeline 30 times changing only the random seed and you get 30 partitions that *almost* agree. ARI (next subsection) is in 0.81–1.0. This is the **intrinsic noise floor** of the workflow. Any environmental factor whose effect lies below this floor cannot be distinguished from intrinsic stochasticity. Measured by `12_compare_seeds_annoy.R` and `22_compare_seeds_exact.R`.

**Analogy.** You invite 100 people to a wedding and let each one pick a table based on which group of friends they want to sit with. Almost always the same friend-groups form, but a few undecided guests end up at table A or table B depending on who walked in first.

### 2.2 Adjusted Rand Index — the unit of every comparison

**What it is.** A number between 0 and 1 comparing two cluster assignments of the same cells.
- **ARI = 1.0**: the two partitions are identical (cluster labels can differ — what matters is who is grouped with whom).
- **ARI = 0**: the two partitions are no more in agreement than two random assignments.

**Why we don't use "fraction of cells in agreement".** That metric is misleading. If 95% of cells happen to be in the largest cluster, two partitions agree 95% of the time even if they have learned nothing. ARI corrects for chance and for cluster-size distribution.

**How to read it here.** "ARI = 1.0 in 360/360 comparisons" means *every* compared pair produces byte-identical clusters — not statistically indistinguishable, identical. ARI = 0.97 means a few cells have moved between adjacent clusters; ARI = 0.72 means a substantial fraction of the partition has reorganised.

### 2.3 Davis–Kahan — the mechanism

This is the idea that explains why the asymmetric outcome is the *predicted* one.

**The setup.** PCA finds principal directions (eigenvectors) and the variance along each direction (eigenvalues). When numerical perturbation hits the PCA solver — using MKL instead of NETLIB, AVX2 instead of AVX-512 — the input matrix changes by tiny rounding errors. The eigenvectors also change. **How much?**

**The bound** (Davis & Kahan, 1970), in plain language:

> *The drift of the i-th eigenvector ≤ size of the perturbation ÷ the i-th eigenvalue gap*

where **gap<sub>i</sub> = λ<sub>i</sub> − λ<sub>i+1</sub>** is the separation between consecutive eigenvalues. Formally:

$$ \|\hat v_i - v_i\| \;\lesssim\; \frac{\|E\|_\text{op}}{\text{gap}_i} $$

**The intuition.**
- *Large gap*: the *i*-th eigenvalue is far from its neighbours, the eigenvector is well anchored, and even with perturbation the algorithm still recognises which direction it is.
- *Tiny gap*: consecutive eigenvalues are nearly equal, the two eigenvectors are nearly indistinguishable, and a small perturbation rotates them freely within the near-degenerate subspace.

**The prediction that has to hold.** The product `drift_i × gap_i` should be approximately constant across all PCs and approximately equal to ‖E‖<sub>op</sub> (the operator norm of the perturbation).

**What we measured** (`34_eigenvalue_gap_drift.R`, 588 (PC, factor, dataset) measurements):
- **PC 1–40**: drift × gap ≈ 2 × 10⁻¹² — constant at machine precision ✓
- **PC 41–49**: drift × gap explodes to 4 × 10⁻³ — seven orders of magnitude larger

**Why this matters.** The clustering "break" at `dims = 1:50` is the same phenomenon as the breakdown of this invariant — read off the partition rather than the embedding. One physical mechanism, two readouts.

**Analogy.** Imagine several poles of different heights lined up. If the two tallest are 10 m and 5 m, a mild earthquake doesn't confuse you — you still know which one is which. But if two poles measure 2.001 m and 2.000 m, the same earthquake can flip your perception of which is which. The "earthquake" here is the difference between BLAS libraries; the "poles" are the eigenvalues.

### 2.4 Eigenvalue-gap collapse — why the cliff lies at PC 40

**The observation.** In single-cell data, the leading eigenvalues are large and widely separated (big gaps). The trailing eigenvalues are small and tightly bunched (tiny gaps). Measured by `35_eigenvalue_gap_collapse.R`:

| PC range | Mean gap (pbmc5k) |
|----------|-------------------:|
| 1–10     | 24.2              |
| 11–30    | 0.23              |
| 31–40    | 0.050             |
| 41–49    | 0.020             |

A **1,200× collapse** from start to end (2,300× on pbmc10k).

**The connection with Davis–Kahan.** If gap shrinks by 1,200× and ‖E‖<sub>op</sub> stays fixed, drift grows by 1,200×. That is why PC 1 has drift ~10⁻¹⁰ and PC 49 has drift ~10⁻¹ for the *same* BLAS perturbation.

**Why the cliff sits exactly at PC 40.** Not arbitrary — it is where gap stops being large enough for Davis–Kahan to bound drift below the threshold that would change a nearest-neighbour ranking. The location of the cliff is a property of the data's spectrum, not of any specific BLAS implementation.

**Sign alignment caveat.** Eigenvectors are defined up to a sign; `irlba` may converge to v<sub>i</sub> or to −v<sub>i</sub> depending on its random starting vector. Every drift measurement in this project applies a per-PC sign alignment (`sign(colSums(ea * eb))`) before computing `max|Δ|`, otherwise the residual is dominated by trivial sign flips rather than real numerical difference.

### 2.5 The single gate — why nothing else matters

**The mechanism.** Only the PCs in `dims = 1:k` reach `FindNeighbors`. The rest are simply ignored.

**With `dims = 1:30`** (Seurat's default):
- PCs 31–50 (the unstable tail) never enter the KNN distance computation.
- The KNN graph is bit-identical across every environment tested (verified: 1,560 / 1,560 graphs identical).
- The input to `FindClusters` is the same in every environment.

**And then everything downstream is irrelevant.** Change `resolution`, `k.param`, `prune.SNN`, Louvain vs Leiden — all of these parameters operate on the same KNN graph, so they produce the same answer in every environment. The invariance is not a happy accident: it is **structural**, sustained by closing the gate at exactly the right place.

**Why `dims = 1:50` breaks it.** PCs 41–49 (where Davis–Kahan no longer holds) enter the KNN distance computation. Distances change, neighbours change, the graph changes, the partition changes.

### 2.6 In one sentence

The pipeline is reproducible because (1) Louvain contributes a controlled, small amount of stochastic noise; (2) BLAS perturbation only damages the high-order PCs where eigenvalues are nearly degenerate; and (3) `dims = 1:30` excludes exactly those PCs.

---

## 3. Experimental design

The opening already names the two grids and the metric. This section gives the concrete details: which datasets, which technical levers were used to flip each factor, and the exact pipeline parameters every run shares. Each (dataset × level × seed) combination produces one isolated run on disk; comparison scripts then read pairs of runs and compute ARI without re-running the pipeline.

### Datasets (all public, from 10x Genomics)

| ID | Organism | Cells (post-QC) | Topology |
|---|---|---|---|
| `pbmc5k` | *H. sapiens* | 5,697 | discrete clusters |
| `pbmc10k` | *H. sapiens* | 11,537 | discrete clusters |
| `mouse_brain` | *M. musculus* | 5,354 | heterogeneous cortical |
| `heart_e18` | *M. musculus* | 6,877 | developmental trajectory |

### Factors

| Factor | Levels | Method |
|---|---|---|
| BLAS | NETLIB, OpenBLAS-openmp, Intel MKL | Docker images (one per backend) |
| ISA | SSE4.2, AVX2, AVX-512 | `MKL_ENABLE_INSTRUCTIONS` in MKL image |
| CPU microarch kernel | PRESCOTT, NEHALEM, HASWELL, ZEN vs SKYLAKEX | `OPENBLAS_CORETYPE` in OpenBLAS image |
| BLAS threading | 1, 2, 4 | `OMP_NUM_THREADS` with OpenBLAS |
| UMAP threading | 1, 2, 4 | `RCPP_PARALLEL_NUM_THREADS` for uwot |
| Host vs Docker | AlmaLinux 10 bare-metal vs Docker | FlexiBLAS on host, matched BLAS |
| Seeds | 1–30 | Pipeline seed parameter |
| Dims sensitivity | 1:10, 1:20, 1:30, 1:40, 1:50 | Reclustering with RANN at each level |

### Pipeline (fixed in `config/experiment_params.yaml`)

```
Read10X_h5 -> CreateSeuratObject(min.cells=3, min.features=200)
           -> NormalizeData(LogNormalize, scale_factor=10000)
           -> FindVariableFeatures(vst, nfeatures=2000)
           -> ScaleData
           -> RunPCA(npcs=50)
           -> RunUMAP(dims=1:30)
           -> FindNeighbors(dims=1:30, k=20)
           -> FindClusters(resolution=0.8, algorithm=1 [Louvain])
           -> FindAllMarkers(wilcox, only_pos=TRUE, logfc=0.25)
```

---

## 4. Repository layout

```
scell-repro/
├── config/
│   ├── datasets.yaml              # dataset metadata, URLs, MD5s
│   └── experiment_params.yaml     # pipeline parameters (single source of truth)
├── containers/
│   ├── Dockerfile.r-netlib        # AlmaLinux 10 + R 4.5.3 + NETLIB
│   ├── Dockerfile.r-openblas      # + OpenBLAS-openmp
│   ├── Dockerfile.r-mkl           # + Intel MKL
│   └── build.sh
├── data/                          # .h5 files (gitignored, download from 10x)
├── src/R/
│   ├── 01_preprocess.R            # QC filtering
│   ├── 02_reduce.R                # PCA + UMAP
│   ├── 03_cluster.R               # FindNeighbors + Louvain
│   ├── 04_markers.R               # FindAllMarkers
│   ├── 05_run_pipeline.R          # main driver (CLI: dataset/seed/blas/threads/env)
│   ├── config.R                   # YAML loader, run_id generator
│   ├── paths.R                    # centralised paths + DATASETS / SEEDS (YAML-validated)
│   ├── restore-packages.R         # renv restore helper (Linux)
│   ├── 10_compare_blas_annoy.R    # BLAS effect (Annoy + PCA drift)
│   ├── 12_compare_seeds_annoy.R   # seed variability (Annoy + PCA Frobenius)
│   ├── 13_compare_threading_annoy.R  # threading effect (Annoy)
│   ├── 14_compare_isa.R           # ISA effect (Annoy + PCA drift)
│   ├── 15_compare_isa_exact.R     # ISA with RANN
│   ├── 17_compare_blas_exact.R    # BLAS with RANN
│   ├── 18_compare_threading_exact.R  # threading with RANN
│   ├── 19_compare_host_vs_docker.R   # host vs Docker (Annoy + RANN + PCA)
│   ├── 21_compare_blas_pca_drift.R       # BLAS PCA Frobenius (all seeds)
│   ├── 22_compare_seeds_exact.R          # seed: Annoy vs RANN disentanglement
│   ├── 23_compare_coretype.R             # OpenBLAS CORETYPE effect
│   ├── 24_umap_thread_determinism.R      # UMAP determinism across thread counts
│   ├── 25_verify_blas_knn_pca.R          # BLAS: KNN identity + PCA drift by PC range
│   ├── 26_verify_seeds_knn_pca.R         # Seeds: KNN identity + PCA drift by PC range
│   ├── 27_verify_threading_knn_pca.R     # Threading: KNN identity + PCA drift by PC range
│   ├── 28_verify_isa_knn_pca.R           # ISA: KNN identity + PCA drift by PC range
│   ├── 29_sensitivity_dims.R             # dims sensitivity (BLAS + ISA + CORETYPE)
│   ├── 30_generate_figures.R             # publication TIFF figures (300 DPI)
│   ├── 31_umap_blas_diagnostic.R         # UMAP BLAS diagnostic (sign-flip mechanism)
│   ├── 32_verify_coretype_knn_pca.R      # Coretype: KNN identity + PCA drift by PC range
│   ├── 33_verify_host_vs_docker_pca.R    # Host vs Docker: KNN identity + PCA drift (all 240 pairs)
│   ├── 34_eigenvalue_gap_drift.R         # Davis–Kahan: per-PC drift × gap (BLAS / ISA / coretype)
│   ├── 35_eigenvalue_gap_collapse.R      # Eigenvalue gap λᵢ − λᵢ₊₁ profile per dataset
│   ├── 36_eigenvalue_gap_drift_summary.R # Regime-stratified Davis–Kahan summary (PC ranges)
│   ├── 37_dims50_break_structure.R       # Structure of dims=1:50 break (mouse_brain)
│   ├── 38_dims50_annoy.R                 # dims=1:50 break under Annoy (vs RANN)
│   ├── 39_marrow_gap_profile.R           # Tabula Muris Marrow gap profile (multi-pop, multi-mouse batched)
│   └── utils/
│       ├── blas_check.R           # detects active BLAS (FlexiBLAS + macOS)
│       ├── io.R                   # save/load runs, session metadata
│       └── logging.R              # timing, sessionInfo serialisation
├── workflows/
│   ├── run_all.sh                 # master orchestration (all grids + all analyses)
│   ├── run_single.sh              # single parametrised run
│   ├── run_blas_containers.sh     # Docker BLAS grid (360 runs)
│   ├── run_threading_test.sh      # threading grid (240 runs)
│   ├── run_isa_comparison.sh      # ISA grid (360 runs)
│   ├── run_coretype_comparison.sh # CORETYPE grid (480 runs)
│   ├── run_host_vs_docker.sh      # host runs (240 runs)
│   ├── cross_platform/            # macOS reproducibility test
│   │   ├── HOWTO.md               # step-by-step setup for macOS
│   │   ├── README.md              # quick-start overview
│   │   ├── run_test.R             # cross-platform wrapper (pure R, no bash)
│   │   ├── run_test.sh            # bash convenience wrapper (macOS)
│   │   ├── detect_blas.R          # BLAS detection for macOS
│   │   ├── restore_packages.R     # platform-aware renv restore
│   │   └── compare.R              # compare cross-platform runs vs Linux refs
│   └── cross_host/                # second-Linux-host bit-identity check
│       ├── HOWTO.md               # two-host protocol
│       ├── pca_hash.R             # MD5 the 50-PC matrix for the canonical seed=1 subset
│       └── compare_csvs.sh        # byte-diff results/csv against a peer host
├── docs/
│   └── setup_guide.md             # operational install + run guide
├── results/                       # all gitignored; regenerable from scripts
│   ├── runs/                      # one dir per pipeline run (~190 GB)
│   ├── csv/                       # aggregated CSV outputs from comparison scripts
│   ├── logs/                      # per-script execution logs
│   └── figures/                   # publication TIFFs (regenerated by 30_*)
├── renv.lock                      # R package lockfile (R 4.5.3, Seurat 5.4.0)
├── .Rprofile                      # renv bootstrap
└── .gitignore
```

### Run naming convention

```
{dataset}__{env}_{blas}_t{threads}_s{seed}_v{version}
```

Examples:
- `pbmc10k__docker_openblas_t1_s001_v540` (Docker, OpenBLAS, thread 1, seed 1)
- `pbmc10k__host_netlib_t1_s015_v540` (host, NETLIB, seed 15)
- `pbmc10k__macos_accelerate_t1_s001_v540` (macOS, Accelerate BLAS)

---

## 5. How to reproduce

### Full experiment (Linux)

#### Requirements

- Linux x86_64 with AVX-512 support (for ISA experiments)
- R 4.5.3 via [rig](https://github.com/r-lib/rig), FlexiBLAS with NETLIB + OPENBLAS-OPENMP backends
- Docker 20+
- ~190 GB storage for the full run set

#### Setup

```bash
git clone git@github.com:iisgm-bioinformatics/scell-repro.git
cd scell-repro

# Restore R packages
Rscript src/R/restore-packages.R

# Pull the pre-built Docker images from GHCR and tag them with the local
# names the workflows expect (recommended — rebuilding from source needs
# Bioconductor 3.22, which is now archived):
for img in r-netlib r-openblas r-mkl; do
  docker pull ghcr.io/iisgm-bioinformatics/scell-repro-draft/$img:latest
  docker tag  ghcr.io/iisgm-bioinformatics/scell-repro-draft/$img:latest scell-repro/$img:latest
done
# Or build from source (~30-45 min): bash containers/build.sh

# Download datasets from 10x Genomics into data/
# Expected filenames and MD5s are in config/datasets.yaml

# (Optional) Tabula Muris Marrow droplet data for the multi-population
# generalisation diagnostic (script 39, Phase 4 of run_all.sh). Source:
# Schaum et al. 2018 (Nature 562:367), distributed via the Tabula Muris
# Figshare project — see the data-availability statement of the Schaum
# paper for the canonical Figshare DOI. Place the two droplet channels
# and annotation files under data/tabula_muris_marrow/ as:
#   data/tabula_muris_marrow/Marrow-10X_P7_2/{barcodes.tsv,genes.tsv,matrix.mtx}
#   data/tabula_muris_marrow/Marrow-10X_P7_3/{barcodes.tsv,genes.tsv,matrix.mtx}
#   data/tabula_muris_marrow/annotations_droplet.csv
#   data/tabula_muris_marrow/metadata_droplet.csv
# If absent, run_all.sh skips script 39 cleanly and runs everything else.
```

#### Run everything

```bash
nohup bash workflows/run_all.sh > results/logs/run_all.log 2>&1 &
```

This runs all pipeline grids (1,681 runs) and all comparison analyses
sequentially. Every grid has skip-if-exists logic, so the script is safe
to resume after interruption.

#### Or run individual grids

```bash
bash workflows/run_blas_containers.sh     # 360 runs: 3 BLAS x 4 datasets x 30 seeds
bash workflows/run_threading_test.sh      # 240 runs: t2/t4 x 4 datasets x 30 seeds
bash workflows/run_isa_comparison.sh      # 360 runs: 3 ISA x 4 datasets x 30 seeds
bash workflows/run_coretype_comparison.sh # 480 runs: 4 coretypes x 4 datasets x 30 seeds
bash workflows/run_host_vs_docker.sh      # 240 runs: 2 BLAS x 4 datasets x 30 seeds
```

### Cross-platform test (macOS)

To verify results on macOS (Apple Accelerate BLAS, Apple Silicon):

```bash
git clone <repo-url> && cd scell-repro
Rscript workflows/cross_platform/restore_packages.R
# Download pbmc10k (see HOWTO for instructions)
Rscript workflows/cross_platform/run_test.R pbmc10k 1
```

Then copy results back to the Linux host and run `compare.R`.
See `workflows/cross_platform/HOWTO.md` for detailed step-by-step instructions.

The procedure has been executed once on a MacBook Pro (Apple M4 Pro) running macOS on Apple Silicon (R 4.5.3, `aarch64-apple-darwin20`, Accelerate BLAS, ARM Neon) for `pbmc10k` at seed 1, single-threaded. The resulting Seurat object matches each of the three Linux Docker references (NETLIB, OpenBLAS, MKL) at ARI = 1.000. The PCA drift fingerprint mirrors the BLAS pattern observed inside Docker: `max|Δ| ≈ 2 × 10⁻¹¹` across PCs 1–30, rising to `≈ 6 × 10⁻²` at PC 50. Apple's vecLib-derived Accelerate — a different algorithmic lineage, different instruction set, different hardware — lands inside the same safe regime. Outputs in `results/cross_platform_ari.csv` and `results/compare_cross_platform.log`.

### Cross-host test (second Linux host)

To verify bit-reproducibility across two physical CPUs within the same
OpenBLAS kernel-dispatch family, the full grid was repeated on a second
Linux host with the same Docker images. Two layers of checks are
defined under `workflows/cross_host/`:

```bash
# On each host independently — emit per-run PCA-matrix hashes:
docker run --rm \
  -v $(pwd)/results:/workspace/results:ro \
  -v $(pwd)/workflows/cross_host/pca_hash.R:/tmp/pca_hash.R:ro \
  -w /workspace scell-repro/r-openblas \
  Rscript /tmp/pca_hash.R > results/cross_host/pca_md5_$(hostname -s).txt

# Then on whichever host holds the comparison — diff the two layers:
scp peer_host:/path/to/results/csv  /tmp/peer_csv
bash workflows/cross_host/compare_csvs.sh /tmp/peer_csv \
  > results/cross_host/$(date +%Y-%m-%d)_$(hostname -s)_vs_peer_csv_diff.txt
```

The procedure has been executed once with the primary host (Intel Core
i9-10980XE, Cascade Lake-X) against a second Linux host (Intel Xeon
W-2133, Skylake-W); both auto-select the OpenBLAS `SKYLAKEX` kernel.
Every aggregated CSV produced by the environmental, seed-control and
dims-sensitivity analyses on both hosts is byte-identical (31 / 31
shared CSVs match), and the 50-PC embedding matrix is MD5-identical
on every one of 28 sampled runs (4 datasets × 3 BLAS + 4 coretypes at
seed 1). See `workflows/cross_host/HOWTO.md` for the protocol.

---

## 6. Technical notes

### Seeds in Seurat
Seurat ignores global `set.seed()`. The functions `RunPCA`, `RunUMAP`, and `FindClusters` manage their own randomness via `seed.use` / `random.seed` parameters that must be passed explicitly.

### BLAS detection
`src/R/utils/blas_check.R` parses `sessionInfo()$BLAS` directly. On FlexiBLAS hosts (Linux) this reports `"FlexiBLAS NETLIB"` etc. On macOS it resolves `libRblas.dylib` symlinks to detect Apple Accelerate.

### UMAP thread determinism
uwot 0.2.3 (Seurat 5's UMAP backend) produces bit-identical embeddings regardless of the number of threads (1, 2, 4). Seurat 5.x does not pass `n.threads` to uwot; thread count is controlled via `RCPP_PARALLEL_NUM_THREADS`. Tested across all 4 datasets.

### OpenBLAS CORETYPE
`OPENBLAS_CORETYPE` forces OpenBLAS to use a specific CPU microarchitecture kernel (hand-written assembler GEMM implementations). This simulates running on different hardware without changing machines. That each coretype produces a genuinely different arithmetic path is confirmed by the non-zero sign-aligned PCA residuals observed between coretype pairs (see Results section of the manuscript).

### Run isolation
Each run lives in `results/runs/<run_id>/` with its own RDS + JSON metadata. Multiple workflow scripts can run in parallel without interference.

---

## 7. Software versions

| Component | Version |
|---|---|
| R | 4.5.3 |
| Seurat | 5.4.0 |
| SeuratObject | 5.4.0 |
| OS (host) | AlmaLinux 10.1 |
| OS (Docker) | AlmaLinux 10 |
| CPU (primary host) | Intel Core i9-10980XE (Cascade Lake-X, 18 cores, AVX-512) |
| CPU (replication host) | Intel Xeon W-2133 (Skylake-W, 6 cores, AVX-512) |

Full package versions pinned in `renv.lock`.

---

## 8. Team

Project developed in the Bioinformatics group at IISGM (Madrid).

**Maintainer**: Antonio C. Picornell Company (`antonio.picornell@iisgm.com`)

---

## 9. Open questions

The project answers its scoped question (does the environment break the standard Seurat pipeline?) but raises several follow-ups that lie beyond the experimental design:

1. **Beyond clustering.** Does the same robustness hold for trajectory inference, data integration, or pseudotime? These pipelines re-project data into shared spaces where the eigenvalue spectrum is reshaped — the gap-collapse profile that protects PCA-then-cluster may not survive `IntegrateData`, `Harmony`, or `FindTransferAnchors`.
2. **Stochastic preprocessing.** Tools like SCTransform, DoubletFinder, or batch-correction methods introduce their own randomness *upstream* of PCA. Whether the `dims = 1:30` gate still neutralises environmental drift when the input to `RunPCA` is already variable is untested here.
3. **Biological complexity.** All four primary datasets show well-separated eigenvalues through PC 30. A multi-tissue atlas (Tabula Muris, Human Cell Atlas) or heavily-batched integrated dataset could narrow eigenvalue gaps in the signal-carrying PC range, potentially shifting the safe `dims` boundary below the elbow-plot recommendation. This would create a regime where standard practice selects PCs *inside* the environmentally-unstable zone. **Tested directly** (`src/R/39_marrow_gap_profile.R`): the eigenvalue-gap profile on Tabula Muris Marrow droplet (14 annotated cell types, two mice; single-channel and merged-two-channel configurations, 1,975 / 4,103 cells post-QC) shows mean gaps in PC 11–30 that are *wider* than on every primary dataset (0.71 / 0.69 vs 0.23–0.46), with minimum gaps in that range (0.060 single-channel, 0.120 merged) above the primary-dataset minimum (pbmc5k 0.0087). On the substrate tested, the eigenvalue-gap structure that protects `dims = 1:30` survives multi-population, multi-mouse batched single-sample preprocessing. The merged-vs-single comparison combines a 2.08× cell-count increase with an inter-mouse batch axis and does not separate the two effects, so we do not attribute the quantitative differences between the two Marrow configurations to either factor in isolation. The failure mode hypothesised here remains plausible only for integration workflows (`IntegrateData`, `Harmony`) that re-project data into shared spaces and reshape the spectrum — open question 1, above.

---

## 10. References

Selected (the full bibliography appears in the manuscript).

- Hao, Y. *et al.* (2024). Dictionary learning for integrative, multimodal and scalable single-cell analysis. *Nature Biotechnology* (Seurat v5).
- Blondel, V. D. *et al.* (2008). Fast unfolding of communities in large networks. *Journal of Statistical Mechanics* (Louvain algorithm).
- Hubert, L. & Arabie, P. (1985). Comparing partitions. *Journal of Classification* 2: 193–218 (adjusted Rand index).
- Davis, C. & Kahan, W. M. (1970). The rotation of eigenvectors by a perturbation. III. *SIAM Journal on Numerical Analysis* 7(1): 1–46 (Davis–Kahan inverse-gap bound).
- Yu, Y., Wang, T. & Samworth, R. J. (2015). A useful variant of the Davis–Kahan theorem for statisticians. *Biometrika* 102(2): 315–323 (statistical formulation).
- Baglama, J. & Reichel, L. (2005). Augmented implicitly restarted Lanczos bidiagonalization methods. *SIAM Journal on Scientific Computing* (irlba).
- Sturm, G. (2023). CPU-dependent results in scanpy clustering. GitHub issue scverse/scanpy #2014 (closest comparable result; pynndescent JIT mechanism).
- Pineau, J. *et al.* (2021). Improving reproducibility in machine learning research. *JMLR* 22, 1–20 (four-quadrant reproducibility taxonomy).
- Boettiger, C. (2015). An introduction to Docker for reproducible research. *ACM SIGOPS Operating Systems Review* 49, 71–79 (containerisation does not insulate the pipeline from FP reordering).
- Shanmugavelu, S. *et al.* (2024). Impacts of floating-point non-associativity on reproducibility for HPC and deep learning applications. arXiv:2408.05148 (FP non-associativity primer).
- Schaum, N. *et al.* (2018). The Tabula Muris Consortium. *Nature* 562, 367–372 (Marrow droplet channels used for the multi-population eigenvalue-gap diagnostic).
