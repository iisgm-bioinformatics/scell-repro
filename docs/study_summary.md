# Study summary — step by step

This document is a step-by-step narrative of what was done and why,
written to be readable without a statistics background. It is a
navigational aid and a plain-language entry point complementing the
published manuscript.

## Plain-language summary

When the same single-cell RNA-seq analysis is run on two different
computers, will it produce the same list of cell clusters? The answer
is widely assumed to be "yes", but it had rarely been measured. We
tested it for **Seurat 5** — the most widely used clustering tool in
this field — across many controlled changes in the numerical
environment (CPU type, math library, thread count, container, even
operating system). Under the standard settings most users actually
pick, the answer **is** "yes, identical clusters". The only knob
that genuinely matters is the **random seed**, which Seurat does not
randomise for the user. We then traced *why* the pipeline is so robust
and identified a single parameter (`dims`) that controls when the
guarantee begins to crack. The values everyone already uses sit
safely on the protected side.

## A note on jargon

The structure below mirrors the paper, but adds short in-line
explanations the first time each technical term appears. Where a
sentence carries **(plain: ...)**, that's a non-technical paraphrase,
not a definition for experts.

## 1. The question

Bioinformatics pipelines are widely assumed to give the same answer
on every machine. But the *exact* numbers a computer produces during
matrix algebra depend on the math library used, the CPU model, even
the order in which additions are performed — all of which are
mathematically equivalent but not **bit-identical** (plain: matching
to the last decimal of every number). Sturm (2023) showed this
assumption fails for **scanpy** (a Python single-cell tool) on Intel
vs AMD CPUs, because part of its nearest-neighbour search is
recompiled differently for each CPU model. The same risk had not been
measured for **Seurat 5**, the most widely used tool outside scanpy.

Seurat is structurally different from scanpy: its matrix
factorisation goes through `irlba` and **BLAS / LAPACK** (plain: the
standard libraries that do matrix multiplication and decomposition —
the engine of numerical linear algebra), and its nearest-neighbour
search uses Annoy or RANN, neither of which is recompiled per CPU.
Whether that structural difference protects Seurat — or whether some
other path leaks numerical non-determinism into cluster labels — was
open.

## 2. Datasets and pipeline

Four public 10x Genomics datasets (`pbmc5k`, `pbmc10k`,
`mouse_brain`, `heart_e18`; 5,354–11,537 cells) were processed with
the standard Seurat 5 single-sample workflow:

QC → `NormalizeData` → `FindVariableFeatures` → `ScaleData` →
`RunPCA` → `FindNeighbors` → `FindClusters` (Louvain,
`resolution = 0.8`) → `RunUMAP`.

In plain terms:

- **QC**: discard low-quality cells.
- **NormalizeData / ScaleData**: put all cells on a comparable scale.
- **FindVariableFeatures**: keep the genes that vary most across
  cells (the informative ones).
- **RunPCA** (Principal Component Analysis): compress thousands of
  genes into a few dozen "principal components" — directions in the
  data that capture most of the variation between cells. Each PC is
  ranked: PC 1 explains the most variation, PC 2 the next most, and
  so on.
- **FindNeighbors** (KNN): for each cell, find the *k* most similar
  cells and connect them in a graph.
- **FindClusters** (Louvain): group connected cells into clusters by
  optimising a graph-modularity score; this step uses random numbers
  internally.
- **RunUMAP**: project the cells onto a 2-D map for visualisation.

Every run used the same seed (`seed.use = 1`) so that variability
caused by random numbers could be separated from variability caused
by the numerical environment.

## 3. Five environmental perturbations

The pipeline was held fixed and only the linear-algebra layer beneath
it was substituted. Think of swapping the engine of a car while
leaving the body, wheels, and route unchanged:

1. **BLAS library** — NETLIB (the unoptimised reference
   implementation), OpenBLAS (open-source, hand-tuned), MKL
   (Intel-tuned). Selected at runtime via FlexiBLAS, so the R /
   Seurat binary is identical across the three.
   *(plain: swap the math library; everything else stays the same.)*
2. **CPU instruction set (ISA)** — SSE 4.2, AVX2, AVX-512 inside MKL
   via `MKL_ENABLE_INSTRUCTIONS`.
   *(plain: force the CPU to use older or newer batch-arithmetic
   instructions, simulating older or newer CPU generations.)*
3. **OpenBLAS microarchitecture kernel (CORETYPE)** — Prescott,
   Nehalem, Haswell, Zen, vs the native SkylakeX, via
   `OPENBLAS_CORETYPE`.
   *(plain: force OpenBLAS to use the matrix-multiplication kernel
   written for an older or different CPU family.)*
4. **BLAS threading** — 1, 2, and 4 threads.
   *(plain: how many CPU cores cooperate on each matrix
   multiplication. Different thread counts can sum numbers in
   different orders.)*
5. **Host vs Docker** — AlmaLinux 10 bare-metal versus matched Docker
   images for both BLAS backends.
   *(plain: running directly on the machine vs inside a container.)*

Every comparison was repeated under both Seurat's default
approximate-KNN (**Annoy**, fast but inexact) and an exact KD-tree
(**RANN**, slower but exact), so an artefact specific to the
approximate algorithm could neither hide nor fabricate an apparent
effect.

## 4. Seed-control grid

A separate 30-seed grid varied **only the random seed**, holding the
environment fixed. Seurat's clustering step (Louvain) is *stochastic*
(plain: it uses random numbers internally), so re-running it twice
with different seeds can give slightly different cluster boundaries
even on the very same machine. This grid measures the *intrinsic
floor* of variability the user already accepts when they re-run the
analysis. Any environmental claim has to be measured against this
floor: an environmental factor only matters if its effect is larger
than the noise the pipeline already has built in.

## 5. Comparison metric

Cluster labellings were compared with the **Adjusted Rand Index
(ARI)**: a single number where 1.0 means the two clusterings are
identical (same cells in the same groups, ignoring how the groups
happen to be numbered) and ~0 means they agree only as much as random
labels would. ARI is symmetric, doesn't care about cluster ordering
or count, and is the standard metric in this field. The PCA
embeddings, KNN graphs, UMAPs, and cluster sizes were also recorded
so we could localise *where* in the pipeline numerical differences
first enter and *where* they are absorbed.

## 6. Result of the primary grid

**3,120 environmental comparisons → ARI = 1.0 in every single case**,
under both Annoy (approximate) and RANN (exact) nearest-neighbour
search. The KNN graph that `FindClusters` consumes is **byte-identical**
(plain: every bit on disk matches) in 1,560 / 1,560 verified pairs.
Louvain's seed-driven floor sits at ARI 0.81–1.0 (1,740 pairs) —
the only non-trivial source of variability the user actually faces.

In one sentence: **changing the math library, the CPU type, the
thread count, or the container leaves the cluster labels completely
unchanged; changing the random seed sometimes does not.**

## 7. Why the invariance holds (mechanism)

This is the part that needs the most translation, because the answer
is genuinely subtle and not obvious in advance.

PCA is **not** bit-identical across BLAS libraries: per-PC numerical
residuals reach the O(10¹) range in PCs 31–50. In plain terms, the
31st through 50th principal-component coordinates of a cell can
disagree by up to a factor of ten between two different BLAS
libraries on the very same data. So differences *do* exist; they
simply enter the pipeline upstream of the clustering decision.

The reason the clustering is still identical is that the standard
Seurat default is `dims = 1:30`, which uses only PCs 1–30 and
*discards* PCs 31–50 before any neighbour distance is computed. The
drift exists, but it lives outside the calculation that decides
cluster membership.

Why does the drift live in the high PCs and not the early ones? A
classical inequality from linear algebra — the **Davis–Kahan
inverse-gap bound** — says: if the numerical noise injected into a
matrix has size `‖E‖_op` (plain: roughly, "how big the perturbation
is"), then the wobble in the *i*-th principal component is at most
`‖E‖_op / gap_i`, where `gap_i` is the distance between the *i*-th
eigenvalue and its neighbours (plain: how cleanly that PC is
separated from the next one in the ranking).

In our data the gap shrinks dramatically as you move from PC 1 to
PC 50: early PCs are very distinct (large gap → tiny wobble), late
PCs are almost indistinguishable from each other (small gap → big
wobble). The product `drift × gap` is approximately constant across
PCs 1–40 at the level of double-precision arithmetic, exactly as the
inequality predicts. The drift therefore isn't avoided by accident:
it's a quantitative consequence of where the *information* lives in
the data.

**Intuition:** the early PCs encode broad biological structure (e.g.
T cells vs B cells) with wide margins. The late PCs encode tiny
variations almost indistinguishable from numerical noise. Cutting at
`dims = 30` removes exactly the part of the embedding where the
signal-to-noise ratio is too low to tolerate any environmental
perturbation.

## 8. Where the invariance ends (boundary)

If the protection comes from `dims = 30`, what happens when a user
picks a higher `dims`? A 6,000-reclustering sensitivity sweep varied
`dims` from `1:10` up to `1:50`:

- At `dims = 1:10`, `1:20`, `1:30`, and `1:40`: ARI = 1.0 in **4,800
  / 4,800** comparisons.
- At `dims = 1:50` under the exact KNN (RANN): the perfect-ARI
  fraction collapses to **740 / 1,200 (61.7 %)**.
- At `dims = 1:50` under the approximate KNN (Annoy), in a separate
  1,200-reclustering control run: **365 / 1,200 (30.4 %)** perfect —
  Annoy fails *more* sharply than RANN at the boundary, not less.

The Annoy run matters because it rules out the most plausible
counter-explanation: "maybe the break is a quirk of the approximate
KNN". If that were true, replacing Annoy with the exact RANN should
*remove* the failures. Instead the failures appear under both, and
RANN actually loses *fewer* pairs — meaning the break is a property
of the underlying eigenvalue-gap collapse described in §7, not of the
approximation. The `dims` parameter is therefore the **single gate**.
The elbow-plot range users typically pick (`1:15` to `1:25` for these
datasets, occasionally `1:30`) sits well inside the safe regime.

## 9. Generalisation checks

Three side experiments tested whether the safe regime survives outside
the four primary datasets:

- **Cross-platform (MacBook Pro, Apple M4 Pro; Accelerate BLAS,
  ARM Neon)**: the `pbmc10k` analysis was repeated on a completely
  different computer — different operating system (macOS), different
  CPU architecture (ARM rather than x86), different BLAS
  implementation (Apple's vecLib-derived Accelerate). The result
  matches each of the three Linux Docker references at ARI = 1.0.
  Whatever protects the pipeline on Linux protects it on Apple
  Silicon as well.
- **Cross-host (second Linux host, Intel Xeon W-2133, Skylake-W)**:
  the full grid was repeated on a second physical Linux machine
  inside the same OpenBLAS `SKYLAKEX` kernel-dispatch family as the
  primary host. The aggregated CSVs of every environmental,
  seed-control and dims-sensitivity analysis are byte-identical
  between the two hosts, and the 50-PC PCA matrix is MD5-identical
  on a canonical 28-run sample. This is a stronger statement than
  ARI-stable: within the same dispatch family and the same Docker
  image, the pipeline is bit-reproducible across physical CPUs, not
  just clustering-stable.
- **Tabula Muris Marrow** (Schaum 2018, two mouse bone-marrow
  channels, 14 annotated cell types): a more biologically complex
  substrate — more cell types, technical batch effects between
  channels, lower per-cell coverage. The eigenvalue-gap profile that
  protects `dims = 1:30` is preserved here too; the gaps in the
  elbow zone (PCs 1–30) are *wider* than on every primary dataset,
  so the safe-regime margin is, if anything, larger on this dataset.

## 10. Headline conclusion

Under the standard Seurat 5 configuration with `dims = 1:30`:

- **BLAS library, CPU instruction set, microarchitecture kernel,
  thread count, host vs Docker**: *performance* decisions, **not**
  reproducibility concerns. Pick whatever runs fastest on the
  available hardware.
- **Random seed**: the one operational reproducibility lever the user
  must control. Seurat 5 ignores R's global `set.seed()` for its own
  stochastic steps, so the seed must be set explicitly via the
  `seed.use` / `random.seed` arguments of `FindClusters` and
  `RunUMAP`.
- **`dims` parameter**: the single gate. Stay at `dims ≤ 1:40` and
  the invariance holds; cross to `dims = 1:50` and environmental
  drift starts to leak into cluster labels. The standard elbow-plot
  recommendation (`dims = 1:15` to `1:25`) provides inadvertent but
  effective protection against this single failure mode.

In short: **a Seurat 5 user who follows the standard recipe is
already reproducible by default — provided they remember to set the
seed explicitly.**

## Map to the manuscript

| Step | Paper section |
|------|---------------|
| 1, 2 | Introduction; M&M *Datasets*, *Single-cell pipeline* |
| 3    | M&M *Execution environments*, *Experimental design* |
| 4    | M&M *Random seeds and stochastic control* |
| 5    | M&M *Comparison metrics* |
| 6    | Results §1–4 |
| 7    | Results §*Mechanism*; Discussion *Mechanism: dims is the single gate* |
| 8    | Results §*Dimensionality sensitivity*, *Approximate vs exact KNN at the boundary* |
| 9    | Results §*Cross-platform*, *Eigenvalue-gap profile on a multi-population batched tissue* |
| 10   | Conclusions |
