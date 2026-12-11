#!/usr/bin/env python
# =============================================================================
# scanpy_blas_run.py — the standard scanpy workflow under one BLAS library
# =============================================================================
# Supplementary experiment: the BLAS factor of the study repeated with scanpy
# under its standard parameters, to see where the arithmetic perturbation
# enters relative to the dimensional cut in another implementation.
#
# One run = one dataset, one seed, in the container of one BLAS library
# (scell-repro/py-netlib, py-openblas, py-mkl; the library is read from the
# environment variable SCELL_BLAS and recorded with what numpy loads).
#
# A second axis probes the case reported for scanpy on different CPUs, where
# the compiled neighbour search was the suspected source: numba compiles
# pynndescent for the CPU it runs on, and the target can be forced with the
# environment variable NUMBA_CPU_NAME (generic, haswell, ...). SCELL_NUMBA
# names the target in the output file ("native" when NUMBA_CPU_NAME is unset).
#
# Workflow (scanpy defaults unless stated): genes detected in fewer than 3
# cells removed (as in the Seurat pipeline), normalize_total(1e4), log1p,
# highly_variable_genes(n_top_genes = 2000), scale(max_value = 10), pca
# (50 components, ARPACK), neighbors, leiden. The seed is passed to pca,
# neighbors and leiden.
#
# From one PCA, six clusterings:
#   n_pcs   = all computed components (scanpy default)  |  30 of the 50
#   search  = default | approx | exact
# scanpy's default search is exact below 4,096 cells (below 8,192 with the
# Euclidean metric) and approximate (pynndescent) above, so "approx" requests
# pynndescent explicitly and exercises the compiled search on every dataset.
#
# Usage: python src/py/scanpy_blas_run.py <dataset> <seed>
# Output: results/scanpy/<dataset>__py_<blas>_<numba target>_s<seed>.npz  (PCA, labels,
#         variable features in selection order, versions)
# =============================================================================
import json, os, sys, time
import numpy as np
import scanpy as sc
import threadpoolctl

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DATA = {"pbmc5k": "pbmc5k_filtered.h5", "pbmc10k": "pbmc10k_filtered.h5",
        "mouse_brain": "mouse_brain_filtered.h5", "heart_e18": "heart_e18_filtered.h5"}
# larger datasets: a directory with the matrix in Matrix Market format
DATA_MTX = {"pbmc68k": "pbmc68k_filtered_mtx", "lung65k": "lung65k_filtered_mtx"}
N_PCS_CUT = 30
# One thread everywhere, as in the rest of the study (the containers set the
# BLAS and numba thread variables to 1; scanpy passes n_jobs to pynndescent).
sc.settings.n_jobs = 1

dataset, seed = sys.argv[1], int(sys.argv[2])
blas = os.environ["SCELL_BLAS"]
numba_target = os.environ.get("SCELL_NUMBA", "native")
if (numba_target == "native") != ("NUMBA_CPU_NAME" not in os.environ):
    sys.exit("SCELL_NUMBA and NUMBA_CPU_NAME disagree")
out_dir = os.path.join(ROOT, "results", "scanpy")
os.makedirs(out_dir, exist_ok=True)
out = os.path.join(out_dir, f"{dataset}__py_{blas}_{numba_target}_s{seed:03d}.npz")

t0 = time.time()
if dataset in DATA_MTX:
    ad = sc.read_10x_mtx(os.path.join(ROOT, "data", DATA_MTX[dataset]), var_names="gene_symbols",
                         cache=False)
else:
    ad = sc.read_10x_h5(os.path.join(ROOT, "data", DATA[dataset]))
ad.var_names_make_unique()
sc.pp.filter_genes(ad, min_cells=3)
sc.pp.normalize_total(ad, target_sum=1e4)
sc.pp.log1p(ad)
sc.pp.highly_variable_genes(ad, n_top_genes=2000)
hv = ad.var[ad.var["highly_variable"]]
# selection order: by normalised dispersion, as scanpy ranks them
hvg = hv.sort_values("dispersions_norm", ascending=False, kind="stable").index.to_numpy()
hvg_stat = hv.loc[hvg, "dispersions_norm"].to_numpy()
ad = ad[:, ad.var["highly_variable"]].copy()
sc.pp.scale(ad, max_value=10)
sc.pp.pca(ad, random_state=seed)
pca = np.asarray(ad.obsm["X_pca"])
info = threadpoolctl.threadpool_info()

labels = {}
for cut, n_pcs in (("all", None), ("cut30", N_PCS_CUT)):
    for search, transformer in (("default", None), ("approx", "pynndescent"),
                                ("exact", "sklearn")):
        sc.pp.neighbors(ad, n_pcs=n_pcs, transformer=transformer, random_state=seed)
        sc.tl.leiden(ad, random_state=seed)
        labels[f"labels_{cut}_{search}"] = ad.obs["leiden"].to_numpy().astype(str)

meta = dict(dataset=dataset, seed=seed, blas=blas, numba_target=numba_target,
            numba_cpu_name=os.environ.get("NUMBA_CPU_NAME", ""), n_cells=int(ad.n_obs),
            n_comps=int(pca.shape[1]), pca_dtype=str(pca.dtype),
            scanpy=sc.__version__, numpy=np.__version__,
            blas_loaded=[dict(api=d.get("internal_api"), version=d.get("version"),
                              file=os.path.basename(d.get("filepath", "")),
                              threads=d.get("num_threads")) for d in info],
            leiden_flavor=str(sc.settings.preset.leiden.flavor),
            seconds=round(time.time() - t0, 1))
np.savez_compressed(out, pca=pca, hvg=hvg, hvg_stat=hvg_stat, meta=json.dumps(meta), **labels)
print(json.dumps(meta))
print("Done.")
