#!/usr/bin/env python
# =============================================================================
# scanpy_blas_compare.py — comparisons of the scanpy runs
# =============================================================================
# Reads the runs written by scanpy_blas_run.py (results/scanpy/*.npz) and
# compares, per dataset and seed, pairs of runs that differ in one setting:
#   BLAS          netlib-openblas, netlib-mkl, openblas-mkl  (numba native)
#   numba target  generic-native, haswell-native, generic-haswell (OpenBLAS)
# and, as the scale against which to read them, all pairs of seeds within one
# configuration (OpenBLAS, numba native).
#
# Per pair: variable features (same set, same order), PCA (identical; largest
# sign-aligned |difference| in PCs 1-30, 31-40 and 41-50) and the ARI of each
# of the six clusterings (all components or 30; default, approximate or exact
# neighbour search).
#
# Usage: python src/py/scanpy_blas_compare.py [large]   (in any of the py-* containers)
#   large: the two larger datasets instead of the four full-grid ones; the
#          outputs then carry the suffix _large (files of their own).
# Outputs (results/csv/):
#   scanpy_blas_runs.csv      one row per run: versions, library loaded, cells
#   scanpy_blas_pairs.csv     one row per pair of runs
#   scanpy_blas_summary.csv   per dataset, factor and pair, over seeds
#   scanpy_seed_summary.csv   per dataset and clustering, over seed pairs
# =============================================================================
import glob, itertools, json, os, re, sys
import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RUNS = os.path.join(ROOT, "results", "scanpy")
CSV = os.path.join(ROOT, "results", "csv")
LARGE = len(sys.argv) > 1 and sys.argv[1] == "large"
DATASETS = ["pbmc68k", "lung65k"] if LARGE else ["pbmc5k", "pbmc10k", "mouse_brain", "heart_e18"]
SUFFIX = "_large" if LARGE else ""
CLUST = [f"{cut}_{search}" for cut in ("all", "cut30") for search in ("default", "approx", "exact")]
PAIRS = [("BLAS", "netlib_native", "openblas_native"),
         ("BLAS", "netlib_native", "mkl_native"),
         ("BLAS", "openblas_native", "mkl_native"),
         ("numba target", "openblas_native", "openblas_generic"),
         ("numba target", "openblas_native", "openblas_haswell"),
         ("numba target", "openblas_generic", "openblas_haswell")]
SEED_CONFIG = "openblas_native"
pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_rows", 400)

runs = {}
for f in sorted(glob.glob(os.path.join(RUNS, "*.npz"))):
    m = re.match(r"(.+)__py_(.+)_s(\d+)\.npz$", os.path.basename(f))
    if m.group(1) in DATASETS:
        runs[(m.group(1), m.group(2), int(m.group(3)))] = f
configs = sorted({k[1] for k in runs})
seeds = sorted({k[2] for k in runs})
print("=" * 71)
print("SCANPY UNDER THREE BLAS LIBRARIES AND THREE NUMBA TARGETS")
print("=" * 71)
print(f"Runs found: {len(runs)}; configurations: {configs}; seeds: {len(seeds)}")
missing = [(d, c, s) for d in DATASETS for c in configs for s in seeds if (d, c, s) not in runs]
if missing:
    sys.exit(f"Runs missing: {len(missing)}, first {missing[:5]}")

def load(key):
    z = np.load(runs[key], allow_pickle=True)   # written by scanpy_blas_run.py
    return dict(pca=z["pca"], hvg=z["hvg"], meta=json.loads(str(z["meta"])),
                **{c: z[f"labels_{c}"] for c in CLUST})

# --- runs -------------------------------------------------------------------
cache = {k: load(k) for k in runs}
rows = []
for (d, c, s), r in cache.items():
    m = r["meta"]
    lib = "; ".join(f"{b['api']} {b['version'] or ''} {b['file']} ({b['threads']} thr)" for b in m["blas_loaded"])
    rows.append(dict(dataset=d, config=c, seed=s, n_cells=m["n_cells"], n_comps=m["n_comps"],
                     pca_dtype=m["pca_dtype"], scanpy=m["scanpy"], numpy=m["numpy"],
                     numba_cpu_name=m["numba_cpu_name"], leiden_flavor=m["leiden_flavor"],
                     libraries_loaded=lib, seconds=m["seconds"],
                     **{f"n_clusters_{c_}": len(set(r[c_])) for c_ in CLUST}))
run_df = pd.DataFrame(rows).sort_values(["dataset", "config", "seed"])
run_df.to_csv(os.path.join(CSV, f"scanpy_blas_runs{SUFFIX}.csv"), index=False)
print("\n--- Runs: one line per dataset and configuration ---")
print(run_df.groupby(["dataset", "config"], sort=False).agg(
    runs=("seed", "size"), n_cells=("n_cells", "first"), pca_dtype=("pca_dtype", "first"),
    scanpy=("scanpy", "first"), numpy=("numpy", "first"), leiden=("leiden_flavor", "first"),
    libraries=("libraries_loaded", "first"), median_s=("seconds", "median")).reset_index().to_string(index=False))
print("\nscanpy default neighbour search: exact below 4,096 cells (8,192 with the Euclidean metric), pynndescent above")

# --- pairs ------------------------------------------------------------------
def compare(a, b):
    sgn = np.sign((a["pca"] * b["pca"]).sum(0)); sgn[sgn == 0] = 1
    d = np.abs(a["pca"] - b["pca"] * sgn).max(0)
    out = dict(hvg_shared=len(set(a["hvg"]) & set(b["hvg"])),
               hvg_same_order=bool(np.array_equal(a["hvg"], b["hvg"])),
               pca_identical=bool(np.array_equal(a["pca"], b["pca"])),
               n_pc_flipped=int((sgn < 0).sum()),
               max_abs_pc1_30=float(d[:30].max()), max_abs_pc31_40=float(d[30:40].max()),
               max_abs_pc41_50=float(d[40:50].max()))
    for c in CLUST:
        out[f"ari_{c}"] = float(adjusted_rand_score(a[c], b[c]))
    return out

rows = []
for d in DATASETS:
    for factor, ref, test in PAIRS:
        for s in seeds:
            rows.append(dict(dataset=d, factor=factor, ref=ref, test=test, seed=s,
                             **compare(cache[(d, ref, s)], cache[(d, test, s)])))
pair_df = pd.DataFrame(rows)
pair_df.to_csv(os.path.join(CSV, f"scanpy_blas_pairs{SUFFIX}.csv"), index=False)

def summarise(g):
    out = dict(n=len(g), hvg_same_set=int((g.hvg_shared == 2000).sum()),
               hvg_same_order=int(g.hvg_same_order.sum()), pca_identical=int(g.pca_identical.sum()),
               max_abs_pc1_30=g.max_abs_pc1_30.max(), max_abs_pc31_40=g.max_abs_pc31_40.max(),
               max_abs_pc41_50=g.max_abs_pc41_50.max())
    for c in CLUST:
        out[f"ari1_{c}"] = int((g[f"ari_{c}"] == 1).sum())
        out[f"mean_ari_{c}"] = g[f"ari_{c}"].mean()
        out[f"min_ari_{c}"] = g[f"ari_{c}"].min()
    return pd.Series(out)

summ = pair_df.groupby(["dataset", "factor", "ref", "test"], sort=False).apply(summarise).reset_index()
summ.to_csv(os.path.join(CSV, f"scanpy_blas_summary{SUFFIX}.csv"), index=False)
base = ["dataset", "factor", "ref", "test", "n"]
print("\n--- Pairs: variable features and PCA (over seeds) ---")
print(summ[base + ["hvg_same_set", "hvg_same_order", "pca_identical", "max_abs_pc1_30",
                   "max_abs_pc31_40", "max_abs_pc41_50"]].to_string(index=False))
print("\n--- Pairs: comparisons with identical labels (ARI = 1), of n ---")
print(summ[base + [f"ari1_{c}" for c in CLUST]].to_string(index=False))
print("\n--- Pairs: minimum ARI ---")
print(summ[base + [f"min_ari_{c}" for c in CLUST]].round(3).to_string(index=False))
print("\n--- Pairs: mean ARI ---")
print(summ[base + [f"mean_ari_{c}" for c in CLUST]].round(3).to_string(index=False))

print("\n--- Pooled over datasets, per factor ---")
pool = pair_df.groupby("factor", sort=False).apply(summarise).reset_index()
print(pool[["factor", "n", "hvg_same_set", "hvg_same_order", "pca_identical", "max_abs_pc1_30",
            "max_abs_pc41_50"] + [f"ari1_{c}" for c in CLUST]].to_string(index=False))
print(pool[["factor"] + [f"min_ari_{c}" for c in CLUST]].round(3).to_string(index=False))

# --- seeds: the scale ---------------------------------------------------------
rows = []
for d in DATASETS:
    for c in CLUST:
        ari = [adjusted_rand_score(cache[(d, SEED_CONFIG, a)][c], cache[(d, SEED_CONFIG, b)][c])
               for a, b in itertools.combinations(seeds, 2)]
        rows.append(dict(dataset=d, config=SEED_CONFIG, clustering=c, n_pairs=len(ari),
                         ari1=int(sum(x == 1 for x in ari)), mean_ari=float(np.mean(ari)),
                         min_ari=float(np.min(ari)), max_ari=float(np.max(ari))))
seed_df = pd.DataFrame(rows)
seed_df.to_csv(os.path.join(CSV, f"scanpy_seed_summary{SUFFIX}.csv"), index=False)
print(f"\n--- Seed pairs within {SEED_CONFIG} (all pairs of the {len(seeds)} seeds) ---")
print(seed_df.round(3).to_string(index=False))
print(f"\nSaved scanpy_blas_{{runs,pairs,summary}}{SUFFIX}.csv and scanpy_seed_summary{SUFFIX}.csv in results/csv")
print("Done.")
