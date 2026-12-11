#!/usr/bin/env python
# =============================================================================
# scanpy_run_md5.py — checksums of the scanpy runs, to compare two hosts
# =============================================================================
# For every run written by scanpy_blas_run.py (results/scanpy/*.npz) prints one
# line with the MD5 of the PCA embedding, of the ordered list of variable
# features and of each of the six label vectors, after a comment line with the
# CPU that numba targets by default on this host. Run on each host and compare
# the two files with scanpy_host_compare.py (same protocol as
# workflows/cross_host/ for the Seurat runs).
#
# Usage: python src/py/scanpy_run_md5.py > results/cross_host/scanpy_md5_<host>.txt
# =============================================================================
import glob, hashlib, os
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
CLUST = [f"{cut}_{search}" for cut in ("all", "cut30") for search in ("default", "approx", "exact")]

def md5(a):
    return hashlib.md5(a if isinstance(a, bytes) else a.tobytes()).hexdigest()

import llvmlite.binding as llvm
print(f"# numba native target of this host: {llvm.get_host_cpu_name()}")
print("run\tpca\thvg\t" + "\t".join(CLUST))
for f in sorted(glob.glob(os.path.join(ROOT, "results", "scanpy", "*.npz"))):
    z = np.load(f, allow_pickle=True)   # written by scanpy_blas_run.py
    pca = np.ascontiguousarray(z["pca"])
    hvg = "\n".join(map(str, z["hvg"])).encode()
    labs = ["\n".join(map(str, z[f"labels_{c}"])).encode() for c in CLUST]
    print("\t".join([os.path.basename(f)[:-4], md5(pca), md5(hvg)] + [md5(x) for x in labs]))
