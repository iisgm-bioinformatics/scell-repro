#!/usr/bin/env python
# =============================================================================
# scanpy_host_compare.py — the scanpy runs of two hosts, run by run
# =============================================================================
# Takes the two files written by scanpy_run_md5.py (one per host) and counts,
# per configuration and per dataset, the runs in which the PCA embedding, the
# ordered list of variable features and each of the six label vectors have the
# same MD5 on both hosts. With the two directories of runs as third and fourth
# argument, the runs whose PCA differs are opened and the largest sign-aligned
# |difference| is given (PCs 1-30 and 31-50), with the variable genes shared
# and the ARI of each partition. With SCELL_MAP=<configuration of file 2>:
# <configuration of file 1>, the runs of one configuration of the second file
# are compared with those of another configuration of the first (a BLAS library
# that exists on one platform only; or two libraries of one host, giving the
# same file twice).
#
# Usage:
#   python src/py/scanpy_host_compare.py results/cross_host/scanpy_md5_<host1>.txt \
#     results/cross_host/scanpy_md5_<host2>.txt [<runs dir host1> <runs dir host2>] \
#     > results/cross_host/scanpy_md5_comparison_<date>.txt
# =============================================================================
import collections, csv, os, sys

def read(path):
    with open(path) as fh:
        lines = fh.read().splitlines()
    notes = [l for l in lines if l.startswith("#")]
    rows = list(csv.DictReader([l for l in lines if not l.startswith("#")], delimiter="\t"))
    return notes, {r["run"]: r for r in rows}

fa, fb = sys.argv[1:3]
(na, a), (nb, b) = read(fa), read(fb)
MAP = os.environ.get("SCELL_MAP", "")
if MAP:   # <configuration of file 2>:<configuration of file 1>
    src, dst = MAP.split(":")
    b = {r.replace(f"__py_{src}_s", f"__py_{dst}_s"): v for r, v in b.items() if f"__py_{src}_s" in r}
    a = {r: v for r, v in a.items() if f"__py_{dst}_s" in r}
    print(f"Configuration {src} of file 2 compared with configuration {dst} of file 1")
cols = [c for c in next(iter(a.values())) if c != "run"]
both = sorted(set(a) & set(b))
print(f"File 1: {fa} ({len(a)} runs) {' '.join(na)}")
print(f"File 2: {fb} ({len(b)} runs) {' '.join(nb)}")
print(f"Runs in both: {len(both)} | only in file 1: {len(set(a) - set(b))} | only in file 2: {len(set(b) - set(a))}")

def split(run):
    dataset, rest = run.split("__py_")
    return dataset, rest.rsplit("_s", 1)[0]

def table(title, pos):
    n, ok = collections.Counter(), collections.defaultdict(collections.Counter)
    for r in both:
        k = split(r)[pos]
        n[k] += 1
        for c in cols:
            ok[k][c] += a[r][c] == b[r][c]
    print(f"\n{title:<18}{'runs':>6}" + "".join(f"{c:>15}" for c in cols))
    for k in sorted(n):
        print(f"{k:<18}{n[k]:>6}" + "".join(f"{ok[k][c]:>15}" for c in cols))
    print(f"{'all':<18}{len(both):>6}" + "".join(f"{sum(ok[k][c] for k in n):>15}" for c in cols))

print("\nRuns with the same MD5 on both hosts")
table("configuration", 1)
table("dataset", 0)
diff = [r for r in both if any(a[r][c] != b[r][c] for c in cols)]
print(f"\nRuns with a differing hash: {len(diff)}")
for what, n in sorted(collections.Counter(
        (split(r)[1], ",".join(c for c in cols if a[r][c] != b[r][c])) for r in diff).items()):
    print(f"  {what[0]}: {what[1]} ({n} runs)")

if len(sys.argv) >= 5 and diff:
    import numpy as np
    from sklearn.metrics import adjusted_rand_score
    da, db = sys.argv[3:5]
    labs = [c for c in cols if c not in ("pca", "hvg")]
    out = collections.defaultdict(list)
    for r in diff:
        za = np.load(os.path.join(da, r + ".npz"), allow_pickle=True)   # written by scanpy_blas_run.py
        zb = np.load(os.path.join(db, b[r]["run"] + ".npz"), allow_pickle=True)
        pa, pb = za["pca"], zb["pca"]
        sgn = np.sign((pa * pb).sum(0)); sgn[sgn == 0] = 1
        d = np.abs(pa - pb * sgn).max(0)
        out[split(r)].append([d[:30].max(), d[30:].max(), (sgn < 0).sum(),
                              len(set(za["hvg"]) & set(zb["hvg"])), np.array_equal(za["hvg"], zb["hvg"])]
                             + [adjusted_rand_score(za[f"labels_{c}"], zb[f"labels_{c}"]) for c in labs])
    print(f"\nRuns with a differing hash, opened: PCA (largest sign-aligned |difference|, dtype {pa.dtype}) and variable genes")
    print(f"{'dataset':<14}{'configuration':<18}{'runs':>6}{'max PC1-30':>14}{'max PC31-50':>14}{'PCs flipped':>13}{'min shared genes':>18}{'same gene order':>17}")
    for k, v in sorted(out.items()):
        v = np.array(v, dtype=float)
        print(f"{k[0]:<14}{k[1]:<18}{len(v):>6}{v[:, 0].max():>14.2e}{v[:, 1].max():>14.2e}{int(v[:, 2].max()):>13}{int(v[:, 3].min()):>18}{int(v[:, 4].sum()):>17}")
    for title, f in (("runs with ARI = 1", lambda x: f"{int((x == 1).sum())}"),
                     ("mean ARI", lambda x: f"{x.mean():.3f}"), ("minimum ARI", lambda x: f"{x.min():.3f}")):
        print(f"\nSame runs, labels of the two hosts: {title}")
        print(f"{'dataset':<14}{'configuration':<18}{'runs':>6}" + "".join(f"{c:>15}" for c in labs))
        for k, v in sorted(out.items()):
            v = np.array(v, dtype=float)[:, 5:]
            print(f"{k[0]:<14}{k[1]:<18}{len(v):>6}" + "".join(f"{f(v[:, j]):>15}" for j in range(len(labs))))
