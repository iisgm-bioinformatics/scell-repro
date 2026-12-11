# HOWTO: Cross-host replication check

Verifies that the full Seurat 5 pipeline produces bit-identical output on
two different physical Linux hosts that share the same OpenBLAS coretype
dispatch (e.g., two Skylake-X-family CPUs) and the same pinned Docker
images.

Two layers are checked:

1. **Per-run MD5 layer** — for every run stored on both hosts, four MD5
   checksums are compared: the 50-PC embedding, the cluster labels, the
   variable-feature list (in its order) and the UMAP coordinates.

2. **Analysis-table layer** — every `results/csv/*.csv` produced by the
   analyses is byte-compared between hosts. These CSVs contain
   non-trivial floating-point values (PCA Frobenius distances,
   eigenvalues, sign-aligned `max |Δ|`, sensitivity-sweep ARIs) that are
   deterministic functions of the underlying PCA embeddings. Tables of
   run times are not compared.

If both layers match, the pipeline is bit-reproducible between the two
hosts at the level of the stored runs and of the tables derived from
them.

An earlier, smaller check hashed only the PCA of 28 seed-1 runs; it is
described at the end of this document.

---

## Protocol

The check is intrinsically two-host: it produces one hash file per host
and compares them. Run each side separately, then compare on whichever
host will hold the final report.

### Step 1 (on each host independently)

Run the grid via `workflows/run_all.sh`. The CSVs land in
`results/csv/` and the per-run RDS in `results/runs/`. The two hosts need
not hold the same set of runs: runs present on one host only are counted
and listed, not compared.

### Step 2 (on each host independently) — hash every stored run

```bash
mkdir -p results/cross_host
HOST=$(hostname -s)
docker run --rm -e SCELL_CORES=4 \
  -v $(pwd)/results:/workspace/results:ro \
  -v $(pwd)/workflows/cross_host/pca_hash.R:/tmp/pca_hash.R:ro \
  -w /workspace \
  scell-repro/r-openblas \
  Rscript /tmp/pca_hash.R all 2>/dev/null \
  > results/cross_host/run_md5_${HOST}.txt
```

`pca_hash.R all` hashes every run found in `results/runs/` (all factors,
seeds and datasets; runs of other platforms, named `*__macos_*`, are left
out). Runs are read `SCELL_CORES` at a time (a run of the larger datasets
takes about 6 GB).

The output file has one line per run:

```
<run_id> pca=<md5> labels=<md5> hvg=<md5> umap=<md5> dim=<n_cells>x<n_pcs>
```

### Step 3 (on whichever host holds the comparison) — copy the peer's outputs

```bash
scp peer_host:/path/to/scell-repro/results/cross_host/run_md5_*.txt \
    results/cross_host/

scp -r peer_host:/path/to/scell-repro/results/csv \
    /tmp/peer_csv
```

### Step 4 — compare the per-run hashes

```bash
DATE=$(date +%Y-%m-%d)
bash workflows/cross_host/compare_run_hashes.sh \
  results/cross_host/run_md5_<host1>.txt results/cross_host/run_md5_<host2>.txt \
  > results/cross_host/run_md5_comparison_${DATE}.txt
```

The report gives the number of runs present on both hosts and, in two
tables, in how many of them each of the four hashes agrees: one table per
dataset and one per configuration (e.g. `docker_mkl_t1`,
`docker_openblas_t4`, `host_netlib_t1`). The table per configuration shows
whether the multi-threaded configurations, in which a run need not be
bit-identical to its repetition, agree as the single-threaded ones do. The
report then lists the runs with a differing hash and counts, by dataset
and arm, the runs that only one host has. The exit status is 0 when every
shared run agrees in the four hashes. Any divergence prints the affected
run_id and points at the upstream perturbation (microcode, kernel
scheduler, glibc minor, container image drift).

### Step 5 — compare the analysis tables

```bash
DATE=$(date +%Y-%m-%d)
bash workflows/cross_host/compare_csvs.sh /tmp/peer_csv \
  > results/cross_host/csv_diff_report_${DATE}.txt
```

The report classifies each CSV as `MATCH`, `DIFFER`, `ONLY_LOCAL`,
`ONLY_PEER` or `TIMING` (tables of run times, which depend on the machine
and its load and are not compared). A clean replication shows `MATCH` for
every CSV produced by both hosts from the same set of runs. When one host
holds fewer runs, a table that takes rows from the missing runs is
reported as `DIFFER`; check that it has fewer rows on that host and that
every row present there is identical to the same row on the other host.
`ONLY_*` lines flag tables derived only from runs or checks made on one
host, cleanup leftovers, or phases the peer hasn't completed yet.

### Step 6 (optional) — write a dated summary

A short Markdown summary of the run can go alongside the data files in
`results/cross_host/`, so a future reader knows exactly which two hosts
on which date the artefacts belong to.

---

## Result of the check of 2026-11-29

The checksum list of the first host was written again on 2026-12-09, after
the runs with the thread count left to the library were added, and compared
again: the 2,880 earlier lines are unchanged and the 2,100 shared runs agree
as before.

- **Per-run MD5**: 2,100 runs were made on both hosts (the 1,680 runs of
  the full grid, the 240 multi-threaded MKL runs of the four full-grid
  datasets and the 90 BLAS-factor runs of each of the two larger
  datasets). The four checksums are identical in 2,100/2,100. 1,140 runs
  exist on the first host only (780 other runs of the two larger
  datasets and 360 runs of the six datasets with the thread count left
  to the library).
- **Analysis tables**: 85 byte-identical; 6 that include runs of the larger
  datasets which the second host does not hold or holds in part. Five of the
  six (`hvg_tie_subsamples.csv`, `hvg_tie_subsamples_by_size.csv`,
  `hvg_tie_subsamples_summary.csv`, `large_dataset_fixed_hvg.csv`,
  `umap_pairs_summary.csv`) hold a subset of the rows, each identical to the
  same row on the first host; `large_dataset_summary.csv` is a summary in
  which two rows cover fewer seeds. Run-time tables are not compared.

---

## Earlier check: PCA of a canonical 28-run subset

The first version of the protocol (2026-05) hashed only the 50-PC embedding of 28 runs at
seed 1. It is still available: without argument, `pca_hash.R` hashes the
subset below instead of every stored run.

```bash
HOST=$(hostname -s)
docker run --rm \
  -v $(pwd)/results:/workspace/results:ro \
  -v $(pwd)/workflows/cross_host/pca_hash.R:/tmp/pca_hash.R:ro \
  -w /workspace \
  scell-repro/r-openblas \
  Rscript /tmp/pca_hash.R 2>/dev/null \
  > results/cross_host/pca_md5_${HOST}.txt

diff results/cross_host/pca_md5_<host1>.txt \
     results/cross_host/pca_md5_<host2>.txt
```

The output file looks like:

```
pbmc5k__docker_netlib_t1_s001_v540 9ad3c0d1...c43c9c dim=5697x50
...
```

A return code of 0 from `diff` means every one of the 28 sampled runs has
a byte-identical 50-PC embedding between the two hosts.

The subset is hard-coded in `pca_hash.R`:

| Factor (seed = 1) | Levels | Runs |
|-------------------|--------|------|
| BLAS              | netlib, openblas, mkl                  | 4 × 3 = 12 |
| Coretype          | prescott, nehalem, haswell, zen        | 4 × 4 = 16 |
|                   |                                         | **Total 28** |

It covers every BLAS library and every forced OpenBLAS kernel of the
grid at one seed. It does not cover the ISA, threading and host
configurations, the other seeds, the cluster labels, the variable
features or the UMAP coordinates; the per-run protocol above does.

## The scanpy experiment

The runs of `workflows/run_scanpy_blas.sh` are compared in the same way,
with two scripts that run in any of the `scell-repro/py-*` images. On each
host:

```
python src/py/scanpy_run_md5.py > results/cross_host/scanpy_md5_<host>.txt
```

and, with both files on one host:

```
python src/py/scanpy_host_compare.py results/cross_host/scanpy_md5_<host1>.txt \
  results/cross_host/scanpy_md5_<host2>.txt [<runs dir host1> <runs dir host2>] \
  > results/cross_host/scanpy_md5_comparison_<date>.txt
```

The optional directories hold the runs (`results/scanpy/`) of the two
hosts; with them, the runs whose PCA checksum differs are opened and the
size of the difference is reported.

On macOS the runs are made without containers by
`workflows/cross_platform/run_macos_scanpy.sh`, which also writes
`results/cross_host/scanpy_md5_macos.txt`; the comparison with a Linux
host is the same command.
