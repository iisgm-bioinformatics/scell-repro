# HOWTO: Cross-host replication check

Verifies that the full Seurat 5 pipeline produces bit-identical output on
two different physical Linux hosts that share the same OpenBLAS coretype
dispatch (e.g., two Skylake-X-family CPUs) and the same pinned Docker
images.

Two layers are checked:

1. **Aggregated CSV layer** — every `results/csv/*.csv` produced by the
   Phase 3 / Phase 4 analyses is byte-compared between hosts. These
   CSVs contain non-trivial floating-point values (PCA Frobenius
   distances, eigenvalues, sign-aligned `max |Δ|`, sensitivity-sweep
   ARIs) that are deterministic functions of the underlying PCA
   embeddings.

2. **PCA-matrix layer** — for a canonical 28-run subset (seed 1; the
   4 datasets × 3 BLAS + 4 coretypes that exercise every PCA-perturbing
   factor), the 50-PC embedding matrix itself is hashed and compared.

If both layers match, the pipeline is bit-reproducible between the two
hosts at the level of the PCA matrices the rest of the pipeline
consumes.

---

## Protocol

The check is intrinsically two-host: it produces one hash file per host
and diffs them. Run each side separately, then diff on whichever host
will hold the final report.

### Step 1 (on each host independently)

Run the full grid via `workflows/run_all.sh`. The CSVs land in
`results/csv/` and the per-run RDS in `results/runs/`.

### Step 2 (on each host independently) — hash the PCA matrices

```bash
mkdir -p results/cross_host
HOST=$(hostname -s)
docker run --rm \
  -v $(pwd)/results:/workspace/results:ro \
  -v $(pwd)/workflows/cross_host/pca_hash.R:/tmp/pca_hash.R:ro \
  -w /workspace \
  scell-repro/r-openblas \
  Rscript /tmp/pca_hash.R 2>/dev/null \
  > results/cross_host/pca_md5_${HOST}.txt
```

The output file looks like:

```
pbmc5k__docker_netlib_t1_s001_v540 9ad3c0d1...c43c9c dim=5697x50
...
```

### Step 3 (on whichever host holds the comparison) — copy the peer's outputs

```bash
scp peer_host:/path/to/scell-repro/results/cross_host/pca_md5_*.txt \
    results/cross_host/

scp -r peer_host:/path/to/scell-repro/results/csv \
    /tmp/peer_csv
```

### Step 4 — diff the PCA-matrix hashes

```bash
diff results/cross_host/pca_md5_<host1>.txt \
     results/cross_host/pca_md5_<host2>.txt
```

A return code of 0 means every one of the 28 sampled runs has a
byte-identical 50-PC embedding between the two hosts. Any divergence
prints the affected run_id and points at the upstream perturbation
(microcode, kernel scheduler, glibc minor, container image drift).

### Step 5 — diff the aggregated CSV layer

Write the report with a date- and host-tagged filename so multiple
checks can coexist in `results/cross_host/`:

```bash
DATE=$(date +%Y-%m-%d)
PEER=peer_host_shortname
bash workflows/cross_host/compare_csvs.sh /tmp/peer_csv \
  > results/cross_host/${DATE}_$(hostname -s)_vs_${PEER}_csv_diff.txt
```

The report classifies each CSV as `MATCH`, `DIFFER`, `ONLY_LOCAL`, or
`ONLY_PEER`. A clean replication shows `MATCH` for every CSV produced
by both hosts; `ONLY_*` lines flag cleanup leftovers or phases the peer
hasn't completed yet.

### Step 6 (optional) — write a dated summary

A short Markdown summary of the run goes alongside the data files
under the same `YYYY-MM-DD_<hostA>_vs_<hostB>.md` naming convention,
so a future reader knows exactly which two hosts on which date the
artefacts belong to.

---

## What the canonical 28-run subset covers

The subset is hard-coded in `pca_hash.R`:

| Factor (seed = 1) | Levels | Runs |
|-------------------|--------|------|
| BLAS              | netlib, openblas, mkl                  | 4 × 3 = 12 |
| Coretype          | prescott, nehalem, haswell, zen        | 4 × 4 = 16 |
|                   |                                         | **Total 28** |

This is the minimal set that exercises every BLAS algorithm and every
hand-tuned GEMM kernel OpenBLAS would dispatch on the host CPU. ISA is
not separately sampled because it is dispatched inside MKL and the MKL
run at seed = 1 already covers it.

Extending the protocol to ISA, threading, host-vs-Docker, or additional
seeds is a one-line change in `pca_hash.R` (add the relevant key lists
or seeds to the `ids` constructor).
