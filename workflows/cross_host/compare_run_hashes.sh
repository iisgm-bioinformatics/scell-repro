#!/usr/bin/env bash
# =============================================================================
# compare_run_hashes.sh — compare the per-run hashes of two hosts
# =============================================================================
# Takes two files written by `pca_hash.R all` (one per host) and reports, for
# the runs present in both, in how many the PCA embedding, the cluster labels,
# the variable features and the UMAP embedding have the same MD5. Runs present
# in one file only are counted and listed, not compared. Counts are given by
# dataset and by configuration (multi-threaded configurations are the ones in
# which a run need not be bit-identical to its repetition).
#
# Usage:
#   bash workflows/cross_host/compare_run_hashes.sh \
#     results/cross_host/run_md5_<host1>.txt results/cross_host/run_md5_<host2>.txt
#
# Exit status: 0 if every shared run agrees in the four hashes, 1 otherwise.
# =============================================================================
set -euo pipefail
A="$1"; B="$2"
T="$(mktemp -d)"; trap 'rm -rf "$T"' EXIT
# keep the lines of runs (an R start-up warning may precede them)
grep ' pca=' "$A" | sort -k1,1 > "$T/a"; grep ' pca=' "$B" | sort -k1,1 > "$T/b"
join -j1 "$T/a" "$T/b" > "$T/both"
join -j1 -v1 "$T/a" "$T/b" | cut -d' ' -f1 > "$T/only_a"
join -j1 -v2 "$T/a" "$T/b" | cut -d' ' -f1 > "$T/only_b"

echo "File 1: $A ($(wc -l < "$T/a") runs)"
echo "File 2: $B ($(wc -l < "$T/b") runs)"
echo "Runs in both: $(wc -l < "$T/both") | only in file 1: $(wc -l < "$T/only_a") | only in file 2: $(wc -l < "$T/only_b")"
echo
# joined line: id pca labels hvg umap dim pca labels hvg umap dim
awk '
  { ds = $1; sub(/__.*/, "", ds); if (!(ds in n)) order[++nd] = ds; n[ds]++; N++
    cf = $1; sub(/^.*__/, "", cf); sub(/_s[0-9]+_v[0-9]+$/, "", cf)
    if (!(cf in m)) corder[++nc] = cf; m[cf]++
    split("PCA labels features UMAP", name, " ")
    for (k = 1; k <= 4; k++) if ($(k + 1) == $(k + 6)) { ok[ds, k]++; okc[cf, k]++; OK[k]++ } else bad[$1] = bad[$1] " " name[k]
  }
  END {
    printf "%-14s %6s %8s %8s %9s %8s\n", "dataset", "runs", "PCA", "labels", "features", "UMAP"
    for (i = 1; i <= nd; i++) { ds = order[i]; printf "%-14s %6d %8d %8d %9d %8d\n", ds, n[ds], ok[ds,1], ok[ds,2], ok[ds,3], ok[ds,4] }
    printf "%-14s %6d %8d %8d %9d %8d\n", "all", N, OK[1], OK[2], OK[3], OK[4]
    printf "\n%-28s %6s %8s %8s %9s %8s\n", "configuration", "runs", "PCA", "labels", "features", "UMAP"
    for (i = 1; i <= nc; i++) { cf = corder[i]; printf "%-28s %6d %8d %8d %9d %8d\n", cf, m[cf], okc[cf,1], okc[cf,2], okc[cf,3], okc[cf,4] }
    nb = 0; for (r in bad) nb++
    printf "\nRuns with a differing hash: %d\n", nb
    for (r in bad) print "  " r ":" bad[r]
    exit (nb > 0)
  }' "$T/both" && rc=0 || rc=1
for f in only_a only_b; do
  if [ -s "$T/$f" ]; then
    echo; echo "Only in file $( [ $f = only_a ] && echo 1 || echo 2), by dataset and arm (number of runs):"
    sed -E 's/_s[0-9]+_v[0-9]+$//' "$T/$f" | sort | uniq -c
  fi
done
exit $rc
