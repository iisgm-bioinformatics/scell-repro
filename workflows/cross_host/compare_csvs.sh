#!/usr/bin/env bash
# =============================================================================
# compare_csvs.sh — Byte-level diff of aggregated CSVs between two hosts
# =============================================================================
# Given the directory of a peer host's results/csv/ (mounted, scp'd, rsync'd
# or otherwise present locally as a path), compare each CSV against this
# host's own results/csv/ and report MATCH / DIFFER / ONLY_<host>.
#
# Usage:
#
#   bash workflows/cross_host/compare_csvs.sh <peer_csv_dir>
#
# Example:
#
#   # On host A, with host B's results/csv copied to /tmp:
#   scp -r hostB:/path/to/scell-repro/results/csv /tmp/hostB_csv
#   bash workflows/cross_host/compare_csvs.sh /tmp/hostB_csv \
#     > results/cross_host/csv_diff_report.txt
#
# Predicted outcome between two Skylake-X-family Linux hosts running the
# same Docker images: 100 % MATCH on every CSV both hosts produce.
# Asymmetric files (ONLY_local / ONLY_peer) usually reflect cleanup
# artefacts or phases not yet executed on the peer.
# =============================================================================
set -euo pipefail

if [ $# -lt 1 ]; then
  echo "Usage: $0 <peer_csv_dir>" >&2
  exit 2
fi

PEER_DIR="$1"
LOCAL_DIR="$(cd "$(dirname "$0")/../.." && pwd)/results/csv"

if [ ! -d "$PEER_DIR" ]; then
  echo "Peer directory not found: $PEER_DIR" >&2
  exit 2
fi
if [ ! -d "$LOCAL_DIR" ]; then
  echo "Local directory not found: $LOCAL_DIR" >&2
  exit 2
fi

echo "Local : $LOCAL_DIR"
echo "Peer  : $PEER_DIR"
echo ""
echo "Status     File"

# Iterate over the union of filenames in both dirs
{
  cd "$LOCAL_DIR" && ls *.csv 2>/dev/null
  cd "$PEER_DIR"  && ls *.csv 2>/dev/null
} | sort -u | while read -r f; do
  has_local=0; has_peer=0
  [ -f "$LOCAL_DIR/$f" ] && has_local=1
  [ -f "$PEER_DIR/$f"  ] && has_peer=1
  if [ $has_local -eq 1 ] && [ $has_peer -eq 1 ]; then
    lh=$(md5sum "$LOCAL_DIR/$f" | awk '{print $1}')
    ph=$(md5sum "$PEER_DIR/$f"  | awk '{print $1}')
    if [ "$lh" = "$ph" ]; then
      echo "MATCH      $f"
    else
      echo "DIFFER     $f  local=$lh peer=$ph"
    fi
  elif [ $has_local -eq 1 ]; then
    echo "ONLY_LOCAL $f"
  else
    echo "ONLY_PEER  $f"
  fi
done
