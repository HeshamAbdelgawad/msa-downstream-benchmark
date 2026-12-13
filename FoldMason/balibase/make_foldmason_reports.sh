#!/usr/bin/env bash
# Build FoldMason's interactive HTML report for each BAliBASE family, on macOS.
# Works with the stock macOS bash (3.2).
#
# Needs: foldmason on your PATH, and the input structures copied from the cluster into
#        ./structures/<FAMILY>/*.pdb   (next to this script; see STRUCT below)
# Usage: ./make_foldmason_reports.sh [FAMILY ...]   (no args = every family in families.tsv)
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
STRUCT="${STRUCT:-$HERE/structures}"   # override with STRUCT=/path ./make_foldmason_reports.sh
MSA="$HERE/msa"
OUT="$HERE/reports"
THREADS="${THREADS:-$(sysctl -n hw.ncpu)}"

command -v foldmason >/dev/null || { echo "foldmason not found on PATH"; exit 1; }
[ -d "$STRUCT" ] || { echo "No structures at $STRUCT (copy them from the cluster first)"; exit 1; }

TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
mkdir -p "$OUT"

if [ $# -gt 0 ]; then families="$*"; else families="$(cat "$HERE/families.tsv")"; fi

for fam in $families; do
  if [ -f "$OUT/$fam.html" ]; then echo "skip $fam (done)"; continue; fi
  if ! ls "$STRUCT/$fam/"*.pdb >/dev/null 2>&1; then echo "skip $fam (no structures)"; continue; fi
  echo "== $fam"
  mkdir -p "$TMP/$fam"
  # 1) rebuild the structure DB (the one from the cluster run was on /scratch0 and is gone)
  foldmason createdb "$STRUCT/$fam/"*.pdb "$TMP/$fam/db" --threads "$THREADS" -v 1
  # 2) HTML report: alignment + per-column LDDT + 3D viewer + guide tree
  foldmason msa2lddtreport "$TMP/$fam/db" "$MSA/${fam}_aa.fa" "$OUT/$fam.html" \
      --guide-tree "$MSA/$fam.nw" --threads "$THREADS" -v 1
  rm -rf "$TMP/$fam"
done
echo "Reports in $OUT"
