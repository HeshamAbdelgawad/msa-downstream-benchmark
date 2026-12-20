#!/usr/bin/env bash
# Step 3: align each family's experimental structures with FoldMason (run inside Linux or WSL).
# Writes ../data/homstrad/foldmason_experimental/<family>_aa.fa. Finished families are skipped.
# Needs foldmason on the PATH, or its location in the variable FOLDMASON.
# The alignments of ESMFold structures (foldmason_esmfold) were supplied by collaborators, not made here.
set -euo pipefail

DATA=$(cd "$(dirname "${BASH_SOURCE[0]}")/../data/homstrad" && pwd)
export IN=$DATA/structures_experimental OUT=$DATA/foldmason_experimental FOLDMASON=${FOLDMASON:-foldmason}

align_family() {
  local family=$1 tmp
  [[ -s "$OUT/${family}_aa.fa" ]] && return 0
  (( $(ls "$IN/$family"/*.pdb | wc -l) >= 2 )) || { echo "SKIPPED $family: fewer than 2 structures"; return 0; }
  tmp=$(mktemp -d)
  if "$FOLDMASON" easy-msa "$IN/$family"/*.pdb "$tmp/msa" "$tmp/work" --threads 4 --report-mode 0 \
       > "$tmp/log.txt" 2>&1; then
    cp "$tmp/msa_aa.fa" "$OUT/${family}_aa.fa"
  else
    echo "FAILED $family"; cat "$tmp/log.txt"
  fi
  rm -rf "$tmp"
}
export -f align_family

mkdir -p "$OUT"
ls "$IN" | xargs -P 4 -I{} bash -c 'align_family "$@"' _ {}
echo "$(ls "$OUT"/*_aa.fa | wc -l) families aligned in $OUT"
