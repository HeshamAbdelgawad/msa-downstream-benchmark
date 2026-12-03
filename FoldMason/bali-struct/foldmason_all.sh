#!/usr/bin/env bash
# Align each family's ESMFold structures with FoldMason.
#
#   ./foldmason_all.sh work/bali/structures work/bali/msa
#
# Produces, per family:  <out>/<FAMILY>_aa.fa   (amino-acid MSA  -> score this)
#                        <out>/<FAMILY>_3di.fa  (3Di MSA)
set -euo pipefail

STRUCT_ROOT=${1:?usage: foldmason_all.sh <structures_dir> <out_dir> [threads]}
OUT_DIR=${2:?usage: foldmason_all.sh <structures_dir> <out_dir> [threads]}
THREADS=${3:-8}

mkdir -p "$OUT_DIR"
TMP_ROOT=$(mktemp -d)
trap 'rm -rf "$TMP_ROOT"' EXIT

total=$(find "$STRUCT_ROOT" -mindepth 1 -maxdepth 1 -type d | wc -l)
i=0
for fam_dir in "$STRUCT_ROOT"/*/; do
  fam=$(basename "$fam_dir")
  i=$((i + 1))
  if [[ -s "$OUT_DIR/${fam}_aa.fa" ]]; then
    echo "[$i/$total] $fam — already done, skipping"
    continue
  fi
  n=$(find "$fam_dir" -name '*.pdb' | wc -l)
  echo "[$i/$total] $fam ($n structures)"

  # easy-msa takes the structures, an output PREFIX, and a scratch dir.
  # --report-mode 0 suppresses the HTML viewer (one per family is a lot of files).
  foldmason easy-msa "$fam_dir"/*.pdb "$OUT_DIR/$fam" "$TMP_ROOT/$fam" \
      --threads "$THREADS" --report-mode 0 > "$OUT_DIR/$fam.log" 2>&1 \
    || { echo "  FAILED — see $OUT_DIR/$fam.log"; continue; }

  rm -rf "${TMP_ROOT:?}/$fam"
done

echo "done: $(ls "$OUT_DIR"/*_aa.fa 2>/dev/null | wc -l) alignments in $OUT_DIR"
