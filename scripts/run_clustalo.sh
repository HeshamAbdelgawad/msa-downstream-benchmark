#!/usr/bin/env bash
# Run Clustal Omega (default parameters) on every case of a dataset.
#   usage: scripts/run_clustalo.sh <dataset> [parallel_jobs] [threads_per_job]
# Output: results/alignments/clustalo/<dataset>/<case>.fa, plus timing in results/alignments/clustalo/<dataset>.time.tsv
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
ENV_BIN="${ENV_BIN:-$HOME/miniconda3/envs/msa702/bin}"
DS="$1"; JOBS="${2:-4}"; THREADS="${3:-4}"
IN="$ROOT/data/benchmarks/$DS/input"
OUT="$ROOT/results/alignments/clustalo/$DS"
mkdir -p "$OUT"
"$ENV_BIN/clustalo" --version > "$ROOT/results/alignments/clustalo/VERSION"

run_one() {
  f="$1"; case_id="$(basename "$f" .fa)"
  [ -s "$OUT/$case_id.fa" ] && return 0
  t0=$(date +%s.%N)
  "$ENV_BIN/clustalo" -i "$f" -o "$OUT/$case_id.fa.tmp" --outfmt=fa --threads="$THREADS" --force \
    && mv "$OUT/$case_id.fa.tmp" "$OUT/$case_id.fa"
  t1=$(date +%s.%N)
  printf "%s\t%.3f\n" "$case_id" "$(echo "$t1 - $t0" | bc)" >> "$OUT.time.tsv"
}
export -f run_one; export ENV_BIN OUT THREADS
ls "$IN"/*.fa | xargs -P "$JOBS" -I{} bash -c 'run_one "$@"' _ {}
echo "$DS: $(ls "$OUT"/*.fa | wc -l) / $(ls "$IN"/*.fa | wc -l) alignments"
