#!/usr/bin/bash
#SBATCH --job-name=fmt-iqtree
#SBATCH --output=%x.%A_%a.out
#SBATCH --error=%x.%A_%a.err
#SBATCH --cpus-per-task=4
#SBATCH --mem=8g
# Task t of IQ_WORKERS builds the trees of families t, t+W, ... (one per task if unset): IQ-TREE with the MAFFT arm's settings
#   iqtree3 -s <aln> -st AA -m LG+G4 -B 1000 -bnni -nt 4 -seed 12345 -pre <prefix>
# Families with fewer than 4 sequences are skipped (no non-trivial splits to compare).
# A rerun skips finished families and resumes unfinished ones from IQ-TREE's checkpoint.
set -euo pipefail
source "${FMT_SLURM_DIR:-$SLURM_SUBMIT_DIR}/config.sh"
activate_env "$TREE_ENV"
one_family () {   # one family; runs in a subshell with set -e, so its exit/trap stay local
  local FAM=$1
  N=$(grep -c '>' "$WORK/alignments/$FAM.fasta")
  [[ $N -ge 4 ]] || { echo "$FAM: $N sequences, skipped (fewer than 4)"; exit 0; }
  OUT=$WORK/trees; mkdir -p "$OUT"
  if [[ -s "$OUT/$FAM.treefile" && -s "$OUT/$FAM.ufboot" ]]; then echo "$FAM: done already"; exit 0; fi
  echo "$FAM on $(hostname): $N sequences"
  iqtree3 -s "$WORK/alignments/$FAM.fasta" $IQTREE_ARGS -nt "${SLURM_CPUS_PER_TASK:-$THREADS}" \
      -pre "$OUT/$FAM"
  iqtree3 --version | head -1
}

# --- worker loop: array task t handles families t, t+W, t+2W, ... of the list. Every array task
# counts toward the QoS limit on submitted jobs, so the array is a few workers, not one task per
# family. With IQ_WORKERS unset each task handles one family (the old one-task-per-family array).
LIST=$WORK/alignments/families.txt
NF=$(grep -c '' "$LIST")
TID=${SLURM_ARRAY_TASK_ID:-0}
W=${IQ_WORKERS:-$NF}
failed=0
for ((i=TID; i<NF; i+=W)); do
  FAM=$(sed -n "$((i + 1))p" "$LIST")
  [[ -n "$FAM" ]] || continue
  set +e; ( set -e; one_family "$FAM" ); rc=$?; set -e
  (( rc == 0 )) || { echo "FAILED: $FAM (exit $rc)"; failed=$((failed + 1)); }
done
(( failed == 0 )) || { echo "$failed families failed"; exit 1; }
