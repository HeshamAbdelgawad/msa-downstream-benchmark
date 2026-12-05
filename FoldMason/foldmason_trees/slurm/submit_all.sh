#!/usr/bin/env bash
# Chain: prepare + score -> IQ-TREE array (BAliBASE, HOMSTRAD) -> evaluate + join.
#   DATASET=balibase ./submit_all.sh      (also homstrad, quantest2)
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$HERE/config.sh"
export FMT_SLURM_DIR=$HERE
SB=(--partition="$PARTITION" --account="$ACCOUNT" --qos="$QOS" -D "$LOGS" --export=ALL)
N=$(ls "$FM_MSA"/*_aa.fa 2>/dev/null | wc -l)
[[ $N -gt 0 ]] || { echo "no FoldMason alignments in $FM_MSA"; exit 1; }
need=("$INPUTS" "$REFS" "$OTHER_MSA")
[[ $TREES == 1 ]] && need+=("$REF_TREES/topologies" "$REF_TREES/ufboot" "$OTHER_TREE")
for f in "${need[@]}"; do [[ -e $f ]] || { echo "missing $f (see README.md)"; exit 1; }; done
echo "dataset $LABEL: $N FoldMason alignments; work $WORK"
j1=$(sbatch --parsable "${SB[@]}" "$HERE/01_prepare.sbatch")
dep=$j1
if [[ $TREES == 1 ]]; then
  # THROTTLE worker tasks (task t: families t, t+W, ...); one task per family would exceed the
  # QoS limit on submitted jobs. A rerun resumes unfinished trees from IQ-TREE's checkpoints.
  W=$(( THROTTLE < N ? THROTTLE : N ))
  j2=$(IQ_WORKERS=$W sbatch --parsable "${SB[@]}" --dependency=afterok:"$j1" --time="$TREE_TIME" \
        --cpus-per-task="$THREADS" --array=0-$((W - 1)) "$HERE/02_iqtree.sbatch")
  dep=$j2; echo "prepare $j1 -> IQ-TREE array $j2 ($W tasks for $N families)"
else
  echo "prepare $j1 (no trees for $LABEL)"
fi
j3=$(sbatch --parsable "${SB[@]}" --dependency=afterany:"$dep" "$HERE/03_evaluate.sbatch")
echo "evaluate $j3;  logs: $LOGS   results: $WORK/scores/"
