#!/usr/bin/env bash
# Chain the whole pipeline with SLURM dependencies, so you can submit once and
# walk away. Each stage starts only if the previous one succeeded.
#
#   ./submit_all.sh                         # scavenger defaults from config.sh
#   PARTITION=tron ACCOUNT=nexus QOS=default FOLD_THROTTLE=4 ./submit_all.sh
#   GPU_TYPE=rtxa6000 CHUNK_SIZE=128 ./submit_all.sh
#   ./submit_all.sh plan                    # stage 1 only (work list + weights)
#   ./submit_all.sh test                    # one fold shard, after `plan` has finished
#   DATASET=homstrad ./submit_all.sh        # HOMSTRAD (stages 1-4; score with foldmason_trees)
#   DATASET=quantest2 ./submit_all.sh       # QuanTest2: plan, then QT2_WORKERS GPU tasks fold + align
#   DATASET=quantest2 QT2_MAX_FAMS=1 ./submit_all.sh   # QuanTest2 test: one family per GPU task
#   (QuanTest2 folds the first QT2_MAX_SEQS=250 sequences per case; QT2_MAX_SEQS=0 for all 1,000)
#   DATASET=homstrad ./submit_all.sh foldmason [JOBID] # stage 4 alone (after JOBID, if given)
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$HERE/config.sh"
export BALI_SLURM_DIR=$HERE      # the job scripts read config.sh from here (see 01..05)

SB=(--partition="$PARTITION" --account="$ACCOUNT")
[[ -n "${QOS:-}" ]] && SB+=(--qos="$QOS")

echo "dataset=$DATASET partition=$PARTITION account=$ACCOUNT qos=${QOS:-<none>} gpu=$GPU_TYPE"
echo "inputs=$INPUTS"
echo "work=$WORK"
echo
# QuanTest2 subset: the first QT2_MAX_SEQS sequences of each case (references always kept)
if [[ $DATASET == quantest2 ]] && (( QT2_MAX_SEQS > 0 )); then
  python3 "$SCRIPTS/subsample_fasta.py" --inputs "$QT2_INPUTS" --refs "$QT2_REFS" --ref_suffix .fa \
      --n "$QT2_MAX_SEQS" --out "$INPUTS" || { echo "subsampling QuanTest2 failed" >&2; exit 1; }
  echo
fi
[[ -d "$INPUTS" ]] || { echo "no input folder $INPUTS" >&2; exit 1; }
NFAM=$(ls "$INPUTS" | grep -cE '\.(fasta|fa)$')
# Array tasks each count toward the QoS limit on submitted jobs, so FoldMason and QuanTest2 run as a
# few workers (task t takes families t, t+W, ...), never one task per family.
FMW=$(( FM_WORKERS < NFAM ? FM_WORKERS : NFAM ))
submit_foldmason () {   # stage 4; $1: job to wait for (optional)
  local dep=()
  [[ -n ${1:-} ]] && dep=(--dependency=afterok:"$1")
  FM_WORKERS=$FMW sbatch --parsable "${SB[@]}" -D "$LOGS" "${dep[@]}" --cpus-per-task="$FM_CPUS" \
      --time="$FM_TIME" --array=0-$((FMW - 1)) --export=ALL "$HERE/04_foldmason.sbatch"
}

case "${1:-all}" in
  plan)
    j1=$(sbatch --parsable "${SB[@]}" -D "$LOGS" "$HERE/01_plan_prefetch.sbatch")
    echo "plan            : $j1   (stage 1 only)"
    exit 0 ;;
  test)
    [[ -s "$WORK/todo.tsv" ]] || { echo "run '$0 plan' first (no $WORK/todo.tsv)" >&2; exit 1; }
    jt=$(sbatch --parsable "${SB[@]}" -D "$LOGS" --gres=gpu:"$GPU_TYPE":1 --time=01:00:00 \
          --cpus-per-task="$FOLD_CPUS" --array=0-0 --export=ALL,NSHARDS="$FOLD_SHARDS" \
          "$HERE/02_fold.sbatch")
    echo "fold test       : $jt   (shard 0 of $FOLD_SHARDS, 1 h)"
    exit 0 ;;
  foldmason)
    j4=$(submit_foldmason "${2:-}")
    echo "foldmason       : $j4   ($FMW tasks of $FM_CPUS CPUs${2:+, after job $2})"
    exit 0 ;;
  all) ;;
  *) echo "usage: $0 [all|plan|test|foldmason [JOBID]]" >&2; exit 1 ;;
esac

# FoldMason is needed by every dataset (stage 4, or the QuanTest2 workers): check it before submitting
if ! ( activate_env "$FOLDMASON_ENV" && command -v foldmason >/dev/null ); then
  echo "foldmason not on PATH (FOLDMASON_ENV='${FOLDMASON_ENV:-}', ~/foldmason/bin, or your PATH): nothing submitted" >&2; exit 1
fi

# --- 1. plan + prefetch weights (CPU) ----------------------------------------
j1=$(sbatch --parsable "${SB[@]}" -D "$LOGS" "$HERE/01_plan_prefetch.sbatch")
echo "plan            : $j1"

if [[ $DATASET == quantest2 ]]; then
  # fold + align one family per GPU task; nothing else to chain
  W=$(( QT2_WORKERS < NFAM ? QT2_WORKERS : NFAM ))
  export QT2_WORKERS=$W QT2_MAX_FAMS=${QT2_MAX_FAMS:-0}
  # the workers resubmit themselves with these same options
  export QT2_SBATCH="${SB[*]} -D $LOGS --gres=gpu:$GPU_TYPE:1 --cpus-per-task=${FM_CPUS:-4} --time=$QT2_TIME"
  read -ra QOPTS <<< "$QT2_SBATCH"
  jq=$(sbatch --parsable "${QOPTS[@]}" --dependency=afterok:"$j1" \
        --array=0-$((W - 1))%"$QT2_THROTTLE" --export=ALL "$HERE/02q_fold_align.sbatch")
  echo "fold + align    : $jq   ($W GPU tasks; task t takes families t, t+$W, ...)"
  if (( QT2_MAX_FAMS > 0 )); then echo "                  test: at most $QT2_MAX_FAMS families per task"; fi
  echo; echo "watch:   squeue -u $USER"; echo "logs:    $LOGS"; echo "results: $WORK/msa/"
  exit 0
fi

# --- 2. fold (GPU array) ------------------------------------------------------
# The array range must be known at submit time, so the shard count is fixed here
# rather than read from todo.tsv (which stage 1 has not written yet).
last=$(( FOLD_SHARDS - 1 ))
j2=$(sbatch --parsable "${SB[@]}" -D "$LOGS" \
      --dependency=afterok:"$j1" \
      --gres=gpu:"$GPU_TYPE":1 \
      --cpus-per-task="$FOLD_CPUS" \
      --time="$FOLD_TIME" \
      --array=0-"$last"%"$FOLD_THROTTLE" \
      --export=ALL,NSHARDS="$FOLD_SHARDS" \
      "$HERE/02_fold.sbatch")
echo "esmfold         : $j2   (array 0-$last%$FOLD_THROTTLE)"

# --- 3. assemble (CPU) --------------------------------------------------------
# afterok on an array job waits for every task to succeed.
j3=$(sbatch --parsable "${SB[@]}" -D "$LOGS" --dependency=afterok:"$j2" "$HERE/03_assemble.sbatch")
echo "assemble        : $j3"

# --- 4. FoldMason (CPU array, one task per family) ----------------------------
# One task per input family (an upper bound: families over --max-len are skipped by stage 1,
# and tasks past the end of families.tsv exit cleanly).
j4=$(submit_foldmason "$j3")
echo "foldmason       : $j4   ($FMW tasks of $FM_CPUS CPUs; task t aligns families t, t+$FMW, ...)"
if [[ $DATASET != balibase ]]; then
  echo; echo "watch:   squeue -u $USER"; echo "logs:    $LOGS"
  echo "results: $WORK/msa/   (score with foldmason_trees: its scorer covers $DATASET)"
  exit 0
fi

# --- 5. score (CPU) -----------------------------------------------------------
# `afterany`, not `afterok`: a single unalignable family should not stop you from
# scoring the rest. The scorer lists whatever is missing.
j5=$(sbatch --parsable "${SB[@]}" -D "$LOGS" --dependency=afterany:"$j4" "$HERE/05_score.sbatch")
echo "score           : $j5"

echo
echo "watch:   squeue -u $USER"
echo "logs:    $LOGS"
echo "results: $WORK/foldmason_scores.csv"
