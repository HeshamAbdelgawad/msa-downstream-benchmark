#!/usr/bin/env bash
# Chain the whole pipeline with SLURM dependencies, so you can submit once and
# walk away. Each stage starts only if the previous one succeeded.
#
#   ./submit_all.sh                         # scavenger defaults from config.sh
#   PARTITION=tron ACCOUNT=nexus QOS=default FOLD_THROTTLE=4 ./submit_all.sh
#   GPU_TYPE=rtxa6000 CHUNK_SIZE=128 ./submit_all.sh
#   ./submit_all.sh plan                    # stage 1 only (work list + weights)
#   ./submit_all.sh test                    # one fold shard, after `plan` has finished
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$HERE/config.sh"
export BALI_SLURM_DIR=$HERE      # the job scripts read config.sh from here (see 01..05)

SB=(--partition="$PARTITION" --account="$ACCOUNT")
[[ -n "${QOS:-}" ]] && SB+=(--qos="$QOS")

echo "partition=$PARTITION account=$ACCOUNT qos=${QOS:-<none>} gpu=$GPU_TYPE"
echo "work=$WORK"
echo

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
  all) ;;
  *) echo "usage: $0 [all|plan|test]" >&2; exit 1 ;;
esac

# --- 1. plan + prefetch weights (CPU) ----------------------------------------
j1=$(sbatch --parsable "${SB[@]}" -D "$LOGS" "$HERE/01_plan_prefetch.sbatch")
echo "plan            : $j1"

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
# Family count is only known after stage 1, so submit the array at the documented
# 218-family ceiling and let tasks past the end exit cleanly (04 handles that).
j4=$(sbatch --parsable "${SB[@]}" -D "$LOGS" --dependency=afterok:"$j3" \
      --cpus-per-task="$FM_CPUS" --array=0-217%"$FM_THROTTLE" "$HERE/04_foldmason.sbatch")
echo "foldmason       : $j4   (array 0-217%$FM_THROTTLE, $FM_CPUS CPUs each)"

# --- 5. score (CPU) -----------------------------------------------------------
# `afterany`, not `afterok`: a single unalignable family should not stop you from
# scoring the rest. The scorer lists whatever is missing.
j5=$(sbatch --parsable "${SB[@]}" -D "$LOGS" --dependency=afterany:"$j4" "$HERE/05_score.sbatch")
echo "score           : $j5"

echo
echo "watch:   squeue -u $USER"
echo "logs:    $LOGS"
echo "results: $WORK/foldmason_scores.csv"
