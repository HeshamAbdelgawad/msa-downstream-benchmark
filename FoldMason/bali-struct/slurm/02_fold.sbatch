#!/usr/bin/bash
#SBATCH --job-name=bali-esmfold
#SBATCH --output=%x.%A_%a.out
#SBATCH --error=%x.%A_%a.err
#SBATCH --cpus-per-task=4
#SBATCH --mem=32g
#SBATCH --requeue
# GPU array job: each task folds every Nth line of todo.tsv.
#
# Partition, QoS, account, --gres, --array and --time all come from config.sh
# and are passed on the sbatch command line by submit_all.sh, because the right
# values differ per partition (tron caps you at 4 GPUs at once; scavenger does not).
# Submit it by hand like this:
#
#   sbatch --partition=scavenger --account=scavenger --qos=scavenger \
#          --gres=gpu:rtxa5000:1 --time=08:00:00 --array=0-15%8 02_fold.sbatch
#
# --requeue matters on scavenger: a preempted task comes back and, because every
# finished structure is already in cache/, picks up where it left off.
set -euo pipefail
# Slurm runs a copy of this script from its spool folder, so find config.sh via the folder
# submit_all.sh exports (or the folder sbatch was run from), not via this script's path.
source "${BALI_SLURM_DIR:-$SLURM_SUBMIT_DIR}/config.sh"
activate_env "$CONDA_ENV"

SHARD=${SLURM_ARRAY_TASK_ID:-0}
NSHARDS=${NSHARDS:-$(( ${SLURM_ARRAY_TASK_MAX:-0} + 1 ))}

echo "host      : $(hostname)"
echo "shard     : $SHARD of $NSHARDS"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true

cd "$ARIES_DIR"
srun python "$SCRIPTS/esmfold_fold.py" fold \
    --out "$WORK" \
    --shard-id "$SHARD" --num-shards "$NSHARDS" \
    --chunk-size "$CHUNK_SIZE" \
    --model "$MODEL"
