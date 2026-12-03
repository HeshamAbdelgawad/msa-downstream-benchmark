#!/usr/bin/env bash
# Shared settings for the Nexus pipeline. Sourced by every sbatch script.
# Edit the top block; the rest should be left alone.

# --- edit these ---------------------------------------------------------------
ARIES_DIR=${ARIES_DIR:-$HOME/ARIES}                       # your clone of Singh-Lab/ARIES
# WORK holds the ESMFold weights (8.4GB) and every output (~1GB). Network scratch if your
# account has it (200GB, not backed up); otherwise, e.g. class accounts, the home folder.
if [[ -z "${WORK:-}" ]]; then
  if [[ -d /fs/nexus-scratch/$USER && -w /fs/nexus-scratch/$USER ]]; then
    WORK=/fs/nexus-scratch/$USER/bali-struct
  else
    WORK=$HOME/bali-work
  fi
fi
# CONDA_ENV may be a NAME or a full PREFIX PATH — `conda activate` accepts both.
# Home is 30GB on Nexus and anaconda already lives there, so a torch+CUDA env
# (6-9GB) plus the 8.44GB ESMFold checkpoint will not fit. Build the env on
# scratch (or on a project allocation, which is backed up) and point at it:
#   conda create -p /fs/nexus-scratch/$USER/envs/aries python=3.11 -y
# Any env with torch + transformers (with EsmForProteinFolding) + biopython works; reusing an
# existing one saves the 6-9GB of a new env when home is the only space you have.
CONDA_ENV=${CONDA_ENV:-/fs/nexus-scratch/$USER/envs/aries}
FOLDMASON_ENV=${FOLDMASON_ENV:-}                          # empty = foldmason already on PATH
# the static binary unpacked in $HOME (see README) is picked up without editing ~/.bashrc
[[ -x $HOME/foldmason/bin/foldmason ]] && export PATH=$HOME/foldmason/bin:$PATH

# Nexus scheduling. `tron` is the default non-class partition; its partition QoS
# caps you at 4 GPUs at once across all your jobs, so FOLD_THROTTLE<=4 there.
# `scavenger` is preemptible but lets you use ~11% of the partition, which for a
# cached, shard-per-sequence job is almost always the better trade.
PARTITION=${PARTITION:-scavenger}
ACCOUNT=${ACCOUNT:-scavenger}
QOS=${QOS:-scavenger}
GPU_TYPE=${GPU_TYPE:-rtxa5000}        # 24GB. rtxa6000/l40s/rtx6000ada = 48GB, a100 = 80GB
FOLD_SHARDS=${FOLD_SHARDS:-16}        # array tasks over the unique-sequence list
FOLD_THROTTLE=${FOLD_THROTTLE:-8}     # max concurrent tasks (%N on --array)
FOLD_TIME=${FOLD_TIME:-08:00:00}
FOLD_CPUS=${FOLD_CPUS:-4}             # CPUs per fold task (the GPU does the work; 1 is enough)
FM_CPUS=${FM_CPUS:-8}                 # CPUs per FoldMason task; the class/default QoS allows 4
FM_THROTTLE=${FM_THROTTLE:-32}        # max concurrent FoldMason tasks
CHUNK_SIZE=${CHUNK_SIZE:-64}          # ESMFold trunk chunking; lower = less memory, slower

# --- derived ------------------------------------------------------------------
SCRIPTS=${SCRIPTS:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}   # where the .py files live
export MODEL=${MODEL:-facebook/esmfold_v1}
INPUTS=$ARIES_DIR/datasets/BAliBASE/inputs
REFS=$ARIES_DIR/datasets/BAliBASE/reference_outputs
XML=$ARIES_DIR/datasets/BAliBASE/xml
LOGS=$WORK/logs

# Home is only 30GB on Nexus, and HuggingFace defaults to ~/.cache — that fills
# it up fast and then every job fails on a confusing write error. Keep the model
# weights on network scratch, where all array tasks can share one copy.
export HF_HOME=$WORK/hf
export TORCH_HOME=$WORK/torch
export PIP_CACHE_DIR=$WORK/pip          # ~/.cache/pip is otherwise several GB
export TOKENIZERS_PARALLELISM=false

# One-time, so conda stops writing to home at all:
#   cat >> ~/.condarc <<EOF
#   envs_dirs:
#     - /fs/nexus-scratch/$USER/envs
#   pkgs_dirs:
#     - /fs/nexus-scratch/$USER/conda-pkgs
#   EOF
#   conda clean -a -y

activate_env () {   # $1 = env name
  [[ -z "${1:-}" ]] && return 0
  # batch shells don't read ~/.bashrc, so `conda` may not be defined yet: look for an install
  if ! command -v conda >/dev/null 2>&1; then
    local base
    for base in "${CONDA_BASE:-}" "$HOME/miniforge3" "$HOME/mambaforge" "$HOME/miniconda3" "$HOME/anaconda3"; do
      [[ -n "$base" && -f "$base/etc/profile.d/conda.sh" ]] && { source "$base/etc/profile.d/conda.sh"; break; }
    done
  fi
  if ! command -v conda >/dev/null 2>&1; then
    echo "conda not found on $(hostname) — point CONDA_ENV at a real env or load your module" >&2
    return 1
  fi
  # `conda activate` needs the shell hook in a non-interactive job shell
  eval "$(conda shell.bash hook)"
  conda activate "$1"
}

mkdir -p "$WORK" "$LOGS"
