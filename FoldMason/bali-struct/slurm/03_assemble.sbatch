#!/usr/bin/bash
#SBATCH --job-name=bali-assemble
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8g
# CPU only. Hard-link the cached structures into per-family directories and
# report any family that is still missing a structure (normally an OOM casualty —
# rerun 02_fold.sbatch with a larger --gres GPU or a smaller --chunk-size, then
# rerun this).
set -euo pipefail
# Slurm runs a copy of this script from its spool folder, so find config.sh via the folder
# submit_all.sh exports (or the folder sbatch was run from), not via this script's path.
source "${BALI_SLURM_DIR:-$SLURM_SUBMIT_DIR}/config.sh"
activate_env "$CONDA_ENV"

python "$SCRIPTS/esmfold_fold.py" assemble --inputs "$INPUTS" --out "$WORK"

n_fam=$(find "$WORK/structures" -mindepth 1 -maxdepth 1 -type d | wc -l)
n_pdb=$(find "$WORK/structures" -name '*.pdb' | wc -l)
echo "assembled $n_pdb structures across $n_fam families"
