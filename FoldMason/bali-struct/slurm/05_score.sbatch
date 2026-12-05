#!/usr/bin/bash
#SBATCH --job-name=bali-score
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16g
# CPU only. Scores every FoldMason alignment against the BAliBASE references
# using ARIES's own SP/TC code, so the numbers line up with run_aries.py.
# Must run from inside the ARIES clone (it imports msa_tools and scoring).
set -euo pipefail
# Slurm runs a copy of this script from its spool folder, so find config.sh via the folder
# submit_all.sh exports (or the folder sbatch was run from), not via this script's path.
source "${BALI_SLURM_DIR:-$SLURM_SUBMIT_DIR}/config.sh"
activate_env "$CONDA_ENV"

cd "$ARIES_DIR"
# Python looks for imports next to the script, not in the current folder: add ARIES itself
export PYTHONPATH="$ARIES_DIR${PYTHONPATH:+:$PYTHONPATH}"
python "$SCRIPTS/score_structural_msa.py" \
    --inputs "$INPUTS" --refs "$REFS" \
    --pred "$WORK/msa" --pred-suffix _aa.fa \
    --xml "$XML" --check-metrics \
    --csv "$WORK/foldmason_scores.csv"
