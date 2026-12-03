#!/usr/bin/bash
#SBATCH --job-name=bali-plan
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err
#SBATCH --time=00:40:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8g
# CPU only. Two jobs in one: build the work list, and pull the ESMFold weights
# into the shared cache so 16 array tasks don't race to download them at once
# (concurrent downloads into one HF cache is a reliable way to corrupt it).
set -euo pipefail
# Slurm runs a copy of this script from its spool folder, so find config.sh via the folder
# submit_all.sh exports (or the folder sbatch was run from), not via this script's path.
source "${BALI_SLURM_DIR:-$SLURM_SUBMIT_DIR}/config.sh"
activate_env "$CONDA_ENV"

cd "$ARIES_DIR"
python "$SCRIPTS/esmfold_fold.py" plan --inputs "$INPUTS" --out "$WORK"

echo "--- prefetching $MODEL into $HF_HOME"
python - <<'PY'
import os
from transformers import AutoTokenizer, EsmForProteinFolding
m = os.environ.get("MODEL", "facebook/esmfold_v1")
AutoTokenizer.from_pretrained(m)
EsmForProteinFolding.from_pretrained(m, low_cpu_mem_usage=True)
print("weights cached")
PY

echo "plan complete:"
wc -l < "$WORK/todo.tsv"      | xargs echo "  unique sequences to fold:"
wc -l < "$WORK/families.tsv"  | xargs echo "  families to align:"
