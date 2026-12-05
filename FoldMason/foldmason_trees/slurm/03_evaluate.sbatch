#!/usr/bin/bash
#SBATCH --job-name=fmt-evaluate
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=4g
# Tree errors against the reference topologies (weights from the reference-alignment
# bootstraps), then a family-by-family join with the other arm's scores.
set -euo pipefail
source "${FMT_SLURM_DIR:-$SLURM_SUBMIT_DIR}/config.sh"
activate_env "$TREE_ENV"
cd "$SCRIPTS"
TREE_OPTS=()
if [[ $TREES == 1 ]]; then
  python tree_metrics.py --trees "$WORK/trees" --method FoldMason --dataset "$LABEL" \
      --ref_topologies "$REF_TREES/topologies" --ref_ufboot "$REF_TREES/ufboot" \
      --families "$WORK/alignments/families.txt" --out "$WORK/scores/tree_metrics.csv"
  TREE_OPTS=(--fm_tree "$WORK/scores/tree_metrics.csv" --other_tree "$OTHER_TREE")
fi
python compare.py --fm_msa "$WORK/scores/msa_metrics.csv" "${TREE_OPTS[@]}" \
    --other_msa "$OTHER_MSA" --other_label "$OTHER" --dataset "$LABEL" \
    --out "$WORK/scores/joined_foldmason_$(echo "$OTHER" | tr 'A-Z ' 'a-z_').csv"
# the same join on standard residues only, when the other arm has such a table
OTHER_STD=${OTHER_MSA%.*}_standard_only.${OTHER_MSA##*.}
if [[ -s $OTHER_STD && -s $WORK/scores/msa_metrics_standard_only.csv ]]; then
  python compare.py --fm_msa "$WORK/scores/msa_metrics_standard_only.csv" "${TREE_OPTS[@]}" \
      --other_msa "$OTHER_STD" --other_label "$OTHER" --dataset "$LABEL" \
      --out "$WORK/scores/joined_foldmason_$(echo "$OTHER" | tr 'A-Z ' 'a-z_')_standard_only.csv"
fi
