#!/usr/bin/bash
#SBATCH --job-name=fmt-prepare
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8g
# Restore the residues FoldMason dropped, normalise, and score the alignments (SP/Modeler/TC).
set -euo pipefail
source "${FMT_SLURM_DIR:-$SLURM_SUBMIT_DIR}/config.sh"
activate_env "$TREE_ENV"
cd "$SCRIPTS"
python prepare_alignments.py --msa "$FM_MSA" --inputs "$INPUTS" --input_suffix "$INPUT_SUFFIX" \
    --out "$WORK/alignments"
python msa_metrics.py --est "$WORK/alignments" --suffix .fasta --ref "$REFS" --ref_suffix "$REF_SUFFIX" \
    --method FoldMason --dataset "$LABEL" $SCORE_OPTS --out "$WORK/scores/msa_metrics.csv"
# sensitivity check: standard residues only (X, B, Z, ... removed from both alignments)
python msa_metrics.py --est "$WORK/alignments" --suffix .fasta --ref "$REFS" --ref_suffix "$REF_SUFFIX" \
    --method FoldMason --dataset "$LABEL" $SCORE_OPTS --drop_nonstandard \
    --out "$WORK/scores/msa_metrics_standard_only.csv"
