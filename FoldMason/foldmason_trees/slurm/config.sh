#!/usr/bin/env bash
# Settings for scoring FoldMason and building its trees on Nexus (class account: all in $HOME).
#   DATASET=balibase | homstrad | quantest2   (default balibase)
DATASET=${DATASET:-balibase}
QT2_MAX_SEQS=${QT2_MAX_SEQS:-250}   # QuanTest2: the first N sequences per case, as bali-struct ran it (0 = all)
QT2_TAG=""
ARIES_DIR=${ARIES_DIR:-$HOME/ARIES}
TREES_HOME=${TREES_HOME:-$HOME/foldmason_trees}                    # this folder on the cluster
BALI_WORK=${BALI_WORK:-$HOME/bali-work}                             # the bali-struct WORK folder
case $DATASET in
  balibase)
    LABEL=BAliBASE; FM_MSA=$BALI_WORK/msa
    INPUTS=$ARIES_DIR/datasets/BAliBASE/inputs; INPUT_SUFFIX=.fasta
    REFS=$ARIES_DIR/datasets/BAliBASE/reference_outputs; REF_SUFFIX=.aln
    TREES=1; OTHER=MAFFT; SCORE_OPTS="" ;;
  homstrad)
    LABEL=HOMSTRAD; FM_MSA=${BALI_WORK}_homstrad/msa
    INPUTS=$ARIES_DIR/datasets/HOMSTRAD/inputs; INPUT_SUFFIX=.fasta
    REFS=$ARIES_DIR/datasets/HOMSTRAD/reference_outputs; REF_SUFFIX=.aln
    TREES=1; OTHER=MAFFT; SCORE_OPTS="" ;;
  quantest2)
    # scored as the Clustal Omega arm scores it: the 3 reference rows of the 1,000; no trees
    if (( QT2_MAX_SEQS > 0 )); then QT2_TAG=_first$QT2_MAX_SEQS; fi
    LABEL=QuanTest2; FM_MSA=${BALI_WORK}_quantest2$QT2_TAG/msa
    INPUTS=${QT2_DIR:-$HOME/quantest2}/input$QT2_TAG; INPUT_SUFFIX=.fa
    REFS=${QT2_DIR:-$HOME/quantest2}/ref; REF_SUFFIX=.fa
    TREES=0; OTHER="Clustal Omega"; SCORE_OPTS="--reference_rows_only" ;;
  *) echo "unknown DATASET=$DATASET" >&2; return 1 2>/dev/null || exit 1 ;;
esac
REF_TREES=$TREES_HOME/reference/$LABEL                              # topologies/*.nwk, ufboot/*.ufboot
OTHER_SCORES=$TREES_HOME/other_scores                               # the other arms' score tables
if [[ $OTHER == MAFFT ]]; then
  OTHER_MSA=$OTHER_SCORES/mafft_msa_metrics.csv; OTHER_TREE=$OTHER_SCORES/mafft_tree_metrics.csv
else
  OTHER_MSA=$OTHER_SCORES/clustalo_quantest2.tsv; OTHER_TREE=""
fi
WORK=${WORK_TREES:-$TREES_HOME/work}/$DATASET$QT2_TAG                       # alignments/, trees/, scores/, logs/
TREE_ENV=${TREE_ENV:-$HOME/envs/STARC}                              # python >= 3.8 with numpy (any version)
IQTREE_DIR=${IQTREE_DIR:-$HOME/envs/iqtree/bin}                     # folder holding the iqtree3 binary
PARTITION=${PARTITION:-class}; ACCOUNT=${ACCOUNT:-class}; QOS=${QOS:-default}
THREADS=${THREADS:-4}                 # IQ-TREE threads per family (as the MAFFT arm, -nt 4)
THROTTLE=${THROTTLE:-8}               # families at once: 8 x 4 CPUs = the class partition's 32
TREE_TIME=${TREE_TIME:-12:00:00}
# --- fixed: the MAFFT arm's IQ-TREE settings --------------------------------------
IQTREE_ARGS="-st AA -m LG+G4 -B 1000 -bnni -seed 12345"
SCRIPTS=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
LOGS=$WORK/logs

activate_env () {
  if ! command -v conda >/dev/null 2>&1; then
    for base in "$HOME/miniforge3" "$HOME/mambaforge" "$HOME/miniconda3" "$HOME/anaconda3"; do
      [[ -f "$base/etc/profile.d/conda.sh" ]] && { source "$base/etc/profile.d/conda.sh"; break; }
    done
  fi
  eval "$(conda shell.bash hook)"
  conda activate "$1"
  export PATH="$IQTREE_DIR:$PATH"          # IQ-TREE from its own small env, ahead of the python env
}
mkdir -p "$WORK" "$LOGS"
