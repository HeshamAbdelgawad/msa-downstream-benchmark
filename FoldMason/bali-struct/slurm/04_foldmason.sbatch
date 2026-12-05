#!/usr/bin/bash
#SBATCH --job-name=bali-foldmason
#SBATCH --output=%x.%A_%a.out
#SBATCH --error=%x.%A_%a.err
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32g
#SBATCH --requeue
# CPU array job: task t of FM_WORKERS aligns families t, t+W, ... (one task per family if unset). FoldMason needs no GPU, so this does not
# compete with your GPU QoS at all — run it on scavenger and it costs you nothing
# but CPU minutes. Normally submitted by submit_all.sh (`./submit_all.sh foldmason` alone).
#
# Uses node-local /scratch0 for FoldMason's tmp dir — it is faster than NFS and
# the scratch traffic here is all small random reads.
set -euo pipefail
# Slurm runs a copy of this script from its spool folder, so find config.sh via the folder
# submit_all.sh exports (or the folder sbatch was run from), not via this script's path.
source "${BALI_SLURM_DIR:-$SLURM_SUBMIT_DIR}/config.sh"
activate_env "$FOLDMASON_ENV"

command -v foldmason >/dev/null || { echo "foldmason not on PATH" >&2; exit 1; }

one_family () {   # one family; runs in a subshell with set -e, so its exit/trap stay local
  local FAM=$1

  MSA_DIR=$WORK/msa
  LDDT_DIR=$WORK/lddt
  WANT_LDDT=${WANT_LDDT:-1}          # 0 to skip the extra createdb pass
  mkdir -p "$MSA_DIR" "$LDDT_DIR"
  if [[ -s "$MSA_DIR/${FAM}_aa.fa" ]]; then
    echo "$FAM already aligned"; exit 0
  fi

  # node-local scratch: /scratch0 if writable, else $TMPDIR or /tmp (never the NFS home)
  LOCAL=/scratch0/$USER
  mkdir -p "$LOCAL" 2>/dev/null && [[ -w "$LOCAL" ]] || LOCAL=${TMPDIR:-/tmp}/$USER
  TMP=$LOCAL/foldmason/${SLURM_JOB_ID:-$$}
  mkdir -p "$TMP"
  trap 'rm -rf "$TMP"' EXIT

  n=$(find "$WORK/structures/$FAM" -name '*.pdb' | wc -l)
  echo "$FAM: aligning $n structures on $(hostname)"

  # easy-msa takes the structures, an output PREFIX, then a scratch dir.
  # It writes <prefix>_aa.fa (amino acids — this is what you score) and <prefix>_3di.fa.
  foldmason easy-msa "$WORK/structures/$FAM"/*.pdb "$MSA_DIR/$FAM" "$TMP" \
      --threads "${SLURM_CPUS_PER_TASK:-8}" --report-mode 0

  ls -la "$MSA_DIR/${FAM}"_*.fa

  # LDDT is FoldMason's own, reference-free quality score: does each column group
  # residues that really sit in similar local 3D environments? It needs a structure
  # database, and easy-msa builds its own inside $TMP and then removes it, so build
  # one more here. Reference-free means this also works on the 46 families that are
  # too long for ARIES, where no SP/TC comparison is possible.
  # NOTE: LDDT is what `refinemsa` optimises, so report it as the aligner's own
  # objective, never as independent evidence of accuracy.
  if [[ "$WANT_LDDT" == "1" ]]; then
    if foldmason createdb "$WORK/structures/$FAM"/*.pdb "$TMP/db" \
        --threads "${SLURM_CPUS_PER_TASK:-8}" > "$TMP/createdb.log" 2>&1; then
      foldmason msa2lddt "$TMP/db" "$MSA_DIR/${FAM}_aa.fa" \
          --threads "${SLURM_CPUS_PER_TASK:-8}" 2>&1 | tee "$LDDT_DIR/${FAM}.txt"
    else
      echo "  createdb failed — see $TMP/createdb.log; no LDDT for $FAM"
    fi
  fi

  # stand-in file names (HOMSTRAD's "P1;..." headers) back to the original headers
  if [[ -s "$WORK/structures/$FAM/names.tsv" ]]; then
    python3 "$SCRIPTS/rename_msa.py" "$MSA_DIR/$FAM" "$WORK/structures/$FAM/names.tsv"
  fi
}

# --- worker loop: array task t handles families t, t+W, t+2W, ... of the list. Every array task
# counts toward the QoS limit on submitted jobs, so the array is a few workers, not one task per
# family. With FM_WORKERS unset each task handles one family (the old one-task-per-family array).
LIST=$WORK/families.tsv
NF=$(grep -c '' "$LIST")
TID=${SLURM_ARRAY_TASK_ID:-0}
W=${FM_WORKERS:-$NF}
failed=0
for ((i=TID; i<NF; i+=W)); do
  FAM=$(sed -n "$((i + 1))p" "$LIST")
  [[ -n "$FAM" ]] || continue
  set +e; ( set -e; one_family "$FAM" ); rc=$?; set -e
  (( rc == 0 )) || { echo "FAILED: $FAM (exit $rc)"; failed=$((failed + 1)); }
done
(( failed == 0 )) || { echo "$failed families failed"; exit 1; }
