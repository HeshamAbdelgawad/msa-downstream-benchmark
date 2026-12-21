#!/usr/bin/bash
#SBATCH --job-name=bali-qt2
#SBATCH --output=%x.%A_%a.out
#SBATCH --error=%x.%A_%a.err
#SBATCH --cpus-per-task=4
#SBATCH --mem=32g
#SBATCH --requeue
# QuanTest2 worker (GPU). Array task t of QT2_WORKERS takes families t, t+W, t+2W, ... one at a
# time: fold its ~1,000 sequences onto node-local disk, align them there with FoldMason, keep only
# the alignment (+ LDDT), delete the structures. Before each family it checks its time left; if less
# than twice the slowest family so far is left (QT2_FAM_EST before the first), it stops and submits a fresh
# copy of itself for the rest (QT2_RESUBMIT=0 to just stop). Families already aligned are skipped.
# Submitted by submit_all.sh with DATASET=quantest2 (QT2_MAX_FAMS=1: a test, one family per task).
set -euo pipefail
source "${BALI_SLURM_DIR:-$SLURM_SUBMIT_DIR}/config.sh"
# FoldMason must be found before any GPU time goes to folding: a family that is folded and then finds
# no foldmason is thrown away (this cost a whole night's run once).
if ! ( activate_env "$FOLDMASON_ENV" && command -v foldmason >/dev/null ); then
  echo "foldmason not on PATH (FOLDMASON_ENV='${FOLDMASON_ENV:-}', ~/foldmason/bin, or your PATH): stopping before folding anything" >&2; exit 1
fi
one_family () {   # one family; runs in a subshell with set -e, so its exit/trap stay local
  local FAM=$1
  MSA_DIR=$WORK/msa; LDDT_DIR=$WORK/lddt; mkdir -p "$MSA_DIR" "$LDDT_DIR"
  if [[ -s "$MSA_DIR/${FAM}_aa.fa" ]]; then echo "$FAM already aligned"; exit 0; fi

  # a node-local disk with room for one family (QT2_MIN_FREE_MB, default 500): /scratch0, else TMPDIR.
  # Neither: exit 75, and the worker moves to another node (a full /scratch0 once failed 25 families).
  LOCAL=""
  for d in /scratch0/$USER "${TMPDIR:-/tmp}/$USER"; do
    mkdir -p "$d/qt2" 2>/dev/null && [[ -w "$d/qt2" ]] || continue
    free=$(df -Pk "$d" 2>/dev/null | awk 'NR==2 {print $4}' || true)
    if (( ${free:-0} >= ${QT2_MIN_FREE_MB:-500} * 1024 )); then LOCAL=$d; break; fi
  done
  [[ -n $LOCAL ]] || { echo "$(hostname -s): no local disk with ${QT2_MIN_FREE_MB:-500} MB free" >&2; exit 75; }
  TMP=$LOCAL/qt2/${FAM}_${SLURM_JOB_ID:-$$}
  mkdir -p "$TMP"
  trap 'rm -rf "$TMP"' EXIT
  echo "host $(hostname)  family $FAM  scratch $TMP ($(df -h --output=avail "$LOCAL" | tail -1) free)"
  nvidia-smi --query-gpu=name,memory.total --format=csv,noheader || true

  activate_env "$CONDA_ENV"
  cd "$SCRIPTS"
  python esmfold_fold.py fold_family --inputs "$INPUTS" --family "$FAM" --dest "$TMP/pdb" \
      --out "$WORK" --chunk-size "$CHUNK_SIZE" --model "$MODEL"

  activate_env "$FOLDMASON_ENV"
  command -v foldmason >/dev/null || { echo "foldmason not on PATH" >&2; exit 1; }
  foldmason easy-msa "$TMP/pdb"/*.pdb "$TMP/$FAM" "$TMP/fm" \
      --threads "${SLURM_CPUS_PER_TASK:-4}" --report-mode 0
  if [[ "${WANT_LDDT:-1}" == "1" ]]; then
    foldmason createdb "$TMP/pdb"/*.pdb "$TMP/db" --threads "${SLURM_CPUS_PER_TASK:-4}" > "$TMP/createdb.log" 2>&1 \
      && foldmason msa2lddt "$TMP/db" "$TMP/${FAM}_aa.fa" --threads "${SLURM_CPUS_PER_TASK:-4}" 2>&1 \
           | tee "$LDDT_DIR/${FAM}.txt" \
      || echo "  no LDDT for $FAM (see the log above)"
  fi
  python3 "$SCRIPTS/rename_msa.py" "$TMP/$FAM" "$TMP/pdb/names.tsv"
  # copy the results last, _aa.fa after the others: its presence marks the family done
  for f in "$TMP/$FAM.nw" "$TMP/${FAM}_3di.fa" "$TMP/${FAM}_aa.fa"; do
    [[ -e $f ]] && cp "$f" "$MSA_DIR/"
  done
  echo "$FAM: $(grep -c '>' "$MSA_DIR/${FAM}_aa.fa") sequences aligned"
}

secs_left () {   # Slurm's time left for this job in seconds (huge outside Slurm)
  local t d=0 h=0 m=0 s=0 a b c
  t=$(squeue -h -j "${SLURM_JOB_ID:-0}" -o %L 2>/dev/null || true)
  [[ $t =~ ^[0-9:-]+$ ]] || { echo 999999999; return; }
  [[ $t == *-* ]] && { d=${t%%-*}; t=${t#*-}; }
  IFS=: read -r a b c <<< "$t"
  if [[ -n $c ]]; then h=$a; m=$b; s=$c; elif [[ -n $b ]]; then m=$a; s=$b; else s=$a; fi
  echo $(( 10#$d * 86400 + 10#$h * 3600 + 10#$m * 60 + 10#$s ))
}
claim_family () {   # 0 if this worker may fold $1. A claim is an atomic mkdir in $WORK/claims, holding the
  # owner's job id; a claim whose owner is no longer in the queue (timed out, cancelled) is taken over.
  local c=$WORK/claims/$1 me=${SLURM_ARRAY_JOB_ID:-${SLURM_JOB_ID:-$$}}_${SLURM_ARRAY_TASK_ID:-0} owner jobs
  mkdir -p "$WORK/claims"
  if mkdir "$c" 2>/dev/null; then echo "$me" > "$c/job"; return 0; fi
  owner=$(cat "$c/job" 2>/dev/null || true)
  [[ -n $owner ]] || return 1                                   # just being claimed
  jobs=$(squeue -h -u "$USER" -o %i 2>/dev/null) || return 1    # queue unreadable: assume the owner lives
  grep -qx "$owner" <<< "$jobs" && return 1
  echo "$me" > "$c/job"; return 0
}
MAX=${QT2_MAX_FAMS:-0}            # stop after this many families (0: no limit; 1 for a test)
EST=${QT2_FAM_EST:-10800}         # seconds to allow a family until one has been timed here
n_done=0; slowest=0; stopped=0; noroom=0

# --- worker loop: array task t handles families t, t+W, t+2W, ... of the list (QT2_SHARE=s: share s
# instead, so several workers can split one share; each family is claimed before it is folded). Every array task
# counts toward the QoS limit on submitted jobs, so the array is a few workers, not one task per
# family. With QT2_WORKERS unset each task handles one family (the old one-task-per-family array).
LIST=$WORK/families.tsv
NF=$(grep -c '' "$LIST")
TID=${SLURM_ARRAY_TASK_ID:-0}
W=${QT2_WORKERS:-$NF}
failed=0
SHARE=${QT2_SHARE:-$TID}
for ((i=SHARE; i<NF; i+=W)); do
  FAM=$(sed -n "$((i + 1))p" "$LIST")
  [[ -n "$FAM" ]] || continue
  [[ -s "$WORK/msa/${FAM}_aa.fa" ]] && { echo "$FAM already aligned"; continue; }
  if (( MAX > 0 && n_done >= MAX )); then echo "stopping after $n_done families (QT2_MAX_FAMS=$MAX)"; break; fi
  left=$(secs_left)
  if (( left < EST + 300 )); then
    echo "$((left / 60)) min left and a family may need $((EST / 60)): stopping before $FAM"; stopped=1; break
  fi
  claim_family "$FAM" || { echo "$FAM is being folded by another worker"; continue; }
  t0=$SECONDS
  set +e; ( set -e; one_family "$FAM" ); rc=$?; set -e
  if (( rc == 75 )); then
    echo "no local disk space on $(hostname -s): stopping before $FAM, to continue on another node"
    rm -rf "$WORK/claims/$FAM"; stopped=1; noroom=1; break
  fi
  (( rc == 0 )) || { echo "FAILED: $FAM (exit $rc)"; failed=$((failed + 1)); rm -rf "$WORK/claims/$FAM"; }
  if (( rc == 0 )); then
    n_done=$((n_done + 1)); dt=$((SECONDS - t0)); (( dt > slowest )) && slowest=$dt
    EST=$(( slowest * 2 ))      # margin: a family can take much longer than any before it
    echo "$FAM took $((dt / 60)) min"
  fi
done

# out of time with families left: submit a fresh copy of this task for the rest
if (( stopped )) && [[ ${QT2_RESUBMIT:-1} == 1 && -n ${QT2_SBATCH:-} ]]; then
  read -ra opts <<< "$QT2_SBATCH"
  # out of disk here: keep this node out of the resubmission and its successors (SBATCH_EXCLUDE is inherited)
  (( noroom )) && export SBATCH_EXCLUDE="${SBATCH_EXCLUDE:+$SBATCH_EXCLUDE,}$(hostname -s)"
  if j=$(sbatch --parsable "${opts[@]}" --array="$TID" "$BALI_SLURM_DIR/02q_fold_align.sbatch"); then
    echo "submitted the rest of task $TID as job $j"
  else
    echo "could not resubmit task $TID; rerun DATASET=quantest2 ./submit_all.sh (it skips aligned families)"
  fi
fi
(( failed == 0 )) || { echo "$failed families failed"; exit 1; }
