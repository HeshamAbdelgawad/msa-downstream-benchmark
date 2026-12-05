#!/usr/bin/bash
#SBATCH --job-name=bali-qt2
#SBATCH --output=%x.%A_%a.out
#SBATCH --error=%x.%A_%a.err
#SBATCH --cpus-per-task=4
#SBATCH --mem=32g
#SBATCH --requeue
# QuanTest2 worker (GPU). Array task t of QT2_WORKERS takes families t, t+W, t+2W, ... one at a
# time: fold its ~1,000 sequences onto node-local disk, align them there with FoldMason, keep only
# the alignment (+ LDDT), delete the structures. Before each family it checks its time left; if the
# slowest family so far (QT2_FAM_EST before the first) would not fit, it stops and submits a fresh
# copy of itself for the rest (QT2_RESUBMIT=0 to just stop). Families already aligned are skipped.
# Submitted by submit_all.sh with DATASET=quantest2 (QT2_MAX_FAMS=1: a test, one family per task).
set -euo pipefail
source "${BALI_SLURM_DIR:-$SLURM_SUBMIT_DIR}/config.sh"
one_family () {   # one family; runs in a subshell with set -e, so its exit/trap stay local
  local FAM=$1
  MSA_DIR=$WORK/msa; LDDT_DIR=$WORK/lddt; mkdir -p "$MSA_DIR" "$LDDT_DIR"
  if [[ -s "$MSA_DIR/${FAM}_aa.fa" ]]; then echo "$FAM already aligned"; exit 0; fi

  LOCAL=/scratch0/$USER
  mkdir -p "$LOCAL" 2>/dev/null && [[ -w "$LOCAL" ]] || LOCAL=${TMPDIR:-/tmp}/$USER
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
MAX=${QT2_MAX_FAMS:-0}            # stop after this many families (0: no limit; 1 for a test)
EST=${QT2_FAM_EST:-10800}         # seconds to allow a family until one has been timed here
n_done=0; slowest=0; stopped=0

# --- worker loop: array task t handles families t, t+W, t+2W, ... of the list. Every array task
# counts toward the QoS limit on submitted jobs, so the array is a few workers, not one task per
# family. With QT2_WORKERS unset each task handles one family (the old one-task-per-family array).
LIST=$WORK/families.tsv
NF=$(grep -c '' "$LIST")
TID=${SLURM_ARRAY_TASK_ID:-0}
W=${QT2_WORKERS:-$NF}
failed=0
for ((i=TID; i<NF; i+=W)); do
  FAM=$(sed -n "$((i + 1))p" "$LIST")
  [[ -n "$FAM" ]] || continue
  [[ -s "$WORK/msa/${FAM}_aa.fa" ]] && { echo "$FAM already aligned"; continue; }
  if (( MAX > 0 && n_done >= MAX )); then echo "stopping after $n_done families (QT2_MAX_FAMS=$MAX)"; break; fi
  left=$(secs_left)
  if (( left < EST + 300 )); then
    echo "$((left / 60)) min left and a family may need $((EST / 60)): stopping before $FAM"; stopped=1; break
  fi
  t0=$SECONDS
  set +e; ( set -e; one_family "$FAM" ); rc=$?; set -e
  (( rc == 0 )) || { echo "FAILED: $FAM (exit $rc)"; failed=$((failed + 1)); }
  if (( rc == 0 )); then
    n_done=$((n_done + 1)); dt=$((SECONDS - t0)); (( dt > slowest )) && slowest=$dt
    EST=$(( slowest * 5 / 4 ))
    echo "$FAM took $((dt / 60)) min"
  fi
done

# out of time with families left: submit a fresh copy of this task for the rest
if (( stopped )) && [[ ${QT2_RESUBMIT:-1} == 1 && -n ${QT2_SBATCH:-} ]]; then
  read -ra opts <<< "$QT2_SBATCH"
  if j=$(sbatch --parsable "${opts[@]}" --array="$TID" "$BALI_SLURM_DIR/02q_fold_align.sbatch"); then
    echo "submitted the rest of task $TID as job $j"
  else
    echo "could not resubmit task $TID; rerun DATASET=quantest2 ./submit_all.sh (it skips aligned families)"
  fi
fi
(( failed == 0 )) || { echo "$failed families failed"; exit 1; }
