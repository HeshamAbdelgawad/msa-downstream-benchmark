#!/usr/bin/env bash
#SBATCH --job-name=aries-tree
#SBATCH --partition=class
#SBATCH --account=class
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=logs/%A_%a.out
#SBATCH --error=logs/%A_%a.err

set -euo pipefail

ROOT="$HOME/aries_trees"
cd "$ROOT"

IQTREE=$(cat "$ROOT/iqtree-path.txt")
[[ -x "$IQTREE" ]] || {
    echo "IQ-TREE executable unavailable: $IQTREE"
    exit 1
}

line=$(sed -n "${SLURM_ARRAY_TASK_ID}p" families.tsv)
IFS=$'\t' read -r dataset family <<< "$line"

[[ -n "$dataset" && -n "$family" ]] || {
    echo "Invalid family-list entry"
    exit 1
}

alignment="$ROOT/ARIES_handoff/alignments/$dataset/$family.fasta"
prefix="$ROOT/results/$dataset/$family"

mkdir -p "$ROOT/results/$dataset"

[[ -s "$alignment" ]] || {
    echo "Missing alignment: $alignment"
    exit 1
}

if [[ -f "$prefix.finished" && -s "$prefix.treefile" ]]; then
    echo "Already completed: $dataset / $family"
    exit 0
fi


command=(
    "$IQTREE"
    -s "$alignment"
    -st AA
    -m LG
    -B 1000
    -bnni
    -T "$SLURM_CPUS_PER_TASK"
    -seed 123
    -pre "$prefix"
)

printf '%q ' "${command[@]}" > "$prefix.command.txt"
printf '\n' >> "$prefix.command.txt"
"$IQTREE" --version > "$prefix.version.txt" 2>&1

echo "Starting $dataset / $family on $(hostname)"
date

srun "${command[@]}" 2>&1 | tee -a "$prefix.console.log"

[[ -s "$prefix.treefile" ]] || {
    echo "No tree file produced"
    exit 1
}

touch "$prefix.finished"
echo "Completed $dataset / $family"
date
