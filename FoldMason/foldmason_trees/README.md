# FoldMason: downstream phylogeny, with the MAFFT arm's methods

Trees from the FoldMason (ESMFold structures) BAliBASE alignments, built and scored exactly as in
`../mafft/` so the two arms can be compared family by family.

| Step | Same as the MAFFT arm |
|---|---|
| Alignment normalisation | uppercase; `.`, `/`, `*` -> `-` (columns kept) |
| Alignment scores | whole-alignment SP (recall), Modeler (precision), TC, as FastSP: `msa_metrics.py` reproduces MAFFT's `msa_metrics.csv` exactly (218/218 families, largest difference 0) |
| Trees | `iqtree3 -s <aln> -st AA -m LG+G4 -B 1000 -bnni -nt 4 -seed 12345 -pre <prefix>` |
| Reference topologies | the MAMMLE topologies in `../mafft/reference_trees/BAliBASE/topologies/` |
| Split weights | the 1,000 reference-alignment UFBoot trees in `../mafft/reference_trees/BAliBASE/iqtree_runs/*.ufboot` (reused, not rerun) |
| Tree metrics | normalized RF = (FN+FP)/(\|R\|+\|E\|); support-weighted FN: `tree_metrics.py` reproduces MAFFT's `tree_metrics.csv` exactly (218/218, largest difference 0) |

One step is FoldMason-specific: **`prepare_alignments.py`**. ESMFold writes no atoms for letters
outside the 20 standard amino acids, so FoldMason's rows lack those residues (517 X/B/Z residues
in 64 of the 172 families). The script puts each back in a column of its own, aligned to nothing,
so every row is again the exact input sequence; FoldMason's own columns are untouched (checked:
the aligned pairs among standard residues are FoldMason's in all 172 families).

**Sensitivity check, standard residues only.** `msa_metrics.py --drop_nonstandard` removes the
non-standard residues (X, B, Z, ...) from both the reference and the estimate before scoring, so no
method is scored on residues ESMFold cannot model. Stage 01 writes `msa_metrics_standard_only.csv`
beside `msa_metrics.csv`; stage 03 joins it with `other_scores/mafft_msa_metrics_standard_only.csv`
(MAFFT rescored the same way) into `joined_foldmason_mafft_standard_only.csv`. Trees are unaffected:
IQ-TREE treats X like a gap. Without the flag the scores reproduce MAFFT's tables exactly; with it,
families without non-standard residues score exactly as before. BAliBASE has 660 such residues in
77 of the 218 families (517 in 64 of FoldMason's 172); HOMSTRAD has none.

Not comparable by design: FoldMason covers 172 families (sequences up to 1,022 residues, the ESMFold
/ARIES limit); MAFFT covers all 218. `compare.py` joins only families scored for both.

## Datasets

| `DATASET` | Families | Alignment scores | Trees | Compared with |
|---|---|---|---|---|
| `balibase` | 172 (the rest exceed 1,022 residues) | FastSP-style, whole alignment | yes, vs MAMMLE topologies | MAFFT |
| `homstrad` | 571 (trees: the 133 with >= 4 sequences) | FastSP-style, whole alignment | yes, vs reference-alignment ML trees | MAFFT |
| `quantest2` | 151 (the first 250 of 1,000 sequences each, references always kept; `QT2_MAX_SEQS=0`: all 1,000) | the Clustal Omega arm's `score_msa.py` rules: the 3 reference rows only | no (neither other arm has QuanTest2 trees) | Clustal Omega |

Checked against the other arms' own results: `msa_metrics.py` reproduces MAFFT's HOMSTRAD scores
exactly (571/571) and Clustal Omega's QuanTest2 scores to their 4 printed decimals (151/151, with
`--reference_rows_only`); `tree_metrics.py` reproduces MAFFT's HOMSTRAD tree errors exactly (133/133).

## Setup on Nexus (once)

From your Mac (only the files used, ~0.3 GB):
```bash
cd ~/CMSC702/msa-downstream-benchmark
H=awang136@nexusclass.umiacs.umd.edu
rsync -av --exclude __pycache__ FoldMason/foldmason_trees/ $H:foldmason_trees/
for D in BAliBASE HOMSTRAD; do
  rsync -av mafft/reference_trees/$D/topologies/ $H:foldmason_trees/reference/$D/topologies/
  rsync -av --include='*.ufboot' --exclude='*' mafft/reference_trees/$D/iqtree_runs/ $H:foldmason_trees/reference/$D/ufboot/
done
rsync -av mafft/scores/alignment/msa_metrics.csv $H:foldmason_trees/other_scores/mafft_msa_metrics.csv
rsync -av mafft/scores/tree/tree_metrics.csv     $H:foldmason_trees/other_scores/mafft_tree_metrics.csv
rsync -av results/msa_scores/clustalo_quantest2.tsv $H:foldmason_trees/other_scores/
rsync -av data/benchmarks/quantest2/ $H:quantest2/        # QuanTest2 input/ and ref/ (not in ARIES)
```
On the cluster, IQ-TREE 3.1.4 (the MAFFT arm's version) in a small env of its own; the Python
scripts run in the existing STARC env (they need only numpy). Don't install IQ-TREE into the STARC
env: a conda solve there can replace its NumPy, which broke torch once already.
```bash
source ~/miniforge3/etc/profile.d/conda.sh
conda create -p ~/envs/iqtree -c conda-forge -c bioconda "iqtree=3.1.4" -y
conda clean -a -y
~/envs/iqtree/bin/iqtree3 --version
```
If 3.1.4 is not available, install the closest 3.x and note the version (each tree's `.iqtree`
report records it). `config.sh` sets `TREE_ENV` (python) and `IQTREE_DIR` (the iqtree3 folder).

## Run (after FoldMason has aligned the dataset, see bali-struct)
```bash
cd ~/foldmason_trees/slurm
DATASET=balibase  ./submit_all.sh
DATASET=homstrad  ./submit_all.sh
DATASET=quantest2 ./submit_all.sh
```
Results in `~/foldmason_trees/work/<dataset>/scores/`: `msa_metrics.csv`, `tree_metrics.csv` (same
columns as the MAFFT tables) and `joined_foldmason_<mafft|clustal_omega>.csv`. A rerun skips
finished trees.
