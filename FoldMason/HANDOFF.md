# FoldMason arm (CMSC702): handoff

State as of 2026-12-06. Alan's project; the pipeline is finished and all results are on his Mac.

## The question
A structure-based MSA baseline for the msa-downstream-benchmark: predict a structure for every
sequence with ESMFold, align the structures with FoldMason, and compare the MSAs, and the trees
built from them, with the MAFFT and Clustal Omega arms on BAliBASE and HOMSTRAD. QuanTest2 was
dropped (Alan's decision; code for it exists but was never run to completion).

## Where things live (Mac: `~/CMSC702/msa-downstream-benchmark/`)
- `FoldMason/bali-struct/`: the folding + alignment + scoring pipeline (Slurm stages 01-04,
  `slurm/config.sh`, `slurm/submit_all.sh`, worker-loop sbatch files with self-resubmit,
  `score_structural_msa.py` with `--drop-nonstandard`). README explains setup.
- `FoldMason/balibase/` and `FoldMason/homstrad/`: MSAs (`msa/`), lDDT, logs, family lists,
  `skipped_too_long.tsv`. BAliBASE scores: `foldmason_scores_all172.csv` (SP, TC, core-block SP/TC,
  precision/recall/F1, FoldMason lDDT) and `..._standard_only.csv`.
- `FoldMason/foldmason_trees/`: IQ-TREE arm. `prepare_alignments.py`, `msa_metrics.py`
  (`--drop_nonstandard`), `tree_metrics.py`, `compare.py`, `quartet_support.py` (new, Dec 6),
  `common.py`, `slurm/01_prepare, 02_iqtree, 03_evaluate`. Work per dataset in
  `work/{balibase,homstrad}/{alignments,trees,scores}`.
- MAFFT arm: `mafft/trees/{BAliBASE,HOMSTRAD}/*.treefile`, reference trees
  `mafft/reference_trees/{BAliBASE,HOMSTRAD}/topologies/*.nwk` (+ `iqtree_runs`, ufboot).
  Clustal Omega trees (BAliBASE only): `results/trees/clustalo/balibase/`.
- Cluster (UMIACS Nexus) copies were deleted after syncing; the Mac is the only copy.
- Spreadsheet artifact "BAliBASE families used (172)" (slug eda4dd83-9495-49e0-9569-1ebd8fd4ad6b).

## Method details that matter
- BAliBASE: 172 of 218 families; 46 excluded because a sequence exceeds ESMFold's 1,022 residues.
  HOMSTRAD: 571 families for MSA scores; 133 with reference trees (>= 4 sequences).
- MSA scores use ARIES's own SP/TC code (comparable to `run_aries.py`); Modeler score = SP
  precision. Core-block scores use BAliBASE's core columns.
- `--drop_nonstandard` removes non-standard residues (X etc.), dropping only columns it empties.
- Trees: IQ-TREE 3, `-st AA -m LG+G4 -B 1000 -bnni -seed 12345 -nt 4` (same as the MAFFT arm),
  on Nexus. Tree errors vs reference topologies (MAMMLE): normalized RF and support-weighted FN
  (weights from the reference-alignment UFBoot trees). Families < 4 sequences skipped.
- `quartet_support.py`: exact quartet agreement over all C(n,4) quartets (four-point condition on
  edge counts) and strong support (UFBoot >= 95: fraction, precision vs reference, recall). Verified
  against brute force on 40 random trees and against `tree_metrics.py` FN/FP on every family.

## Results (means over families; FoldMason vs MAFFT; wins = FoldMason better / tie / MAFFT better)

| | BAliBASE (172) FM | MAFFT | wins | HOMSTRAD (571) FM | MAFFT | wins |
|---|---|---|---|---|---|---|
| SP | 0.696 | 0.721 | 46/1/125 | 0.903 | 0.832 | 366/82/123 |
| Modeler | 0.728 | 0.730 | 70/0/102 | 0.899 | 0.832 | 376/77/118 |
| TC | 0.291 | 0.295 | 64/6/102 | 0.844 | 0.766 | 372/85/114 |

| Trees | BAliBASE (172) FM | MAFFT | HOMSTRAD (133) FM | MAFFT |
|---|---|---|---|---|
| Normalized RF (lower better) | 0.337 | 0.304 | 0.180 | 0.183 |
| Support-weighted FN (lower better) | 0.253 | 0.214 | 0.156 | 0.159 |
| Quartet agreement | 0.801 | 0.823 | 0.871 | 0.861 |
| Branches with UFBoot >= 95 | 0.273 | 0.290 | 0.341 | 0.377 |
| Strong branches correct (pooled) | 0.944 | 0.953 | 0.995 | 0.982 |
| Reference branches recovered strongly | 0.261 | 0.273 | 0.339 | 0.365 |
| Mean UFBoot | 71.4 | 71.2 | 75.7 | 77.1 |

- BAliBASE core blocks (FoldMason): SP 0.834, TC 0.533. Mean FoldMason lDDT 0.486.
- Standard residues only: essentially unchanged (BAliBASE SP 0.697, TC 0.292; all else same).
- Summary: FoldMason aligns clearly better on HOMSTRAD (+7-8 points), slightly worse on BAliBASE.
  Better MSAs do not carry through to trees: HOMSTRAD trees are effectively tied (quartet agreement
  slightly favours FoldMason); MAFFT is modestly ahead on BAliBASE trees.
- Earlier analysis noted FoldMason winning more often at low sequence identity (< 20%); recheck the
  exact counts before quoting.

## Files with the numbers
- `foldmason_trees/work/<ds>/scores/joined_foldmason_mafft.csv` (and `_standard_only`),
  `msa_metrics.csv`, `tree_metrics.csv`, `quartet_support_foldmason.csv`, `quartet_support_mafft.csv`.
- `balibase/foldmason_scores_all172.csv` (core-block, precision/recall, lDDT).

## Loose ends
- Delete `foldmason_trees/quartet_inputs.tar.gz` (scratch archive from Dec 6).
- Optional: MAFFT core-block scores for a like-for-like core comparison; quartet/support for the
  Clustal Omega trees (BAliBASE); write-up tables and figures.
