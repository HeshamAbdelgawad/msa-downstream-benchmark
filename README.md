# CMSC702 final project: Clustal Omega arm (Rushi)

This covers Rushi's part of the proposal: **run Clustal Omega, then reconstruct and evaluate phylogenetic trees from its alignments**.
The scripts don't depend on any particular aligner. Teammates can put their alignments in `results/alignments/<method>/<dataset>/<case>.fa` and run the same scoring, tree and analysis steps. See "Reusing for other methods" below.

## Environment

```bash
conda create -n msa702 -c conda-forge -c bioconda clustalo iqtree biopython dendropy numpy pandas scipy matplotlib tqdist
```
Versions used: Clustal Omega 1.2.4, IQ-TREE 3.1.4, tqDist (quartet_dist), DendroPy 5.1.3, Python 3.15.

## Data (`data/`)

| Dataset | Source | Cases | Notes |
|---|---|---|---|
| BAliBASE 3 | lbgi.fr `BAliBASE_R1-5.tar.gz` | 218 (RV11 38, RV12 44, RV20 41, RV30 30, RV40 49, RV50 16) | Full-length `BB*` sets; `.msf` reference, `.xml` core-block mask |
| QuanTest2 | github.com/wym6912/QuanTest2 | 151 (150 + AhpC-TSA, which contains `U`) | 1000 input sequences per family; reference aligns 3 of them |
| HOMSTRAD | **not obtained yet** | – | mizuguchilab.org/homstrad now returns 404; the Wayback Machine copy (`homstrad_ali_only_2019_Sep_1.tar.gz`) was rate-limited. `prepare_data.py homstrad <dir>` is ready once we have the files |

`scripts/prepare_data.py` converts each dataset to a common layout: `data/benchmarks/<ds>/{input,ref,core}/`. It also checks that every reference sequence has exactly the same residues as its input sequence. All cases passed.

## Pipeline

```bash
P=~/miniconda3/envs/msa702/bin/python
$P scripts/prepare_data.py balibase  data/raw/balibase/bb3_release
$P scripts/prepare_data.py quantest2 data/raw/quantest2_repo
scripts/run_clustalo.sh balibase 8 2          # clustalo -i in.fa --outfmt=fa (default parameters)
scripts/run_clustalo.sh quantest2 4 4
$P scripts/score_msa.py clustalo balibase     # -> results/msa_scores/
$P scripts/score_msa.py clustalo quantest2
$P scripts/run_trees.py reference balibase    # reference trees (from reference alignments)
$P scripts/run_trees.py clustalo  balibase    # -> results/trees/
$P scripts/eval_trees.py clustalo balibase    # -> results/tree_scores/
$P scripts/analyze.py                         # -> results/summary/ (tables + figures)
```

### Alignment metrics (`score_msa.py`)
- **SP (recall)** = |R∩P|/|R|, **Modeler (precision)** = |R∩P|/|P|, computed over residue pairs.
- **TC**: the fraction of reference columns (with ≥2 residues) whose residues all fall into a single predicted column.
- For BAliBASE we also report **SP_core / TC_core**, restricted to the core-block columns (the official BAliBASE convention).
- Only sequences present in the reference are scored. For QuanTest2 that means 3 of the 1000.
- Validation: scoring the reference against itself gives exactly 1.0 for every metric. The results are also in line with published Clustal Omega numbers on BAliBASE 3.

### Phylogeny settings
The proposal left these open. Here is what I chose; they are identical for every alignment method:
- **Reference tree**: the IQ-TREE ML tree inferred from the benchmark's *structure-based reference alignment*, using the same settings. Any difference from it therefore comes from the alignment alone. This avoids species-tree vs gene-tree discordance, because BAliBASE has no true trees.
- **Model**: LG+G4 (4-category gamma rate variation). **Support**: UFBoot2, 1000 replicates (`-B 1000`), seed 12345. **Support threshold**: 95.
- Metrics: normalized RF = RF/2(n−3); quartet agreement = 1 − normalized quartet distance (tqDist); fraction of internal branches with support ≥95, split into those that agree with the reference tree and those that conflict with it.
- Phylogeny was run on BAliBASE only. A QuanTest2 reference has just 3 sequences, so no reference tree can be built for it.

## Results (Clustal Omega)

**Alignment accuracy** (mean over families)

| Dataset | n | SP | Modeler | TC | SP_core | TC_core |
|---|---|---|---|---|---|---|
| BAliBASE | 218 | 0.687 | 0.710 | 0.315 | 0.840 | 0.559 |
| QuanTest2 | 151 | 0.764 | 0.823 | 0.687 | – | – |

BAliBASE by category (TC_core): RV11 0.362 (most divergent), RV12 0.794, RV20 0.453, RV30 0.579, RV40 0.583, RV50 0.537.

**Tree accuracy on BAliBASE** (Clustal Omega trees compared with the reference-alignment trees, n = 218)

| nRF ↓ | Quartet agreement ↑ | Supported (≥95) | Supported & agree | Supported & conflict | Mean UFBoot |
|---|---|---|---|---|---|
| 0.324 | 0.805 | 0.357 | 0.337 | 0.020 | 76.5 |

nRF by category: RV11 0.52, RV12 0.25, RV20 0.30, RV30 0.26, RV40 0.31, RV50 0.27.

**Does alignment accuracy predict tree accuracy?** (Spearman correlation across the 218 families; the partial correlation controls for reference % identity and number of taxa)

| MSA metric | Tree metric | ρ | p | partial ρ | partial p |
|---|---|---|---|---|---|
| SP | nRF | −0.40 | 1e−9 | −0.24 | 3e−4 |
| TC | nRF | −0.46 | 7e−13 | −0.32 | 2e−6 |
| SP | quartet agreement | 0.37 | 2e−8 | 0.23 | 8e−4 |
| TC | quartet agreement | 0.41 | 3e−10 | 0.28 | 4e−5 |
| TC | supported-but-wrong branches | −0.43 | <1e−10 | −0.11 | 0.10 |

Preliminary takeaways:
1. More accurate Clustal Omega alignments give trees closer to the reference. The relationship is moderate, and TC predicts tree accuracy somewhat better than SP.
2. About half of the raw correlation is explained by how difficult a family is: divergent families have both worse alignments and less recoverable trees. A significant association remains after controlling for difficulty.
3. Alignment errors mostly lower resolution rather than producing confidently wrong trees. Only 2% of branches have strong support (≥95) and conflict with the reference. Once difficulty is controlled for, alignment accuracy no longer significantly predicts these confident errors.
4. Caveat: 22 BAliBASE families have only 4 sequences, so their tree metrics can only be 0 or 1 (visible as the bands in the figure).

Figures: `results/summary/figures/clustalo_balibase_msa_vs_tree.png`, `results/summary/figures/balibase_by_category.png`.

## Reusing for other methods (MAFFT / ARIES / FoldMason)
1. Write the alignments as aligned FASTA to `results/alignments/<method>/<dataset>/<case>.fa`, using the inputs in `data/benchmarks/<dataset>/input/` (keep the sequence names).
2. `score_msa.py <method> <dataset>`, then `run_trees.py <method> balibase`, then `eval_trees.py <method> balibase`.
3. `analyze.py` picks up every method automatically. The reference trees in `results/trees/reference/` are shared, so don't rebuild them.

## Outstanding
- **HOMSTRAD**: we still need a copy. A teammate with an existing download, or a retry of the Wayback URL above, would unblock it.
- I didn't run the official `bali_score` binary for cross-validation. The custom scorer was validated as described above.
