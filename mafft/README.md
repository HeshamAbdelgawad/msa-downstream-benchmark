# MAFFT: alignment accuracy and downstream phylogeny

This folder examines the project question: **Does improved multiple sequence alignment (MSA) accuracy translate into better downstream phylogenetic results?** It contains MAFFT alignments and their evaluations on BAliBASE and HOMSTRAD only. Across families within each dataset, higher alignment scores are associated with lower tree errors. This is a descriptive association within MAFFT, not an experiment establishing the effect of improving an alignment or a comparison with other alignment methods.

## Directory guide

| Location | Contents |
| --- | --- |
| [alignments/](alignments/) | MAFFT aligned FASTA files in `BAliBASE/` and `HOMSTRAD/`. |
| [trees/](trees/) | IQ-TREE runs on MAFFT alignments: ML `.treefile`, bootstrap `.ufboot`, reports, checkpoints and logs. |
| [scores/alignment/](scores/alignment/) | Original [MSA metrics](scores/alignment/msa_metrics.csv) and [issues](scores/alignment/msa_issues.csv). |
| [scores/tree/](scores/tree/) | Original [tree metrics](scores/tree/tree_metrics.csv) and [issues](scores/tree/tree_issues.csv). |
| [datasets/](datasets/) | Per dataset: bundled `inputs/`, original `reference_alignments/` (FASTA despite `.aln` extension), and prepared `reference_alignments_iqtree/`. |
| [reference_trees/](reference_trees/) | Per dataset: comparison `topologies/` and reference-alignment `iqtree_runs/`, including bootstrap replicates. |
| [scores/summary/](scores/summary/) | Regenerated summary statistics, correlations, joined scores, coverage, audit, inventory and input hashes. |

The parent project's README describes a different experimental arm. The methods below were established by inspecting original evaluation scripts and metadata in the neighboring `msa-project` archive, together with the logs retained here. Evaluation scripts and provenance snapshots are not bundled in this folder.

## Methods and provenance

### Sources and software

The inputs and reference alignments are byte-identical to those bundled in the ARIES repository checkout, and the four raw score/issue CSVs match the original MAFFT evaluation outputs. ARIES is a **data source here**, not an evaluated alignment method. Repository revisions recorded in the source archive were:

| Component | Evidence |
| --- | --- |
| BAliBASE/HOMSTRAD inputs and reference alignments | `Singh-Lab/ARIES`, commit `891571bd9d2e435d25c98d7694511f954b6866f7`; original paths `datasets/{BAliBASE,HOMSTRAD}/{inputs,reference_outputs}/`. |
| BAliBASE reference topologies | `ali-nayeem/mammle`, commit `22230f5e2d7a3d3b3fe0ac52efa6a29fd7dbe3bd`; `dataset/bb3/reference/**/<family>.msf_tfa_tt1`, copied to `.nwk`. |
| MAFFT | Experiment label `MAFFT-auto` (intended automatic strategy selection). The original MAFFT invocation, exact flags beyond that intended setting, thread count and software version were **not recovered** from the available scripts, logs or metadata. No complete MAFFT command is asserted here. |
| IQ-TREE | **3.1.4**, Linux x86 64-bit, build dated September 29, 2026, recorded consistently in all 702 evaluated-family estimated/reference run logs. |
| FastSP | `smirarab/FastSP`, commit `146c4096d2ec96c1227188b3aed18d09440bf4c9`; the inspected source declares **1.7.1**. A separate run-time version banner was not retained in the scoring output inspected. |
| Java used for scoring | OpenJDK **17.0.21.1**, recorded in the source archive's scoring-job stderr. |

The inspected MAMMLE upstream README describes its reference-tree procedure as RAxML 8.2.11 with `-f a -m PROTGAMMAAUTO -p 1234 -x 1234 -#100` (plus input, output and thread arguments). This is upstream documentation, not a recovered per-family RAxML run log. Its example MAFFT command/version is also not evidence of the MAFFT invocation used for this folder. The bundled BAliBASE families cover RV11, RV12, RV20, RV30, RV40 and RV50; an independent HOMSTRAD release/download date is not recorded here.

### Alignment scoring and preprocessing

The original MSA evaluation script reads aligned FASTA, rejects duplicate IDs and unequal aligned lengths, and verifies identical sequence-ID sets and ungapped residue contents between reference and estimate. It uppercases sequences and replaces each `.`, `/` and `*` with `-`, preserving alignment columns. In HOMSTRAD these include chain-break (`/`) and PIR terminator (`*`) markers. The bundled references contain 2,010 `*` characters and one `/` (in `igV`), with no dots; BAliBASE references contain none of these three markers. The code nevertheless handles dots explicitly.

The bundled HOMSTRAD input for `igV` still contains `/`, whereas its MAFFT alignment does not. The exact handling of that marker before/during the original MAFFT run is not documented; after removing non-residue markers, input, reference and MAFFT residue strings agree for every family. Do not infer a particular MAFFT flag from this observation.

For FastSP, the scorer sorts original IDs and writes both normalized alignments using shared IDs `seq000001`, `seq000002`, etc., with a `sequence_ids.csv` mapping in each original scoring work directory. This remapping avoids punctuation differences between parsers; it does not change the sequence correspondence. Those per-family FastSP work directories are not bundled here. The command recovered from the script is:

```bash
java -XX:ActiveProcessorCount=1 -Xmx2g -jar <FastSP.jar> \
  -r <normalized_reference.fasta> -e <normalized_estimated.fasta>
```

Scoring uses the **whole bundled reference alignment**, with no separate BAliBASE core-block mask and no FastSP `-ml` or `-mlr` option. All three metrics are fractions in [0, 1], with higher values better:

- **SP (recall):** shared aligned residue pairs divided by reference aligned residue pairs.
- **Modeler (precision):** shared aligned residue pairs divided by estimated aligned residue pairs.
- **TC (total-column score):** correctly reproduced reference columns divided by reference columns containing at least two residues. FastSP requires the corresponding estimated column to contain the same residue set; singleton and all-gap reference columns do not enter this denominator. Whole-alignment scoring therefore does not mean dividing TC by every physical column.

### Tree inference and reference construction

The original estimated-tree submission scripts, reference/evaluation script and retained logs establish this command template:

```bash
iqtree3 -s <alignment.fasta> -st AA -m LG+G4 -B 1000 -bnni \
  -nt <threads> -seed 12345 -pre <output_prefix>
```

Thus inference used an amino-acid model, LG with four gamma rate categories, 1,000 ultrafast bootstrap replicates, bootstrap NNI optimization (`-bnni`) and seed 12345. The recorded executable was `/fs/nexus-scratch/mahseh/software/iqtree-bioconda/bin/iqtree3`. Evaluated BAliBASE MAFFT runs used 4 threads for 207 families, 8 for 5, and 32 for 6; all 133 HOMSTRAD MAFFT runs and all 351 reference-alignment runs used 4 threads. Example actual command records are [BAliBASE estimated](trees/BAliBASE/BB11001.log), [BAliBASE reference](reference_trees/BAliBASE/iqtree_runs/BB11001.log) and [HOMSTRAD estimated](trees/HOMSTRAD/ABC_tran.log).

Reference-alignment IQ-TREE copies use the same uppercasing and column-preserving `./*` → `-` normalization. Original FASTA IDs are retained in these copies. IQ-TREE sanitizes punctuation in tree labels, for example `P1;1b0ua` → `P1_1b0ua` in HOMSTRAD, as recorded in its logs. Evaluation checks identical estimated/reference/bootstrap tree taxon sets and their agreement in count with the alignment.

- **BAliBASE:** comparisons use the existing MAMMLE topologies in [topologies/](reference_trees/BAliBASE/topologies/). IQ-TREE runs on the reference alignments supply bootstrap replicates used to assign weights to splits of those existing topologies. The newly inferred IQ-TREE ML topology is **not substituted** for the MAMMLE topology.
- **HOMSTRAD:** comparisons use the IQ-TREE ML trees inferred from normalized reference alignments, copied into [topologies/](reference_trees/HOMSTRAD/topologies/). Their reference-alignment bootstrap replicates supply split weights.

Both types of reference tree are **estimated benchmarks, not known evolutionary truth**.

### Tree metrics

The inspected tree-evaluation implementation compares nontrivial **unrooted bipartitions**, canonicalized independently of root placement. Let `R` and `E` be reference and estimated split sets, `FN = |R − E|`, and `FP = |E − R|`:

```text
normalized RF = (FN + FP) / (|R| + |E|)

reference-support-weighted FN = Σ w(s), s ∈ R − E
                               ──────────────────
                               Σ w(s), s ∈ R
```

For fully resolved unrooted trees on `n` shared taxa, `|R| + |E| = 2(n − 3)`. All 351 evaluated pairs have this split count, but the implemented denominator is the sum of the actual split counts. RF = 0 means identical unrooted topology; branch lengths and rooting are not evaluated.

Here `w(s)` is the frequency of reference split `s` among the 1,000 **reference-alignment** bootstrap trees. The implementation sums replicate counts, which gives the same ratio as frequencies. It uses no support threshold and does not use the MAFFT-tree bootstrap weights. Reference-support-weighted FN measures missing reference splits only, with no separate false-positive term. It is **not weighted RF**, and is not claimed to exactly reproduce the MAMMLE paper's metric. If total reference support is zero the weighted value is undefined; no such case occurs in these results.

## Coverage and verification

| Dataset | MSA families | Tree/paired families | Excluded (<4 sequences) | Normalized RF = 0 |
| --- | --- | --- | --- | --- |
| BAliBASE | 218 | 218 | 0 | 42/218 (19.27%) |
| HOMSTRAD | 571 | 133 | 438 | 81/133 (60.90%) |

The 438 HOMSTRAD exclusions are intentional: 351 families have two sequences and 87 have three, so they have no informative nontrivial unrooted splits. They remain in MSA scoring. There are no MSA issue rows; all 438 tree issue rows are exactly `Excluded: fewer than four sequences`, with no evaluation failures or undefined scores recorded.

The audit found no duplicate `(dataset, family)` keys in either score table or either issue table, no missing cells or nonfinite numeric scores, no out-of-range metric values, and no unexplained missing tree evaluations. All tree rows join one-to-one to MSA rows, using **both dataset and family**. The differing method labels (`mafft` versus `MAFFT-auto`) describe the same arm and are not join keys. Sequence IDs, normalized ungapped residues, alignment lengths and sequence counts match the bundled inputs/references for all 789 families. All 351 prepared reference alignments match the documented normalization.

There are 219 `.treefile` files in `trees/BAliBASE/`: 218 evaluated families plus the extra `BB11001_bioconda_test` run prefix and its sidecars. That test run has no score row and is not counted as a family. HOMSTRAD has 133 estimated trees; reference topologies and reference runs number 218 and 133 respectively. Retained evaluated-family IQ-TREE logs all contain completion markers. Historical Slurm cancellation messages in the source archive do not represent missing final evaluated-family outputs.

The tree-score verification also checked the saved split counts and reference-support-weighted FN against the retained topologies and reference bootstrap replicates, without rerunning inference. Summary statistics and all 12 correlations were independently checked against NumPy/SciPy. See [audit.csv](scores/summary/audit.csv), [file_inventory.csv](scores/summary/file_inventory.csv) and [coverage.csv](scores/summary/coverage.csv) for the saved audit outputs.

## Results by dataset

Each family has equal weight. Standard deviations below are **sample SDs** (`n − 1` denominator). IQR is the width `Q3 − Q1`, using linear interpolation at `(n − 1)p` for quartiles (Hyndman–Fan type 7). [metric_summary.csv](scores/summary/metric_summary.csv) includes Q1, Q3, full-precision results and missing/nonfinite counts. All observations are defined. MSA summaries use all scored families; HOMSTRAD tree summaries use only its 133 eligible families.

### BAliBASE

| Metric | Families | Defined n | Mean | Median | Sample SD | IQR (Q3 − Q1) |
| --- | --- | --- | --- | --- | --- | --- |
| SP | 218 | 218 | 0.7035 | 0.7497 | 0.1969 | 0.2623 |
| Modeler | 218 | 218 | 0.7153 | 0.7596 | 0.1902 | 0.2505 |
| TC | 218 | 218 | 0.2694 | 0.2183 | 0.2172 | 0.3033 |
| Normalized RF | 218 | 218 | 0.3127 | 0.2867 | 0.2643 | 0.3382 |
| Reference-support-weighted FN | 218 | 218 | 0.2184 | 0.1587 | 0.2349 | 0.2461 |

### HOMSTRAD

| Metric | Families | Defined n | Mean | Median | Sample SD | IQR (Q3 − Q1) |
| --- | --- | --- | --- | --- | --- | --- |
| SP | 571 | 571 | 0.8316 | 0.9045 | 0.1989 | 0.2196 |
| Modeler | 571 | 571 | 0.8317 | 0.8974 | 0.1949 | 0.2169 |
| TC | 571 | 571 | 0.7665 | 0.8462 | 0.2514 | 0.3318 |
| Normalized RF | 133 | 133 | 0.1827 | 0.0000 | 0.3035 | 0.2667 |
| Reference-support-weighted FN | 133 | 133 | 0.1591 | 0.0000 | 0.2883 | 0.1920 |

## Alignment–tree associations

Spearman correlations are Pearson correlations of average ranks, accounting for ties. Each metric pair uses only families with both finite measurements. There are 218 such families for every BAliBASE pair and 133 for every HOMSTRAD pair; the 438 excluded HOMSTRAD families never enter these correlations. Correlations are undefined for constant ranks or fewer than two valid pairs; none is undefined here. Negative correlations mean higher alignment scores are associated with lower tree errors.

| Dataset | MSA score | Tree error | Paired n | Spearman ρ |
| --- | --- | --- | --- | --- |
| BAliBASE | SP | Normalized RF | 218 | -0.3122 |
| BAliBASE | SP | Reference-support-weighted FN | 218 | -0.3270 |
| BAliBASE | Modeler | Normalized RF | 218 | -0.3009 |
| BAliBASE | Modeler | Reference-support-weighted FN | 218 | -0.3151 |
| BAliBASE | TC | Normalized RF | 218 | -0.4295 |
| BAliBASE | TC | Reference-support-weighted FN | 218 | -0.4080 |
| HOMSTRAD | SP | Normalized RF | 133 | -0.3538 |
| HOMSTRAD | SP | Reference-support-weighted FN | 133 | -0.3654 |
| HOMSTRAD | Modeler | Normalized RF | 133 | -0.3592 |
| HOMSTRAD | Modeler | Reference-support-weighted FN | 133 | -0.3697 |
| HOMSTRAD | TC | Normalized RF | 133 | -0.4544 |
| HOMSTRAD | TC | Reference-support-weighted FN | 133 | -0.4644 |

In BAliBASE, associations range from about −0.30 to −0.43; in HOMSTRAD, from about −0.35 to −0.46. TC has the strongest association with both tree errors in each dataset. These moderate associations are consistent with alignment quality being relevant to downstream topology, while leaving substantial family-to-family variation. They do not show that changing a particular family's alignment will improve its tree. Full-precision correlations and the exact paired observations are in [correlations.csv](scores/summary/correlations.csv) and [joined_scores.csv](scores/summary/joined_scores.csv).

## Limitations

- Reference alignments and trees are estimated benchmarks. Shared family difficulty, sequence divergence, alignment length and taxon count can affect both alignment and tree scores; these correlations do not adjust for those factors or establish causality.
- Reference construction differs: BAliBASE uses existing MAMMLE topologies with new reference-alignment bootstrap weights, whereas HOMSTRAD uses reference-alignment IQ-TREE ML topologies. Dataset averages are not a controlled comparison of tree-inference difficulty or alignment performance.
- HOMSTRAD's MSA population is dominated by families ineligible for tree evaluation; its 571-family MSA summaries and 133-family tree summaries describe different populations. There are also 22 four-sequence BAliBASE families and 40 four-sequence HOMSTRAD families, for which resolved-tree normalized RF can only be 0 or 1. Discrete scores and ties limit resolution.
- Whole-alignment BAliBASE scores are not core-block scores. These results should not be equated with publications using a separate core mask or a different weighted tree metric.
- This folder contains no results for other alignment methods. It cannot establish whether protein language model methods outperform MAFFT. No pooled cross-dataset headline or causal claim is warranted.
- The missing MAFFT invocation/version, undocumented initial handling of the `igV` slash marker, and missing standalone HOMSTRAD release metadata limit full pipeline reproducibility. Original FastSP work directories, upstream repositories and executable binaries are not bundled.

## Summary calculation procedure

The derived CSVs remain available in [scores/summary/](scores/summary/). No summary or evaluation scripts are bundled. To reproduce the numerical tables from the raw CSVs in another analysis tool:

1. Read `scores/alignment/msa_metrics.csv` and `scores/tree/tree_metrics.csv`. Check that `(dataset, family)` is unique in each table, and inspect the corresponding issue files. Keep BAliBASE and HOMSTRAD separate.
2. For each dataset and metric, give every family equal weight and calculate the number of finite observations, mean, median, sample SD (`n − 1` denominator), Q1 and Q3 using linear interpolation at `(n − 1)p`, and IQR (`Q3 − Q1`). Count missing and nonfinite values separately and omit them from these calculations without imputation.
3. Among families with defined normalized RF, count exact zeros and divide by the number of defined observations to obtain the zero-RF percentage.
4. Join the score tables one-to-one on both `dataset` and `family`. For each of the six alignment-score/tree-error pairs per dataset, retain only observations with both values finite. Calculate Spearman correlation as the Pearson correlation of average ranks, using average ranks for ties. Report the pair count and mark correlations undefined when either variable is constant or fewer than two pairs remain.
5. Compare the results with [metric_summary.csv](scores/summary/metric_summary.csv), [coverage.csv](scores/summary/coverage.csv), [correlations.csv](scores/summary/correlations.csv) and [joined_scores.csv](scores/summary/joined_scores.csv). These calculations require no MAFFT, IQ-TREE or FastSP reruns.

The saved [input_hashes.csv](scores/summary/input_hashes.csv) fingerprints the four source score/issue CSVs. The separate verification of bootstrap-derived weights described above was a read-only audit of saved trees using Biopython. NumPy/SciPy were used for independent numerical verification. Those checks are recorded here as completed validation, rather than as bundled executable workflows.
