# ARIES alignments and preliminary downstream evaluation

This folder contains Grayden's existing ARIES outputs. The alignments and saved evaluation results are copied unchanged from the ARIES handoff; no alignments or metrics were recomputed for this upload.

## Files

| Location | Contents |
| --- | --- |
| `alignments/BAliBASE/*.fasta` | 172 ARIES MSAs; these are the files to use for downstream prediction |
| `alignments/HOMSTRAD/*.fasta` | All 571 ARIES MSAs |
| `trees/{BAliBASE,HOMSTRAD}/` | 172 BAliBASE and 133 HOMSTRAD estimated trees, reports, logs, and recorded IQ-TREE commands |
| `reference_trees/{BAliBASE,HOMSTRAD}/` | Corresponding 305 trees inferred from curated reference alignments, plus reports and logs |
| `datasets/<dataset>/reference_alignments/` | Original curated reference alignments (218 BAliBASE; 571 HOMSTRAD) |
| `datasets/<dataset>/reference_alignments_iqtree/` | Prepared reference inputs for the 305 evaluated families |
| `tree_inputs/HOMSTRAD/igV.fasta` | Copy of the ARIES igV alignment with one `/` replaced by `-`, used for tree inference |
| `scores/alignment/aries-summary.csv` | Previously reported aggregate SP/TC scores, including QuanTest2 |
| `scores/tree/` | Original per-family tree metrics, summary, errors, methods, and provenance |
| `metadata/` | Retained/excluded family lists, original alignment audit, reference preprocessing record, and checksums |
| `scripts/evaluate_aries_trees.py` | Evaluation script adapted only to the reference-tree folder location in this package |
| `scripts/original/` | Original evaluation script, cluster submission scripts, and original manifests |
| `reference_tree_families.tsv` | Three-column manifest: dataset, family, estimated tree path relative to this folder |

## Coverage and preprocessing

- BAliBASE: 172 of 218 MSAs were generated; 46 families exceeded the configured 1,022-residue input limit. Exclusion lists are in `metadata/`.
- HOMSTRAD: all 571 MSAs are included. Tree evaluation covers 133 families with at least four sequences. The remaining 351 two-sequence families were rejected by IQ-TREE, and 87 three-sequence families were rejected by the bootstrap procedure. They remain available as MSAs.
- HOMSTRAD reference sequences were verified to match the ARIES sequences after ignoring a terminal `*`. Prepared reference inputs replace terminal markers with gaps, preserving alignment columns. See `metadata/reference_preprocessing.tsv`.
- The original ARIES igV alignment retains its `/`. The tree-input copy replaces it with a gap; its estimated tree has the prefix `igV_slash_as_gap` and is listed explicitly in the manifest.
- QuanTest2 aggregate SP/TC results are included. QuanTest2 MSAs and trees were not present in the uploaded handoff and are not included here. Its retained-family list does not imply those files are bundled. Do not infer a first-250-sequence selection from this package.

## Preliminary tree results

| Dataset | Tree pairs | Mean normalized RF | Mean quartet agreement | Mean strong-branch fraction |
| --- | ---: | ---: | ---: | ---: |
| BAliBASE | 172 | 0.339 | 0.813 | 0.263 |
| HOMSTRAD | 133 | 0.159 | 0.885 | 0.344 |

These compare ARIES ML trees with ML trees inferred from curated alignments, not known evolutionary ground truth. Strong-branch fraction is the fraction of ARIES internal branches with ultrafast bootstrap support at least 95. Dataset summaries average across families.

**The BAliBASE references here are not MAMMLE topologies.** The MAFFT folder uses different BAliBASE references and inference settings. These results must be harmonized before drawing a method-ranking conclusion or combining them with the shared summary tables. The saved aggregate SP/TC CSV is not a substitute for per-family MSA scores and does not establish identical scoring conventions across methods.

## Tree inference and evaluation code

The ARIES tree command was IQ-TREE 2.4.0 with `-st AA -m LG -B 1000 -bnni -seed 123`, generally with four CPU threads. BAliBASE BB11032 and HOMSTRAD actin and ndk were retried successfully with one thread following crashes. Reference trees used one thread. Saved commands and reports record the runs.

To repeat the metric calculation, use an environment with Python, DendroPy (the original run used 5.1.3), and the tqDist `quartet_dist` executable on PATH. From this `aries/` folder:

```bash
python scripts/evaluate_aries_trees.py --limit 1 --outdir evaluation_check
python scripts/evaluate_aries_trees.py --outdir evaluation_recomputed
```

Each output directory must be new or empty. The evaluator runs toy-tree checks, requires matching taxon sets, and reports any family errors. It computes normalized unrooted RF, quartet agreement (including both-unresolved quartets), and the ARIES strong-branch fraction. Definitions are also in `scores/tree/methods.txt`.

Original cluster scripts have machine-specific paths; they are historical records, not ready-to-submit jobs for this repository. The original ARIES alignment-generation command and full run logs were not in the uploaded tree handoff. No new alignment-generation script has been invented here.

The saved `scores/tree/per_family.csv` and provenance retain historical paths and hashes. The updated manifest and evaluator use the package layout; tree and alignment bytes are unchanged. `metadata/package_file_manifest.csv` maps original handoff files to the new paths and records SHA-256 hashes.
