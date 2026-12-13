# Structure-based MSA baseline: ESMFold + FoldMason on ARIES/BAliBASE

Predict a structure for every sequence with **ESMFold**, align the structures with
**FoldMason**, and score the resulting MSAs against the BAliBASE reference
alignments using **ARIES's own SP/TC code**, so the numbers are directly
comparable to what `run_aries.py` prints.

Built for the UMIACS **Nexus** cluster (SLURM). Only one of the five stages needs
a GPU.

---

## What you get

Per family: SP and TC, plus precision / recall / F1 at both pair and column level,
full-length and on BAliBASE core blocks, plus FoldMason's own LDDT — as a table
per RV subset and a per-family CSV.

```
subset         n   recall     prec       F1     SPFN     SPFP
BB11          37    0.555    0.975    0.703    0.445    0.025
...
ALL          172    0.611    0.960    0.744    0.389    0.040
```

---

## 1. Prerequisites

```bash
# FoldMason (static binary — no conda needed)
# (there is no "-linux-x86_64" build; use -avx2, or -sse2 on CPUs without AVX2)
curl -fLO https://mmseqs.com/foldmason/foldmason-linux-avx2.tar.gz
tar xzf foldmason-linux-avx2.tar.gz        # binary at foldmason/bin/foldmason
export PATH=$PWD/foldmason/bin:$PATH       # config.sh also finds ~/foldmason/bin on its own

# ESMFold stage: torch + transformers
conda create -p /fs/nexus-scratch/$USER/envs/aries python=3.11 -y
conda activate /fs/nexus-scratch/$USER/envs/aries
pip install --no-cache-dir torch transformers accelerate biopython
```

**Do not put the env in `$HOME`.** Nexus home directories are 30 GB, anaconda
already lives there, and a torch+CUDA env (6–9 GB) plus the ESMFold checkpoint
(8.44 GB, a single `pytorch_model.bin`) will not fit alongside it. One-time, so
conda stops writing to home at all:

```bash
cat >> ~/.condarc <<EOF
envs_dirs:
  - /fs/nexus-scratch/$USER/envs
pkgs_dirs:
  - /fs/nexus-scratch/$USER/conda-pkgs
EOF
conda clean -a -y          # reclaims whatever is already in ~/anaconda3/pkgs
```

`config.sh` additionally redirects `HF_HOME`, `TORCH_HOME` and `PIP_CACHE_DIR`
onto scratch for the same reason.

### Accounts without network scratch (e.g. class accounts)

If `/fs/nexus-scratch/$USER` does not exist, `config.sh` puts `WORK` in `~/bali-work`.
That needs about 10 GB of home: 8.4 GB of ESMFold weights plus ~1 GB of structures
(`structures/` holds hard links, FoldMason's temp files go to node-local disk). Skip
the new env and the `~/.condarc` redirect above, and reuse an env that already has
torch + transformers:

```bash
export CONDA_ENV=$HOME/envs/STARC                # any env with torch + transformers
python -c "from transformers import EsmForProteinFolding"   # inside that env
pip install --no-cache-dir biopython
export PARTITION=class ACCOUNT=class QOS=default
export FOLD_THROTTLE=4 FM_CPUS=4                 # 4 GPUs per partition; 4 CPUs per job
```

If another job of yours is using most of the partition's 32 CPUs, also set
`FOLD_CPUS=1 FM_THROTTLE=<free CPUs / FM_CPUS>`.

## 2. Layout

Scripts and the ARIES clone are tiny (52 KB and 98 MB) and belong in `$HOME`;
everything large goes to scratch.

```
~/ARIES/                       git clone https://github.com/Singh-Lab/ARIES
~/bali-struct/                 these scripts
├── esmfold_fold.py
├── score_structural_msa.py
├── pr_metrics.py
├── foldmason_all.sh           optional: serial, no SLURM
└── slurm/
    ├── config.sh              <-- edit the top block
    ├── submit_all.sh
    └── 01..05_*.sbatch
```

The scorer imports `msa_tools` and `scoring` from the ARIES repo, so it must run
with the repo as the working directory — `05_score.sbatch` does `cd $ARIES_DIR`
for you.

## 3. Run it

```bash
cd ~/bali-struct/slurm
vi config.sh                   # set ARIES_DIR, WORK, CONDA_ENV
./submit_all.sh
```

That submits all five stages chained with SLURM dependencies. Watch with
`squeue -u $USER`; logs land in `$WORK/logs`.

Before committing to the full run, smoke-test one GPU shard:

```bash
sbatch --partition=scavenger --account=scavenger --qos=scavenger \
       --gres=gpu:rtxa5000:1 --time=01:00:00 --array=0-0 \
       --export=ALL,NSHARDS=16 02_fold.sbatch
```

Also worth running once: `show_partitions`, `show_qos`, `show_partition_qos` —
if you are in a lab partition (`cml`, `vulcan`, `clip`, …) you may have better
GPUs available than `tron`.

### Partition choice

| | scavenger (default) | tron |
|---|---|---|
| flags | `--partition=scavenger --account=scavenger --qos=scavenger` | `--partition=tron --account=nexus --qos=default` |
| concurrency | ~11% of the partition | 4 GPUs total across all your jobs |
| preemption | yes — hence `--requeue` | no |
| throttle | `FOLD_THROTTLE=8` | `FOLD_THROTTLE=4` |

Scavenger is the right default here: every finished structure is cached by
sequence hash and written rename-after-write, so preemption costs at most one
in-flight sequence.

```bash
PARTITION=tron ACCOUNT=nexus QOS=default FOLD_THROTTLE=4 ./submit_all.sh
```

## 4. The five stages

| # | Script | Resource | Reads | Writes |
|---|---|---|---|---|
| 1 | `01_plan_prefetch.sbatch` | CPU | `datasets/BAliBASE/inputs` | `todo.tsv`, `families.tsv`, `skipped_too_long.tsv`, HF weights |
| 2 | `02_fold.sbatch` | **GPU array** | `todo.tsv` | `cache/<sha1>.pdb` |
| 3 | `03_assemble.sbatch` | CPU | `cache/` | `structures/<FAM>/<HEADER>.pdb` |
| 4 | `04_foldmason.sbatch` | CPU array | `structures/` | `msa/<FAM>_aa.fa`, `_3di.fa`, `lddt/<FAM>.txt` |
| 5 | `05_score.sbatch` | CPU | `msa/`, refs, xml | `foldmason_scores.csv` |

On the comparable subset this is **172 families / 3,082 unique sequences**
(4,729 sequence instances deduplicated), roughly 4–10 GPU-hours total.

**Why `cache/` is named by SHA-1 of the sequence:** BAliBASE reuses sequences
across families, so content-addressing deduplicates them, lets two array shards
never collide on a filename, and makes every stage resumable. Stage 3 then
hard-links each cache entry to `structures/<FAM>/<HEADER>.pdb`, because FoldMason
takes each alignment row's name from the *filename stem* — that stem must equal
the FASTA header or the MSA cannot be mapped back to the reference.

Per-residue pLDDT is in the B-factor column of each cached PDB:

```bash
awk '$1=="ATOM" && $3=="CA" {s+=$(NF-1); n++} END {printf "%.1f\n", s/n}' $WORK/cache/<sha1>.pdb
```

## 5. Reading the output

`$WORK/foldmason_scores.csv` has one row per family. Interpreting it:

- **SP** (`sp`) is ARIES's sum-of-pairs score. It divides correct pairs by
  *reference* pairs, so **SP is recall** — identical to `sp_rec` by construction
  (`--check-metrics` asserts this per family).
- **precision** (`sp_prec`) divides by *predicted* pairs — the "modeler score".
  SP alone cannot see over-alignment: an aligner that crushes residues into too
  few columns recovers many reference pairs while inventing many wrong ones.
  Precision is what separates "missed homology" from "asserted false homology".
- **SPFN / SPFP** = 1 − recall / 1 − precision, the FastSP names.
- **TC** (`tc`) is column recall: fraction of reference columns reproduced
  exactly. All-or-nothing per column, so always much lower than SP.
- **core_\*** are the same metrics restricted to BAliBASE core blocks via
  `scoring.load_core_domain` + `project_to_domain`. **These are the headline
  BAliBASE numbers** — core blocks are where the structural reference is
  trustworthy.
- **lddt** is FoldMason's reference-free score. Useful as a covariate (low LDDT +
  low SP points at the ESMFold predictions; high LDDT + low SP means a confident
  alignment that disagrees with BAliBASE) and available even on the 46 families
  too long for ARIES. Do **not** report it as accuracy: `refinemsa` optimises
  LDDT, so it is the aligner's own objective.

Subset rows are means of per-family ratios (macro-averaging, matching ARIES), so
the F1 column is the mean of per-family F1s, **not** the F1 of the averaged
precision and recall. For micro-averaging, `pr_metrics.sp_counts()` and
`tc_counts()` expose the raw numerators and denominators.

**The RV subsets are the interesting cut**, not the ALL row: RV11 is <20% identity,
RV12 20–40%, RV20 has an orphan sequence, RV30 divergent subfamilies, RV40 long
terminal extensions, RV50 long internal insertions. If structure-based alignment
beats sequence-based alignment anywhere it should be RV11/RV12, so the question
to ask of your table is whether the gap against ARIES *widens as identity drops*.

## 6. Verifying the harness

```bash
cd ~/ARIES
python ~/bali-struct/score_structural_msa.py \
    --inputs datasets/BAliBASE/inputs --refs datasets/BAliBASE/reference_outputs \
    --xml datasets/BAliBASE/xml --selftest --check-metrics
```

Feeding the references back as predictions must give **1.000 everywhere across
172 families**. `--check-metrics` additionally asserts that the recall computed by
`pr_metrics.py` equals ARIES's `multiple_sp_score` / `multiple_tc_score` to 1e-12.

Two silent-failure modes this guards, both handled in the scorer:

1. **Row order.** FoldMason emits rows in guide-tree order, but
   `multiple_sp_score` compares `refs[i]` to `preds[i]` *positionally*. Unsorted
   rows give plausible wrong numbers, not an error. (`multiple_tc_score` calls
   `reorder_by_sequences` internally and is immune — so TC looks fine while SP is
   garbage.)
2. **Residue identity.** `pairwise_sp_score` asserts
   `ungapped(ref) == ungapped(pred)`. FoldMason reads residues from the PDB, and
   the inputs contain 466 X, 84 B and 110 Z, which can come back as `X`/`UNK` and
   abort scoring. The scorer keeps the aligner's gap layout and re-threads the
   original residues, failing loudly only if lengths disagree.

## 7. Troubleshooting

| Symptom | Where to look | Fix |
|---|---|---|
| Families missing structures | `$WORK/incomplete.tsv` | rerun stage 2, then 3 |
| CUDA OOM | `$WORK/oom.shard*.tsv` (sequence + length) | `GPU_TYPE=rtxa6000` (48 GB) or `CHUNK_SIZE=32` |
| Scorer skips families | trailing "not scored" list | reason is printed per family |
| `lddt` column empty | scorer's LDDT warnings | rerun stage 4 with `WANT_LDDT=1`; if the file exists but has no number, adjust `read_lddt()` |
| Disk full mid-run | `df -h ~`, `df -h /fs/nexus-scratch/$USER` | check `HF_HOME` really points at scratch |
| conda activate fails in job | stage logs | `CONDA_ENV` accepts a full prefix path |

## 8. Tunables (`config.sh` or environment)

| Variable | Default | Notes |
|---|---|---|
| `GPU_TYPE` | `rtxa5000` | 24 GB. ESMFold wants 16–24 GB; `rtx2080ti` (11 GB) will OOM |
| `CHUNK_SIZE` | `64` | ESMFold trunk chunking; lower = less memory, slower |
| `FOLD_SHARDS` | `16` | array tasks over the unique-sequence list |
| `FOLD_THROTTLE` | `8` | concurrent tasks; use 4 on `tron` |
| `WANT_LDDT` | `1` | set 0 to skip the extra `createdb` pass |
| `--max-len` | `1022` | matches ARIES's filter; raising it breaks comparability |

## 9. Known caveats

- `msa2lddt`'s stdout format is undocumented, so `read_lddt()` parses leniently
  (last float on the last line mentioning LDDT). Check the first family's
  `lddt/*.txt` once and adjust if needed; raw stdout is always saved.
- BAliBASE reference alignments are themselves structure-derived, so a
  structure-based aligner is partly being scored against its own kind of
  evidence. Worth a footnote when comparing against ARIES.
- Only 1,063 of 6,222 input headers are PDB-like (`1j46_A`), concentrated in
  RV11/RV12, so running FoldMason on *experimental* structures instead of
  predictions is a subset experiment, not a replacement.
- ESMFold predicts a single chain per sequence with no MSA input; quality on
  the shortest and most divergent sequences is the weakest link in the pipeline,
  which is why pLDDT and LDDT are worth recording as covariates.

## Other datasets: HOMSTRAD and QuanTest2

`DATASET` selects the inputs; each dataset gets its own WORK folder (`<WORK>_homstrad`,
`<WORK>_quantest2`) and all share the ESMFold weights already in `<WORK>/hf`.

```bash
source ~/bali-struct/config.sh            # your CONDA_ENV / PARTITION / WORK exports
cd ~/bali-struct/slurm
DATASET=homstrad  ./submit_all.sh         # stages 1-4 (ARIES HOMSTRAD inputs)
DATASET=quantest2 ./submit_all.sh         # needs ~/quantest2/input (see foldmason_trees/README.md)
```
- Input sequences are cleaned before folding: `*`, `/`, `-`, `.` are dropped (HOMSTRAD's PIR
  terminators and chain breaks). Headers that are not safe file names (HOMSTRAD's `P1;1bif`) are
  stored as `s00001.pdb`, ...; `rename_msa.py` restores the headers in FoldMason's output.
- **QuanTest2** (151 families x 1,000 sequences, 25.4 M residues) is too big to keep every
  structure in a 30 GB home folder (~15 GB of PDB files). `02q_fold_align.sbatch` folds a family
  onto node-local disk, runs FoldMason there and keeps only the alignments and LDDT. It runs as
  `QT2_WORKERS` (4) GPU tasks, task t taking families t, t+4, ...; a task about to run out of time
  submits a fresh copy of itself for the rest. Test first with
  `DATASET=quantest2 QT2_MAX_FAMS=1 ./submit_all.sh` (one family per task).
  At BAliBASE's measured rate this is roughly 190-340 GPU hours (2-3.5 days on the class
  partition's 4 GPUs); a resubmission skips families already aligned.
- **QuanTest2 subset (the default).** `QT2_MAX_SEQS=250` folds only the first 250 sequences of
  each case. `submit_all.sh` writes them with `subsample_fasta.py` to `<QT2_INPUTS>_first250/`
  (records copied unchanged, in input order); the 3 reference sequences, the only rows scored, are
  always kept: one that comes after record 250 takes the place of the last other record, and
  `subsample.tsv` there lists such swaps. Results go to `<WORK>_quantest2_first250/`. Estimated
  ~30-55 GPU hours (about half a day on 4 GPUs), from the BAliBASE/HOMSTRAD fold logs.
  `QT2_MAX_SEQS=0` runs all 1,000; set it the same way for foldmason_trees.
- Every array task counts toward the QoS limit on submitted jobs, so stage 4 (FoldMason) also runs
  as a few workers (`FM_WORKERS`, 4), not one task per family. `./submit_all.sh foldmason [JOBID]`
  submits stage 4 alone, after JOBID if given.
- Stage 5 (the ARIES scorer) runs for BAliBASE only; score every dataset with `foldmason_trees`.
