#!/usr/bin/env python
"""Infer maximum-likelihood trees with IQ-TREE for every alignment of a method/dataset.

    usage: run_trees.py <method> <dataset> [--jobs N] [--threads T]
    method 'reference' uses the benchmark reference alignments (-> reference trees).

Fixed settings for every method (proposal: keep tree-building settings identical across aligners):
    model   LG+G4                (LG as proposed; 4-category discrete gamma rate variation)
    support UFBoot2, 1000 reps   (-B 1000), fixed seed
Output: results/trees/<method>/<dataset>/<case>.treefile (+ .iqtree log)
"""
import argparse
import os
import shutil
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
IQTREE = os.environ.get("IQTREE", str(Path.home() / "miniconda3/envs/msa702/bin/iqtree3"))
MODEL, BOOT, SEED = "LG+G4", 1000, 12345


def aln_path(method, dataset, case):
    if method == "reference":
        return ROOT / "data/benchmarks" / dataset / "ref" / f"{case}.fa"
    return ROOT / "results/alignments" / method / dataset / f"{case}.fa"


def run(method, dataset, case, threads):
    out = ROOT / "results/trees" / method / dataset
    prefix = out / case
    if (out / f"{case}.treefile").exists():
        return case, "cached"
    work = out / "work" / case
    work.mkdir(parents=True, exist_ok=True)
    cmd = [IQTREE, "-s", str(aln_path(method, dataset, case)), "-m", MODEL, "-B", str(BOOT),
           "-T", str(threads), "-seed", str(SEED), "--prefix", str(work / case), "-quiet", "-redo"]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0 or not (work / f"{case}.treefile").exists():
        return case, f"FAILED: {p.stderr.strip()[-300:]}"
    for ext in ("treefile", "iqtree"):
        shutil.move(work / f"{case}.{ext}", out / f"{case}.{ext}")
    shutil.rmtree(work)
    return case, "ok"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("method")
    ap.add_argument("dataset")
    ap.add_argument("--jobs", type=int, default=14)
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--min-taxa", type=int, default=4,
                    help="skip families with fewer sequences (<4 has a single unrooted topology)")
    a = ap.parse_args()
    cases = sorted(p.stem for p in (ROOT / "data/benchmarks" / a.dataset / "ref").glob("*.fa"))
    cases = [c for c in cases if aln_path(a.method, a.dataset, c).exists()]
    nseq = lambda c: sum(1 for l in open(aln_path(a.method, a.dataset, c)) if l.startswith(">"))
    small = [c for c in cases if nseq(c) < a.min_taxa]
    cases = [c for c in cases if c not in set(small)]
    if small:
        print(f"skipping {len(small)} families with < {a.min_taxa} sequences")
    (ROOT / "results/trees" / a.method / a.dataset).mkdir(parents=True, exist_ok=True)
    fails = 0
    with ProcessPoolExecutor(a.jobs) as ex:
        futs = [ex.submit(run, a.method, a.dataset, c, a.threads) for c in cases]
        for i, f in enumerate(as_completed(futs), 1):
            case, status = f.result()
            if status.startswith("FAILED"):
                fails += 1
                print(f"[{i}/{len(cases)}] {case}: {status}", file=sys.stderr, flush=True)
            elif i % 20 == 0 or i == len(cases):
                print(f"[{i}/{len(cases)}] done", flush=True)
    print(f"{a.method}/{a.dataset}: {len(cases) - fails} trees, {fails} failures")


if __name__ == "__main__":
    main()
