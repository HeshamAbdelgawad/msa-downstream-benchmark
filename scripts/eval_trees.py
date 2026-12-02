#!/usr/bin/env python
"""Compare trees inferred from a method's alignments with the reference trees.

    usage: eval_trees.py <method> <dataset> [--ref-method reference] [--threshold 95]
    reads  results/trees/<method>/<dataset>/<case>.treefile
           results/trees/<ref-method>/<dataset>/<case>.treefile
    writes results/tree_scores/<method>_<dataset>.tsv

Reference tree = ML tree inferred (same IQ-TREE settings) from the benchmark's structure-based
reference alignment, so differences isolate the effect of the alignment.

Metrics (unrooted, identical leaf sets):
    nRF                   Robinson-Foulds distance / 2(n-3)                      (lower = closer)
    quartet_agreement     1 - normalized quartet distance (tqDist)               (higher = closer)
    frac_supported        internal branches with UFBoot >= threshold / (n-3)
    frac_supported_true   supported branches also present in the reference tree / (n-3)
    frac_supported_false  supported branches absent from the reference tree / (n-3)
    mean_support          mean UFBoot over internal branches
"""
import argparse
import os
import subprocess
import sys
from pathlib import Path

import dendropy

ROOT = Path(__file__).resolve().parents[1]
QDIST = os.environ.get("QUARTET_DIST", str(Path.home() / "miniconda3/envs/msa702/bin/quartet_dist"))


def splits(path):
    """Return (leaf names, {canonical split: support}) for the non-trivial bipartitions of a tree."""
    t = dendropy.Tree.get(path=str(path), schema="newick", preserve_underscores=True,
                          rooting="force-unrooted")
    leaves = frozenset(l.taxon.label for l in t.leaf_node_iter())
    anchor = min(leaves)
    out = {}
    for node in t.postorder_node_iter():
        node.below = (frozenset([node.taxon.label]) if node.is_leaf()
                      else frozenset().union(*(c.below for c in node.child_nodes())))
        if node.is_leaf() or node.parent_node is None:
            continue
        side = node.below
        if len(side) < 2 or len(leaves) - len(side) < 2:
            continue
        canon = side if anchor not in side else leaves - side
        sup = float(node.label) if node.label not in (None, "") else float("nan")
        out[canon] = sup
    return leaves, out


def quartet_agreement(t1, t2):
    p = subprocess.run([QDIST, "-v", str(t1), str(t2)], capture_output=True, text=True, check=True)
    f = p.stdout.split()
    return 1.0 - float(f[3])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("method")
    ap.add_argument("dataset")
    ap.add_argument("--ref-method", default="reference")
    ap.add_argument("--threshold", type=float, default=95.0)
    a = ap.parse_args()
    tdir = ROOT / "results/trees" / a.method / a.dataset
    rdir = ROOT / "results/trees" / a.ref_method / a.dataset
    rows = []
    for tf in sorted(tdir.glob("*.treefile")):
        case = tf.stem
        rf_ = rdir / f"{case}.treefile"
        if not rf_.exists():
            print(f"[warn] no reference tree for {case}", file=sys.stderr)
            continue
        L1, S = splits(tf)
        L2, Sref = splits(rf_)
        if L1 != L2:
            print(f"[warn] {case}: leaf sets differ, skipped", file=sys.stderr)
            continue
        n = len(L1)
        if n < 4:
            continue
        denom = n - 3
        rf = len(set(S) ^ set(Sref))
        sup = {s: v for s, v in S.items() if v >= a.threshold}
        sup_true = sum(1 for s in sup if s in Sref)
        vals = [v for v in S.values() if v == v]
        rows.append({
            "method": a.method, "dataset": a.dataset, "case": case, "ntaxa": n,
            "RF": rf, "nRF": rf / (2 * denom),
            "quartet_agreement": quartet_agreement(tf, rf_),
            "frac_supported": len(sup) / denom,
            "frac_supported_true": sup_true / denom,
            "frac_supported_false": (len(sup) - sup_true) / denom,
            "mean_support": sum(vals) / len(vals) if vals else float("nan"),
        })
    import pandas as pd
    df = pd.DataFrame(rows)
    out = ROOT / "results/tree_scores" / f"{a.method}_{a.dataset}.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, sep="\t", index=False, float_format="%.4f")
    print(f"{a.method}/{a.dataset}: {len(df)} trees -> {out.relative_to(ROOT)} (support threshold {a.threshold:g})")
    print(df[["nRF", "quartet_agreement", "frac_supported", "frac_supported_true",
              "frac_supported_false", "mean_support"]].mean().round(4).to_string())


if __name__ == "__main__":
    main()
