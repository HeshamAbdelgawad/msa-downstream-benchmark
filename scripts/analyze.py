#!/usr/bin/env python
"""Summarize MSA accuracy and phylogenetic accuracy, and relate the two.

    usage: analyze.py [--methods clustalo ...]   (default: every method with score files)
    writes results/summary/*.tsv and results/summary/figures/*.png
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/summary"
MSA_M = ["SP", "Modeler", "TC", "SP_core", "TC_core"]
TREE_M = ["nRF", "quartet_agreement", "frac_supported", "frac_supported_true", "frac_supported_false"]


def load(kind, methods):
    fs = sorted((ROOT / "results" / kind).glob("*.tsv"))
    df = pd.concat([pd.read_csv(f, sep="\t") for f in fs], ignore_index=True) if fs else pd.DataFrame()
    if methods and len(df):
        df = df[df.method.isin(methods)]
    return df


def partial_spearman(x, y, covars):
    """Spearman partial correlation: Pearson on residuals of rank-transformed variables."""
    r = lambda v: stats.rankdata(v)
    X = np.column_stack([np.ones(len(x))] + [r(c) for c in covars])
    res = lambda v: r(v) - X @ np.linalg.lstsq(X, r(v), rcond=None)[0]
    rho, p = stats.pearsonr(res(x), res(y))
    return rho, p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--methods", nargs="*")
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "figures").mkdir(exist_ok=True)
    msa, tree = load("msa_scores", a.methods), load("tree_scores", a.methods)

    # 1. MSA accuracy per method x dataset (and BAliBASE category)
    cat = pd.read_csv(ROOT / "data/benchmarks/balibase/category.tsv", sep="\t")
    msa = msa.merge(cat, on="case", how="left")
    msa["category"] = msa["category"].fillna(msa["dataset"])
    agg = lambda d, keys, ms: d.groupby(keys)[[m for m in ms if m in d]].agg("mean").round(4)
    t1 = agg(msa, ["method", "dataset"], MSA_M)
    t1.insert(0, "n", msa.groupby(["method", "dataset"]).size())
    t1.to_csv(OUT / "msa_accuracy.tsv", sep="\t")
    t1b = agg(msa[msa.dataset == "balibase"], ["method", "category"], MSA_M)
    t1b.to_csv(OUT / "msa_accuracy_balibase_by_category.tsv", sep="\t")
    print("== MSA accuracy (mean over cases)\n", t1.to_string(), "\n\n", t1b.to_string(), sep="")

    if not len(tree):
        return
    # 2. Tree accuracy per method x dataset
    t2 = agg(tree, ["method", "dataset"], TREE_M + ["mean_support"])
    t2.insert(0, "n", tree.groupby(["method", "dataset"]).size())
    t2.to_csv(OUT / "tree_accuracy.tsv", sep="\t")
    print("\n== Tree accuracy vs reference-alignment tree\n", t2.to_string(), sep="")

    # 3. Does alignment accuracy predict tree accuracy? (across families, per method x dataset)
    m = msa.merge(tree, on=["method", "dataset", "case"])
    m.to_csv(OUT / "merged_case_level.tsv", sep="\t", index=False, float_format="%.4f")
    rows = []
    for (meth, ds), d in m.groupby(["method", "dataset"]):
        for xm in [x for x in MSA_M if x in d and d[x].notna().all()]:
            for ym in TREE_M:
                rho, p = stats.spearmanr(d[xm], d[ym])
                prho, pp = partial_spearman(d[xm].values, d[ym].values, [d.ref_pid.values, d.ntaxa.values])
                rows.append({"method": meth, "dataset": ds, "msa_metric": xm, "tree_metric": ym, "n": len(d),
                             "spearman_rho": rho, "p": p, "partial_rho|pid,ntaxa": prho, "partial_p": pp})
    corr = pd.DataFrame(rows)
    corr.to_csv(OUT / "msa_vs_tree_correlation.tsv", sep="\t", index=False, float_format="%.4g")
    show = corr[corr.msa_metric.isin(["SP", "TC"]) & corr.tree_metric.isin(["nRF", "quartet_agreement", "frac_supported_false"])]
    print("\n== Spearman correlation across families: MSA accuracy vs tree accuracy\n",
          show.round(4).to_string(index=False), sep="")

    # 4. Figures
    for (meth, ds), d in m.groupby(["method", "dataset"]):
        fig, axes = plt.subplots(1, 3, figsize=(13, 4), constrained_layout=True)
        for ax, (xm, ym) in zip(axes, [("SP", "nRF"), ("TC", "nRF"), ("SP", "quartet_agreement")]):
            sc = ax.scatter(d[xm], d[ym], c=d.ref_pid, cmap="viridis", s=18, alpha=.8)
            rho, p = stats.spearmanr(d[xm], d[ym])
            ax.set(xlabel=f"{xm} (alignment accuracy)", ylabel=ym, title=f"Spearman ρ={rho:.2f} (p={p:.1e})")
        fig.colorbar(sc, ax=axes, label="reference % identity")
        fig.suptitle(f"{meth} on {ds}: alignment accuracy vs. tree error (n={len(d)} families)")
        fig.savefig(OUT / "figures" / f"{meth}_{ds}_msa_vs_tree.png", dpi=150)
        plt.close(fig)
    if "category" in m:
        d = m[m.dataset == "balibase"]
        if len(d):
            fig, ax = plt.subplots(1, 2, figsize=(11, 4), constrained_layout=True)
            for k, col in enumerate(["TC_core", "nRF"]):
                g = [d[d.category == c][col].values for c in sorted(d.category.unique())]
                ax[k].boxplot(g, tick_labels=sorted(d.category.unique()))
                ax[k].set(title=f"{col} by BAliBASE category", ylabel=col)
            fig.savefig(OUT / "figures" / "balibase_by_category.png", dpi=150)
            plt.close(fig)
    print(f"\nwrote tables and figures to {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
