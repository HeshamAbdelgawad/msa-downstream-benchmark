"""Step 5, figure 3: each method's structural accuracy against percent identity.

    python 5_figure3.py

Reads  accuracy.csv, made by step 4
Writes figure3.png, figure3_means.csv (the points in the figure) and figure3_tests.csv.
"""
import csv

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import wilcoxon

from helpers import write_csv

# name, colour, marker, line style
METHODS = {"reference": ("HOMSTRAD reference", "#8c8c8c", "D", "--"),
           "foldmason": ("FoldMason (experimental structures)", "#00b894", "^", "-"),
           "foldmason_esmfold": ("FoldMason (ESMFold structures)", "#00b894", "^", ":"),
           "aries": ("ARIES", "#257de0", "o", "-"),
           "clustalo": ("Clustal Omega", "#f2a600", "v", "-"),
           "mafft": ("MAFFT", "#f47230", "s", "-")}
GROUPS = {"<20": (0, 0.2), "20\u201330": (0.2, 0.3), "30\u201340": (0.3, 0.4), "40\u201350": (0.4, 0.5),
          "50\u201360": (0.5, 0.6), "\u226560": (0.6, 1.01)}


def holm(tests):
    """Add Holm-corrected p-values."""
    largest = 0
    for i, test in enumerate(sorted(tests, key=lambda t: t["p"])):
        largest = max(largest, min(1, test["p"] * (len(tests) - i)))
        test["p_holm"] = largest


rows = list(csv.DictReader(open("accuracy.csv", encoding="utf-8-sig")))
identity = np.array([float(row["identity"]) for row in rows])
accuracy = {m: np.array([float(row[m]) for row in rows]) for m in METHODS}

means, tests = [], []
for group, (low, high) in GROUPS.items():
    used = (identity >= low) & (identity < high)
    means.append({"identity": group, "families": int(used.sum())}
                 | {m: round(accuracy[m][used].mean(), 3) for m in METHODS})
    for other in METHODS:
        if other != "aries":
            gain = accuracy["aries"][used] - accuracy[other][used]
            tests.append({"identity": group, "aries_vs": other, "aries_higher": int((gain > 0).sum()),
                          "aries_lower": int((gain < 0).sum()), "mean_gain": round(gain.mean(), 4),
                          "p": wilcoxon(gain.round(4)).pvalue})
holm(tests)
write_csv("figure3_means.csv", means)
write_csv("figure3_tests.csv", tests)

figure, axes = plt.subplots(figsize=(7, 4))
for method, (name, colour, marker, style) in METHODS.items():
    inside = "white" if method == "foldmason_esmfold" else colour       # hollow markers for predicted structures
    axes.plot([row[method] for row in means], style, color=colour, marker=marker, markersize=6, linewidth=2,
              markerfacecolor=inside, label=name)
p_values = [test["p_holm"] for test in tests if test["aries_vs"] == "mafft"]
stars = ["***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "n.s." for p in p_values]
axes.set_xticks(range(len(means)), [f"{row['identity']}%\nn = {row['families']}\n{s}" for row, s in zip(means, stars)])
axes.set_ylim(0.4, 1)
axes.set_xlabel("Average sequence identity of the family")
axes.set_ylabel("Aligned residue pairs within 5 \u00c5")
axes.yaxis.set_major_formatter(lambda value, _: f"{value:.0%}")
axes.grid(axis="y", color="#e7e7e7")
axes.set_axisbelow(True)
axes.spines[["top", "right"]].set_visible(False)
axes.legend(loc="lower right", facecolor="white", edgecolor="none", framealpha=1)
axes.set_title(f"Structural accuracy on HOMSTRAD ({len(rows)} families)", loc="left")
figure.text(0.01, -0.1, "ARIES vs MAFFT: *** p < 0.001, n.s. not significant "
            "(Holm-corrected paired Wilcoxon).", fontsize=8.5, color="dimgrey", va="top")
figure.savefig("figure3.png", dpi=300, bbox_inches="tight")
