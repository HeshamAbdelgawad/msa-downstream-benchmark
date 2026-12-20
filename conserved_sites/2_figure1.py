"""Step 2, figure 1: how well each method's conservation rates agree with the reference's.

    python 2_figure1.py

Reads  ../data/balibase/rates/<family>/<method>/rates.res, made by step 1
Writes correlations.csv (one row per family), figure1_tests.csv and figure1.png in the current folder.
"""
from difflib import SequenceMatcher
from itertools import combinations

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import spearmanr

from helpers import DATA, group_means, holm, paired_test, read_rates, related_families, stars, write_csv

METHODS = {"aries": "ARIES", "mafft": "MAFFT", "foldmason": "FoldMason\u2020", "clustalo": "Clustal Omega"}


def correlation(reference, other):
    """Spearman correlation of two sets of rates, over the residues the two sequences share."""
    blocks = SequenceMatcher(None, reference[0], other[0], False).get_matching_blocks()
    x = np.concatenate([reference[1][b.a:b.a + b.size] for b in blocks])
    y = np.concatenate([other[1][b.b:b.b + b.size] for b in blocks])
    return spearmanr(x, y)[0]


# One correlation per family and method, for the families with rates for all four methods
rates = DATA / "rates"
families = sorted(folder.name for folder in rates.iterdir())
group = related_families(families)
rows = []
for family in families:
    reference = read_rates(rates / family / "reference" / "rates.res")
    rows.append({"family": family, "set": "RV" + family[2:4], "related_group": group[family]}
                | {m: round(correlation(reference, read_rates(rates / family / m / "rates.res")), 6) for m in METHODS})
write_csv("correlations.csv", rows)

# Paired Wilcoxon test for every two methods, counting related families once
scores = {method: np.array([row[method] for row in rows]) for method in METHODS}
groups = [row["related_group"] for row in rows]
tests = []
for a, b in combinations(METHODS, 2):
    gain = scores[a] - scores[b]
    tests.append({"first": a, "second": b, "families": len(gain), "first_higher": int((gain > 0).sum()),
                  "second_higher": int((gain < 0).sum()), "median_difference": round(np.median(gain), 4),
                  "groups": len(set(groups)), "p": paired_test(group_means(gain, groups))})
for test, p in zip(tests, holm([test["p"] for test in tests])):
    test["p_holm"] = p
write_csv("figure1_tests.csv", tests)

# One box per method: median, middle half, and whiskers to the 5th and 95th percentiles
figure, axes = plt.subplots(figsize=(7, 3.2))
boxes = axes.boxplot(list(scores.values()), tick_labels=list(METHODS.values()), orientation="horizontal",
                     whis=(5, 95), showfliers=False, widths=0.5, patch_artist=True,
                     medianprops={"color": "black", "linewidth": 2})
p_values = {test["second"]: test["p_holm"] for test in tests if test["first"] == "aries"}
for y, (method, box) in enumerate(zip(METHODS, boxes["boxes"]), 1):
    box.set_facecolor("#a7c9f4" if method == "aries" else "#d9d9d9")
    label = f"{np.median(scores[method]):.3f}"
    if method in p_values:
        label += f"    p = {p_values[method]:.1g} {stars(p_values[method])}"
    axes.text(1.02, y, label, va="center")
axes.text(1.02, 0.35, "Median   vs ARIES", color="dimgrey")
axes.invert_yaxis()
axes.set_xlim(right=1)
axes.set_xlabel("Correlation with the reference's conservation rates (Spearman)")
axes.spines[["top", "right"]].set_visible(False)
axes.set_title(f"Agreement with the reference ({len(rows)} BAliBASE families)", loc="left", pad=16)
figure.text(0.01, -0.07, "Paired Wilcoxon test, related families counted once, Holm-corrected: *** p < 0.001, ** p < 0.01.\n"
            "\u2020 Run on ESMFold structures.", fontsize=8.5, color="dimgrey", va="top")
figure.savefig("figure1.png", dpi=300, bbox_inches="tight")
