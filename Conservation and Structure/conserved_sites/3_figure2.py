"""Step 3, figure 2: ARIES's gain in conservation rates, broken down by BAliBASE set.

    python 3_figure2.py

Reads  correlations.csv, made by step 2
Writes figure2_tests.csv and figure2.png in the current folder.
"""
import csv

import matplotlib.pyplot as plt
import numpy as np

from helpers import group_means, holm, paired_test, stars, write_csv

SETS = {"RV11": "below 20% identity", "RV12": "20\u201340% identity", "RV20": "family plus orphans",
        "RV30": "divergent subgroups", "RV40": "long end extensions", "RV50": "long insertions"}
OTHERS = {"mafft": "MAFFT", "clustalo": "Clustal Omega", "foldmason": "FoldMason\u2020"}


def interval(gain, groups):
    """95% bootstrap interval of the median: draw whole groups of related families 5,000 times."""
    random = np.random.default_rng(0)
    members = [gain[groups == g] for g in np.unique(groups)]
    medians = [np.median(np.concatenate([members[i] for i in random.integers(0, len(members), len(members))]))
               for _ in range(5000)]
    return np.percentile(medians, [2.5, 97.5])


rows = list(csv.DictReader(open("correlations.csv", encoding="utf-8-sig")))
tests = []
for other in OTHERS:
    for name in SETS:
        used = [row for row in rows if row["set"] == name]
        gain = np.array([float(row["aries"]) - float(row[other]) for row in used])
        groups = np.array([row["related_group"] for row in used])
        low, high = interval(gain, groups)
        tests.append({"set": name, "aries_vs": other, "families": len(used), "groups": len(set(groups)),
                      "aries_higher": int((gain > 0).sum()), "median_gain": round(np.median(gain), 4),
                      "low": round(low, 4), "high": round(high, 4), "p": paired_test(group_means(gain, groups))})
for test, p in zip(tests, holm([test["p"] for test in tests])):
    test["p_holm"] = p
write_csv("figure2_tests.csv", tests)

figure, panels = plt.subplots(1, 3, figsize=(11, 3.6), sharex=True, sharey=True)
for panel, (other, label) in zip(panels, OTHERS.items()):
    shown = [test for test in tests if test["aries_vs"] == other]
    for y, test in enumerate(shown):
        panel.plot([test["low"], test["high"]], [y, y], color="#257de0", linewidth=1.5, marker="|", markersize=8)
        panel.plot(test["median_gain"], y, "o", color="#257de0", markersize=6)
        panel.text(1.03, y, f"{test['aries_higher']} of {test['families']}  {stars(test['p_holm'])}",
                   transform=panel.get_yaxis_transform(), va="center", fontsize=9)
    panel.axvline(0, color="grey", linewidth=1)
    panel.text(1.03, -0.75, "ARIES higher", transform=panel.get_yaxis_transform(), fontsize=9, color="dimgrey")
    panel.set_title(f"ARIES minus {label}", loc="left", fontsize=10.5, pad=18)
    panel.grid(axis="x", color="#e7e7e7")
    panel.set_axisbelow(True)
    panel.spines[["top", "right", "left"]].set_visible(False)
    panel.tick_params(length=0)
panels[0].set_yticks(range(len(SETS)), [f"{name}: {meaning}" for name, meaning in SETS.items()])
panels[0].set_ylim(len(SETS) - 0.5, -0.6)
figure.supxlabel("Median gain in correlation with the reference's rates (95% interval)", fontsize=10)
figure.suptitle(f"ARIES's gain by BAliBASE set ({len(rows)} families)", x=0.01, ha="left")
figure.text(0.01, -0.02, "Paired Wilcoxon test, related families counted once, Holm-corrected over all 18 tests: "
            "*** p < 0.001, ** p < 0.01, * p < 0.05.   \u2020 Run on ESMFold structures.",
            fontsize=8.5, color="dimgrey", va="top")
figure.tight_layout(w_pad=3)
figure.savefig("figure2.png", dpi=300, bbox_inches="tight")
