"""Small functions used by the figure 1 and figure 2 scripts."""
import csv
from pathlib import Path

import numpy as np
from scipy.stats import wilcoxon

DATA = Path("../data/balibase")


def read_rates(path):
    """The residues of the first sequence and their rates (columns 2 and 3 of rate4site's output)."""
    rows = [line.split() for line in path.read_text().splitlines() if line.strip() and line[0] != "#"]
    return "".join(row[1] for row in rows), np.array([float(row[2]) for row in rows])


def related_families(families):
    """{family: group}. Families that share a sequence, directly or through other families, form one group."""
    group = {family: family for family in families}
    first_with = {}
    for family in families:
        path = next((DATA / "reference_fasta").glob(f"{family}*"))
        for name in [line[1:].split()[0].lower() for line in path.read_text().splitlines() if line[0] == ">"]:
            old, new = group[family], group[first_with.setdefault(name, family)]
            group = {f: new if g == old else g for f, g in group.items()}       # merge the two groups
    return group


def group_means(differences, groups):
    """Average the differences of related families, so that each group counts once."""
    differences, groups = np.array(differences), np.array(groups)
    return np.array([differences[groups == g].mean() for g in np.unique(groups)])


def paired_test(differences):
    """p-value of a two-sided paired Wilcoxon signed-rank test."""
    return wilcoxon(differences).pvalue


def holm(p_values):
    """Holm-corrected p-values, in the same order."""
    corrected, largest = np.empty(len(p_values)), 0
    for rank, i in enumerate(np.argsort(p_values)):
        largest = max(largest, min(1, p_values[i] * (len(p_values) - rank)))
        corrected[i] = largest
    return corrected


def stars(p):
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "n.s."


def write_csv(name, rows):
    with open(name, "w", newline="", encoding="utf-8-sig") as file:
        writer = csv.DictWriter(file, rows[0])
        writer.writeheader()
        writer.writerows(rows)
