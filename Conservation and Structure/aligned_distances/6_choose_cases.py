"""Step 6: choose the three sequence pairs drawn in figure 4.

    python 6_choose_cases.py

Candidates are sequence pairs from families below 20% identity with
  - a TM-score of at least 0.65 (the higher of the pair's two scores),
  - a shorter sequence of 80-250 residues, and
  - at least 80% of the reference's aligned pairs within 5 A.
Case A has the ARIES gain over MAFFT closest to the median gain of the families below 20% identity.
Case B has the largest gain, and case C the largest loss.

Reads  accuracy.csv (made by step 4) and the files in ../data/homstrad
Writes figure4_candidates.csv (one row per candidate) and prints the three cases.
"""
import csv
from itertools import combinations

import numpy as np

from helpers import CLOSE, column_positions, read_alignment, read_structure, structure_path, superimpose, write_csv

rows = list(csv.DictReader(open("accuracy.csv", encoding="utf-8-sig")))
divergent = [row for row in rows if float(row["identity"]) < 0.2]
median_gain = np.median([float(row["aries"]) - float(row["mafft"]) for row in divergent])

candidates = []
for family in [row["family"] for row in divergent]:
    alignments = {m: read_alignment(m, family) for m in ("reference", "aries", "mafft")}
    sequences = {name: row.replace("-", "") for name, row in alignments["reference"].items()}
    paths = {name: structure_path(family, name) for name in sequences}
    xyz = {name: read_structure(path) for name, path in paths.items() if path.exists()}
    for one, two in combinations(xyz, 2):
        moved, tm_score = superimpose(xyz[one], xyz[two], sequences[one], sequences[two])
        share = {}
        for method, aligned in alignments.items():
            columns = zip(column_positions(aligned[one], sequences[one], xyz[one]),
                          column_positions(aligned[two], sequences[two], xyz[two]))
            distances = [np.linalg.norm(moved[i] - xyz[two][j]) for i, j in columns if i in moved and j in xyz[two]]
            share[method] = np.mean(np.array(distances) <= CLOSE) if distances else 0
        shorter = min(len(sequences[one]), len(sequences[two]))
        if tm_score >= 0.65 and 80 <= shorter <= 250 and share["reference"] >= 0.8:
            candidates.append({"family": family, "one": one, "two": two, "tm_score": round(tm_score, 3),
                               "shorter_sequence": shorter, "reference": round(share["reference"], 4),
                               "aries": round(share["aries"], 4), "mafft": round(share["mafft"], 4),
                               "gain": round(share["aries"] - share["mafft"], 4)})
write_csv("figure4_candidates.csv", candidates)

print(len(candidates), "candidates; median family gain", round(median_gain, 4))
cases = {"A": min(candidates, key=lambda c: abs(c["gain"] - median_gain)),
         "B": max(candidates, key=lambda c: c["gain"]),
         "C": min(candidates, key=lambda c: c["gain"])}
for letter, case in cases.items():
    print(letter, case["family"], case["one"], case["two"], "gain", case["gain"])
