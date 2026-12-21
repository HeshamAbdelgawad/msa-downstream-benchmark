"""Step 4: score HOMSTRAD alignments against experimental structures.

    python 4_score_alignments.py

For every two sequences in a family, superimpose their experimental structures with TM-align, which never sees an
alignment. A method's accuracy is the share of the residue pairs it aligned that end up within 5 A.

Reads  the alignments and experimental structures in ../data/homstrad
Writes accuracy.csv: one row per family, averaged over its sequence pairs.
"""
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations

import numpy as np

from helpers import (CLOSE, DATA, FILES, column_positions, families, read_alignment, read_structure,
                     structure_path, superimpose, write_csv)


def score_family(family):
    if not all((DATA / file.format(family)).exists() for file in FILES.values()):
        return None                                                 # only families that every method aligned
    alignments = {method: read_alignment(method, family) for method in FILES}
    sequences = {name: row.replace("-", "") for name, row in alignments["reference"].items()}
    paths = {name: structure_path(family, name) for name in sequences}
    xyz = {name: read_structure(path) for name, path in paths.items() if path.exists()}
    identities, accuracy = [], {m: [] for m in FILES}
    for one, two in combinations(xyz, 2):
        moved, _ = superimpose(xyz[one], xyz[two], sequences[one], sequences[two])
        for method, rows in alignments.items():
            columns = list(zip(column_positions(rows[one], sequences[one], xyz[one]),
                               column_positions(rows[two], sequences[two], xyz[two])))
            if method == "reference":
                same = [sequences[one][i] == sequences[two][j] for i, j in columns if None not in (i, j)]
                identities.append(np.mean(same))
            distances = [np.linalg.norm(moved[i] - xyz[two][j]) for i, j in columns if i in moved and j in xyz[two]]
            accuracy[method].append(np.mean(np.array(distances) <= CLOSE) if distances else 0)
    if not identities:
        return None                                                 # fewer than two sequences with a structure
    return {"family": family, "sequence_pairs": len(identities), "identity": round(np.mean(identities), 4)} | {
        m: round(np.mean(values), 4) for m, values in accuracy.items()}


if __name__ == "__main__":
    with ProcessPoolExecutor(4) as pool:
        rows = [row for row in pool.map(score_family, families()) if row]
    write_csv("accuracy.csv", rows)
    print(len(rows), "families scored")
