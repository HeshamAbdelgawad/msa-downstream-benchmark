"""Small functions used by the HOMSTRAD scripts."""
import csv
from pathlib import Path

import gemmi
import numpy as np
from tmtools import tm_align

DATA = Path("../data/homstrad")
# where each method's alignments are; {} is the family name
FILES = {"reference": "reference/{}.aln", "foldmason": "foldmason_experimental/{}_aa.fa",
         "foldmason_esmfold": "foldmason_esmfold/{}_aa.fa",
         "aries": "aries/{}.fasta", "clustalo": "clustalo/{}.fa", "mafft": "mafft/{}.fasta"}
CLOSE = 5.0             # aligned residues are close if their CA atoms are within 5 A


def families():
    """All HOMSTRAD family names, taken from the reference alignments."""
    return sorted(path.stem for path in (DATA / "reference").glob("*.aln"))


def read_alignment(method, family):
    """{sequence name: aligned sequence} from FASTA or HOMSTRAD's PIR format ('/' is a chain break)."""
    sequences = {}
    for line in (DATA / FILES[method].format(family)).read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0].removeprefix("P1;")
            sequences[name] = ""
        elif sequences:
            sequences[name] += line.replace(" ", "").replace("*", "").replace("/", "-").upper()
    return sequences


def structure_path(family, name):
    return DATA / "structures_experimental" / family / f"{name}.pdb"


def read_structure(path):
    """{position in the sequence: CA coordinates}; residues missing from the experiment are absent."""
    return {r.seqid.num - 1: r["CA"][0].pos.tolist() for r in gemmi.read_structure(str(path))[0][0]}


def superimpose(xyz1, xyz2, sequence1, sequence2):
    """Structure 1 moved onto structure 2 by TM-align, and the higher of the two TM-scores."""
    a, b = np.array(list(xyz1.values())), np.array(list(xyz2.values()))
    fit = tm_align(a, b, "".join(sequence1[i] for i in xyz1), "".join(sequence2[i] for i in xyz2))
    return dict(zip(xyz1, a @ fit.u.T + fit.t)), max(fit.tm_norm_chain1, fit.tm_norm_chain2)


def column_positions(row, sequence, xyz):
    """For each alignment column, the position of its residue in the full sequence (None for a gap)."""
    complete = row.replace("-", "") == sequence
    positions = iter(range(len(sequence)) if complete else xyz)     # FoldMason only has residues with coordinates
    return [None if letter == "-" else next(positions) for letter in row]


def write_csv(name, rows):
    with open(name, "w", newline="", encoding="utf-8-sig") as file:
        writer = csv.DictWriter(file, rows[0])
        writer.writeheader()
        writer.writerows(rows)
