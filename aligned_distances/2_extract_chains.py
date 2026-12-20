"""Step 2: cut the part of each PDB entry that matches each HOMSTRAD sequence.

Writes ../data/homstrad/structures_experimental/<family>/<sequence name>.pdb (backbone + CB atoms).
Residue number k in these files is the k-th residue of the HOMSTRAD sequence, so later steps can
look residues up by position. Residues missing from the experiment are simply absent.
Also writes structure_matches.csv, one row per sequence.
"""
from concurrent.futures import ProcessPoolExecutor
from difflib import SequenceMatcher

import gemmi

from helpers import DATA, families, read_alignment, structure_path, write_csv

MIN_MATCH = 0.90      # a sequence is used only if this fraction of it is found in the structure
GOOD_MATCH = 0.95     # the chain named by HOMSTRAD is taken without looking further above this
BACKBONE = ("N", "CA", "C", "O", "CB")


def one_letter(residue):
    """Parent amino acid letter; modified residues such as MSE give their parent (M)."""
    return gemmi.find_tabulated_residue(residue.name).one_letter_code.upper().strip() or "X"


def match_chain(sequence, chain):
    """[(position in sequence, residue)] for residues that are identical and have a CA atom."""
    residues = [r for r in chain if r.find_atom("CA", "*", gemmi.Element("C"))]
    letters = "".join(one_letter(r) for r in residues)
    blocks = SequenceMatcher(None, sequence, letters, autojunk=False).get_matching_blocks()
    return [(b.a + k, residues[b.b + k]) for b in blocks for k in range(b.size)]


def find_best_chain(sequence, name, model):
    """Try the chain HOMSTRAD names first (1hbka -> A), then every other chain."""
    wanted = name[4:5].upper()
    best_name, best = "", []
    for chain in sorted(model, key=lambda c: c.name.upper() != wanted):
        matched = match_chain(sequence, chain)
        if len(matched) > len(best):
            best_name, best = chain.name, matched
        if len(best) >= GOOD_MATCH * len(sequence):
            break
    return best_name, best


def write_structure(path, sequence, matched):
    chain = gemmi.Chain("A")
    for position, residue in matched:
        new = gemmi.Residue()
        new.name = gemmi.expand_one_letter(sequence[position], gemmi.ResidueKind.AA)
        new.seqid = gemmi.SeqId(position + 1, " ")
        new.het_flag = "A"
        for atom in residue:
            if atom.name in BACKBONE:
                new.add_atom(atom)
        chain.add_residue(new)
    structure, model = gemmi.Structure(), gemmi.Model("1")
    model.add_chain(chain)
    structure.add_model(model)
    path.parent.mkdir(parents=True, exist_ok=True)
    structure.write_pdb(str(path))


def extract(task):
    family, name, sequence = task
    row = {"family": family, "sequence": name, "length": len(sequence), "chain": "", "matched": 0, "status": "ok"}
    source = DATA / "pdb_files" / f"{name[:4].lower()}.cif.gz"
    if not source.exists():
        return row | {"status": "entry not downloaded"}
    structure = gemmi.read_structure(str(source))
    structure.remove_alternative_conformations()
    row["chain"], matched = find_best_chain(sequence, name, structure[0])
    row["matched"] = len(matched)
    if len(matched) < MIN_MATCH * len(sequence):
        return row | {"status": "poor match"}
    write_structure(structure_path(family, name), sequence, matched)
    return row


if __name__ == "__main__":
    tasks = [(family, name, aligned.replace("-", "")) for family in families()
             for name, aligned in read_alignment("reference", family).items()]
    with ProcessPoolExecutor(max_workers=8) as pool:
        rows = list(pool.map(extract, tasks, chunksize=10))

    write_csv("structure_matches.csv", rows)
    bad = [r for r in rows if r["status"] != "ok"]
    print(f"{len(rows) - len(bad)} of {len(rows)} sequences have a usable experimental structure")
    for r in bad:
        print(f"  {r['family']} {r['sequence']}: {r['status']} ({r['matched']} of {r['length']} residues)")
