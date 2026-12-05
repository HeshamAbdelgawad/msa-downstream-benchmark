"""Make FoldMason's amino-acid MSAs usable for IQ-TREE and FastSP-style scoring.

  python prepare_alignments.py --msa DIR --inputs DIR --out DIR [--suffix _aa.fa]

FoldMason reads residues from the ESMFold PDB files, and ESMFold writes no atoms for letters
outside the 20 standard amino acids (X, B, Z, ...). Those residues are therefore missing from
FoldMason's rows (64 of 172 BAliBASE families have at least one). This script restores every
row to the exact input sequence: FoldMason's columns stay as they are, and each missing residue
is put back in a column of its own (gapped in every other row) right after the column of the
residue that precedes it. It is aligned to nothing, which is all the alignment says about it.
Rows are then normalised as in the MAFFT arm (uppercase; '.', '/', '*' -> '-') and written in
the input's sequence order. Families whose IDs or residues cannot be matched are reported and
skipped. families.txt lists the families written.
"""
import argparse
import os
import sys

from common import read_fasta, write_fasta, normalise, ungapped, STD


def rethread(fm, inp):
    ids = list(inp)
    if set(fm) != set(ids):
        raise ValueError(f"IDs differ ({len(set(fm) ^ set(ids))})")
    L = len(next(iter(fm.values())))
    if any(len(v) != L for v in fm.values()):
        raise ValueError("FoldMason rows have unequal lengths")
    inserts = {}                       # column after which to insert -> list of (row index, letter)
    placed = {}                        # row -> {column: letter}
    for i, k in enumerate(ids):
        orig = ungapped(normalise(inp[k]))
        row = fm[k].upper()
        cols = [c for c, ch in enumerate(row) if ch != "-"]
        kept = [ch for ch in orig if ch in STD]
        if len(cols) != len(kept) or any(row[c] != ch for c, ch in zip(cols, kept)):
            raise ValueError(f"{k}: FoldMason residues are not the input's standard residues")
        placed[i] = {}
        last, j = -1, 0
        for ch in orig:
            if ch in STD:
                last = cols[j]; placed[i][last] = ch; j += 1
            else:
                inserts.setdefault(last, []).append((i, ch))
    n = len(ids)
    out = [[] for _ in range(n)]

    def emit_inserts(c):
        for i, ch in inserts.get(c, []):
            for r in range(n):
                out[r].append(ch if r == i else "-")

    emit_inserts(-1)
    for c in range(L):
        for r in range(n):
            out[r].append(placed[r].get(c, "-"))
        emit_inserts(c)
    res = {k: "".join(out[i]) for i, k in enumerate(ids)}
    for k in ids:                                                  # every row is the input again
        assert ungapped(res[k]) == ungapped(normalise(inp[k])), k
    return res, sum(len(v) for v in inserts.values())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--msa", required=True); ap.add_argument("--suffix", default="_aa.fa")
    ap.add_argument("--inputs", required=True); ap.add_argument("--input_suffix", default=".fasta")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    done, bad, restored, fams_with = [], [], 0, 0
    for f in sorted(os.listdir(a.msa)):
        if not f.endswith(a.suffix):
            continue
        fam = f[: -len(a.suffix)]
        ip = os.path.join(a.inputs, fam + a.input_suffix)
        if not os.path.exists(ip):
            bad.append((fam, "no input FASTA")); continue
        try:
            aln, k = rethread(read_fasta(os.path.join(a.msa, f)), read_fasta(ip))
        except ValueError as e:
            bad.append((fam, str(e))); continue
        restored += k; fams_with += k > 0
        write_fasta(os.path.join(a.out, fam + ".fasta"), aln)
        done.append(fam)
    with open(os.path.join(a.out, "families.txt"), "w") as fh:
        fh.write("\n".join(done) + "\n")
    print(f"{len(done)} alignments -> {a.out}; {restored} non-standard residues restored in {fams_with} families")
    for fam, why in bad:
        print(f"  skipped {fam}: {why}", file=sys.stderr)


if __name__ == "__main__":
    main()
