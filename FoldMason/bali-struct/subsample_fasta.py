#!/usr/bin/env python3
"""Keep the first N sequences of every family (QuanTest2 runs smaller than the full 1,000).

  python3 subsample_fasta.py --inputs DIR --out DIR --n 250 [--refs DIR --ref_suffix .fa]

Every <family>.fa / .fasta in --inputs is written to --out with its first N records, in input
order and byte for byte (header and sequence lines untouched). With --refs, the reference
sequences (the IDs in <family><ref_suffix>; QuanTest2 has 3 per family) must be among the records
kept, since they are the only rows scored: a reference that comes after record N takes the place
of the last non-reference record kept, so the family still has N records, and the swap is listed.
subsample.tsv in --out lists each family's records read and kept and any references swapped in.
Standard library only; a rerun writes the same files. Exits 1 if any family could not be written.
"""
import argparse
import os
import sys


def records(path):
    """[(ID, record text)] in file order; ID = first word of the header."""
    recs = []
    with open(path) as fh:
        for line in fh:
            if not line.endswith("\n"):
                line += "\n"
            if line.startswith(">"):
                recs.append([(line[1:].split() or [""])[0], [line]])
            elif recs:
                recs[-1][1].append(line)
            elif line.strip():
                raise ValueError(f"{path}: text before the first header")
    return [(name, "".join(lines)) for name, lines in recs]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--inputs", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--n", type=int, required=True, help="records to keep per family")
    ap.add_argument("--refs", default="", help="folder of reference alignments whose IDs must be kept")
    ap.add_argument("--ref_suffix", default=".fa")
    a = ap.parse_args()
    if a.n < 1:
        sys.exit("--n must be at least 1")
    if os.path.realpath(a.out) == os.path.realpath(a.inputs):
        sys.exit("--out must differ from --inputs")
    fams = sorted(f for f in os.listdir(a.inputs) if f.endswith((".fa", ".fasta")))
    if not fams:
        sys.exit(f"no .fa/.fasta files in {a.inputs}")
    os.makedirs(a.out, exist_ok=True)
    summary, problems = [], []
    for f in fams:
        fam = os.path.splitext(f)[0]
        try:
            recs = records(os.path.join(a.inputs, f))
        except ValueError as e:
            problems.append(str(e)); continue
        names = [r[0] for r in recs]
        if len(set(names)) != len(names):
            problems.append(f"{fam}: duplicate sequence IDs"); continue
        keep, swapped = recs[:a.n], []
        if a.refs:
            rp = os.path.join(a.refs, fam + a.ref_suffix)
            if not os.path.exists(rp):
                problems.append(f"{fam}: no reference file {rp}"); continue
            ref_ids = {r[0] for r in records(rp)}
            absent = sorted(ref_ids - set(names))
            if absent:
                problems.append(f"{fam}: reference IDs not in the input: {absent[:3]}"); continue
            if len(ref_ids) > a.n:
                problems.append(f"{fam}: {len(ref_ids)} references do not fit in {a.n} records"); continue
            late = [r for r in recs[a.n:] if r[0] in ref_ids]
            if late:
                drop = [r[0] for r in reversed(keep) if r[0] not in ref_ids][:len(late)]
                keep = [r for r in keep if r[0] not in drop] + late      # still in input order
                swapped = [r[0] for r in late]
        tmp = os.path.join(a.out, f + ".tmp")
        with open(tmp, "w") as fh:
            fh.write("".join(text for _, text in keep))
        os.replace(tmp, os.path.join(a.out, f))
        summary.append((fam, len(recs), len(keep), ",".join(swapped)))
    with open(os.path.join(a.out, "subsample.tsv"), "w") as fh:
        fh.write("family\tread\tkept\treferences_swapped_in\n")
        fh.writelines(f"{x}\t{y}\t{z}\t{w}\n" for x, y, z, w in summary)
    n_sw = sum(1 for s in summary if s[3])
    print(f"{len(summary)} families -> {a.out}: first {a.n} records each"
          + (f"; references swapped in for {n_sw} families (see subsample.tsv)" if n_sw else
             ("; every reference already among them" if a.refs else "")))
    if problems:
        for p in problems:
            print(f"  not written: {p}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
