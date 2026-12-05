#!/usr/bin/env python3
"""Give FoldMason's output its original sequence names back.

  python3 rename_msa.py <msa prefix> <names.tsv>

FoldMason names each structure after its file stem. Where a FASTA header was not a safe file
name (HOMSTRAD's "P1;1bif"), esmfold_fold.py stored the structure as s00001.pdb, ... and wrote
names.tsv (file<TAB>header). This rewrites <prefix>_aa.fa, <prefix>_3di.fa and <prefix>.nw (if
present) with the headers. Newick labels with characters Newick reserves are single-quoted.
Run it after any FoldMason step that reads the structures (msa2lddt needs the stand-in names).
"""
import os
import re
import sys


def main(prefix, names_tsv):
    m = {}
    with open(names_tsv) as fh:
        next(fh)
        for line in fh:
            stem, name = line.rstrip("\n").split("\t")
            m[stem] = name
    if all(k == v for k, v in m.items()):
        return
    for suffix in ("_aa.fa", "_3di.fa"):
        p = prefix + suffix
        if not os.path.exists(p):
            continue
        out = []
        for line in open(p):
            if line.startswith(">"):
                key = line[1:].split()[0]
                if key in m:
                    line = f">{m[key]}\n"
                elif key not in set(m.values()):           # (already renamed: left as it is)
                    sys.exit(f"{p}: unknown name {key}")
            out.append(line)
        open(p + ".tmp", "w").writelines(out); os.replace(p + ".tmp", p)
    p = prefix + ".nw"
    if os.path.exists(p):
        def lab(name):
            return name if re.fullmatch(r"[^\s(),:;'\[\]]+", name) else "'" + name.replace("'", "''") + "'"
        text = open(p).read()
        text = re.sub(r"(?<=[(,])([^(),:;\s]+)(?=[:,);])", lambda g: lab(m.get(g.group(1), g.group(1))), text)
        open(p + ".tmp", "w").write(text); os.replace(p + ".tmp", p)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
