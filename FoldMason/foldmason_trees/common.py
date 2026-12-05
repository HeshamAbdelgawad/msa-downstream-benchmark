"""Shared helpers: FASTA I/O, alignment normalisation, Newick splits."""
import re
from collections import OrderedDict

STD = set("ACDEFGHIKLMNPQRSTVWY")


def read_fasta(path):
    recs, name = OrderedDict(), None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name in recs:
                    raise ValueError(f"{path}: duplicate ID {name}")
                recs[name] = []
            else:
                recs[name].append(line)
    return OrderedDict((k, "".join(v)) for k, v in recs.items())


def write_fasta(path, recs):
    with open(path, "w") as fh:
        for k, v in recs.items():
            fh.write(f">{k}\n{v}\n")


def normalise(seq):
    """As in the MAFFT arm: uppercase, and '.', '/', '*' become gaps (columns are preserved)."""
    return re.sub(r"[./*]", "-", seq.upper())


def ungapped(seq):
    return seq.replace("-", "")


# ------------------------------------------------------------------ Newick
def parse_newick(text):
    """Nested structure: a leaf is its label (str); an internal node is a list of children.
    Branch lengths and support labels are discarded (supports are not needed here)."""
    s = text.strip().rstrip(";")
    pos = 0

    def label():
        nonlocal pos
        start = pos
        if pos < len(s) and s[pos] == "'":
            end = s.index("'", pos + 1)
            pos = end + 1
            name = s[start + 1:end]
        else:
            while pos < len(s) and s[pos] not in ",():;":
                pos += 1
            name = s[start:pos]
        if pos < len(s) and s[pos] == ":":                       # branch length
            pos += 1
            while pos < len(s) and s[pos] not in ",();":
                pos += 1
        return name.strip()

    def node():
        nonlocal pos
        if s[pos] == "(":
            pos += 1
            kids = [node()]
            while s[pos] == ",":
                pos += 1
                kids.append(node())
            assert s[pos] == ")", f"bad Newick near {pos}"
            pos += 1
            label()                                              # internal label (support): ignored
            return kids
        return label()

    tree = node()
    return tree


def leaves(t):
    return [t] if isinstance(t, str) else [x for c in t for x in leaves(c)]


def splits(t):
    """(leaf set, set of non-trivial unrooted bipartitions), each split canonicalised as the
    side that excludes the lexicographically smallest leaf, so rooting does not matter."""
    taxa = frozenset(leaves(t))
    anchor = min(taxa)
    out = set()

    def walk(n):
        if isinstance(n, str):
            return frozenset([n])
        below = frozenset().union(*(walk(c) for c in n))
        if 2 <= len(below) <= len(taxa) - 2:
            out.add(below if anchor not in below else taxa - below)
        return below

    walk(t)
    if len(taxa) != len(leaves(t)):
        raise ValueError("duplicate leaf labels")
    return taxa, out
