#!/usr/bin/env python
"""Normalize benchmark datasets into a common layout.

    data/benchmarks/<dataset>/input/<case>.fa   unaligned input sequences (what every aligner receives)
    data/benchmarks/<dataset>/ref/<case>.fa     reference alignment (aligned FASTA, '-' gaps, upper case)
    data/benchmarks/<dataset>/core/<case>.txt   optional 0/1 core-column mask over ref columns (BAliBASE)

Usage: prepare_data.py balibase  <bb3_release dir>
       prepare_data.py quantest2 <QuanTest2 repo dir>
       prepare_data.py homstrad  <dir of HOMSTRAD family folders, each with <fam>.ali (PIR)>
"""
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
GAPS = ".-~"


def write_fasta(path, recs):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        for name, seq in recs:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i:i + 80] + "\n")


def read_fasta(path):
    recs, name, buf = [], None, []
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                recs.append((name, "".join(buf)))
            name, buf = line[1:].split()[0], []
        elif name is not None:
            buf.append(line.strip())
    if name is not None:
        recs.append((name, "".join(buf)))
    return recs


def read_msf(path):
    """Minimal MSF reader (BAliBASE). Returns ordered list of (name, aligned seq)."""
    lines = open(path).read().splitlines()
    order, seqs, body = [], {}, False
    for line in lines:
        if not body:
            m = re.match(r"\s*Name:\s+(\S+)", line)
            if m:
                order.append(m.group(1))
                seqs[m.group(1)] = []
            if line.strip() == "//":
                body = True
            continue
        parts = line.split()
        if parts and parts[0] in seqs:
            seqs[parts[0]].append("".join(parts[1:]))
    return [(n, "".join(seqs[n])) for n in order]


def norm_aln(seq):
    return "".join("-" if c in GAPS else c.upper() for c in seq)


def ungap(seq):
    return "".join(c for c in seq if c not in GAPS).upper()


def check(case, inp, ref):
    """Every reference sequence must exist in the input with identical residues."""
    d = dict(inp)
    for n, s in ref:
        if n not in d:
            raise ValueError(f"{case}: ref seq {n} missing from input")
        if ungap(s) != d[n].upper():
            raise ValueError(f"{case}: residues of {n} differ between input and reference")


def prep_balibase(src):
    out = ROOT / "data/benchmarks/balibase"
    n = 0
    for tfa in sorted(Path(src).glob("RV*/BB[0-9]*.tfa")):
        case = tfa.stem
        inp = [(nm, s.upper()) for nm, s in read_fasta(tfa)]
        ref = [(nm, norm_aln(s)) for nm, s in read_msf(tfa.with_suffix(".msf"))]
        check(case, inp, ref)
        xml = tfa.with_suffix(".xml").read_text()
        m = re.search(r"<colsco-data>(.*?)</colsco-data>", xml, re.S)
        mask = [1 if int(x) == 1 else 0 for x in m.group(1).split()]
        if len(mask) != len(ref[0][1]):
            raise ValueError(f"{case}: core mask length {len(mask)} != aln length {len(ref[0][1])}")
        write_fasta(out / "input" / f"{case}.fa", inp)
        write_fasta(out / "ref" / f"{case}.fa", ref)
        (out / "core").mkdir(parents=True, exist_ok=True)
        (out / "core" / f"{case}.txt").write_text("".join(map(str, mask)) + "\n")
        (out / "category.tsv").open("a" if n else "w").write(
            ("case\tcategory\n" if n == 0 else "") + f"{case}\t{tfa.parent.name}\n")
        n += 1
    print(f"balibase: {n} cases")


def prep_quantest2(src):
    src = Path(src)
    out = ROOT / "data/benchmarks/quantest2"
    n = 0
    vies = sorted(list((src / "Test").glob("*.vie")) + list((src / "Test_hasunknown").glob("*.vie")))
    for vie in vies:
        case = vie.stem
        inp = [(nm, s.upper()) for nm, s in read_fasta(vie)]
        ref = [(nm, norm_aln(s)) for nm, s in read_fasta(src / "Ref" / f"{case}.ref")]
        check(case, inp, ref)
        write_fasta(out / "input" / f"{case}.fa", inp)
        write_fasta(out / "ref" / f"{case}.fa", ref)
        n += 1
    print(f"quantest2: {n} cases")


def read_pir(path):
    recs, name, buf, skip = [], None, [], False
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                recs.append((name, "".join(buf).rstrip("*")))
            name, buf, skip = line.split(";", 1)[1].strip(), [], True
        elif skip:
            skip = False  # PIR description line
        elif name is not None:
            buf.append(line.strip())
    if name is not None:
        recs.append((name, "".join(buf).rstrip("*")))
    return recs


def prep_homstrad(src):
    out = ROOT / "data/benchmarks/homstrad"
    n = skipped = 0
    for ali in sorted(Path(src).glob("*/*.ali")):
        case = ali.stem
        ref = [(nm, norm_aln(s.replace("/", "-"))) for nm, s in read_pir(ali)]
        if len(ref) < 2:
            skipped += 1
            continue
        inp = [(nm, ungap(s)) for nm, s in ref]
        write_fasta(out / "input" / f"{case}.fa", inp)
        write_fasta(out / "ref" / f"{case}.fa", ref)
        n += 1
    print(f"homstrad: {n} cases ({skipped} single-sequence families skipped)")


def read_pir_nodesc(path):
    """'>P1;name' headers directly followed by sequence lines (no PIR description line), '*' terminated."""
    recs = read_fasta(path)
    return [(nm.split(";", 1)[-1], s.rstrip("*")) for nm, s in recs]


def prep_homstrad_aries(src):
    """HOMSTRAD as distributed in the ARIES repo (github.com/Singh-Lab/ARIES, datasets/HOMSTRAD):
    inputs/<fam>.fasta (ungapped) and reference_outputs/<fam>.aln (reference alignment).
    A '/' chain-break marker is dropped from the input and becomes a gap in the reference."""
    src = Path(src)
    out = ROOT / "data/benchmarks/homstrad"
    n = 0
    for fa in sorted((src / "inputs").glob("*.fasta")):
        case = fa.stem
        inp = [(nm, s.replace("/", "").upper()) for nm, s in read_pir_nodesc(fa)]
        ref = [(nm, norm_aln(s.replace("/", "-"))) for nm, s in read_pir_nodesc(src / "reference_outputs" / f"{case}.aln")]
        if len({len(s) for _, s in ref}) != 1:
            raise ValueError(f"{case}: reference rows have different lengths")
        if len({nm for nm, _ in inp}) != len(inp):
            raise ValueError(f"{case}: duplicate sequence names")
        check(case, inp, ref)
        write_fasta(out / "input" / f"{case}.fa", inp)
        write_fasta(out / "ref" / f"{case}.fa", ref)
        n += 1
    print(f"homstrad: {n} cases")


if __name__ == "__main__":
    {"balibase": prep_balibase, "quantest2": prep_quantest2, "homstrad": prep_homstrad,
     "homstrad_aries": prep_homstrad_aries}[sys.argv[1]](sys.argv[2])
