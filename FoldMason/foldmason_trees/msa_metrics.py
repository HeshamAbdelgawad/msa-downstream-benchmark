"""Whole-alignment SP (recall), Modeler (precision) and TC, as FastSP computes them in the MAFFT arm.

  python msa_metrics.py --est DIR --suffix .fasta --ref DIR --ref_suffix .aln --method LABEL --out CSV

Both alignments are normalised (uppercase; '.', '/', '*' -> '-'), must hold the same IDs and the
same ungapped residues, and are compared over every column (no core-block mask):
  SP      = shared aligned residue pairs / reference aligned residue pairs
  Modeler = shared aligned residue pairs / estimated aligned residue pairs
  TC      = reference columns with >= 2 residues whose residue set is exactly some estimated
            column's / reference columns with >= 2 residues
--check CSV compares with an earlier table (e.g. MAFFT's msa_metrics.csv).

--reference_rows_only (QuanTest2, as the Clustal Omega arm's score_msa.py): the reference holds
only some of the input sequences (3 of 1,000); only those rows of the estimate are scored, and
a reference column counts for TC when all its residues share one estimated column.

--drop_nonstandard (a sensitivity check): residues other than the 20 standard amino acids (X, B,
Z, U, O, ...) are removed from both the reference and the estimate before scoring, and columns
left empty are dropped. ESMFold models none of these residues, so FoldMason cannot place them;
this scores every method on the standard residues only. Score every arm the same way before
comparing. The table gains a dropped_residues column (residues removed per family, all rows).
"""
import argparse
import csv
import os
import sys

import numpy as np

from common import read_fasta, normalise, ungapped, STD

COLS = ["dataset", "family", "method", "n_sequences", "reference_length", "estimated_length", "SP", "Modeler", "TC"]


def residue_grid(aln, ids):
    """(n_seq x n_col) array of global residue indices (-1 for gaps)."""
    L = len(next(iter(aln.values())))
    g = np.full((len(ids), L), -1, np.int64)
    off = 0
    for i, k in enumerate(ids):
        s = np.frombuffer(aln[k].encode(), np.uint8) != ord("-")
        n = int(s.sum())
        g[i, s] = np.arange(off, off + n)
        off += n
    return g, off


def pairs(g, N):
    out = []
    for c in range(g.shape[1]):
        r = g[:, c]; r = r[r >= 0]
        if len(r) >= 2:
            a, b = np.triu_indices(len(r), 1)
            out.append(r[a] * N + r[b])                         # residues are increasing down a column
    return np.unique(np.concatenate(out)) if out else np.zeros(0, np.int64)


def columns(g):
    return [frozenset(g[g[:, c] >= 0, c].tolist()) for c in range(g.shape[1])]


def drop_nonstandard(aln):
    """Non-standard residues -> gaps, then drop the columns this leaves without residues (columns
    that were already empty stay, so nothing changes when there is nothing to remove).
    Returns (alignment, number of residues removed)."""
    keep = STD | {"-"}
    rows = {k: "".join(c if c in keep else "-" for c in v) for k, v in aln.items()}
    removed = sum(len(ungapped(v)) - len(ungapped(rows[k])) for k, v in aln.items())
    L = len(next(iter(rows.values())))
    emptied = {c for c in range(L) if any(v[c] != "-" for v in aln.values())
               and all(v[c] == "-" for v in rows.values())}
    return {k: "".join(ch for c, ch in enumerate(v) if c not in emptied) for k, v in rows.items()}, removed


def score(ref, est, drop=False):
    ref = {k: normalise(v) for k, v in ref.items()}
    est = {k: normalise(v) for k, v in est.items()}
    if set(ref) != set(est):
        raise ValueError("sequence IDs differ")
    for k in ref:
        if ungapped(ref[k]) != ungapped(est[k]):
            raise ValueError(f"residues differ for {k}")
    extra = {}
    if drop:                                   # same residues in both, so the same ones go
        ref, n = drop_nonstandard(ref); est, _ = drop_nonstandard(est)
        extra = {"dropped_residues": n}
    for name, aln in (("reference", ref), ("estimate", est)):
        if len({len(v) for v in aln.values()}) != 1:
            raise ValueError(f"{name} rows have unequal lengths")
    ids = sorted(ref)
    gr, N = residue_grid(ref, ids)
    ge, _ = residue_grid(est, ids)
    pr, pe = pairs(gr, N), pairs(ge, N)
    shared = len(np.intersect1d(pr, pe, assume_unique=True))
    rc = [c for c in columns(gr) if len(c) >= 2]
    ec = set(columns(ge))
    return {"n_sequences": len(ids), "reference_length": gr.shape[1], "estimated_length": ge.shape[1],
            "SP": shared / len(pr) if len(pr) else float("nan"),
            "Modeler": shared / len(pe) if len(pe) else float("nan"),
            "TC": sum(c in ec for c in rc) / len(rc) if rc else float("nan"), **extra}


def score_reference_rows(ref, est, drop=False):
    """The Clustal Omega arm's convention (scripts/score_msa.py): rows of the reference only."""
    ref = {k: normalise(v) for k, v in ref.items()}
    est = {k: normalise(v) for k, v in est.items()}
    ids = list(ref)
    missing = [k for k in ids if k not in est]
    if missing:
        raise ValueError(f"estimate lacks reference sequences {missing[:3]}")
    for k in ids:
        if ungapped(ref[k]) != ungapped(est[k]):
            raise ValueError(f"residues differ for {k}")
    extra = {}
    if drop:                                   # only the scored rows matter here
        n_est = len(est)
        ref, n = drop_nonstandard(ref); est, _ = drop_nonstandard({k: est[k] for k in ids})
        extra = {"dropped_residues": n}
    gr, N = residue_grid(ref, ids)
    ge, _ = residue_grid({k: est[k] for k in ids}, ids)
    pr, pe = pairs(gr, N), pairs(ge, N)
    shared = len(np.intersect1d(pr, pe, assume_unique=True))
    col_of = np.full(N, -1, np.int64)                      # estimated column of each residue
    for c in range(ge.shape[1]):
        r = ge[:, c]; col_of[r[r >= 0]] = c
    ncols = ok = 0
    for c in range(gr.shape[1]):
        r = gr[:, c]; r = r[r >= 0]
        if len(r) >= 2:
            ncols += 1; ok += len(set(col_of[r].tolist())) == 1
    return {"n_sequences": n_est if drop else len(est), "reference_length": gr.shape[1],
            "estimated_length": ge.shape[1],
            "SP": shared / len(pr) if len(pr) else float("nan"),
            "Modeler": shared / len(pe) if len(pe) else float("nan"),
            "TC": ok / ncols if ncols else float("nan"), **extra}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--est", required=True); ap.add_argument("--suffix", default=".fasta")
    ap.add_argument("--ref", required=True); ap.add_argument("--ref_suffix", default=".aln")
    ap.add_argument("--method", required=True); ap.add_argument("--dataset", default="BAliBASE")
    ap.add_argument("--out", required=True); ap.add_argument("--check", default="")
    ap.add_argument("--reference_rows_only", action="store_true")
    ap.add_argument("--drop_nonstandard", action="store_true",
                    help="score standard residues only (X, B, Z, ... removed from both alignments)")
    ap.add_argument("--tol", type=float, default=1e-9, help="--check tolerance (5e-5 for 4-decimal tables)")
    a = ap.parse_args()
    scorer = score_reference_rows if a.reference_rows_only else score
    fams = sorted(f[: -len(a.suffix)] for f in os.listdir(a.est) if f.endswith(a.suffix))
    rows, issues = [], []
    for fam in fams:
        rp = os.path.join(a.ref, fam + a.ref_suffix)
        if not os.path.exists(rp):
            continue
        try:
            m = scorer(read_fasta(rp), read_fasta(os.path.join(a.est, fam + a.suffix)), a.drop_nonstandard)
        except ValueError as e:
            issues.append((fam, str(e))); continue
        rows.append({"dataset": a.dataset, "family": fam, "method": a.method, **m})
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS + (["dropped_residues"] if a.drop_nonstandard else []))
        w.writeheader(); w.writerows(rows)
    with open(os.path.splitext(a.out)[0] + "_issues.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["dataset", "family", "issue"]); w.writerows((a.dataset, x, y) for x, y in issues)
    print(f"{len(rows)} families -> {a.out}; {len(issues)} issues")
    if a.drop_nonstandard:
        d = [r["dropped_residues"] for r in rows]
        print(f"  dropped {sum(d)} non-standard residues in {sum(x > 0 for x in d)} families")
    if rows:
        for k in ("SP", "Modeler", "TC"):
            print(f"  mean {k} {np.mean([r[k] for r in rows]):.4f}")
    if a.check:
        dl = "\t" if a.check.endswith(".tsv") else ","
        old = {r.get("family") or r["case"]: r for r in csv.DictReader(open(a.check), delimiter=dl)}
        worst, n = 0.0, 0
        for r in rows:
            o = old.get(r["family"])
            if not o:
                continue
            n += 1
            for k in [c for c in COLS[3:] if c in o]:
                d = abs(float(o[k]) - float(r[k]))
                if d > a.tol:
                    print(f"  MISMATCH {r['family']} {k}: {o[k]} vs {r[k]}")
                worst = max(worst, d)
        print(f"check: {n} families compared with {a.check}; largest difference {worst:.2e}")
        sys.exit(1 if worst > a.tol else 0)


if __name__ == "__main__":
    main()
