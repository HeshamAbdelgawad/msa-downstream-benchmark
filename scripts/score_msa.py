#!/usr/bin/env python
"""Score predicted MSAs against reference alignments.

    usage: score_msa.py <method> <dataset>
    reads  results/alignments/<method>/<dataset>/<case>.fa
           data/benchmarks/<dataset>/ref/<case>.fa  (+ core/<case>.txt if present)
    writes results/msa_scores/<method>_<dataset>.tsv

Metrics (computed only over sequences present in the reference; extra sequences in the
predicted MSA, e.g. QuanTest2's 997 filler sequences, are ignored):
    SP       = |R ∩ P| / |R|   (recall of reference residue pairs)
    Modeler  = |R ∩ P| / |P|   (precision of predicted residue pairs)
    TC       = fraction of reference columns (with >=2 residues) whose residues all share one predicted column
    SP_core, TC_core: same, restricted to BAliBASE core-block columns (the official BAliBASE convention)
    ref_pid  = mean pairwise % identity of the reference alignment (difficulty covariate)
"""
import sys
from itertools import combinations
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from prepare_data import read_fasta  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]


def col_matrix(aln, names):
    """M[s, c] = residue index of sequence s in column c, or -1 for a gap."""
    L = len(aln[names[0]])
    M = np.full((len(names), L), -1, dtype=np.int32)
    for k, n in enumerate(names):
        a = np.frombuffer(aln[n].encode(), dtype=np.uint8) != ord("-")
        M[k, a] = np.arange(a.sum())
    return M


def res_cols(M):
    """For each sequence, the column of each residue."""
    return [np.nonzero(row >= 0)[0] for row in M]


def score(ref, pred, core=None):
    names = list(ref)
    missing = [n for n in names if n not in pred]
    if missing:
        raise ValueError(f"predicted MSA lacks reference sequences {missing[:3]}")
    for n in names:
        if ref[n].replace("-", "") != pred[n].replace("-", "").upper():
            raise ValueError(f"residues of {n} differ between reference and prediction")
    pred = {n: pred[n].upper() for n in names}
    R, P = col_matrix(ref, names), col_matrix(pred, names)
    rc, pc = res_cols(R), res_cols(P)
    core_res = None
    if core is not None:
        core_res = [core[c] for c in rc]  # per residue: does its ref column lie in a core block?

    tot = {"R": 0, "P": 0, "RP": 0, "Rc": 0, "RPc": 0}
    pid_num = pid_den = 0
    seqs = {n: np.frombuffer(ref[n].encode(), dtype=np.uint8) for n in names}
    for a, b in combinations(range(len(names)), 2):
        rmap = R[b, rc[a]]          # partner of each residue of a in b, under the reference
        pmap = P[b, pc[a]]          # ... under the prediction
        hit = (rmap >= 0) & (rmap == pmap)
        tot["R"] += int((rmap >= 0).sum())
        tot["P"] += int((pmap >= 0).sum())
        tot["RP"] += int(hit.sum())
        if core_res is not None:
            m = core_res[a] & (rmap >= 0)
            tot["Rc"] += int(m.sum())
            tot["RPc"] += int((hit & m).sum())
        both = (R[a] >= 0) & (R[b] >= 0)
        if both.any():
            pid_num += int((seqs[names[a]][both] == seqs[names[b]][both]).sum())
            pid_den += int(both.sum())

    # TC: reference columns with >= 2 residues
    pred_col_of = [pc[s] for s in range(len(names))]
    ncols = ok = ncols_c = ok_c = 0
    for c in range(R.shape[1]):
        ss = np.nonzero(R[:, c] >= 0)[0]
        if len(ss) < 2:
            continue
        good = len({int(pred_col_of[s][R[s, c]]) for s in ss}) == 1
        ncols += 1
        ok += good
        if core is not None and core[c]:
            ncols_c += 1
            ok_c += good

    out = {
        "nseq_ref": len(names),
        "ref_len": R.shape[1],
        "SP": tot["RP"] / tot["R"] if tot["R"] else np.nan,
        "Modeler": tot["RP"] / tot["P"] if tot["P"] else np.nan,
        "TC": ok / ncols if ncols else np.nan,
        "ref_pid": 100 * pid_num / pid_den if pid_den else np.nan,
    }
    if core is not None:
        out["SP_core"] = tot["RPc"] / tot["Rc"] if tot["Rc"] else np.nan
        out["TC_core"] = ok_c / ncols_c if ncols_c else np.nan
    return out


def main(method, dataset):
    bench = ROOT / "data/benchmarks" / dataset
    alndir = ROOT / "results/alignments" / method / dataset
    rows, cols = [], None
    for reff in sorted((bench / "ref").glob("*.fa")):
        case = reff.stem
        predf = alndir / f"{case}.fa"
        if not predf.exists():
            print(f"[warn] {method}/{dataset}/{case}: no alignment", file=sys.stderr)
            continue
        ref = dict(read_fasta(reff))
        pred = dict(read_fasta(predf))
        coref = bench / "core" / f"{case}.txt"
        core = np.array([c == "1" for c in coref.read_text().strip()]) if coref.exists() else None
        r = {"method": method, "dataset": dataset, "case": case, "nseq_input": len(pred)}
        r.update(score(ref, pred, core))
        rows.append(r)
        cols = cols or list(r)
    out = ROOT / "results/msa_scores" / f"{method}_{dataset}.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    allcols = list(dict.fromkeys(k for r in rows for k in r))
    with open(out, "w") as fh:
        fh.write("\t".join(allcols) + "\n")
        for r in rows:
            fh.write("\t".join(f"{r[k]:.4f}" if isinstance(r.get(k), float) else str(r.get(k, "")) for k in allcols) + "\n")
    import pandas as pd
    df = pd.read_csv(out, sep="\t")
    metrics = [c for c in ["SP", "Modeler", "TC", "SP_core", "TC_core"] if c in df]
    print(f"{method}/{dataset}: {len(df)} cases -> {out.relative_to(ROOT)}")
    print(df[metrics].mean().round(4).to_string())


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
