"""Tree errors against the BAliBASE reference topologies, as in the MAFFT arm.

  python tree_metrics.py --trees DIR --method LABEL --ref_topologies DIR --ref_ufboot DIR --out CSV

For each <family>.treefile in --trees:
  R = non-trivial unrooted splits of the reference topology (MAMMLE, <family>.nwk)
  E = non-trivial unrooted splits of the estimated ML tree
  FN = |R - E|, FP = |E - R|, normalized_RF = (FN + FP) / (|R| + |E|)
  support_weighted_FN = sum of w(s) over s in R - E / sum of w(s) over s in R, where w(s) is the
  number of the reference-alignment bootstrap trees (<family>.ufboot, 1,000) that contain s.
Families with fewer than 4 sequences are skipped (no non-trivial splits). Leaf sets must match.
--check CSV compares every computed value with an earlier table (e.g. MAFFT's tree_metrics.csv).
"""
import argparse
import csv
import math
import os
import sys
from collections import Counter

from common import parse_newick, splits

COLS = ["dataset", "family", "method", "n_sequences", "reference_splits", "estimated_splits",
        "FN", "FP", "normalized_RF", "support_weighted_FN"]


def family_metrics(fam, tree_path, topo_path, ufboot_path):
    taxa_r, R = splits(parse_newick(open(topo_path).read()))
    taxa_e, E = splits(parse_newick(open(tree_path).read()))
    if taxa_r != taxa_e:
        raise ValueError(f"{fam}: leaf sets differ ({len(taxa_r ^ taxa_e)} labels)")
    w = Counter()
    nboot = 0
    with open(ufboot_path) as fh:
        for line in fh:
            if not line.strip():
                continue
            taxa_b, B = splits(parse_newick(line))
            if taxa_b != taxa_r:
                raise ValueError(f"{fam}: bootstrap tree leaf set differs")
            nboot += 1
            for s in B & R:
                w[s] += 1
    FN, FP = len(R - E), len(E - R)
    tot = sum(w[s] for s in R)
    return {"n_sequences": len(taxa_r), "reference_splits": len(R), "estimated_splits": len(E),
            "FN": FN, "FP": FP, "normalized_RF": (FN + FP) / (len(R) + len(E)),
            "support_weighted_FN": (sum(w[s] for s in R - E) / tot) if tot else float("nan"),
            "bootstrap_trees": nboot}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--trees", required=True)
    ap.add_argument("--method", required=True)
    ap.add_argument("--dataset", default="BAliBASE")
    ap.add_argument("--ref_topologies", required=True)
    ap.add_argument("--ref_ufboot", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--families", default="", help="optional file with one family per line")
    ap.add_argument("--check", default="", help="CSV of earlier results to compare with")
    a = ap.parse_args()

    fams = sorted(f[:-9] for f in os.listdir(a.trees) if f.endswith(".treefile"))
    if a.families:
        keep = {l.strip() for l in open(a.families) if l.strip()}
        fams = [f for f in fams if f in keep]
    rows, issues = [], []
    for fam in fams:
        topo = os.path.join(a.ref_topologies, f"{fam}.nwk")
        ub = os.path.join(a.ref_ufboot, f"{fam}.ufboot")
        if not (os.path.exists(topo) and os.path.exists(ub)):
            continue                                             # e.g. test runs, non-benchmark prefixes
        try:
            m = family_metrics(fam, os.path.join(a.trees, f"{fam}.treefile"), topo, ub)
        except ValueError as e:
            issues.append((fam, str(e))); continue
        if m["n_sequences"] < 4:
            issues.append((fam, "Excluded: fewer than four sequences")); continue
        rows.append({"dataset": a.dataset, "family": fam, "method": a.method,
                     **{k: m[k] for k in COLS[3:]}})
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=COLS); wr.writeheader(); wr.writerows(rows)
    with open(os.path.splitext(a.out)[0] + "_issues.csv", "w", newline="") as f:
        wr = csv.writer(f); wr.writerow(["dataset", "family", "issue"])
        wr.writerows((a.dataset, fam, msg) for fam, msg in issues)
    print(f"{len(rows)} families -> {a.out}; {len(issues)} issues")
    if rows:
        mean = lambda k: sum(r[k] for r in rows) / len(rows)
        print(f"mean normalized_RF {mean('normalized_RF'):.4f}, mean support_weighted_FN {mean('support_weighted_FN'):.4f}")

    if a.check:
        old = {r["family"]: r for r in csv.DictReader(open(a.check))}
        worst, compared = 0.0, 0
        for r in rows:
            o = old.get(r["family"])
            if o is None:
                continue
            compared += 1
            for k in COLS[3:]:
                d = abs(float(o[k]) - float(r[k]))
                if d > 1e-9:
                    print(f"  MISMATCH {r['family']} {k}: {o[k]} vs {r[k]}")
                worst = max(worst, d)
        print(f"check: {compared} families compared with {a.check}; largest difference {worst:.2e}")
        sys.exit(1 if worst > 1e-9 else 0)


if __name__ == "__main__":
    main()
