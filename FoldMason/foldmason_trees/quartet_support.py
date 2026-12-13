"""Quartet agreement and strong branch support of estimated trees, against the reference topologies.

  python quartet_support.py --trees DIR --method LABEL --ref_topologies DIR --out CSV
                            [--dataset BAliBASE] [--families FILE] [--threshold 95] [--check CSV]

For each <family>.treefile in --trees (IQ-TREE ML trees, UFBoot supports on internal branches) and
<family>.nwk in --ref_topologies:

Quartet agreement
  Every set of 4 leaves {a,b,c,d} has one of three resolved topologies (ab|cd, ac|bd, ad|bc) in a
  tree, or none if a polytomy leaves it unresolved. It is read from the four-point condition on
  edge-count distances: the pairing with the strictly smallest D(a,b)+D(c,d) is the topology.
    quartet_agreement = quartets resolved the same way in both trees / all quartets
  Also reported: quartets resolved differently, and quartets unresolved in either tree. All
  C(n,4) quartets are counted exactly (n <= 142 here: at most 16.4 M per family).

Strong branch support
  Every non-trivial split (internal branch) of the estimated tree with its UFBoot support (the last
  '/'-field of the internal node label, so 'SH-aLRT/UFBoot' labels work too).
    strong_fraction  = branches with support >= --threshold / all internal branches
    strong_precision = strong branches that are in the reference / strong branches
    strong_recall    = reference branches recovered with strong support / reference branches
    mean_support     = mean UFBoot support of the internal branches

Families with fewer than 4 sequences are skipped (no quartets, no internal branches). Leaf sets of
the two trees must match. --check CSV: compare FN/FP from these splits with tree_metrics.py's table.
"""
import argparse
import csv
import math
import os
import sys

import numpy as np

COLS = ["dataset", "family", "method", "n_sequences", "quartets", "quartets_same", "quartets_different",
        "quartets_unresolved_estimate", "quartets_unresolved_reference", "quartet_agreement",
        "internal_branches", "strong_branches", "strong_fraction", "strong_correct", "strong_precision",
        "reference_branches", "strong_recall", "mean_support"]


# ------------------------------------------------------------------ Newick with support labels
def parse_newick(text):
    """Nodes: (name, None, None) for a leaf; (None, [children], label) for an internal node."""
    s = text.strip().rstrip(";").strip()
    pos = 0

    def token():
        nonlocal pos
        if pos < len(s) and s[pos] == "'":
            end = s.index("'", pos + 1)
            name, pos = s[pos + 1:end], end + 1
        else:
            start = pos
            while pos < len(s) and s[pos] not in ",():;":
                pos += 1
            name = s[start:pos]
        if pos < len(s) and s[pos] == ":":                 # branch length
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
            if s[pos] != ")":
                raise ValueError(f"bad Newick near character {pos}")
            pos += 1
            return (None, kids, token())
        return (token(), None, None)

    return node()


def support_value(label, field):
    if not label:
        return None
    try:
        return float(label.split("/")[field])
    except (ValueError, IndexError):
        return None


def splits_with_support(tree, field):
    """(sorted leaves, {split: support}); a split is the side without the smallest leaf, as in
    common.splits, so the sets compare directly with tree_metrics.py's."""
    leaves = []

    def collect(n):
        if n[1] is None:
            leaves.append(n[0])
        else:
            for c in n[1]:
                collect(c)
    collect(tree)
    taxa = frozenset(leaves)
    if len(taxa) != len(leaves):
        raise ValueError("duplicate leaf labels")
    anchor = min(taxa)
    out = {}

    def walk(n, is_root):
        if n[1] is None:
            return frozenset([n[0]])
        below = frozenset().union(*(walk(c, False) for c in n[1]))
        if not is_root and 2 <= len(below) <= len(taxa) - 2:
            sp = below if anchor not in below else taxa - below
            sup = support_value(n[2], field)
            prev = out.get(sp)                          # a bifurcating root gives one split twice
            out[sp] = sup if prev is None else (prev if sup is None else max(prev, sup))
        return below
    walk(tree, True)
    return sorted(taxa), out


# ------------------------------------------------------------------ quartets
def leaf_distances(tree, order):
    """Edge-count distances between leaves (rows and columns in `order`)."""
    adj, leaf_id = [], {}

    def build(n):
        i = len(adj); adj.append([])
        if n[1] is None:
            leaf_id[n[0]] = i
        else:
            for c in n[1]:
                j = build(c)
                adj[i].append(j); adj[j].append(i)
        return i
    build(tree)
    n = len(order)
    D = np.zeros((n, n), dtype=np.int32)
    for a, name in enumerate(order):
        dist = [-1] * len(adj); dist[leaf_id[name]] = 0
        frontier = [leaf_id[name]]
        while frontier:
            nxt = []
            for u in frontier:
                for v in adj[u]:
                    if dist[v] < 0:
                        dist[v] = dist[u] + 1; nxt.append(v)
            frontier = nxt
        D[a] = [dist[leaf_id[x]] for x in order]
    return D


def quartet_topologies(D, a, b, c, d):
    """0: ab|cd, 1: ac|bd, 2: ad|bc, -1: unresolved (four-point condition on edge counts)."""
    s = np.stack([D[a, b] + D[c, d], D[a, c] + D[b, d], D[a, d] + D[b, c]])
    best = s.argmin(0)
    smin = s.min(0)
    unique = (s == smin).sum(0) == 1
    return np.where(unique, best, -1)


def quartet_counts(D1, D2):
    """Over all C(n,4) quartets: (total, same, different, unresolved in 1, unresolved in 2)."""
    n = D1.shape[0]
    # all triples j<k<l once, then every first leaf i < j
    tri = np.array([(x, y, z) for x in range(n) for y in range(x + 1, n) for z in range(y + 1, n)],
                   dtype=np.int32).reshape(-1, 3)
    tot = same = diff = u1 = u2 = 0
    for i in range(n - 3):
        t = tri[tri[:, 0] > i]
        a = np.full(len(t), i, dtype=np.int32)
        b, c, d = t[:, 0], t[:, 1], t[:, 2]
        q1, q2 = quartet_topologies(D1, a, b, c, d), quartet_topologies(D2, a, b, c, d)
        r1, r2 = q1 >= 0, q2 >= 0
        tot += len(t)
        same += int(((q1 == q2) & r1).sum())
        diff += int(((q1 != q2) & r1 & r2).sum())
        u1 += int((~r1).sum()); u2 += int((~r2).sum())
    return tot, same, diff, u1, u2


# ------------------------------------------------------------------ per family
def family_metrics(fam, est_path, ref_path, threshold, field):
    est, ref = parse_newick(open(est_path).read()), parse_newick(open(ref_path).read())
    order, E = splits_with_support(est, field)
    order_r, R = splits_with_support(ref, field)
    if order != order_r:
        raise ValueError(f"{fam}: leaf sets differ ({len(set(order) ^ set(order_r))} labels)")
    n = len(order)
    if n < 4:
        return None
    tot, same, diff, ue, ur = quartet_counts(leaf_distances(est, order), leaf_distances(ref, order))
    sup = [v for v in E.values() if v is not None]
    strong = {s for s, v in E.items() if v is not None and v >= threshold}
    correct = strong & set(R)
    nan = float("nan")
    return {"n_sequences": n, "quartets": tot, "quartets_same": same, "quartets_different": diff,
            "quartets_unresolved_estimate": ue, "quartets_unresolved_reference": ur,
            "quartet_agreement": same / tot,
            "internal_branches": len(E), "strong_branches": len(strong),
            "strong_fraction": len(strong) / len(E) if E else nan,
            "strong_correct": len(correct),
            "strong_precision": len(correct) / len(strong) if strong else nan,
            "reference_branches": len(R),
            "strong_recall": len(correct) / len(R) if R else nan,
            "mean_support": sum(sup) / len(sup) if sup else nan,
            "_FN": len(set(R) - set(E)), "_FP": len(set(E) - set(R)),
            "_unlabelled": len(E) - len(sup)}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--trees", required=True, help="folder of <family>.treefile")
    ap.add_argument("--method", required=True)
    ap.add_argument("--dataset", default="BAliBASE")
    ap.add_argument("--ref_topologies", required=True, help="folder of <family>.nwk")
    ap.add_argument("--out", required=True)
    ap.add_argument("--families", default="", help="optional file with one family per line")
    ap.add_argument("--threshold", type=float, default=95, help="strong support: UFBoot >= this")
    ap.add_argument("--support_field", type=int, default=-1,
                    help="which '/'-field of a node label is the support (-1 = last, UFBoot)")
    ap.add_argument("--check", default="", help="tree_metrics.py CSV to compare FN/FP with")
    a = ap.parse_args()

    fams = sorted(f[:-9] for f in os.listdir(a.trees) if f.endswith(".treefile"))
    if a.families:
        keep = {l.strip() for l in open(a.families) if l.strip()}
        fams = [f for f in fams if f in keep]
    rows, issues, extra = [], [], {}
    for fam in fams:
        ref = os.path.join(a.ref_topologies, f"{fam}.nwk")
        if not os.path.exists(ref):
            continue
        try:
            m = family_metrics(fam, os.path.join(a.trees, f"{fam}.treefile"), ref, a.threshold, a.support_field)
        except ValueError as e:
            issues.append((fam, str(e))); continue
        if m is None:
            issues.append((fam, "Excluded: fewer than four sequences")); continue
        if m["_unlabelled"]:
            issues.append((fam, f"{m['_unlabelled']} internal branches without a support value"))
        extra[fam] = (m.pop("_FN"), m.pop("_FP")); m.pop("_unlabelled")
        rows.append({"dataset": a.dataset, "family": fam, "method": a.method, **m})
        print(f"  {fam}: n={m['n_sequences']} quartet agreement {m['quartet_agreement']:.3f}, "
              f"strong {m['strong_branches']}/{m['internal_branches']}", flush=True)

    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=COLS); wr.writeheader(); wr.writerows(rows)
    with open(os.path.splitext(a.out)[0] + "_issues.csv", "w", newline="") as f:
        wr = csv.writer(f); wr.writerow(["dataset", "family", "issue"])
        wr.writerows((a.dataset, fam, msg) for fam, msg in issues)
    print(f"{len(rows)} families -> {a.out}; {len(issues)} issues")

    def mean(k):
        v = [r[k] for r in rows if not (isinstance(r[k], float) and math.isnan(r[k]))]
        return (sum(v) / len(v), len(v)) if v else (float("nan"), 0)
    for k in ["quartet_agreement", "strong_fraction", "strong_precision", "strong_recall", "mean_support"]:
        m, n = mean(k)
        print(f"mean {k}: {m:.4f} (n={n})")
    if rows:
        print(f"pooled quartet agreement: {sum(r['quartets_same'] for r in rows) / sum(r['quartets'] for r in rows):.4f}")

    if a.check:
        old = {r["family"]: r for r in csv.DictReader(open(a.check))}
        bad = compared = 0
        for fam, (fn, fp) in extra.items():
            o = old.get(fam)
            if o is None:
                continue
            compared += 1
            if (int(o["FN"]), int(o["FP"])) != (fn, fp):
                bad += 1; print(f"  MISMATCH {fam}: FN/FP {o['FN']}/{o['FP']} vs {fn}/{fp}")
        print(f"check: {compared} families compared with {a.check}; {bad} mismatches")
        sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
