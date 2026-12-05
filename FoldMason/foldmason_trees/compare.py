"""Join FoldMason's scores with another arm's (MAFFT, Clustal Omega), family by family.

  python compare.py --fm_msa CSV [--fm_tree CSV] --other_msa CSV|TSV [--other_tree CSV]
                    --other_label MAFFT --dataset BAliBASE --out CSV

Rows are families scored for both methods in --dataset (tables keyed by dataset + family, or
by "case" for the Clustal Omega arm's TSVs). Tree columns appear when both tree tables are given.
Prints the means over the shared families; no test statistics.
"""
import argparse
import csv

MSA = ["SP", "Modeler", "TC"]
TREE = ["normalized_RF", "support_weighted_FN"]


def load(path, dataset):
    if not path:
        return {}
    rows = csv.DictReader(open(path), delimiter="\t" if path.endswith(".tsv") else ",")
    out = {}
    for r in rows:
        ds = r.get("dataset", dataset)
        if ds.lower() != dataset.lower():
            continue
        out[r.get("family") or r["case"]] = r
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fm_msa", required=True); ap.add_argument("--fm_tree", default="")
    ap.add_argument("--other_msa", required=True); ap.add_argument("--other_tree", default="")
    ap.add_argument("--other_label", required=True); ap.add_argument("--dataset", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    fm_m, ot_m = load(a.fm_msa, a.dataset), load(a.other_msa, a.dataset)
    fm_t, ot_t = load(a.fm_tree, a.dataset), load(a.other_tree, a.dataset)
    trees = bool(fm_t and ot_t)
    fams = sorted(fm_m.keys() & ot_m.keys())
    tag = a.other_label.lower().replace(" ", "_")
    rows = []
    for f in fams:
        r = {"dataset": a.dataset, "family": f, "n_sequences": fm_m[f]["n_sequences"]}
        for m in MSA:
            r[f"{m}_foldmason"] = float(fm_m[f][m]); r[f"{m}_{tag}"] = float(ot_m[f][m])
        if trees:
            for m in TREE:
                ok = f in fm_t and f in ot_t
                r[f"{m}_foldmason"] = float(fm_t[f][m]) if ok else ""
                r[f"{m}_{tag}"] = float(ot_t[f][m]) if ok else ""
        rows.append(r)
    if not rows:
        raise SystemExit("no family scored for both methods")
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print(f"{a.dataset}: {len(rows)} families scored for both FoldMason and {a.other_label} -> {a.out}")
    for m in MSA + (TREE if trees else []):
        xs = [(r[f"{m}_foldmason"], r[f"{m}_{tag}"]) for r in rows if r[f"{m}_foldmason"] != ""]
        print(f"  {m:22s} n={len(xs):4d}  FoldMason {sum(x for x, _ in xs)/len(xs):.4f}   "
              f"{a.other_label} {sum(y for _, y in xs)/len(xs):.4f}")


if __name__ == "__main__":
    main()
