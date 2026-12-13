#!/usr/bin/env python3
"""Compare ARIES ML trees with ML trees inferred from curated alignments.

Inputs are read only. Metrics describe reference agreement, not known truth.
RF normalization: RF / (number of nontrivial splits in both trees combined).
Quartet agreement: (same resolved + both unresolved) / choose(n, 4).
Strong support: fraction of ARIES nontrivial splits with UFBoot >= 95.
Summary values are unweighted means across successfully evaluated families.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import statistics
import subprocess
import tempfile

import dendropy
from dendropy.calculate import treecompare


def read_tree(path, namespace):
    tree = dendropy.Tree.get(path=str(path), schema="newick",
                            taxon_namespace=namespace, rooting="force-unrooted",
                            preserve_underscores=True)
    labels = [node.taxon.label for node in tree.leaf_node_iter()]
    if len(labels) != len(set(labels)):
        raise ValueError(f"Duplicate leaf labels: {path}")
    return tree, set(labels)


def splits(tree):
    tree.encode_bipartitions()
    return {edge.bipartition.split_bitmask: edge.head_node.label
            for edge in tree.postorder_edge_iter()
            if not edge.bipartition.is_trivial()}


def simple_newick(node, names):
    # Safe temporary leaf names avoid semicolons/quotes in HOMSTRAD identifiers.
    if node.is_leaf():
        return names[node.taxon.label]
    return "(" + ",".join(simple_newick(c, names)
                          for c in node.child_node_iter()) + ")"


def quartet_counts(executable, first, second, directory):
    labels = sorted(node.taxon.label for node in first.leaf_node_iter())
    names = {label: f"L{i}" for i, label in enumerate(labels)}
    paths = [directory / "first.nwk", directory / "second.nwk"]
    for tree, path in zip([first, second], paths):
        path.write_text(simple_newick(tree.seed_node, names) + ";\n")
    result = subprocess.run([executable, "-v", *map(str, paths)],
                            capture_output=True, text=True, check=True,
                            timeout=300)
    fields = result.stdout.split()
    if len(fields) != 8:
        raise ValueError(f"Unexpected tqDist output: {result.stdout!r}; {result.stderr!r}")
    n, total, distance, agreed, unresolved = [int(fields[i]) for i in [0, 1, 2, 4, 6]]
    if n != len(labels) or total != math.comb(n, 4):
        raise ValueError("tqDist leaf or quartet count mismatch")
    if total <= 0 or distance + agreed + unresolved != total:
        raise ValueError("tqDist quartet counts do not sum correctly")
    return total, distance, agreed, unresolved


def self_test(executable, directory):
    examples = ["(a,b,(c,d)97);", "(a,c,(b,d)20);", "(a,b,c,d);"]
    namespace = dendropy.TaxonNamespace()
    trees = [dendropy.Tree.get(data=s, schema="newick", rooting="force-unrooted",
                              taxon_namespace=namespace) for s in examples]
    assert treecompare.symmetric_difference(trees[0], trees[0]) == 0
    assert treecompare.symmetric_difference(trees[0], trees[1]) == 2
    assert list(splits(trees[0]).values()) == ["97"]
    for a, b, expected in [(0, 0, (1, 0, 1, 0)),
                            (0, 1, (1, 1, 0, 0)),
                            (2, 2, (1, 0, 0, 1))]:
        assert quartet_counts(executable, trees[a], trees[b], directory) == expected


def evaluate(root, dataset, family, estimated_path, executable, directory):
    reference_path = root / "reference_results" / dataset / f"{family}.treefile"
    namespace = dendropy.TaxonNamespace()
    estimated, estimated_labels = read_tree(estimated_path, namespace)
    reference, reference_labels = read_tree(reference_path, namespace)
    if estimated_labels != reference_labels:
        raise ValueError("Leaf sets differ; no automatic pruning performed")
    if len(estimated_labels) < 4:
        raise ValueError("Fewer than four leaves")
    es, rs = splits(estimated), splits(reference)
    rf = treecompare.symmetric_difference(estimated, reference,
                                          is_bipartitions_updated=True)
    assert rf == len(set(es) ^ set(rs))
    denominator = len(es) + len(rs)
    normalized_rf = rf / denominator if denominator else 0.0
    supports = []
    for label in es.values():
        if label is None:
            raise ValueError("Missing support on an ARIES internal branch")
        support = float(label)
        if not math.isfinite(support) or not 0 <= support <= 100:
            raise ValueError(f"Unexpected branch support: {label}")
        supports.append(support)
    total, distance, agreed, unresolved = quartet_counts(
        executable, estimated, reference, directory)
    return dict(dataset=dataset, family=family, leaves=len(estimated_labels),
                rf_distance=rf, rf_denominator=denominator,
                normalized_rf=normalized_rf,
                quartet_total=total, quartet_distance=distance,
                quartets_same_resolved=agreed, quartets_both_unresolved=unresolved,
                quartet_agreement=(agreed + unresolved) / total,
                aries_internal_branches=len(supports),
                aries_strong_branches=sum(s >= 95 for s in supports),
                strong_branch_fraction=(sum(s >= 95 for s in supports) / len(supports)
                                        if supports else ""),
                aries_tree=str(estimated_path.relative_to(root)),
                reference_tree=str(reference_path.relative_to(root)),
                aries_sha256=hashlib.sha256(estimated_path.read_bytes()).hexdigest(),
                reference_sha256=hashlib.sha256(reference_path.read_bytes()).hexdigest())


def write_csv(path, rows, fields):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--limit", type=int)
    parser.add_argument("--outdir", default="tree_evaluation")
    args = parser.parse_args()
    root = args.root.resolve()
    output = root / args.outdir
    output.mkdir(parents=True, exist_ok=True)
    if any(output.iterdir()):
        raise RuntimeError(f"Output folder is not empty; use a new --outdir: {output}")
    executable = shutil.which("quartet_dist")
    if executable is None:
        raise RuntimeError("quartet_dist not found; activate iqtree-env")
    manifest = root / "reference_tree_families.tsv"
    entries = list(csv.reader(manifest.read_text().splitlines(), delimiter="\t"))
    if args.limit is not None:
        if args.limit < 1:
            raise ValueError("--limit must be positive")
        entries = entries[:args.limit]
    if len({tuple(e[:2]) for e in entries}) != len(entries):
        raise ValueError("Duplicate family entries")
    rows, errors = [], []
    with tempfile.TemporaryDirectory(prefix="aries-eval-") as temporary:
        directory = Path(temporary)
        self_test(executable, directory)
        print("Toy-tree checks passed (identical, conflicting, unresolved quartets).", flush=True)
        for dataset, family, estimated in entries:
            try:
                rows.append(evaluate(root, dataset, family, root / estimated,
                                     executable, directory))
            except Exception as error:
                errors.append(dict(dataset=dataset, family=family, error=str(error)))
            if (len(rows) + len(errors)) % 25 == 0:
                print(f"Checked {len(rows) + len(errors)} / {len(entries)}", flush=True)
    if rows:
        write_csv(output / "per_family.csv", rows, list(rows[0]))
    write_csv(output / "errors.csv", errors, ["dataset", "family", "error"])
    summaries = []
    for dataset in sorted({e[0] for e in entries}):
        group = [r for r in rows if r["dataset"] == dataset]
        if not group:
            continue
        summary = dict(dataset=dataset, trees_evaluated=len(group))
        for metric in ["normalized_rf", "quartet_agreement", "strong_branch_fraction"]:
            values = [r[metric] for r in group if r[metric] != ""]
            summary[metric] = statistics.mean(values) if values else ""
        summaries.append(summary)
        print(dataset + ": " + ", ".join(f"{k}={v:.3f}" if isinstance(v, float)
              else f"{k}={v}" for k, v in summary.items() if k != "dataset"))
    if summaries:
        write_csv(output / "summary.csv", summaries, list(summaries[0]))
    (output / "methods.txt").write_text(__doc__ + "\nSupport threshold: 95 (inclusive).\n"
        "Maximum-likelihood .treefile outputs; support is read from ARIES trees.\n"
        "Same leaf sets required; no automatic pruning, collapsing, or exclusions.\n"
        "Both-unresolved quartets count as agreement; their counts are retained.\n"
        "Families that fail evaluation are listed in errors.csv.\n")
    (output / "provenance.json").write_text(json.dumps(dict(
        dendropy_version=dendropy.__version__, quartet_executable=executable,
        manifest_sha256=hashlib.sha256(manifest.read_bytes()).hexdigest(),
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        requested_pairs=len(entries), successful_pairs=len(rows), failed_pairs=len(errors)), indent=2))
    print(f"Successful: {len(rows)} / {len(entries)}; errors: {len(errors)}")
    print(f"Saved results in: {output}")
    if errors:
        for error in errors[:5]:
            print(error)
        raise SystemExit(1)


if __name__ == "__main__":
    main()
