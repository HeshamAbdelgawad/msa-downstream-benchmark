#!/usr/bin/env python3
"""
Score FoldMason (or any structure-based) alignments against BAliBASE references
using ARIES's own SP/TC code, so the numbers are directly comparable to what
`aries`/`run_aries.py` prints.

Run from inside the ARIES repo (it imports msa_tools / scoring), in the ARIES env:

    python score_structural_msa.py \
        --inputs datasets/BAliBASE/inputs \
        --refs   datasets/BAliBASE/reference_outputs \
        --pred   work/bali/msa --pred-suffix _aa.fa \
        --xml    datasets/BAliBASE/xml \
        --csv    work/bali/foldmason_scores.csv

    # sanity check: feeding the references back in must give SP=TC=1.000
    python score_structural_msa.py --inputs ... --refs ... --selftest

--drop-nonstandard (a sensitivity check, as msa_metrics.py --drop_nonstandard in foldmason_trees):
residues other than the 20 standard amino acids (X, B, Z, ...) become gaps in both the reference
and the prediction before scoring, for the full-length and the core-block scores alike, so no
residue that ESMFold cannot model is scored. Columns are kept (columns with fewer than two
residues never count), so core-block positions are unchanged. Use it with the repaired alignments
(foldmason_trees work/<dataset>/alignments, --pred-suffix .fasta), which hold every input residue.
"""
import argparse, csv, os, re, sys
from collections import OrderedDict

from msa_tools import multiple_sp_score, multiple_tc_score
from scoring import load_core_domain, project_to_domain
from pr_metrics import sp_prf, tc_prf, assert_matches_aries

GAPS = "-."
STD = set("ACDEFGHIKLMNPQRSTVWY")


def std_only(rows):
    """Non-standard residues -> gaps (columns kept). Returns (rows, residues removed)."""
    out = ["".join(c if (c in STD or c in GAPS) else "-" for c in r) for r in rows]
    return out, sum(len(ungap(a)) - len(ungap(b)) for a, b in zip(rows, out))


def read_fasta(path):
    recs, name, buf = OrderedDict(), None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    recs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line)
    if name is not None:
        recs[name] = "".join(buf)
    return OrderedDict((k, v.upper().replace("*", "")) for k, v in recs.items())


def ungap(s):
    return "".join(c for c in s if c not in GAPS)


FLOAT = re.compile(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?")


def read_lddt(path):
    """Pull FoldMason's average LDDT out of saved msa2lddt stdout.

    The exact stdout format is not documented, so this is deliberately lenient:
    prefer the last number on the last line mentioning LDDT, else the last number
    anywhere in the file. Returns None if there is no number at all, and the
    caller warns with the filename so you can check the real format once.
    """
    try:
        text = open(path).read()
    except OSError:
        return None
    lines = [l for l in text.splitlines() if l.strip()]
    for line in reversed(lines):
        if "lddt" in line.lower():
            nums = FLOAT.findall(line)
            if nums:
                return float(nums[-1])
    nums = FLOAT.findall(text)
    return float(nums[-1]) if nums else None


def restore_residues(aligned, true_seq):
    """Keep the gap layout the aligner produced, but put the input's own residues back.

    FoldMason reads residues out of the PDB, so anything ESMFold wrote as UNK (and
    BAliBASE's B/Z/X positions) can come back as 'X' and no longer match the input.
    ARIES's pairwise_sp_score asserts ungapped(ref) == ungapped(pred), so a single
    changed character aborts scoring. Column assignments are unaffected by residue
    identity, so re-threading the original residues is safe; it fails loudly if the
    lengths disagree, which would mean a genuinely different sequence.
    """
    if ungap(aligned) == true_seq:
        return aligned
    if len(ungap(aligned)) != len(true_seq):
        raise ValueError(f"length mismatch: aligned has {len(ungap(aligned))} residues, input has {len(true_seq)}")
    it = iter(true_seq)
    return "".join("-" if c in GAPS else next(it) for c in aligned)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inputs", required=True)
    ap.add_argument("--refs", required=True)
    ap.add_argument("--pred", help="folder of predicted alignments (omit with --selftest)")
    ap.add_argument("--pred-suffix", default="_aa.fa", help="FoldMason writes <FAMILY>_aa.fa")
    ap.add_argument("--xml", help="datasets/BAliBASE/xml — adds BAliBASE core-block SP/TC")
    ap.add_argument("--max-len", type=int, default=1022, help="skip families ARIES also skips")
    ap.add_argument("--csv")
    ap.add_argument("--selftest", action="store_true", help="score the references against themselves")
    ap.add_argument("--lddt-dir", help="folder of saved msa2lddt output, adds an lddt column")
    ap.add_argument("--drop-nonstandard", action="store_true",
                    help="score standard residues only (X, B, Z, ... removed from reference and prediction)")
    ap.add_argument("--check-metrics", action="store_true",
                    help="assert our recall reproduces ARIES's SP/TC exactly, per family")
    args = ap.parse_args()

    rows, failures, lddt_unparsed, lddt_missing = [], [], [], []
    for fname in sorted(os.listdir(args.inputs)):
        if not fname.endswith((".fasta", ".fa")):
            continue
        fam = os.path.splitext(fname)[0]
        inp = read_fasta(os.path.join(args.inputs, fname))
        inp = OrderedDict((k, ungap(v)) for k, v in inp.items())
        if max(len(s) for s in inp.values()) > args.max_len:
            continue

        ref_path = os.path.join(args.refs, fam + ".aln")
        if not os.path.exists(ref_path):
            failures.append((fam, "no reference")); continue
        ref = read_fasta(ref_path)

        if args.selftest:
            pred = OrderedDict((k, v) for k, v in ref.items())
        else:
            pred_path = os.path.join(args.pred, fam + args.pred_suffix)
            if not os.path.exists(pred_path):
                failures.append((fam, "no prediction")); continue
            pred = read_fasta(pred_path)

        # FoldMason emits sequences in its own (tree) order; realign to the input order.
        missing = [k for k in inp if k not in pred]
        if missing:
            failures.append((fam, f"{len(missing)} sequence(s) absent from prediction")); continue
        try:
            pred_rows = [restore_residues(pred[k], inp[k]) for k in inp]
        except ValueError as e:
            failures.append((fam, str(e))); continue

        ids = list(inp.keys())
        row = {"family": fam, "rv": fam[:4], "n_seqs": len(ids),
               "aln_len": len(pred_rows[0]) if pred_rows else 0}

        # --- full-length SP/TC on the sequences the reference covers ----------
        ref_indices = [i for i, k in enumerate(ids) if k in ref]
        if ref_indices:
            ref_ordered = [ref[ids[i]] for i in ref_indices]
            eval_rows = [pred_rows[i] for i in ref_indices]
            if args.drop_nonstandard:          # same residues in both, so the same ones go
                ref_ordered, row["dropped_residues"] = std_only(ref_ordered)
                eval_rows, _ = std_only(eval_rows)
            try:
                # sp/tc are ARIES's own numbers; sp == sp_recall by construction
                row["sp"] = multiple_sp_score(ref_ordered, eval_rows, normalize=True)
                row["tc"] = multiple_tc_score(ref_ordered, eval_rows, normalize=True)
                if args.check_metrics:
                    assert_matches_aries(ref_ordered, eval_rows)
                row["sp_prec"], row["sp_rec"], row["sp_f1"] = sp_prf(ref_ordered, eval_rows)
                row["tc_prec"], row["tc_rec"], row["tc_f1"] = tc_prf(ref_ordered, eval_rows)
                row["spfn"] = 1.0 - row["sp_rec"]      # FastSP conventions
                row["spfp"] = 1.0 - row["sp_prec"]
            except AssertionError as e:
                failures.append((fam, f"scoring assertion: {e}")); continue
        else:
            failures.append((fam, "no overlapping ids with reference")); continue

        # --- BAliBASE core-block SP/TC (this is the headline BAliBASE metric) --
        if args.xml:
            xml_path = os.path.join(args.xml, f"RV{fam[2:4]}", f"{fam}.xml")
            loaded = load_core_domain(xml_path, ids)
            if loaded:
                targets, domain_ref, idx_sets = loaded
                proj = project_to_domain(pred_rows, idx_sets, targets)
                if proj is not None and args.drop_nonstandard:
                    domain_ref, _ = std_only(domain_ref)
                    proj, _ = std_only(proj)
                if proj is not None:
                    row["core_sp"] = multiple_sp_score(domain_ref, proj, normalize=True)
                    row["core_tc"] = multiple_tc_score(domain_ref, proj, normalize=True)
                    row["core_sp_prec"], row["core_sp_rec"], row["core_sp_f1"] = sp_prf(domain_ref, proj)
                    row["core_tc_prec"], row["core_tc_rec"], row["core_tc_f1"] = tc_prf(domain_ref, proj)

        if args.lddt_dir:
            lddt_path = os.path.join(args.lddt_dir, fam + ".txt")
            if not os.path.exists(lddt_path):
                lddt_missing.append(fam)
            else:
                val = read_lddt(lddt_path)
                if val is None:
                    lddt_unparsed.append(fam)
                else:
                    row["lddt"] = val

        rows.append(row)
        print(f"{fam}  n={row['n_seqs']:3d}  SP/recall={row['sp_rec']:.3f} prec={row['sp_prec']:.3f} "
              f"F1={row['sp_f1']:.3f}  TC={row['tc_rec']:.3f} TCprec={row['tc_prec']:.3f}"
              + (f"  coreF1={row['core_sp_f1']:.3f}" if "core_sp_f1" in row else ""))

    if not rows:
        print("nothing scored", file=sys.stderr); sys.exit(1)

    def mean(key):
        vals = [r[key] for r in rows if key in r]
        return sum(vals) / len(vals) if vals else float("nan")

    def table(title, keys, headers):
        print("\n" + title)
        print("-" * (11 + 6 + 9 * len(keys)))
        print(f"{'subset':10s} {'n':>5s}" + "".join(f"{h:>9s}" for h in headers))
        for rv in sorted({r["rv"] for r in rows}) + ["ALL"]:
            sub = rows if rv == "ALL" else [r for r in rows if r["rv"] == rv]
            g = lambda k: (lambda v: sum(v) / len(v) if v else float("nan"))([r[k] for r in sub if k in r])
            print(f"{rv:10s} {len(sub):5d}" + "".join(f"{g(k):9.3f}" for k in keys))

    print("\n" + "=" * 70)
    table("full-length, pair level (SP == recall)",
          ["sp_rec", "sp_prec", "sp_f1", "spfn", "spfp"],
          ["recall", "prec", "F1", "SPFN", "SPFP"])
    table("full-length, column level (TC == recall)",
          ["tc_rec", "tc_prec", "tc_f1"], ["recall", "prec", "F1"])
    if any("lddt" in r for r in rows):
        table("FoldMason LDDT (reference-free; the aligner's own objective)",
              ["lddt"], ["LDDT"])
    if any("core_sp_f1" in r for r in rows):
        table("BAliBASE core blocks, pair level",
              ["core_sp_rec", "core_sp_prec", "core_sp_f1"], ["recall", "prec", "F1"])
        table("BAliBASE core blocks, column level",
              ["core_tc_rec", "core_tc_prec", "core_tc_f1"], ["recall", "prec", "F1"])

    if lddt_missing:
        print(f"\nno LDDT file for {len(lddt_missing)} scored family/families "
              f"(first: {lddt_missing[0]}) — rerun stage 4 with WANT_LDDT=1")
    if lddt_unparsed:
        print(f"\nLDDT file present but no number found in {len(lddt_unparsed)} file(s), e.g. "
              f"{os.path.join(args.lddt_dir, lddt_unparsed[0] + '.txt')} — "
              f"check msa2lddt's actual output format and adjust read_lddt()")

    if args.drop_nonstandard:
        d = [r.get("dropped_residues", 0) for r in rows]
        print(f"\nstandard residues only: dropped {sum(d)} non-standard residues in {sum(x > 0 for x in d)} families")

    if failures:
        print(f"\n{len(failures)} family/families not scored:")
        for fam, why in failures[:15]:
            print(f"  {fam}: {why}")
        if len(failures) > 15:
            print(f"  ... and {len(failures) - 15} more")

    if args.csv:
        keys = ["family", "rv", "n_seqs", "aln_len",
                "sp", "tc", "core_sp", "core_tc",
                "sp_prec", "sp_rec", "sp_f1", "spfn", "spfp",
                "tc_prec", "tc_rec", "tc_f1",
                "core_sp_prec", "core_sp_rec", "core_sp_f1",
                "core_tc_prec", "core_tc_rec", "core_tc_f1", "lddt"]
        if args.drop_nonstandard:
            keys.append("dropped_residues")
        with open(args.csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
            w.writeheader()
            w.writerows(rows)
        print(f"\nper-family scores -> {args.csv}")


if __name__ == "__main__":
    main()
