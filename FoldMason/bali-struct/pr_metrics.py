"""
Precision / recall / F1 for MSA comparison, consistent with ARIES's SP and TC.

ARIES's multiple_sp_score normalises by the number of REFERENCE pairs:

    multiple_sp_score = correct_pairs / ref_pairs

which is exactly recall of the reference's homology pairs — the quantity the MSA
literature calls the SP score (SPS). It never counts the pairs the prediction
asserts that the reference does not, so it cannot see over-alignment: an
aligner that smashes everything into few columns recovers many reference pairs
while also inventing a great many wrong ones, and SP alone will not say so.

Precision supplies the missing denominator:

    precision = correct_pairs / pred_pairs          (the "modeler score", MS)
    recall    = correct_pairs / ref_pairs           (== ARIES's SP)
    F1        = harmonic mean

In FastSP's vocabulary, SPFN = 1 - recall and SPFP = 1 - precision.

The same asymmetry applies to TC (column recall), so tc_prf gives the column
analogue: what fraction of PREDICTED columns appear in the reference.

Pair and column semantics are copied from msa_tools.pairwise_sp_score and
msa_tools._msa_to_column_multiset so the recall numbers reproduce ARIES's to
the last digit; assert_matches_aries() checks that at runtime.
"""
from collections import Counter

GAP_CHARS = ("-", ".")


def _aligned_pairs(s1, s2):
    """Set of (residue_index_in_s1, residue_index_in_s2) pairs sharing a column."""
    assert len(s1) == len(s2), "mismatched aligned lengths"
    c1, c2, pairs = -1, -1, set()
    for a, b in zip(s1, s2):
        ga, gb = a in GAP_CHARS, b in GAP_CHARS
        if ga and gb:
            continue
        if ga:
            c2 += 1
        elif gb:
            c1 += 1
        else:
            c1 += 1
            c2 += 1
            pairs.add((c1, c2))
    return pairs


def sp_counts(refs, preds):
    """(correct, ref_total, pred_total) homology pairs, summed over all sequence pairs."""
    correct = ref_total = pred_total = 0
    for i in range(len(refs) - 1):
        for j in range(i + 1, len(refs)):
            rp = _aligned_pairs(refs[i], refs[j])
            pp = _aligned_pairs(preds[i], preds[j])
            correct += len(rp & pp)
            ref_total += len(rp)
            pred_total += len(pp)
    return correct, ref_total, pred_total


def _column_multiset(msa, min_residues=2):
    n_seq, L = len(msa), len(msa[0])
    assert all(len(s) == L for s in msa), "all sequences in an MSA must have equal aligned length"
    counters = [-1] * n_seq
    sigs = []
    for col in range(L):
        sig, non_gap = [], 0
        for s in range(n_seq):
            ch = msa[s][col]
            if ch in GAP_CHARS:
                sig.append(-1)
            else:
                counters[s] += 1
                sig.append(counters[s])
                non_gap += 1
        if non_gap >= min_residues:
            sigs.append(tuple(sig))
    return Counter(sigs)


def tc_counts(refs, preds, min_residues=2):
    """(correct, ref_total, pred_total) columns, as multisets of residue-index signatures."""
    ref_sig = _column_multiset(refs, min_residues)
    pred_sig = _column_multiset(preds, min_residues)
    correct = sum(min(n, pred_sig.get(sig, 0)) for sig, n in ref_sig.items())
    return correct, sum(ref_sig.values()), sum(pred_sig.values())


def _prf(correct, ref_total, pred_total):
    """Precision/recall/F1. Empty denominators give 0.0 rather than raising.

    pred_total == 0 is a real case, not a guard against nothing: an aligner that
    never puts two residues in one column asserts no homology at all. Precision
    is undefined there; 0.0 is the useful convention (it claimed nothing right).
    """
    recall = correct / ref_total if ref_total else 0.0
    precision = correct / pred_total if pred_total else 0.0
    f1 = (2 * precision * recall / (precision + recall)) if (precision + recall) else 0.0
    return precision, recall, f1


def sp_prf(refs, preds):
    return _prf(*sp_counts(refs, preds))


def tc_prf(refs, preds, min_residues=2):
    return _prf(*tc_counts(refs, preds, min_residues))


def assert_matches_aries(refs, preds, tol=1e-12):
    """Confirm our recall reproduces ARIES's SP and TC exactly. Raises on drift."""
    from msa_tools import multiple_sp_score, multiple_tc_score
    _, sp_rec, _ = sp_prf(refs, preds)
    _, tc_rec, _ = tc_prf(refs, preds)
    sp_ref = multiple_sp_score(refs, preds, normalize=True)
    tc_ref = multiple_tc_score(refs, preds, normalize=True)
    if abs(sp_rec - sp_ref) > tol:
        raise AssertionError(f"SP recall {sp_rec!r} != ARIES multiple_sp_score {sp_ref!r}")
    if abs(tc_rec - tc_ref) > tol:
        raise AssertionError(f"TC recall {tc_rec!r} != ARIES multiple_tc_score {tc_ref!r}")
