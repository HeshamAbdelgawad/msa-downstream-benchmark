#!/usr/bin/env python3
"""
ESMFold stage for the ARIES/BAliBASE structure-alignment pipeline, split into
three modes so the GPU part can run as a SLURM array job.

  plan      CPU. Scan inputs/, pick the families ARIES also uses (max_len<=1022),
            deduplicate sequences, write todo.tsv + families.tsv.
  fold      GPU. Fold shard SHARD_ID of todo.tsv into cache/<sha1>.pdb.
            Idempotent and preemption-safe: writes to a temp file then renames,
            and skips anything already cached.
  assemble  CPU. Hard-link cache entries into structures/<FAMILY>/<HEADER>.pdb,
            which is what FoldMason consumes.

BAliBASE reuses sequences across families: on the comparable subset that is
4,729 sequence instances but only 3,082 distinct sequences, so folding unique
sequences saves about a third of the GPU time. The cache also means a preempted
scavenger job loses at most one sequence.
"""
import argparse, hashlib, os, shutil, sys, time


def read_fasta(path):
    """Ordered list of (header, sequence). Header = first whitespace-delimited token."""
    recs, name, buf = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(buf)))
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line)
    if name is not None:
        recs.append((name, "".join(buf)))
    return recs


def families(inputs, max_len):
    """Yield (family, records) for families whose longest sequence fits max_len."""
    for fname in sorted(f for f in os.listdir(inputs) if f.endswith((".fasta", ".fa"))):
        recs = read_fasta(os.path.join(inputs, fname))
        longest = max(len(s) for _, s in recs)
        yield os.path.splitext(fname)[0], recs, longest <= max_len


# Residue letters to pass through when the model's vocabulary has them; anything else
# (lowercase is upper-cased first; then e.g. J, *, digits, gap characters, and B/Z/U/O when
# the vocabulary lacks them, as facebook/esmfold_v1's does) is folded as X. One letter in,
# one residue out, so lengths never change and the scorer can still re-thread the originals.
ESM_RESIDUES = set("ACDEFGHIKLMNPQRSTVWYXBZUO")
REQUIRED = set("ACDEFGHIKLMNPQRSTVWYX")       # the 20 standard residues plus X must be there


def encode_for_esm(tok, seq):
    """input_ids / attention_mask for one sequence, built per residue from the vocabulary.
    Calling the tokenizer on the raw string broke on some transformers versions (an id of
    None -> "Unable to create tensor"); looking each letter up directly avoids that."""
    import torch
    vocab = tok.get_vocab()
    known = ESM_RESIDUES & set(vocab)
    clean = "".join(c if c in known else "X" for c in seq.upper())
    ids = [vocab[c] for c in clean]
    t = torch.tensor([ids], dtype=torch.long)
    return {"input_ids": t, "attention_mask": torch.ones_like(t)}, sum(a != b for a, b in zip(seq, clean))


def sha1(seq):
    return hashlib.sha1(seq.encode()).hexdigest()


# ------------------------------------------------------------------ plan ----

def do_plan(args):
    os.makedirs(args.out, exist_ok=True)
    uniq, kept, skipped = {}, [], []
    for fam, recs, ok in families(args.inputs, args.max_len):
        if not ok:
            skipped.append((fam, max(len(s) for _, s in recs)))
            continue
        kept.append(fam)
        for _, seq in recs:
            uniq.setdefault(sha1(seq), seq)

    # shortest first: array tasks then finish their quick work early, and an
    # OOM on the long tail costs you the end of a shard, not the whole shard.
    order = sorted(uniq.items(), key=lambda kv: len(kv[1]))
    with open(os.path.join(args.out, "todo.tsv"), "w") as fh:
        for h, seq in order:
            fh.write(f"{h}\t{len(seq)}\t{seq}\n")
    with open(os.path.join(args.out, "families.tsv"), "w") as fh:
        for fam in kept:
            fh.write(fam + "\n")
    with open(os.path.join(args.out, "skipped_too_long.tsv"), "w") as fh:
        fh.write("family\tmax_len\n")
        for fam, n in skipped:
            fh.write(f"{fam}\t{n}\n")

    res = sum(len(s) for s in uniq.values())
    print(f"families kept      : {len(kept)}  (skipped {len(skipped)} over --max-len {args.max_len})")
    print(f"unique sequences   : {len(uniq)}   ({res:,} residues)")
    print(f"longest sequence   : {len(order[-1][1])} aa")
    print(f"wrote {args.out}/todo.tsv, families.tsv, skipped_too_long.tsv")


# ------------------------------------------------------------------ fold ----

def do_fold(args):
    cache = os.path.join(args.out, "cache")
    os.makedirs(cache, exist_ok=True)

    rows = []
    with open(os.path.join(args.out, "todo.tsv")) as fh:
        for i, line in enumerate(fh):
            if i % args.num_shards != args.shard_id:
                continue
            h, _, seq = line.rstrip("\n").split("\t")
            if not os.path.exists(os.path.join(cache, h + ".pdb")):
                rows.append((h, seq))

    print(f"shard {args.shard_id}/{args.num_shards}: {len(rows)} sequence(s) left to fold", flush=True)
    if not rows:
        return

    import torch
    from transformers import AutoTokenizer, EsmForProteinFolding

    tok = AutoTokenizer.from_pretrained(args.model)
    model = EsmForProteinFolding.from_pretrained(args.model, low_cpu_mem_usage=True).eval()
    dev = "cuda" if torch.cuda.is_available() else "cpu"
    model = model.to(dev)
    if dev == "cuda":
        model.esm = model.esm.half()          # ESM-2 trunk in fp16: large memory win
        torch.backends.cuda.matmul.allow_tf32 = True
        name = torch.cuda.get_device_name(0)
        gib = torch.cuda.get_device_properties(0).total_memory / 2**30
        print(f"device: {name} ({gib:.0f} GiB)", flush=True)
        if gib < 20:
            print("WARNING: ESMFold wants ~16-24 GiB; expect OOM on longer chains "
                  "(request a 24 GiB+ card, or lower --chunk-size)", file=sys.stderr, flush=True)
    if args.chunk_size:
        model.trunk.set_chunk_size(args.chunk_size)
    vocab = set(tok.get_vocab())
    missing = sorted(REQUIRED - vocab)
    if missing:
        sys.exit(f"tokenizer vocabulary lacks residue letters {missing}; check --model")
    odd = sorted({c for _, s in rows for c in s.upper() if c not in ESM_RESIDUES & vocab})
    if odd:
        print(f"non-standard letters in this shard, folded as X: {odd}", flush=True)

    t0, done, oom = time.time(), 0, []
    for h, seq in rows:
        final = os.path.join(cache, h + ".pdb")
        if os.path.exists(final):          # another shard or an earlier attempt got it
            continue
        try:
            enc, _ = encode_for_esm(tok, seq)
            enc = {k: v.to(dev) for k, v in enc.items()}
            kw = {} if args.num_recycles is None else {"num_recycles": args.num_recycles}
            with torch.no_grad():
                out = model(**enc, **kw)
            pdb = model.output_to_pdb(out)[0]
            # write-then-rename: a preempted job never leaves a half-written PDB
            tmp = f"{final}.{os.getpid()}.part"
            with open(tmp, "w") as fh:
                fh.write(pdb)
            os.replace(tmp, final)
            done += 1
        except torch.cuda.OutOfMemoryError:
            torch.cuda.empty_cache()
            oom.append((h, len(seq)))
            print(f"  OOM at length {len(seq)} ({h})", file=sys.stderr, flush=True)
        if done and done % 25 == 0:
            el = time.time() - t0
            print(f"  {done} folded, {el/60:.1f} min, {el/done:.1f} s/seq", flush=True)

    print(f"shard {args.shard_id} finished: {done} folded, {len(oom)} OOM, "
          f"{(time.time()-t0)/60:.1f} min", flush=True)
    if oom:
        with open(os.path.join(args.out, f"oom.shard{args.shard_id}.tsv"), "w") as fh:
            for h, n in oom:
                fh.write(f"{h}\t{n}\n")


# -------------------------------------------------------------- assemble ----

def do_assemble(args):
    cache = os.path.join(args.out, "cache")
    root = os.path.join(args.out, "structures")
    os.makedirs(root, exist_ok=True)
    complete, incomplete = 0, []
    with open(os.path.join(args.out, "families.tsv")) as fh:
        keep = {l.strip() for l in fh if l.strip()}

    for fam, recs, _ in families(args.inputs, args.max_len):
        if fam not in keep:
            continue
        fam_dir = os.path.join(root, fam)
        os.makedirs(fam_dir, exist_ok=True)
        missing = []
        for name, seq in recs:
            src = os.path.join(cache, sha1(seq) + ".pdb")
            # FoldMason names each structure after the file stem, so the stem must
            # be exactly the FASTA header or the MSA cannot be mapped back for scoring.
            dst = os.path.join(fam_dir, f"{name}.pdb")
            if not os.path.exists(src):
                missing.append(name)
                continue
            if os.path.exists(dst):
                continue
            try:
                os.link(src, dst)          # same filesystem: no extra space
            except OSError:
                shutil.copyfile(src, dst)
        if missing:
            incomplete.append((fam, missing))
        else:
            complete += 1

    with open(os.path.join(args.out, "incomplete.tsv"), "w") as fh:
        fh.write("family\tmissing\n")
        for fam, missing in incomplete:
            fh.write(f"{fam}\t{','.join(missing)}\n")

    print(f"complete families  : {complete}")
    print(f"incomplete families: {len(incomplete)}  (listed in {args.out}/incomplete.tsv)")
    if incomplete:
        print("  rerun the fold stage — these are usually OOM casualties")
    print(f"structures in {root}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["plan", "fold", "assemble"])
    ap.add_argument("--inputs", help="datasets/BAliBASE/inputs (plan, assemble)")
    ap.add_argument("--out", required=True, help="work directory on network scratch")
    ap.add_argument("--max-len", type=int, default=1022,
                    help="skip families with a longer sequence; 1022 matches ARIES's default")
    ap.add_argument("--shard-id", type=int, default=0)
    ap.add_argument("--num-shards", type=int, default=1)
    ap.add_argument("--chunk-size", type=int, default=None, help="ESMFold trunk chunk size, e.g. 64")
    ap.add_argument("--num-recycles", type=int, default=None)
    ap.add_argument("--model", default="facebook/esmfold_v1")
    args = ap.parse_args()

    if args.mode in ("plan", "assemble") and not args.inputs:
        ap.error(f"--inputs is required for mode {args.mode}")
    {"plan": do_plan, "fold": do_fold, "assemble": do_assemble}[args.mode](args)


if __name__ == "__main__":
    main()
