"""Step 1: run rate4site on every BAliBASE alignment (Linux or WSL, needs rate4site installed).

    python3 1_run_rate4site.py

Reads  ../data/balibase/<method>_fasta/<family>...          aligned FASTA files
Writes ../data/balibase/rates/<family>/<method>/rates.res    one rate per residue of the first sequence

Only families with a usable alignment from all four methods are run. Every method is run with the tree
rate4site built from the reference alignment, so differences come from the alignments and not from the trees.
Finished runs are skipped.
"""
import subprocess
from concurrent.futures import ThreadPoolExecutor
from difflib import SequenceMatcher
from pathlib import Path

DATA = Path("../data/balibase").resolve()
METHODS = ["aries", "mafft", "clustalo", "foldmason"]
JOBS_AT_ONCE = 4        # the largest runs need about 1.5 GB of memory each
MIN_SHARED = 0.95       # FoldMason's sequences come from structures and can differ slightly


def read_fasta(path):
    """{sequence name: aligned sequence}, in file order."""
    sequences = {}
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:].split()[0]
            sequences[name] = ""
        else:
            sequences[name] += line.strip().upper()
    return sequences


def same_protein(a, b):
    """True if two aligned sequences have at least 95% of their residues in common."""
    a, b = a.replace("-", ""), b.replace("-", "")
    shared = sum(block.size for block in SequenceMatcher(None, a, b, False).get_matching_blocks())
    return shared >= MIN_SHARED * max(len(a), len(b))


def load_family(family):
    """{method: alignment}, leaving out methods with no alignment or with different sequences."""
    reference = read_fasta(next((DATA / "reference_fasta").glob(f"{family}*")))
    alignments = {"reference": reference}
    for method in METHODS:
        files = list((DATA / f"{method}_fasta").glob(f"{family}*"))
        if files:
            alignment = read_fasta(files[0])
            if all(same_protein(reference[name], alignment[name]) for name in reference):
                alignments[method] = alignment
    return alignments


def rate4site(folder, alignment, order, tree=None):
    """Run rate4site in its own folder, because it writes files with fixed names."""
    if (folder / "rates.res").exists():
        return                                      # finished in an earlier run
    folder.mkdir(parents=True, exist_ok=True)
    with open(folder / "in.fasta", "w") as file:
        for number, name in enumerate(order, 1):
            file.write(f">S{number}\n{alignment[name]}\n")
    command = ["rate4site", "-s", "in.fasta", "-a", "S1", "-o", "unfinished.res"]
    if tree:
        command += ["-t", str(tree)]
    with open(folder / "log.txt", "w") as log:
        subprocess.run(command, cwd=folder, stdout=log, stderr=log, check=True)
    (folder / "unfinished.res").rename(folder / "rates.res")


def run_family(family, alignments):
    """The reference first, then every method with the reference's tree."""
    folder, order = DATA / "rates" / family, list(alignments["reference"])
    rate4site(folder / "reference", alignments["reference"], order)
    for method in METHODS:
        rate4site(folder / method, alignments[method], order, folder / "reference" / "TheTree.txt")
    print(family, "done", flush=True)


if __name__ == "__main__":
    families = {path.stem: load_family(path.stem) for path in sorted((DATA / "aries_fasta").glob("BB*"))}
    jobs = [(family, found) for family, found in families.items() if len(found) == 1 + len(METHODS)]
    print(len(families), "families have an ARIES alignment,", len(jobs), "can be compared for all four methods")

    # Largest families first, so that the slowest runs do not end up alone at the end.
    jobs.sort(key=lambda job: -sum(map(len, job[1]["reference"].values())))
    with ThreadPoolExecutor(JOBS_AT_ONCE) as pool:
        list(pool.map(lambda job: run_family(*job), jobs))
    print("all done")
