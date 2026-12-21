"""Step 1: download the PDB entry behind every HOMSTRAD sequence.

Writes ../data/homstrad/pdb_files/<id>.cif.gz. Files already present are skipped, so it can be rerun.
"""
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor

from helpers import DATA, families, read_alignment

PDB_FILES = DATA / "pdb_files"


def download(entry):
    """Returns None on success, or a message saying what went wrong."""
    path = PDB_FILES / f"{entry}.cif.gz"
    if path.exists():
        return None
    for attempt in range(3):
        try:
            url = f"https://files.rcsb.org/download/{entry}.cif.gz"
            with urllib.request.urlopen(url, timeout=60) as response:
                data = response.read()
            path.write_bytes(data)
            return None
        except urllib.error.HTTPError as error:
            problem = f"{entry}: HTTP {error.code}"
            if error.code == 404:      # withdrawn or replaced entry; retrying will not help
                break
        except OSError as error:
            problem = f"{entry}: {error}"
    return problem


PDB_FILES.mkdir(exist_ok=True)
# HOMSTRAD names start with the PDB entry: 1hbka -> 1hbk
entries = sorted({name[:4].lower() for family in families() for name in read_alignment("reference", family)})
with ThreadPoolExecutor(max_workers=6) as pool:
    problems = [p for p in pool.map(download, entries) if p]

print(f"{len(entries) - len(problems)} of {len(entries)} entries are in {PDB_FILES}")
for problem in problems:
    print("  FAILED", problem)
