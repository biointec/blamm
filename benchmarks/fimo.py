"""Run FIMO on 24 disjoint motif sets, preserving its streaming output."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys


def scan(index):
    with open(f"part-{index}.tsv", "wb") as out, open(f"fimo-{index}.log", "wb") as log:
        subprocess.run(["fimo", "--text", "--skip-matched-sequence", "--motif-pseudo", "0",
                        "--bfile", "--motif--", "--thresh", "1e-4",
                        fasta.with_suffix(f".{index}.meme"), fasta],
                       stdout=out, stderr=log, check=True)


if __name__ == "__main__":
    fasta = Path(sys.argv[1])
    with ThreadPoolExecutor(max_workers=24) as pool:
        list(pool.map(scan, range(24)))
