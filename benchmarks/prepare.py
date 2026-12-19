"""Prepare the published JASPAR PFMs for FIMO, yamtk and the library drivers."""

import json
from pathlib import Path
import sys


def load_pfms(path):
    for record in path.read_text().split(">")[1:]:
        header, *rows = record.strip().splitlines()
        assert [row[0] for row in rows] == list("ACGT")
        counts = [list(map(int, row.split("[")[1].split("]")[0].split())) for row in rows]
        assert len(set(map(len, counts))) == 1
        yield header.split()[0], list(zip(*counts))


def prepare(path, counts):
    # FIMO averages complementary frequencies when searching both strands.
    # An exactly representable sum of 1 is required by LightMotif.
    a = round((counts[0] + counts[3]) / (2 * sum(counts)) * 2**23) / 2**23
    bg = [a, 0.5 - a, 0.5 - a, a]
    pfms = list(load_pfms(path.parent / "core.jaspar"))
    assert len(pfms) == len(set(name for name, _ in pfms)) == 2633
    path.with_suffix(".json").write_text(json.dumps(dict(background=bg, motifs=pfms)))
    freqs = " ".join(f"{base} {p:.12f}" for base, p in zip("ACGT", bg))
    header = ("MEME version 5\n\nALPHABET= ACGT\n\nstrands: + -\n\n"
              f"Background letter frequencies\n{freqs}\n\n")
    records = []
    for name, matrix in pfms:
        record = f"MOTIF {name}\nletter-probability matrix: alength= 4 w= {len(matrix)}\n"
        for col in matrix:
            record += " ".join(f"{(c + 0.25)/(sum(col) + 1):.12f}" for c in col) + "\n"
        records.append(record + "\n")
    path.with_suffix(".meme").write_text(header + "".join(records))
    # FIMO scans one motif at a time. Balance work by distributing motifs
    # round-robin, with a separate output file for each concurrent process.
    for i in range(24):
        path.with_suffix(f".{i}.meme").write_text(header + "".join(records[i::24]))


if __name__ == "__main__":
    for fasta in sys.argv[1:]:
        path = Path(fasta)
        counts = [0] * 4
        with path.open("rb") as stream:
            for line in stream:
                if not line.startswith(b">"):
                    line = line.upper()
                    for i, base in enumerate(b"ACGT"):
                        counts[i] += line.count(base)
        print(path, counts)
        prepare(path, counts)
