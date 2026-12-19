"""Linux benchmark adapters for the MOODS and LightMotif Python bindings."""

import json
import math
import multiprocessing as mp
from pathlib import Path
import sys

BASES = "ACGT"
MASK = str.maketrans({chr(i): "N" for i in range(128) if chr(i) not in BASES})
WORKERS = 24
P = 1e-4


def model(motif):
    name, matrix = motif
    scores = [[math.log2((count + .25) / (sum(col) + 1) / b)
               for count, b in zip(col, bg)] for col in matrix]
    return name, list(map(list, zip(*scores)))


def moods_threshold(matrix):
    return MOODS.tools.threshold_from_p(matrix, bg, P)


def init_moods(models):
    # The reference background is strand symmetric, so the two orientations
    # have identical null score distributions.
    with ctx.Pool(WORKERS) as pool:
        thresholds = pool.map(moods_threshold, [m for name, m in models])
    matrices = []
    for name, matrix in models:
        matrices.extend([matrix, MOODS.tools.reverse_complement(matrix)])
    scanner = MOODS.scan.Scanner(7)
    scanner.set_motifs(matrices, bg, [v for t in thresholds for v in (t, t)])
    return scanner


def init_lightmotif(models):
    matrices = []
    for name, matrix in models:
        # Supply explicit log odds, including the score for an ambiguous base.
        values = dict(zip(BASES, matrix), N=[-math.inf] * len(matrix[0]))
        pssm = lm.ScoringMatrix(values, dict(zip(BASES, bg)))
        threshold = pssm.score(P)
        matrices.extend([(pssm, threshold), (pssm.reverse_complement(), threshold)])
    return matrices


def blocks(fasta, overlap, size=262144):
    # Own each start coordinate once. Include a right halo to score windows
    # crossing a block boundary, but never cross a FASTA record boundary.
    seq = bytearray()
    with fasta.open("rb") as stream:
        for line in stream:
            if line.startswith(b">"):
                if seq:
                    yield name, offset, seq.decode(), len(seq)
                name = line[1:].split()[0].decode()
                offset, seq = 0, bytearray()
            else:
                seq.extend(line.strip().upper())
                if len(seq) >= size + overlap:
                    yield name, offset, seq[:size + overlap].decode(), size
                    del seq[:size]
                    offset += size
        if seq:
            yield name, offset, seq.decode(), len(seq)


def scan(block):
    chrom, offset, sequence, size = block
    if mode == "moods":
        batches = scanner.scan(sequence)
    else:
        # LightMotif accepts N but rejects other IUPAC ambiguity codes.
        striped = lm.stripe(sequence.translate(MASK))
        batches = (lm.scan(matrix, striped, threshold=t) for matrix, t in scanner)
    count = 0
    with open(f"part-{mp.current_process().pid}.tsv", "a", buffering=1 << 20) as out:
        for (name, width, strand), hits in zip(labels, batches, strict=True):
            for hit in hits:
                pos = hit.pos if mode == "moods" else hit.position
                if pos < size:
                    start = offset + pos
                    out.write(f"{chrom}\t{start}\t{start + width}\t{name}\t{hit.score:.9g}\t{strand}\n")
                    count += 1
    return count


if __name__ == "__main__":
    mode, filename = sys.argv[1:]
    fasta = Path(filename)
    data = json.loads(fasta.with_suffix(".json").read_text())
    bg = data["background"]
    models = list(map(model, data["motifs"]))
    labels = [(name, len(m[0]), s) for name, m in models for s in "+-"]
    ctx = mp.get_context("fork")
    if mode == "moods":
        import MOODS.scan
        import MOODS.tools
        scanner = init_moods(models)
    elif mode == "lightmotif":
        import lightmotif as lm
        scanner = init_lightmotif(models)
    else:
        raise ValueError(mode)
    print("Prepared", len(models), "motifs", flush=True)
    overlap = max(width for name, width, strand in labels) - 1
    # Fork after preprocessing so workers share read-only tables.
    with ctx.Pool(WORKERS) as pool:
        total = sum(pool.imap_unordered(scan, blocks(fasta, overlap)))
    print("Matches", total)
