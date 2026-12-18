"""Read BLAMM scan results as zero-based, half-open intervals for comparisons."""

from typing import NamedTuple
from urllib.parse import unquote


class Match(NamedTuple):
    sequence: str
    motif: str
    start: int
    end: int
    strand: str
    score: float


def read_matches(directory):
    with (directory / "occurrences.gff3").open() as stream:
        if stream.readline() != "##gff-version 3\n":
            raise ValueError("Missing GFF3 header")
        for line in stream:
            seq, _, _, start, end, score, strand, _, attrs = line.rstrip("\n").split("\t")
            fields = dict(pair.split("=", 1) for pair in attrs.split(";"))
            yield Match(unquote(seq), unquote(fields["Name"]), int(start) - 1,
                        int(end), strand, float(score))
