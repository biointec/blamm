"""Count hits for motifs whose best score already exceeds the target tail probability."""

import json
from pathlib import Path


def best_probability(matrix, background):
    probability = 1.0
    for column in matrix:
        # The normalization factor and log do not change the maximizing bases.
        odds = [(n + 0.25) / b for n, b in zip(column, background)]
        best = max(odds)
        probability *= sum(b for x, b in zip(odds, background) if x == best)
    return probability


if __name__ == "__main__":
    data = json.loads(Path("chr1.json").read_text())
    above = {name for name, matrix in data["motifs"]
             if best_probability(matrix, data["background"]) > 1e-4}
    print(len(above), "motifs with P(best score) > 0.0001")
    print("tool\tall_hits\thits_for_these_motifs")
    for mode, column in [("fimo", 0), ("yamtk", 4), ("lightmotif", 3), ("moods", 3)]:
        total = selected = 0
        directory = Path(f"runs/chr1-{mode}-hits")
        for path in directory.glob("*.tsv"):
            with path.open() as stream:
                if mode == "fimo":
                    next(stream)
                for line in stream:
                    if line.startswith("#"):
                        continue
                    total += 1
                    selected += line.split("\t")[column] in above
        assert total == json.loads((directory / "stats.json").read_text())["matches"]
        print(mode, total, selected, sep="\t")
