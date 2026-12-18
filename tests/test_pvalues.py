"""Compare per-hit p-values with exhaustive word probabilities."""

import itertools
import math
import pathlib
import subprocess
import sys
import tempfile
import unittest

BINARY = pathlib.Path(sys.argv.pop(1)).resolve()
BASES = "ACGT"
WORDS = ["".join(w) for w in itertools.product(BASES, repeat=3)]
COUNTS = [(100, 0, 0, 0), (0, 23, 0, 0), (0, 0, 7, 0)]


def exact_tails(sequence, strand):
    # Enumerate reference words and compare likelihood ratios directly,
    # independently of BLAMM's log scores and integer discretization.
    total = sum(sequence.count(b) for b in BASES) + 1
    bg = {b: (sequence.count(b) + 0.25) / total for b in BASES}
    weight = {}
    mass = {}
    for word in WORDS:
        mass[word] = math.prod(bg[b] for b in word)
        oriented = word if strand == "+" else word.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        weight[word] = math.prod((row[BASES.index(b)] + 0.25) / (sum(row) + 1) / bg[b]
                                 for row, b in zip(COUNTS, oriented))
    return {w: sum(mass[v] for v in WORDS if weight[v] >= weight[w] * (1 - 1e-12))
            for w in WORDS}


class PvalueTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = pathlib.Path(temp.name)
        (self.root / "settings.cnf").write_text("MATRIX_S_W 7\nMATRIX_S_H 8\n")

    def run_blamm(self, *args):
        result = subprocess.run([str(BINARY), *args], cwd=self.root, capture_output=True,
                                text=True, timeout=30)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def prepare(self, sequences, motifs):
        manifest = ""
        for name, sequence in sequences.items():
            (self.root / (name + ".fa")).write_text(f">{name}\n{sequence.lower()}\n")
            manifest += f"{name} {name}.fa\n"
        (self.root / "seq.mf").write_text(manifest)
        text = ""
        for name, matrix in motifs.items():
            text += f">{name}\n"
            for b, column in zip(BASES, zip(*matrix)):
                text += b + " [ " + " ".join(map(str, column)) + " ]\n"
        (self.root / "motifs.jaspar").write_text(text)
        self.run_blamm("dict", "seq.mf")

    def scan(self, *args):
        self.run_blamm("scan", "-t", "2", *args, "motifs.jaspar", "seq.mf")
        return (self.root / "occurrences.gff3").read_text().splitlines()[1:]

    def test_all_words_both_strands_and_backgrounds(self):
        words = "N".join(WORDS)
        sequences = {"balanced": words, "biased": words + "NA" * 48}
        self.prepare(sequences, {"motif": COUNTS})
        expected = {}
        for seq, sequence in sequences.items():
            for strand in "+-":
                tails = exact_tails(sequence, strand)
                for i, word in enumerate(WORDS):
                    expected[seq, 4*i + 1, strand] = tails[word]
        for mode in [(), ("-s",)]:
            rows = self.scan(*mode, "--pvalues", "-rc", "-rt", "0")
            found = {}
            for row in rows:
                seq, _, _, start, _, _, strand, _, attrs = row.split("\t")
                name, p = attrs.split(";pvalue=")
                self.assertEqual(name, "Name=motif")
                found[seq, int(start), strand] = float(p)
            self.assertEqual(len(rows), len(expected))
            self.assertEqual(found.keys(), expected.keys())
            for key, p in found.items():
                self.assertAlmostEqual(p, expected[key], delta=expected[key] * 1e-6, msg=str(key))

    def test_maximum_ties_constant_and_rare_tail(self):
        self.prepare({"seq": "".join(b * 32 for b in BASES)},
                     {"rare": [(100, 0, 0, 0)] * 32, "tie": [(7, 7, 0, 0)] * 3,
                      "constant": [(1, 1, 1, 1)]})
        expected = {"rare": 0.25**32, "tie": 0.5**3, "constant": 1.0}
        seen = set()
        for row in self.scan("-rt", "1", "--pvalues"):
            name, p = row.split("Name=")[1].split(";pvalue=")
            self.assertAlmostEqual(float(p), expected[name], delta=expected[name] * 1e-8)
            seen.add(name)
        self.assertEqual(seen, expected.keys())

    def test_exact_and_discretized_tails(self):
        # Every 4*count + 1 is a different prime. After adding 0.25, the
        # products uniquely rank all 4096 words under a uniform background.
        counts = [(1, 13, 27, 45), (3, 15, 28, 48), (4, 18, 34, 49),
                  (7, 22, 37, 57), (9, 24, 39, 58), (10, 25, 43, 60)]
        words = ["".join(w) for w in itertools.product(BASES, repeat=6)]
        words.sort(key=lambda word: math.prod(4 * row[BASES.index(b)] + 1
                                              for row, b in zip(counts, word)), reverse=True)
        self.prepare({"seq": "N".join(words)}, {"ranked": counts})
        rows = self.scan("-rt", "0", "--pvalues")
        observed = {int(row.split("\t")[3]): float(row.split(";pvalue=")[1]) for row in rows}
        self.assertEqual(len(observed), len(words))
        for i in range(len(words)):
            p = observed[7*i + 1]
            expected = (i + 1) / len(words)
            if i < 1024:
                self.assertAlmostEqual(p, expected, delta=1e-9)
            else:
                self.assertGreaterEqual(p, 1024 / len(words))
                self.assertAlmostEqual(p, expected, delta=0.002)

    def test_reporting_does_not_change_filtering(self):
        self.prepare({"seq": "N".join(WORDS)}, {"motif": COUNTS})
        self.run_blamm("hist", "-b", "8", "motifs.jaspar", "seq.mf")
        for threshold in [("-at", "0"), ("-pt", "0.1")]:
            original = self.scan(*threshold)
            self.assertTrue(original)
            thresholds = (self.root / "PWMthresholds.txt").read_bytes()
            annotated = self.scan(*threshold, "--pvalues")
            self.assertEqual(sorted(original), sorted(row.split(";pvalue=")[0] for row in annotated))
            self.assertEqual(thresholds, (self.root / "PWMthresholds.txt").read_bytes())
            for row in annotated:
                self.assertIn(";pvalue=", row)


if __name__ == "__main__":
    unittest.main()
