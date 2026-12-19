"""Compare per-hit p-values with exhaustive word probabilities."""

import bisect
import itertools
import math
import pathlib
import random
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
        (self.root / "settings.cfg").write_text("MATRIX_S_W 7\nMATRIX_S_H_CPU 8\n")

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

            for alpha in (0.001, 0.1, 0.25):
                filtered = self.scan(*mode, "--pvalues", "-rc", "-pt", str(alpha))
                wanted = {k for k, p in expected.items() if p <= alpha}
                self.assertEqual(len(filtered), len(wanted))
                for row in filtered:
                    seq, _, _, start, _, _, strand, _, attrs = row.split("\t")
                    self.assertIn((seq, int(start), strand), wanted)
                    self.assertLessEqual(float(attrs.split(";pvalue=")[1]), alpha)

    def test_small_tails_and_saved_histogram_resolution(self):
        self.prepare({"seq": "N".join(b * 100 for b in BASES)},
                     {"rare": [(100, 0, 0, 0)] * 100, "short": [(100, 0, 0, 0)] * 6})
        for bins in (None, 2, 10000):
            flags = []
            if bins:
                self.run_blamm("hist", "-b", str(bins), "-l", "1", "motifs.jaspar", "seq.mf")
                flags = ["--require-precomputed"]
            for alpha in (1e-60, 0.0001, 0.00024414062499, 0.25**6):
                rows = self.scan(*flags, "-pt", str(alpha), "--pvalues")
                self.assertEqual(len(rows), 96 if alpha == 0.25**6 else 1)
                for row in rows:
                    name, p = row.split("Name=")[1].split(";pvalue=")
                    self.assertEqual(float(p), 0.25**(100 if name == "rare" else 6))
                    self.assertLessEqual(float(p), alpha)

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

    def test_adaptive_exact_tail(self):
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
            self.assertEqual(p, expected)
        for rank in (1024, 1025, 2000):
            rows = self.scan("-pt", str(rank / len(words)), "--pvalues")
            self.assertEqual({int(row.split("\t")[3]) for row in rows},
                             {7*i + 1 for i in range(rank)})

    def test_bounded_tail_is_conservative(self):
        # Distinct prime factors give 4**9 ranks, exceeding the exact budget.
        # Rank a balanced sample independently with integer products.
        primes = [n for n in range(5, 500, 4)
                  if all(n % d for d in range(2, math.isqrt(n) + 1))]
        factors = [primes[i:36:9] for i in range(9)]
        counts = [[(n - 1) // 4 for n in row] for row in factors]
        products = [1]
        for row in factors:
            products = [x * y for x in products for y in row]
        products.sort()
        rng = random.Random(99)
        sample = [rng.choices(range(4), k=9) for _ in range(128)]
        # Include both sides of the transition from exact to bounded.
        for rank in (1, 65536, 65537):
            weight = products[-rank]
            sample.append([next(i for i, prime in enumerate(row) if weight % prime == 0)
                           for row in factors])
        words = ["".join(BASES[(b + k) % 4] for b in w) for w in sample for k in range(4)]
        self.prepare({"seq": "N".join(words)}, {"large": counts})
        full = self.scan("-rt", "0", "--pvalues")
        self.assertEqual(len(full), len(words))
        for row in full:
            word = words[(int(row.split("\t")[3]) - 1) // 10]
            weight = math.prod(f[BASES.index(b)] for f, b in zip(factors, word))
            exact = 1 - bisect.bisect_left(products, weight) / len(products)
            p = float(row.split(";pvalue=")[1])
            self.assertGreaterEqual(p, exact)
            if exact <= 0.25:
                self.assertEqual(p, exact)
            else:
                self.assertLess(p - exact, 0.005)
        for alpha in (0.25, 0.5, 0.9):
            hits = self.scan("-pt", str(alpha), "--pvalues")
            expected = [row for row in full if float(row.split(";pvalue=")[1]) <= alpha]
            # Borderline scores may be rescored in double precision under -pt.
            def positions_and_pvalues(rows):
                return sorted((row.split("\t")[3], row.split(";pvalue=")[1]) for row in rows)
            self.assertEqual(positions_and_pvalues(hits), positions_and_pvalues(expected))
            plain = self.scan("-pt", str(alpha))
            self.assertEqual(sorted(plain), sorted(row.split(";pvalue=")[0] for row in hits))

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
