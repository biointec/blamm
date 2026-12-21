"""Run: python3 tests/test_threshold_boundaries.py /path/to/blamm [--cuda]."""

import math
import pathlib
import subprocess
import sys
import tempfile
import unittest

from gff3 import read_matches


BINARY = pathlib.Path(sys.argv.pop(1)).resolve()
MODES = [(), ("-s",)]
if "--cuda" in sys.argv:
    sys.argv.remove("--cuda")
    MODES.append(("-c",))


class ThresholdBoundariesTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.directory = pathlib.Path(self.temp.name)
        (self.directory / "settings.cfg").write_text(
            "MATRIX_S_W 17\nMATRIX_S_H_CPU 7\nMATRIX_S_H_GPU 7\nMATRIX_P_TILE_MIN_ZERO_AREA 32\n"
        )
        (self.directory / "sequences.mf").write_text("group sequences.fa\n")

    def run_blamm(self, *args, success=True):
        result = subprocess.run(
            [str(BINARY), *args], cwd=self.directory,
            capture_output=True, text=True, timeout=60,
        )
        self.assertEqual(result.returncode, 0 if success else 1,
                         result.stdout + result.stderr)
        return result

    def sequences(self, sequence):
        (self.directory / "sequences.fa").write_text(">seq\n" + sequence + "\n")
        self.run_blamm("dict", "sequences.mf")

    def motifs(self, matrices):
        text = ""
        for name, matrix in matrices.items():
            text += ">" + name + "\n"
            for i, base in enumerate("ACGT"):
                text += base + " [ " + " ".join(str(row[i]) for row in matrix) + " ]\n"
        (self.directory / "motifs.jaspar").write_text(text)

    def scan(self, mode, *threshold, threads=1):
        self.run_blamm("scan", *mode, "-rc", "-t", str(threads), *threshold,
                       "motifs.jaspar", "sequences.mf")
        rows = list(read_matches(self.directory))
        keys = [(r.motif, r.start, r.end, r.strand) for r in rows]
        self.assertEqual(len(keys), len(set(keys)), "duplicate matches")
        return {key: row.score for key, row in zip(keys, rows)}

    def test_cpu_single_tie_in_each_vector_lane(self):
        # At each offset only one row reaches the maximum. Skipping a
        # group on equality or overlooking any lane would lose that hit.
        (self.directory / "settings.cfg").write_text("MATRIX_S_W 32\nMATRIX_S_H_CPU 16\n")
        self.motifs({"m": [[100, 0, 0, 0]]})
        seq = list("C" * (32 * 16))
        starts = [32 * row + row for row in range(16)]
        for start in starts:
            seq[start] = "A"
        self.sequences("".join(seq))
        self.assertEqual(self.scan((), "-rt", "1").keys(),
                         {("m", i, i + 1, "+") for i in starts})

    def test_cpu_tiles_vector_groups_and_partial_rows(self):
        # A 33-row matrix has two complete groups of 16 and one scalar row.
        # Distinct motif widths force multiple tiles sharing the score buffer.
        (self.directory / "settings.cfg").write_text(
            "MATRIX_S_W 31\nMATRIX_S_H_CPU 33\nMATRIX_P_TILE_MIN_ZERO_AREA 16\n"
        )
        self.motifs({"m" + str(n): [[100, 0, 0, 0]] * n for n in (3, 7, 17, 26)})
        seq = list("CGT" * 870)
        starts = [31 * i + 1 for i in (0, 7, 15, 16, 29, 31, 32, 33, 65, 81)]
        for start in starts:
            seq[start:start + 26] = "A" * 26
        self.sequences("".join(seq))
        for cutoff in ("1", "0.91"):
            expected = self.scan(("-s",), "-rt", cutoff)
            actual = self.scan((), "-rt", cutoff, threads=3)
            self.assertEqual(expected.keys(), actual.keys())
            for start in starts:
                self.assertIn(("m26", start, start + 26, "+"), actual)
            for key in actual:
                self.assertAlmostEqual(expected[key], actual[key], delta=1e-4)

    def test_backend_matrix_heights(self):
        settings = self.directory / "settings.cfg"
        settings.unlink()
        # Cross both default matrix boundaries with known maximum-score hits.
        sequence = list("ACGT" * 192010)
        starts = [250 * height - 3 for height in (128, 3072)]
        for start in starts:
            sequence[start - 1:start + 7] = "CAAAAAAC"
        self.sequences("".join(sequence))
        self.motifs({"m": [[100, 0, 0, 0]] * 6})
        for config, cpu, gpu in [(None, 128, 3072), ("MATRIX_S_W 125", 128, 3072),
                                 ("MATRIX_S_H_CPU 17", 17, 3072),
                                 ("MATRIX_S_H_GPU 256", 128, 256),
                                 ("MATRIX_S_H_GPU 512\nMATRIX_S_H_CPU 31", 31, 512)]:
            if config:
                settings.write_text(config + "\n")
            for mode in MODES:
                with self.subTest(config=config, mode=mode):
                    result = self.run_blamm("scan", *mode, "-t", "2", "-rt", "1",
                                            "motifs.jaspar", "sequences.mf")
                    self.assertIn(f"MATRIX_S_H_CPU = {cpu};", result.stdout)
                    self.assertIn(f"MATRIX_S_H_GPU = {gpu};", result.stdout)
                    self.assertEqual(sorted(r.start for r in read_matches(self.directory)), starts)

    def test_only_active_height_limits_matrix_dimensions(self):
        self.sequences("ACGT" * 10)
        self.motifs({"m": [[100, 0, 0, 0]]})
        for key in ("CPU", "GPU"):
            (self.directory / "settings.cfg").write_text(f"MATRIX_S_H_{key} 2147483647\n")
            for mode in MODES:
                active = "GPU" if "-c" in mode else "CPU"
                self.run_blamm("scan", *mode, "-t", "1", "motifs.jaspar", "sequences.mf",
                               success=key != active)
            self.run_blamm("hist", "-e", "-t", "1", "motifs.jaspar", "sequences.mf",
                           success=key != "CPU")

    def test_exact_maximum_matches_across_lengths_and_backends(self):
        sequence = "aCgT" * 100
        self.sequences(sequence)
        lengths = list(range(1, 81)) + [129, 257]
        self.motifs({"m" + str(n): [
            [100 if k == i % 4 else 0 for k in range(4)] for i in range(n)
        ] for n in lengths})
        expected = {}
        weight = math.log2((100.25 / 101) / 0.25)
        for n in lengths:
            for pos in range(len(sequence) - n + 1):
                if pos % 4 == 0:
                    expected[("m" + str(n), pos, pos + n, "+")] = n * weight
                if (pos + n) % 4 == 0:
                    expected[("m" + str(n), pos, pos + n, "-")] = n * weight
        for mode in MODES:
            for threads in (1, 3):
                with self.subTest(mode=mode, threads=threads):
                    actual = self.scan(mode, "-rt", "1", threads=threads)
                    self.assertEqual(actual.keys(), expected.keys())
                    for key, score in actual.items():
                        self.assertAlmostEqual(score, expected[key], delta=0.002)

    def test_maximum_accepts_ties_but_rejects_near_ties(self):
        sequence = "A" * 80 + "C" * 80 + "G" * 80 + "T" * 80
        self.sequences(sequence)
        self.motifs({
            "near": [[1000000, 999999, 0, 0]] * 80,
            "rounded": [[100000000, 99999999, 0, 0]] * 80,
            "tied": [[100, 100, 0, 0]] * 80,
            "constant": [[1, 1, 1, 1]] * 80,
        })
        expected = set()
        for name, allowed in (("near", "A"), ("rounded", "A"), ("tied", "AC"), ("constant", "ACGT")):
            for pos in range(len(sequence) - 79):
                window = sequence[pos:pos + 80]
                for strand, pattern in (("+", window), ("-", window.translate(
                        str.maketrans("ACGT", "TGCA"))[::-1])):
                    if all(base in allowed for base in pattern):
                        expected.add((name, pos, pos + 80, strand))
        for mode in MODES:
            with self.subTest(mode=mode):
                self.assertEqual(self.scan(mode, "-rt", "1").keys(), expected)

    def test_inclusive_relative_midpoint(self):
        # With a uniform background, C is exactly halfway between A and T
        # in log odds: (1 + 0.25)**2 == (6 + 0.25) * (0 + 0.25).
        self.sequences("ACGT")
        self.motifs({"mid": [[6, 1, 4, 0]]})
        for mode in MODES:
            for fraction, forward in [("0.499999999", (0, 1, 2)),
                                      ("0.5", (0, 1, 2)),
                                      ("0.500000001", (0, 2))]:
                with self.subTest(mode=mode, fraction=fraction):
                    expected = {("mid", i, i + 1, "+") for i in forward}
                    expected.update(("mid", 3 - i, 4 - i, "-") for i in forward)
                    hits = self.scan(mode, "-rt", fraction)
                    self.assertEqual(hits.keys(), expected)

    def test_inclusive_pvalue_ties_across_backends(self):
        self.sequences("AACCNNGGTT")
        self.motifs({"tie": [[100, 100, 0, 0]] * 2})
        expected = {("tie", i, i + 2, "+" if i < 4 else "-") for i in (0, 1, 2, 6, 7, 8)}
        for mode in MODES:
            self.assertFalse(self.scan(mode, "-pt", "0.249999999999"))
            for flags in [(), ("--pvalues",)]:
                self.assertEqual(self.scan(mode, "-pt", "0.25", *flags).keys(), expected)

    def test_pvalue_endpoints_with_empty_tail_bins_and_legacy_histograms(self):
        self.sequences("ACGT" * 8)
        self.motifs({"short": [[4, 3, 2, 1]], "long": [[4, 3, 2, 1]] * 16})
        expected = {(name, pos, pos + length, strand)
                    for name, length in (("short", 1), ("long", 16))
                    for pos in range(33 - length) for strand in "+-"}
        for histogram in ((), ("-e",)):
            self.run_blamm("hist", *histogram, "-t", "1", "motifs.jaspar", "sequences.mf")
            # Old histogram files use six significant digits. Endpoints must
            # also work with those files, without regenerating the histogram.
            for path in self.directory.glob("hist_*.dat"):
                lines = path.read_text().split("#")[0].splitlines()
                header = lines[0].split()
                lines[0] = header[0] + "\t" + "\t".join(
                    format(float(value), ".6g") for value in header[1:])
                path.write_text("\n".join(lines) + "\n")
            for mode in MODES:
                with self.subTest(histogram=histogram, mode=mode):
                    self.assertEqual(self.scan(mode, "-pt", "0"), {})
                    for line in (self.directory / "PWMthresholds.txt").read_text().splitlines():
                        self.assertEqual(float(line.split()[3]), math.inf)
                    self.assertEqual(self.scan(mode, "-pt", "1").keys(), expected)
                    self.assertEqual(self.scan(mode, "-rt", "0").keys(), expected)

    def test_histogram_score_bounds_round_trip(self):
        self.sequences("ACGT" * 8)
        self.motifs({"motif": [[4, 3, 2, 1]]})
        self.run_blamm("hist", "-t", "1", "motifs.jaspar", "sequences.mf")
        header = (self.directory / "hist_group_motif.dat").read_text().splitlines()[0].split()
        self.scan((), "-at", "0")
        fields = (self.directory / "PWMthresholds.txt").read_text().splitlines()[0].split()
        self.assertEqual([float(x) for x in header[1:]], [float(fields[2]), float(fields[4])])
        # The lower bound is not exactly representable with six decimal digits.
        self.assertNotEqual(float(header[1]), float(format(float(header[1]), ".6g")))

    def test_empty_histogram_is_rejected_for_interior_pvalues(self):
        self.sequences("ACGT" * 8)
        self.motifs({"motif": [[4, 3, 2, 1]] * 5})
        self.run_blamm("hist", "-e", "-l", "1", "-t", "1", "motifs.jaspar", "sequences.mf")
        for mode in MODES:
            with self.subTest(mode=mode):
                result = self.run_blamm("scan", *mode, "-pt", "0.5", "-t", "1",
                                        "motifs.jaspar", "sequences.mf", success=False)
                self.assertIn("no observations", result.stderr)
                self.assertNotIn("Wrote ", result.stdout)

    def test_invalid_relative_and_pvalue_thresholds_are_rejected(self):
        self.sequences("ACGT")
        self.motifs({"motif": [[4, 3, 2, 1]]})
        for flag in ("-rt", "-pt"):
            for value in ("nan", "inf", "-inf", "1.00000001"):
                with self.subTest(flag=flag, value=value):
                    result = self.run_blamm("scan", flag, value, "-t", "1",
                                            "motifs.jaspar", "sequences.mf", success=False)
                    self.assertIn("range [0..1]", result.stderr)
                    self.assertFalse((self.directory / "occurrences.gff3").exists())

    def test_exact_zero_absolute_threshold(self):
        # The A odds are 5/3 and 3/5. Their product is exactly one.
        self.sequences("N".join(base * 24 for base in "ACGT"))
        a, b = [1, 1, 0, 0], [2, 4, 4, 4]
        self.motifs({"tie": [a] * 12 + [b] * 12,
                     "below": [a] * 12 + [b] * 11 + [[1999999, 4000000, 4000000, 4000000]]})
        for mode in MODES:
            hits = self.scan(mode, "-at", "0")
            self.assertEqual(hits["tie", 0, 24, "+"], 0)
            self.assertNotIn(("below", 0, 24, "+"), hits)
            self.assertNotIn(("tie", 0, 24, "+"), self.scan(mode, "-at", "1e-8"))


if __name__ == "__main__":
    unittest.main()
