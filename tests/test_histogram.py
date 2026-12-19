"""Run with: python3 tests/test_histogram.py /path/to/blamm"""

import pathlib
import subprocess
import sys
import tempfile
import unittest

from gff3 import read_matches


BINARY = pathlib.Path(sys.argv.pop(1)).resolve()


class HistogramTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.directory = pathlib.Path(self.temp.name)
        (self.directory / "sequences.fa").write_text(">seq\nACGT\n")
        (self.directory / "sequences.mf").write_text("group sequences.fa\n")
        (self.directory / "motifs.jaspar").write_text(
            ">motif\nA [ 4 ]\nC [ 3 ]\nG [ 2 ]\nT [ 1 ]\n"
        )
        self.run_blamm("dict", "sequences.mf")

    def run_blamm(self, *arguments):
        result = subprocess.run(
            [str(BINARY), *arguments], cwd=self.directory,
            capture_output=True, text=True, timeout=30,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def histogram_counts(self, *options):
        self.run_blamm(
            "hist", "-t", "1", "-b", "2", *options,
            "motifs.jaspar", "sequences.mf",
        )
        lines = (self.directory / "hist_group_motif.dat").read_text().split("#")[0].splitlines()
        return [int(line.split()[1]) for line in lines[1:]]

    def test_theoretical_histogram_accumulates_shared_bins(self):
        # All four bases have probability 1/4. After score discretization,
        # T falls in the lower bin and G, C and A in the upper bin.
        # Distinct spectrum scores for G and A/C must contribute to that
        # same upper histogram bin.
        self.assertEqual(self.histogram_counts(), [2500000, 7500000])

    def test_empirical_histogram_counts_each_observation(self):
        # Empirical scores are not rounded by the theoretical spectrum
        # calculation: T and G fall below the midpoint, C and A above it.
        self.assertEqual(self.histogram_counts("-e"), [2, 2])

    def write_constant_score_motif(self):
        # With the uniform background, every two-base window scores zero.
        (self.directory / "motifs.jaspar").write_text(
            ">motif\nA [ 1 1 ]\nC [ 1 1 ]\nG [ 1 1 ]\nT [ 1 1 ]\n"
        )

    def test_constant_score_histograms_preserve_all_observations(self):
        self.write_constant_score_motif()
        for options, total in (((), 10000000), (("-e",), 3)):
            for bins in (2, 250):
                with self.subTest(options=options, bins=bins):
                    self.run_blamm(
                        "hist", "-t", "2", "-b", str(bins), *options,
                        "motifs.jaspar", "sequences.mf",
                    )
                    lines = (self.directory / "hist_group_motif.dat").read_text().split("#")[0].splitlines()
                    header = lines[0].split()
                    self.assertEqual(int(header[0]), bins)
                    self.assertEqual([float(value) for value in header[1:]], [0.0, 0.0])
                    self.assertEqual([float(line.split()[0]) for line in lines[1:]], [0.0] * bins)
                    counts = [int(line.split()[1]) for line in lines[1:]]
                    self.assertEqual(counts, [total] + [0] * (bins - 1))

    def test_constant_score_pvalue_thresholds_after_histogram_reload(self):
        self.write_constant_score_motif()
        for options in ((), ("-e",)):
            self.histogram_counts(*options)
            for mode in ((), ("-s",)):
                for pvalue in ("0", "0.0001", "0.5", "0.999999", "1"):
                    with self.subTest(histogram=options, mode=mode, pvalue=pvalue):
                        self.run_blamm(
                            "scan", *mode, "-rc", "-t", "2", "-pt", pvalue,
                            "motifs.jaspar", "sequences.mf",
                        )
                        rows = list(read_matches(self.directory))
                        # Three valid windows on each strand; each has tail probability 1.
                        self.assertEqual(len(rows), 6 if pvalue == "1" else 0)
                        for row in rows:
                            self.assertEqual(row.score, 0.0)
                        thresholds = (self.directory / "PWMthresholds.txt").read_text().splitlines()
                        for row in thresholds:
                            threshold = float(row.split()[3])
                            if pvalue == "1":
                                self.assertEqual(threshold, 0.0)
                            else:
                                self.assertGreater(threshold, 0.0)

    def test_complementary_background_preserves_theoretical_bins(self):
        (self.directory / "motifs.jaspar").write_text(
            ">m\nA [ 86 15 71 10 ]\nC [ 67 37 36 49 ]\nG [ 59 78 31 52 ]\nT [ 9 14 16 91 ]\n")
        for sequence in ("ACGT", "AACGTT"):
            (self.directory / "sequences.fa").write_text(">seq\n" + sequence + "\n")
            self.run_blamm("hist", "motifs.jaspar", "sequences.mf")
            plus, minus = [(self.directory / f"{prefix}_group_m.dat").read_text().split("#")[0]
                           for prefix in ("hist", "hist-rc")]
            self.assertEqual(plus, minus)

    def test_fractional_theoretical_counts_preserve_requested_length(self):
        for length in (1, 3, 17, 10000001):
            counts = self.histogram_counts("-l", str(length))
            self.assertEqual(sum(counts), length)
            self.run_blamm("scan", "-pt", "0.5", "-t", "1", "--require-precomputed",
                           "motifs.jaspar", "sequences.mf")

    def test_long_theoretical_histogram_retains_score_variation(self):
        # A adds one unit above the other bases. Under the uniform
        # background the number of such increments is Binomial(n, 1/4).
        for n in (501, 1024):
            (self.directory / "long.cb").write_text(">long\n" + "4 1 1 1\n" * n)
            self.run_blamm("hist", "long.cb", "sequences.mf")
            path = self.directory / "hist_group_long.dat"
            rows = path.read_text().splitlines()[1:-1]
            counts = [int(row.split()[1]) for row in rows]
            self.assertEqual(sum(counts), 10000000)
            self.assertGreater(sum(count > 0 for count in counts), 10)
            mean = sum(i * count for i, count in enumerate(counts)) / sum(counts)
            self.assertAlmostEqual(mean, len(counts) / 4, delta=0.5)


if __name__ == "__main__":
    unittest.main()
