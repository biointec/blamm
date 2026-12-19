"""Run with: python3 tests/test_sequence_case.py /path/to/blamm"""

import pathlib
import subprocess
import sys
import tempfile
import unittest

from gff3 import read_matches


BINARY = pathlib.Path(sys.argv.pop(1)).resolve()


class SequenceCaseTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.directory = pathlib.Path(self.temp.name)
        # A five-base motif spans three-base matrix rows and six-base
        # blocks, exercising both overlap regions and the partial last block.
        (self.directory / "settings.cfg").write_text(
            "MATRIX_S_W 3\nMATRIX_S_H_CPU 2\n"
        )
        (self.directory / "motifs.jaspar").write_text(
            ">motif\n"
            "A [ 100 0 0 0 100 ]\n"
            "C [ 0 100 0 0 0 ]\n"
            "G [ 0 0 100 0 0 ]\n"
            "T [ 0 0 0 100 0 ]\n"
        )
        sequences = {
            "upper": "ACGT" * 7,
            "lower": "acgt" * 7,
            "mixed": "AcGtacgTACgt" * 2 + "aCgT",
        }
        for name, sequence in sequences.items():
            (self.directory / (name + ".fa")).write_text(">seq\n" + sequence + "\n")
            (self.directory / (name + ".mf")).write_text("group " + name + ".fa\n")
            self.run_blamm("dict", name + ".mf")

    def run_blamm(self, *arguments):
        result = subprocess.run(
            [str(BINARY), *arguments], cwd=self.directory,
            capture_output=True, text=True, timeout=30,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def scan(self, name, threads, *options):
        self.run_blamm(
            "scan", "-t", str(threads), "-rc", "-rt", "0.9", *options,
            "motifs.jaspar", name + ".mf",
        )
        return sorted(read_matches(self.directory))

    def test_scanning_is_case_insensitive_across_blocks_and_strands(self):
        expected = self.scan("upper", 1, "-s")
        self.assertEqual(len(expected), 12)
        for name in ("upper", "lower", "mixed"):
            for threads in (1, 3):
                with self.subTest(case=name, threads=threads):
                    self.assertEqual(self.scan(name, threads), expected)

    def test_empirical_histogram_is_case_insensitive(self):
        histograms = {}
        for name in ("upper", "lower", "mixed"):
            self.run_blamm(
                "hist", "-e", "-t", "3", "-b", "8",
                "motifs.jaspar", name + ".mf",
            )
            lines = (self.directory / "hist_group_motif.dat").read_text().split("#")[0].splitlines()
            histograms[name] = [int(line.split()[1]) for line in lines[1:]]
        self.assertEqual(sum(histograms["upper"]), 24)
        self.assertEqual(histograms["lower"], histograms["upper"])
        self.assertEqual(histograms["mixed"], histograms["upper"])


if __name__ == "__main__":
    unittest.main()
