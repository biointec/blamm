"""Run with: python3 tests/test_fasta_line_endings.py /path/to/blamm"""

import pathlib
import subprocess
import sys
import tempfile
import unittest


BINARY = pathlib.Path(sys.argv.pop(1)).resolve()


class FastaLineEndingsTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.directory = pathlib.Path(self.temp.name)
        (self.directory / "settings.cnf").write_text(
            "MATRIX_S_W 3\nMATRIX_S_H 2\n"
        )
        (self.directory / "motifs.jaspar").write_text(
            ">motif\nA [ 0 0 ]\nC [ 100 0 ]\nG [ 0 100 ]\nT [ 0 0 ]\n"
        )
        # Matches cross sequence lines, including an empty line in second.
        lines = [">first", "AC", "GTACGT", ">second", "C", "", "G"]
        self.cases = []
        for label, newline in (("lf", "\n"), ("crlf", "\r\n")):
            for trailing_newline in (False, True):
                name = label + ("_terminated" if trailing_newline else "_unterminated")
                self.cases.append(name)
                content = newline.join(lines) + (newline if trailing_newline else "")
                (self.directory / (name + ".fa")).write_bytes(content.encode("ascii"))
                (self.directory / (name + ".mf")).write_text("group " + name + ".fa\n")
                self.run_blamm("dict", name + ".mf")

    def run_blamm(self, *arguments):
        result = subprocess.run(
            [str(BINARY), *arguments], cwd=self.directory,
            capture_output=True, text=True, timeout=30,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_scanning_preserves_coordinates_and_matches_across_lines(self):
        expected = [("first", 1, 3), ("first", 5, 7), ("second", 0, 2)]
        for name in self.cases:
            for mode in ([], ["-s"]):
                for threads in (1, 3):
                    with self.subTest(case=name, mode=mode, threads=threads):
                        self.run_blamm(
                            "scan", *mode, "-t", str(threads), "-rt", "0.9",
                            "motifs.jaspar", name + ".mf",
                        )
                        rows = (self.directory / "occurrences.txt").read_text().splitlines()
                        actual = []
                        for row in rows:
                            fields = row.split()
                            actual.append((fields[0], int(fields[3]), int(fields[4])))
                        self.assertEqual(sorted(actual), expected)

    def test_empirical_histogram_includes_windows_across_lines(self):
        expected = None
        for name in self.cases:
            with self.subTest(case=name):
                self.run_blamm(
                    "hist", "-e", "-t", "3", "-b", "8",
                    "motifs.jaspar", name + ".mf",
                )
                data = (self.directory / "hist_group_motif.dat").read_text()
                counts = [int(line.split()[1]) for line in data.splitlines()[1:]]
                self.assertEqual(sum(counts), 8)
                if expected is None:
                    expected = data
                self.assertEqual(data, expected)


if __name__ == "__main__":
    unittest.main()
