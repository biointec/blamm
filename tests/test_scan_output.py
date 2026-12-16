"""Run with: python3 tests/test_scan_output.py /path/to/blamm (POSIX)."""

import pathlib
import resource
import signal
import subprocess
import sys
import tempfile
import unittest


BINARY = pathlib.Path(sys.argv.pop(1)).resolve()


def limit_output_size(limit):
    # Make an oversized write return an error instead of killing the process.
    def prepare_child():
        signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
        resource.setrlimit(resource.RLIMIT_FSIZE, (limit, limit))
    return prepare_child


class ScanOutputTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.directory = pathlib.Path(self.temp.name)
        (self.directory / "settings.cnf").write_text(
            "MATRIX_S_W 4\nMATRIX_S_H 2\nFLUSHOUTPUT 1\n"
        )
        (self.directory / "motifs.jaspar").write_text(
            ">motif\nA [ 100 0 ]\nC [ 0 100 ]\nG [ 0 0 ]\nT [ 0 0 ]\n"
        )
        for name, sequence in (("small", "ACGT" * 2), ("large", "ACGT" * 300)):
            (self.directory / (name + ".fa")).write_text(">seq\n" + sequence + "\n")
            (self.directory / (name + ".mf")).write_text("group " + name + ".fa\n")
            result = self.run_blamm("dict", name + ".mf")
            self.assertEqual(result.returncode, 0, result.stderr)

    def run_blamm(self, *arguments, limit=None):
        return subprocess.run(
            [str(BINARY), *arguments], cwd=self.directory,
            capture_output=True, text=True, timeout=30,
            preexec_fn=limit_output_size(limit) if limit is not None else None,
        )

    def scan(self, name="small", mode=(), output="occurrences.txt", limit=None):
        return self.run_blamm(
            "scan", *mode, "-t", "3", "-at", "-100", "-o", output,
            "motifs.jaspar", name + ".mf", limit=limit,
        )

    def assert_output_failure(self, result, filename):
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn(filename, result.stderr)
        self.assertNotIn("Wrote ", result.stdout)

    def test_missing_output_directory(self):
        self.assert_output_failure(
            self.scan(output="missing/occurrences.txt"), "missing/occurrences.txt"
        )

    def test_output_path_is_a_directory(self):
        (self.directory / "output").mkdir()
        self.assert_output_failure(self.scan(output="output"), "output")

    def test_threshold_file_cannot_be_opened(self):
        (self.directory / "PWMthresholds.txt").mkdir()
        self.assert_output_failure(self.scan(), "PWMthresholds.txt")

    def test_occurrence_writes_and_close_detect_file_size_limit(self):
        # Small output remains buffered until close; large output also
        # exercises failed writes in scan workers. Thresholds fit in 128 bytes.
        for name in ("small", "large"):
            for mode in ((), ("-s",)):
                with self.subTest(input=name, mode=mode):
                    self.assert_output_failure(
                        self.scan(name=name, mode=mode, limit=128), "occurrences.txt"
                    )

    def test_threshold_write_detects_file_size_limit(self):
        self.assert_output_failure(self.scan(limit=1), "PWMthresholds.txt")

    def test_successful_output(self):
        result = self.scan()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        rows = (self.directory / "occurrences.txt").read_text().splitlines()
        self.assertEqual(len(rows), 7)
        self.assertIn("Wrote 7 matches", result.stdout)

    def test_threshold_report_includes_motifs_longer_than_fifteen_bases(self):
        motifs = []
        names = []
        for length in (15, 16, 18):
            name = "length" + str(length)
            names.append(name)
            motifs.append(">" + name + "\n")
            for base in "ACGT":
                counts = ["100" if base == "A" else "0"] * length
                motifs.append(base + " [ " + " ".join(counts) + " ]\n")
        (self.directory / "motifs.jaspar").write_text("".join(motifs))
        for options, copies in (((), 1), (("-rc",), 2)):
            with self.subTest(options=options):
                result = self.run_blamm(
                    "scan", "-t", "2", "-at", "0", *options,
                    "motifs.jaspar", "large.mf",
                )
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                rows = (self.directory / "PWMthresholds.txt").read_text().splitlines()
                fields = [row.split() for row in rows]
                self.assertEqual(sorted(row[1] for row in fields), sorted(names * copies))
                for row in fields:
                    self.assertEqual(len(row), 5)
                    self.assertEqual(row[0], "group")
                    self.assertLess(float(row[2]), 0.0)
                    self.assertEqual(float(row[3]), 0.0)
                    self.assertGreater(float(row[4]), 0.0)


if __name__ == "__main__":
    unittest.main()
