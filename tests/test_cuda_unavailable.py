"""Run with: python3 tests/test_cuda_unavailable.py /path/to/cpu-only/blamm"""

import pathlib
import subprocess
import sys
import tempfile
import unittest


BINARY = pathlib.Path(sys.argv.pop(1)).resolve()


class CudaUnavailableTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.directory = pathlib.Path(self.temp.name)
        (self.directory / "sequences.fa").write_text(">seq\nACGT\n")
        (self.directory / "sequences.mf").write_text("group sequences.fa\n")
        (self.directory / "motifs.jaspar").write_text(
            ">motif\nA [ 100 ]\nC [ 0 ]\nG [ 0 ]\nT [ 0 ]\n"
        )
        result = self.run_blamm("dict", "sequences.mf")
        self.assertEqual(result.returncode, 0, result.stderr)

    def run_blamm(self, *arguments):
        return subprocess.run(
            [str(BINARY), *arguments], cwd=self.directory,
            capture_output=True, text=True, timeout=30,
        )

    def assert_cuda_failure(self, *options):
        result = self.run_blamm(
            "scan", *options, "-t", "1", "-o", "matches.txt",
            "motifs.jaspar", "sequences.mf",
        )
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn("CUDA support not enabled", result.stderr)
        self.assertNotIn("Wrote ", result.stdout)

    def test_cuda_request_fails_before_creating_output(self):
        for options in (("-c",), ("--cuda",), ("-s", "-c")):
            with self.subTest(options=options):
                self.assert_cuda_failure(*options)
                self.assertFalse((self.directory / "matches.txt").exists())
                self.assertFalse((self.directory / "PWMthresholds.txt").exists())

    def test_cuda_request_preserves_existing_output(self):
        for name in ("matches.txt", "PWMthresholds.txt"):
            (self.directory / name).write_text("existing output\n")
        self.assert_cuda_failure("-c")
        for name in ("matches.txt", "PWMthresholds.txt"):
            self.assertEqual((self.directory / name).read_text(), "existing output\n")


if __name__ == "__main__":
    unittest.main()
