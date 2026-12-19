"""Run manually on a Linux CPU release build. Sanitizers reserve more address space."""

import os
import pathlib
import resource
import subprocess
import sys
import tempfile
import unittest


BINARY = pathlib.Path(sys.argv.pop(1)).resolve()


def limit_memory():
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    resource.setrlimit(resource.RLIMIT_AS, (512 << 20, 512 << 20))


class MemoryLimitTest(unittest.TestCase):
    def test_allocation_failure_reports_an_error(self):
        with tempfile.TemporaryDirectory() as work:
            root = pathlib.Path(work)
            (root / "x.fa").write_text(">x\nACGT\n")
            (root / "m.cb").write_text(">m\n1 2 3 4\n")
            (root / "settings.cfg").write_text("MATRIX_S_W 100000\nMATRIX_S_H_CPU 1000\n")
            for cmd in (["scan"], ["hist", "-e"]):
                with self.subTest(command=cmd):
                    result = subprocess.run(
                        [BINARY, *cmd, "-t", "1", "m.cb", "x.fa"], cwd=root,
                        env={**os.environ, "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"},
                        capture_output=True, timeout=10, preexec_fn=limit_memory,
                    )
                    self.assertEqual(result.returncode, 1, result.stderr)
                    self.assertIn(b"bad_alloc", result.stderr)


if __name__ == "__main__":
    unittest.main()
