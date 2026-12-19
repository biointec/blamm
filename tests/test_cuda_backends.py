"""Run: python3 tests/test_cuda_backends.py /path/to/blamm [--without-fused]."""

import gzip
import os
import pathlib
import random
import subprocess
import sys
import tempfile
import unittest

from gff3 import read_matches

BINARY = pathlib.Path(sys.argv.pop(1)).resolve()
FUSED = "--without-fused" not in sys.argv
if not FUSED:
    sys.argv.remove("--without-fused")


class CudaBackendsTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = pathlib.Path(self.temp.name)
        rng = random.Random(731)
        sequence = "".join(rng.choices("ACGT", k=300)) + "N" + "aCgT" * 67
        (self.root / "sequences.fa").write_text(
            ">first\n" + sequence + "\n>second\n" + "ACGT" * 91 + "\n"
        )
        (self.root / "sequences.mf").write_text("group sequences.fa\n")
        matrices = {"constant": [[1] * 4] * 5, "tie": [[100, 100, 0, 0]] * 13}
        for i in range(129):
            matrices[f"m{i}"] = [
                [rng.randint(0, 100) for _ in range(4)]
                for _ in range([5, 8, 13, 30, 65][i % 5])
            ]
        text = ""
        for name, matrix in matrices.items():
            text += ">" + name + "\n"
            for i, base in enumerate("ACGT"):
                text += base + " [ " + " ".join(str(row[i]) for row in matrix) + " ]\n"
        (self.root / "motifs.jaspar").write_text(text)
        self.run_blamm("auto", "dict", "sequences.mf")
        self.run_blamm("auto", "hist", "-t", "1", "motifs.jaspar", "sequences.mf")

    def run_blamm(self, backend, *args, success=True):
        result = subprocess.run(
            [str(BINARY), *args], cwd=self.root, capture_output=True, text=True,
            env={**os.environ, "BLAMM_CUDA_BACKEND": backend},
            timeout=90,
        )
        self.assertEqual(result.returncode, 0 if success else 1, result.stdout + result.stderr)
        return result

    def scan(self, backend, *threshold, success=True):
        return self.run_blamm(backend, "scan", "-c", "-rc", "-t", "2", *threshold,
                              "motifs.jaspar", "sequences.mf", success=success)

    def matches(self):
        rows = list(read_matches(self.root))
        found = {(r.sequence, r.motif, r.start, r.end, r.strand): r.score for r in rows}
        self.assertEqual(len(found), len(rows), "duplicate occurrences")
        return found

    def test_pvalues_match_cpu(self):
        (self.root / "settings.cfg").write_text("MATRIX_S_W 7\nMATRIX_S_H_CPU 17\nMATRIX_S_H_GPU 17\n")

        def annotated_hits():
            hits = []
            for row in (self.root / "occurrences.gff3").read_text().splitlines()[1:]:
                seq, _, _, start, end, _, strand, _, attrs = row.split("\t")
                self.assertIn(";pvalue=", attrs)
                hits.append((seq, start, end, strand, attrs))
            self.assertTrue(hits)
            return sorted(hits)

        flags = ("--pvalues", "-pt", "0.0001")
        self.run_blamm("auto", "scan", "-rc", "-t", "2", *flags, "motifs.jaspar", "sequences.mf")
        expected = annotated_hits()
        # Compare preprocessed manifest input with the single-command gzip path.
        (self.root / "direct.fa.gz").write_bytes(gzip.compress((self.root / "sequences.fa").read_bytes()))
        for backend in (["cublas", "fused"] if FUSED else ["cublas"]):
            self.run_blamm(backend, "scan", "-c", "-rc", "-t", "2", *flags, "motifs.jaspar", "direct.fa.gz")
            self.assertEqual(annotated_hits(), expected)

    def test_selection_and_unavailable_backend(self):
        result = self.scan("auto", "-rt", "1")
        self.assertIn("fused FP32" if FUSED else "cuBLAS FP32", result.stdout)
        expected = self.matches()
        result = self.scan("cublas", "-rt", "1")
        self.assertIn("cuBLAS FP32", result.stdout)
        self.assertEqual(expected, self.matches())
        result = self.scan("fused", "-rt", "1", success=FUSED)
        if FUSED:
            self.assertIn("fused FP32", result.stdout)
            self.assertEqual(expected, self.matches())
        else:
            self.assertIn("Fused FP32 CUDA backend unavailable", result.stderr)
        result = self.scan("invalid", "-rt", "1", success=False)
        self.assertIn("BLAMM_CUDA_BACKEND must be", result.stderr)

    @unittest.skipUnless(FUSED, "requires fused backend")
    def test_match_sets_and_scores(self):
        cases = [(7, 16, ("-at", "0")), (129, 10**9, ("-at", "0")),
                 (24, 16, ("-rt", "0")), (32, 16, ("-rt", "1")),
                 (24, 16, ("-pt", "0")), (32, 16, ("-pt", "1")),
                 (32, 16, ("-pt", "0.0001"))]
        for height, tile, threshold in cases:
            with self.subTest(height=height, tile=tile, threshold=threshold):
                (self.root / "settings.cfg").write_text(
                    f"MATRIX_S_W 7\nMATRIX_S_H_GPU {height}\nMATRIX_P_TILE_MIN_ZERO_AREA {tile}\n"
                )
                self.scan("cublas", *threshold)
                expected = self.matches()
                self.scan("fused", *threshold)
                actual = self.matches()
                self.assertEqual(expected.keys(), actual.keys())
                for key in expected:
                    self.assertAlmostEqual(expected[key], actual[key], delta=0.0002)


if __name__ == "__main__":
    unittest.main()
