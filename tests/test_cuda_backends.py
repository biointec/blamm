"""Run: python3 tests/test_cuda_backends.py /path/to/blamm [--without-fused]."""

from collections import Counter
import gzip
import os
import pathlib
import random
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from gff3 import read_matches

BINARY = pathlib.Path(sys.argv.pop(1)).resolve()
FUSED = "--without-fused" not in sys.argv
if not FUSED:
    sys.argv.remove("--without-fused")
os.environ.pop("BLAMM_CUDA_WORKERS", None)
os.environ.pop("BLAMM_CUDA_FAST_COUNT", None)


def single_gpu(test):
    # Select the first GPU inside the scheduler's allocation. Worker counts
    # are per device, whereas -t is shared by all visible devices.
    first = os.environ.get("CUDA_VISIBLE_DEVICES", "0").split(",")[0]
    return patch.dict(os.environ, CUDA_VISIBLE_DEVICES=first)(test)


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
        if (backend == "fp16" and success and "Fused FP16 CUDA backend unavailable" in result.stderr
                and "operation not supported" in result.stderr):
            self.skipTest("requires a Tensor Core kernel compiled for SM75 or later")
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

    def test_count_matches_gff3(self):
        (self.root / "settings.cfg").write_text("MATRIX_S_W 7\nMATRIX_S_H_GPU 17\n")
        for backend in (["cublas", "fused", "fp16"] if FUSED else ["cublas"]):
            for flags in [("-pt", "0.0001"), ("-rt", "0")]:
                with self.subTest(backend=backend, flags=flags):
                    self.scan(backend, *flags)
                    hits = Counter((r.motif, r.strand) for r in read_matches(self.root))
                    self.scan(backend, "--count", *flags)
                    rows = (self.root / "counts.tsv").read_text().splitlines()[1:]
                    names = set()
                    for row in rows:
                        group, motif, forward, reverse, total = row.split("\t")
                        names.add(motif)
                        self.assertEqual(group, "group")
                        self.assertEqual(int(forward), hits[motif, "+"])
                        self.assertEqual(int(reverse), hits[motif, "-"])
                        self.assertEqual(int(total), int(forward) + int(reverse))
                    self.assertEqual(len(names), 131)
                    self.assertEqual(len(rows), len(names))

    @single_gpu
    def test_multiple_workers_and_fast_counts(self):
        (self.root / "settings.cfg").write_text("MATRIX_S_W 7\nMATRIX_S_H_GPU 128\n")
        # Leave empirical cutoffs for some motifs and use theoretical ones for the rest.
        self.run_blamm("auto", "hist", "-e", "-b", "3", "-t", "1",
                       "motifs.jaspar", "sequences.mf")
        histograms = sorted(self.root.glob("hist*.dat"))
        self.assertGreater(len(histograms), 1)
        for path in histograms[::2]:
            path.unlink()
        for backend in (["cublas", "fused", "fp16"] if FUSED else ["cublas"]):
            for flags in [("-pt", "0.01", "--no-histograms"), ("-pt", "0.01"), ("-rt", "0")]:
                with self.subTest(backend=backend, flags=flags):
                    args = ("scan", "-c", "-rc", "-t", "6", "--count", *flags,
                            "motifs.jaspar", "sequences.mf")
                    with patch.dict(os.environ, BLAMM_CUDA_WORKERS="1", BLAMM_CUDA_FAST_COUNT="0"):
                        baseline = self.run_blamm(backend, *args)
                    self.assertNotIn("Using fast counting", baseline.stdout)
                    expected = (self.root / "counts.tsv").read_bytes()
                    with patch.dict(os.environ, BLAMM_CUDA_WORKERS="3"):
                        result = self.run_blamm(backend, *args)
                    self.assertEqual("Using fast counting" in result.stdout, "-pt" in flags)
                    if "--no-histograms" not in flags:
                        self.assertNotIn("FP16 loss filter", result.stdout)
                    self.assertIn("3 scan worker(s)", result.stdout)
                    self.assertEqual(expected, (self.root / "counts.tsv").read_bytes())

        for args in [(), ("--count",)]:
            result = self.scan("auto", "-pt", "0.01", *args)
            self.assertIn("FP32", result.stdout)

        expected = (self.root / "counts.tsv").read_bytes()
        # A mixed group must fail before truncating a previous output file.
        error = self.scan("int8", "--count", "-pt", "0.01", success=False)
        self.assertRegex(error.stderr, "INT8 (requires theoretical cutoffs|CUDA backend unavailable)")
        self.assertEqual(expected, (self.root / "counts.tsv").read_bytes())

    @single_gpu
    def test_loss_counts_match_cpu(self):
        # Exercise 8-base packing, partial motif tiles, overlap and ambiguity.
        # The dense cutoff overflows the initial candidate buffer and retries.
        rng = random.Random(127)
        seq = "".join(rng.choices("ACGTacgt", k=5207))
        (self.root / "blocks.fa").write_text(
            ">a\n" + seq[:1662] + "N" + seq[1662:3001] + "\n>b\n" + seq[3001:] + "\n")
        lengths = [1, 4, 7, 8, 9, 12, 15, 16, 17, 24, 25, 32, 33, 40, 65, 99, 128]
        motifs = ">constant\nA [ 1 ]\nC [ 1 ]\nG [ 1 ]\nT [ 1 ]\n"
        for n in lengths:
            motifs += f">m{n}\n"
            for base in "ACGT":
                motifs += base + " [ " + " ".join(str(rng.randrange(101)) for _ in range(n)) + " ]\n"
        (self.root / "blocks.jaspar").write_text(motifs)
        (self.root / "settings.cfg").write_text(
            "MATRIX_S_W 13\nMATRIX_S_H_GPU 128\nMATRIX_P_TILE_MIN_ZERO_AREA 16\n")
        # A fused build may only contain pre-Ampere device code.
        for alpha in ("0.0001", "0.995"):
            args = ("-t", "3", "-rc", "-pt", alpha, "--count", "blocks.jaspar", "blocks.fa")
            self.run_blamm("auto", "scan", *args)
            expected = (self.root / "counts.tsv").read_bytes()
            thresholds = (self.root / "PWMthresholds.txt").read_bytes()
            with patch.dict(os.environ, BLAMM_CUDA_WORKERS="2"):
                if FUSED:
                    result = self.run_blamm("fp16", "scan", "-c", *args)
                    self.assertEqual(expected, (self.root / "counts.tsv").read_bytes())
                    self.assertEqual(thresholds, (self.root / "PWMthresholds.txt").read_bytes())
                    if "FP16 loss filter" in result.stdout:
                        self.run_blamm("int8", "scan", "-c", *args)
                        self.assertEqual(expected, (self.root / "counts.tsv").read_bytes())
                        self.assertEqual(thresholds, (self.root / "PWMthresholds.txt").read_bytes())
                        continue
                error = self.run_blamm("int8", "scan", "-c", *args, success=False)
                self.assertIn("INT8 CUDA backend unavailable", error.stderr)

    @single_gpu
    @unittest.skipUnless(FUSED, "requires fused backend")
    def test_loss_filter_exact_to_binned_boundary(self):
        # With uniform background, all 4**8 A-prefixed words outrank the
        # others. Distinct primes (4 * count + 1) give 65,536 distinct ranks,
        # filling the exact tail. The next group includes CAAAAAAAA, whose
        # loss comes from just one position. The binned tail can accept it.
        (self.root / "ranked.jaspar").write_text(
            ">ranked\nA [ 1000 325 330 340 343 345 352 357 358 ]\n"
            "C [ 0 303 304 307 309 312 319 322 324 ]\n"
            "G [ 0 274 277 279 282 288 295 298 300 ]\n"
            "T [ 0 252 253 255 258 262 265 267 273 ]\n")
        words = "N".join(a + b * 8 for a in "ACGT" for b in "ACGT")
        (self.root / "uniform.fa").write_text(">u\n" + words + "\n")
        (self.root / "biased.fa").write_text(">b\n" + words + "N" + "g" * 2048 + "\n")
        (self.root / "groups.mf").write_text("uniform uniform.fa\nbiased biased.fa\n")
        (self.root / "settings.cfg").write_text("MATRIX_S_W 15\nMATRIX_S_H_GPU 128\n")
        for alpha in ("0.25", "0.5"):
            args = ("-t", "2", "-rc", "-pt", alpha, "--count", "ranked.jaspar", "groups.mf")
            self.run_blamm("auto", "scan", "-s", *args)
            expected = (self.root / "counts.tsv").read_bytes()
            forward = int(next(row.split()[2] for row in expected.splitlines() if row.startswith(b"uniform\t")))
            if alpha == "0.25":
                self.assertEqual(forward, 4)
            else:
                self.assertGreaterEqual(forward, 7)
            result = self.run_blamm("fp16", "scan", "-c", *args)
            self.assertEqual(expected, (self.root / "counts.tsv").read_bytes())
            if "FP16 loss filter" in result.stdout:
                self.run_blamm("int8", "scan", "-c", *args)
                self.assertEqual(expected, (self.root / "counts.tsv").read_bytes())

    @single_gpu
    @unittest.skipUnless(FUSED, "requires fused backend")
    def test_loss_cutoff_ties_and_fallbacks(self):
        # Exactly one optimal 6-mer per strand under a uniform background.
        (self.root / "tie.fa").write_text(">s\n" + "AAAAAACCCCCCGGGGGGTTTTTT" * 100 + "\n")
        (self.root / "tie.jaspar").write_text(
            ">best\n" + "".join(b + " [ " + ("10 " if b == "A" else "0 ") * 6 + "]\n" for b in "ACGT"))
        paths = ("tie.jaspar", "tie.fa")
        flags = ("scan", "-c", "-t", "2", "-rc")
        for alpha, hits in [("0.000244140624", 0), ("0.000244140625", 100)]:
            args = (*flags, "--count", "-pt", alpha, *paths)
            result = self.run_blamm("fp16", *args)
            loss = "FP16 loss filter" in result.stdout
            expected = (self.root / "counts.tsv").read_bytes()
            self.assertEqual([int(v) for v in expected.splitlines()[1].split()[-3:]], [hits, hits, 2 * hits])
            if loss:
                self.run_blamm("int8", *args)
                self.assertEqual(expected, (self.root / "counts.tsv").read_bytes())

        if not loss:
            return
        with patch.dict(os.environ, BLAMM_CUDA_FAST_COUNT="0"):
            self.assertNotIn("FP16 loss filter", self.run_blamm("fp16", *args).stdout)
            self.assertEqual(expected, (self.root / "counts.tsv").read_bytes())
            self.assertIn("INT8 requires", self.run_blamm("int8", *args, success=False).stderr)
        for options in [("-pt", "0.01"), ("--count", "-rt", "0"), ("--count", "-pt", "1")]:
            result = self.run_blamm("int8", *flags, *options, *paths, success=False)
            self.assertIn("INT8 requires", result.stderr)
        (self.root / "settings.cfg").write_text("MATRIX_S_H_GPU 129\n")
        self.assertNotIn("FP16 loss filter", self.run_blamm("fp16", *args).stdout)
        self.assertEqual(expected, (self.root / "counts.tsv").read_bytes())
        self.assertIn("MATRIX_S_H_GPU", self.run_blamm("int8", *args, success=False).stderr)
        (self.root / "settings.cfg").unlink()
        (self.root / "tie.jaspar").write_text(
            ">long\n" + "".join(b + " [ " + ("10 " if b == "A" else "0 ") * 129 + "]\n" for b in "ACGT"))
        self.assertNotIn("FP16 loss filter", self.run_blamm("fp16", *args).stdout)
        self.assertIn("motifs up to 128", self.run_blamm("int8", *args, success=False).stderr)

    @single_gpu
    def test_automatic_precision(self):
        # A fused build may only have FP32, or FP16 but no SM80 loss kernels.
        fallback = "fused FP32" if FUSED else "cuBLAS FP32"
        explicit = "fused" if FUSED else "cublas"
        (self.root / "settings.cfg").write_text("MATRIX_S_W 7\nMATRIX_S_H_GPU 128\n")
        flags = ("-pt", "0.01", "--no-histograms")
        for extra, name in [(("--count",), "counts.tsv"), (("--pvalues",), "occurrences.gff3"),
                            (("-f", "bed"), "occurrences.bed")]:
            with self.subTest(extra=extra):
                file = self.root / name
                result = self.scan(explicit, *flags, *extra)
                self.assertIn(fallback, result.stdout)
                expected = sorted(file.read_bytes().splitlines())
                cutoffs = (self.root / "PWMthresholds.txt").read_bytes()
                selected = fallback
                if FUSED:
                    probe = self.scan("fp16", *flags, *extra)
                    if "--count" not in extra:
                        selected = "fused FP16"
                    elif "FP16 loss filter" in probe.stdout:
                        selected = "INT8 loss"
                result = self.scan("auto", *flags, *extra)
                self.assertIn("GPU 0: " + selected, result.stdout)
                self.assertEqual(expected, sorted(file.read_bytes().splitlines()))
                self.assertEqual(cutoffs, (self.root / "PWMthresholds.txt").read_bytes())

        with patch.dict(os.environ, BLAMM_CUDA_FAST_COUNT="0"):
            self.assertIn(fallback, self.scan("auto", "--count", *flags).stdout)
        (self.root / "settings.cfg").write_text("MATRIX_S_H_GPU 129\n")
        self.assertIn(fallback, self.scan("auto", "--count", *flags).stdout)
        for args in [("-at", "2"), ("-rt", "1"), ("-pt", "0"), ("--count", "-pt", "1")]:
            self.assertIn(fallback, self.scan("auto", *args).stdout)

    @single_gpu
    def test_automatic_workers(self):
        # The two groups share one invocation but have different amounts of work.
        (self.root / "settings.cfg").write_text("MATRIX_S_W 8\nMATRIX_S_H_GPU 128\n")
        (self.root / "large.fa").write_text(">large\n" + "ACGT" * 2048 + "\n")
        (self.root / "groups.mf").write_text("small sequences.fa\nlarge large.fa\n")
        for flags, name in [(("--count",), "counts.tsv"), ((), "occurrences.gff3")]:
            args = ("-pt", "0.001", "-rc", *flags, "motifs.jaspar", "groups.mf")
            output = self.root / name
            with patch.dict(os.environ, BLAMM_CUDA_WORKERS="1"):
                result = self.run_blamm("auto", "scan", "-c", "-t", "6", *args)
                self.assertEqual(result.stdout.count("Using 1 scan worker(s)"), 2)
                expected = sorted(output.read_bytes().splitlines())
            for threads, count in [(1, 1), (2, 2 if flags else 1), (4, 3 if flags else 2), (6, 3)]:
                with self.subTest(flags=flags, threads=threads):
                    result = self.run_blamm("auto", "scan", "-c", "-t", str(threads), *args)
                    workers = [int(line.split()[1]) for line in result.stdout.splitlines()
                               if "scan worker(s)" in line]
                    self.assertEqual(workers, [1, count])
                    self.assertEqual(expected, sorted(output.read_bytes().splitlines()))

    @single_gpu
    def test_invalid_worker_options(self):
        for name, value in [("BLAMM_CUDA_WORKERS", "0"), ("BLAMM_CUDA_WORKERS", "-1"),
                            ("BLAMM_CUDA_WORKERS", "3"), ("BLAMM_CUDA_FAST_COUNT", "2")]:
            with self.subTest(name=name, value=value), patch.dict(os.environ, {name: value}):
                result = self.scan("auto", "-rt", "1", success=False)
                self.assertIn(name, result.stderr)

    @single_gpu
    def test_dense_output_reuses_writer_buffers(self):
        # Cover buffer reuse, inline writes and an uneven writer allocation.
        sequence = "ACGT" * 45001
        (self.root / "dense.fa").write_text(">dense\n" + sequence + "\n")
        (self.root / "one.jaspar").write_text(">m\nA [ 1 ]\nC [ 1 ]\nG [ 1 ]\nT [ 1 ]\n")
        (self.root / "settings.cfg").write_text("MATRIX_S_W 250\nMATRIX_S_H_GPU 256\n")
        for workers, threads, slots in [(1, 8, 4), (3, 3, 0), (3, 5, 2)]:
            with self.subTest(workers=workers, threads=threads), patch.dict(
                os.environ, BLAMM_CUDA_WORKERS=str(workers)
            ):
                result = self.run_blamm("auto", "scan", "-c", "-rc", "-t", str(threads), "-rt", "0",
                                        "-o", "dense.bed.gz", "one.jaspar", "dense.fa")
                self.assertIn(f"Using {slots} output writer slot(s)", result.stdout)
                seen = {"+": bytearray(len(sequence)), "-": bytearray(len(sequence))}
                with gzip.open(self.root / "dense.bed.gz", "rt") as output:
                    for line in output:
                        seq, start, end, motif, score, strand = line.rstrip().split("\t")
                        self.assertEqual((seq, int(end), motif, score), ("dense", int(start) + 1, "m", "0"))
                        seen[strand][int(start)] += 1
                for counts in seen.values():
                    self.assertEqual(counts.count(1), len(sequence))

    def prepare_failure_scan(self):
        (self.root / "settings.cfg").write_text("MATRIX_S_W 125\nMATRIX_S_H_GPU 256\n")
        (self.root / "dense.fa").write_text(">dense\n" + "ACGT" * 450000 + "\n")
        (self.root / "one.jaspar").write_text(">m\nA [ 1 ]\nC [ 1 ]\nG [ 1 ]\nT [ 1 ]\n")

    @unittest.skipUnless(os.environ.get("BLAMM_TEST_FAIL_SGEMM"), "requires Linux cuBLAS test module")
    @single_gpu
    def test_failed_gemm_aborts_scan(self):
        self.prepare_failure_scan()
        for workers in ("1", "2"):
            with self.subTest(workers=workers), patch.dict(
                os.environ, LD_PRELOAD=os.environ["BLAMM_TEST_FAIL_SGEMM"],
                BLAMM_CUDA_WORKERS=workers,
            ):
                result = self.run_blamm("cublas", "scan", "-c", "-t", "6", "-rt", "0",
                                        "-o", "failed.bed", "one.jaspar", "dense.fa", success=False)
                self.assertRegex(result.stderr, r"GPU \d+: cublasSgemm failed")
                self.assertNotIn("Wrote ", result.stdout)
                # Without cancellation the surviving worker writes 1,768,000 rows.
                self.assertLess((self.root / "failed.bed").stat().st_size, 10_000_000)

    @unittest.skipUnless(pathlib.Path("/dev/full").exists(), "requires /dev/full")
    @single_gpu
    def test_failed_gpu_output_aborts_scan(self):
        self.prepare_failure_scan()
        for threads in (3, 6):
            with self.subTest(threads=threads), patch.dict(os.environ, BLAMM_CUDA_WORKERS="3"):
                result = self.run_blamm("auto", "scan", "-c", "-t", str(threads), "-rt", "0",
                                        "-o", "/dev/full", "one.jaspar", "dense.fa", success=False)
                self.assertIn("Cannot write output file", result.stderr)
                self.assertNotIn("Wrote ", result.stdout)
                self.assertNotIn("100%", result.stdout)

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
            result = self.scan("fp16", "-rt", "1", success=False)
            self.assertIn("Fused FP16 CUDA backend unavailable", result.stderr)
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

    @unittest.skipUnless(FUSED, "requires fused backend")
    def test_fused_fp32_batch_boundaries(self):
        # Two full batches of 128 offsets and a one-offset tail per row.
        # Sparse hits keep batching active across rows and sequence blocks.
        width, height = 257, 5
        starts = [0, 127, 128, 255, 256, 257, 4 * width + 128,
                  height * width - 1, height * width, height * width + 128]
        sequence = list("C" * (starts[-1] + 1))
        for i, start in enumerate(starts):
            sequence[start] = "AG"[i % 2]
        (self.root / "sparse.fa").write_text(">s\n" + "".join(sequence) + "\n")
        (self.root / "sparse.jaspar").write_text(
            ">m\nA [ 100 ]\nC [ 0 ]\nG [ 50 ]\nT [ 0 ]\n"
        )
        (self.root / "settings.cfg").write_text(
            f"MATRIX_S_W {width}\nMATRIX_S_H_GPU {height}\n"
        )
        args = ("-at", "0", "sparse.jaspar", "sparse.fa")
        self.run_blamm("auto", "scan", "-s", *args)
        expected = self.matches()
        self.assertEqual(sorted(key[2] for key in expected), starts)
        self.assertEqual(len(set(expected.values())), 2)
        self.run_blamm("fused", "scan", "-c", *args)
        self.assertEqual(self.matches(), expected)

    @unittest.skipUnless(FUSED, "requires fused backend")
    def test_fp16_reproduces_fused_fp32(self):
        # Odd heights require padding. All-hit scans exceed the two-matrix
        # candidate buffer and must retry without duplicating or losing hits.
        cases = [
            (7, 7, 16, ("-rt", "0")),
            (17, 7, 10**9, ("-rt", "1")),
            (129, 9, 16, ("-at", "0")),
            (1, 257, 16, ("-rt", "0.83")),
            (16, 1, 16, ("-pt", "0")),
            (8, 11, 16, ("-pt", "1")),
            (23, 19, 16, ("--pvalues", "-pt", "0.0001")),
        ]
        for height, width, tile, flags in cases:
            with self.subTest(height=height, width=width, flags=flags):
                (self.root / "settings.cfg").write_text(
                    f"MATRIX_S_W {width}\nMATRIX_S_H_GPU {height}\nMATRIX_P_TILE_MIN_ZERO_AREA {tile}\n"
                )
                self.scan("fused", *flags)
                output = self.root / "occurrences.gff3"
                expected = sorted(output.read_bytes().splitlines())
                cutoffs = (self.root / "PWMthresholds.txt").read_bytes()
                result = self.scan("fp16", *flags)
                self.assertIn("fused FP16", result.stdout)
                self.assertEqual(cutoffs, (self.root / "PWMthresholds.txt").read_bytes())
                self.assertEqual(expected, sorted(output.read_bytes().splitlines()))

    @unittest.skipUnless(FUSED, "requires fused backend")
    def test_fp16_rounding_across_cutoff(self):
        # Uniform background. log2(5/3) rounds down in binary16. The
        # adjacent count matrix has a score just below the same cutoff.
        (self.root / "uniform.fa").write_text(">s\nAAAACCCCGGGGTTTT\n")
        (self.root / "near.jaspar").write_text(
            ">above\nA [ 1 ]\nC [ 1 ]\nG [ 0 ]\nT [ 0 ]\n"
            ">below\nA [ 12499 ]\nC [ 12500 ]\nG [ 2500 ]\nT [ 2500 ]\n"
        )
        for backend in ("fused", "fp16"):
            self.run_blamm(backend, "scan", "-c", "-at", "0.73695", "near.jaspar", "uniform.fa")
            hits = self.matches()
            self.assertIn(("s", "above", 0, 1, "+"), hits)
            self.assertNotIn(("s", "below", 0, 1, "+"), hits)
            self.assertAlmostEqual(hits["s", "above", 0, 1, "+"], 0.73696559, places=6)


if __name__ == "__main__":
    unittest.main()
