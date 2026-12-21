"""Run with: python3 tests/test_scan_output.py /path/to/blamm (POSIX)."""

import gzip
import math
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
        (self.directory / "settings.cfg").write_text(
            "MATRIX_S_W 4\nMATRIX_S_H_CPU 2\nFLUSHOUTPUT 1\n"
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

    def scan(self, name="small", mode=(), output=None, limit=None):
        destination = ["-o", output] if output is not None else []
        return self.run_blamm(
            "scan", *mode, "-t", "3", "-at", "-100", *destination,
            "motifs.jaspar", name + ".mf", limit=limit,
        )

    def assert_output_failure(self, result, filename):
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn(filename, result.stderr)
        self.assertNotIn("Wrote ", result.stdout)

    def test_missing_output_directory(self):
        self.assert_output_failure(
            self.scan(output="missing/occurrences.gff3"), "missing/occurrences.gff3"
        )

    def test_output_path_is_a_directory(self):
        (self.directory / "output").mkdir()
        self.assert_output_failure(self.scan(output="output"), "output")

    def test_threshold_file_cannot_be_opened(self):
        (self.directory / "PWMthresholds.txt").mkdir()
        self.assert_output_failure(self.scan(), "PWMthresholds.txt")

    def test_invalid_pwm_preserves_outputs_before_scanning_any_group(self):
        (self.directory / "settings.cfg").write_text("PSEUDOCOUNT 0\n")
        # A zero motif count is invalid immediately. With positive counts,
        # only the second group's missing background bases invalidate the PWM.
        (self.directory / "positive.jaspar").write_text(
            ">positive\nA [ 4 ]\nC [ 3 ]\nG [ 2 ]\nT [ 1 ]\n"
        )
        (self.directory / "biased.fa").write_text(">biased\nAAAA\n")
        (self.directory / "groups.mf").write_text("first small.fa\nsecond biased.fa\n")
        hits = self.directory / "occurrences.gff3"
        cuts = self.directory / "PWMthresholds.txt"
        for flags, motifs, sequences in [
            ((), "motifs.jaspar", "small.mf"),
            (("-at", "0"), "positive.jaspar", "groups.mf"),
            (("-pt", "1"), "positive.jaspar", "groups.mf"),
            (("-pt", "0.5", "--no-histograms"), "positive.jaspar", "groups.mf"),
        ]:
            for output in ((), ("-o", "-")):
                with self.subTest(flags=flags, output=output):
                    hits.write_bytes(b"previous hits")
                    cuts.write_bytes(b"previous thresholds")
                    result = self.run_blamm("scan", "-q", "-t", "1", *flags, *output,
                                            motifs, sequences)
                    self.assert_output_failure(result, "Non-finite PWM weight")
                    self.assertEqual(result.stdout, "")
                    self.assertEqual(hits.read_bytes(), b"previous hits")
                    self.assertEqual(cuts.read_bytes(), b"previous thresholds")

    def test_occurrence_writes_and_close_detect_file_size_limit(self):
        # Small output remains buffered until close; large output also
        # exercises failed writes in scan workers. Thresholds fit in 128 bytes.
        for name in ("small", "large"):
            for mode in ((), ("-s",)):
                with self.subTest(input=name, mode=mode):
                    self.assert_output_failure(
                        self.scan(name=name, mode=mode, limit=128), "occurrences.gff3"
                    )

    def test_threshold_write_detects_file_size_limit(self):
        self.assert_output_failure(self.scan(limit=1), "PWMthresholds.txt")
        flags = ("--thresholds-output", "job.tsv", "--quiet")
        self.assert_output_failure(self.scan(mode=flags, limit=1), "job.tsv")

    def test_quiet_pipe_without_thresholds(self):
        default = self.directory / "PWMthresholds.txt"
        for mode in [(), ("-f", "bed"), ("--count",)]:
            expected = self.scan(mode=mode, output="-")
            self.assertEqual(expected.returncode, 0, expected.stderr)
            default.unlink()
            default.mkdir()
            result = self.scan(mode=(*mode, "--quiet", "--no-thresholds-output"), output="-")
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(result.stderr, "")
            self.assertEqual(sorted(result.stdout.splitlines()), sorted(expected.stdout.splitlines()))
            default.rmdir()

    def test_custom_thresholds_and_conflicting_options(self):
        flags = ("--thresholds-output", "cuts.tsv")
        self.assertEqual(self.scan().returncode, 0)
        default = self.directory / "PWMthresholds.txt"
        expected = default.read_bytes()
        default.write_text("unrelated")
        result = self.scan(mode=flags)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual((self.directory / "cuts.tsv").read_bytes(), expected)
        self.assertEqual(default.read_text(), "unrelated")
        for mode in [(*flags, "--no-thresholds-output"), ("--no-thresholds-output", *flags),
                     ("--thresholds-output", "--no-thresholds-output"),
                     (*flags, *flags), ("--thresholds-output", "-"), ("--thresholds-output", "")]:
            self.assert_output_failure(self.scan(mode=mode), "--thresholds-output")

    def test_parallel_scans_have_independent_outputs(self):
        def command(name, threshold):
            return [str(BINARY), "scan", "-t", "2", "-q", "--count", "-at", threshold,
                    "--thresholds-output", name + ".cuts", "-o", name + ".tsv",
                    "motifs.jaspar", "large.mf"]

        with subprocess.Popen(command("all", "-100"), cwd=self.directory) as first, \
             subprocess.Popen(command("none", "100"), cwd=self.directory) as second:
            self.assertEqual(first.wait(timeout=30), 0)
            self.assertEqual(second.wait(timeout=30), 0)
        self.assertFalse((self.directory / "PWMthresholds.txt").exists())
        for name, threshold, count in [("all", "-100", "1199"), ("none", "100", "0")]:
            self.assertEqual((self.directory / (name + ".cuts")).read_text().split()[3], threshold)
            self.assertEqual((self.directory / (name + ".tsv")).read_text().split()[-1], count)

    def test_successful_output(self):
        result = self.scan()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        rows = (self.directory / "occurrences.gff3").read_text().splitlines()
        self.assertEqual(rows[0], "##gff-version 3")
        self.assertEqual(len(rows[1:]), 7)
        self.assertFalse((self.directory / "occurrences.txt").exists())
        self.assertIn("Wrote 7 matches", result.stdout)

    def test_count_groups_and_strands(self):
        (self.directory / "extra.fa").write_text(">extra\nACACGTNAC\n")
        (self.directory / "other.fa").write_text(">other\nGTGTAC\n")
        (self.directory / "groups.mf").write_text("a small.fa\na extra.fa\nb other.fa\n")
        with (self.directory / "motifs.jaspar").open("a") as motifs:
            motifs.write(">absent\nA [ 100 100 100 ]\nC [ 0 0 0 ]\nG [ 0 0 0 ]\nT [ 0 0 0 ]\n")
        for mode in [(), ("-s",)]:
            result = self.run_blamm("scan", *mode, "-t", "3", "-rc", "-rt", "1",
                                    "--count", "motifs.jaspar", "groups.mf")
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("Counted 11 matches", result.stdout)
            rows = (self.directory / "counts.tsv").read_text().splitlines()
            self.assertEqual(rows[0], "group\tmotif\tforward\treverse\ttotal")
            self.assertCountEqual(rows[1:], [
                "a\tmotif\t5\t3\t8", "a\tabsent\t0\t0\t0",
                "b\tmotif\t1\t2\t3", "b\tabsent\t0\t0\t0",
            ])
            self.assertFalse((self.directory / "occurrences.gff3").exists())

    def test_count_stdout_and_compression(self):
        result = self.scan(name="large", mode=("--count",), output="-")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, "group\tmotif\tforward\treverse\ttotal\ngroup\tmotif\t1199\t0\t1199\n")
        for options, output in [(("--count", "-z"), None), (("--count",), "custom.tsv.gz")]:
            compressed = self.scan(name="large", mode=options, output=output)
            self.assertEqual(compressed.returncode, 0, compressed.stderr)
            data = (self.directory / (output or "counts.tsv.gz")).read_bytes()
            self.assertEqual(gzip.decompress(data).decode(), result.stdout)

    def test_count_rejects_conflicting_options_before_writing(self):
        path = self.directory / "counts.tsv"
        path.write_text("existing output\n")
        for options in [("--count", "--pvalues"), ("-f", "bed", "--count"), ("--count", "-f", "gff3")]:
            self.assert_output_failure(self.scan(mode=options), "--count")
            self.assertEqual(path.read_text(), "existing output\n")
        self.assert_output_failure(self.scan(mode=("--count",), output="small.fa"), "overwrite")

    def test_pvalues_require_gff3(self):
        for filename, mode in [("hits.bed", ("--pvalues",)), ("hits.bed.gz", ("--pvalues",)),
                               ("hits.gz", ("--pvalues", "-f", "bed"))]:
            path = self.directory / filename
            path.write_text("existing output\n")
            result = self.scan(mode=mode, output=path.name)
            self.assert_output_failure(result, "require GFF3")
            self.assertEqual(path.read_text(), "existing output\n")

    def test_stdout_and_gzip_match_plain_files(self):
        for fmt, flags in [("gff3", ("--pvalues",)), ("bed", ("-s",))]:
            with self.subTest(fmt=fmt):
                name = "hits." + fmt
                result = self.scan(name="large", mode=flags, output=name)
                self.assertEqual(result.returncode, 0, result.stderr)
                expected = (self.directory / name).read_bytes().splitlines()
                self.assertEqual(len(expected), 1199 + (fmt == "gff3"))
                for compressed in [False, True]:
                    args = ["scan", "-t", "3", "-at", "-100", *flags, "-o", "-"]
                    if fmt == "bed":
                        args += ["-f", "bed"]
                    if compressed:
                        args += ["-z"]
                    pipe = subprocess.run([str(BINARY), *args, "motifs.jaspar", "large.mf"],
                                          cwd=self.directory, capture_output=True, timeout=30)
                    self.assertEqual(pipe.returncode, 0, pipe.stderr)
                    self.assertIn(b"Wrote 1199 matches to stdout", pipe.stderr)
                    data = gzip.decompress(pipe.stdout) if compressed else pipe.stdout
                    if fmt == "gff3":
                        self.assertTrue(data.startswith(b"##gff-version 3\n"))
                    self.assertEqual(sorted(data.splitlines()), sorted(expected))
                self.assertFalse((self.directory / "-").exists())
                result = self.scan(name="large", mode=flags, output=name + ".gz")
                self.assertEqual(result.returncode, 0, result.stderr)
                data = gzip.decompress((self.directory / (name + ".gz")).read_bytes())
                self.assertEqual(sorted(data.splitlines()), sorted(expected))

    def test_gzip_empty_output_and_format_override(self):
        for fmt, options, name, expected in [
                ("bed", ("--gzip",), "occurrences.bed.gz", b""),
                ("gff3", ("-z",), "occurrences.gff3.gz", b"##gff-version 3\n"),
                ("gff3", ("-o", "override.BED.GZ"), "override.BED.GZ", b"##gff-version 3\n")]:
            result = self.run_blamm("scan", "-at", "100", "-f", fmt, *options,
                                    "motifs.jaspar", "small.mf")
            self.assertEqual(result.returncode, 0, result.stderr)
            data = (self.directory / name).read_bytes()
            self.assertTrue(data.startswith(b"\x1f\x8b"))
            self.assertEqual(gzip.decompress(data), expected)

    def test_gzip_write_failure(self):
        self.assert_output_failure(self.scan(name="large", output="hits.gff3.gz", limit=128),
                                   "hits.gff3.gz")

    def test_pipe_error_keeps_stdout_empty(self):
        result = self.scan(mode=("--invalid",), output="-")
        self.assert_output_failure(result, "--invalid")
        self.assertEqual(result.stdout, "")

    def test_bed_and_gff3_coordinates_and_scores(self):
        # On ACGTACGT the AC motif has a perfect forward match at the
        # first two bases and a perfect reverse match at the last two.
        for mode in [("-rc",), ("-s", "-rc")]:
            with self.subTest(mode=mode):
                for suffix in ("bed", "gff3"):
                    result = self.scan(mode=mode, output="hits." + suffix)
                    self.assertEqual(result.returncode, 0, result.stderr)
                bed = (self.directory / "hits.bed").read_text().splitlines()
                gff = (self.directory / "hits.gff3").read_text().splitlines()
                self.assertEqual(gff.pop(0), "##gff-version 3")
                self.assertEqual((len(bed), len(gff)), (14, 14))
                best = 2 * math.log2(100.25 / 101 / 0.25)
                worst = 2 * math.log2(0.25 / 101 / 0.25)
                expected = {(i, i + 2, strand): best if i % 4 == offset else worst
                            for i in range(7) for strand, offset in [("+", 0), ("-", 2)]}
                scaled = {}
                for line in bed:
                    seq, start, end, name, score, strand = line.split("\t")
                    self.assertEqual((seq, name), ("seq", "motif"))
                    scaled[int(start), int(end), strand] = int(score)
                self.assertEqual(scaled.keys(), expected.keys())
                self.assertEqual(scaled[0, 2, "+"], 1000)
                self.assertEqual(scaled[6, 8, "-"], 1000)
                self.assertEqual(scaled[1, 3, "+"], 0)
                self.assertTrue(all(0 <= score <= 1000 for score in scaled.values()))
                observed = {}
                for line in gff:
                    seq, source, kind, start, end, score, strand, phase, attr = line.split("\t")
                    self.assertEqual((seq, source, kind, phase, attr),
                                     ("seq", "blamm", "nucleotide_motif", ".", "Name=motif"))
                    observed[int(start) - 1, int(end), strand] = float(score)
                self.assertEqual(observed.keys(), expected.keys())
                for key, score in observed.items():
                    self.assertAlmostEqual(score, expected[key], delta=0.0001)

    def test_output_format_override_and_empty_files(self):
        for fmt, expected in [("gff3", "##gff-version 3\n"), ("bed", "")]:
            result = self.run_blamm("scan", "-at", "100", "-f", fmt, "motifs.jaspar", "small.mf")
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual((self.directory / ("occurrences." + fmt)).read_text(), expected)
        result = self.scan(mode=("--format", "gff3"), output="override.bed")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue((self.directory / "override.bed").read_text().startswith("##gff-version 3\n"))
        result = self.scan(output="hits.txt")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue((self.directory / "hits.txt").read_text().startswith("##gff-version 3\n"))
        result = self.scan(mode=("-f", "blamm"))
        self.assert_output_failure(result, "Unknown output format")

    def test_identifiers_and_single_base_match(self):
        (self.directory / "small.fa").write_text(">chr/1%2\nACGT\n")
        (self.directory / "motifs.jaspar").write_text(
            ">m;=,%&\nA [ 1 ]\nC [ 1 ]\nG [ 1 ]\nT [ 1 ]\n"
        )
        self.assertEqual(self.run_blamm("dict", "small.mf").returncode, 0)
        result = self.scan(output="hits.gff")
        self.assertEqual(result.returncode, 0, result.stderr)
        lines = (self.directory / "hits.gff").read_text().splitlines()
        self.assertIn("chr%2F1%252\tblamm\tnucleotide_motif\t1\t1\t0\t+\t.\tName=m%3B%3D%2C%25%26", lines)
        path = self.directory / "hits.bed"
        path.write_text("existing output\n")
        self.assert_output_failure(self.scan(output=path.name), "Invalid BED chromosome")
        self.assertEqual(path.read_text(), "existing output\n")
        result = self.scan(name="large", output=path.name)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("seq\t0\t1\tm;=,%&\t0\t+", path.read_text().splitlines())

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
