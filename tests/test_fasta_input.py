"""Direct FASTA, gzip and in-memory preprocessing for scan, hist and dict."""

import gzip
import os
import pathlib
import subprocess
import sys
import tempfile
import unittest


BINARY = pathlib.Path(sys.argv.pop(1)).resolve()
FASTA = b">first description\r\nAAC\r\nGTacgtaNNacgt\r\n>second\r\nACGTaaaacgAC"


class FastaInputTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = pathlib.Path(temp.name)
        (self.root / "settings.cfg").write_text("MATRIX_S_W 7\nMATRIX_S_H_CPU 3\n")
        (self.root / "motifs.jaspar").write_text(
            ">one\nA [ 4 1 ]\nC [ 3 2 ]\nG [ 2 3 ]\nT [ 1 4 ]\n"
            ">two\nA [ 100 0 0 ]\nC [ 0 100 0 ]\nG [ 0 0 100 ]\nT [ 0 0 0 ]\n"
        )
        (self.root / "genome.fa").write_bytes(FASTA)
        (self.root / "seq.mf").write_text("genome genome.fa\n")
        (self.root / "saved").mkdir()

    def blamm(self, *args, success=True):
        result = subprocess.run([str(BINARY), *args], cwd=self.root, capture_output=True,
                                text=True, timeout=30)
        self.assertEqual(result.returncode, 0 if success else 1, result.stdout + result.stderr)
        return result

    def scan(self, source, *args):
        result = self.blamm("scan", "-t", "2", "-rc", "-o", "-", "--pvalues",
                            *args, "motifs.jaspar", source)
        rows = result.stdout.splitlines()
        self.assertEqual(rows.pop(0), "##gff-version 3")
        return sorted(rows), (self.root / "PWMthresholds.txt").read_text()

    def test_single_command_matches_preprocessed_manifest(self):
        self.blamm("dict", "seq.mf")
        self.blamm("hist", "-H", "saved", "motifs.jaspar", "seq.mf")
        for flags in [("-pt", "0.3"), ("-rt", "0"), ("-s", "-at", "0")]:
            expected = self.scan("seq.mf", "-H", "saved", *flags)
            self.assertTrue(expected[0])
            for suffix in [".fa", ".fasta", ".fa.gz", ".FASTA.GZ", ".fna.gz"]:
                source = "genome" + suffix
                data = gzip.compress(FASTA) if suffix.lower().endswith(".gz") else FASTA
                (self.root / source).write_bytes(data)
                with self.subTest(source=source, flags=flags):
                    self.assertEqual(self.scan(source, *flags), expected)
                    self.assertFalse((self.root / (source + ".dict")).exists())
        self.assertFalse(list(self.root.glob("hist_*")))

    def test_saved_dictionary_and_partial_histograms(self):
        source = "genome v1.fa.gz"
        (self.root / source).write_bytes(gzip.compress(FASTA))
        self.blamm("hist", "-e", "-b", "3", "-t", "2", "-H", "saved", "motifs.jaspar", source)
        self.assertFalse((self.root / (source + ".dict")).exists())
        theoretical = self.scan(source, "-pt", "0.3")
        empirical = self.scan(source, "-pt", "0.3", "-H", "saved")
        self.assertNotEqual(empirical[1], theoretical[1])
        self.blamm("dict", source)
        self.assertIn("SPECIES\tgenome_v1\n", (self.root / (source + ".dict")).read_text())
        self.assertEqual(self.scan(source, "-pt", "0.3", "-H", "saved"), empirical)
        path = self.root / "saved/hist_genome_v1_two.dat"
        path.unlink()
        (self.root / "saved/hist-rc_genome_v1_two.dat").unlink()
        mixed = self.scan(source, "-pt", "0.3", "-H", "saved")
        expected = [line for name, result in [("one", empirical), ("two", theoretical)]
                    for line in result[1].splitlines() if line.split("\t")[1] == name]
        self.assertEqual(sorted(mixed[1].splitlines()), sorted(expected))
        self.assertFalse(path.exists())
        path.write_text("invalid histogram\n")
        result = self.blamm("scan", "-pt", "0.3", "-H", "saved", "motifs.jaspar", source, success=False)
        self.assertIn("hist_genome_v1_two.dat", result.stderr)

    def test_require_precomputed_and_refresh_after_input_changes(self):
        source = "genome.fa"
        args = ("scan", "--require-precomputed", "-pt", "0.3", "motifs.jaspar", source)
        self.assertIn(source + ".dict", self.blamm(*args, success=False).stderr)
        self.blamm("dict", source)
        self.assertIn("Missing histogram", self.blamm(*args, success=False).stderr)
        self.blamm("hist", "motifs.jaspar", source)
        self.blamm(*args)
        path = self.root / source
        path.write_bytes(b">new\nACGT\n")
        os.utime(self.root / (source + ".dict"), (1, 1))
        self.assertIn("outdated dictionary", self.blamm(*args, success=False).stderr)
        rows, _ = self.scan(source, "-rt", "0")
        self.assertTrue(rows)
        self.assertTrue(all(row.startswith("new\t") for row in rows))

    def test_ignore_saved_histograms(self):
        flags = ("-pt", "0.3")
        expected = self.scan("genome.fa", *flags)
        self.blamm("hist", "-e", "-b", "3", "-t", "2", "motifs.jaspar", "genome.fa")
        self.assertNotEqual(self.scan("genome.fa", *flags)[1], expected[1])
        self.assertEqual(self.scan("genome.fa", *flags, "--no-histograms"), expected)
        (self.root / "hist_genome_one.dat").write_text("invalid histogram\n")
        self.assertEqual(self.scan("genome.fa", *flags, "--no-histograms"), expected)
        for conflict in [("-H", "saved"), ("--require-precomputed",)]:
            result = self.blamm("scan", *flags, "--no-histograms", *conflict,
                                "motifs.jaspar", "genome.fa", success=False)
            self.assertIn("--no-histograms", result.stderr)

    def test_config_selection_and_quiet(self):
        inputs = ("motifs.jaspar", "genome.fa")
        (self.root / "settings.cfg").write_text("MATRIX_S_W 0\n")
        config = self.root / "job settings.cfg"
        config.write_text("PSEUDOCOUNT 1\nMATRIX_S_H_CPU 8\n")
        result = self.blamm("dict", "-q", "genome.fa")
        self.assertEqual((result.stdout, result.stderr), ("", ""))
        for command in ("hist", "scan"):
            result = self.blamm(command, "--quiet", "--config", config.name, *inputs)
            self.assertEqual((result.stdout, result.stderr), ("", ""))
            self.blamm(command, "--config", "missing.cfg", *inputs, success=False)
            self.blamm(command, "--no-config", "--config", config.name, *inputs, success=False)
            self.blamm(command, "--config", *inputs, success=False)
        result = self.blamm("scan", "--config", config.name, "-pt", "0.3",
                            "--require-precomputed", *inputs)
        self.assertIn("MATRIX_S_H_CPU = 8;", result.stdout)
        for command in ("hist", "scan"):
            self.blamm(command, "--no-config", *inputs)
        result = self.blamm("scan", "--no-config", "--require-precomputed", "-pt", "0.3", *inputs)
        self.assertIn("MATRIX_S_H_CPU = 128;", result.stdout)
        config.write_text("UNKNOWN_SETTING 1\n")
        result = self.blamm("scan", "--config", config.name, "-q", *inputs)
        self.assertIn("WARNING", result.stderr)
        config.write_text("MATRIX_S_W 0\n")
        result = self.blamm("scan", "--config", config.name, "-q", *inputs, success=False)
        self.assertIn(config.name, result.stderr)

    def test_config_and_threshold_paths_protected(self):
        inputs = ("motifs.jaspar", "genome.fa")
        config = self.root / "custom.cfg"
        config.write_text("MATRIX_S_W 8\n")
        os.link(config, self.root / "hist_genome_one.dat")
        self.blamm("hist", "--config", config.name, *inputs, success=False)
        self.assertFalse((self.root / "hist_genome_one.gnu").exists())
        for flags in [("-o", config.name), ("--thresholds-output", config.name),
                      ("--thresholds-output", "genome.fa"), ("--thresholds-output", "motifs.jaspar"),
                      ("--thresholds-output", "results.tsv", "-o", "./results.tsv")]:
            self.blamm("scan", "--config", config.name, *flags, *inputs, success=False)
        self.assertEqual(config.read_text(), "MATRIX_S_W 8\n")
        self.assertEqual((self.root / "genome.fa").read_bytes(), FASTA)
        self.assertFalse((self.root / "occurrences.gff3").exists())

    def test_mixed_manifest_and_multiple_gzip_members(self):
        data = b">third\nACGT"
        (self.root / "third.fa.gz").write_bytes(gzip.compress(data[:-2]) + gzip.compress(data[-2:]))
        (self.root / "seq.mf").write_text("genome genome.fa\ngenome third.fa.gz\n")
        direct = self.scan("seq.mf", "-pt", "0.3")
        self.assertFalse((self.root / "seq.mf.dict").exists())
        (self.root / "genome.fasta").write_bytes(FASTA + b"\n" + data)
        self.assertEqual(direct, self.scan("genome.fasta", "-pt", "0.3"))
        self.blamm("dict", "seq.mf")
        self.blamm("hist", "motifs.jaspar", "seq.mf")
        self.assertEqual(direct, self.scan("seq.mf", "-pt", "0.3"))

    def test_long_lines_and_cross_buffer_matches(self):
        data = b">chr1 " + b"A" * 70000 + b"\n" + b"T" * 65534 + b"ACG"
        (self.root / "long.fa.gz").write_bytes(gzip.compress(data))
        (self.root / "settings.cfg").write_text("MATRIX_S_W 100\nMATRIX_S_H_CPU 10\n")
        rows, _ = self.scan("long.fa.gz", "-rt", "1")
        self.assertTrue(any("\t65535\t65537\t" in row and "Name=two;" in row for row in rows))

    def test_bad_fasta_and_truncated_stream(self):
        source = "broken.fa.gz"
        path = self.root / source
        for data in [gzip.compress(b"ACGT"), gzip.compress(b">\nACGT"), gzip.compress(FASTA)[:-5]]:
            path.write_bytes(data)
            result = self.blamm("scan", "motifs.jaspar", source, success=False)
            self.assertIn(source, result.stderr)
        path.write_bytes(gzip.compress(FASTA))
        self.blamm("dict", source)
        path.write_bytes(gzip.compress(FASTA)[:-5])
        os.utime(path, (1, 1))
        # Even a newer dictionary must not hide a changed, truncated input.
        os.utime(self.root / (source + ".dict"), None)
        for mode in [(), ("-s",)]:
            result = self.blamm("scan", *mode, "-t", "2", "motifs.jaspar", source, success=False)
            self.assertIn(source, result.stderr)
            self.assertNotIn("Wrote ", result.stdout)


    def test_empty_motif_collection(self):
        for content in ("", "  \n"):
            (self.root / "empty.jaspar").write_text(content)
            for module in ("scan", "hist"):
                result = self.blamm(module, "empty.jaspar", "genome.fa", success=False)
                self.assertIn("No motifs", result.stderr)

    def test_incomplete_jaspar_matrix(self):
        rows = ">m\nA [ 4 1 ]\nC [ 2 4 ]\nG [ 7 3 ]\n"
        for last in ("", "T [ ]", "T [ 1 ]", "T [ 0 1 2 ]", "T [ 1 2", "T [ x 2 ]"):
            (self.root / "bad.jaspar").write_text(rows + last)
            for module in ("scan", "hist"):
                result = self.blamm(module, "bad.jaspar", "genome.fa", success=False)
                self.assertIn("Invalid JASPAR row", result.stderr)

    def test_invalid_thread_counts(self):
        for count in ("0", "-1", "2x", "999999999999999999999"):
            for args in [("hist", "-e"), ("scan",)]:
                result = self.blamm(*args, "-t", count, "motifs.jaspar", "genome.fa", success=False)
                self.assertIn("Number of threads", result.stderr)
        self.assertFalse(list(self.root.glob("hist_*")))

    def test_embedded_nul_is_rejected(self):
        for data in (b">x\nA\0TTT\nC\n", b">x " + b"a" * 70000 + b"\0\nAC\n"):
            for name in ("nul.fa", "nul.fa.gz"):
                (self.root / name).write_bytes(gzip.compress(data) if name.endswith(".gz") else data)
                result = self.blamm("scan", "motifs.jaspar", name, success=False)
                self.assertIn("NUL", result.stderr)
                self.assertIn(name, result.stderr)

    def test_manifest_and_all_its_sources_must_match_dictionary(self):
        manifest = self.root / "seq.mf"
        other = self.root / "other.fa"
        other.write_text(">other\nAAAA\n")
        self.blamm("dict", "seq.mf")
        manifest.write_text("genome other.fa\n")
        strict = ("scan", "--require-precomputed", "-rt", "0", "motifs.jaspar", "seq.mf")
        self.assertIn("outdated dictionary", self.blamm(*strict, success=False).stderr)
        before = self.scan("seq.mf", "-rt", "0")
        self.assertTrue(before[0])
        self.assertTrue(all(row.startswith("other\t") for row in before[0]))

        self.blamm("dict", "seq.mf")
        other.write_text(">other\nCCCC\n")
        os.utime(other, (other.stat().st_mtime + 10,) * 2)
        self.assertIn("outdated dictionary", self.blamm(*strict, success=False).stderr)
        after = self.scan("seq.mf", "-rt", "0")
        self.assertNotEqual(before[1], after[1])
        self.assertEqual(after[0], self.scan("other.fa", "-rt", "0")[0])

    def test_scan_outputs_cannot_overwrite_inputs_or_each_other(self):
        (self.root / "alias").symlink_to("genome.fa")
        os.link(self.root / "genome.fa", self.root / "hardlink")
        thresholds = self.root / "PWMthresholds.txt"
        self.blamm("dict", "seq.mf")
        self.blamm("hist", "motifs.jaspar", "seq.mf")
        for output in ("genome.fa", "alias", "hardlink", "motifs.jaspar", "seq.mf",
                       "settings.cfg", "seq.mf.dict", "hist_genome_one.dat", "./PWMthresholds.txt"):
            source = "genome.fa" if output == "genome.fa" else "seq.mf"
            thresholds.write_text("prior thresholds")
            before = (self.root / output).read_bytes()
            self.blamm("scan", "-pt", "0.1", "-o", output, "motifs.jaspar", source, success=False)
            self.assertEqual((self.root / output).read_bytes(), before)
            self.assertEqual(thresholds.read_text(), "prior thresholds")
        thresholds.unlink()
        thresholds.symlink_to("genome.fa")
        self.blamm("scan", "motifs.jaspar", "genome.fa", success=False)
        self.assertEqual((self.root / "genome.fa").read_bytes(), FASTA)

    def test_strict_failure_in_second_group_preserves_both_outputs(self):
        (self.root / "seq.mf").write_text("first genome.fa\nsecond genome.fa\n")
        self.blamm("dict", "seq.mf")
        self.blamm("hist", "motifs.jaspar", "seq.mf")
        (self.root / "hist_second_two.dat").unlink()
        outputs = [self.root / name for name in ("occurrences.gff3", "PWMthresholds.txt")]
        for path in outputs:
            path.write_text("previous results")
        for options in [(), ("-o", "-")]:
            result = self.blamm("scan", "--require-precomputed", "-pt", "0.3", *options,
                                "motifs.jaspar", "seq.mf", success=False)
            self.assertIn("hist_second_two.dat", result.stderr)
            if options:
                self.assertEqual(result.stdout, "")
            for path in outputs:
                self.assertEqual(path.read_text(), "previous results")

    def test_histograms_validate_background_motif_and_pseudocount(self):
        (self.root / "other").mkdir()
        (self.root / "other/genome.fa").write_text(">other\nGGGGGGGGGGGGGGGGGGT\n")
        self.blamm("dict", "genome.fa")
        strict = ("scan", "-pt", "0.1", "--require-precomputed", "motifs.jaspar", "genome.fa")

        def check_stale():
            error = self.blamm(*strict, success=False)
            self.assertIn("Incompatible histogram", error.stderr)
            # An empty directory forces a fresh theoretical calculation.
            self.assertEqual(self.scan("genome.fa", "-pt", "0.1"),
                             self.scan("genome.fa", "-pt", "0.1", "-H", "saved"))

        self.blamm("hist", "motifs.jaspar", "other/genome.fa")
        check_stale()
        self.blamm("hist", "motifs.jaspar", "genome.fa")
        self.blamm(*strict)
        path = self.root / "motifs.jaspar"
        path.write_text(path.read_text().replace("4 1", "3 2"))
        check_stale()
        self.blamm("hist", "motifs.jaspar", "genome.fa")
        with (self.root / "settings.cfg").open("a") as settings:
            settings.write("PSEUDOCOUNT 1\n")
        check_stale()
        self.blamm("hist", "motifs.jaspar", "genome.fa")
        legacy = self.root / "hist_genome_one.dat"
        legacy.write_text(legacy.read_text().split("#")[0])
        check_stale()

    def test_empirical_histogram_requires_same_sample_even_with_equal_counts(self):
        (self.root / "other").mkdir()
        (self.root / "other/genome.fa").write_text(">seq\nAAAACCCCGGGGTTTT\n")
        (self.root / "genome.fa").write_text(">seq\nACGTACGTACGTACGT\n")
        self.blamm("dict", "genome.fa")
        self.blamm("hist", "-e", "-t", "2", "motifs.jaspar", "other/genome.fa")
        args = ("scan", "--require-precomputed", "-pt", "0.1", "motifs.jaspar", "genome.fa")
        self.assertIn("Incompatible histogram", self.blamm(*args, success=False).stderr)
        self.blamm("hist", "-e", "-t", "2", "motifs.jaspar", "genome.fa")
        self.blamm(*args)

    def test_jaspar_permutations_have_independent_histograms(self):
        path = self.root / "motifs.jaspar"
        original = path.read_text().split(">two")[0]
        permuted = ">one__12\nA [ 1 4 ]\nC [ 2 3 ]\nG [ 3 2 ]\nT [ 4 1 ]\n"
        self.blamm("dict", "genome.fa")
        for text, options in [(permuted, ("-e",)), (original + permuted, ())]:
            path.write_text(text)
            self.blamm("hist", "-t", "2", *options, "motifs.jaspar", "genome.fa")
            self.assertTrue((self.root / "hist_genome_one__12.dat").exists())
            rows, _ = self.scan("genome.fa", "--require-precomputed", "-pt", "0.5")
            self.assertTrue(any("Name=one__12;" in row for row in rows))

    def test_preprocessing_protects_inputs_and_other_outputs(self):
        for dest, source, args in [
            ("seq.mf.dict", "genome.fa", ["dict", "seq.mf"]),
            ("hist_genome_one.dat", "motifs.jaspar", ["hist", "motifs.jaspar", "seq.mf"]),
            ("hist-rc_genome_two.gnu", "genome.fa", ["hist", "motifs.jaspar", "seq.mf"]),
        ]:
            path = self.root / dest
            original = (self.root / source).read_bytes()
            for link in (os.symlink, os.link):
                link(self.root / source, path)
                self.blamm(*args, success=False)
                self.assertEqual((self.root / source).read_bytes(), original)
                path.unlink()
        data = self.root / "hist_genome_one.dat"
        self.assertFalse(data.exists())
        data.write_text("untouched")
        os.link(data, self.root / "hist-rc_genome_two.gnu")
        self.blamm("hist", "motifs.jaspar", "seq.mf", success=False)
        self.assertEqual(data.read_text(), "untouched")

    @unittest.skipUnless(pathlib.Path("/dev/full").exists(), "requires /dev/full")
    def test_failed_dictionary_write(self):
        (self.root / "genome.fa.dict").symlink_to("/dev/full")
        result = self.blamm("dict", "genome.fa", success=False)
        self.assertIn("genome.fa.dict", result.stderr)

    @unittest.skipUnless(pathlib.Path("/dev/full").exists(), "requires /dev/full")
    def test_failed_plot_script_write(self):
        (self.root / "hist_genome_one.gnu").symlink_to("/dev/full")
        result = self.blamm("hist", "motifs.jaspar", "genome.fa", success=False)
        self.assertIn("hist_genome_one.gnu", result.stderr)

    def test_dictionary_tracks_resolved_manifest_files(self):
        other = self.root / "other"
        other.mkdir()
        (other / "genome.fa").write_bytes(FASTA.replace(b"A", b"G"))
        self.blamm("dict", "seq.mf")
        args = [BINARY, "scan", "-t", "1", "-rt", "0", "../motifs.jaspar", "../seq.mf"]
        strict = subprocess.run(args[:2] + ["--require-precomputed"] + args[2:],
                                cwd=other, capture_output=True, timeout=30)
        self.assertEqual(strict.returncode, 1)
        subprocess.run(args, cwd=other, capture_output=True, check=True, timeout=30)
        path = self.root / "seq.mf.dict"
        legacy = [line for line in path.read_text().splitlines() if not line.startswith("SOURCE_STAMP")]
        path.write_text("\n".join(legacy) + "\n")
        self.blamm("scan", "--require-precomputed", "motifs.jaspar", "seq.mf", success=False)
        path.unlink()
        expected = (other / "occurrences.gff3").read_bytes()
        subprocess.run(args, cwd=other, capture_output=True, check=True, timeout=30)
        self.assertEqual((other / "occurrences.gff3").read_bytes(), expected)

    def test_dictionary_rejects_impossible_counts(self):
        (self.root / "genome.fa").write_text(">s\nACGTACGT\n")
        self.blamm("dict", "genome.fa")
        path = self.root / "genome.fa.dict"
        original = path.read_text()
        for counts in ("6\t1\t1\t0", "-1\t3\t3\t3", "1\t1\t1\t1", "18446744073709551615\t9\t0\t0"):
            path.write_text(original.replace("2\t2\t2\t2", counts))
            self.blamm("scan", "--require-precomputed", "motifs.jaspar", "genome.fa", success=False)

    def test_invalid_threshold_tokens(self):
        for option in ("-pt", "-rt", "-at"):
            for value in ("abc", "", "1junk", "0.1x", "nan", "-inf", "1e90", "1e-500" if option == "-pt" else "1e-60"):
                with self.subTest(option=option, value=value):
                    self.blamm("scan", option, value, "motifs.jaspar", "genome.fa", success=False)
        self.assertFalse((self.root / "PWMthresholds.txt").exists())

    def test_invalid_histogram_sizes(self):
        for option in ("-b", "-l"):
            for value in ("-1", "0", "junk", "1.5", "", "18446744073709551616"):
                self.blamm("hist", "-e", "-t", "1", option, value, "motifs.jaspar",
                           "genome.fa", success=False)
        self.blamm("hist", "-b", "2147483647", "motifs.jaspar", "genome.fa", success=False)
        self.assertFalse(list(self.root.glob("hist_*")))

    def test_empty_histogram_directory(self):
        for command in ("hist", "scan"):
            self.blamm(command, "-H", "", "motifs.jaspar", "genome.fa", success=False)

    def test_matrix_dimensions(self):
        for key in ("MATRIX_S_W", "MATRIX_S_H_CPU", "MATRIX_S_H_GPU"):
            values = ["0", "-1", "3x", "1 2", "", "92233720368547758080"]
            if key == "MATRIX_S_W":
                values.append("2147483647")
            for value in values:
                (self.root / "settings.cfg").write_text(f"{key} {value}\n")
                for command in [("scan",), ("hist", "-e")]:
                    self.blamm(*command, "-t", "1", "motifs.jaspar", "genome.fa", success=False)
        self.assertFalse((self.root / "PWMthresholds.txt").exists())

    def test_settings_file_precedence(self):
        settings = self.root / "settings.cfg"
        settings.rename(self.root / "settings.cnf")
        flags = ("scan", "-t", "1", "motifs.jaspar", "genome.fa")
        self.assertIn("MATRIX_S_H_CPU = 3;", self.blamm(*flags).stdout)
        settings.write_text("MATRIX_S_H_GPU 32\n")
        result = self.blamm(*flags)
        self.assertIn("MATRIX_S_H_CPU = 128;", result.stdout)
        self.assertIn("MATRIX_S_H_GPU = 32;", result.stdout)
        settings.write_text("MATRIX_S_H_GPU 0\n")
        self.assertIn("settings.cfg", self.blamm(*flags, success=False).stderr)

    def test_invalid_tile_area(self):
        for value in ("0", "-1", "", "2x"):
            (self.root / "settings.cfg").write_text(f"MATRIX_P_TILE_MIN_ZERO_AREA {value}\n")
            self.blamm("scan", "-t", "1", "motifs.jaspar", "genome.fa", success=False)

    def test_invalid_pseudocount(self):
        for value in ("-1", "", "2x", "nan", "inf", "1e90"):
            (self.root / "settings.cfg").write_text(f"PSEUDOCOUNT {value}\n")
            self.blamm("scan", "-t", "1", "motifs.jaspar", "genome.fa", success=False)

    def test_invalid_flushoutput(self):
        for value in ("-1", "", "2x", "2.0", "1e90"):
            (self.root / "settings.cfg").write_text(f"FLUSHOUTPUT {value}\n")
            self.blamm("scan", "-t", "1", "motifs.jaspar", "genome.fa", success=False)

    def test_histogram_rejects_impossible_bin_counts(self):
        path = self.root / "hist_genome_one.dat"
        for value in ("-1", "0", "1", "16777216", "18446744073709551615"):
            path.write_text(f"{value} 0 1\n0.5 10\n")
            result = self.blamm("scan", "-pt", "0.3", "motifs.jaspar", "genome.fa", success=False)
            self.assertIn("Invalid histogram header", result.stderr)

    def test_histogram_rejects_negative_and_overflowing_counts(self):
        self.blamm("hist", "motifs.jaspar", "genome.fa")
        path = self.root / "hist_genome_one.dat"
        rows = path.read_text().splitlines()
        for value in ("-1", "1.5", "18446744073709551615"):
            rows[1] = rows[1].split()[0] + " " + value
            path.write_text("\n".join(rows) + "\n")
            result = self.blamm("scan", "-pt", "0.3", "motifs.jaspar", "genome.fa", success=False)
            self.assertIn("Invalid histogram data", result.stderr)

    def test_histogram_grid_matches_model(self):
        self.blamm("dict", "genome.fa")
        self.blamm("hist", "motifs.jaspar", "genome.fa")
        path = self.root / "hist_genome_one.dat"
        original = path.read_text().splitlines()
        for index, value in [(0, "250 999 1000"), (1, "1234 " + original[1].split()[1])]:
            rows = original.copy()
            rows[index] = value
            path.write_text("\n".join(rows) + "\n")
            result = self.blamm("scan", "--require-precomputed", "-pt", "0.3",
                                "motifs.jaspar", "genome.fa", success=False)
            self.assertIn("Invalid histogram score grid", result.stderr)

    def test_duplicate_jaspar_identifier(self):
        path = self.root / "motifs.jaspar"
        path.write_text(path.read_text().replace(">two", ">one description"))
        for command in ("scan", "hist"):
            result = self.blamm(command, "motifs.jaspar", "genome.fa", success=False)
            self.assertIn("Duplicate motif identifier one", result.stderr)
        self.assertFalse(list(self.root.glob("hist_*")))

    def test_cluster_buster_requires_complete_matrices(self):
        path = self.root / "motifs.cb"
        for text in (">m\n", ">m\n>n\n1 2 3 4", "> \n1 2 3 4", ">m\n1 2 3",
                     ">m\n1 2 3 4 5", ">m\njunk", ">m\n-1 0 0 0"):
            path.write_text(text)
            self.blamm("scan", "motifs.cb", "genome.fa", success=False)
        path.write_bytes(b">one\r\n4 3 2 1\r\n")
        self.blamm("hist", "motifs.cb", "genome.fa")
        self.assertTrue((self.root / "hist_genome_one.dat").exists())

    def test_manifest_rejects_unexpected_extra_paths(self):
        path = self.root / "seq.mf"
        path.write_text("group genome.fa missing.fa\n")
        self.blamm("dict", "seq.mf", success=False)
        path.write_text("group genome.fa # comment\n")
        self.blamm("dict", "seq.mf")

    def test_histogram_rejects_changed_positive_counts(self):
        self.blamm("dict", "genome.fa")
        self.blamm("hist", "motifs.jaspar", "genome.fa")
        path = self.root / "hist_genome_one.dat"
        rows = path.read_text().splitlines()
        rows[1] = rows[1].split()[0] + " 42"
        path.write_text("\n".join(rows) + "\n")
        result = self.blamm("scan", "--require-precomputed", "-pt", "0.3",
                            "motifs.jaspar", "genome.fa", success=False)
        self.assertIn("Incompatible histogram", result.stderr)


if __name__ == "__main__":
    unittest.main()
