"""Check MEME DNA motif loading and scoring against independent expectations."""

import gzip
import math
import pathlib
import subprocess
import sys
import tempfile
import unittest

BINARY = pathlib.Path(sys.argv.pop(1)).resolve()

HEADER = """MEME version 5.5.0

ALPHABET= ACGT
strands: + -
Background letter frequencies (from sample):
A 0.4 C 0.3
G 0.2 T 0.1
"""

MOTIFS = """
MOTIF long alternate_name
letter-probability matrix: alength= 4 w=3 nsites= 100 E= 1e-120
0.9  0.05 0.03 0.02
0    0.90 5e-2 0.05
0    0    1    0
URL https://example.org/long

MOTIF short
letter-probability matrix:
0.7 0.2 0.1 0
"""

JASPAR = """>long alternate_name
A [ 90 0 0 ]
C [ 5 90 0 ]
G [ 3 5 100 ]
T [ 2 5 0 ]
>short
A [ 14 ]
C [ 4 ]
G [ 2 ]
T [ 0 ]
"""


class MemeTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = pathlib.Path(temp.name)
        (self.root / "settings.cfg").write_text("MATRIX_S_W 7\nMATRIX_S_H_CPU 8\n")
        (self.root / "seq.fa.gz").write_bytes(gzip.compress(b">chr1\nACGTACGTaaaacgNNtttcgc\n"))
        (self.root / "test.jaspar").write_text(JASPAR)
        (self.root / "test.meme").write_bytes((HEADER + MOTIFS).replace("\n", "\r\n").encode())

    def blamm(self, command, motif, *options, success=True):
        result = subprocess.run([str(BINARY), command, "-t", "2", *options, motif, "seq.fa.gz"],
                                cwd=self.root, capture_output=True, text=True, timeout=30)
        self.assertEqual(result.returncode, 0 if success else 1, result.stdout + result.stderr)
        return result

    def scan(self, motif, *options):
        result = self.blamm("scan", motif, "-o", "-", "-rc", "--pvalues", *options)
        rows = result.stdout.splitlines()
        self.assertEqual(rows.pop(0), "##gff-version 3")
        self.assertTrue(rows)
        return sorted(rows), (self.root / "PWMthresholds.txt").read_text()

    def test_jaspar_equivalence(self):
        for options in [("-rt", "0"), ("-s", "-at", "0"), ("-pt", "0.3"), ("-rt", "1")]:
            with self.subTest(options=options):
                expected = self.scan("test.jaspar", *options)
                self.assertEqual(self.scan("test.meme", *options), expected)
        for options in [(), ("-e",)]:
            histograms = []
            for name in ("test.jaspar", "test.meme"):
                self.blamm("hist", name, *options)
                paths = sorted(self.root.glob("hist*.dat"))
                self.assertEqual(len(paths), 4)
                histograms.append([path.read_bytes() for path in paths])
                for path in paths:
                    path.unlink()
            self.assertEqual(*histograms)

    def test_file_background_and_fractional_site_counts(self):
        (self.root / "one.meme").write_text(HEADER + """
MOTIF best
letter-probability matrix: nsites=2.5 alength=4 w=1
.900001 .05 .03 .02
""")
        rows, _ = self.scan("one.meme", "--meme-background", "-rt", "1")
        self.assertEqual({row.split("\t")[6] for row in rows}, {"+", "-"})
        expected = math.log2((0.900001 / 1.000001 * 2.5 + 0.25) / 3.5 / 0.4)
        for row in rows:
            fields = row.split("\t")
            self.assertAlmostEqual(float(fields[5]), expected, delta=1e-6)
            p = 0.4 if fields[6] == "+" else 0.1
            self.assertEqual(fields[8].split(";pvalue=")[0], "Name=best")
            self.assertEqual(float(fields[8].split(";pvalue=")[1]), p)

    def test_decimal_background_inclusive_tail(self):
        (self.root / "decimal.meme").write_text(
            HEADER + "MOTIF best\nletter-probability matrix: w=3\n" + "0 0 0 1\n" * 3)
        # Multiplying three binary64 values of 0.1 rounds one step above
        # the binary64 value of 0.001. The computed tail is inclusive.
        tail = 0.1 * 0.1 * 0.1
        for alpha, count in ((repr(tail), 1), ("0.001", 0)):
            result = self.blamm("scan", "decimal.meme", "-o", "-", "--meme-background",
                                "--pvalues", "-pt", alpha)
            hits = result.stdout.splitlines()[1:]
            self.assertEqual(len(hits), count)
            for hit in hits:
                self.assertEqual(float(hit.split(";pvalue=")[1]), tail)

    def test_saved_histograms_and_literal_identifiers(self):
        source = "input.txt"
        (self.root / source).write_text(HEADER + MOTIFS.replace("short", "TF/a__12"))
        self.blamm("hist", source, "-b", "8")
        saved = self.root / "hist_seq_TF%2Fa__12.dat"
        original = saved.read_bytes()
        flags = ("--meme-background", "-pt", "0.3")
        direct = self.scan(source, *flags)
        self.assertIn("Name=TF/a__12;", "\n".join(direct[0]))
        self.blamm("hist", source, "--meme-background")
        self.assertEqual(saved.read_bytes(), original)
        self.assertEqual(self.scan(source, *flags), direct)

    def test_absent_optional_fields(self):
        (self.root / "minimal.MEME").write_text("MEME version 4\n" + MOTIFS.rstrip())
        self.assertEqual(self.scan("minimal.MEME", "-rt", "0"), self.scan("test.jaspar", "-rt", "0"))
        for source in ["minimal.MEME", "test.jaspar"]:
            result = self.blamm("scan", source, "--meme-background", success=False)
            self.assertIn("--meme-background", result.stderr)

    def test_invalid_matrices_and_alphabets(self):
        valid = HEADER + MOTIFS
        cases = [MOTIFS, HEADER, valid.replace("ACGT", "ACGU"), valid.replace("alength= 4", "alength= 20"),
                 valid.replace("w=3", "w=4"), valid.replace("w=3", "w=2"),
                 valid.replace("nsites= 100", "nsites= 0"), valid.replace("0.9  ", "-1  "),
                 valid.replace("0.9  ", "nan  "), valid.replace("0.7 0.2 0.1 0", "0.7 0.1 0.2"),
                 valid.replace("0.7 0.2 0.1 0", "0.5 0 0 0"), valid.replace("0.9  ", "0.9 0 "),
                 valid.replace("MOTIF short", "MOTIF long"), valid.replace("T 0.1", "T 0.8"),
                 HEADER + "MOTIF missing\nMOTIF second\n"]
        for i, data in enumerate(cases):
            with self.subTest(case=i):
                (self.root / "bad.meme").write_text(data)
                result = self.blamm("scan", "bad.meme", success=False)
                self.assertIn("bad.meme:", result.stderr)
                self.assertFalse((self.root / "occurrences.gff3").exists())

    def test_background_outside_float_range(self):
        for frequency in ("1e-50", "1e-40"):
            # The first rounds to zero, the second overflows the FP32 odds ratio.
            source = HEADER.replace("A 0.4 C 0.3", f"A {frequency} C 0.7") + MOTIFS
            (self.root / "tiny.meme").write_text(source)
            for module, flags in [("scan", ("-pt", "0.001")), ("hist", ())]:
                result = self.blamm(module, "tiny.meme", "--meme-background", *flags, success=False)
                self.assertIn("background", result.stderr)

    def test_strand_specific_cutoffs_with_asymmetric_background(self):
        (self.root / "asym.meme").write_text(
            "MEME version 5\nBackground letter frequencies\nA 0.01 C 0.09 G 0.2 T 0.7\n"
            "MOTIF test\nletter-probability matrix: w=3\n" + "1 0 0 0\n" * 3)
        (self.root / "seq.fa.gz").write_bytes(gzip.compress(b">x\nTTTNTTCNTTGNATTNAAA\n"))
        flags = ("--meme-background", "-pt", "0.0001")
        hits, thresholds = self.scan("asym.meme", *flags)
        # AAA and TTT are the best words. On the minus strand TTT alone
        # has mass 0.7**3, so even the best word is ineligible.
        plus, minus = [float(line.split()[3]) for line in thresholds.splitlines()]
        self.assertTrue(math.isfinite(plus))
        self.assertEqual(minus, math.inf)
        self.assertEqual([int(row.split("\t")[3]) for row in hits], [17])
        self.assertLessEqual(float(hits[0].split(";pvalue=")[1]), 0.0001)
        subprocess.run([BINARY, "dict", "seq.fa.gz"], cwd=self.root, check=True, capture_output=True)
        for options in [(), ("-e",)]:
            self.blamm("hist", "asym.meme", "--meme-background", *options)
            reverse = self.root / "hist-rc_seq_test.meme-bg.dat"
            self.assertTrue(reverse.exists())
            saved = self.scan("asym.meme", *flags, "--require-precomputed")
            if not options:
                self.assertEqual(saved, (hits, thresholds))
            else:
                # The empirical cutoff can admit TTT even though its
                # reported theoretical probability exceeds the cutoff.
                reverse_hits = [row for row in saved[0] if row.split("\t")[6] == "-"]
                self.assertEqual(len(reverse_hits), 1)
                self.assertAlmostEqual(float(reverse_hits[0].split(";pvalue=")[1]), 0.343)
                self.assertNotEqual(reverse.read_bytes(), (self.root / "hist_seq_test.meme-bg.dat").read_bytes())
            reverse.unlink()
            result = self.blamm("scan", "asym.meme", "-rc", *flags, "--require-precomputed", success=False)
            self.assertIn(reverse.name, result.stderr)


if __name__ == "__main__":
    unittest.main()
