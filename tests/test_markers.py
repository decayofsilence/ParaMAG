"""Exercise occupancy, missing data and warnings without external aligners."""
import argparse
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from Bio import SeqIO

from scripts.align_markers import align, occupancy


class MarkerTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        root = Path(temp.name)
        self.runs = [root / name / "run" for name in ("bin.001", "A", "B", "C", "D")]
        self.args = argparse.Namespace(
            bins=self.runs[:1], references=self.runs[1:], lineage="test", threads=1,
            marker_occupancy=occupancy("0.5"), warn_below_loci=3, loci=root / "loci",
            alignment=root / "alignment.fa", partitions=root / "partitions.nex")
        self.add_marker("universal", ["ACDE*"] * 5)
        mock = patch("scripts.align_markers.subprocess.run", side_effect=self.copy_alignment)
        mock.start()
        self.addCleanup(mock.stop)

    def add_marker(self, name, proteins):
        for run, sequence in zip(self.runs, proteins):
            if sequence is not None:
                folder = run / "run_test/busco_sequences/single_copy_busco_sequences"
                folder.mkdir(parents=True, exist_ok=True)
                (folder / f"{name}.faa").write_text(f">protein\n{sequence}\n")

    @staticmethod
    def copy_alignment(command, *, check, stdout=None):
        if command[0] == "mafft":
            stdout.write(command[-1].read_text())
        else:
            shutil.copyfile(command[2], command[4])

    def test_round_up_filter_stops_and_pad_only_matrix(self):
        self.add_marker("partial", ["AAA", "ACA", "AAA", None, "A*A"])
        self.add_marker("too_few", ["CCC", "CCC", "C*C"])
        with self.assertLogs(level="WARNING") as messages:
            align(self.args)
        self.assertIn("Only 2 usable loci", messages.output[0])
        with self.args.alignment.open() as handle:
            rows = {r.id: str(r.seq) for r in SeqIO.parse(handle, "fasta")}
        self.assertEqual(rows["bin_001"], "AAAACDE")
        self.assertEqual(rows["C"], "---ACDE")
        self.assertEqual(rows["D"], "---ACDE")
        self.assertIn("BUSCO_universal = 4-7", self.args.partitions.read_text())
        partial = self.args.loci / "partial.faa"
        with partial.open() as handle:
            self.assertEqual([r.id for r in SeqIO.parse(handle, "fasta")], ["bin_001", "A", "B"])
        self.assertFalse((self.args.loci / "too_few.faa").exists())

    def test_strict_occupancy_and_custom_warning(self):
        self.args.marker_occupancy = occupancy("1")
        self.args.warn_below_loci = 1
        self.add_marker("partial", ["AAA"] * 4)
        with self.assertNoLogs(level="WARNING"):
            align(self.args)
        self.assertEqual([p.stem for p in self.args.loci.glob("*.faa")], ["universal"])

    def test_reject_entirely_missing_taxon(self):
        self.add_marker("universal", ["AAC"] * 4 + ["A*C"])
        with self.assertLogs(level="WARNING"), self.assertRaisesRegex(ValueError, "sequence for: D"):
            align(self.args)

    def test_invalid_fractions(self):
        for value in ("0", "-1", "1.01", "NaN", "inf", "unknown"):
            with self.subTest(value=value), self.assertRaises(argparse.ArgumentTypeError):
                occupancy(value)
