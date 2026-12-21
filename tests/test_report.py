"""Run a real Snakemake DAG with small, precomputed BUSCO fixtures."""
import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path


@unittest.skipUnless(shutil.which("snakemake"), "Snakemake is not installed")
class ReportTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        for name in ("snakefile", "paramag.py"):
            shutil.copyfile(name, self.root / name)
        paths = [Path(f"example_data/sample_R{i}.fastq").resolve() for i in (1, 2)]
        (self.root / "config.yaml").write_text(f"reads1: {paths[0]}\nreads2: {paths[1]}\n")
        for name in ("qc_reports/fastqc_done.txt", "spades_output/contigs.fasta",
                     "abundance_data.tsv", "maxbin_output/bin.001.fasta"):
            path = self.root / name
            path.parent.mkdir(exist_ok=True)
            path.touch()
        (self.root / "maxbin_output/bin.summary").write_text("Bin name\nbin.001.fasta\n")
        (self.root / "maxbin_output/.snakemake_timestamp").touch()
        folder = self.root / "busco_output/bin.001"
        folder.mkdir(parents=True)
        metrics = {"Complete BUSCOs": 2, "Single copy BUSCOs": 2, "Multi copy BUSCOs": 0,
                   "Fragmented BUSCOs": 1, "Missing BUSCOs": 7, "n_markers": 10}
        for name in ("fungi", "microsporidia", "eukaryota", "metazoa", "bacteria"):
            stem = f"short_summary.specific.{name}_odb10"
            (folder / f"{stem}.txt").write_text("BUSCO test results")
            (folder / f"{stem}.json").write_text(json.dumps({"results": metrics}))

    def run_workflow(self):
        result = subprocess.run(
            ["snakemake", "--cores", "1", "--force-use-threads",
             "--allowed-rules", "all", "maxbin", "report", "align_bins", "phylogenomics"],
            cwd=self.root, capture_output=True, text=True)
        table = self.root / "report/busco.tsv"
        self.assertTrue(table.is_file(), result.stderr + result.stdout)
        self.assertEqual(len(table.read_text().splitlines()), 6)
        report = (self.root / "report/summary_report.md").read_text()
        self.assertEqual(report.count("BUSCO test results"), 5)
        return result

    def test_without_references(self):
        result = self.run_workflow()
        self.assertEqual(result.returncode, 0, result.stderr + result.stdout)

    def test_report_survives_invalid_phylogeny(self):
        references = self.root / "references"
        references.mkdir()
        (references / "one.faa").touch()
        result = self.run_workflow()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("at least four taxa", result.stderr + result.stdout)
