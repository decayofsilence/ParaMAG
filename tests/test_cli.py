"""Exercise the CLI from the repository root without starting any workflow jobs."""
import io
import json
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stderr
from pathlib import Path
from unittest.mock import patch

import paramag


class CommandLineTests(unittest.TestCase):
    def setUp(self):
        runner = patch.object(paramag.subprocess, "run")
        self.run_command = runner.start()
        self.addCleanup(runner.stop)

    def invoke(self, *args):
        with patch.object(sys, "argv", ["paramag.py", *args]):
            paramag.main()
        self.run_command.assert_called_once()
        self.assertTrue(self.run_command.call_args.kwargs["check"])
        return self.run_command.call_args.args[0]

    def test_default_run(self):
        command = self.invoke()
        self.assertEqual(command[0], "snakemake")
        self.assertEqual(command[command.index("--cores") + 1], "16")
        self.assertEqual(command[command.index("--configfile") + 1], "config.yaml")
        self.assertNotIn("qc_reports/fastqc_done.txt", command)
        self.assertNotIn("--dry-run", command)

    def test_example_dry_run_targets_qc(self):
        command = self.invoke("--example", "--dry-run", "--threads", "2")
        self.assertIn("qc_reports/fastqc_done.txt", command)
        self.assertIn("--dry-run", command)
        self.assertEqual(command[command.index("--cores") + 1], "2")
        for mate in (1, 2):
            path = Path(f"example_data/sample_R{mate}.fastq")
            self.assertIn(f"reads{mate}={path}", command)

    def test_paths_with_spaces(self):
        with tempfile.TemporaryDirectory() as directory:
            config, r1, r2, adapter = [
                Path(directory) / name
                for name in ("local config.yaml", "a 1.fq", "a 2.fq", "custom adapter.fa")
            ]
            for path in (config, r1, r2, adapter):
                path.touch()
            command = self.invoke("--config", str(config), "--reads1", str(r1),
                                  "--reads2", str(r2), "--adapter-file", str(adapter))
            self.assertEqual(command[command.index("--configfile") + 1], str(config))
            for key, path in (("reads1", r1), ("reads2", r2), ("adapter_file", adapter)):
                self.assertIn(f"{key}={path}", command)

    def test_bin_selection_preserves_leading_zeros(self):
        command = self.invoke("--tree-bins", "001", "003")
        value = next(arg for arg in command if arg.startswith("tree_bins="))
        self.assertEqual(json.loads(value.split("=", 1)[1]), ["001", "003"])

    def test_invalid_options_stop_before_snakemake(self):
        with tempfile.TemporaryDirectory() as directory:
            missing = str(Path(directory) / "missing")
            cases = [
                ("--config", missing),
                ("--threads", "0"),
                ("--reads1", "example_data/sample_R1.fastq"),
                ("--example", "--reads1", "a", "--reads2", "b"),
                ("--adapter-file", missing),
                ("--tree-bins", "abc"),
                ("--example", "--tree-bins", "001"),
            ]
            for args in cases:
                with self.subTest(args=args), redirect_stderr(io.StringIO()):
                    with self.assertRaises(SystemExit) as error:
                        self.invoke(*args)
                    self.assertEqual(error.exception.code, 2)
                    self.run_command.assert_not_called()

    def test_workflow_failure_is_propagated(self):
        self.run_command.side_effect = subprocess.CalledProcessError(1, ["snakemake"])
        with self.assertRaises(subprocess.CalledProcessError):
            self.invoke()
