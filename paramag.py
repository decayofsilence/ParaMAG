"""Run ParaMAG in the current project directory with an existing configuration."""
import argparse
import json
import subprocess
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=Path("config.yaml"))
    parser.add_argument("--reads1", type=Path)
    parser.add_argument("--reads2", type=Path)
    parser.add_argument("--adapter-file", type=Path)
    parser.add_argument("--tree-bins", nargs="+", metavar="ID", help="Bin IDs for phylogeny, e.g. 001 003")
    parser.add_argument("--threads", type=int, default=16, help="Total Snakemake cores (default: 16)")
    parser.add_argument("--run", action="store_true", help="Run the workflow (default)")
    parser.add_argument("--example", action="store_true", help="Check the bundled reads with FastQC")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    if args.threads < 1 or not args.config.is_file():
        parser.error("Provide a positive thread count and an existing YAML config file.")
    if bool(args.reads1) != bool(args.reads2) or (args.example and args.reads1):
        parser.error("Use both --reads1 and --reads2, or use --example.")
    command = ["snakemake", "--cores", str(args.threads), "--snakefile", "snakefile",
               "--configfile", str(args.config), "--rerun-incomplete", "--printshellcmds"]
    if args.example:
        args.reads1 = Path("example_data/sample_R1.fastq")
        args.reads2 = Path("example_data/sample_R2.fastq")
        command.append("qc_reports/fastqc_done.txt")
    if args.dry_run:
        command.append("--dry-run")
    overrides = []
    for key, path in (("reads1", args.reads1), ("reads2", args.reads2),
                      ("adapter_file", args.adapter_file)):
        if path is not None:
            if not path.is_file():
                parser.error(f"Missing file: {path}")
            overrides.append(f"{key}={path}")
    if args.tree_bins:
        if args.example or not all(item.isdigit() for item in args.tree_bins):
            parser.error("Use numeric --tree-bins IDs only with a full run.")
        overrides.append("tree_bins=" + json.dumps(args.tree_bins))
    if overrides:
        command.extend(["--config", *overrides])
    subprocess.run(command, check=True)


if __name__ == "__main__":
    main()
