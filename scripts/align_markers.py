"""Align shared single-copy BUSCO proteins and write a partitioned supermatrix."""
import argparse
import logging
import re
import subprocess
import tempfile
from collections import Counter
from decimal import Decimal, InvalidOperation
from math import ceil
from pathlib import Path

from Bio import SeqIO


def occupancy(value):
    try:
        fraction = Decimal(value)
    except InvalidOperation as exc:
        raise argparse.ArgumentTypeError("Expected a fraction in (0, 1].") from exc
    if not fraction.is_finite() or not 0 < fraction <= 1:
        raise argparse.ArgumentTypeError("Expected a fraction in (0, 1].")
    return fraction


def collect_runs(paths: list[Path], lineage: str) -> dict:
    runs = {}
    for path in paths:
        taxon = path.parent.name.replace(".", "_")
        directory = path / f"run_{lineage}" / "busco_sequences" / "single_copy_busco_sequences"
        if not directory.is_dir():
            raise ValueError(f"No single-copy protein directory for {taxon}: {directory}")
        runs[taxon] = {file.stem: file for file in directory.glob("*.faa")}
    return runs


def align(args: argparse.Namespace) -> None:
    runs = collect_runs(args.bins, args.lineage)
    runs.update(collect_runs(args.references, args.lineage))
    if not args.references or len(runs) < 4:
        raise ValueError("Provide reference proteomes and at least four total taxa for IQ-TREE.")
    minimum = max(2, ceil(args.marker_occupancy * len(runs)))
    counts = Counter(marker for files in runs.values() for marker in files)
    markers = sorted(marker for marker, count in counts.items() if count >= minimum)
    logging.info("Requiring at least %d of %d taxa per locus", minimum, len(runs))
    sequences = {taxon: [] for taxon in runs}
    retained = Counter()
    reference_only = 0
    quartet_loci = 0
    partitions = []
    offset = 0
    args.loci.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        for marker in markers:
            proteins = {}
            for taxon, files in runs.items():
                if marker not in files or files[marker].stat().st_size == 0:
                    continue
                record = SeqIO.read(files[marker], "fasta")
                sequence = str(record.seq).upper().removesuffix("*")
                if not sequence or "*" in sequence:
                    continue
                cleaned = re.sub("[^ACDEFGHIKLMNPQRSTVWY]", "X", sequence)
                if cleaned.strip("X"):
                    proteins[taxon] = cleaned
            if len(proteins) < minimum:
                logging.info("Skipping %s: insufficient usable proteins", marker)
                continue
            raw, msa, trimmed = [work / name for name in ("raw.faa", "msa.faa", "trim.faa")]
            raw.write_text("".join(f">{t}\n{s}\n" for t, s in proteins.items()))
            with msa.open("w") as out:
                subprocess.run(["mafft", "--auto", "--thread", str(args.threads), raw],
                               stdout=out, check=True)
            subprocess.run(["trimal", "-in", msa, "-out", trimmed, "-automated1"], check=True)
            with trimmed.open() as handle:
                rows = {r.id: str(r.seq) for r in SeqIO.parse(handle, "fasta")
                        if str(r.seq).strip("-X")}
            if not rows.keys() <= proteins.keys():
                raise ValueError(f"Unknown taxon in {marker}")
            if len(rows) < minimum:
                logging.info("Skipping %s: insufficient sequence after trimming", marker)
                continue
            widths = {len(s) for s in rows.values()}
            if len(widths) != 1:
                raise ValueError(f"Unequal alignment lengths in {marker}")
            width = widths.pop()
            retained.update(rows.keys())
            if not any(t.startswith("bin_") for t in rows):
                reference_only += 1
            if len(rows) >= 4:
                quartet_loci += 1
            for taxon in runs:
                sequences[taxon].append(rows.get(taxon, "-" * width))
            partitions.append(f"  charset BUSCO_{marker} = {offset + 1}-{offset + width};")
            (args.loci / f"{marker}.faa").write_text(
                "".join(f">{t}\n{s}\n" for t, s in rows.items()))
            offset += width
    if len(partitions) < args.warn_below_loci:
        logging.warning("Only %d usable loci retained (warning threshold: %d). "
                        "Interpret tree support with caution.", len(partitions), args.warn_below_loci)
    if not partitions:
        raise ValueError("No usable single-copy BUSCO markers at the requested occupancy.")
    for taxon in runs:
        logging.info("%s: %d of %d retained loci", taxon, retained[taxon], len(partitions))
    logging.info("Reference-only loci: %d. Loci with at least four taxa: %d",
                 reference_only, quartet_loci)
    if quartet_loci < args.warn_below_loci <= len(partitions):
        logging.warning("Only %d loci include at least four taxa for gene trees.", quartet_loci)
    missing = [t for t in runs if not retained[t]]
    if missing:
        raise ValueError("No retained sequence for: " + ", ".join(missing))
    args.alignment.write_text("".join(f">{t}\n{''.join(parts)}\n" for t, parts in sequences.items()))
    args.partitions.write_text("#nexus\nbegin sets;\n" + "\n".join(partitions) + "\nend;\n")
    logging.info("Used %d of %d candidate markers, %d sites", len(partitions), len(markers), offset)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bins", type=Path, nargs="+", required=True)
    parser.add_argument("--references", type=Path, nargs="*", required=True)
    parser.add_argument("--lineage", required=True)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--marker-occupancy", type=occupancy, default="0.5")
    parser.add_argument("--warn-below-loci", type=int, default=3)
    parser.add_argument("--alignment", type=Path, required=True)
    parser.add_argument("--partitions", type=Path, required=True)
    parser.add_argument("--loci", type=Path, required=True)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    args = parser.parse_args()
    if args.warn_below_loci < 1:
        parser.error("--warn-below-loci must be positive.")
    align(args)
