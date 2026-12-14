"""Align shared single-copy BUSCO proteins and write a partitioned supermatrix."""
import argparse
import logging
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

from Bio import SeqIO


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
    markers = sorted(set.intersection(*(set(files) for files in runs.values())))
    sequences = {taxon: [] for taxon in runs}
    partitions = []
    offset = 0
    args.loci.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        for marker in markers:
            proteins = {}
            for taxon, files in runs.items():
                record = SeqIO.read(files[marker], "fasta")
                sequence = str(record.seq).upper().removesuffix("*")
                if not sequence or "*" in sequence:
                    break
                proteins[taxon] = re.sub("[^ACDEFGHIKLMNPQRSTVWY]", "X", sequence)
            if len(proteins) != len(runs):
                logging.info("Skipping %s: empty sequence or internal stop", marker)
                continue
            raw, msa, trimmed = [work / name for name in ("raw.faa", "msa.faa", "trim.faa")]
            raw.write_text("".join(f">{t}\n{s}\n" for t, s in proteins.items()))
            with msa.open("w") as out:
                subprocess.run(["mafft", "--auto", "--thread", str(args.threads), raw],
                               stdout=out, check=True)
            subprocess.run(["trimal", "-in", msa, "-out", trimmed, "-automated1"], check=True)
            rows = {r.id: str(r.seq) for r in SeqIO.parse(trimmed, "fasta")}
            if set(rows) != set(runs) or not all(s.strip("-X") for s in rows.values()):
                logging.info("Skipping %s: insufficient sequence after trimming", marker)
                continue
            widths = {len(s) for s in rows.values()}
            if len(widths) != 1:
                raise ValueError(f"Unequal alignment lengths in {marker}")
            width = widths.pop()
            for taxon in runs:
                sequences[taxon].append(rows[taxon])
            partitions.append(f"  charset BUSCO_{marker} = {offset + 1}-{offset + width};")
            shutil.copyfile(trimmed, args.loci / f"{marker}.faa")
            offset += width
    if not partitions:
        raise ValueError("No shared usable single-copy BUSCO markers; review the taxa and lineage.")
    args.alignment.write_text("".join(f">{t}\n{''.join(parts)}\n" for t, parts in sequences.items()))
    args.partitions.write_text("#nexus\nbegin sets;\n" + "\n".join(partitions) + "\nend;\n")
    logging.info("Used %d of %d shared markers, %d sites", len(partitions), len(markers), offset)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bins", type=Path, nargs="+", required=True)
    parser.add_argument("--references", type=Path, nargs="*", required=True)
    parser.add_argument("--lineage", required=True)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--alignment", type=Path, required=True)
    parser.add_argument("--partitions", type=Path, required=True)
    parser.add_argument("--loci", type=Path, required=True)
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    align(parser.parse_args())
