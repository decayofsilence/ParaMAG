# ParaMAG

**Genome assembly and phylogenomics for intracellular parasites**

ParaMAG takes one paired-end sequencing library through assembly, binning and
BUSCO assessment. Add reference proteomes to compare selected bins on a
phylogenetic tree. The workflow runs in Snakemake and produces a Markdown
report and a tab-separated table.

[Quick start](#quick-start) · [Results](#results) · [User guide](docs/guide.md) · [Русская версия](docs/guide.ru.md) · [Citation](#citation)

![Paired reads pass through quality control, assembly and binning to a BUSCO report. Reference proteins enable an optional phylogeny.](docs/workflow.svg)

## Quick start

From the repository root on Linux or WSL, with Conda and `flock` available, run the following commands.

```bash
conda env create -f environment.yaml
conda activate paramag
python paramag.py --example
```

This checks the two bundled FASTQ files with FastQC. Look in `qc_reports/`
for the HTML reports. The small example is a **QC check only**.

### Run a library

Use a separate working copy per library. Output names are fixed.
Create a local `sample.yaml` with paths to your reads, relative to the
repository root or absolute. ParaMAG requires two distinct files and checks
the first FASTQ record in each. Only `--example` selects bundled reads automatically.

```yaml
reads1: "data/sample_R1.fastq.gz"
reads2: "data/sample_R2.fastq.gz"
```

```bash
python paramag.py --config sample.yaml --threads 16 --dry-run
python paramag.py --config sample.yaml --threads 16
```

The dry run shows the initial plan. Snakemake discovers the bins after MaxBin
finishes. On the first full run, BUSCO needs network access or a
[local copy of all five datasets](docs/guide.md#busco-datasets).
SPAdes has a 50 GB memory limit in the workflow.

## Results

Start with `report/summary_report.md`. Use `report/busco.tsv` to compare bins
across the five marker sets. Each row represents one bin and one dataset.
Both files are written before optional phylogeny starts and remain available
if tree inference fails.

| Result | Location |
| --- | --- |
| Read quality | `qc_reports/` |
| Contigs and mean depth | `spades_output/contigs.fasta`, `abundance_data.tsv` |
| Bin sequences and sizes | `maxbin_output/bin.*.fasta`, `maxbin_output/bin.summary` |
| BUSCO results | `busco_output/` |
| IQ-TREE tree, with reference proteins | `super_tree_output.tre` |
| Gene trees and ASTRAL tree, with ASTRAL installed and references present | `phylogeny/gene_trees.nwk`, `phylogeny/astral.tre` |

### Optional phylogeny

ParaMAG reads protein FASTA files from `references/*.faa`. By default a
single-copy BUSCO marker needs usable proteins from at least 50% of the
selected bins and references combined. Add `marker_occupancy: 1.0` to
`sample.yaml` to require every taxon as in the original validation run.
Check per-taxon support in `logs/align_markers.log`. Some loci may cover
only references. The default `warn_below_loci: 3` flags runs with 0–2 loci.

See [reference requirements and bin selection](docs/guide.md#phylogeny) for
the taxon minimum, `--tree-bins` and the optional ASTRAL distribution.

## Verification

The original full workflow (100% occupancy) completed all 26 jobs on the paired reads from
[SRR7440175](https://www.ncbi.nlm.nih.gov/sra/SRR7440175) with two bins,
ten bin–dataset rows and both tree outputs. Job and bin counts depend on the
input and optional resources. [See the verification notes](docs/verification.md)
for the scope of this check and the local test command.

## Citation

Mikhail Rayko and Elena Nassonova (2025).
[Optimized pipeline for assembly of intracellular parasitic fungi genomes from MDA data](https://doi.org/10.1007/s11557-025-02098-9).
*Mycological Progress* **24**, 75.

This implementation uses SPAdes 4.3.0 and BUSCO 6.1.0.
See [environment.yaml](environment.yaml) for the full set of version pins.
