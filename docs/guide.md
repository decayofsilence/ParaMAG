# ParaMAG user guide

[Overview](../README.md) · [Русская версия](guide.ru.md) · [Verification](verification.md)

## Working directory

Run the Python wrapper from the directory containing `snakefile` and
`config.yaml`. Keep the bundled files in place. Pass your own YAML with
`--config` to leave the example unchanged. A working directory holds one
library and one current set of results. Save earlier reports and trees before
changing the bin selection or reference set.

| Option | Meaning |
| --- | --- |
| `--config PATH` | Read a YAML file. Defaults to `config.yaml`. |
| `--reads1 PATH --reads2 PATH` | Override both read paths together. |
| `--adapter-file PATH` | Override the adapter FASTA. The default is `adapters.fa`. |
| `--threads N` | Set the shared Snakemake core budget. Defaults to 16. |
| `--dry-run` | Print the execution plan without running jobs. |
| `--example` | Run FastQC on the bundled files only. |
| `--tree-bins ID [ID ...]` | Select numbered bins for the optional phylogeny. Preserve leading zeros. |
| `--run` | Accepted for compatibility. A full workflow is already the default. |

The bundled YAML contains no read paths. Supply both `reads1` and `reads2`
in your YAML or override both together on the command line. The wrapper
checks that the files are distinct and reads the first record of each
plain or gzipped FASTQ. A full scan and pair synchronization check are outside
the scope of this preflight check.
For command-line help, use `python paramag.py --help`.

## BUSCO datasets

The workflow checks each bin against five datasets. The counts below refer to
the odb10 release of 8 January 2024. The number in each output row is the
denominator for that dataset.

| Dataset | Marker groups | Role |
| --- | ---: | --- |
| `fungi_odb10` | 758 | Fungal assessment and shared proteins for trees |
| `microsporidia_odb10` | 600 | Microsporidian assessment |
| `eukaryota_odb10` | 255 | Broad eukaryotic assessment |
| `metazoa_odb10` | 954 | Metazoan assessment |
| `bacteria_odb10` | 124 | Bacterial assessment |

On a first run, BUSCO attempts to download missing datasets. The workflow
uses `flock` from util-linux to serialize downloads. For offline use, place
each unpacked directory under `busco_downloads/lineages/`. For example,
`busco_downloads/lineages/fungi_odb10/dataset.cfg` must exist.

In `report/busco.tsv`, **Complete** includes both **Single** and **Duplicated**.
Complete, Fragmented and Missing sum to Total. A match against a marker set
alone cannot establish species identity or contamination.

## Phylogeny

Place one reference proteome per taxon in `references/`, using the extension
`.faa`. The filename stem becomes the tip label. Start with a letter, use
letters, digits and underscores, and reserve the prefix `bin_` for bins.
The workflow requires at least four taxa in total, including the selected bins.

Without references, the workflow stops after bin assessment and reporting.
With references, it includes all bins by default. To choose a subset, inspect
`maxbin_output/bin.summary` and the BUSCO report first. For example, if
bins 001 and 003 exist, add the references and run the following command.

```bash
python paramag.py --config sample.yaml --tree-bins 001 003
```

The following optional keys in `sample.yaml` show the defaults.

```yaml
marker_occupancy: 0.5
warn_below_loci: 3
```

For each single-copy `fungi_odb10` marker, multiply the fraction (greater
than zero and at most one) by the total number of selected bins and references.
Round up and require at least two usable proteins. With five taxa the default
requires three. Set the fraction to 1.0 to require all five.

ParaMAG excludes empty proteins and internal stops, then checks occupancy
again after MAFFT and trimAl. Absent taxa receive gaps in the concatenated
matrix only. A taxon absent from every retained locus stops tree inference.
Gene trees for ASTRAL use only loci with at least four taxa. If none qualify,
that branch stops with a diagnostic.

Check `logs/align_markers.log` for counts by taxon and reference-only loci.
The positive integer `warn_below_loci` controls the low-count warning for the
matrix and the subset eligible for gene trees. It is a diagnostic, not a
statistical confidence threshold. BUSCO reports are written before this stage.

| Product | How to read it |
| --- | --- |
| `phylogeny/loci/*.faa` | One trimmed alignment per retained marker |
| `aligned_bins.fasta` | Concatenated protein alignment |
| `phylogeny/partitions.nex` | Start and end positions of each marker |
| `super_tree_output.tre` | IQ-TREE 3, LG+G4 with 1,000 ultrafast bootstrap replicates |
| `phylogeny/gene_trees.nwk` | Individual IQ-TREE trees under LG when ASTRAL is enabled |
| `phylogeny/astral.tre` | ASTRAL summary of the gene trees |

To enable the gene-tree branch, supply Java and the
[ASTRAL-III distribution](https://github.com/smirarab/ASTRAL). Keep
`Astral/astral.5.7.8.jar` alongside the `Astral/lib/` directory.
Reference proteomes and ASTRAL are separate from the Conda environment.

## Resource limits and diagnostics

The thread budget is shared across jobs. Individual rules request up to 16
threads for assembly or mapping, 8 for trimming, binning or BUSCO, and 4 for
FastQC, alignment or the concatenated tree. Gene trees run sequentially.
The SPAdes memory limit is 50 GB and the Trimmomatic Java heap limit is 4 GiB.
Reducing the core budget does not change either limit.

| Observation | Where to look |
| --- | --- |
| No BUSCO jobs in the initial dry run | The MaxBin checkpoint determines the bin IDs at run time. |
| No numbered bins or a mismatch with the summary | Compare `logs/maxbin.log` with `maxbin_output/bin.summary`. |
| BUSCO stops during setup | Inspect `logs/busco/` and check for the dataset configuration files. |
| BUSCO reports exist but trees are missing | Check the run exit status, reference filenames and `logs/align_markers.log`. |
| No shared usable protein markers | Inspect `logs/align_markers.log` and the set of included taxa. |
| Tree support is difficult to interpret | Check locus counts, composition tests in `phylogeny/iqtree.log` and warnings in `logs/astral.log`. |
