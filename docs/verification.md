# Verification notes

[Overview](../README.md) · [User guide](guide.md)

## Local checks

From the repository root, run the command-line tests with Python 3.10.
They use only the standard library and replace the Snakemake subprocess with
a mock. They check argument validation, paths with spaces, selection of
zero-padded bin IDs and propagation of a failed subprocess.

```bash
python -m unittest discover -s tests -v
```

With the [ParaMAG environment](../environment.yaml) active, inspect the
example plan and run the bundled FastQC check in a clean working copy.

```bash
python paramag.py --example --dry-run
python paramag.py --example
```

Expect one FastQC job on two files, two HTML reports under `qc_reports/`
and a completion marker at `qc_reports/fastqc_done.txt`. The example does
not exercise assembly, binning, BUSCO or tree inference.

## Full-library run

The workflow was also run on the paired reads from
[SRR7440175](https://www.ncbi.nlm.nih.gov/sra/SRR7440175) on 17 December 2026.
This run used 16 cores, all five odb10 datasets, three reference proteomes
(*Encephalitozoon cuniculi*, *E. hellem*, *E. intestinalis*) and ASTRAL-III
5.7.8. The library, proteomes and ASTRAL distribution are external inputs.

| Check | Observed result |
| --- | --- |
| Snakemake | 26 of 26 steps completed, exit code 0 |
| MaxBin | 2 bins |
| BUSCO table | 10 data rows, one per bin and marker set |
| Protein alignment | 2 shared single-copy loci, 1,878 positions across 5 taxa |
| Trees | IQ-TREE supermatrix tree, individual gene trees and ASTRAL summary |

These values document one run. Job counts depend on the bins and references.
With only two shared loci, the trees provide limited evidence for relationships
among the taxa. Successful execution alone cannot establish genome completeness,
species identity or phylogenetic accuracy.
