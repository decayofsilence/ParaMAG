# Verification notes

[Overview](../README.md) · [User guide](guide.md)

## Local checks

From the repository root, activate the ParaMAG environment and run the tests
with Python 3.10. CLI tests check FASTQ inputs, YAML overrides, paths with
spaces and zero-padded bin IDs. Marker tests use stand-ins for MAFFT and
trimAl. Two integration tests run Snakemake on small BUSCO fixtures and
are skipped if Snakemake is unavailable.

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

## Review checks

On 21 December 2026, all 14 tests passed with Snakemake 7.32.4 and PuLP
2.7.0. A 1% subset of SRR7440175 completed 21 of 21 jobs. The reporting
and phylogeny stages were also replayed after adding per-taxon logging.
For the full library, these checks reused the saved BUSCO outputs from
17 December, with the same two bins and three references.

| Minimum occupancy | Matrix loci | Alignment sites | Reference-only loci | Gene trees for ASTRAL |
| --- | ---: | ---: | ---: | ---: |
| 1.0 (5 of 5) | 2 | 1,878 | 0 | 2 |
| 0.5 (3 of 5) | 167 | 71,853 | 66 | 97 |

At 1.0 the concatenated alignment matched the original file byte for byte
and a low-locus warning appeared. At 0.5 the two bins contributed usable
sequences to 45 and 58 loci respectively. Only two loci included both bins.
The larger matrix alone does not establish better phylogenetic resolution.

In an isolated failure test, a stand-in IQ-TREE executable exited with an
error. Snakemake reported failure and both BUSCO reports remained identical
to those from the successful run.

## Original full-library run (100% occupancy)

The original workflow ran on the paired reads from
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
