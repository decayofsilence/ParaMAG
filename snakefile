import csv
import json
import re
from pathlib import Path
from paramag import validate_reads

configfile: "config.yaml"

validate_reads(config)
reads1 = config["reads1"]
reads2 = config["reads2"]
adapter_file = config.get("adapter_file", "adapters.fa")
lineages = ["fungi_odb10", "microsporidia_odb10", "eukaryota_odb10", "metazoa_odb10", "bacteria_odb10"]
tree_lineage = "fungi_odb10"
summary_path = "busco_output/bin.{binid}/short_summary.specific.{lineage}.txt"
run_path = "busco_output/{lineage}/bin.{binid}/run"


references = {p.stem: str(p) for p in sorted(Path("references").glob("*.faa"))}

astral_jar = "Astral/astral.5.7.8.jar"
use_astral = bool(references) and Path(astral_jar).is_file()


def bin_ids():
    outdir = checkpoints.maxbin.get().output.bins
    ids = glob_wildcards(outdir + "/bin.{binid,[0-9]+}.fasta").binid
    if not ids:
        raise ValueError("MaxBin produced no numbered bin FASTA files. See logs/maxbin.log.")
    with open(Path(outdir) / "bin.summary") as handle:
        expected = sorted(row["Bin name"] for row in csv.DictReader(handle, delimiter="\t"))
    if expected != sorted(f"bin.{i}.fasta" for i in ids):
        raise ValueError("MaxBin FASTA files do not match bin.summary. Check the binning output.")
    return sorted(ids, key=int)


def bin_fastas(wildcards):
    return expand("maxbin_output/bin.{binid}.fasta", binid=bin_ids())


def busco_summaries(wildcards):
    return expand(summary_path, binid=bin_ids(), lineage=lineages)


def busco_bin(wildcards):
    if wildcards.binid not in bin_ids():
        raise ValueError(f"MaxBin did not produce bin {wildcards.binid}.")
    return f"maxbin_output/bin.{wildcards.binid}.fasta"


def phylogeny_targets(wildcards):
    # Finish both BUSCO reports before even evaluating the optional tree DAG.
    checkpoints.report.get()
    if not references:
        if config.get("tree_bins"):
            raise ValueError("--tree-bins requires reference proteomes in references/*.faa.")
        return []
    for name in references:
        if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*", name) or name.startswith("bin_"):
            raise ValueError(f"Invalid taxon name: {name}. Use e.g. references/E_cuniculi.faa.")
    return ["super_tree_output.tre"] + (["phylogeny/astral.tre"] if use_astral else [])


rule all:
    input:
        "qc_reports/fastqc_done.txt",
        "spades_output/contigs.fasta",
        "abundance_data.tsv",
        bin_fastas,
        busco_summaries,
        "report/summary_report.md",
        "report/busco.tsv",
        phylogeny_targets

rule fastqc:
    input:
        reads1, reads2
    output:
        "qc_reports/fastqc_done.txt"
    threads: 4
    shell:
        """
        fastqc --threads {threads} {input:q} --outdir qc_reports/
        touch {output}
        """

rule trimmomatic:
    input:
        r1=reads1,
        r2=reads2,
        adapters=adapter_file
    output:
        r1_paired="trimmed/sample_R1_paired.fastq.gz",
        r1_unpaired="trimmed/sample_R1_unpaired.fastq.gz",
        r2_paired="trimmed/sample_R2_paired.fastq.gz",
        r2_unpaired="trimmed/sample_R2_unpaired.fastq.gz"
    params:
        heap_gb=4
    threads: 8
    shell:
        r"""
        trimmomatic -Xmx{params.heap_gb}g PE -threads {threads} {input.r1:q} {input.r2:q} \
            {output.r1_paired} {output.r1_unpaired} \
            {output.r2_paired} {output.r2_unpaired} \
            ILLUMINACLIP:{input.adapters:q}:2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36
        """

rule join_singletons:
    input:
        rules.trimmomatic.output.r1_unpaired, rules.trimmomatic.output.r2_unpaired
    output:
        temp("trimmed/unpaired.fastq.gz")
    shell:
        "cat {input:q} > {output:q}"

rule spades:
    input:
        r1=rules.trimmomatic.output.r1_paired,
        r2=rules.trimmomatic.output.r2_paired,
        single=rules.join_singletons.output[0]
    output:
        "spades_output/contigs.fasta"
    threads: 16
    params:
        memory=50
    shell:
        r"""
        # SPAdes rejects empty singleton libraries.
        single=()
        has_reads=$(python -c 'import gzip,sys; print(int(bool(gzip.open(sys.argv[1]).read(1))))' {input.single:q})
        if [[ "$has_reads" == 1 ]]; then
            single=(-s {input.single:q})
        fi
        spades.py --sc -t {threads} -m {params.memory} -1 {input.r1:q} -2 {input.r2:q} "${{single[@]}}" -o spades_output/
        """

rule mapping:
    input:
        contigs="spades_output/contigs.fasta",
        r1=rules.trimmomatic.output.r1_paired,
        r2=rules.trimmomatic.output.r2_paired
    output:
        bam="aln.bam",
        bai="aln.bam.bai"
    threads: 16
    shell:
        """
        bowtie2-build {input.contigs} contigs_index
        bowtie2 -p {threads} -x contigs_index -1 {input.r1} -2 {input.r2} | samtools view -bS - | samtools sort -o {output.bam}
        samtools index {output.bam} {output.bai}
        """

rule abundance:
    input:
        bam="aln.bam",
        bai="aln.bam.bai"
    output:
        depth="abundance_data.tsv"
    shell:
        r"""
        samtools depth -aa {input.bam:q} | LC_ALL=C awk '
            function emit_mean() {{
                printf "%s\t%.6f\n", contig, total / bases
            }}
            $2 == 1 {{
                if (NR > 1) emit_mean()
                contig = $1
                total = 0
                bases = 0
            }}
            {{ total += $3; bases++ }}
            END {{ if (NR) emit_mean() }}
        ' > {output.depth:q}
        """

checkpoint maxbin:
    input:
        contigs="spades_output/contigs.fasta",
        abund="abundance_data.tsv"
    output:
        bins=directory("maxbin_output")
    log:
        "logs/maxbin.log"
    threads: 8
    shell:
        """
        mkdir -p {output.bins:q}
        run_MaxBin.pl -thread {threads} -contig {input.contigs:q} -out {output.bins:q}/bin -abund {input.abund:q} > {log:q} 2>&1
        """

rule bins:
    input:
        bin_fastas

rule busco:
    input:
        busco_bin
    output:
        run=directory(run_path),
        summary=summary_path,
        metrics=summary_path.replace(".txt", ".json")
    params:
        outdir="busco_output/{lineage}/bin.{binid}"
    wildcard_constraints:
        lineage="|".join(lineages)
    threads: 8
    log:
        "logs/busco/bin.{binid}.{lineage}.log"
    shell:
        r"""
        # Serialize first-time downloads because BUSCO updates a shared catalogue.
        dataset=busco_downloads/lineages/{wildcards.lineage}/dataset.cfg
        (
            flock 9
            if [[ ! -s "$dataset" ]]; then
                busco --download {wildcards.lineage} --opt-out-run-stats
            fi
        ) 9>logs/busco/download.lock > {log:q} 2>&1
        busco -i {input:q} -l {wildcards.lineage} -o run --out_path {params.outdir:q} \
            -m genome -c {threads} --offline --opt-out-run-stats >> {log:q} 2>&1
        cp {output.run:q}/run_{wildcards.lineage}/short_summary.txt {output.summary:q}
        cp {output.run:q}/run_{wildcards.lineage}/short_summary.json {output.metrics:q}
        """


rule reference_busco:
    input:
        protein=lambda wc: references[wc.taxon],
        summaries=lambda wc: expand(summary_path, binid=bin_ids(), lineage=tree_lineage)
    output:
        run=directory("reference_busco/{taxon}/run")
    params:
        outdir="reference_busco/{taxon}"
    threads: 8
    log:
        "logs/reference_busco/{taxon}.log"
    shell:
        "busco -i {input.protein:q} -l {tree_lineage} -m proteins -o run --offline "
        "--out_path {params.outdir:q} -c {threads} --opt-out-run-stats > {log:q} 2>&1"


def tree_bins(wildcards):
    available = bin_ids()
    selected = config.get("tree_bins") or available
    if not set(selected).issubset(available) or len(set(selected)) != len(selected):
        raise ValueError(f"tree_bins must contain distinct IDs from {available}")
    if len(selected) + len(references) < 4:
        raise ValueError("Provide at least four taxa in total (selected bins plus reference proteomes).")
    return expand(run_path, binid=selected, lineage=tree_lineage)


rule align_bins:
    input:
        bins=tree_bins,
        refs=expand("reference_busco/{taxon}/run", taxon=references),
        program="scripts/align_markers.py"
    output:
        alignment="aligned_bins.fasta",
        partitions="phylogeny/partitions.nex",
        loci=directory("phylogeny/loci")
    params:
        occupancy=config.get("marker_occupancy", 0.5),
        warn_below=config.get("warn_below_loci", 3)
    threads: 4
    log:
        "logs/align_markers.log"
    shell:
        "python {input.program:q} --bins {input.bins:q} --references {input.refs:q} "
        "--lineage {tree_lineage} --threads {threads} --alignment {output.alignment:q} "
        "--marker-occupancy {params.occupancy:q} --warn-below-loci {params.warn_below:q} "
        "--partitions {output.partitions:q} --loci {output.loci:q} > {log:q} 2>&1 "
        "|| {{ tail -n 10 {log:q} >&2; exit 1; }}\n"
        "grep '^WARNING:' {log:q} >&2 || true"


rule phylogenomics:
    input:
        alignment=rules.align_bins.output.alignment,
        partitions=rules.align_bins.output.partitions
    output:
        "super_tree_output.tre"
    threads: 4
    log:
        "logs/iqtree.log"
    shell:
        r"""
        iqtree3 -s {input.alignment:q} -p {input.partitions:q} -m LG+G4 -B 1000 \
            -seed 42 -nt {threads} -pre phylogeny/iqtree -redo > {log:q} 2>&1
        cp phylogeny/iqtree.treefile {output:q}
        """


rule gene_trees:
    input:
        loci=rules.align_bins.output.loci
    output:
        trees="phylogeny/gene_trees.nwk"
    log:
        "logs/gene_trees.log"
    shell:
        r"""
        mkdir -p phylogeny/genes
        : > {output.trees:q}
        for locus in {input.loci:q}/*.faa; do
            # ASTRAL needs quartets. Smaller loci still contribute to the supermatrix.
            if [[ $(grep -c '^>' "$locus") -lt 4 ]]; then
                echo "Skipping $locus: fewer than four taxa" >> {log:q}
                continue
            fi
            prefix="phylogeny/genes/$(basename "$locus" .faa)"
            iqtree3 -s "$locus" -m LG -nt 1 -seed 42 -pre "$prefix" -redo >> {log:q} 2>&1
            cat "$prefix.treefile" >> {output.trees:q}
        done
        if [[ ! -s {output.trees:q} ]]; then
            echo 'No loci with four or more taxa for ASTRAL.' >&2
            exit 1
        fi
        """


rule astral:
    input:
        trees=rules.gene_trees.output.trees,
        jar=astral_jar
    output:
        "phylogeny/astral.tre"
    log:
        "logs/astral.log"
    shell:
        "java -jar {input.jar:q} -i {input.trees:q} -o {output:q} > {log:q} 2>&1"


checkpoint report:
    input:
        summaries=busco_summaries,
        metrics=lambda wc: [Path(p).with_suffix(".json").as_posix() for p in busco_summaries(wc)],
        bins=bin_fastas
    output:
        report="report/summary_report.md",
        table="report/busco.tsv"
    run:
        sections = ["# ParaMAG — BUSCO", f"MaxBin bins: {len(input.bins)}", "[TSV](busco.tsv)"]
        columns = ["Bin", "Lineage", "Complete", "Single", "Duplicated", "Fragmented", "Missing", "Total"]
        table = [" | ".join(columns), " | ".join(["---"] * len(columns))]
        with open(output.table, "w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(columns)
            for metric in input.metrics:
                path = Path(metric)
                dataset = path.stem.removeprefix("short_summary.specific.")
                result = json.loads(path.read_text())["results"]
                row = [path.parent.name, dataset, result["Complete BUSCOs"], result["Single copy BUSCOs"],
                       result["Multi copy BUSCOs"], result["Fragmented BUSCOs"], result["Missing BUSCOs"],
                       result["n_markers"]]
                writer.writerow(row)
                table.append(" | ".join(map(str, row)))
        sections.append("\n".join(table))
        for summary in input.summaries:
            path = Path(summary)
            sections.extend([f"## {path.parent.name} — {path.stem.removeprefix('short_summary.specific.')}", "```text", path.read_text().strip(), "```"])
        sections.extend([
            "## Optional phylogeny",
            "This report precedes tree inference. For runs with references, check "
            "`logs/align_markers.log` for locus counts. After a successful run, see "
            "`super_tree_output.tre` and, if ASTRAL was enabled, "
            "`phylogeny/gene_trees.nwk` and `phylogeny/astral.tre`."
        ])
        Path(output.report).write_text("\n\n".join(sections) + "\n", encoding="utf-8")
