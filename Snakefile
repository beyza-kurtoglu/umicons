import os
import pandas as pd
import shlex
configfile: "config/config.yaml"

OUT = config["outdir"]
REF = config["ref"]
ENV = "envs/umi.yaml"
JAVA = f"-Xmx{config['java_mem']}"
TMP = config["tmp_dir"]
KINDS = ["before_umi", "after_umi"]
DUPLEX = config["group_umis"]["strategy"] == "Paired"
CONSENSUS_TOOL = "CallDuplexConsensusReads" if DUPLEX else "CallMolecularConsensusReads"

# ------------------------------------------------------------------ samples
samples = pd.read_csv(config["samples"], sep="\t", dtype=str, keep_default_na=False)
for col in ("sample", "fq1", "fq2"):
    if col not in samples.columns:
        raise ValueError(f"{config['samples']} needs a '{col}' column")
if samples["sample"].duplicated().any():
    raise ValueError("duplicated sample names in " + config["samples"])
if samples["sample"].str.contains(r"[./\s]").any():
    raise ValueError("sample names must not contain '.', '/' or spaces")
samples = samples.set_index("sample", drop=False)


def opt(sample, col, default=None):
    """Per-sample value from samples.tsv (optional column, empty cell = use the default)."""
    if col in samples.columns:
        value = samples.loc[sample, col].strip()
        if value:
            return value
    return default


def fq_for(sample):
    return [f for f in (opt(sample, "fq1"), opt(sample, "fq2"), opt(sample, "fq3")) if f]


def rs_for(sample):
    rs = opt(sample, "read_structures")
    return rs.split() if rs else list(config["read_structures"])


def lib_for(sample):
    return opt(sample, "library", config["library"])


def bed_for(sample):
    return opt(sample, "target_bed", config.get("target_bed") or None)


for s in samples.index:
    if not (opt(s, "fq1") and opt(s, "fq2")):
        raise ValueError(f"sample {s}: fq1 and fq2 are required (paired-end data only)")
    if len(fq_for(s)) != len(rs_for(s)):
        raise ValueError(
            f"sample {s}: {len(fq_for(s))} FASTQ files but {len(rs_for(s))} read structures; "
            "they must match (one read structure per FASTQ, in the same order)"
        )

# -------------------------------------------------------------------- paths
BWA_IDX = multiext(REF, ".amb", ".ann", ".bwt", ".pac", ".sa")
B = f"{OUT}/{{sample}}/bam/{{sample}}"
QC = f"{OUT}/{{sample}}/qc/{{sample}}"
COV = f"{OUT}/{{sample}}/coverage/{{sample}}.{{kind}}"
BED = f"{OUT}/resources/{{sample}}.targets.bed"

wildcard_constraints:
    sample="[^/.]+",
    kind="before_umi|after_umi",


rule all:
    input:
        f"{OUT}/coverage_summary.tsv",
        expand(f"{B}.consensus.final.bam", sample=samples.index),


# ---------------------------------------------------------------- resources
rule faidx_ref:
    input:
        REF,
    output:
        REF + ".fai",
    conda:
        ENV
    shell:
        "samtools faidx {input}"


rule bwa_index:
    input:
        REF,
    output:
        BWA_IDX,
    conda:
        ENV
    shell:
        "bwa index {input}"


rule prepare_bed:
    """Match the BED contig names to the reference, or use the whole genome if no BED is given."""
    input:
        fai=REF + ".fai",
        bed=lambda wc: bed_for(wc.sample) or [],
    output:
        BED,
    params:
        bed=lambda wc: f"--bed {shlex.quote(bed_for(wc.sample))}" if bed_for(wc.sample) else "",
        cmap=f"--map {shlex.quote(config['contig_map'])}" if config.get("contig_map") else "",
        minlen=config.get("whole_genome_min_contig_length", 5000000),
    conda:
        ENV
    log:
        f"{OUT}/logs/{{sample}}.prepare_bed.log",
    shell:
        "python {workflow.basedir}/scripts/prepare_bed.py --fai {input.fai} {params.bed} "
        "{params.cmap} --min-contig-length {params.minlen} --out {output} 2> {log}; "
        "cat {log} >&2; test -s {output}"


# ------------------------------------------------- UMI extraction (no alignment)
rule fastq_to_bam:
    input:
        fqs=lambda wc: fq_for(wc.sample),
    output:
        f"{B}.unmapped.bam",
    params:
        rs=lambda wc: " ".join(rs_for(wc.sample)),
        library=lambda wc: lib_for(wc.sample),
        platform=config.get("platform", "illumina"),
        java=JAVA,
        tmp=TMP,
    conda:
        ENV
    log:
        f"{OUT}/logs/{{sample}}.fastq_to_bam.log",
    shell:
        "mkdir -p {params.tmp} && "
        "fgbio {params.java} --tmp-dir {params.tmp} FastqToBam "
        "--input {input.fqs} "
        "--read-structures {params.rs} "
        "--sample {wildcards.sample} --library {params.library:q} --platform {params.platform} "
        "--output {output} 2> {log}"


# --------------------------------------- alignment 1: raw reads (needed for grouping)
rule align_reads:
    input:
        ubam=f"{B}.unmapped.bam",
        ref=REF,
        idx=BWA_IDX,
    output:
        temp(f"{B}.bwa.bam"),
    threads: 4
    conda:
        ENV
    log:
        f"{OUT}/logs/{{sample}}.align_reads.log",
    shell:
        "samtools fastq -@ 2 {input.ubam} "
        "| bwa mem -t {threads} -K 150000000 -Y -p {input.ref} - 2> {log} "
        "| samtools view -b -@ 2 -o {output} -"


rule zip_reads:
    """Copy UMI (RX) and other tags from the unmapped BAM onto the aligned reads."""
    input:
        mapped=f"{B}.bwa.bam",
        ubam=f"{B}.unmapped.bam",
        ref=REF,
        fai=REF + ".fai",
    output:
        temp(f"{B}.zipped.bam"),
    params:
        java=JAVA,
        tmp=TMP,
    conda:
        ENV
    log:
        f"{OUT}/logs/{{sample}}.zip_reads.log",
    shell:
        "fgbio {params.java} --tmp-dir {params.tmp} ZipperBams "
        "-i {input.mapped} --unmapped {input.ubam} --ref {input.ref} "
        "--tags-to-reverse Consensus --tags-to-revcomp Consensus "
        "-o {output} 2> {log}"


rule sort_template_coordinate:
    input:
        f"{B}.zipped.bam",
    output:
        temp(f"{B}.tcsorted.bam"),
    params:
        java=JAVA,
        tmp=TMP,
    conda:
        ENV
    log:
        f"{OUT}/logs/{{sample}}.sort_template_coordinate.log",
    shell:
        "fgbio {params.java} --tmp-dir {params.tmp} SortBam "
        "-i {input} -s TemplateCoordinate -o {output} 2> {log}"


# ------------------------------------------------------------ UMI consensus
rule group_umis:
    input:
        f"{B}.tcsorted.bam",
    output:
        bam=temp(f"{B}.grouped.bam"),
        fam=f"{QC}.family_size.txt",
    params:
        java=JAVA,
        strategy=config["group_umis"]["strategy"],
        edits=config["group_umis"]["edits"],
    conda:
        ENV
    log:
        f"{OUT}/logs/{{sample}}.group_umis.log",
    shell:
        "fgbio {params.java} GroupReadsByUmi -i {input} -o {output.bam} "
        "-s {params.strategy} -e {params.edits} -f {output.fam} 2> {log}"


rule call_consensus:
    input:
        f"{B}.grouped.bam",
    output:
        temp(f"{B}.consensus.unmapped.bam"),
    params:
        java=JAVA,
        tool=CONSENSUS_TOOL,
        min_reads=config["consensus_min_reads"],
    conda:
        ENV
    log:
        f"{OUT}/logs/{{sample}}.call_consensus.log",
    shell:
        "fgbio {params.java} {params.tool} "
        "-i {input} -o {output} -M {params.min_reads} 2> {log}"

# --------------------------------- alignment 2: consensus reads (they have no positions)
rule align_consensus:
    input:
        ubam=f"{B}.consensus.unmapped.bam",
        ref=REF,
        idx=BWA_IDX,
    output:
        temp(f"{B}.consensus.bwa.bam"),
    threads: 4
    conda:
        ENV
    log:
        f"{OUT}/logs/{{sample}}.align_consensus.log",
    shell:
        "samtools fastq -@ 2 {input.ubam} "
        "| bwa mem -t {threads} -K 150000000 -Y -p {input.ref} - 2> {log} "
        "| samtools view -b -@ 2 -o {output} -"


rule zip_consensus:
    input:
        mapped=f"{B}.consensus.bwa.bam",
        ubam=f"{B}.consensus.unmapped.bam",
        ref=REF,
        fai=REF + ".fai",
    output:
        temp(f"{B}.consensus.zipped.bam"),
    params:
        java=JAVA,
        tmp=TMP,
    conda:
        ENV
    log:
        f"{OUT}/logs/{{sample}}.zip_consensus.log",
    shell:
        "fgbio {params.java} --tmp-dir {params.tmp} ZipperBams "
        "-i {input.mapped} --unmapped {input.ubam} --ref {input.ref} "
        "--tags-to-reverse Consensus --tags-to-revcomp Consensus "
        "-o {output} 2> {log}"


rule filter_consensus:
    input:
        bam=f"{B}.consensus.zipped.bam",
        ref=REF,
    output:
        temp(f"{B}.consensus.filtered.bam"),
    params:
        java=JAVA,
        m=config["filter"]["min_reads"],
        q=config["filter"]["min_base_quality"],
        n=config["filter"]["max_no_call_fraction"],
    conda:
        ENV
    log:
        f"{OUT}/logs/{{sample}}.filter_consensus.log",
    shell:
        "fgbio {params.java} FilterConsensusReads -i {input.bam} -o {output} "
        "-r {input.ref} -M {params.m} -N {params.q} -n {params.n} 2> {log}"


rule sort_index_consensus:
    input:
        f"{B}.consensus.filtered.bam",
    output:
        bam=f"{B}.consensus.final.bam",
        bai=f"{B}.consensus.final.bam.bai",
    params:
        mem=config["samtools_sort_mem"],
    threads: 4
    conda:
        ENV
    shell:
        "samtools sort -@ {threads} -m {params.mem} -o {output.bam} {input} "
        "&& samtools index -@ {threads} {output.bam}"


rule sort_index_before_umi:
    """Aligned reads before UMI collapsing: the baseline for the before/after comparison."""
    input:
        f"{B}.bwa.bam",
    output:
        bam=f"{B}.bwa.sorted.bam",
        bai=f"{B}.bwa.sorted.bam.bai",
    params:
        mem=config["samtools_sort_mem"],
    threads: 4
    conda:
        ENV
    shell:
        "samtools sort -@ {threads} -m {params.mem} -o {output.bam} {input} "
        "&& samtools index -@ {threads} {output.bam}"


# ----------------------------------------------------------------- coverage
def cov_bam(wc):
    name = "bwa.sorted" if wc.kind == "before_umi" else "consensus.final"
    return f"{OUT}/{wc.sample}/bam/{wc.sample}.{name}.bam"


rule mosdepth:
    input:
        bam=cov_bam,
        bai=lambda wc: cov_bam(wc) + ".bai",
        bed=BED,
    output:
        summary=f"{COV}.mosdepth.summary.txt",
        regdist=f"{COV}.mosdepth.region.dist.txt",
        globdist=f"{COV}.mosdepth.global.dist.txt",
        regions=f"{COV}.regions.bed.gz",
        thresholds=f"{COV}.thresholds.bed.gz",
    params:
        prefix=lambda wc: f"{OUT}/{wc.sample}/coverage/{wc.sample}.{wc.kind}",
        mapq=config["mosdepth"]["mapq"],
        thr=config["mosdepth"]["thresholds"],
    threads: 4
    conda:
        ENV
    log:
        f"{OUT}/logs/{{sample}}.{{kind}}.mosdepth.log",
    shell:
        "mosdepth -t {threads} --by {input.bed} --no-per-base "
        "--mapq {params.mapq} --thresholds {params.thr} "
        "{params.prefix} {input.bam} 2> {log}"


rule coverage_stats:
    """Mean, quartiles, median and % of target at given depths, before vs after UMI collapsing."""
    input:
        expand(f"{COV}.mosdepth.summary.txt", kind=KINDS, allow_missing=True),
        expand(f"{COV}.mosdepth.region.dist.txt", kind=KINDS, allow_missing=True),
    output:
        long=f"{OUT}/{{sample}}/coverage/{{sample}}.coverage_stats.tsv",
        wide=f"{OUT}/{{sample}}/coverage/{{sample}}.before_after.tsv",
    params:
        thr=config["mosdepth"]["thresholds"],
        library=lambda wc: lib_for(wc.sample),
        targets=lambda wc: os.path.basename(bed_for(wc.sample)) if bed_for(wc.sample) else "whole_genome",
        before=lambda wc: f"{OUT}/{wc.sample}/coverage/{wc.sample}.before_umi",
        after=lambda wc: f"{OUT}/{wc.sample}/coverage/{wc.sample}.after_umi",
    conda:
        ENV
    shell:
        "python {workflow.basedir}/scripts/coverage_stats.py "
        "--sample {wildcards.sample} --library {params.library:q} --targets {params.targets:q} "
        "--thresholds {params.thr} --before {params.before} --after {params.after} "
        "--out {output.long} --out-wide {output.wide}"


rule coverage_summary:
    input:
        wide=expand(f"{OUT}/{{sample}}/coverage/{{sample}}.before_after.tsv", sample=samples.index),
        long=expand(f"{OUT}/{{sample}}/coverage/{{sample}}.coverage_stats.tsv", sample=samples.index),
    output:
        wide=f"{OUT}/coverage_summary.tsv",
        long=f"{OUT}/coverage_details.tsv",
    shell:
        "awk 'FNR==1 && NR!=1 {{next}} {{print}}' {input.wide} > {output.wide} && "
        "awk 'FNR==1 && NR!=1 {{next}} {{print}}' {input.long} > {output.long}"
