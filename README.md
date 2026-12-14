# umicons

Snakemake workflow that turns UMI-tagged paired-end FASTQs into **molecule-level (consensus) reads** with [fgbio](https://github.com/fulcrumgenomics/fgbio), and measures **target depth before and after UMI collapsing** (mean, median, quartiles, % of target at given depths) with [mosdepth](https://github.com/brentp/mosdepth).

It is not tied to one capture kit: the library label, UMI layout (read structure), target BED and reference are all set by you.

## Workflow

```mermaid
flowchart TD
  A[FASTQ R1 and R2] -->|FastqToBam| B[unmapped.bam, UMIs in RX]
  B -->|bwa mem: alignment 1| C[bwa.bam]
  B -->|ZipperBams| D[zipped.bam]
  C --> D
  D -->|SortBam TemplateCoordinate| E[tcsorted.bam]
  E -->|GroupReadsByUmi| F[grouped.bam]
  F -->|CallMolecularConsensusReads| G[consensus.unmapped.bam]
  G -->|bwa mem: alignment 2| H[consensus.bwa.bam]
  G -->|ZipperBams| I[consensus.zipped.bam]
  H --> I
  I -->|FilterConsensusReads| J[consensus.final.bam]
  C -->|sort + index| K[bwa.sorted.bam]
  K -->|mosdepth| L[depth BEFORE UMI collapsing]
  J -->|mosdepth| M[depth AFTER UMI collapsing]
```

Why two alignments? Alignment 1 gives the raw reads a position so reads from the same molecule can be grouped by position and UMI. Consensus reads are new reads without positions, so they are aligned again (alignment 2). `ZipperBams` copies the tags (UMI, consensus information) that are lost when a BAM is converted to FASTQ.

## Quick start

```bash
git clone https://github.com/beyza-kurtoglu/umicons.git
cd umicons
# 1. edit config/config.yaml  (reference, library, read structure, target BED)
# 2. edit config/samples.tsv  (one row per sample)
snakemake -n                          # dry run
snakemake --cores 8 --use-conda       # run
```

Requirements: [Snakemake](https://snakemake.readthedocs.io) 7 or newer, and either conda/mamba (`--use-conda` installs fgbio, bwa, samtools and mosdepth from `envs/umi.yaml`) or an environment that already has them. Run without `--use-conda` in that case. Intermediate BAMs are deleted automatically; keep them with `--notemp`.

## Inputs

### `config/samples.tsv` (tab-separated)

| Column | Required | Meaning |
|---|---|---|
| `sample` | yes | sample name (no dots, slashes or spaces) |
| `fq1`, `fq2` | yes | paired-end FASTQ files |
| `fq3` | no | extra FASTQ if the UMI is in a separate file (then give three read structures) |
| `library` | no | library label for this sample (default: `library` in the config) |
| `read_structures` | no | space-separated read structures for this sample, one per FASTQ (default: config) |
| `target_bed` | no | target BED for this sample (default: `target_bed` in the config) |

Empty cells use the config default, so one run can mix kits, UMI layouts and panels.

## Filtering Parameters

The stringency of the results is controlled by two parameters: the minimum mapping quality (MQ) and the minimum read support required to build a UMI consensus. Both are configurable, so each laboratory can tune them to its own procedures, validation data, and sensitivity requirements.

### Mapping Quality (MQ)

Reads with a mapping quality below the chosen threshold are excluded.

| MQ | Stringency | Characteristics |
|----|------------|-----------------|
| 20 | Permissive | Retains more reads and maximizes sensitivity, with a higher risk of false positives, particularly in repetitive or low-complexity regions. |
| 30 | Balanced | Suitable for most routine analyses. |
| 40 | Strict | Retains only confidently aligned reads and maximizes specificity, at the cost of potentially missing some true variants. |

### Minimum Reads

Specified as three values, `<total> <better strand> <worse strand>`, which define the minimum read support needed to accept a UMI consensus.

| Setting | Requirement | Stringency |
|---------|-------------|------------|
| `1 1 0` | A single read is sufficient; duplex support is not required. | Most permissive |
| `2 2 0` | At least two reads; single-strand support is sufficient. | Moderate |
| `2 1 1` | At least two reads, with at least one from each strand (duplex support required). | Strict |
| `3 2 1` | Higher read support together with duplex support. | Very strict |

Higher thresholds reduce false positives but may also remove true low-frequency signal, especially in samples with limited input or low coverage. In other words, stricter settings favor specificity, while more permissive settings favor sensitivity.

### Configuration

All parameters are defined in `config.yaml`, the same file in which the paths to the reference genome, the BED file, and other inputs are specified.

- **Mapping quality:** set `min_map_q` and `mapq` to the desired MQ value (20, 30, or 40).
- **Minimum reads:** set `consensus_min_reads` and `min_reads` to the desired read-support values (for example, `1 1 0` or `2 2 0`).

In addition, the selected mapping quality must be specified in the `group_umis` rule of the `Snakefile`. Please ensure that this value is consistent with the one set in `config.yaml`.

### Using a different library / kit

1. Set `library` to any label you like (it is written to the BAM read group and to the output tables).
2. Set `read_structures` to match your kit's read layout, one entry per FASTQ. The layout differs between kits: check the kit manual and the fgbio [Read Structures](https://github.com/fulcrumgenomics/fgbio/wiki/Read-Structures) page. Examples of the syntax: `3M2S+T` (3 bp UMI, 2 bp skipped, then template), `12M+T` (12 bp UMI, then template), `8M` for a FASTQ that holds only a UMI.
3. Set `group_umis.edits` to the number of UMI mismatches you want to tolerate (1 is a common choice for UMIs of about 9 bp or longer).
4. Check `results/<sample>/qc/<sample>.family_size.txt` before raising `filter.min_reads`.

### Target BED (optional)

- Provide it in the config (all samples) or per sample in `samples.tsv`.
- Contig names are matched to the reference automatically (`chr1` and `1` are treated as the same, and so are `chrM`/`M`/`MT`). For other naming schemes, e.g. `chr1` in the BED but RefSeq accessions (`NC_000001.11`) in the reference, give a two-column map in `contig_map`. `resources/chr_map.tsv` is a ready-made map for GRCh38 RefSeq.
- BED lines on contigs that cannot be matched are dropped, and the log tells you how many. If nothing matches, the run stops with an explanation.
- The BED must be from the same genome build as the reference. The workflow warns if regions extend beyond the end of their contig, which is the usual sign of a build mismatch.
- **No BED**: leave `target_bed` empty and depth is computed over the whole genome (contigs of at least `whole_genome_min_contig_length`). This is slow and large for WGS; use a BED when you have one.

## Outputs (`results/`)

| Path | Content |
|---|---|
| `coverage_summary.tsv` | one row per sample: mean and median depth before and after UMI collapsing, and the fold change |
| `coverage_details.tsv` | one row per sample and kind (`before_umi`, `after_umi`): mean, Q1, median, Q3, % of target at each threshold |
| `<sample>/bam/<sample>.consensus.final.bam` | filtered, sorted, indexed consensus reads |
| `<sample>/bam/<sample>.bwa.sorted.bam` | aligned reads before UMI collapsing |
| `<sample>/qc/<sample>.family_size.txt` | UMI family size histogram |
| `<sample>/coverage/` | raw mosdepth files |
| `logs/` | one log per step |

### Reading the before/after numbers

- **Before** counts every aligned read, PCR duplicates included. **After** counts one read per original molecule. Both come from the same reads, so *after* is lower than *before*.
- `mean_fold` is roughly the average number of reads per molecule. A value near 1 means little duplication; a high value means the library was sequenced much deeper than its complexity.
- Compare the mean with the median. If the mean is far above the median, a few regions are very deep and most of the target has less depth than the mean suggests.
- A low *after* depth is the real limit for detecting low-frequency variants, not the *before* depth.

### How the median is calculated

mosdepth has no median in its summary, so it is read from `region.dist.txt`. Each `total` line there says what fraction of target bases has depth at or above a value. The median (Q2) is the highest depth at which at least 50% of the target is still covered; Q1 and Q3 use 75% and 25%. mosdepth rounds these fractions to 2 decimals, so the quartiles are accurate to about 1% of the distribution.

## Limitations

- Paired-end data only; one FASTQ pair per sample (merge lanes first).
- Paths to the reference and FASTQ files must not contain spaces or special characters such as parentheses.
- Single-strand and duplex UMIs are both supported and chosen with `group_umis.strategy`. `Identity`, `Edit` and `Adjacency` use `CallMolecularConsensusReads`; `Paired` (duplex) uses `CallDuplexConsensusReads`. Duplex needs a UMI on both reads, so the `RX` tag has the form `ACG-TTA`.
- A duplex consensus needs reads from both strands of the same molecule, so depth after UMI collapsing is lower than with single-strand UMIs. Set `consensus_min_reads` and `filter.min_reads` for duplex (for example `"3 1 1"`) after checking `qc/<sample>.family_size.txt`.
- Variant calling is not included; the workflow stops at consensus BAMs and depth.
- If fgbio reports a missing sequence dictionary, create it: `samtools dict reference.fna -o reference.dict`.

## Data privacy

FASTQ and BAM files from patients are sensitive data. `.gitignore` excludes them; do not commit sequencing data, and check sample names and paths before publishing.

## Credits

Built on fgbio, bwa, samtools, mosdepth and Snakemake; please cite them if you use this workflow.

## License

This project is licensed under the MIT License. See the [LICENSE](LICENSE) file for details.
