<div align="center">
  <img src="https://raw.githubusercontent.com/friend1ws/ascairn/main/image/karamatsu_cairn.png" alt="Cairn at Mt. Karamatsu" width="250">
  <p>Maruyama cairn at Mt. Karamatsu</p>
</div>

# ascairn

[![PyPI version](https://img.shields.io/pypi/v/ascairn.svg)](https://pypi.org/project/ascairn/)
[![License: GPL v3](https://img.shields.io/badge/License-GPL%20v3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
![CI](https://github.com/friend1ws/ascairn/actions/workflows/python-test.yml/badge.svg)

`ascairn` (alpha-satellite cairn) characterizes human centromeres from short-read whole-genome sequencing data. It works even at 1x coverage.

For each chromosome, ascairn reports:

- the pair of centromere haplogroups (aHOR-HGs), and
- the pair of closest centromere haplotypes (proxy aHOR-haps) from a reference panel of assembled centromeres.

It does this by counting rare k-mers in the reads aligned to centromeres. The input is a BAM or CRAM file aligned to GRCh38 (hg38) or T2T-CHM13 (chm13). The method is described in [Shiraishi et al., Cell, 2026](https://doi.org/10.1016/j.cell.2026.08.053).

## Background

The active alpha satellite HOR array (aHOR array) of each centromere varies widely among individuals, but it is too long and repetitive to analyze directly with short reads. ascairn instead counts rare k-mers from a reference panel of assembled centromere haplotypes (aHOR-haps) in the reads, and uses a probabilistic model to find the most likely pair of haplogroups (aHOR-HGs) and proxy aHOR-haps for each chromosome.

<div align="center">
  <img src="https://raw.githubusercontent.com/friend1ws/ascairn/main/image/ascairn_workflow.png" alt="Overview of the ascairn workflow" width="600">
</div>

The results depend on sequencing depth, alignment quality, and whether the reference panel contains aHOR-haps related to those of the sample.

- [Centromere haplogroups](docs/centromere_haplogroups.md): what aHOR-haps and aHOR-HGs are
- [Applications](docs/applications.md): population analysis, cancer rearrangements, and centromere size estimation

## Prerequisites

### Software
- [samtools](https://github.com/samtools/samtools)
- [Jellyfish](https://github.com/gmarcais/Jellyfish)
- [mosdepth](https://github.com/brentp/mosdepth)

### Python packages
- click
- scipy
- polars
- numpy
- matplotlib (optional; required only for the `somatic_cna` plot)

## Installation

1. Install the prerequisite software and make sure it is on your `PATH`.

2. Install `ascairn` from PyPI:
```bash
pip install ascairn
```
   For the `somatic_cna` plot, install `ascairn[plot]` instead. To install from source, clone this repository and run `pip install -e .`.

3. Download the reference data:
```bash
git clone https://github.com/friend1ws/ascairn_resource.git
```
   Each directory under `ascairn_resource/resource/panel/` is a reference panel; pass one to `--resource_dir`. The examples below use the stable panel, `ascairn_paper_2025`, and assume `ascairn_resource/` is in the current directory. File formats are described in the [ascairn_resource README](https://github.com/friend1ws/ascairn_resource).

## Quick Start

This example types NA12877 from the 1000 Genomes Project, whose GRCh38-aligned CRAM is public.

### 1. Run `type_all`

`type_all` runs all steps (`check_depth`, `kmer_count`, `cen_type`) for chr1–22, chrX, and chrY (males only):

```bash
ascairn type_all \
    s3://1000genomes/1000G_2504_high_coverage/additional_698_related/data/ERR3989340/NA12877.final.cram \
    -o output/NA12877 \
    --resource_dir ascairn_resource/resource/panel/ascairn_paper_2025 \
    --reference hg38 \
    -t 8
```

The input can be an `s3://` path, an `https://` URL, or a local file. Reading from S3 or HTTPS requires samtools built with S3/libcurl support. To use a local copy instead, download the CRAM and its index, and pass the local path:

```bash
wget ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR398/ERR3989340/NA12877.final.cram -P seq_data/
wget ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR398/ERR3989340/NA12877.final.cram.crai -P seq_data/
```

If the reference of a CRAM cannot be resolved from its header (for example, on a node without network access), add `-r /path/to/GRCh38.fasta`.

### 2. Check the results

The main output is `output/NA12877.cen_type_all.txt`, with one row per chromosome (tab-separated; aligned here for readability):

```
Chr    Cluster_1  Cluster_2  Haplotype_1  Haplotype_2  Contig_len_1  Contig_len_2
chr1   4          9          HG01106.h1   HG02300.h2   5262756       3467892
...
chr22  9          9          HG00268.h2   HG00732.h2   2445757       2463156
chrX   3          NA         NA12329.h1   NA           4467852       NA
```

- `Cluster_1` and `Cluster_2` are the aHOR-HGs of the two haplotypes.
- `Haplotype_1` and `Haplotype_2` are the proxy aHOR-haps, and `Contig_len_1` and `Contig_len_2` are their sizes in bp.
- NA12877 is male, so chrX and chrY have a single haplotype.

To see what an aHOR-HG looks like, open `cluster_summary/chr{N}_marker_heatmap.pdf` and `cluster_summary/chr{N}_HOR_cluster_summary.txt` in the `ascairn_paper_2025` panel directory. They show the haplotypes that belong to each aHOR-HG and their HOR composition.

### CHM13-aligned data

Use `--reference chm13`. For example, with NA12878 from the DDBJ mirror:

```bash
ascairn type_all \
    https://ddbj.nig.ac.jp/public/public-human-genomes/CHM13/1000Genomes/CRAM/NA12878/NA12878.cram \
    -o output/NA12878 \
    --resource_dir ascairn_resource/resource/panel/ascairn_paper_2025 \
    --reference chm13 \
    -t 8
```

## Commands

### `type_all`

Runs the full workflow (`check_depth` → `kmer_count` → `cen_type` for all chromosomes) in a single command. Automatically determines biological sex and applies single-haplotype mode for chrX and chrY in males.

| Option | Description | Required |
|--------|-------------|----------|
| `BAM_FILE` | Path to BAM or CRAM file (positional argument) | Yes |
| `-o` | Output path prefix | Yes |
| `--resource_dir` | Path to panel resource directory | Yes |
| `--reference` | Reference genome build (`hg38` or `chm13`) | Yes |
| `-r` / `--reference_fasta` | Reference fasta for CRAM input (passed to samtools/mosdepth) | No |
| `-t` | Number of threads | No (default: 8) |
| `--debug` | Keep the per-chromosome `cen_type` output files | No |

**Output files** (using `output/NA12877` as the output prefix): `output/NA12877.cen_type_all.txt` (main result), `output/NA12877.depth.txt`, and `output/NA12877.kmer_count.txt`. The per-chromosome `cen_type` output files (described below) are removed once their results are merged into `cen_type_all.txt`; pass `--debug` to keep them.

### Individual commands

The workflow consists of three commands that are normally run in order.
You can run them individually for more control.

### `check_depth`

Checks sequence coverage in a reference region (chr22 long arm) and determines biological sex by comparing chrX coverage.

```bash
ascairn check_depth \
    seq_data/NA12877.final.cram \
    -o output/NA12877.depth.txt \
    --baseline_region ascairn_resource/resource/common/chr22_long_arm_hg38.bed \
    --x_region ascairn_resource/resource/common/chrX_short_arm_hg38.bed \
    -t 8
```

**Output** (`output/NA12877.depth.txt`):
```
Coverage: 37.24
Baseline region file: ascairn_resource/resource/common/chr22_long_arm_hg38.bed
Sex: male
ChrX region file: ascairn_resource/resource/common/chrX_short_arm_hg38.bed
ChrX coverage: 18.0
```

### `kmer_count`

Extracts reads aligned to alpha satellite regions and counts occurrences of predefined rare k-mers.

```bash
ascairn kmer_count \
    seq_data/NA12877.final.cram \
    -o output/NA12877.kmer_count.txt \
    --kmer_file ascairn_resource/resource/panel/ascairn_paper_2025/rare_kmer_list.fa \
    --cen_region ascairn_resource/resource/common/cen_region_curated_margin_hg38.bed \
    -t 8
```

**Output** (`output/NA12877.kmer_count.txt`): a two-column TSV with k-mer sequences and their counts.

### `cen_type`

Identifies the most likely aHOR-HG pair and proxy aHOR-hap pair for one chromosome. Requires the depth file from `check_depth` output.

```bash
ascairn cen_type \
    output/NA12877.kmer_count.txt \
    -o output/NA12877.chr22 \
    --kmer_info ascairn_resource/resource/panel/ascairn_paper_2025/kmer_info/chr22.kmer_info.txt.gz \
    --hap_info ascairn_resource/resource/panel/ascairn_paper_2025/hap_info/chr22.hap_info.txt \
    --depth_file output/NA12877.depth.txt
```

For chrX and chrY in male samples, add the `--single_hap` option (`type_all` handles this automatically based on `check_depth` output).

For diploid chromosomes, the best haplotype pair is found by a beam search, which is much faster than testing every pair and gives a nearly identical result. Pass `--exhaustive` to test every pair instead (`type_all` always uses the beam search).

**Output files** (using `output/NA12877.chr22` as the output prefix):

| File | Description |
|------|-------------|
| `*.cen_type.txt` | Best aHOR-HG pair, proxy aHOR-hap pair, and hap_info annotations (e.g., Contig_len) |
| `*.cluster.hap_pair.txt` | Ranked cluster pairs with log-likelihoods. The first data row is the best pair. |
| `*.haplotype.hap_pair.txt` | Ranked haplotype pairs with log-likelihoods. The first data row is the best pair. |
| `*.cluster.marker_prob.txt` | Per-marker copy number probabilities used for cluster assignment |
| `*.haplotype.marker_prob.txt` | Per-marker copy number probabilities used for haplotype assignment |

### `somatic_cna`

Builds a per-marker somatic CNA table for one centromere by pairing tumor and normal rare k-mer counts on the proxy haplotypes inferred from the normal sample. Each marker that the normal `cen_type` confidently assigned to one proxy haplotype is placed at its position on that haplotype (from the panel `kmer_info`), and its tumor/normal count ratio is reported.

```bash
ascairn somatic_cna \
    --marker_prob normal.haplotype.marker_prob.txt \
    --normal_count normal.kmer_count.txt \
    --tumor_count tumor.kmer_count.txt \
    --kmer_info chr{N}.kmer_info.txt.gz \
    --hap_info chr{N}.hap_info.txt \
    -o output_prefix
```

**Output**: `<output_prefix>.somatic_cna.txt`, a TSV with columns `Marker`, `Hap_pos` (position on the proxy haplotype), `Haplotype` (1 or 2), `Normal_count`, `Tumor_count`, and `Ratio` (`Tumor_count / Normal_count`, or `NA` when `Normal_count` is 0). If matplotlib is installed (`pip install ascairn[plot]`), a per-bin ratio boxplot is also written to `<output_prefix>.somatic_cna.pdf`; `--hap_info` (optional) adds the aHOR-HG to the plot titles.

See the [somatic CNA tutorial](docs/somatic_cna_tutorial.md) for a complete tumor/normal walkthrough on the HG008 cell line.

## Output Format

### `cen_type_all.txt`

The main result file, written by `type_all`. See the example in [Quick Start](#2-check-the-results). Any extra columns in `hap_info.txt` are appended with `_1`/`_2` suffixes (e.g., `Contig_len_1`, `Contig_len_2`). For chrX and chrY in males, the `_2` columns are `NA`.

### Per-chromosome `cen_type.txt`

Each `cen_type` run produces a `*.cen_type.txt` file with the same columns as above (without the `Chr` column). The `cen_type_all.txt` file is the concatenation of these per-chromosome files. When run through `type_all`, the per-chromosome files are kept only with `--debug`.

### Cluster and haplotype pair files

These files (written by `cen_type`; kept by `type_all` only with `--debug`) list all candidate pairs ranked by log-likelihood (higher = better fit):

| Column | Description |
|--------|-------------|
| Cluster1 / Haplotype1 | First member of the pair |
| Cluster2 / Haplotype2 | Second member of the pair |
| Loglikelihood | Log-likelihood of the pair given the observed k-mer counts |

## Performance

We evaluated ascairn using leave-one-individual-out cross-validation on the reference panel: for each individual, both parental aHOR-haps were removed from the panel, and the resulting model was used to infer the haplogroup pair from the individual's short-read WGS data. To assess robustness to sequencing depth, each sample was downsampled to 1–30x coverage.

The figures below show haplogroup pair assignment accuracy for each chromosome at various downsampled coverages, for short-read WGS data aligned to GRCh38 (upper) and CHM13 v2.0 (lower):

**GRCh38-aligned data:**

<div align="center">
  <img src="https://raw.githubusercontent.com/friend1ws/ascairn/main/image/cluster_match.heatmap.labeled.hg38.v040.png" alt="Accuracy on GRCh38-aligned data" width="750">
</div>

**CHM13-aligned data:**

<div align="center">
  <img src="https://raw.githubusercontent.com/friend1ws/ascairn/main/image/cluster_match.heatmap.labeled.chm13.v040.png" alt="Accuracy on CHM13-aligned data" width="750">
</div>

Accuracy is generally high (>90%) for most chromosomes even at 1x coverage, with slightly better performance for GRCh38-aligned data compared to CHM13. The probabilistic model has since been refined beyond the original publication, further improving accuracy especially at low coverage. See [Shiraishi et al., Cell, 2026](https://doi.org/10.1016/j.cell.2026.08.053) for experimental details.

## Citation

Shiraishi Y, Ochi Y, Sugawa M, Sakamoto Y, Kimura K, Tsujimura T, Okada A, Okuda R, Namba S, Hori T, Kobayashi Y, Miyauchi T, Mateos RN, Suzuki H, Chiba K, Ito Y, Nakamura W, Ohka F, Motomura K, Yamamoto T, Kawai Y, Okada Y, Suzuki H, Fukagawa T, Kato M, Saito R, Garrison E, Logsdon GA, Ogawa S. Rare k-mers reveal centromere haplogroups underlying human diversity and cancer translocations. *Cell*. 2026. doi: [10.1016/j.cell.2026.08.053](https://doi.org/10.1016/j.cell.2026.08.053)
