<div align="center">
  <img src="https://raw.githubusercontent.com/friend1ws/ascairn/main/image/karamatsu_cairn.png" alt="Cairn at Mt. Karamatsu" width="250">
  <p>Maruyama cairn at Mt. Karamatsu</p>
</div>

# ascairn

[![PyPI version](https://img.shields.io/pypi/v/ascairn.svg)](https://pypi.org/project/ascairn/)
[![License: GPL v3](https://img.shields.io/badge/License-GPL%20v3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
![CI](https://github.com/friend1ws/ascairn/actions/workflows/python-test.yml/badge.svg)

`ascairn` (alpha-satellite cairn) is software for estimating centromere variation from short-read sequencing data using rare k-mers within centromere sequences, even at coverage as low as 1x.
For each chromosome, ascairn identifies the most likely pair of active alpha satellite higher-order repeat (HOR) haplogroups and the nearest proxy haplotypes from a reference panel ([Shiraishi et al., Cell, 2026](https://doi.org/10.1016/j.cell.2026.08.053)).

ascairn accepts BAM/CRAM files aligned to either GRCh38 (hg38) or T2T-CHM13 (chm13). Centromere region BED files for each alignment reference are included in the resource repository.

## Background

Human centromeres are composed largely of chromosome-specific alpha satellite higher-order repeat (HOR) arrays. The active alpha satellite HOR arrays (aHOR arrays), which are associated with CENP-A and kinetochore formation, show extensive sequence and structural variation among individuals. Because aHOR arrays are long and highly repetitive, they have historically been difficult to analyze with conventional short-read sequencing.

<div align="center">
  <img src="https://raw.githubusercontent.com/friend1ws/ascairn/main/image/centromere_structure_overview.png" alt="Active alpha satellite HOR arrays and structural diversity among centromere haplotypes" width="600">
  <p><em>aHOR-haps comprise the aHOR array and flanking regions, and vary in size, KAS position, HOR pattern, and structural variants.</em></p>
</div>

Long-read assemblies have recently revealed many complete centromeric haplotypes. However, applying long-read sequencing to thousands of population-scale or clinical samples remains costly and often impractical. ascairn addresses this gap by using rare k-mers within centromeric alpha satellite arrays as short-read-detectable markers of centromere haplotype structure.

## What is a centromere haplogroup?

In ascairn, a centromere haplogroup is a chromosome-specific cluster of active alpha satellite HOR haplotypes (aHOR-haps) that share similar rare k-mer profiles, which serve as lineage-specific markers. These haplogroups are inferred from a reference panel of assembled aHOR-haps (the reference aHOR-hap panel) and often correspond to evolutionarily related centromere lineages with distinct structural features, such as differences in HOR organization, array size, or large structural variants.

Centromere haplogroups are assigned separately for each chromosome, describing variation at each individual centromere.

<div align="center">
  <img src="https://raw.githubusercontent.com/friend1ws/ascairn/main/image/categorization_overview.png" alt="Rare k-mer based classification of centromere haplotypes" width="750">
</div>

For more background, see [Centromere haplogroups](docs/centromere_haplogroups.md).

## What ascairn does

ascairn infers aHOR-HGs from short-read whole-genome sequencing data. It extracts reads aligned to centromeric alpha satellite regions, generates a predefined rare k-mer count profile, and uses a probabilistic model to identify the most likely aHOR-HG pair for each chromosome. It also reports the closest proxy aHOR-hap pair from the reference aHOR-hap panel.

The reference aHOR-hap panel was constructed in advance by extracting centromeric sequences from publicly available long-read assemblies (HPRC, HGSVC, T2T Consortium) and is distributed through the [ascairn_resource repository](https://github.com/friend1ws/ascairn_resource).

The main outputs are:

- the best-matching aHOR-HG (cluster) pair,
- the nearest proxy aHOR-hap pair,
- marker-level probability tables supporting the assignment (kept by `type_all` only with `--debug`).

ascairn does not assemble centromeres de novo. Its results depend on sequencing depth, read alignment quality, and the representation of related aHOR-haps in the supplied reference panel.

For more on the applications of ascairn, see [Applications](docs/applications.md).

<div align="center">
  <img src="https://raw.githubusercontent.com/friend1ws/ascairn/main/image/ascairn_workflow.png" alt="Overview of the ascairn framework" width="600">
  <p><em>Overview of the ascairn workflow. Short-read WGS data are processed to count rare k-mers in centromeric regions; a probabilistic model is then used to infer the most likely aHOR-HG pair and the nearest proxy aHOR-hap pair from the reference panel.</em></p>
</div>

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

1. Install prerequisite software and ensure they are accessible via your `PATH`.

2. Install `ascairn` from PyPI.
```bash
pip install ascairn
```

To also enable the `somatic_cna` plot, install with the `plot` extra:
```bash
pip install ascairn[plot]
```

Reading BAM/CRAM files directly from Amazon S3 or HTTPS URLs is handled by samtools, so it requires a samtools build with S3/libcurl support but no additional Python package.

Or, to install from source (for development):
```bash
git clone https://github.com/friend1ws/ascairn.git
cd ascairn
pip install -e .
```

3. Download [ascairn resource files](https://github.com/friend1ws/ascairn_resource).
This repository contains the reference data required by ascairn, including:
   - Rare k-mer list for alpha satellite sequences (`rare_kmer_list.fa`)
   - Centromere region BED files for hg38 and chm13
   - Per-chromosome k-mer information (`kmer_info/`)
   - Per-chromosome haplotype-to-cluster mapping (`hap_info/`)
   - Per-chromosome HOR cluster summaries (`cluster_summary/`)

```bash
git clone https://github.com/friend1ws/ascairn_resource.git
```

After installation, your directory structure should look like this:
```
ascairn/
ascairn_resource/
└── resource/
    ├── common/
    │   ├── cen_region_curated_margin_hg38.bed
    │   ├── cen_region_curated_margin_chm13.bed
    │   ├── chr22_long_arm_hg38.bed
    │   ├── chr22_long_arm_chm13.bed
    │   ├── chrX_short_arm_hg38.bed
    │   └── chrX_short_arm_chm13.bed
    └── panel/
        └── ascairn_paper_2025/
            ├── rare_kmer_list.fa
            ├── kmer_info/
            │   ├── chr1.kmer_info.txt.gz
            │   ├── ...
            │   └── chrY.kmer_info.txt.gz
            ├── hap_info/
            │   ├── chr1.hap_info.txt
            │   ├── ...
            │   └── chrY.hap_info.txt
            └── cluster_summary/
                ├── chr1_HOR_cluster_summary.txt
                ├── ...
                └── chrY_HOR_cluster_summary.txt
```

## Quick Start

### 1. Prepare the sequence data

We use NA12877 from the 1000 Genomes Project, whose GRCh38-aligned CRAM is publicly available on AWS S3 and FTP.

**Option 1: Direct S3 path (no download required)**

If samtools is properly installed with S3 support, ascairn can read CRAM files directly from S3 without downloading. The file is:
```
s3://1000genomes/1000G_2504_high_coverage/additional_698_related/data/ERR3989340/NA12877.final.cram
```

**Option 2: Download locally**

Either via AWS CLI (public access, no AWS credentials required):
```
aws s3 cp --no-sign-request s3://1000genomes/1000G_2504_high_coverage/additional_698_related/data/ERR3989340/NA12877.final.cram seq_data/
aws s3 cp --no-sign-request s3://1000genomes/1000G_2504_high_coverage/additional_698_related/data/ERR3989340/NA12877.final.cram.crai seq_data/
```

Or via FTP:
```
wget ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR398/ERR3989340/NA12877.final.cram -P seq_data/
wget ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR398/ERR3989340/NA12877.final.cram.crai -P seq_data/
```

### 2. Run the workflow

The simplest way to run ascairn is via `type_all`, which executes all steps (`check_depth`, `kmer_count`, `cen_type`) for chr1-22, chrX, and chrY (males only) in a single command.

**Using Option 1 (direct S3 path):**
```bash
ascairn type_all \
    s3://1000genomes/1000G_2504_high_coverage/additional_698_related/data/ERR3989340/NA12877.final.cram \
    -o output/NA12877 \
    --resource_dir ascairn_resource/resource/panel/ascairn_paper_2025 \
    --reference hg38 \
    -t 8
```

**Using Option 2 (downloaded CRAM):**
```bash
ascairn type_all \
    seq_data/NA12877.final.cram \
    -o output/NA12877 \
    --resource_dir ascairn_resource/resource/panel/ascairn_paper_2025 \
    --reference hg38 \
    -t 8
```

**CRAM with a local reference fasta:**

If the CRAM header's UR/MD5 cannot be resolved (network-isolated nodes, locally produced CRAMs, etc.), pass the reference fasta with `-r/--reference_fasta`. This is forwarded to samtools/mosdepth and works for `check_depth`, `kmer_count`, and `type_all`:

```bash
ascairn type_all \
    seq_data/NA12877.final.cram \
    -o output/NA12877 \
    --resource_dir ascairn_resource/resource/panel/ascairn_paper_2025 \
    --reference hg38 \
    -r /path/to/GRCh38.fasta \
    -t 8
```

### 3. Check the results

After successful execution, the main output file is:
```
output/NA12877.cen_type_all.txt
```

See [Output Format](#output-format) for how to interpret the results.

### Running with CHM13-aligned data

For users with CHM13-aligned data, here is an equivalent example using NA12878, whose CHM13-aligned CRAM is publicly available at the DDBJ mirror.

**Option 1: Direct HTTPS URL (no download required)**

If samtools is properly installed with libcurl support, ascairn can read CRAM files directly from HTTPS URLs:

```bash
ascairn type_all \
    https://ddbj.nig.ac.jp/public/public-human-genomes/CHM13/1000Genomes/CRAM/NA12878/NA12878.cram \
    -o output/NA12878 \
    --resource_dir ascairn_resource/resource/panel/ascairn_paper_2025 \
    --reference chm13 \
    -t 8
```

**Option 2: Download locally**

```
wget https://ddbj.nig.ac.jp/public/public-human-genomes/CHM13/1000Genomes/CRAM/NA12878/NA12878.cram -P seq_data/
wget https://ddbj.nig.ac.jp/public/public-human-genomes/CHM13/1000Genomes/CRAM/NA12878/NA12878.cram.crai -P seq_data/

ascairn type_all \
    seq_data/NA12878.cram \
    -o output/NA12878 \
    --resource_dir ascairn_resource/resource/panel/ascairn_paper_2025 \
    --reference chm13 \
    -t 8
```

The only differences from the GRCh38 workflow are (i) the input CRAM aligned to CHM13 and (ii) `--reference chm13` in the command.

## Commands

### `type_all`

Runs the full workflow (`check_depth` → `kmer_count` → `cen_type` for all chromosomes) in a single command. Automatically determines biological sex and applies single-haplotype mode for chrX and chrY in males.

```bash
ascairn type_all \
    seq_data/NA12877.final.cram \
    -o output/NA12877 \
    --resource_dir ascairn_resource/resource/panel/ascairn_paper_2025 \
    --reference hg38 \
    -t 8
```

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

Identifies the most likely centromere cluster pair and nearest haplotype pair for a given chromosome. Requires the depth file from `check_depth` output.

```bash
ascairn cen_type \
    output/NA12877.kmer_count.txt \
    -o output/NA12877.chr22 \
    --kmer_info ascairn_resource/resource/panel/ascairn_paper_2025/kmer_info/chr22.kmer_info.txt.gz \
    --hap_info ascairn_resource/resource/panel/ascairn_paper_2025/hap_info/chr22.hap_info.txt \
    --depth_file output/NA12877.depth.txt
```

For chrX and chrY in male samples, add the `--single_hap` option (`type_all` handles this automatically based on `check_depth` output).

**Output files** (using `output/NA12877.chr22` as the output prefix):

| File | Description |
|------|-------------|
| `*.cen_type.txt` | Best cluster pair, haplotype pair, and hap_info annotations (e.g., Contig_len) |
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

The main result file (generated by `type_all`) is a TSV with one row per chromosome:

| Column | Description |
|--------|-------------|
| Chr | Chromosome (chr1-chr22, chrX, chrY) |
| Cluster_1 | Best-matching cluster ID for the first allele |
| Cluster_2 | Best-matching cluster ID for the second allele |
| Haplotype_1 | Nearest haplotype ID for the first allele (e.g., `HG00268.h1`) |
| Haplotype_2 | Nearest haplotype ID for the second allele |
| *additional columns* | Any extra columns from `hap_info.txt` are automatically appended with `_1`/`_2` suffixes (e.g., `Contig_len_1`, `Contig_len_2`) |

For chrX and chrY in males, `_2` columns are `NA`.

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

## Notes

- **Haplotype-pair search**: For diploid chromosomes, the best haplotype pair is found using a beam search with multiple starting points by default, which is substantially faster than evaluating every pair. The result is nearly identical to the full exhaustive search. To force the full search, pass `--exhaustive` to `cen_type` (this flag is available on `cen_type` only; `type_all` always uses the default beam search).
- **chrY**: chrY is processed only for male samples (determined automatically by `check_depth` from the chrX coverage ratio).
- **Test data**: The Quick Start example uses NA12877 from the 1000 Genomes Project high-coverage dataset. This sample was chosen because it is publicly accessible via both AWS S3 and FTP, enabling reproducible testing without restricted data access.

## Citation

Shiraishi Y, Ochi Y, Sugawa M, Sakamoto Y, Kimura K, Tsujimura T, Okada A, Okuda R, Namba S, Hori T, Kobayashi Y, Miyauchi T, Mateos RN, Suzuki H, Chiba K, Ito Y, Nakamura W, Ohka F, Motomura K, Yamamoto T, Kawai Y, Okada Y, Suzuki H, Fukagawa T, Kato M, Saito R, Garrison E, Logsdon GA, Ogawa S. Rare k-mers reveal centromere haplogroups underlying human diversity and cancer translocations. *Cell*. 2026. doi: [10.1016/j.cell.2026.08.053](https://doi.org/10.1016/j.cell.2026.08.053)
