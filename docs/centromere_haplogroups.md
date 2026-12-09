# Centromere Haplogroups

## Centromeres and aHOR arrays

Human centromeres consist largely of alpha satellite DNA: monomers of about 171 bp arranged into chromosome-specific higher-order repeat (HOR) arrays. The active array of each centromere (aHOR array) is associated with CENP-A and kinetochore formation.

Long-read assemblies have shown that aHOR arrays vary substantially between individuals in length, HOR organization, orientation, and inserted sequences. An assembled aHOR array with its flanking regions is called an aHOR haplotype (aHOR-hap).

<div align="center">
  <img src="../image/centromere_structure_overview.png" alt="Active alpha satellite HOR arrays and structural diversity among centromere haplotypes" width="600">
  <p><em>An aHOR-hap is the aHOR array and its flanking regions. aHOR-haps vary in size, HOR pattern, and structural variants.</em></p>
</div>

## Rare k-mers

aHOR arrays are repetitive and often megabases long, so variants are hard to define against a single reference genome. ascairn instead uses rare k-mers: short sequences that occur infrequently within aHOR-haps. They often reflect substitutions or short indels inherited along centromere lineages, so the pattern of many rare k-mers shows how aHOR-haps are related.

<div align="center">
  <img src="../image/rare_kmer_evolution.png" alt="Rare k-mer evolution in active alpha satellite HOR haplotypes" width="750">
</div>

## Centromere haplogroups

A centromere haplogroup (aHOR-HG) is a group of aHOR-haps of one chromosome that share similar rare k-mer profiles. Haplogroups often correspond to evolutionarily related centromere lineages. They are defined on the reference panel, which was built from public long-read assemblies (HPRC, HGSVC, T2T Consortium) and is distributed through the [ascairn_resource repository](https://github.com/friend1ws/ascairn_resource).

<div align="center">
  <img src="../image/categorization_overview.png" alt="Rare k-mer based classification of centromere haplotypes" width="750">
</div>

Haplogroups are chromosome-specific: a chromosome 1 haplogroup and a chromosome 19 haplogroup describe different centromeres and should not be read as one genome-wide ancestry label.

Although haplogroups are defined only from k-mer profiles, many of them correspond to structural features. Examples from the ascairn study:

### Structural variants

- chromosome 1 (D1Z7): haplogroups with a large inversion
- chromosome 19 (D19Z3): haplogroups with an insertion of inactive alpha satellite HOR sequence

<div align="center">
  <img src="../image/Figure2AB.png" alt="Chromosome 1 D1Z7 and chromosome 19 D19Z3 rare k-mer heatmaps and haplogroup structures" width="900">
  <p><em>Rare k-mer profiles of chromosome 1 (D1Z7) and chromosome 19 (D19Z3) aHOR-haps, grouped by haplogroup, with the structure of each aHOR-hap alongside.</em></p>
</div>

### HOR patterns

- chromosome 17 (D17Z1): a 13-mer HOR versus two distinct 16-mer HORs
- chromosome 7 (D7Z1): an atypical 12-mer HOR (C7-aHOR-HG 4) in a 6-mer-dominant array
- chromosome 11 (D11Z1): an atypical 6-mer HOR (C11-aHOR-HGs 6 and 7) in a 5-mer-dominant array

<div align="center">
  <img src="../image/FigureS2D.png" alt="HOR monomer composition profiles across chromosomes" width="900">
  <p><em>HOR monomer composition along aHOR-haps. Each row is one aHOR-hap, colored by HOR monomer type.</em></p>
</div>

## In the ascairn output

- `Cluster_1` and `Cluster_2` are the haplogroups of the two haplotypes. Male chrX and chrY have a single haplotype.
- `Haplotype_1` and `Haplotype_2` are the proxy aHOR-haps: the panel haplotypes whose rare k-mer profiles best explain the reads.
