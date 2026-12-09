# Centromere Haplogroups

## Centromeres and aHOR arrays

Human centromeres consist largely of alpha satellite DNA: monomers of about 171 bp arranged into chromosome-specific higher-order repeat (HOR) arrays. The active array of each centromere (aHOR array) is associated with CENP-A and kinetochore formation.

Long-read assemblies have shown that aHOR arrays vary substantially between individuals in length, HOR organization, orientation, and inserted sequences. An assembled aHOR array with its flanking regions is called an aHOR haplotype (aHOR-hap).

<div align="center">
  <img src="../image/centromere_structure_overview.png" alt="Active alpha satellite HOR arrays and structural diversity among centromere haplotypes" width="600">
  <p><em>An aHOR-hap is the aHOR array and its flanking regions. aHOR-haps vary in size, HOR pattern, and structural variants.</em></p>
</div>

## Rare k-mers

Although aHOR arrays are highly homogeneous, they carry subtle sequence variations inherited from common ancestral haplotypes. Because aHOR arrays vary greatly in size, it is difficult to define sequence variants on a common reference sequence, so ascairn takes an alignment-free approach based on rare k-mers: short subsequences that occur only infrequently within aHOR arrays. Rare k-mers likely reflect small sequence variations such as single-nucleotide substitutions or short indels. They can be thought of as "centromere SNPs" that mark centromere lineages ([Shiraishi et al., Cell, 2026](https://doi.org/10.1016/j.cell.2026.08.053)), and they can be observed in short reads.

<div align="center">
  <img src="../image/rare_kmer_evolution.png" alt="Rare k-mer evolution in active alpha satellite HOR haplotypes" width="750">
</div>

## Centromere haplogroups

A centromere haplogroup (aHOR-HG) is a group of aHOR-haps of one chromosome that share similar rare k-mer profiles. Haplogroups often correspond to evolutionarily related centromere lineages. They are defined on the reference panel, which was built from public long-read assemblies (HPRC, HGSVC, T2T Consortium) and is distributed through the [ascairn_resource repository](https://github.com/friend1ws/ascairn_resource).

<div align="center">
  <img src="../image/categorization_overview.png" alt="Rare k-mer based classification of centromere haplotypes" width="750">
</div>

Haplogroups are chromosome-specific: a chromosome 1 haplogroup and a chromosome 19 haplogroup describe different centromeres and should not be read as one genome-wide ancestry label.

Although haplogroups are defined only from k-mer profiles, many of them correspond to structural features. Examples from the ascairn study are listed below; names such as D1Z7 are the locus names of the aHOR arrays.

### Structural variants

- D1Z7 (chromosome 1): haplogroups with a large inversion
- D19Z3 (chromosome 19): haplogroups with an insertion of inactive alpha satellite HOR sequence

<div align="center">
  <img src="../image/Figure2AB.png" alt="D1Z7 (chromosome 1) and D19Z3 (chromosome 19) rare k-mer heatmaps and haplogroup structures" width="900">
  <p><em>Rare k-mer profiles of D1Z7 (chromosome 1) and D19Z3 (chromosome 19) aHOR-haps, grouped by haplogroup, with the structure of each aHOR-hap alongside.</em></p>
</div>

### HOR patterns

- D17Z1 (chromosome 17): a 13-mer HOR versus two distinct 16-mer HORs
- D7Z1 (chromosome 7): an atypical 12-mer HOR (C7-aHOR-HG 4) in a 6-mer-dominant array
- D11Z1 (chromosome 11): an atypical 6-mer HOR (C11-aHOR-HGs 6 and 7) in a 5-mer-dominant array

<div align="center">
  <img src="../image/FigureS2D.png" alt="HOR monomer composition profiles across chromosomes" width="900">
  <p><em>HOR monomer composition along aHOR-haps. Each row is one aHOR-hap, colored by HOR monomer type.</em></p>
</div>
