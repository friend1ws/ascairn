# Applications

ascairn enables centromere haplogroup analysis in short-read whole-genome sequencing datasets. This makes it possible to study centromere variation in cohorts where complete long-read centromere assemblies are unavailable.

## Population-scale centromere variation

One major use case is population-scale analysis. By applying ascairn to short-read WGS data, each individual can be assigned chromosome-specific centromere haplogroups. These assignments can then be summarized as haplogroup allele frequencies across populations.

In the ascairn study, this approach was applied to large public WGS cohorts, including the 1000 Genomes Project and the Human Genome Diversity Project. The resulting haplogroup frequencies showed substantial population structure. Many centromere haplogroups were enriched in specific populations or superpopulations, and African populations showed particularly high haplogroup diversity, consistent with broader patterns of human genetic diversity.

<div align="center">
  <img src="../image/c19_ahor_hg2_3_population.png" alt="Population distribution of chromosome 19 aHOR-HG 2 and 3" width="850">
</div>

This example shows the population distribution of chromosome 19 haplogroups associated with an inactive alpha satellite HOR insertion. It illustrates how ascairn assignments can be summarized across cohorts to study population-specific centromere lineages.

## Interpreting population results

Population-level haplogroup frequencies should be interpreted as variation at individual centromeres, not as genome-wide ancestry inference. A sample has separate haplogroup assignments for each chromosome. Aggregating those assignments across chromosomes can reveal broad population structure, but the primary unit of analysis remains the chromosome-specific centromere haplogroup.

Haplogroup distributions can also highlight centromere lineages associated with shared structural features. For example, haplogroups carrying related structural variants may show different frequencies across populations, suggesting lineage diversification and population history within centromeric regions.

## Cancer and structural rearrangement analysis

ascairn can also be used in disease cohorts when short-read tumor and matched normal data are available. In the ascairn study, normal samples from oligodendroglioma cases with 1p/19q co-deletion were typed to infer chromosome 1 and chromosome 19 centromere haplogroups and proxy haplotypes. Rare k-mers specific to the two inferred proxy haplotypes were then used to track allele-specific copy-number shifts in tumor data.

This analysis helped map rearrangement breakpoints to active alpha satellite HOR arrays and linked centromere haplotype structure to rearrangement susceptibility.

The per-marker tumor/normal comparison on the proxy haplotypes is available as the `somatic_cna` command. See the [somatic CNA tutorial](somatic_cna_tutorial.md) for a complete tumor/normal walkthrough on the HG008 cell line.

## Centromere size estimation

ascairn reports a proxy aHOR-hap for each of the two haplotypes of a sample, together with its size in the reference panel (`Contig_len_1` and `Contig_len_2` in `*.cen_type.txt`). These sizes can be used to estimate the aHOR-hap size for both haplotypes of a diploid genome from short-read data.

The figure below compares the size of each proxy aHOR-hap with the true size of the corresponding aHOR-hap. It is based on a leave-one-individual-out cross-validation (both aHOR-haps of an individual were removed from the panel before typing that individual) of 280 individuals, using GRCh38-aligned data without downsampling and the `ascairn_HPRCv2_HGSVCp3_2026` panel (beta) from the [ascairn_resource repository](https://github.com/friend1ws/ascairn_resource).

<div align="center">
  <img src="../image/contig_len_pred_plot.HPRCv2_HGSVCp3_2026.hg38.v040.png" alt="Proxy versus true aHOR-hap size for each chromosome" width="850">
</div>

Proxy and true sizes are positively correlated on every chromosome (Pearson's r = 0.46–0.84, median 0.68). Point color shows the cosine distance between the rare k-mer profiles of the proxy and true aHOR-haps. Agreement is closer when the proxy is similar to the true aHOR-hap: for comparisons with a cosine distance of 0.3 or less (75% of all comparisons), the median r is 0.85. The proxy size is therefore an approximation whose quality depends on how well the reference panel represents the sample's haplotypes.

## Practical use cases

ascairn is useful when you want to:

- compare centromere haplogroup profiles across many short-read WGS samples,
- summarize chromosome-specific centromere variation across populations,
- select proxy centromere haplotypes from a reference panel,
- estimate the aHOR-hap size of both haplotypes from the proxy haplotypes,
- investigate whether centromere haplogroups or proxy haplotypes are associated with downstream biological or clinical phenotypes.

ascairn is not a replacement for long-read centromere assembly. Instead, it provides a scalable way to project short-read samples onto a reference panel of assembled centromere haplotypes.
