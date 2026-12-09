# Applications

Examples of what ascairn can be used for in cohorts that have only short-read WGS data.

## Population-scale centromere variation

ascairn assigns centromere haplogroups to each individual, and these assignments can be summarized as haplogroup frequencies across populations. In the ascairn study, this was done for the 1000 Genomes Project and the Human Genome Diversity Project. Many haplogroups were enriched in specific populations or superpopulations, and African populations showed particularly high haplogroup diversity.

<div align="center">
  <img src="../image/c19_ahor_hg2_3_population.png" alt="Population distribution of chromosome 19 aHOR-HG 2 and 3" width="850">
  <p><em>Population distribution of the chromosome 19 haplogroups associated with an inactive alpha satellite HOR insertion.</em></p>
</div>

Haplogroups are assigned separately for each chromosome, so their frequencies describe variation at individual centromeres, not genome-wide ancestry.

## Cancer and structural rearrangement analysis

ascairn can also be used in disease cohorts when short-read tumor and matched normal data are available. In the ascairn study, normal samples from oligodendroglioma cases with 1p/19q co-deletion were typed to infer chromosome 1 and chromosome 19 centromere haplogroups and proxy haplotypes. Rare k-mers specific to the two inferred proxy haplotypes were then used to track allele-specific copy-number shifts in tumor data.

This analysis helped map rearrangement breakpoints to active alpha satellite HOR arrays and linked centromere haplotype structure to rearrangement susceptibility.

The per-marker tumor/normal comparison on the proxy haplotypes is available as the `somatic_cna` command. See the [somatic CNA tutorial](somatic_cna_tutorial.md) for a complete tumor/normal walkthrough on the HG008 cell line.

## Centromere size estimation

The sizes of the two proxy aHOR-haps (`Contig_len_1` and `Contig_len_2` in the output) can be used as estimates of the aHOR-hap sizes of the two haplotypes of a sample.

<div align="center">
  <img src="../image/contig_len_pred_plot.HPRCv2_HGSVCp3_2026.hg38.v040.png" alt="Proxy versus true aHOR-hap size for each chromosome" width="850">
  <p><em>Proxy versus true aHOR-hap size in leave-one-individual-out cross-validation (280 individuals; <code>ascairn_HPRCv2_HGSVCp3_2026</code> beta panel; GRCh38-aligned data without downsampling). Color shows the cosine distance between the rare k-mer profiles of the proxy and true aHOR-haps.</em></p>
</div>

Proxy and true sizes are correlated on every chromosome (Pearson's r = 0.46–0.84, median 0.68). The correlation is higher (median r = 0.85) when the proxy is close to the true aHOR-hap (cosine distance of 0.3 or less; 75% of comparisons), so the estimate is better when the panel contains a haplotype similar to that of the sample.
