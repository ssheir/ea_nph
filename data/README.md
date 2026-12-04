# EA instrument clusters

This directory contains two dataframes as used in the pipeline and can be used for your own MR analyses.

- **`ea_instruments_intersect.rda`** (`ea_instruments_intersect`) — the genetic instruments for
  educational attainment (EA4; Okbay et al. 2022): the SNPs shared between the EA4 GWAS and the
  cluster-trait GWAS (genome-wide significant and LD-clumped), in TwoSampleMR exposure format
  (`SNP`, `chr.exposure`, `pos.exposure`, alleles, `eaf.exposure`, `beta.exposure`, `se.exposure`,
  `pval.exposure`, `samplesize.exposure`).
- **`gap_clusters_snps.rda`** (`clusters_id_gs_sens`) — the cluster membership: a 7-element
  list of `"chr:pos"` SNP ids, one vector per cluster (sizes 42, 44, 45, 31, 40, 43, 24).

`clusters_id_gs_sens` is the k-means solution chosen by the **gap statistic (7 clusters)** — the
main clustering reported in the paper. It is produced in `33_clustering_all_indices.R`. EA4 instruments are clustered on the basis of their association with 41 cluster traits.

## Join for an MR-ready, cluster-labelled instrument set

Join the instruments to the cluster membership as in `26_harmonise_snps_sens.R` (lines 23–31):
filter `ea_instruments_intersect` to each cluster's `"chr:pos"` ids and attach a `cluster` label.
This yields a TwoSampleMR exposure data frame with a `cluster` column — harmonise against any
outcome GWAS with `harmonise_data()` and run MR per cluster (see `26` and `34`).

```r
load("ea_instruments_intersect.rda")
load("gap_clusters_snps.rda")
ea_instruments_intersect$id <- paste0(ea_instruments_intersect$chr.exposure, ":", ea_instruments_intersect$pos.exposure)
ea_instruments_intersect$cluster <- NA_integer_
for (j in seq_along(clusters_id_gs_sens))
  ea_instruments_intersect$cluster[ea_instruments_intersect$id %in% clusters_id_gs_sens[[j]]] <- j
# (the one instrument outside the 7 clusters is left as cluster = NA)
```
