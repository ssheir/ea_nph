# EA instrument clusters

`ea_instrument_clusters.tsv` — 269 genome-wide significant, LD-clumped genetic instruments for educational attainment (EA4; Okbay et al. 2022), each assigned to one of seven clusters from PheWAS-based k-means clustering (gap statistic) of genetic associations across 41 traits. Columns follow the TwoSampleMR exposure format, so the table can be used directly as exposure data for clustered MR.

| column | description |
|--------|-------------|
| `SNP` | rsID |
| `chr.exposure`, `pos.exposure` | chromosome and position (GRCh37) |
| `effect_allele.exposure`, `other_allele.exposure` | effect and other allele |
| `eaf.exposure` | effect allele frequency |
| `beta.exposure`, `se.exposure` | EA effect size and standard error |
| `pval.exposure` | EA p-value |
| `samplesize.exposure` | EA GWAS sample size |
| `exposure` | exposure label (`ea4`) |
| `cluster` | gap-statistic cluster (1–7) |

Cluster sizes: C1 = 42, C2 = 44, C3 = 45, C4 = 31, C5 = 40, C6 = 43, C7 = 24.

## Example: clustered MR in R

```r
library(TwoSampleMR)
exp <- read.delim("ea_instrument_clusters.tsv")

# harmonise against your outcome GWAS (outcome_dat in TwoSampleMR outcome format),
# then estimate the IVW effect within each cluster:
dat <- harmonise_data(exp, outcome_dat)
lapply(split(dat, dat$cluster), function(d) mr(d, method_list = "mr_ivw"))
```
