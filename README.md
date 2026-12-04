## Scripts
Analysis scripts for *"The causal effect of education on mental health is largely driven by shared genetic liability"*.

Using PheWAS-based clustering of Mendelian randomization instruments (PWC-MR), genetic instruments for educational attainment (EA4) are partitioned into clusters by their genetic associations across a range of pre-selected behavioural and health traits. Each cluster's causal effect on neuropsychiatric outcomes is estimated, with tests for effect heterogeneity, reverse causation, and applicability in within-sib datasets.

## Pipeline (run order)

1. `1_ldsc.sh` — LDSC SNP heritability and genetic correlations with EA.
2. `2_qc_2smr.R` — QC/format exposure and outcome GWAS to TwoSampleMR format.
3. `3_liftover.R` — build harmonisation to GRCh37 (MungeSumstats).
4. `4_merge_ea_intersect.R` — select EA instruments and build the cluster-trait matrix.
5. `5_harmonise_allele_coding.R` — harmonise cluster-trait allele coding against EA.
6. `6_pre_clustering.R` — build the SNP × trait effect matrices.
7. `33_clustering_all_indices.R` — k-means clustering (gap = main; AIC/BIC/CH/silhouette).
8. `26_harmonise_snps_sens.R` — harmonise outcomes against EA instruments and standardise.
9. `34_pwc_mr_all_indices.R` — per-cluster PWC-MR and univariate MR.
10. `38_steiger_filtering.R` — Steiger filtering and jackknife sensitivity analyses.
11. `39_ws_jackknife_difference.R` — within-sibship vs population comparison.

## Data

`data/` holds the EA instruments and their gap-statistic cluster membership (the clustering used in the paper), ready to join into a cluster-labelled instrument set for MR. See [`data/README.md`](data/README.md).
