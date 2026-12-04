library(vroom)
library(tidyverse)
library(conflicted)
library(ieugwasr)
library(TwoSampleMR)

# Set to own file path
working_dir <- "working_dir"

# Harmonise cluster-trait allele coding against the EA instruments

load(file.path(working_dir, "pwc_results/clustering/cluster_df_chrpos_intersect.rda"))

# OR traits (anxiety, ADHD) -> log odds
cluster_df <- cluster_df %>%
  mutate(effect_type = if_else(exposure %in% c("anxiety", "adhd"), "or", "beta"),
         beta.exposure = as.numeric(beta.exposure),
         beta.exposure = if_else(effect_type == "or", log(beta.exposure), beta.exposure)) %>%
  filter(!exposure %in% c("ocd", "asd"))   # low-powered traits

save(cluster_df, file = file.path(working_dir, "pwc_results/clustering/cluster_df_chrpos_intersect.rda"))

# Harmonise each trait against the EA instruments
harmonise_with_ea <- function(traits){
  load(file.path(working_dir, "pwc_results/clustering/ea_instruments_intersect.rda"))
  load(file.path(working_dir, "pwc_results/clustering/cluster_df_chrpos_intersect.rda"))

  save_path <- file.path(working_dir, "pwc_results/clustering/cluster_df_chrpos_intersect_harmonised.rda")

  ea_instruments_intersect <- ea_instruments_intersect %>%
    mutate(SNP = paste0(chr.exposure, ":", pos.exposure))

  cluster_df_original <- cluster_df %>%
    set_names(~ gsub("exposure", "outcome", .))

  results_df <- NULL
  if (file.exists(save_path)) {
    load(save_path)
    results_df <- cluster_df
  }

  for(i in traits){
    trait_gwas <- cluster_df_original %>% filter(outcome == i) %>%
      mutate(SNP = paste0(chr.outcome, ":", pos.outcome),
             id.outcome = paste0("id.", outcome),
             eaf.outcome = NA)   # placeholder required by harmonise_data

    harmonised_snps <- harmonise_data(ea_instruments_intersect, trait_gwas) %>%
      select(SNP, chr.outcome, pos.outcome, beta.outcome, se.outcome, pval.outcome,
             samplesize.outcome, effect_allele.outcome, other_allele.outcome, outcome)

    results_df <- bind_rows(results_df, harmonised_snps)
    cluster_df <- results_df
    save(cluster_df, file = save_path)

    message("Processed ", i, " with ", nrow(harmonised_snps), " harmonised SNPs.")
    rm(harmonised_snps)
    gc()
  }
}

harmonise_with_ea(list(
  "adhd", "age_first_birth", "age_first_sex", "menarche", "menopause", "age_smok_int",
  "agreeableness", "alzheimers", "anorexia", "anxiety", "bip", "birth_weight", "bmi",
  "cannabis", "chronotype", "cigs_per_day", "cog_perf", "conscientiousness", "drinks_per_wk",
  "ever_smoker", "executive_function", "extraversion", "height", "individual_income",
  "insomnia", "iq", "loneliness", "longevity", "mdd", "neighbourhood_deprivation",
  "neuroticism", "number_ever_born", "number_sexual_partners", "occupational_income",
  "openness", "reaction_time", "risk_tolerance", "scz", "self_rated_health", "smok_cess",
  "speeding_propensity", "subj_wellbeing", "tiredness"
))

# Rename columns for 6_pre_clustering.R
load(file.path(working_dir, "pwc_results/clustering/cluster_df_chrpos_intersect_harmonised.rda"))

cluster_df <- cluster_df %>%
  set_names(~ gsub("outcome", "exposure", .)) %>%
  rename(trait = exposure, rsid = SNP, chr = chr.exposure, beta = beta.exposure,
         pos = pos.exposure, se = se.exposure, p = pval.exposure, n = samplesize.exposure,
         a1 = effect_allele.exposure, a2 = other_allele.exposure)

save(cluster_df, file = file.path(working_dir, "pwc_results/clustering/cluster_df_chrpos_intersect_harmonised.rda"))
