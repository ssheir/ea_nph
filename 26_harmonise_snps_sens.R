library(TwoSampleMR)
library(dplyr)
library(purrr)
library(vroom)
library(tidyverse)

# Set to own file path
working_dir <- "working_dir"
data_dir    <- "data_dir"

# Harmonise outcomes against the EA instruments (with gap cluster labels), then standardise
load(file.path(working_dir, "pwc_results/results_cluster/all_fit_cluster_info_sens.RData"))
load(file.path(working_dir, "pwc_results/clustering/ea_instruments_intersect.rda"))

harmonise_with_clust <- function(outcome_filename) {
  filepath <- file.path(data_dir, "mr_outcomes/")

  outcome_gwas <- vroom(paste0(filepath, outcome_filename), col_names = T, show_col_types = F, progress = F) %>%
    dplyr::filter(!is.na(beta.outcome), !is.na(se.outcome), !is.na(pval.outcome))

  harmonised_all <- tibble()

  for (j in seq_along(clusters_id_gs_sens)) {
    ea_clust <- ea_instruments_intersect %>%
      mutate(id = paste0(chr.exposure, ":", pos.exposure)) %>%
      filter(id %in% clusters_id_gs_sens[[j]]) %>%
      mutate(cluster = j) %>%
      select(-id)

    harmonised_data_clust <- harmonise_data(ea_clust, outcome_gwas) %>%
      mutate(cluster = j)

    harmonised_all <- bind_rows(harmonised_all, harmonised_data_clust)
  }

  return(harmonised_all)
}

outcome_files <- c(
  # Neuropsychiatric outcomes
  "adhd_demontis_2023_2smr.txt",
  "alzheimers_ead_2026_grch37.txt",        # 2026 EAD consensus AD (primary `alz` downstream)
  "alzheimers_bellenguez_2022_grch37.txt", # old Bellenguez AD, relabelled `alz_gwax` in script 34
  "anorexia_watson_2019_2smr.txt",
  "anxiety_li_2024_2smr.txt",
  "asd_grove_2019_2smr.txt",
  "aud_sanchez_2019_2smr.txt",
  "bip_mullins_2021_2smr.txt",
  "cigs_per_day_saunders_2022_grch37.txt",
  "cud_johnson_2020_2smr.txt",
  "depression_symptoms_gilchrist_2025_2smr.txt",
  "drinks_per_wk_saunders_2022_grch37.txt",
  "mdd_mcintosh_2025_2smr.txt",
  "neuroticism_gupta_2024_2smr.txt",
  "ptsd_nievergelt_2024_2smr.txt",
  "schizophrenia_trubestkoy_2022_2smr.txt",
  "subj_wellbeing_okbay_2016_2smr.txt",
  "sud_hatoum_2023_2smr.txt",
  "hoarding_strom_2022_2smr.txt",
  "ocd_strom_2025_2smr.txt",
  "ts_yu_2018_2smr.txt",
  "acd_megavcid_2024_2smr.txt",

  # Within-sibship outcomes
  "depressive_symptoms_howe_2022.txt",
  "neuroticism_howe_2022.txt",
  "drinks_per_wk_howe_2022.txt",
  "cigs_per_day_howe_2022.txt",

  # Controls
  "myopia_jiang_2021_2smr.txt",
  "occupational_income_kweon_2025_2smr.txt",
  "eczema_pasanen_2024_grch37.txt",
  "right_handed_jiang_2021_2smr.tsv"
)

harmonised_list_sens <- map(outcome_files, harmonise_with_clust) %>%
  set_names(outcome_files)

save(harmonised_list_sens, file = file.path(working_dir, "pwc_results/results_mr/harmonised_outcome_dfs_sens.rda"))

# Standardise outcome SNP effects (z-score)
harmonised_list_std_sens <- map(harmonised_list_sens, function(outc_std) {
  Z <- outc_std$beta.outcome / outc_std$se.outcome
  denom <- sqrt(outc_std$samplesize.outcome + Z^2)
  outc_std$beta.outcome <- Z / denom
  outc_std$se.outcome   <- 1 / denom
  outc_std
})

save(harmonised_list_std_sens, file = file.path(working_dir, "pwc_results/results_mr/harmonised_outcome_dfs_std_sens.rda"))
