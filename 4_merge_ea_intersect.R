library(vroom)
library(tidyverse)
library(conflicted)
library(data.table)
library(ieugwasr)
library(TwoSampleMR)
library(purrr)

# Set to own file path
working_dir <- "working_dir"
data_dir    <- "data_dir"

# Select EA instruments (intersection of EA + cluster-trait GWAS) and build the cluster-trait matrix

qc_done <- file.path(data_dir, "qc_done/")

extract_ids <- function(file_path) {
  vroom(file_path, col_names = TRUE, show_col_types = FALSE, progress = FALSE,
        col_select = c("chr.exposure", "pos.exposure")) %>%
    mutate(id = paste0(chr.exposure, ":", pos.exposure)) %>%
    pull(id)
}

filepaths <- list.files(path = qc_done, full.names = TRUE)

all_snps <- list()
for (i in seq_along(filepaths)) {
  all_snps[[i]] <- extract_ids(filepaths[i])
  message("PROCESSED: ", basename(filepaths[i]), " with ", length(all_snps[[i]]), " SNPs")
}
names(all_snps) <- basename(filepaths)

common_snps <- Reduce(intersect, all_snps)

# EA instruments: genome-wide significant + LD-clumped
ea_gwas <- vroom(paste0(qc_done, "ea4_okbay_2022_2smr.txt"), col_names = T)

ea_gwas_intersect <- as.data.frame(common_snps) %>%
  separate_wider_delim(common_snps, names = c("chr.exposure", "pos.exposure"), delim = ":", cols_remove = T) %>%
  mutate(across(c(chr.exposure, pos.exposure), as.numeric)) %>%
  inner_join(ea_gwas, by = c("chr.exposure", "pos.exposure"))

ea_instruments_intersect <- ea_gwas_intersect %>%
  subset(pval.exposure < 5e-8) %>%
  clump_data(clump_r2 = 0.001, clump_kb = 10000)

save(ea_instruments_intersect, file = file.path(working_dir, "pwc_results/clustering/ea_instruments_intersect.rda"))

# Match each trait GWAS to the EA instruments on chr:pos
merge_ea_by_chrpos_intersect <- function(filenames){
  save_path <- file.path(working_dir, "pwc_results/clustering/cluster_df_chrpos_intersect.rda")

  load(file.path(working_dir, "pwc_results/clustering/ea_instruments_intersect.rda"))
  ea_instruments_intersect <- ea_instruments_intersect %>% select(chr.exposure, pos.exposure)

  for(i in filenames){
    in_filepath <- paste0(file.path(data_dir, "qc_done/"), i)

    trait_gwas <- vroom(in_filepath, col_names = T, show_col_types = F, progress = F,
                        col_select = c("SNP", "chr.exposure", "pos.exposure", "beta.exposure", "se.exposure",
                                       "pval.exposure", "samplesize.exposure", "effect_allele.exposure",
                                       "other_allele.exposure", "exposure"))

    trait_gwas$chr.exposure <- as.numeric(trait_gwas$chr.exposure)
    trait_gwas$pos.exposure <- as.numeric(trait_gwas$pos.exposure)

    trait_gwas <- inner_join(trait_gwas, ea_instruments_intersect, by = c("chr.exposure", "pos.exposure"))

    if (file.exists(save_path)) {
      load(save_path)
      cluster_df <- bind_rows(cluster_df, trait_gwas)
    } else {
      cluster_df <- trait_gwas
    }

    save(cluster_df, file = save_path)
    message("Processed ", i, " with ", nrow(trait_gwas), " matched rows.")

    rm(trait_gwas)
    gc()
  }
}

merge_ea_by_chrpos_intersect(list(
  "adhd_demontis_2023_2smr.txt",
  "age_first_birth_mills_2021_2smr.txt",
  "age_first_sex_mills_2021_2smr.txt",
  "age_menarche_kentistou_2024_2smr.txt",
  "age_menopause_ruth_2022_2smr.txt",
  "age_smok_int_saunders_2022_grch37.txt",
  "agreeableness_gupta_2024_2smr.txt",
  "alzheimers_bellenguez_2022_grch37.txt",
  "anorexia_watson_2019_2smr.txt",
  "anxiety_li_2024_2smr.txt",
  "bip_mullins_2021_2smr.txt",
  "birth_weight_horikoshi_2016_2smr.txt",
  "bmi_yengo_2018_2smr.txt",
  "cannabis_levey_2023_2smr.txt",
  "chronotype_watanabe_2019_2smr.txt",
  "cigs_per_day_saunders_2022_grch37.txt",
  "cog_perf_lee_2018_2smr.txt",
  "conscientiousness_gupta_2024_2smr.txt",
  "drnks_per_wk_saunders_2022_grch37.txt",
  "ever_smoker_saunders_2022_grch37.txt",
  "executive_function_hatoum_2022_2smr.txt",
  "extraversion_gupta_2024_2smr.txt",
  "height_yengo_2022_2smr.txt",
  "individual_income_kweon_2025_2smr.txt",
  "insomnia_jansen_2019_2smr.txt",
  "iq_savage_2018_2smr.txt",
  "loneliness_abdellaoui_2019_grch37.txt",
  "longevity_timmers_2019_2smr.txt",
  "mdd_mcintosh_2025_2smr.txt",
  "neighbourhood_deprivation_marchi_2024_2smr.txt",
  "neuroticism_gupta_2024_2smr.txt",
  "number_ever_born_mathieson_2022_2smr.txt",
  "number_sexual_partners_linner_2019_2smr.txt",
  "occupational_income_kweon_2025_2smr.txt",
  "openness_gupta_2024_2smr.txt",
  "reaction_time_hatoum_2022_2smr.txt",
  "risk_tolerance_linner_2019_grch37.txt",
  "schizophrenia_trubestkoy_2022_2smr.txt",
  "self_rated_health_harris_2017_2smr.txt",
  "smok_cess_saunders_2022_grch37.txt",
  "speeding_propensity_linner_2019_2smr.txt",
  "subj_wellbeing_okbay_2016_2smr.txt",
  "tiredness_deary_2018_2smr.txt"
))
