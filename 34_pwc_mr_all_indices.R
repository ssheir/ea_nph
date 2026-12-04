library(TwoSampleMR)
library(dplyr)
library(metafor)
library(conflicted)
library(vroom)
library(purrr)
library(stats)

# Set to own file path
working_dir <- "working_dir"
load(file.path(working_dir, "pwc_results/results_cluster/all_fit_cluster_info_sens.RData"))

run_pwc_mr_all_indices <- function(outcome_filename, outcome_name, clusters_id_df) {
  load(file.path(working_dir, "pwc_results/results_mr/harmonised_outcome_dfs_std_sens.rda"))

  k <- length(clusters_id_df)
  pwc_mr_results_df <- data.frame()

  for (i in 1:k) {
    harmonised_data_outcome <- harmonised_list_std_sens[[outcome_filename]] %>%
      mutate(id = paste0(chr.exposure, ":", pos.exposure))

    harmonised_data_clust <- harmonised_data_outcome[
      which(harmonised_data_outcome$id %in% clusters_id_df[[i]]), ] %>%
      mutate(cluster = i) %>%
      dplyr::select(-id)

    pwc_mr_result <- TwoSampleMR::mr(harmonised_data_clust, method_list = c("mr_ivw")) %>%
      mutate(cluster = i) %>%
      dplyr::select(outcome, method, nsnp, b, se, pval, cluster)

    pwc_mr_results_df <- bind_rows(pwc_mr_results_df, pwc_mr_result)
  }

  het <- rma.uni(yi = b, sei = se, method = "FE", data = pwc_mr_results_df)

  het_summary <- data.frame(
    outcome     = outcome_name,
    b_pooled    = as.numeric(het$b),
    se_pooled   = het$se,
    pval_pooled = het$pval,
    ci_lb       = het$ci.lb,
    ci_ub       = het$ci.ub,
    Q           = het$QE,
    Q_pval      = het$QEp,
    I2          = het$I2,
    H2          = het$H2,
    tau2        = het$tau2,
    k           = het$k
  )

  return(list(pwc_mr = pwc_mr_results_df, heterogeneity = het_summary))
}

outcomes <- tibble::tribble(
  ~name,                  ~filename,
  "acd",                  "acd_megavcid_2024_2smr.txt",
  "adhd",                 "adhd_demontis_2023_2smr.txt",
  "alz",                  "alzheimers_ead_2026_grch37.txt",        # 2026 EAD AD
  "alz_gwax",             "alzheimers_bellenguez_2022_grch37.txt", # old Bellenguez AD
  "anorexia",             "anorexia_watson_2019_2smr.txt",
  "anxiety",              "anxiety_li_2024_2smr.txt",
  "asd",                  "asd_grove_2019_2smr.txt",
  "aud",                  "aud_sanchez_2019_2smr.txt",
  "bip",                  "bip_mullins_2021_2smr.txt",
  "cigs",                 "cigs_per_day_saunders_2022_grch37.txt",
  "cud",                  "cud_johnson_2020_2smr.txt",
  "depressive",           "depression_symptoms_gilchrist_2025_2smr.txt",
  "drinks",               "drinks_per_wk_saunders_2022_grch37.txt",
  "hoarding",             "hoarding_strom_2022_2smr.txt",
  "mdd",                  "mdd_mcintosh_2025_2smr.txt",
  "neuroticism",          "neuroticism_gupta_2024_2smr.txt",
  "ocd",                  "ocd_strom_2025_2smr.txt",
  "ptsd",                 "ptsd_nievergelt_2024_2smr.txt",
  "scz",                  "schizophrenia_trubestkoy_2022_2smr.txt",
  "sud",                  "sud_hatoum_2023_2smr.txt",
  "swb",                  "subj_wellbeing_okbay_2016_2smr.txt",
  "ts",                   "ts_yu_2018_2smr.txt",
  # Within-sibship
  "depressive_ws",        "depressive_symptoms_howe_2022.txt",
  "neuroticism_ws",       "neuroticism_howe_2022.txt",
  "drinks_ws",            "drinks_per_wk_howe_2022.txt",
  "cigs_ws",              "cigs_per_day_howe_2022.txt",
  # Controls
  "myopia",               "myopia_jiang_2021_2smr.txt",
  "occ_inc",              "occupational_income_kweon_2025_2smr.txt",
  "eczema",               "eczema_pasanen_2024_grch37.txt",
  "right_handed",         "right_handed_jiang_2021_2smr.tsv"
)

# FDR over the 21 main NPD outcomes only (controls, within-sibship, Q-stats and GWAX uncorrected).
pos_controls_lab <- c("myopia", "occupational_income")
neg_controls_lab <- c("eczema", "right_handed")
ws_lab           <- c("depressive_symptoms_ws", "neuroticism_ws", "alcohol_consumption_ws", "cigs_per_day_ws")
apply_correction <- function(mr, het) {
  is_gwax <- mr$outcome == "alzheimers_gwax"
  is_neg  <- mr$outcome %in% neg_controls_lab
  is_pos  <- mr$outcome %in% pos_controls_lab
  is_ws   <- mr$outcome %in% ws_lab
  is_corr <- !(is_gwax | is_neg | is_pos | is_ws)
  n_corr  <- length(unique(mr$outcome[is_corr]))
  mr$family <- NA_character_; mr$p_bonf <- NA_real_; mr$p_fdr <- NA_real_
  mr$family[is_corr] <- "primary"
  mr$p_bonf[is_corr] <- pmin(mr$pval[is_corr] * n_corr, 1)
  mr$p_fdr[is_corr]  <- p.adjust(mr$pval[is_corr], method = "fdr")
  mr$family[is_neg]  <- "neg_control"
  mr$family[is_pos]  <- "pos_control"
  mr$family[is_ws]   <- "ws"
  mr$family[is_gwax] <- "gwax"
  het$p_fdr <- NULL
  list(mr = mr, het = het)
}

# AIC
all_results_aic <- purrr::map2(outcomes$filename, outcomes$name,
                               ~ run_pwc_mr_all_indices(.x, .y, clusters_id_aic)) %>%
  purrr::set_names(outcomes$name)
all_results_aic[["alz_gwax"]] <- NULL

het_summary_aic  <- purrr::map_dfr(all_results_aic, "heterogeneity")
mr_estimates_aic <- purrr::map_dfr(all_results_aic, "pwc_mr")

tmp <- apply_correction(mr_estimates_aic, het_summary_aic)
mr_estimates_aic <- tmp$mr; het_summary_aic <- tmp$het

save(all_results_aic, het_summary_aic, mr_estimates_aic, file = file.path(working_dir, "pwc_results/results_mr/aic_results.RData"))

# BIC
all_results_bic <- purrr::map2(outcomes$filename, outcomes$name,
                               ~ run_pwc_mr_all_indices(.x, .y, clusters_id_bic)) %>%
  purrr::set_names(outcomes$name)
all_results_bic[["alz_gwax"]] <- NULL

het_summary_bic  <- purrr::map_dfr(all_results_bic, "heterogeneity")
mr_estimates_bic <- purrr::map_dfr(all_results_bic, "pwc_mr")

save(all_results_bic, het_summary_bic, mr_estimates_bic, file = file.path(working_dir, "pwc_results/results_mr/bic_results.RData"))

# Gap statistic (main)
all_results_gap <- purrr::map2(outcomes$filename, outcomes$name,
                               ~ run_pwc_mr_all_indices(.x, .y, clusters_id_gs_sens)) %>%
  purrr::set_names(outcomes$name)
all_results_gap[["alz_gwax"]]$pwc_mr$outcome <- "alzheimers_gwax"

het_summary_gap  <- purrr::map_dfr(all_results_gap, "heterogeneity")
mr_estimates_gap <- purrr::map_dfr(all_results_gap, "pwc_mr")

tmp <- apply_correction(mr_estimates_gap, het_summary_gap)
mr_estimates_gap <- tmp$mr; het_summary_gap <- tmp$het

save(all_results_gap, het_summary_gap, mr_estimates_gap, file = file.path(working_dir, "pwc_results/results_mr/gap_results.RData"))

# CH / silhouette
all_results_ch <- purrr::map2(outcomes$filename, outcomes$name,
                              ~ run_pwc_mr_all_indices(.x, .y, clusters_id_ch)) %>%
  purrr::set_names(outcomes$name)
all_results_ch[["alz_gwax"]] <- NULL

het_summary_ch  <- purrr::map_dfr(all_results_ch, "heterogeneity")
mr_estimates_ch <- purrr::map_dfr(all_results_ch, "pwc_mr")

save(all_results_ch, het_summary_ch, mr_estimates_ch, file = file.path(working_dir, "pwc_results/results_mr/ch_results.Rdata"))

# Univariate estimator comparison (IVW + pleiotropy-robust)
load(file.path(working_dir, "pwc_results/results_mr/harmonised_outcome_dfs_std_sens.rda"))

all_univ_npd_results_std_sens <- purrr::map2_dfr(outcomes$filename, outcomes$name, function(f, nm) {
  TwoSampleMR::mr(harmonised_list_std_sens[[f]],
                  method_list = c("mr_egger_regression", "mr_grip",
                                  "mr_weighted_median", "mr_weighted_mode", "mr_ivw")) %>%
    dplyr::select(-id.exposure, -id.outcome) %>%
    mutate(outcome_name = nm)
})

drop_from_fdr <- c("alz_gwax", "myopia", "occ_inc", "eczema", "right_handed",
                   "depressive_ws", "neuroticism_ws", "drinks_ws", "cigs_ws")
is_main_ivw <- all_univ_npd_results_std_sens$method == "Inverse variance weighted" &
  !(all_univ_npd_results_std_sens$outcome_name %in% drop_from_fdr)
all_univ_npd_results_std_sens$p_fdr <- NA_real_
all_univ_npd_results_std_sens$p_fdr[is_main_ivw] <- p.adjust(all_univ_npd_results_std_sens$pval[is_main_ivw], method = "fdr")

save(all_univ_npd_results_std_sens, file = file.path(working_dir, "pwc_results/results_mr/univ_results_std_sens.rda"))
