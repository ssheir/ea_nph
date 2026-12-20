library(dplyr)
library(tidyr)
library(TwoSampleMR)
library(metafor)

# Set to own file path
working_dir <- "working_dir"

load(file.path(working_dir, "pwc_results/results_mr/harmonised_outcome_dfs_sens.rda"))
load(file.path(working_dir, "pwc_results/results_cluster/all_fit_cluster_info_sens.RData"))

# SNP id -> AIC cluster lookup
id_to_cluster_aic <- setNames(rep(seq_along(clusters_id_aic), lengths(clusters_id_aic)), unlist(clusters_id_aic))

# 21 main-analysis outcomes
main_outcome_files <- c(
  "acd_megavcid_2024_2smr.txt", "adhd_demontis_2023_2smr.txt", "alzheimers_ead_2026_grch37.txt",
  "anorexia_watson_2019_2smr.txt", "anxiety_li_2024_2smr.txt", "asd_grove_2019_2smr.txt",
  "aud_sanchez_2019_2smr.txt", "bip_mullins_2021_2smr.txt", "cigs_per_day_saunders_2022_grch37.txt",
  "cud_johnson_2020_2smr.txt", "depression_symptoms_gilchrist_2025_2smr.txt",
  "drinks_per_wk_saunders_2022_grch37.txt", "hoarding_strom_2022_2smr.txt", "mdd_mcintosh_2025_2smr.txt",
  "neuroticism_gupta_2024_2smr.txt", "ocd_strom_2025_2smr.txt", "ptsd_nievergelt_2024_2smr.txt",
  "schizophrenia_trubestkoy_2022_2smr.txt", "sud_hatoum_2023_2smr.txt",
  "subj_wellbeing_okbay_2016_2smr.txt", "ts_yu_2018_2smr.txt"
)

# Steiger filtering per outcome
results_steiger <- harmonised_list_sens[main_outcome_files] %>%
  purrr::map_dfr(~ .x %>%
    filter(mr_keep == TRUE) %>%
    steiger_filtering() %>%
    mutate(cluster_aic = id_to_cluster_aic[paste0(chr.exposure, ":", pos.exposure)]) %>%
    select(SNP, outcome, exposure, beta.exposure, se.exposure,
           beta.outcome, se.outcome, steiger_dir, steiger_pval,
           rsq.exposure, rsq.outcome, cluster, cluster_aic))

steiger_summary <- results_steiger %>%
  group_by(outcome) %>%
  summarise(n_snps = n(), pct_passed = round(100 * sum(steiger_dir == TRUE) / n_snps, 1)) %>%
  rename(Outcome = outcome, `N SNPs` = n_snps, `% Passing Steiger` = pct_passed)

save(results_steiger, steiger_summary, file = file.path(working_dir, "pwc_results/results_mr/steiger_filtering.rda"))

# Univariate EA -> outcome IVW, with and without the Steiger-flagged SNPs
estimate_mr_univ_ea <- function(outcome_filenames, steiger_filter = FALSE) {
  all_results <- data.frame()
  for (i in outcome_filenames) {
    harmonised_dat <- harmonised_list_sens[[i]] %>% filter(mr_keep == TRUE)
    if (steiger_filter) {
      flagged_snps <- results_steiger %>%
        filter(outcome == unique(harmonised_dat$outcome), steiger_dir == FALSE) %>% pull(SNP)
      harmonised_dat <- harmonised_dat %>% filter(!SNP %in% flagged_snps)
    }
    mr_result <- mr(harmonised_dat, method_list = "mr_ivw") %>% rename(n_sig = nsnp)
    all_results <- bind_rows(all_results, mr_result)
  }
  all_results
}

results_univ_unfiltered <- estimate_mr_univ_ea(main_outcome_files, steiger_filter = FALSE)
results_univ_steiger    <- estimate_mr_univ_ea(main_outcome_files, steiger_filter = TRUE)

save(results_univ_steiger, results_univ_unfiltered, file = file.path(working_dir, "pwc_results/results_mr/results_univ_steiger.RData"))

# Leave-one-SNP-out jackknife test of the unfiltered vs Steiger-filtered difference (univariate)
ivw_b_jk <- function(d) {
  if (nrow(d) < 2) return(NA_real_)
  mr_ivw(b_exp = d$beta.exposure, b_out = d$beta.outcome, se_exp = d$se.exposure, se_out = d$se.outcome)$b
}

jackknife_diff_univ_steiger <- function(fname) {
  dat <- harmonised_list_sens[[fname]] %>% filter(mr_keep == TRUE)
  outcome_name <- unique(dat$outcome)
  flagged <- results_steiger %>% filter(outcome == outcome_name, steiger_dir == FALSE) %>% pull(SNP)

  unf <- dat
  fil <- dat %>% filter(!SNP %in% flagged)
  b_unf <- ivw_b_jk(unf); b_fil <- ivw_b_jk(fil)
  diff_est <- b_unf - b_fil

  snps <- unf$SNP
  delta_jk <- vapply(snps, function(s)
    ivw_b_jk(unf %>% filter(SNP != s)) - ivw_b_jk(fil %>% filter(SNP != s)), numeric(1))
  delta_jk <- delta_jk[!is.na(delta_jk)]
  mu <- mean(delta_jk); M <- length(delta_jk)
  jk_se <- if (M > 1) sqrt((M - 1) / M * sum((delta_jk - mu)^2)) else NA_real_
  jk_p  <- if (!is.na(jk_se) && jk_se > 0) 2 * pnorm(-abs(diff_est / jk_se)) else NA_real_

  data.frame(outcome = outcome_name, n_snps = length(snps), n_flagged = length(flagged),
             b_unfilt = b_unf, b_filt = b_fil, diff = diff_est, jk_se = jk_se,
             jk_lower = diff_est - 1.96 * jk_se, jk_upper = diff_est + 1.96 * jk_se, jk_p = jk_p)
}

steiger_diff_jackknife <- purrr::map_dfr(main_outcome_files, jackknife_diff_univ_steiger) %>%
  mutate(sig = ifelse(!is.na(jk_p) & jk_p < 0.05, "Y", "N")) %>%
  arrange(is.na(jk_p), jk_p)

# Cluster-level jackknife
load(file.path(working_dir, "pwc_results/results_mr/harmonised_outcome_dfs_std_sens.rda"))

flagged_by_outcome <- results_steiger %>% filter(steiger_dir == FALSE) %>% { split(.$SNP, .$outcome) }

outcomes <- tibble::tribble(
  ~name,          ~filename,
  "acd",          "acd_megavcid_2024_2smr.txt",
  "adhd",         "adhd_demontis_2023_2smr.txt",
  "alz",          "alzheimers_ead_2026_grch37.txt",
  "anorexia",     "anorexia_watson_2019_2smr.txt",
  "anxiety",      "anxiety_li_2024_2smr.txt",
  "asd",          "asd_grove_2019_2smr.txt",
  "aud",          "aud_sanchez_2019_2smr.txt",
  "bip",          "bip_mullins_2021_2smr.txt",
  "cigs",         "cigs_per_day_saunders_2022_grch37.txt",
  "cud",          "cud_johnson_2020_2smr.txt",
  "depressive",   "depression_symptoms_gilchrist_2025_2smr.txt",
  "drinks",       "drinks_per_wk_saunders_2022_grch37.txt",
  "hoarding",     "hoarding_strom_2022_2smr.txt",
  "mdd",          "mdd_mcintosh_2025_2smr.txt",
  "neuroticism",  "neuroticism_gupta_2024_2smr.txt",
  "ocd",          "ocd_strom_2025_2smr.txt",
  "ptsd",         "ptsd_nievergelt_2024_2smr.txt",
  "scz",          "schizophrenia_trubestkoy_2022_2smr.txt",
  "sud",          "sud_hatoum_2023_2smr.txt",
  "swb",          "subj_wellbeing_okbay_2016_2smr.txt",
  "ts",           "ts_yu_2018_2smr.txt"
)

# Per-gap-cluster IVW, optionally dropping Steiger-flagged SNPs
run_pwc_mr_steiger <- function(outcome_filename, steiger_filter = FALSE) {
  dat <- harmonised_list_std_sens[[outcome_filename]] %>% mutate(id = paste0(chr.exposure, ":", pos.exposure))
  label <- unique(dat$outcome)
  if (steiger_filter) dat <- dat %>% filter(!SNP %in% flagged_by_outcome[[label]])

  purrr::map_dfr(seq_along(clusters_id_gs_sens), function(i) {
    dcl <- dat[dat$id %in% clusters_id_gs_sens[[i]], ] %>% mutate(cluster = i) %>% dplyr::select(-id)
    res <- suppressMessages(TwoSampleMR::mr(dcl, method_list = "mr_ivw"))
    if (nrow(res) == 0) return(NULL)
    res %>% transmute(outcome = label, cluster = i, nsnp, b, se, pval)
  })
}

jackknife_diff_cluster_steiger <- function(outcome_filename) {
  dat <- harmonised_list_std_sens[[outcome_filename]] %>% mutate(id = paste0(chr.exposure, ":", pos.exposure))
  label <- unique(dat$outcome)
  flagged <- flagged_by_outcome[[label]]

  purrr::map_dfr(seq_along(clusters_id_gs_sens), function(i) {
    dcl <- dat[dat$id %in% clusters_id_gs_sens[[i]], ]
    unf <- dcl
    fil <- dcl %>% filter(!SNP %in% flagged)
    b_unf <- ivw_b_jk(unf); b_fil <- ivw_b_jk(fil)
    if (is.na(b_unf) || is.na(b_fil)) return(NULL)
    diff_est <- b_unf - b_fil

    snps <- unf$SNP
    delta_jk <- vapply(snps, function(s)
      ivw_b_jk(unf %>% filter(SNP != s)) - ivw_b_jk(fil %>% filter(SNP != s)), numeric(1))
    delta_jk <- delta_jk[!is.na(delta_jk)]
    mu <- mean(delta_jk); M <- length(delta_jk)
    jk_se <- if (M > 1) sqrt((M - 1) / M * sum((delta_jk - mu)^2)) else NA_real_
    jk_p  <- if (!is.na(jk_se) && jk_se > 0) 2 * pnorm(-abs(diff_est / jk_se)) else NA_real_

    data.frame(outcome = label, cluster = i, n_snps = nrow(unf),
               n_flagged = sum(unf$SNP %in% flagged), b_unfilt = b_unf, b_filt = b_fil,
               diff = diff_est, jk_se = jk_se, jk_p = jk_p)
  })
}

steiger_diff_jackknife_cluster <- purrr::map_dfr(outcomes$filename, jackknife_diff_cluster_steiger) %>%
  mutate(sig = ifelse(!is.na(jk_p) & jk_p < 0.05, "Y", "N"))

# Between-cluster Cochran's Q on Steiger-filtered estimates
steiger_het_filtered <- purrr::map_dfr(outcomes$filename, function(f) {
  fil <- run_pwc_mr_steiger(f, steiger_filter = TRUE)
  lbl <- unique(harmonised_list_std_sens[[f]]$outcome)
  if (nrow(fil) < 2) return(data.frame(outcome = lbl, Q = NA_real_, Q_pval = NA_real_, k = nrow(fil)))
  h <- metafor::rma.uni(yi = b, sei = se, method = "FE", data = fil)
  data.frame(outcome = lbl, Q = as.numeric(h$QE), Q_pval = as.numeric(h$QEp), k = h$k)
}) %>% mutate(sig = ifelse(!is.na(Q_pval) & Q_pval < 0.05, "Y", "N"))

save(steiger_diff_jackknife, steiger_diff_jackknife_cluster, steiger_het_filtered,
     file = file.path(working_dir, "pwc_results/results_mr/steiger_diff_jackknife.rdata"))
