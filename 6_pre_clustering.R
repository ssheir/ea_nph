library(dplyr)
library(data.table)
library(tidyverse)
library(tibble)

# Set to own file path
working_dir <- "working_dir"

# Build the SNP x trait effect matrices for clustering

load(file.path(working_dir, "pwc_results/clustering/cluster_df_chrpos_intersect_harmonised.rda"))
cluster_df <- as_tibble(cluster_df)

# Drop rows with NA
cluster_df <- cluster_df %>% filter(!if_any(everything(), is.na))

# Effect matrices (SNP x trait)
beta_df <- cluster_df %>%
  select(rsid, trait, beta) %>%
  pivot_wider(names_from = "trait", values_from = "beta") %>%
  drop_na()
save(beta_df, file = file.path(working_dir, "pwc_results/clustering/beta_df.rda"))

se_df <- cluster_df %>%
  select(rsid, trait, se) %>%
  pivot_wider(names_from = "trait", values_from = "se") %>%
  drop_na()
save(se_df, file = file.path(working_dir, "pwc_results/clustering/se_df.rda"))

tstat_df <- cluster_df %>%
  select(rsid, trait, beta, se) %>%
  mutate(t = beta / se) %>%
  select(rsid, trait, t) %>%
  pivot_wider(names_from = "trait", values_from = "t") %>%
  drop_na() %>%
  as.data.frame() %>%
  column_to_rownames(var = "rsid")
save(tstat_df, file = file.path(working_dir, "pwc_results/clustering/tstat_df.rda"))

# Per-trait sample sizes (effective N for binary traits)
n_cont <- tribble(
  ~trait, ~n,
  "age_first_birth", 397338,
  "age_first_sex", 397338,
  "menarche", 799845,
  "menopause", 474313,
  "age_smok_int", 728826,
  "agreeableness", 237390,
  "birth_weight", 143677,
  "bmi", 681275,
  "chronotype", 345148,
  "cigs_per_day", 784353,
  "cog_perf", 257841,
  "conscientiousness", 237390,
  "drinks_per_wk", 2965643,
  "executive_function", 427037,
  "extraversion", 237390,
  "height", 693529,
  "individual_income", 72601,
  "iq", 269867,
  "loneliness", 511280,
  "longevity", 1012240,
  "neighbourhood_deprivation", 440350,
  "neuroticism", 682688,
  "number_ever_born", 785604,
  "number_sexual_partners", 370711,
  "occupational_income", 282963,
  "openness", 237390,
  "reaction_time", 432297,
  "risk_tolerance", 886025,
  "self_rated_health", 111749,
  "speeding_propensity", 404291,
  "subj_wellbeing", 298420,
  "tiredness", 108976
)

n_bin <- tribble(
  ~trait, ~ncas, ~ncon,
  "adhd", 38691, 186843,
  "anxiety", 74973, 400243,
  "anorexia", 16992, 55525,
  "alzheimers", 111326, 677663,
  "bip", 41917, 371549,
  "cannabis", 64314, 886025,
  "ever_smoker", 579576, 652515,
  "mdd", 525197, 3362335,
  "insomnia", 109548, 277440,
  "scz", 76755, 243649,
  "smok_cess", 132721, 180090
) %>% mutate(n = (4 * ncas * ncon) / (ncas + ncon))

n_df_unordered <- bind_rows(n_cont, n_bin %>% select(trait, n))

# Order N to match tstat_df trait order
n_df <- data.frame(trait = colnames(tstat_df)) %>%
  left_join(n_df_unordered, by = "trait")
save(n_df, file = file.path(working_dir, "pwc_results/clustering/n_df.rda"))

# Standardised betas (t / sqrt(n))
std_beta_df <- as.matrix(tstat_df) %*% diag(1 / sqrt(n_df$n)) %>%
  abs() %>%
  t() %>%
  scale() %>%
  t()

# Non-scaled version (for enrichment ratio)
std_beta_df_unnormalised <- as.matrix(tstat_df) %*% diag(1 / sqrt(n_df$n))

colnames(std_beta_df) <- colnames(tstat_df)
rownames(std_beta_df) <- rownames(tstat_df)
colnames(std_beta_df_unnormalised) <- colnames(tstat_df)
rownames(std_beta_df_unnormalised) <- rownames(tstat_df)

save(std_beta_df, file = file.path(working_dir, "pwc_results/clustering/std_beta_df.rda"))
save(std_beta_df_unnormalised, file = file.path(working_dir, "pwc_results/clustering/std_beta_df_unnormalised.rda"))
