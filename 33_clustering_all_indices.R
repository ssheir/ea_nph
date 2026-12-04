library(dplyr)
library(data.table)
library(tidyverse)
library(cluster)
library(clusterSim)
library(fpc)

# Set to own file path
working_dir <- "working_dir"
load(file.path(working_dir, "pwc_results/clustering/tstat_df.rda"))
load(file.path(working_dir, "pwc_results/clustering/n_df.rda"))
load(file.path(working_dir, "pwc_results/clustering/id_df.rda"))

# Standardised beta matrix (41 traits; downstream and low-powered traits excluded)
std_beta_df <- as.matrix(tstat_df) %*% diag(1 / sqrt(n_df$n)) %>%
  abs() %>% t() %>% scale() %>% t()
colnames(std_beta_df) <- colnames(tstat_df)
rownames(std_beta_df) <- rownames(tstat_df)

std_beta_df_sens <- std_beta_df %>%
  as.data.frame() %>%
  select(-longevity, -alzheimers, -ocd, -asd, -alcohol_dependence) %>%
  as.matrix()

std_beta_df_sens_unnormalised <- as.matrix(tstat_df) %*% diag(1 / sqrt(n_df$n))
colnames(std_beta_df_sens_unnormalised) <- colnames(tstat_df)
rownames(std_beta_df_sens_unnormalised) <- rownames(tstat_df)
std_beta_df_sens_unnormalised <- std_beta_df_sens_unnormalised %>%
  as.data.frame() %>%
  select(-longevity, -alzheimers, -ocd, -asd, -alcohol_dependence) %>%
  as.matrix()

rm(tstat_df, n_df, std_beta_df)

# Enrichment ratio per cluster x trait
enrichment_ratio <- function(clusters_id, k) {
  trait_h2 <- matrix(NA, ncol = ncol(std_beta_df_sens_unnormalised), nrow = k)
  for(i in 1:k){
    v <- std_beta_df_sens_unnormalised[which(rownames(std_beta_df_sens_unnormalised) %in% clusters_id[[i]]), ]^2
    trait_h2[i, ] <- colSums(v) / nrow(v)
  }
  colnames(trait_h2) <- colnames(std_beta_df_sens_unnormalised)
  trait_h2_norm <- sweep(trait_h2, 2, apply(trait_h2, 2, mean), "/")
  info <- cbind.data.frame(cluster = apply(trait_h2_norm, 2, which.max),
                           enrichment_ratio = apply(trait_h2_norm, 2, max))
  list(trait_h2 = trait_h2, trait_h2_norm = trait_h2_norm, info = info)
}

assign_clusters <- function(cluster_vec, k) {
  out <- list()
  for(i in 1:k) out[[i]] <- id_df[which(cluster_vec == i)]
  out
}

# Gap statistic (main)
set.seed(4)

kmeans_gs <- function(x, k) list(cluster = kmeans(x, centers = k, nstart = 50, iter.max = 300)$cluster)

gap_stat <- clusGap(std_beta_df_sens, FUNcluster = kmeans_gs, K.max = 41, B = 500)
optimalk_se_max <- maxSE(gap_stat$Tab[, "gap"], gap_stat$Tab[, "SE.sim"], method = "firstSEmax")

kmeans_gs_optimal <- kmeans(std_beta_df_sens, centers = optimalk_se_max, nstart = 50, iter.max = 300)
clusters_id_gs_sens <- assign_clusters(kmeans_gs_optimal$cluster, optimalk_se_max)

gap_er <- enrichment_ratio(clusters_id_gs_sens, optimalk_se_max)
trait_h2_gap <- gap_er$trait_h2; trait_h2_norm_gap <- gap_er$trait_h2_norm
gap_cluster_info_sens <- gap_er$info

# CH / DB indices
set.seed(4)

db_ind <- numeric(41); ch_ind <- numeric(41); wss_ind <- numeric(41)
cluster_assignments <- vector("list", 41)
for(i in 2:41) {
  km <- kmeans(std_beta_df_sens, centers = i, nstart = 50, iter.max = 300)
  db_ind[i] <- index.DB(std_beta_df_sens, km$cluster)$DB
  ch_ind[i] <- index.G1(std_beta_df_sens, km$cluster)
  wss_ind[i] <- km$tot.withinss
  cluster_assignments[[i]] <- km$cluster
}

k_results_csim <- data.frame(k = 2:41, CH_index = ch_ind[2:41], DB_index = db_ind[2:41], WSS_index = wss_ind[2:41])
optimalk_ch <- k_results_csim$k[which.max(k_results_csim$CH_index)]
best_fit_ch <- cluster_assignments[[optimalk_ch]]

clusters_id_ch <- assign_clusters(best_fit_ch, optimalk_ch)
ch_er <- enrichment_ratio(clusters_id_ch, optimalk_ch)
trait_h2_ch <- ch_er$trait_h2; trait_h2_norm_ch <- ch_er$trait_h2_norm
ch_cluster_info_sens <- ch_er$info

# Silhouette score
set.seed(4)

k_model_silh <- fpc::kmeansruns(std_beta_df_sens, krange = 2:41, criterion = "asw",
                                nstart = 50, iter.max = 300)
optimalk_silh <- k_model_silh$bestk
clusters_id_silh <- assign_clusters(k_model_silh$cluster, optimalk_silh)
silh_er <- enrichment_ratio(clusters_id_silh, optimalk_silh)
trait_h2_silh <- silh_er$trait_h2; trait_h2_norm_silh <- silh_er$trait_h2_norm
silh_cluster_info_sens <- silh_er$info

# AIC / BIC
set.seed(4)

calculate_fit_aic_bic <- function(model){
  m <- ncol(model$centers); n <- length(model$cluster); k <- nrow(model$centers); d <- model$tot.withinss
  data.frame(AIC = d + 2 * m * k, BIC = d + log(n) * m * k)
}

cluster_list <- list()
ic_df <- matrix(NA, nrow = 40, ncol = 2) %>% as.data.frame() %>% rename(AIC = V1, BIC = V2) %>% mutate(n_cluster = 2:41)
for(i in 2:41){
  result <- kmeans(std_beta_df_sens, centers = i, nstart = 50, iter.max = 300)
  cluster_list[[length(cluster_list) + 1]] <- result
  ic <- calculate_fit_aic_bic(result)
  ic_df[(i - 1), 1] <- ic$AIC
  ic_df[(i - 1), 2] <- ic$BIC
}

best_fit_aic <- cluster_list[[which(ic_df$AIC == min(ic_df$AIC))]]
best_fit_bic <- cluster_list[[which(ic_df$BIC == min(ic_df$BIC))]]
optimalk_aic <- max(best_fit_aic$cluster)
optimalk_bic <- max(best_fit_bic$cluster)

clusters_id_aic <- assign_clusters(best_fit_aic$cluster, optimalk_aic)
clusters_id_bic <- assign_clusters(best_fit_bic$cluster, optimalk_bic)

aic_er <- enrichment_ratio(clusters_id_aic, optimalk_aic)
trait_h2_aic <- aic_er$trait_h2; trait_h2_norm_aic <- aic_er$trait_h2_norm
aic_cluster_info_sens <- aic_er$info

bic_er <- enrichment_ratio(clusters_id_bic, optimalk_bic)
trait_h2_bic <- bic_er$trait_h2; trait_h2_norm_bic <- bic_er$trait_h2_norm
bic_cluster_info_sens <- bic_er$info

# Save all cluster solutions + enrichment
save(
  gap_cluster_info_sens, aic_cluster_info_sens, bic_cluster_info_sens,
  ch_cluster_info_sens, silh_cluster_info_sens,
  trait_h2_gap, trait_h2_aic, trait_h2_bic, trait_h2_ch, trait_h2_silh,
  trait_h2_norm_gap, trait_h2_norm_aic, trait_h2_norm_bic, trait_h2_norm_ch, trait_h2_norm_silh,
  clusters_id_gs_sens, clusters_id_aic, clusters_id_bic, clusters_id_ch, clusters_id_silh,
  optimalk_se_max, optimalk_aic, optimalk_bic, optimalk_ch, optimalk_silh,
  gap_stat, kmeans_gs_optimal, cluster_list, best_fit_aic, best_fit_bic, best_fit_ch,
  k_model_silh, k_results_csim,
  std_beta_df_sens, std_beta_df_sens_unnormalised, id_df,
  file = file.path(working_dir, "pwc_results/results_cluster/all_fit_cluster_info_sens.RData"),
  compress = "xz"
)
