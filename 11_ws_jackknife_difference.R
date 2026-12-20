library(dplyr)
library(purrr)
library(TwoSampleMR)

# Set to own file path
working_dir <- "working_dir"

load(file.path(working_dir, "pwc_results/results_mr/gap_results.RData"))

# Population vs within-sibship cluster-level difference test (IVW + leave-one-cluster-out jackknife)
estimate_jackknife_diff_ws <- function(results_list, pop_trait, ws_trait) {
  pop_clust <- results_list[[pop_trait]]$pwc_mr %>% select(cluster, b, se)
  ws_clust  <- results_list[[ws_trait]]$pwc_mr  %>% select(cluster, b, se)

  dat <- inner_join(pop_clust, ws_clust, by = "cluster", suffix = c(".pop", ".ws"))
  n <- nrow(dat)

  res <- mr_ivw(b_exp = dat$b.pop, b_out = dat$b.ws, se_exp = dat$se.pop, se_out = dat$se.ws)
  diff_est <- 1 - res$b
  wald_lower <- diff_est - 1.96 * res$se
  wald_upper <- diff_est + 1.96 * res$se

  delta_jk <- numeric(n)
  for (i in 1:n) {
    dat_jk <- dat[-i, ]
    res_jk <- tryCatch(
      mr_ivw(b_exp = dat_jk$b.pop, b_out = dat_jk$b.ws, se_exp = dat_jk$se.pop, se_out = dat_jk$se.ws),
      error = function(e) NULL
    )
    delta_jk[i] <- if (!is.null(res_jk)) 1 - res_jk$b else NA
  }
  delta_jk <- delta_jk[!is.na(delta_jk)]
  mu <- mean(delta_jk)
  M <- length(delta_jk)
  jk_se <- if (M > 1) sqrt((M - 1) / M * sum((delta_jk - mu)^2)) else NA_real_
  jk_lower <- diff_est - 1.96 * jk_se
  jk_upper <- diff_est + 1.96 * jk_se
  jk_p <- 2 * pnorm(-abs(diff_est / jk_se))

  data.frame(
    pop_trait  = pop_trait,
    ws_trait   = ws_trait,
    estimate   = diff_est,
    lower      = wald_lower,
    upper      = wald_upper,
    se         = res$se,
    jk_lower   = jk_lower,
    jk_upper   = jk_upper,
    jk_se      = jk_se,
    jk_p       = jk_p,
    n_clusters = n
  )
}

trait_pairs <- tibble::tribble(
  ~pop_trait,    ~ws_trait,
  "depressive",  "depressive_ws",
  "neuroticism", "neuroticism_ws",
  "drinks",      "drinks_ws",
  "cigs",        "cigs_ws"
)

jackknife_diff_results_gap <- map2_dfr(
  trait_pairs$pop_trait, trait_pairs$ws_trait,
  ~ estimate_jackknife_diff_ws(all_results_gap, .x, .y)
) %>%
  mutate(sig = ifelse(jk_p < 0.05, "Y", "N"))

save(jackknife_diff_results_gap, file = file.path(working_dir, "pwc_results/results_mr/jackknife_diff_results_gap.rda"))
