library(data.table)
library(TwoSampleMR)
library(tidyverse)
library(vroom)

# Set to own file path
data_dir    <- "data_dir"

# Format raw GWAS to TwoSampleMR format (exposures and outcomes; `type` selects which)

in_dir  <- file.path(data_dir, "2smr_notdone/")
exp_dir <- file.path(data_dir, "2smr_done")
out_dir <- file.path(data_dir, "mr_outcomes")

write_formatted <- function(formatted_data, trait, file_path, type) {
  formatted_data[[type]] <- trait   # "exposure" or "outcome" label column
  dir <- if (type == "outcome") out_dir else exp_dir
  output_file <- file.path(dir, paste0(sub(".txt$", "", basename(file_path)), "_2smr.txt"))
  vroom_write(formatted_data, file = output_file, col_names = T)
}

qc_2smr_continuous <- function(file_path, trait, snp_col, beta_col, se_col,
                               effect_allele_col, other_allele_col, pval_col,
                               chr_col, pos_col, samplesize_col, type = "exposure") {
  gwas <- vroom(paste0(in_dir, file_path), col_names = T, show_col_types = F, progress = F)
  formatted_data <- TwoSampleMR::format_data(
    as.data.frame(gwas), type = type,
    snp_col = snp_col, beta_col = beta_col, se_col = se_col,
    effect_allele_col = effect_allele_col, other_allele_col = other_allele_col,
    pval_col = pval_col, chr_col = chr_col, pos_col = pos_col, samplesize_col = samplesize_col)
  write_formatted(formatted_data, trait, file_path, type)
}

# Binary, OR + Ncas/Ncon
qc_2smr_binary_or <- function(file_path, trait, snp_col, or_col, se_col,
                              effect_allele_col, other_allele_col, pval_col,
                              chr_col, pos_col, ncase_col, ncontrol_col, type = "exposure") {
  gwas <- vroom(paste0(in_dir, file_path), col_names = T, show_col_types = F, progress = F)
  gwas$beta <- log(gwas[[or_col]])
  formatted_data <- TwoSampleMR::format_data(
    gwas, type = type,
    snp_col = snp_col, beta_col = "beta", se_col = se_col,
    effect_allele_col = effect_allele_col, other_allele_col = other_allele_col,
    pval_col = pval_col, chr_col = chr_col, pos_col = pos_col,
    ncase_col = ncase_col, ncontrol_col = ncontrol_col)
  write_formatted(formatted_data, trait, file_path, type)
}

# Binary, beta + Ncas/Ncon.
qc_2smr_binary_beta <- function(file_path, trait, snp_col, beta_col, se_col,
                                effect_allele_col, other_allele_col, pval_col,
                                chr_col, pos_col, ncase_col, ncontrol_col, type = "exposure") {
  gwas <- vroom(paste0(in_dir, file_path), col_names = T, show_col_types = F, progress = F, comment = "##")
  formatted_data <- TwoSampleMR::format_data(
    gwas, type = type,
    snp_col = snp_col, beta_col = beta_col, se_col = se_col,
    effect_allele_col = effect_allele_col, other_allele_col = other_allele_col,
    pval_col = pval_col, chr_col = chr_col, pos_col = pos_col,
    ncase_col = ncase_col, ncontrol_col = ncontrol_col)
  write_formatted(formatted_data, trait, file_path, type)
}

# Build an args list (one vector per GWAS matching the wrapper, with type last) and loop
run_qc <- function(args_list, fn) {
  for (i in seq_along(args_list)) {
    args <- args_list[[i]]
    tryCatch({
      do.call(fn, as.list(args))
      message("Successfully processed: ", args[[1]])
    }, error = function(e) message("Error processing ", args[[1]], ": ", e$message))
  }
}

args_list <- list(
  c("bip_mullins_2021.txt", "bip", "ID", "BETA", "SE", "A1", "A2", "PVAL", "CHROM", "POS", "NCAS", "NCON", "exposure"),
  c("schizophrenia_trubestkoy_2022.txt", "scz", "ID", "BETA", "SE", "A1", "A2", "PVAL", "CHROM", "POS", "NCAS", "NCON", "exposure")
)
run_qc(args_list, qc_2smr_binary_beta)
