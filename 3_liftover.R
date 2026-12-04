library(vroom)
library(tidyverse)
library(data.table)
library(MungeSumstats)
library(SNPlocs.Hsapiens.dbSNP155.GRCh37)
library(BSgenome.Hsapiens.1000genomes.hs37d5)

# Set to own file path
data_dir    <- "data_dir"

# MungeSumstats build harmonisation (munge + liftover to GRCh37)
# Reference: BiocManager::install(c("SNPlocs.Hsapiens.dbSNP155.GRCh37", "BSgenome.Hsapiens.1000genomes.hs37d5"))

notdone_dir <- file.path(data_dir, "2smr_notdone/")
done_dir    <- file.path(data_dir, "2smr_done/")
lift_in     <- file.path(data_dir, "liftover/in/")
lift_out    <- file.path(data_dir, "liftover/out_37/")

# Rename munged columns to 2SMR naming
rename_to_2smr <- function(df, trait, type = "exposure") {
  df <- df %>%
    mutate(!!type := trait) %>%
    dplyr::rename("beta" = "BETA", "se" = "SE", "pval" = "P", "chr" = "CHR",
                  "pos" = "BP", "samplesize" = "N")
  names(df) <- sub("^(beta|se|pval|chr|pos|samplesize)$", paste0("\\1.", type), names(df))
  df %>% dplyr::select(SNP, dplyr::all_of(type),
                       dplyr::matches("\\.(exposure|outcome)$"))
}

# Munge + build-convert (format_sumstats)
run_format_sumstats <- function(filename, trait, type = "exposure", binary = FALSE, keep_cols = NULL){
  out_filepath <- paste0(done_dir, gsub("\\.[^.]+$", "_munged.txt", filename))
  gwas <- vroom(paste0(notdone_dir, filename), col_names = T, show_col_types = F, progress = F)
  if (!is.null(keep_cols)) gwas <- gwas %>% select(all_of(keep_cols))

  format_sumstats(gwas, convert_ref_genome = "GRCh37", save_path = out_filepath,
                  return_data = FALSE, force_new = TRUE)
  gc(); Sys.sleep(1)

  munged <- vroom(out_filepath, col_names = T, show_col_types = F, progress = F)
  if (binary) munged <- munged %>% liftover(convert_ref_genome = "GRCh37")
  munged %>% rename_to_2smr(trait, type) %>% vroom_write(out_filepath, col_names = TRUE)
}

# Liftover 2SMR-formatted GWAS to GRCh37
perform_liftover <- function(filename, type = "exposure"){
  chr_col <- paste0("chr.", type); pos_col <- paste0("pos.", type)
  out_filepath <- paste0(lift_out, gsub("_2smr.txt", "_grch37.txt", filename))

  gwas <- vroom(paste0(lift_in, filename), col_names = T, show_col_types = F, progress = F) %>%
    dplyr::rename("CHR" = !!chr_col, "BP" = !!pos_col)

  gwas_lifted <- gwas %>%
    liftover(convert_ref_genome = "GRCh37", ref_genome = "GRCh38",
             chrom_col = "CHR", start_col = "BP", end_col = "BP", verbose = T, imputation_ind = F) %>%
    dplyr::rename(!!chr_col := "CHR", !!pos_col := "BP") %>%
    mutate(across(all_of(c(chr_col, pos_col)), as.numeric))

  vroom_write(gwas_lifted, out_filepath, col_names = T)
  message("SUCCESSFULLY PROCESSED ", filename)
}

exposure_files <- c()   # e.g. "cigs_per_day_saunders_2022_2smr.txt"
outcome_files  <- c("cigs_per_day_saunders_2022_2smr.txt", "drinks_per_wk_saunders_2022_2smr.txt")

for (f in exposure_files) {
  tryCatch(perform_liftover(f, type = "exposure"),
           error = function(e) cat("Error processing", f, ":", conditionMessage(e), "\n")); gc()
}
for (f in outcome_files) {
  tryCatch(perform_liftover(f, type = "outcome"),
           error = function(e) cat("Error processing", f, ":", conditionMessage(e), "\n")); gc()
}
