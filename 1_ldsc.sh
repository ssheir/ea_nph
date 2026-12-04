# LDSC: SNP heritability (h2) and genetic correlations with EA4 (rg).
# Run on the cluster after installing LDSC (https://github.com/bulik/ldsc) and activating its conda env.

source activate ldsc

# Set to own file path
HOME="ldsc_dir"
IN="ldsc_ref_dir"
OUT="ldsc_out_dir"
GWAS="gwas_dir"

# EUR LD scores (from https://github.com/bulik/ldsc/wiki/Heritability-and-Genetic-Correlation)
mkdir -p ${IN}/eur_w_ld_chr && cd ${IN}/eur_w_ld_chr
wget https://data.broadinstitute.org/alkesgroup/LDSCORE/eur_w_ld_chr.tar.bz2
tar -jxvf eur_w_ld_chr.tar.bz2

# ---- Munge sumstats ----
filepaths=(
    "/raw_gwas/number_ever_born_mathieson_2022.txt"
    "/trait_gwas/non_qc/individual_income_kweon_2025.txt"
    "/trait_gwas/non_qc/occupational_income_kweon_2025.txt"
    "/trait_gwas/qc_done/iq_savage_2018.txt"
    "/trait_gwas/qc_done/alzheimers_bellenguez_2022.txt"
    "/trait_gwas/qc_done/anxiety_li_2024.txt"
    "/trait_gwas/qc_done/smok_cess_saunders_2022.txt"
    "/trait_gwas/non_qc/cog_perf_lee_2018.txt"
    "/trait_gwas/non_qc/reaction_time_hatoum_2022.txt"
    "/exp_gwas/ea4_okbay_2022.txt"
)

declare -A args
args["number_ever_born_mathieson_2022.txt"]="--signed-sumstats Beta,0 --snp MARKER --a1 Allele1 --a2 Allele2 --p Pvalue --N-col n"
args["individual_income_kweon_2025.txt"]="--signed-sumstats BETA,0 --snp SNP --a1 A1 --a2 A2 --p P"
args["occupational_income_kweon_2025.txt"]="--signed-sumstats Beta,0 --snp MarkerName --a1 A1 --a2 A2 --p Pval"
args["iq_savage_2018.txt"]="--signed-sumstats stdBeta,0 --snp SNP --a1 A1 --a2 A2 --p P"
args["alzheimers_bellenguez_2022.txt"]="--signed-sumstats odds_ratio,1 --snp variant_id --a1 effect_allele --a2 other_allele --p p_value --N-cas-col n_cases --N-con-col n_controls"
args["anxiety_li_2024.txt"]="--signed-sumstats OR,1 --snp SNP --a1 A1 --a2 A2 --p P"
args["smok_cess_saunders_2022.txt"]="--signed-sumstats BETA,0 --snp RSID --a1 EFFECT_ALLELE --a2 OTHER_ALLELE --p P"
args["cog_perf_lee_2018.txt"]="--signed-sumstats BETA,0 --snp SNP --a1 A1 --a2 A2 --p P"
args["reaction_time_hatoum_2022.txt"]="--signed-sumstats beta,0 --snp variant_id --a1 effect_allele --a2 other_allele --p p_value"
args["ea4_okbay_2022.txt"]="--signed-sumstats Beta,0 --snp rsID --a1 Effect_allele --a2 Other_allele --p P"

for filepath in "${filepaths[@]}"; do
    filename=$(basename "$filepath")
    python ${HOME}/munge_sumstats.py \
    --sumstats ${GWAS}${filepath} \
    ${args[$filename]} \
    --merge-alleles ${IN}/eur_w_ld_chr/w_hm3.snplist \
    --out ${OUT}/munged_sumstats/${filename%.txt}_munged
done

# ---- Heritability (example: one trait) ----
python ${HOME}/ldsc.py \
--h2 ${OUT}/munged_sumstats/number_ever_born_mathieson_2022_munged.sumstats.gz \
--ref-ld-chr ${IN}/eur_w_ld_chr/ \
--w-ld-chr ${IN}/eur_w_ld_chr/ \
--out ${OUT}/h2/number_ever_born_mathieson_2022_h2

# ---- Genetic correlation of each trait with EA4 ----
munged=(
    "alzheimers_bellenguez_2022_munged.sumstats.gz"
    "anxiety_li_2024_munged.sumstats.gz"
    "cog_perf_lee_2018_munged.sumstats.gz"
    "executive_function_hatoum_2022_munged.sumstats.gz"
    "individual_income_kweon_2025_munged.sumstats.gz"
    "iq_savage_2018_munged.sumstats.gz"
    "occupational_income_kweon_2025_munged.sumstats.gz"
    "reaction_time_hatoum_2022_munged.sumstats.gz"
    "smok_cess_saunders_2022_munged.sumstats.gz"
)

for i in "${munged[@]}"; do
    trait="${i%%_munged.sumstats.gz}"
    python ${HOME}/ldsc.py \
    --rg ${OUT}/munged_sumstats/"$i",${OUT}/munged_sumstats/ea4_okbay_2022_munged.sumstats.gz \
    --ref-ld-chr ${IN}/eur_w_ld_chr/ \
    --w-ld-chr ${IN}/eur_w_ld_chr/ \
    --out ${OUT}/r_g/${trait}_ea4_okbay_2022_rg
done
