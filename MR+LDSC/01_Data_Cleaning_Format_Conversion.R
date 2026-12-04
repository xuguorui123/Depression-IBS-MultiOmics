# ============================================================
# 01 - GWAS data cleaning and format conversion (Depression and IBS)
# Purpose: convert the source GWAS files to COJO, LDSC, and FastBAT formats.
# Inputs:
#   Depression: Depression_LDSC.txt
#               (SNP, A1, A2, P, FRQ, N, CHR, BP, BETA, SE; N = 494164)
#   IBS: 34741163-GCST90016564-EFO_0000555-Build37.f.tsv.gz
#        (variant_id, p_value, chromosome, base_pair_location,
#         effect_allele, other_allele, effect_allele_frequency,
#         beta, standard_error; N = 486601)
# ============================================================

library(data.table)

# ----------------------------
# Project configuration
# ----------------------------
PROJECT_DATA_DIR <- "/path/to/project_data/depression_ibs"
setwd(PROJECT_DATA_DIR)

# Phenotype A: Depression (already in LDSC format)
DEP_INPUT_FILE    <- "Depression_LDSC.txt"
DEP_OUTPUT_PREFIX <- "Depression"
DEP_TOTAL_N       <- 494164

# Phenotype B: IBS (TSV.GZ; map variant_id to SNP)
IBS_INPUT_FILE    <- "34741163-GCST90016564-EFO_0000555-Build37.f.tsv.gz"
IBS_OUTPUT_PREFIX <- "IBS"
IBS_TOTAL_N       <- 486601

# ============================================================
# Shared format converters
# ============================================================

# ---- COJO output ----
write_cojo <- function(dt, prefix) {
  cojo_data <- dt[
    , .(SNP = SNP_ID,
        A1  = EFFECT_ALLELE,
        A2  = OTHER_ALLELE,
        freq = FREQ_TOTAL,
        b   = BETA_VAL,
        se  = SE_VAL,
        p   = P_VAL,
        N   = N_EFFECTIVE)
  ][ , .SD[1], by = SNP ]
  fwrite(cojo_data,
         file = paste0(prefix, "_COJO.cojo"),
         sep = "\t", quote = FALSE, na = "", row.names = FALSE)
  cat(sprintf("COJO file generated: %s_COJO.cojo (%d SNPs)\n", prefix, nrow(cojo_data)))
}

# ---- LDSC output ----
write_ldsc <- function(dt, prefix) {
  ldsc_data <- dt[
    , .(SNP = SNP_ID,
        A1  = EFFECT_ALLELE,
        A2  = OTHER_ALLELE,
        P   = P_VAL,
        FRQ = FREQ_TOTAL,
        N   = N_EFFECTIVE,
        CHR = CHR,
        BP  = BP,
        BETA = BETA_VAL,
        SE  = SE_VAL)
  ][ , .SD[1], by = SNP ]
  fwrite(ldsc_data,
         file = paste0(prefix, "_LDSC.txt"),
         sep = "\t", quote = FALSE, na = "", row.names = FALSE)
  cat(sprintf("LDSC file generated: %s_LDSC.txt (%d SNPs)\n", prefix, nrow(ldsc_data)))
}

# ---- FastBAT output ----
write_fastbat <- function(dt, prefix) {
  fastbat_data <- dt[
    , .(SNP = SNP_ID,
        A1  = EFFECT_ALLELE,
        A2  = OTHER_ALLELE,
        freq = FREQ_TOTAL,
        b   = BETA_VAL,
        se  = SE_VAL,
        p   = P_VAL,
        N   = N_EFFECTIVE)
  ][ , .SD[1], by = SNP ]
  fwrite(fastbat_data,
         file = paste0(prefix, "_FastBAT.ma"),
         sep = "\t", quote = FALSE, na = "", row.names = FALSE)
  cat(sprintf("FastBAT file generated: %s_FastBAT.ma (%d SNPs)\n", prefix, nrow(fastbat_data)))
}

# ============================================================
# Process Depression data (LDSC format to COJO and FastBAT)
# ============================================================
cat("\n========== Processing Depression data ==========\n")
dep_raw <- fread(DEP_INPUT_FILE)
cat(sprintf("Depression input dimensions: %s\n", paste(dim(dep_raw), collapse = " x ")))

dep_raw[, SNP_ID        := SNP]
dep_raw[, EFFECT_ALLELE := A1]
dep_raw[, OTHER_ALLELE  := A2]
dep_raw[, FREQ_TOTAL    := FRQ]
dep_raw[, BETA_VAL      := BETA]
dep_raw[, SE_VAL        := SE]
dep_raw[, P_VAL         := P]
dep_raw[, N_EFFECTIVE   := DEP_TOTAL_N]

dep_raw <- dep_raw[!is.na(SNP_ID) & SNP_ID != "" & SNP_ID != "." &
                     !is.na(EFFECT_ALLELE) & !is.na(OTHER_ALLELE) &
                     !is.na(BETA_VAL) & is.finite(BETA_VAL) &
                     !is.na(SE_VAL) & is.finite(SE_VAL) & SE_VAL > 0 &
                     !is.na(P_VAL) & P_VAL > 0 & P_VAL <= 1 &
                     !is.na(FREQ_TOTAL) & FREQ_TOTAL > 0 & FREQ_TOTAL < 1]
cat(sprintf("Depression SNPs after QC: %d\n", nrow(dep_raw)))

write_cojo(dep_raw, DEP_OUTPUT_PREFIX)
write_fastbat(dep_raw, DEP_OUTPUT_PREFIX)
write_ldsc(dep_raw, DEP_OUTPUT_PREFIX)

fwrite(dep_raw[, .(CHR, BP, SNP = SNP_ID, EA = EFFECT_ALLELE, OA = OTHER_ALLELE,
                    BETA = BETA_VAL, SE = SE_VAL, P = P_VAL, FREQ = FREQ_TOTAL, N_EFFECTIVE)],
       file = paste0(DEP_OUTPUT_PREFIX, "_FULL.tsv"),
       sep = "\t", quote = FALSE, na = "", row.names = FALSE)

# ============================================================
# Process IBS data (TSV.GZ; map variant_id to SNP and set N = 486601)
# ============================================================
cat("\n========== Processing IBS data ==========\n")
ibs_raw <- fread(IBS_INPUT_FILE)
cat(sprintf("IBS input dimensions: %s\n", paste(dim(ibs_raw), collapse = " x ")))

# Rename variant_id to SNP_ID.
setnames(ibs_raw, "variant_id", "SNP_ID", skip_absent = TRUE)

# Standardize column names.
ibs_raw[, EFFECT_ALLELE := effect_allele]
ibs_raw[, OTHER_ALLELE  := other_allele]
ibs_raw[, FREQ_TOTAL    := as.numeric(effect_allele_frequency)]
ibs_raw[, BETA_VAL      := as.numeric(beta)]
ibs_raw[, SE_VAL        := as.numeric(standard_error)]
ibs_raw[, P_VAL         := as.numeric(p_value)]
ibs_raw[, CHR           := as.integer(chromosome)]
ibs_raw[, BP            := as.integer(base_pair_location)]
ibs_raw[, N_EFFECTIVE   := IBS_TOTAL_N] # Set the effective sample size.

ibs_raw <- ibs_raw[!is.na(SNP_ID) & SNP_ID != "" & SNP_ID != "." &
                     !is.na(EFFECT_ALLELE) & !is.na(OTHER_ALLELE) &
                     !is.na(BETA_VAL) & is.finite(BETA_VAL) &
                     !is.na(SE_VAL) & is.finite(SE_VAL) & SE_VAL > 0 &
                     !is.na(P_VAL) & P_VAL > 0 & P_VAL <= 1 &
                     !is.na(FREQ_TOTAL) & FREQ_TOTAL > 0 & FREQ_TOTAL < 1 &
                     CHR %in% 1:22]
cat(sprintf("IBS SNPs after QC: %d\n", nrow(ibs_raw)))

write_cojo(ibs_raw, IBS_OUTPUT_PREFIX)
write_ldsc(ibs_raw, IBS_OUTPUT_PREFIX)
write_fastbat(ibs_raw, IBS_OUTPUT_PREFIX)

fwrite(ibs_raw[, .(CHR, BP, SNP = SNP_ID, EA = EFFECT_ALLELE, OA = OTHER_ALLELE,
                    BETA = BETA_VAL, SE = SE_VAL, P = P_VAL, FREQ = FREQ_TOTAL, N_EFFECTIVE)],
       file = paste0(IBS_OUTPUT_PREFIX, "_FULL.tsv"),
       sep = "\t", quote = FALSE, na = "", row.names = FALSE)

cat("\n========================================\n")
cat("Data cleaning and format conversion completed.\n")
cat(sprintf("Depression N = %d, IBS N = %d\n", DEP_TOTAL_N, IBS_TOTAL_N))
cat("========================================\n")
