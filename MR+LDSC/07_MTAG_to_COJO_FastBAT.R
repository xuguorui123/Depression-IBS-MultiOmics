# ============================================================
# 07 - MTAG results -> COJO / FastBAT format conversion (Depression)
# input: MTAG/Depression_IBS_MTAG_res_trait_1.txt
# output: Depression.cojo, Depression_FastBAT.ma
# ============================================================

library(data.table)

PROJECT_DATA_DIR <- "/path/to/project_data/depression_ibs"
WORK_DIR      <- file.path(PROJECT_DATA_DIR, "MTAG")
INPUT_FILE    <- "Depression_IBS_MTAG_res_trait_1.txt"
OUTPUT_PREFIX <- "Depression"
OUTPUT_DIR    <- PROJECT_DATA_DIR

setwd(WORK_DIR)

if (!dir.exists(OUTPUT_DIR)) {
  dir.create(OUTPUT_DIR, recursive = TRUE)
}

# Detect the required column names.
gwas_data <- read.table(INPUT_FILE, header = TRUE, stringsAsFactors = FALSE, sep = "\t", check.names = FALSE)

snp_col  <- names(gwas_data)[grepl("^SNP$", names(gwas_data), ignore.case = TRUE)][1]
a1_col   <- names(gwas_data)[grepl("^A1$", names(gwas_data), ignore.case = TRUE)][1]
a2_col   <- names(gwas_data)[grepl("^A2$", names(gwas_data), ignore.case = TRUE)][1]
frq_col  <- names(gwas_data)[grepl("^FRQ$", names(gwas_data), ignore.case = TRUE)][1]
beta_col <- names(gwas_data)[grepl("beta", names(gwas_data), ignore.case = TRUE)][1]
se_col   <- names(gwas_data)[grepl("se", names(gwas_data), ignore.case = TRUE)][1]
pval_col <- names(gwas_data)[grepl("pval", names(gwas_data), ignore.case = TRUE)][1]
n_col    <- names(gwas_data)[grepl("^N$", names(gwas_data), ignore.case = TRUE)][1]

# ---- FastBAT format ----
fastbat_data <- data.frame(
  SNP  = gwas_data[[snp_col]],
  A1   = gwas_data[[a1_col]],
  A2   = gwas_data[[a2_col]],
  freq = as.numeric(gwas_data[[frq_col]]),
  b    = as.numeric(gwas_data[[beta_col]]),
  se   = as.numeric(gwas_data[[se_col]]),
  p    = as.numeric(gwas_data[[pval_col]]),
  N    = as.numeric(gwas_data[[n_col]]),
  stringsAsFactors = FALSE
)
fastbat_data <- fastbat_data[complete.cases(fastbat_data), ]
write.table(fastbat_data, file.path(OUTPUT_DIR, paste0(OUTPUT_PREFIX, "_FastBAT.ma")),
            row.names = FALSE, quote = FALSE, sep = " ")
cat(sprintf("FastBAT file saved: %s_FastBAT.ma (%d SNPs)\n", OUTPUT_PREFIX, nrow(fastbat_data)))

# ---- GCTA-COJO format ----
cojo_df <- gwas_data[, c(snp_col, a1_col, a2_col, frq_col, beta_col, se_col, pval_col, n_col)]
colnames(cojo_df) <- c("SNP", "A1", "A2", "freq", "b", "se", "p", "N")
write.table(cojo_df, file.path(OUTPUT_DIR, paste0(OUTPUT_PREFIX, ".cojo")),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
cat(sprintf("COJO file saved: %s.cojo (%d SNPs)\n", OUTPUT_PREFIX, nrow(cojo_df)))

cat("\nMTAG to COJO and FastBAT conversion completed.\n")
