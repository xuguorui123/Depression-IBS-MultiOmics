# ============================================================
# Convert MTAG summary statistics to SMR .ma format.
# ============================================================

library(data.table)

# Absolute paths are required because this script changes directory.
SMR_DIR <- "/path/to/project_data/smr"
DATA_DIR <- "/path/to/project_data/depression_ibs"
setwd(file.path(SMR_DIR, "outcome"))
df <- fread(file.path(DATA_DIR, "MTAG/Depression_IBS_MTAG_res_trait_1.txt.gz"))

df1 <- data.frame(
  SNP  = df$SNP,
  A1   = df$A1,
  A2   = df$A2,
  freq = df$FRQ,
  b    = df$mtag_beta,
  se   = df$mtag_se,
  p    = df$mtag_pval,
  n    = df$N
)

fwrite(df1, "out_Depression_gwas.ma", sep = "\t", quote = FALSE, row.names = FALSE)
cat("Saved SMR-format GWAS file: out_Depression_gwas.ma\n")
