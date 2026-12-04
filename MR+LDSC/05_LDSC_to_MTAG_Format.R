# ============================================================
# 05 - Convert LDSC files to MTAG format (Depression and IBS)
# Outputs: Depression_LDSC_MTAG.txt, IBS_LDSC_MTAG.txt
# ============================================================

library(data.table)

PROJECT_DATA_DIR <- "/path/to/project_data/depression_ibs"
setwd(PROJECT_DATA_DIR)

# --- Depression ---
cat("INFO: Converting Depression LDSC to MTAG format.\n")
dep <- fread("Depression_LDSC.txt")
dep_mtag <- data.frame(
  snpid = dep$SNP,
  chr   = dep$CHR,
  bpos  = dep$BP,
  a1    = dep$A1,
  a2    = dep$A2,
  freq  = dep$FRQ,
  z     = dep$BETA / dep$SE,
  pval  = dep$P,
  n     = 494164,
  stringsAsFactors = FALSE
)
dep_mtag <- dep_mtag[complete.cases(dep_mtag), ]
fwrite(dep_mtag, "Depression_LDSC_MTAG.txt", sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("INFO: Depression MTAG file written (%d SNPs).\n", nrow(dep_mtag)))

# --- IBS ---
cat("INFO: Converting IBS LDSC to MTAG format.\n")
ibs <- fread("IBS_LDSC.txt")
ibs_mtag <- data.frame(
  snpid = ibs$SNP,
  chr   = ibs$CHR,
  bpos  = ibs$BP,
  a1    = ibs$A1,
  a2    = ibs$A2,
  freq  = ibs$FRQ,
  z     = ibs$BETA / ibs$SE,
  pval  = ibs$P,
  n     = 486601,
  stringsAsFactors = FALSE
)
ibs_mtag <- ibs_mtag[complete.cases(ibs_mtag), ]
fwrite(ibs_mtag, "IBS_LDSC_MTAG.txt", sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("INFO: IBS MTAG file written (%d SNPs).\n", nrow(ibs_mtag)))

cat("\nINFO: LDSC to MTAG format conversion completed.\n")
