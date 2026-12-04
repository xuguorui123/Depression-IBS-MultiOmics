# ==============================================================
# Prepare all input files in one streaming pass over the 1.05 GB MTAG file.
# Outputs:
#   SMR/IBS_MTAG.ma                SNP A1 A2 freq b se p n   (SMR)
#   PWAS/IBS_MTAG_PWAS.txt         SNP A1 A2 Z N
#   BLISS/IBS_MTAG_ready.sumstats  SNP A1 A2 Z N
#   TWAS/depression_IBS.sumstats   SNP A1 A2 Z N
#   COLOC/gwas_for_coloc.txt       SNP CHR BP A1 A2 Z N FRQ b se p
# ==============================================================
suppressPackageStartupMessages(library(data.table))
BASE <- "/path/to/project_data/ibs"
IN   <- file.path(BASE, "Depression_IBS_MTAG_res_trait_2.txt")
dir.create(file.path(BASE,"logs"), showWarnings=FALSE)
for (d in c("SMR","PWAS","BLISS","TWAS","COLOC")) dir.create(file.path(BASE,d), showWarnings=FALSE)

hdr <- names(fread(IN, nrows=0, showProgress=FALSE))
cat("Input columns:", paste(hdr, collapse=", "), "\n")
need <- c("SNP","CHR","BP","A1","A2","Z","N","FRQ","mtag_beta","mtag_se","mtag_pval")
stopifnot(all(need %in% hdr))
idx <- match(need, hdr)

f_smr   <- file.path(BASE,"SMR","IBS_MTAG.ma")
f_pwas  <- file.path(BASE,"PWAS","IBS_MTAG_PWAS.txt")
f_bliss <- file.path(BASE,"BLISS","IBS_MTAG_ready.sumstats")
f_twas  <- file.path(BASE,"TWAS","depression_IBS.sumstats")
f_coloc <- file.path(BASE,"COLOC","gwas_for_coloc.txt")
unlink(c(f_smr,f_pwas,f_bliss,f_twas,f_coloc))

writeLines("SNP\tA1\tA2\tfreq\tb\tse\tp\tn",                      f_smr)
writeLines("SNP\tA1\tA2\tZ\tN",                                  f_pwas)
writeLines("SNP\tA1\tA2\tZ\tN",                                  f_bliss)
writeLines("SNP\tA1\tA2\tZ\tN",                                  f_twas)
writeLines("SNP\tCHR\tBP\tA1\tA2\tZ\tN\tFRQ\tb\tse\tp",          f_coloc)

CHUNK <- 1000000L; n_read <- 0L; n_ok <- 0L
repeat{
  dt <- fread(IN, select=idx, header=FALSE, skip=1+n_read, nrows=CHUNK,
              showProgress=FALSE, data.table=TRUE)
  if (nrow(dt)==0L) break
  setnames(dt, need)
  for (cc in c("FRQ","mtag_beta","mtag_se","mtag_pval","Z")) dt[[cc]] <- as.numeric(dt[[cc]])
  dt$BP <- as.integer(dt$BP); dt$CHR <- as.integer(dt$CHR)
  dt$N  <- as.integer(round(as.numeric(dt$N)))
  bad <- !is.finite(dt$Z) | is.na(dt$N) | dt$N<=0 | is.na(dt$BP) |
         is.na(dt$A1) | is.na(dt$A2) | nchar(dt$A1)!=1 | nchar(dt$A2)!=1
  if (any(bad)) dt <- dt[!bad]
  if (nrow(dt)>0L){
    fwrite(dt[,.(SNP,A1,A2,freq=FRQ,b=mtag_beta,se=mtag_se,p=mtag_pval,n=N)],
           f_smr, sep="\t", col.names=FALSE, quote=FALSE, append=TRUE)
    fwrite(dt[,.(SNP,A1,A2,Z,N)], f_pwas,  sep="\t", col.names=FALSE, quote=FALSE, append=TRUE)
    fwrite(dt[,.(SNP,A1,A2,Z,N)], f_bliss, sep="\t", col.names=FALSE, quote=FALSE, append=TRUE)
    fwrite(dt[,.(SNP,A1,A2,Z,N)], f_twas,  sep=" ",  col.names=FALSE, quote=FALSE, append=TRUE)
    fwrite(dt[,.(SNP,CHR,BP,A1,A2,Z,N,FRQ,b=mtag_beta,se=mtag_se,p=mtag_pval)],
           f_coloc, sep="\t", col.names=FALSE, quote=FALSE, append=TRUE)
    n_ok <- n_ok + nrow(dt)
  }
  n_read <- n_read + nrow(dt)
  cat(sprintf("Wrote %s SNPs (read %s rows).\n",
              format(n_ok, big.mark=","), format(n_read, big.mark=",")))
  if (nrow(dt) < CHUNK) break
}
cat("\n=== Total SNPs written:", format(n_ok, big.mark=","), "===\n")
for (f in c(f_smr,f_pwas,f_bliss,f_twas,f_coloc))
  cat(sprintf("  %-45s %s bytes\n", basename(f), format(file.info(f)$size, big.mark=",")))
cat("Input preparation complete.\n")
