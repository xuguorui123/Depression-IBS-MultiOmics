# ==============================================================
# Prepare all multi-omics inputs for depression-IBS comorbidity.
# Primary input: Depression_IBS_MTAG_res_trait_2.txt (full data).
# Outputs: sumstats and matrix files required by each module.
# ==============================================================
suppressPackageStartupMessages(library(data.table))
BASE <- "/path/to/project_data/ibs"
IN   <- file.path(BASE, "Depression_IBS_MTAG_res_trait_2.txt")
LOG  <- file.path(BASE, "logs")
dir.create(LOG, showWarnings = FALSE)
cat("Preparing multi-omics inputs...\n")
hdr <- names(fread(IN, nrows = 0, showProgress = FALSE))
cat("Input columns:", paste(hdr, collapse = ", "), "\n")

need <- c("SNP","CHR","BP","A1","A2","Z","N","FRQ","mtag_beta","mtag_se","mtag_pval")
stopifnot(all(need %in% hdr))
idx <- match(need, hdr)
CHUNK <- 1000000L
n_read <- 0L; n_wrote <- 0L

# Output files.
f_smr   <- file.path(BASE,"SMR","IBS_MTAG.ma")            # SMR: SNP A1 A2 freq b se p n
f_pwas  <- file.path(BASE,"PWAS","IBS_MTAG_PWAS.txt")     # PWAS: SNP A1 A2 Z N
f_bliss <- file.path(BASE,"BLISS","IBS_MTAG_ready.sumstats") # BLISS: SNP A1 A2 Z N
unlink(c(f_smr,f_pwas,f_bliss))

w_smr  <- file(f_smr,"w");  writeLines("SNP\tA1\tA2\tfreq\tb\tse\tp\tn", w_smr)
w_pwas <- file(f_pwas,"w"); writeLines("SNP\tA1\tA2\tZ\tN",             w_pwas)
w_bliss<- file(f_bliss,"w");writeLines("SNP\tA1\tA2\tZ\tN",            w_bliss)

repeat{
  dt <- fread(IN, select = idx, header = FALSE, skip = 1 + n_read,
              nrows = CHUNK, showProgress = FALSE, data.table = TRUE)
  if (nrow(dt) == 0L) break
  setnames(dt, need)
  for (cc in c("FRQ","mtag_beta","mtag_se","mtag_pval","Z")) dt[[cc]] <- as.numeric(dt[[cc]])
  dt$BP <- as.integer(dt$BP)
  dt$N  <- as.integer(round(as.numeric(dt$N)))
  dt$CHR <- as.integer(dt$CHR)

  bad <- !is.finite(dt$Z) | is.na(dt$N) | dt$N <= 0 |
         !grepl("^rs", dt$SNP) | is.na(dt$BP) |
         nchar(dt$A1) != 1 | nchar(dt$A2) != 1
  if (any(bad)) dt <- dt[!bad]
  if (nrow(dt) == 0L) break

  # SMR .ma
  fwrite(dt[, .(SNP, A1, A2, freq = FRQ, b = mtag_beta, se = mtag_se, p = mtag_pval, n = N)],
         w_smr, sep = "\t", col.names = FALSE, quote = FALSE, append = TRUE)
  # PWAS / BLISS: SNP A1 A2 Z N
  fwrite(dt[, .(SNP, A1, A2, Z, N)], w_pwas,  sep = "\t", col.names = FALSE, quote = FALSE, append = TRUE)
  fwrite(dt[, .(SNP, A1, A2, Z, N)], w_bliss, sep = "\t", col.names = FALSE, quote = FALSE, append = TRUE)

  n_read  <- n_read + nrow(dt)
  n_wrote <- n_wrote + nrow(dt)
  if (n_wrote %% 2000000L < CHUNK) cat(sprintf("  ... written %s rows\n", format(n_wrote, big.mark=",")))
  if (nrow(dt) < CHUNK) break
}
close(w_smr); close(w_pwas); close(w_bliss)
cat("\nTotal rows written:", format(n_wrote, big.mark=","), "\n")
cat("Rows missing chromosome, position, or other required fields were excluded.\n")
saveRDS(dt, file.path(BASE,"data_phase5_tail.rds")) # Save the final chunk.
cat("Input preparation complete.\n")
