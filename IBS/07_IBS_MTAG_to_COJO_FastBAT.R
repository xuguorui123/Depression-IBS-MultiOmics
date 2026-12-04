# ============================================================
# Step 07: Convert MTAG results to COJO and FastBAT formats
# (IBS comorbidity, trait_2).
# Input: IBS/Depression_IBS_MTAG_res_trait_2.txt
# Output: IBS/IBS.cojo, IBS/IBS_FastBAT.ma
#
# Columns: 1=SNP 2=CHR 3=BP 4=A1 5=A2 6=Z 7=N
#          8=FRQ 9=mtag_beta 10=mtag_se 11=mtag_z 12=mtag_pval
# ============================================================

suppressMessages(library(data.table))

BASE_DIR   <- "/path/to/project_data/ibs"
INPUT_FILE <- file.path(BASE_DIR, "Depression_IBS_MTAG_res_trait_2.txt")
OUT_DIR    <- file.path(BASE_DIR, "MTAG")
OUT_PREFIX <- "IBS"

if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)
setwd(OUT_DIR)

# Match columns by name so header changes are detected.
hdr <- names(fread(INPUT_FILE, nrows = 0, showProgress = FALSE))
cat("Detected columns:", paste(hdr, collapse = ", "), "\n")

pick <- function(pat) {
  hit <- hdr[grepl(pat, hdr, ignore.case = TRUE)]
  if (length(hit) == 0) {
    stop(sprintf("No column matches pattern '%s'. Actual columns: %s",
                 pat, paste(hdr, collapse = ", ")))
  }
  hit[1]
}
snp_col  <- pick("^SNP$");  a1_col <- pick("^A1$");  a2_col <- pick("^A2$")
frq_col  <- pick("^FRQ$");  n_col  <- pick("^N$")
beta_col <- pick("^mtag_beta$"); se_col <- pick("^mtag_se$"); pval_col <- pick("^mtag_pval$")

# Stream the large file in chunks to avoid loading it all into memory.
CHUNK <- 500000
cojo_path    <- file.path(BASE_DIR, paste0(OUT_PREFIX, ".cojo"))
fastbat_path <- file.path(BASE_DIR, paste0(OUT_PREFIX, "_FastBAT.ma"))

cojo_con    <- file(cojo_path, "w")
fastbat_con <- file(fastbat_path, "w")
writeLines("SNP\tA1\tA2\tfreq\tb\tse\tp\tN", cojo_con)

n_total <- 0; n_kept <- 0
first <- TRUE
repeat {
  dt <- tryCatch(
    fread(INPUT_FILE, select = c(snp_col, a1_col, a2_col, frq_col,
                                 beta_col, se_col, pval_col, n_col),
          skip = 1 + n_total, nrows = CHUNK, header = FALSE,
          showProgress = FALSE, data.table = TRUE),
    error = function(e) NULL)
  if (is.null(dt) || nrow(dt) == 0) break
  n_total <- n_total + nrow(dt)
  setnames(dt, c("SNP","A1","A2","freq","b","se","p","N"))

  # Convert to numeric and drop incomplete rows.
  for (cc in c("freq","b","se","p","N")) dt[[cc]] <- suppressWarnings(as.numeric(dt[[cc]]))
  dt <- dt[complete.cases(dt)]
  dt <- dt[N > 0 & freq > 0 & freq < 1 & se > 0 & p >= 0 & p <= 1]
  if (nrow(dt) == 0) next

  # FastBAT output is space-separated.
  fwrite(dt, fastbat_path, sep = " ", quote = FALSE, col.names = FALSE, append = !first)
  # COJO output is tab-separated.
  fwrite(dt, cojo_path,    sep = "\t", quote = FALSE, col.names = FALSE, append = TRUE)

  n_kept <- n_kept + nrow(dt)
  first <- FALSE
  cat(sprintf("Scanned %d rows; retained %d SNPs.\n", n_total, n_kept))
  if (nrow(dt) < CHUNK) break
}
close(cojo_con); close(fastbat_con)

cat("\n========================================\n")
cat(sprintf("Total MTAG rows read: %d\n", n_total))
cat(sprintf("SNPs written: %d\n", n_kept))
cat(sprintf("COJO    : %s\n", cojo_path))
cat(sprintf("FastBAT : %s\n", fastbat_path))
cat("========================================\n")
