# ==============================================================
# Step 1.1  MTAG -> COJO / FastBAT format conversion
# Fix the silent column loss caused by fread(select = column names, header = FALSE).
# ==============================================================
suppressPackageStartupMessages(library(data.table))

BASE_DIR   <- "/path/to/project_data/ibs"
INPUT_FILE <- file.path(BASE_DIR, "Depression_IBS_MTAG_res_trait_2.txt")
OUT_DIR    <- file.path(BASE_DIR, "MTAG")
COJO_OUT   <- file.path(OUT_DIR, "IBS.cojo")
FASTBAT_OUT<- file.path(OUT_DIR, "IBS_FastBAT.ma")

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# Resolve column names to column positions.
hdr <- names(fread(INPUT_FILE, nrows = 0, showProgress = FALSE))
cat("[INFO] Detected columns:", paste(hdr, collapse = ", "), "\n")

need <- c("SNP", "A1", "A2", "FRQ", "mtag_beta", "mtag_se", "mtag_pval", "N")
missing_cols <- setdiff(need, hdr)
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

idx <- match(need, hdr)
cat("[INFO] Column index mapping:",
    paste(sprintf("%s=%d", need, idx), collapse = " "), "\n")

# COJO requires integer sample size; keep the documented column order.
OUT_NAMES <- c("SNP", "A1", "A2", "freq", "b", "se", "p", "N")

# ---- 2. Write headers ----
# COJO: tab-separated with a header.
# FastBAT: space-separated without a header.
writeLines(paste(OUT_NAMES, collapse = "\t"), COJO_OUT)
unlink(FASTBAT_OUT) # Clear the previous FastBAT output.

# ---- 3. Read and write in chunks ----
CHUNK    <- 500000
n_read   <- 0L
n_wrote  <- 0L
first_fb <- TRUE

repeat {
  dt <- fread(INPUT_FILE, select = idx, header = FALSE,
              skip = 1 + n_read, nrows = CHUNK,
              showProgress = FALSE, data.table = TRUE)
  if (nrow(dt) == 0L) break

  setnames(dt, OUT_NAMES)

  # Coerce fields to their required types.
  dt$freq <- as.numeric(dt$freq)
  dt$b    <- as.numeric(dt$b)
  dt$se   <- as.numeric(dt$se)
  dt$p    <- as.numeric(dt$p)
  dt$N    <- as.integer(round(as.numeric(dt$N)))

  # Remove rows with invalid numeric values.
  bad <- !is.finite(dt$freq) | !is.finite(dt$b) | !is.finite(dt$se) |
         !is.finite(dt$p)   | is.na(dt$N)     | dt$p < 0 | dt$p > 1
  if (any(bad)) dt <- dt[!bad]

  if (nrow(dt) == 0L) break

  # Append to the COJO file; its header was written separately.
  fwrite(dt, COJO_OUT, sep = "\t", quote = FALSE, col.names = FALSE, append = TRUE)
  # Append to the FastBAT file without a header.
  fwrite(dt, FASTBAT_OUT, sep = " ", quote = FALSE, col.names = FALSE, append = !first_fb)
  first_fb <- FALSE

  # Advance by the number of rows actually read to avoid skipping past the file end.
  n_rows_block <- nrow(dt)
  n_wrote <- n_wrote + n_rows_block
  n_read  <- n_read  + n_rows_block

  cat(sprintf("[INFO] Progress: %d SNPs written.\n", n_wrote))

  # A short block marks the end of the file.
  if (n_rows_block < CHUNK) break
}

# ---- 4. Validation summary ----
cat("\n========================================\n")
cat("Rows read:", n_read, "\n")
cat("SNPs written:", n_wrote, "\n")
cat("COJO    :", COJO_OUT, "\n")
cat("FastBAT :", FASTBAT_OUT, "\n")

if (n_wrote <= 0L) stop("No SNPs were written; aborting.")
if (n_wrote != 7185549L) {
  cat(sprintf("Warning: wrote %d rows, expected 7185549; invalid rows may have been filtered.\n",
              n_wrote))
}
cat("========================================\n")
cat("[OK] Step 1.1 completed\n")
