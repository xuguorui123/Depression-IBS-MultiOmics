# ==============================================================
# Step 4.1: Independent-cohort validation in FinnGen
# for depression-IBS comorbidity.
# --------------------------------------------------------------
# input:
#   Intersect/IBS_core_genes_MHC_excluded.txt   (core genes and driver rsIDs)
#   Depression_IBS_MTAG_res_trait_2.txt         (MTAG baseline effects)
#   finn-b-K11_IBS.clean.vcf.gz                 (independent FinnGen R cohort, GRCh37)
# output:
#   Validation/IBS_MTAG_Rep_Validation_Results.csv
#   Validation/IBS_Validated_rsIDs.txt
# Key logic:
#   FORMAT = ES:SE:LP:AF[:ID]  ->  separate(extra="drop")
#   Rep_Pval = 10^(-Rep_LP)
#   Allele alignment: Keep / Flip / Ambiguous/Mismatch.
#   Validation passes when Rep_Pval < 0.05 and the effect directions agree.
# ==============================================================
suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
})

BASE_DIR <- "/path/to/project_data/ibs"
OUT_DIR  <- file.path(BASE_DIR, "Validation")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

F_CORE  <- file.path(BASE_DIR, "Intersect", "IBS_core_genes_MHC_excluded.txt")
F_MTAG  <- file.path(BASE_DIR, "Depression_IBS_MTAG_res_trait_2.txt")
F_REP   <- file.path(BASE_DIR, "finn-b-K11_IBS.clean.vcf.gz")
F_OUT   <- file.path(OUT_DIR, "IBS_MTAG_Rep_Validation_Results.csv")
F_RSID  <- file.path(OUT_DIR, "IBS_Validated_rsIDs.txt")

cat("========================================================\n")
cat("Step 4.1: FinnGen independent-cohort validation\n")
cat("========================================================\n")

for (f in c(F_CORE, F_MTAG, F_REP)) {
  if (!file.exists(f)) stop("Missing required input file: ", f)
  cat(sprintf("[OK] Input: %s (%s bytes)\n", basename(f),
              format(file.info(f)$size, big.mark = ",")))
}

# --------------------------------------------------------------
# 1. Read the core-gene table and collect unique driver rsIDs.
# --------------------------------------------------------------
core <- fread(F_CORE, header = TRUE, sep = "\t", data.table = FALSE)
cat("\nCore-gene count:", nrow(core), "\n")
cat("Core genes:", paste(core$symbol, collapse = ", "), "\n")

rsid_all <- unlist(strsplit(as.character(core$rsIDs_from_COJO_or_Lead), "[;,]"))
rsid_all <- trimws(rsid_all)
rsid_all <- rsid_all[!is.na(rsid_all) & rsid_all != "" & rsid_all != "NA"]
target_snps <- unique(rsid_all)
cat("Unique driver SNPs:", length(target_snps), "\n")
cat("Target rsIDs:", paste(sort(target_snps), collapse = ", "), "\n")

# Map each core gene to its driver rsIDs for result annotation.
gene_map <- do.call(rbind, lapply(seq_len(nrow(core)), function(i) {
  rs <- trimws(unlist(strsplit(as.character(core$rsIDs_from_COJO_or_Lead[i]), "[;,]")))
  rs <- rs[!is.na(rs) & rs != "" & rs != "NA"]
  if (length(rs) == 0) return(NULL)
  data.frame(rsID = rs, Gene = core$symbol[i], stringsAsFactors = FALSE)
}))

# --------------------------------------------------------------
# 2. Extract baseline variant information from the MTAG results.
# --------------------------------------------------------------
cat("\nExtracting baseline statistics from MTAG results...\n")
mtag_data <- fread(F_MTAG, header = TRUE,
                   select = c("SNP", "CHR", "BP", "A1", "A2",
                              "mtag_beta", "mtag_se", "mtag_pval"),
                   showProgress = FALSE, data.table = FALSE)
mtag_subset <- mtag_data[mtag_data$SNP %in% target_snps, ]
cat("MTAG matches:", nrow(mtag_subset), "/", length(target_snps), "\n")

# --------------------------------------------------------------
# 3. Stream through the FinnGen VCF to extract target loci.
# --------------------------------------------------------------
cat("\nExtracting target loci from FinnGen (streaming; this may take several minutes)...\n")

con <- gzfile(F_REP, "rt")
on.exit(close(con), add = TRUE)

header_line <- NULL
rep_rows <- list()
n_scanned <- 0L

repeat {
  chunk <- readLines(con, n = 200000L, warn = FALSE)
  if (length(chunk) == 0L) break
  n_scanned <- n_scanned + length(chunk)

  if (is.null(header_line)) {
    idx_hdr <- which(startsWith(chunk, "#CHROM"))
    if (length(idx_hdr) == 0L) next
    header_line <- chunk[idx_hdr[1]]
    chunk <- chunk[-seq_len(idx_hdr[1])]
  }
  if (length(chunk) == 0L) next

  hit <- grepl(paste0("\t(", paste(target_snps, collapse = "|"), ")\t"), chunk)
  if (any(hit)) rep_rows[[length(rep_rows) + 1L]] <- chunk[hit]
  if (n_scanned %% 2000000L < 200000L) {
    cat(sprintf("   ...approximately %s lines scanned\n",
                format(n_scanned, big.mark = ",")))
  }
}
close(con)

hdr_cols <- strsplit(sub("^#CHROM", "CHROM", header_line), "\t")[[1]]
cat("VCF header columns:", paste(hdr_cols, collapse = ", "), "\n")
cat("Total lines scanned:", format(n_scanned, big.mark = ","), "\n")

rep_hits <- unlist(rep_rows)
cat("FinnGen target-SNP matches:", length(rep_hits), "/", length(target_snps), "\n")

if (length(rep_hits) == 0L) {
  stop("No target rsIDs were found in FinnGen; check rsID version consistency.")
}

Rep_data <- fread(text = c(header_line, rep_hits), header = TRUE, sep = "\t",
                  data.table = FALSE, check.names = FALSE)
# fread converts "#CHROM" to "X.CHROM"; restore the standard column name.
if (!"CHROM" %in% colnames(Rep_data)) {
  old <- intersect(c("X.CHROM", "#CHROM", "CHROM"), colnames(Rep_data))
  if (length(old) > 0) colnames(Rep_data)[colnames(Rep_data) == old[1]] <- "CHROM"
}
if (!"CHROM" %in% colnames(Rep_data)) {
  stop("Cannot locate the CHROM column. Actual columns: ",
       paste(colnames(Rep_data), collapse = ", "))
}

# --------------------------------------------------------------
# 4. Split the variable-length FORMAT column: ES:SE:LP:AF[:ID].
# --------------------------------------------------------------
last_col_name <- colnames(Rep_data)[ncol(Rep_data)]
cat("Merged-data column:", last_col_name, "\n")

Rep_clean <- Rep_data %>%
  separate(!!sym(last_col_name),
           into = c("Rep_Beta", "Rep_SE", "Rep_LP", "Rep_AF"),
           sep = ":",
           extra = "drop",
           convert = TRUE) %>%
  mutate(
    Rep_Pval = 10^(-Rep_LP) # LP is -log10(P).
  ) %>%
  select(CHROM, POS, ID, REF, ALT, Rep_Beta, Rep_SE, Rep_Pval, Rep_AF)

cat("Rows after cleaning:", nrow(Rep_clean), "\n")

# --------------------------------------------------------------
# 5. Merge datasets and align alleles.
# --------------------------------------------------------------
cat("\nAligning alleles and comparing validation results...\n")

validation_df <- merge(mtag_subset, Rep_clean, by.x = "SNP", by.y = "ID")

validation_df <- validation_df %>%
  mutate(
    Allele_Action = case_when(
      A1 == ALT & A2 == REF ~ "Keep",
      A1 == REF & A2 == ALT ~ "Flip",
      TRUE ~ "Ambiguous/Mismatch"
    ),
    Rep_Beta_Aligned = case_when(
      Allele_Action == "Keep" ~ Rep_Beta,
      Allele_Action == "Flip" ~ -Rep_Beta,
      TRUE ~ NA_real_
    ),
    Is_Sig_in_Rep      = Rep_Pval < 0.05,
    Is_Direction_Match = sign(mtag_beta) == sign(Rep_Beta_Aligned),
    Validated_Successfully = Is_Sig_in_Rep & Is_Direction_Match
  ) %>%
  select(SNP, CHR, BP,
         MTAG_A1 = A1, MTAG_A2 = A2, MTAG_Beta = mtag_beta, MTAG_P = mtag_pval,
         Rep_ALT = ALT, Rep_REF = REF, Rep_Beta_Raw = Rep_Beta, Rep_P = Rep_Pval,
         Allele_Action, Rep_Beta_Aligned,
         Is_Sig_in_Rep, Is_Direction_Match, Validated_Successfully)

validation_df <- merge(validation_df, gene_map, by.x = "SNP", by.y = "rsID", all.x = TRUE)
validation_df <- validation_df[order(validation_df$Validated_Successfully,
                                     validation_df$Rep_P, decreasing = TRUE), ]

fwrite(validation_df, F_OUT)
cat("\nValidation table written:", F_OUT, "(", nrow(validation_df), "rows)\n")

# --------------------------------------------------------------
# 6. Write the rsIDs that passed validation.
# --------------------------------------------------------------
pass <- validation_df[validation_df$Validated_Successfully %in% TRUE, ]
writeLines(sort(unique(pass$SNP)), F_RSID)
cat("Validated rsID list written:", F_RSID,
    "(", length(unique(pass$SNP)), "rsIDs)\n")

# --------------------------------------------------------------
# 7. Summary
# --------------------------------------------------------------
cat("\n========================================================\n")
cat("Validation summary\n")
cat("========================================================\n")
cat("Target driver SNPs              :", length(target_snps), "\n")
cat("Matched in MTAG                 :", nrow(mtag_subset), "\n")
cat("Matched in FinnGen              :", nrow(Rep_clean), "\n")
cat("Available for allele comparison :", nrow(validation_df), "\n")
cat("  - Allele action Keep          :", sum(validation_df$Allele_Action == "Keep"), "\n")
cat("  - Allele action Flip          :", sum(validation_df$Allele_Action == "Flip"), "\n")
cat("  - Ambiguous/Mismatch   :", sum(validation_df$Allele_Action == "Ambiguous/Mismatch"), "\n")
cat("Nominally significant in FinnGen (P < 0.05):",
    sum(validation_df$Is_Sig_in_Rep %in% TRUE), "\n")
cat("Concordant effect direction     :",
    sum(validation_df$Is_Direction_Match %in% TRUE), "\n")
cat("Successful replications         :", nrow(pass), "/", nrow(validation_df), "\n")
if (nrow(pass) > 0) {
  cat("\nSuccessfully replicated SNPs:\n")
  for (i in seq_len(nrow(pass))) {
    cat(sprintf("   %-12s %-10s MTAG_beta=%+.4f  Rep_beta=%+.4f  Rep_P=%.4g  [%s]\n",
                pass$SNP[i], pass$Gene[i],
                pass$MTAG_Beta[i], pass$Rep_Beta_Aligned[i], pass$Rep_P[i],
                pass$Allele_Action[i]))
  }
}
cat("========================================================\n")
cat("Step 4.1 completed\n")
