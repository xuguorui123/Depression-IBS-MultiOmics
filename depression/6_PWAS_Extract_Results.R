# ============================================================
# Extract core-gene associations from chromosome-level PWAS results.
# ============================================================

# Absolute project data directory; replace with your local path.
BASE_DIR <- "/path/to/project_data/depression_ibs"
KEY_GENES_FILE <- file.path(BASE_DIR, "Depression_MTAG_KeyGenes_AllMethods_FDR05.txt")
if (!file.exists(KEY_GENES_FILE)) stop("Core-gene intersection file not found: ", KEY_GENES_FILE)
key_genes_df <- read.table(KEY_GENES_FILE, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
core_genes <- unique(key_genes_df$symbol)
cat(sprintf("Loaded %d core genes.\n", length(core_genes)))

# PWAS result and output paths.
results_dir <- file.path(BASE_DIR, "PWAS/result/Depression")
output_dir  <- file.path(BASE_DIR, "PWAS")

# Locate chromosome-level result files, including the MHC result.
file_pattern <- "^chr.*\\.out(\\.MHC)?$"
all_files <- list.files(results_dir, pattern = file_pattern, full.names = TRUE)
if (length(all_files) == 0) stop("No PWAS result file was found in: ", results_dir)
cat("PWAS result files found:", length(all_files), "\n")

# Collect records whose protein ID matches a core gene.
matched_results <- data.frame()
for (f in all_files) {
  res <- tryCatch(
    read.table(f, header = TRUE, sep = "\t", stringsAsFactors = FALSE,
               check.names = FALSE, quote = "", fill = TRUE),
    error = function(e) return(NULL)
  )
  if (is.null(res)) next
  if (!"ID" %in% colnames(res)) next

  res$ID <- trimws(res$ID)
  matched <- res[res$ID %in% core_genes, ]
  if (nrow(matched) > 0) {
    matched$Source_File <- basename(f)
    matched_results <- rbind(matched_results, matched)
  }
}

# --- output ---
if (nrow(matched_results) > 0) {
  if ("PWAS.P" %in% colnames(matched_results)) matched_results$PWAS.P <- as.numeric(matched_results$PWAS.P)
  if ("PWAS.Z" %in% colnames(matched_results)) matched_results$PWAS.Z <- as.numeric(matched_results$PWAS.Z)

  cat("Matched PWAS records:", nrow(matched_results), "\n")

  display_cols <- intersect(c("ID", "CHR", "PWAS.Z", "PWAS.P"), colnames(matched_results))
  print(matched_results[, display_cols])

  if ("PWAS.P" %in% colnames(matched_results)) {
    sig_count <- sum(matched_results$PWAS.P < 0.05, na.rm = TRUE)
    cat("PWAS associations at P < 0.05:", sig_count, "\n")

    sig_genes <- unique(matched_results$ID[which(matched_results$PWAS.P < 0.05)])
    if (length(sig_genes) > 0) {
      cat("Significant PWAS genes:", paste(sig_genes, collapse = ", "), "\n")
    }
  }

  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  output_csv <- file.path(output_dir, "Depression_target_genes.csv")
  write.csv(matched_results, file = output_csv, row.names = FALSE)
  cat("Saved core-gene PWAS results:", output_csv, "\n")
} else {
  cat("No core gene was found in the PWAS results.\n")
}
