# ============================================================
# Extract TWAS results for the four-method core genes.
# The core-gene list is read from the upstream intersection table.
# ============================================================

library(data.table)

# Absolute project data directory; replace with your local path.
BASE_DIR <- "/path/to/project_data/depression_ibs"
KEY_GENES_FILE <- file.path(BASE_DIR, "Depression_MTAG_KeyGenes_AllMethods_FDR05.txt")

if (!file.exists(KEY_GENES_FILE)) {
  stop("Core-gene intersection file not found: ", KEY_GENES_FILE,
       "\nRun the four-method intersection step first.")
}

key_genes_df <- fread(KEY_GENES_FILE, header = TRUE)
if (!"symbol" %in% colnames(key_genes_df)) {
  stop("The core-gene intersection table is missing the 'symbol' column.")
}

core_genes <- unique(key_genes_df$symbol)
cat(sprintf("Loaded %d core genes: %s %s\n",
            length(core_genes),
            paste(head(core_genes, 10), collapse = ", "),
            if (length(core_genes) > 10) "..." else ""))

# TWAS summary directory.
input_dir   <- file.path(BASE_DIR, "TWAS/final_summary")
input_file  <- file.path(input_dir, "Depression_comprehensive_results.tsv")
output_file <- file.path(input_dir, "Depression_core_genes_results.tsv")

# Check for malformed rows caused by line wrapping.
cat("Reading TWAS summary and checking row integrity...\n")
raw_lines <- readLines(input_file, warn = FALSE)

broken_lines_idx <- grep("^\t", raw_lines)
if (length(broken_lines_idx) > 0) {
  cat(sprintf("Processed %d records.\n", length(broken_lines_idx)))
  raw_lines[broken_lines_idx - 1] <- paste0(raw_lines[broken_lines_idx - 1], raw_lines[broken_lines_idx])
  raw_lines <- raw_lines[-broken_lines_idx]
  cat("Malformed rows repaired.\n")
} else {
  cat("No malformed rows detected.\n")
}

# Parse the repaired table.
cat("Parsing TWAS summary table...\n")
df <- fread(text = raw_lines, sep = "\t", quote = "")

# Match core genes to TWAS records.
core_genes_upper <- toupper(core_genes)
subset_df <- df[toupper(Symbol) %in% core_genes_upper]

found_genes <- unique(toupper(subset_df$Symbol))
missing_genes <- setdiff(core_genes_upper, found_genes)

if (length(missing_genes) > 0) {
  cat("\nCore genes absent from TWAS results:", length(missing_genes), "\n")
  cat(paste(missing_genes, collapse = ", "), "\n")
} else {
  cat(sprintf("All %d core genes were found in the TWAS results.\n", length(core_genes)))
}

# Save extracted results.
fwrite(subset_df, output_file, sep = "\t", row.names = FALSE, quote = FALSE)

cat("\n--------------------------------------\n")
cat("TWAS core-gene extraction completed.\n")
cat("Total repaired rows:", nrow(df), "\n")
cat("Core-gene rows:", nrow(subset_df), "\n")
cat("Saved results:", output_file, "\n")
cat("--------------------------------------\n")
