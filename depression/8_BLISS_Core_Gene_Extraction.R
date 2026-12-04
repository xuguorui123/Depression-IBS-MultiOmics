# ============================================================
# Extract core-gene associations from BLISS proteome-wide results.
# ============================================================

if (!require("data.table")) install.packages("data.table")
library(data.table)

# Absolute project data directory; replace with your local path.
BASE_DIR <- "/path/to/project_data/depression_ibs"
KEY_GENES_FILE <- file.path(BASE_DIR, "Depression_MTAG_KeyGenes_AllMethods_FDR05.txt")
if (!file.exists(KEY_GENES_FILE)) stop("Core-gene intersection file not found: ", KEY_GENES_FILE)
key_genes_df <- fread(KEY_GENES_FILE, header = TRUE)
core_genes_list <- unique(key_genes_df$symbol)
cat(sprintf("Loaded %d core genes.\n", length(core_genes_list)))

output_dir <- file.path(BASE_DIR, "BLISS")

# Completed BLISS result files for three plasma proteome models.
model_files <- c(
  "Depression_MTAG_BLISS_ARIC_EA.finished",
  "Depression_MTAG_BLISS_deCODE.finished",
  "Depression_MTAG_BLISS_UKBPPP_EUR.finished"
)

for (f in model_files) {
  file_path <- file.path(output_dir, f)
  if (!file.exists(file_path)) {
    warning("file is missing,skip:", file_path)
    next
  }

  results <- fread(file_path)

  significant_all <- results[p < 0.05 & model_r2 > 0.01]

  core_results <- significant_all[protein %in% core_genes_list]

  significant_all <- significant_all[order(p)]
  core_results <- core_results[order(p)]

  model_name <- gsub("^Depression_MTAG_BLISS_|\\.finished$", "", f)

  cat("BLISS model:", model_name, "===\n")
  cat("Significant associations:", nrow(significant_all), "\n")
  cat("Core-gene associations:", nrow(core_results), "\n")
  if (nrow(core_results) > 0) {
    cat("core genes:", paste(core_results$protein, collapse = ", "), "\n")
  }

  fwrite(significant_all, file.path(output_dir, paste0("Positive_Results_", model_name, ".csv")))
  fwrite(core_results, file.path(output_dir, paste0("Core_Genes_", model_name, ".csv")))
}

cat("BLISS core-gene extraction completed.\nOutput directory:", output_dir, "\n")
