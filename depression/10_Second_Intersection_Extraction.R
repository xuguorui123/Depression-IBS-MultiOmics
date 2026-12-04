# ============================================================
# Summarize gene evidence across TWAS, SMR, PWAS, and COLOC.
# Retain genes supported by at least two evidence sources.
# ============================================================

library(data.table)

# Absolute project data directory; replace with your local path.
BASE_DIR <- "/path/to/project_data/depression_ibs"
KEY_GENES_FILE <- file.path(BASE_DIR, "Depression_MTAG_KeyGenes_AllMethods_FDR05.txt")
if (!file.exists(KEY_GENES_FILE)) stop("Core-gene intersection file not found: ", KEY_GENES_FILE)
key_genes <- fread(KEY_GENES_FILE, header = TRUE)
cat(sprintf("Four-method key genes: %d\n", nrow(key_genes)))

# Extract unique genes from one evidence source.
collect_genes <- function(file_path, gene_col) {
  if (!file.exists(file_path)) {
    cat(sprintf("  [skip] file is missing: %s\n", file_path))
    return(character(0))
  }
  df <- fread(file_path, header = TRUE)
  if (!gene_col %in% colnames(df)) {
    cat(sprintf("  [skip] column '%s' is absent from %s\n", gene_col, basename(file_path)))
    return(character(0))
  }
  genes <- unique(na.omit(df[[gene_col]]))
  cat(sprintf("  %s: %d genes\n", basename(file_path), length(genes)))
  return(genes)
}

all_sets <- list()

# TWAS
twas_file <- file.path(BASE_DIR, "TWAS/final_summary/Depression_core_genes_results.tsv")
all_sets$TWAS <- collect_genes(twas_file, "Symbol")

# SMR
smr_file <- file.path(BASE_DIR, "SMR/Depression_smr_core_genes_per_tissue_fdr_corrected.csv")
all_sets$SMR <- collect_genes(smr_file, "gene")

# PWAS
pwas_file <- file.path(BASE_DIR, "PWAS/Depression_target_genes.csv")
all_sets$PWAS <- collect_genes(pwas_file, "ID")

# COLOC
coloc_file <- file.path(BASE_DIR, "coloc/Significant_Positive_Coloc_Results.csv")
all_sets$COLOC <- collect_genes(coloc_file, "Gene")

# Genes supported by all four upstream methods.
all_sets$FourMethod <- unique(key_genes$symbol)

# Report per-source gene counts.
cat("Genes detected per evidence source:\n")
for (nm in names(all_sets)) {
  cat(sprintf("  %-12s: %3d genes\n", nm, length(all_sets$nm)))
}

# Consensus genes require support from at least two sources.
all_genes_table <- table(unlist(lapply(all_sets, toupper)))
consensus_genes <- names(all_genes_table[all_genes_table >= 2])
cat(sprintf("Consensus genes supported by at least two sources: %d\n", length(consensus_genes)))
cat(paste(sort(consensus_genes), collapse = ", "), "\n")

# Save the consensus gene table.
out_df <- data.frame(
  Gene = sort(consensus_genes),
  Evidence_Count = as.integer(all_genes_table[sort(consensus_genes)]),
  stringsAsFactors = FALSE
)
fwrite(out_df, file.path(BASE_DIR, "MultiOmics_Consensus_Genes.txt"),
       sep = "\t", quote = FALSE, row.names = FALSE)
cat("Saved multi-omics consensus genes:", file.path(BASE_DIR, "MultiOmics_Consensus_Genes.txt"), "\n")
