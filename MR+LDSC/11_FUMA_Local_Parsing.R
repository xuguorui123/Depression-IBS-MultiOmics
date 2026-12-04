# ============================================================
# 11 - Parse local FUMA output (Depression)
# Reads annotated SNPs, genomic risk loci, lead SNPs, and mapped genes.
# FUMA directory: /path/to/project_data/depression_ibs/FUMA/
# Required files: annot.txt, GenomicRiskLoci.txt, leadSNPs.txt,
#          IndSigSNPs.txt, genes.txt, snps.txt
# ============================================================

library(data.table)

# Global path configuration
PROJECT_DATA_DIR <- "/path/to/project_data/depression_ibs"
FUMA_DIR <- file.path(PROJECT_DATA_DIR, "FUMA")

# Required FUMA files
fuma_files <- c(
  "annot.txt",
  "GenomicRiskLoci.txt",
  "leadSNPs.txt",
  "IndSigSNPs.txt",
  "genes.txt",
  "snps.txt"
)

cat("========================================\n")
cat("FUMA local output completeness check\n")
cat("========================================\n")

for (f in fuma_files) {
  fp <- file.path(FUMA_DIR, f)
  if (file.exists(fp)) {
    info <- file.info(fp)
    cat(sprintf("  [OK] %-35s size: %s bytes\n", f, format(info$size, big.mark = ",")))
  } else {
    cat(sprintf("  [MISSING] %-35s File not found.\n", f))
  }
}

cat("\nQuick preview of file structure\n")

# --- genes.txt ---
genes_file <- file.path(FUMA_DIR, "genes.txt")
if (file.exists(genes_file)) {
  genes_data <- fread(genes_file, nrows = 0)
  cat(sprintf("\n[genes.txt] columns: %s\n", paste(colnames(genes_data), collapse = ", ")))
  genes_full <- fread(genes_file)
  cat(sprintf("  -> row count: %d\n", nrow(genes_full)))
  # Check for columns needed by downstream intersection mapping.
  if ("IndSigSNPs" %in% colnames(genes_full) && "symbol" %in% colnames(genes_full)) {
    cat("  IndSigSNPs and symbol columns are present; intersection mapping can proceed.\n")
  } else {
    cat("  Warning: IndSigSNPs or symbol column is missing. Check the FUMA output version.\n")
  }
}

# --- leadSNPs.txt ---
lead_file <- file.path(FUMA_DIR, "leadSNPs.txt")
if (file.exists(lead_file)) {
  lead_data <- fread(lead_file, nrows = 0)
  cat(sprintf("\n[leadSNPs.txt] columns: %s\n", paste(colnames(lead_data), collapse = ", ")))
  lead_full <- fread(lead_file)
  cat(sprintf("  -> row count: %d\n", nrow(lead_full)))
  if ("rsID" %in% colnames(lead_full)) {
    cat(sprintf("  Lead SNPs (unique rsID): %d\n", length(unique(lead_full$rsID))))
  }
}

# --- annot.txt ---
annot_file <- file.path(FUMA_DIR, "annot.txt")
if (file.exists(annot_file)) {
  annot_data <- fread(annot_file, nrows = 0)
  cat(sprintf("\n[annot.txt] columns: %s\n", paste(colnames(annot_data), collapse = ", ")))
}

# --- IndSigSNPs.txt ---
indsig_file <- file.path(FUMA_DIR, "IndSigSNPs.txt")
if (file.exists(indsig_file)) {
  indsig_data <- fread(indsig_file, nrows = 5)
  cat(sprintf("\n[IndSigSNPs.txt] columns: %s\n", paste(colnames(indsig_data), collapse = ", ")))
}

# --- GenomicRiskLoci.txt ---
grl_file <- file.path(FUMA_DIR, "GenomicRiskLoci.txt")
if (file.exists(grl_file)) {
  grl_data <- fread(grl_file, nrows = 5)
  cat(sprintf("\n[GenomicRiskLoci.txt] columns: %s\n", paste(colnames(grl_data), collapse = ", ")))
}

# --- snps.txt ---
snps_file <- file.path(FUMA_DIR, "snps.txt")
if (file.exists(snps_file)) {
  snps_data <- fread(snps_file, nrows = 5)
  cat(sprintf("\n[snps.txt] columns: %s\n", paste(colnames(snps_data), collapse = ", ")))
}

cat("\n========================================\n")
cat("FUMA local output parsing completed.\n")
cat("Downstream intersection analysis will read:\n")
cat(sprintf("    - %s/genes.txt\n", FUMA_DIR))
cat(sprintf("    - %s/leadSNPs.txt\n", FUMA_DIR))
cat("========================================\n")
