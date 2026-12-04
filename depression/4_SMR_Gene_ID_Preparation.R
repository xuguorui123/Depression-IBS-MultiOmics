# ============================================================
# Prepare Ensembl IDs for SMR analysis of core genes.
# Reads gencode_id.txt and writes the filtered ensemble.txt table.
# ============================================================

# Absolute directories are required because this script changes directory.
SMR_DIR <- "/path/to/project_data/smr"
BASE_DIR <- "/path/to/project_data/depression_ibs"
setwd(SMR_DIR)

data0 <- read.table("gencode_id.txt", header = TRUE, sep = "\t")

# Load the core-gene intersection table.
KEY_GENES_FILE <- file.path(BASE_DIR, "Depression_MTAG_KeyGenes_AllMethods_FDR05.txt")
if (!file.exists(KEY_GENES_FILE)) stop("Core-gene intersection file not found: ", KEY_GENES_FILE)
key_genes_df <- read.table(KEY_GENES_FILE, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
core_genes <- unique(key_genes_df$symbol)
cat(sprintf("Loaded %d core genes: %s\n", length(core_genes),
            paste(head(core_genes, 10), collapse = ", ")))

# Retain gencode records for the core genes.
data1 <- data.frame(gene = core_genes, stringsAsFactors = FALSE)
data2 <- merge(data0, data1, by = "gene")
write.table(data2, "ensemble.txt", sep = "\t", quote = FALSE, row.names = FALSE)

cat(sprintf("Wrote %d gene records to ensemble.txt\n", nrow(data2)))
