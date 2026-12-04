# ==============================================================
# Four-method intersection of depression candidate genes.
# Methods: GCTA-COJO, FUMA lead SNPs, FastBAT, and MAGMA.
# output: Depression_MTAG_KeyGenes_AllMethods_FDR05.txt
# The key-gene table includes a symbol column for downstream analyses.
# ==============================================================

if (!require(VennDiagram)) install.packages("VennDiagram")
if (!require(grid)) install.packages("grid")
if (!require(org.Hs.eg.db)) install.packages("org.Hs.eg.db")

library(VennDiagram)
library(grid)
library(org.Hs.eg.db)

# Project data directory; replace with your local absolute path.
BASE_DIR  <- "/path/to/project_data/depression_ibs"
FUMA_DIR  <- file.path(BASE_DIR, "FUMA")

# FUMA annotation files.
lead_file       <- file.path(FUMA_DIR, "leadSNPs.txt")
genes_anno_file <- file.path(FUMA_DIR, "genes.txt")

# COJO, FastBAT, and MAGMA result files.
cojo_file       <- file.path(BASE_DIR, "COJO", "Depression.jma.cojo")
fastbat_file    <- file.path(BASE_DIR, "FastBAT", "Depression.gene.fastbat")
magma_raw_file  <- file.path(BASE_DIR, "MAGMA", "Depression_results.genes.out")

# Output prefix for intersection tables and figures.
OUTPUT_PREFIX <- "Depression_MTAG"

# Validate required input files.
required_files <- c(cojo_file, lead_file, genes_anno_file, fastbat_file, magma_raw_file)
for (f in required_files) {
  if (!file.exists(f)) stop(paste("Required input file not found:", f))
}

setwd(BASE_DIR)

# -----------------------------
# Map COJO and lead SNP signals to annotated genes.
# -----------------------------
cojo <- read.table(cojo_file, header = TRUE, stringsAsFactors = FALSE)
cojo_snps <- unique(trimws(cojo$SNP))

lead <- read.table(lead_file, header = TRUE, stringsAsFactors = FALSE)
lead_snps <- unique(trimws(lead$rsID))

genes_anno <- read.table(genes_anno_file, header = TRUE, stringsAsFactors = FALSE)

contains_target_snp <- function(ind_snp_str, target_snps) {
  if (is.na(ind_snp_str) || ind_snp_str == "") return(FALSE)
  snps_in_row <- unlist(strsplit(ind_snp_str, "[;,]"))
  snps_in_row <- trimws(snps_in_row)
  any(snps_in_row %in% target_snps)
}

cojo_idx <- sapply(genes_anno$IndSigSNPs, contains_target_snp, target_snps = cojo_snps)
cojo_genes <- unique(as.character(trimws(genes_anno[cojo_idx, "symbol"])))
cojo_genes <- cojo_genes[cojo_genes != ""]
cat("COJO-mapped genes:", length(cojo_genes), "\n")

lead_idx <- sapply(genes_anno$IndSigSNPs, contains_target_snp, target_snps = lead_snps)
lead_genes <- unique(as.character(trimws(genes_anno[lead_idx, "symbol"])))
lead_genes <- lead_genes[lead_genes != ""]
cat("Lead SNP-mapped genes:", length(lead_genes), "\n")

# -----------------------------
# Apply BH correction to FastBAT results.
# -----------------------------
cat("\nProcessing FastBAT results...\n")
fastbat_raw <- read.table(fastbat_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

gene_col <- "Gene"
p_col    <- "Pvalue"

if (!gene_col %in% colnames(fastbat_raw)) stop("FastBAT results are missing the 'Gene' column.")
if (!p_col %in% colnames(fastbat_raw)) stop("FastBAT results are missing the 'Pvalue' column.")

valid_rows <- !is.na(fastbat_raw[[p_col]]) &
  fastbat_raw[[p_col]] >= 0 &
  fastbat_raw[[p_col]] <= 1 &
  fastbat_raw[[gene_col]] != ""

fastbat_clean <- fastbat_raw[valid_rows, ]
fastbat_clean[[gene_col]] <- trimws(as.character(fastbat_clean[[gene_col]]))

fastbat_clean$FDR <- p.adjust(fastbat_clean[[p_col]], method = "BH")

write.csv(fastbat_clean, paste0(OUTPUT_PREFIX, "_FASTBAT_FDR05.csv"), row.names = FALSE)
cat("Saved FastBAT results:", paste0(OUTPUT_PREFIX, "_FASTBAT_FDR05.csv"), "\n")

fastbat_sig <- fastbat_clean[fastbat_clean$FDR < 0.05, ]
fastbat_genes_clean <- toupper(unique(fastbat_sig[[gene_col]]))
cat("FastBAT genes at FDR < 0.05:", length(fastbat_genes_clean), "\n")

# -----------------------------
# Annotate MAGMA Entrez IDs and apply BH correction.
# -----------------------------
cat("Processing MAGMA results...\n")
magma_raw <- read.table(magma_raw_file, header = TRUE, stringsAsFactors = FALSE)

if (!"GENE" %in% colnames(magma_raw)) stop("MAGMA results are missing the 'GENE' column.")
if (!"P" %in% colnames(magma_raw)) stop("MAGMA results are missing the 'P' column.")

magma_raw$FDR <- p.adjust(magma_raw$P, method = "BH")

entrez_ids <- as.character(magma_raw$GENE)
magma_raw$SYMBOL <- mapIds(org.Hs.eg.db,
                           keys = entrez_ids,
                           column = "SYMBOL",
                           keytype = "ENTREZID",
                           multiVals = "first")

magma_annotated <- magma_raw[!is.na(magma_raw$SYMBOL), ]
magma_annotated$SYMBOL <- trimws(magma_annotated$SYMBOL)
magma_annotated <- magma_annotated[magma_annotated$SYMBOL != "", ]

write.csv(magma_annotated, paste0(OUTPUT_PREFIX, "_MAGMA_Full_Annotated.csv"), row.names = FALSE)

magma_sig <- magma_annotated[magma_annotated$FDR < 0.05, ]
write.csv(magma_sig, paste0(OUTPUT_PREFIX, "_MAGMA_FDR05.csv"), row.names = FALSE)

magma_genes_clean <- toupper(unique(magma_sig$SYMBOL))
cat("MAGMA genes at FDR < 0.05:", length(magma_genes_clean), "\n")

# -----------------------------
# Intersect FastBAT and MAGMA gene sets.
# -----------------------------
fastbat_magma_intersection <- intersect(fastbat_genes_clean, magma_genes_clean)
cat("FastBAT-MAGMA shared genes:", length(fastbat_magma_intersection), "\n")
writeLines(sort(fastbat_magma_intersection), paste0(OUTPUT_PREFIX, "_fastbat_magma_common_genes_FDR05.txt"))

# -----------------------------
# Intersect COJO and lead SNP gene sets.
# -----------------------------
cojo_genes_clean <- toupper(cojo_genes)
lead_genes_clean <- toupper(lead_genes)

# Retain genes identified by both COJO and lead SNP mapping.
cojo_lead_intersection <- intersect(cojo_genes_clean, lead_genes_clean)

cojo_lead_rsid_df <- data.frame(Gene = character(),
                                rsID = character(),
                                Source = character(),
                                stringsAsFactors = FALSE)

for (gene_upper in cojo_lead_intersection) {
  orig_symbols <- genes_anno$symbol[toupper(genes_anno$symbol) == gene_upper]
  if (length(orig_symbols) == 0) next
  orig_symbol <- orig_symbols[1]

  ind_snps_str <- genes_anno$IndSigSNPs[genes_anno$symbol == orig_symbol]
  if (is.na(ind_snps_str) || ind_snps_str == "") next

  rsids <- unlist(strsplit(ind_snps_str, "[;,]"))
  rsids <- trimws(rsids)
  rsids <- rsids[rsids != ""]

  for (rs in rsids) {
    in_cojo <- rs %in% cojo_snps
    in_lead <- rs %in% lead_snps
    source <- if (in_cojo && in_lead) "Both" else if (in_cojo) "COJO" else if (in_lead) "Lead" else next
    cojo_lead_rsid_df <- rbind(cojo_lead_rsid_df,
                               data.frame(Gene = gene_upper,
                                          rsID = rs,
                                          Source = source,
                                          stringsAsFactors = FALSE))
  }
}

write.table(cojo_lead_rsid_df, paste0(OUTPUT_PREFIX, "_COJO_Lead_intersection_FDR05.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("COJO-Lead shared genes:", length(cojo_lead_intersection),
    "; gene-rsID records:", nrow(cojo_lead_rsid_df), "\n")

# -----------------------------
# Construct the four-way gene-set intersections.
# -----------------------------
A <- cojo_genes_clean
B <- lead_genes_clean
C <- fastbat_genes_clean
D <- magma_genes_clean

area_A <- length(A); area_B <- length(B); area_C <- length(C); area_D <- length(D)

AB  <- intersect(A, B); AC  <- intersect(A, C); AD  <- intersect(A, D)
BC  <- intersect(B, C); BD  <- intersect(B, D); CD  <- intersect(C, D)

ABC <- intersect(AB, C); ABD <- intersect(AB, D)
ACD <- intersect(AC, D); BCD <- intersect(BC, D)

ABCD <- intersect(ABC, D)

venn_data <- list(
  area1 = area_A, area2 = area_B, area3 = area_C, area4 = area_D,
  n12 = length(AB), n13 = length(AC), n14 = length(AD),
  n23 = length(BC), n24 = length(BD), n34 = length(CD),
  n123 = length(ABC), n124 = length(ABD),
  n134 = length(ACD), n234 = length(BCD),
  n1234 = length(ABCD)
)

# -----------------------------
# Draw the four-way Venn diagram.
# -----------------------------
pdf(paste0(OUTPUT_PREFIX, "_4way_venn_FDR05.pdf"), width = 10, height = 8)
grid.newpage()
draw.quad.venn(
  area1 = venn_data$area1, area2 = venn_data$area2,
  area3 = venn_data$area3, area4 = venn_data$area4,
  n12 = venn_data$n12, n13 = venn_data$n13, n14 = venn_data$n14,
  n23 = venn_data$n23, n24 = venn_data$n24, n34 = venn_data$n34,
  n123 = venn_data$n123, n124 = venn_data$n124,
  n134 = venn_data$n134, n234 = venn_data$n234,
  n1234 = venn_data$n1234,
  category = c(
    "GCTA-COJO\n(Map Genes)",
    "Lead SNPs\n(Map Genes)",
    "GCTA-FastBAT\n(FDR < 0.05)",
    "MAGMA\n(FDR < 0.05)"
  ),
  fill = c("#FFD700", "#87CEEB", "#98FB98", "#E6E6FA"),
  alpha = 0.6, cex = 1.0, cat.cex = 1.2,
  main = "Depression Gene Set Intersections (All FDR < 0.05)",
  main.cex = 1.4, margin = 0.1
)
dev.off()
cat("Saved four-way Venn diagram:", paste0(OUTPUT_PREFIX, "_4way_venn_FDR05.pdf"), "\n")

# -----------------------------
# Write genes supported by all four methods.
# -----------------------------
OUTPUT_KEY_FILE <- paste0(OUTPUT_PREFIX, "_KeyGenes_AllMethods_FDR05.txt")

if (length(ABCD) > 0) {
  gene_to_snps <- setNames(as.character(genes_anno$IndSigSNPs), as.character(genes_anno$symbol))

  result_list <- data.frame(
    symbol = character(),
    rsIDs_from_COJO_or_Lead = character(),
    stringsAsFactors = FALSE
  )

  for (gene_upper in ABCD) {
    matches <- names(gene_to_snps)[toupper(names(gene_to_snps)) == gene_upper]

    if (length(matches) == 0) {
      rsids_str <- "NA"
    } else {
      orig_symbol <- matches[1]
      ind_snps_str <- gene_to_snps[orig_symbol]

      if (is.na(ind_snps_str) || ind_snps_str == "") {
        rsids_str <- "NA"
      } else {
        snps_in_gene <- unlist(strsplit(ind_snps_str, "[;,]"))
        snps_in_gene <- trimws(snps_in_gene)
        snps_in_gene <- snps_in_gene[snps_in_gene != ""]

        relevant_rsids <- snps_in_gene[snps_in_gene %in% c(cojo_snps, lead_snps)]
        relevant_rsids <- unique(relevant_rsids)

        rsids_str <- if (length(relevant_rsids) == 0) "No_COJO_or_Lead_SNP" else paste(relevant_rsids, collapse = ";")
      }
    }

    result_list <- rbind(result_list, data.frame(
      symbol = gene_upper,
      rsIDs_from_COJO_or_Lead = rsids_str,
      stringsAsFactors = FALSE
    ))
  }

  result_list <- result_list[order(result_list$symbol), ]

  write.table(result_list, OUTPUT_KEY_FILE, sep = "\t", quote = FALSE, row.names = FALSE)
  cat("Key genes supported by all four methods:", nrow(result_list), "\n")
  cat("Saved key-gene table:", OUTPUT_KEY_FILE, "\n")
} else {
  cat("No gene was supported by all four methods; writing an empty key-gene table.\n")
  writeLines("symbol\trsIDs_from_COJO_or_Lead", OUTPUT_KEY_FILE)
  writeLines("No genes found in intersection of all four methods.\tNA", OUTPUT_KEY_FILE, append = TRUE)
}

cat("\n========================================\n")
cat("Four-method gene intersection completed.\n")
cat("Key-gene table:", OUTPUT_KEY_FILE, "\n")
cat("========================================\n")
