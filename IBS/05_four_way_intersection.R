# ==============================================================
# Step 3.1: Four-method intersection and dynamic core-gene extraction
# for depression-IBS comorbidity.
# --------------------------------------------------------------
# input:
#   COJO/IBS.jma.cojo                     (GCTA-COJO independent signals)
#   FUMA_job776416/leadSNPs.txt           (FUMA Lead SNPs)
#   FUMA_job776416/genes.txt              (FUMA positional gene annotation)
#   FastBAT/IBS.gene.fastbat              (GCTA-FastBAT gene-set test)
#   MAGMA/IBS_magma_genes.out             (MAGMA results precomputed by FUMA)
# output:
#   Intersect/IBS_4way_venn_FDR05.pdf
#   Intersect/IBS_core_genes_MHC_excluded.txt
# Key logic:
#   Set B = channel A (exact matches to split IndSigSNPs) union
#           channel B (coordinate-overlap fallback).
#   MHC filter: GRCh37 chr6:25,000,000-35,000,000, applied at both SNP and gene level.
#   Core genes = MAGMA (FDR < 0.05) intersect FastBAT (FDR < 0.05) intersect set B.
# ==============================================================
suppressPackageStartupMessages({
  library(data.table)
  library(VennDiagram)
  library(grid)
})

BASE_DIR  <- "/path/to/project_data/ibs"
OUT_DIR   <- file.path(BASE_DIR, "Intersect")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

MHC_LO <- 25000000L
MHC_HI <- 35000000L
FDR_CUT <- 0.05

cat("========================================================\n")
cat("Step 3.1: Four-method intersection (MHC excluded)\n")
cat("========================================================\n")

# --------------------------------------------------------------
# Check that all required input files exist.
# --------------------------------------------------------------
F_COJO   <- file.path(BASE_DIR, "COJO",              "IBS.jma.cojo")
F_LEAD   <- file.path(BASE_DIR, "FUMA_job776416",    "leadSNPs.txt")
F_GENES  <- file.path(BASE_DIR, "FUMA_job776416",    "genes.txt")
F_FAST   <- file.path(BASE_DIR, "FastBAT",           "IBS.gene.fastbat")
F_MAGMA  <- file.path(BASE_DIR, "MAGMA",             "IBS_magma_genes.out")

for (f in c(F_COJO, F_LEAD, F_GENES, F_FAST, F_MAGMA)) {
  if (!file.exists(f)) stop("Missing required input file: ", f)
  cat(sprintf("[OK] Input: %s (%d bytes)\n", f, file.info(f)$size))
}

# --------------------------------------------------------------
# 1. Read COJO independent signals and FUMA Lead SNPs, then take their union.
# --------------------------------------------------------------
cojo <- fread(F_COJO, header = TRUE, sep = "\t", data.table = FALSE)
cojo_snp <- data.frame(snp = trimws(cojo$SNP),
                       chr = as.character(cojo$Chr),
                       bp  = as.integer(cojo$bp),
                       stringsAsFactors = FALSE)
cat("\n--- COJO ---\n")
cat("Independent signals:", nrow(cojo_snp), "\n")

lead <- fread(F_LEAD, header = TRUE, sep = "\t", data.table = FALSE)
lead_snp <- data.frame(snp = trimws(lead$rsID),
                       chr = as.character(lead$chr),
                       bp  = as.integer(lead$pos),
                       stringsAsFactors = FALSE)
cat("\n--- FUMA Lead SNPs ---\n")
cat("Lead SNPs:", nrow(lead_snp), "\n")

snp_union <- rbind(cojo_snp, lead_snp)
snp_union <- snp_union[!duplicated(snp_union$snp), ]
cat("\n--- Union ---\n")
cat("Unique SNPs after COJO and Lead union:", nrow(snp_union), "\n")
cat("SNPs shared by COJO and Lead sets:",
    length(intersect(cojo_snp$snp, lead_snp$snp)), "\n")

# --------------------------------------------------------------
# 2. Apply the SNP-level MHC exclusion.
# --------------------------------------------------------------
snp_union$in_MHC <- (snp_union$chr == "6" &
                     snp_union$bp >= MHC_LO & snp_union$bp <= MHC_HI)
snp_mhc <- snp_union[snp_union$in_MHC, ]
snp_keep <- snp_union[!snp_union$in_MHC, ]
cat("\n[MHC SNP filter] Removed", nrow(snp_mhc), "signals:\n")
if (nrow(snp_mhc) > 0) {
  for (i in seq_len(nrow(snp_mhc)))
    cat(sprintf("   %s  chr%s:%d\n", snp_mhc$snp[i], snp_mhc$chr[i], snp_mhc$bp[i]))
}
cat("SNPs retained:", nrow(snp_keep), "\n")

# --------------------------------------------------------------
# 3. Map SNPs to genes through two channels (raw set B).
# --------------------------------------------------------------
genes_anno <- fread(F_GENES, header = TRUE, sep = "\t", data.table = FALSE)
if (!all(c("symbol", "IndSigSNPs", "chr", "start", "end") %in% names(genes_anno)))
  stop("genes.txt is missing one or more required columns.")
genes_anno$symbol    <- trimws(as.character(genes_anno$symbol))
genes_anno$IndSigSNPs<- as.character(genes_anno$IndSigSNPs)
genes_anno$chr       <- as.character(genes_anno$chr)
genes_anno$start     <- as.integer(genes_anno$start)
genes_anno$end       <- as.integer(genes_anno$end)
cat("\n--- FUMA genes.txt ---\n")
cat("Positionally mapped genes:", nrow(genes_anno), "\n")

# Channel A: exact matches to SNPs in the split IndSigSNPs field.
chanA <- character(0)
for (i in seq_len(nrow(genes_anno))) {
  s <- genes_anno$IndSigSNPs[i]
  if (is.na(s) || s == "") next
  parts <- trimws(unlist(strsplit(s, "[;,]")))
  parts <- parts[parts != ""]
  if (any(parts %in% snp_keep$snp)) chanA <- c(chanA, genes_anno$symbol[i])
}
chanA <- unique(chanA)

# Channel B: fallback based on gene-span overlap with retained SNPs.
chanB <- character(0)
for (i in seq_len(nrow(genes_anno))) {
  hit <- any(snp_keep$chr == genes_anno$chr[i] &
             snp_keep$bp  >= genes_anno$start[i] &
             snp_keep$bp  <= genes_anno$end[i])
  if (hit) chanB <- c(chanB, genes_anno$symbol[i])
}
chanB <- unique(chanB)

cat("\n[Channel A] IndSigSNPs mapping:", length(chanA), "genes\n")
cat("   ", paste(sort(chanA), collapse = ", "), "\n")
cat("[Channel B] Coordinate-overlap mapping:", length(chanB), "genes\n")
cat("   ", paste(sort(chanB), collapse = ", "), "\n")

geneB_raw <- unique(c(chanA, chanB))

# --------------------------------------------------------------
# 4. Apply the gene-level MHC exclusion to set B.
# --------------------------------------------------------------
geneB_mhc <- genes_anno$symbol[genes_anno$symbol %in% geneB_raw &
                               genes_anno$chr == "6" &
                               genes_anno$start <= MHC_HI &
                               genes_anno$end   >= MHC_LO]
geneB <- setdiff(geneB_raw, geneB_mhc)
cat("\n[MHC gene filter] Removed", length(geneB_mhc), "genes from set B:",
    paste(sort(geneB_mhc), collapse = ", "), "\n")
cat("Final set B size:", length(geneB), "\n")
cat("   ", paste(sort(geneB), collapse = ", "), "\n")

# --------------------------------------------------------------
# 5. Process FastBAT (set C) with BH FDR correction.
# --------------------------------------------------------------
cat("\n--- FastBAT ---\n")
fast <- fread(F_FAST, header = TRUE, sep = "\t", data.table = FALSE)
for (cl in c("Gene", "Chr", "Start", "End", "Pvalue"))
  if (!cl %in% names(fast)) stop("FastBAT is missing column: ", cl)

fast$Gene   <- trimws(as.character(fast$Gene))
fast$Chr    <- as.character(fast$Chr)
fast$Start  <- as.integer(fast$Start)
fast$End    <- as.integer(fast$End)
fast$Pvalue <- as.numeric(fast$Pvalue)

valid <- !is.na(fast$Pvalue) & fast$Pvalue >= 0 & fast$Pvalue <= 1 & fast$Gene != ""
fast_clean <- fast[valid, ]
cat("Raw genes:", nrow(fast), "| retained after cleaning:", nrow(fast_clean), "\n")

fast_clean$FDR <- p.adjust(fast_clean$Pvalue, method = "BH")
write.csv(fast_clean, file.path(OUT_DIR, "IBS_FastBAT_FDR_full.csv"), row.names = FALSE)

fast_sig_all <- unique(fast_clean$Gene[fast_clean$FDR < FDR_CUT])
fast_mhc <- unique(fast_clean$Gene[fast_clean$Chr == "6" &
                                   fast_clean$Start <= MHC_HI &
                                   fast_clean$End   >= MHC_LO])
setC <- setdiff(fast_sig_all, fast_mhc)
cat("FastBAT genes with FDR < 0.05:", length(fast_sig_all), "\n")
cat("[MHC gene filter] Removed",
    length(intersect(fast_sig_all, fast_mhc)), "significant MHC genes\n")
cat("Final set C size:", length(setC), "\n")

# --------------------------------------------------------------
# 6. Process MAGMA (set A) with BH FDR correction.
# --------------------------------------------------------------
cat("\n--- MAGMA ---\n")
magma <- fread(F_MAGMA, header = TRUE, sep = "\t", data.table = FALSE)
for (cl in c("GENE", "CHR", "START", "STOP", "P", "SYMBOL"))
  if (!cl %in% names(magma)) stop("MAGMA is missing column: ", cl)

magma$SYMBOL <- trimws(as.character(magma$SYMBOL))
magma$CHR    <- as.character(magma$CHR)
magma$START  <- as.integer(magma$START)
magma$STOP   <- as.integer(magma$STOP)
magma$P      <- as.numeric(magma$P)

magma_valid <- magma[!is.na(magma$P) & magma$SYMBOL != "", ]
cat("Raw genes:", nrow(magma), "| retained after cleaning:", nrow(magma_valid), "\n")

magma_valid$FDR <- p.adjust(magma_valid$P, method = "BH")
write.csv(magma_valid, file.path(OUT_DIR, "IBS_MAGMA_FDR_full.csv"), row.names = FALSE)

# Exclude MHC genes before recalculating FDR so both levels use the same scope.
mhc_mask <- magma_valid$CHR == "6" &
            magma_valid$START <= MHC_HI & magma_valid$STOP >= MHC_LO
magma_pool <- magma_valid[!mhc_mask, ]
magma_pool$FDR_MHCexcl <- p.adjust(magma_pool$P, method = "BH")

setA <- unique(magma_pool$SYMBOL[magma_pool$FDR_MHCexcl < FDR_CUT])
cat("[MHC gene filter] Removed", sum(mhc_mask), "MHC-region genes from MAGMA\n")
cat("Final set A size:", length(setA), "\n")

# --------------------------------------------------------------
# 7. Convert all gene sets to uppercase and intersect them.
# --------------------------------------------------------------
A <- toupper(setA)
B <- toupper(geneB)
C <- toupper(setC)

AB  <- intersect(A, B)
AC  <- intersect(A, C)
BC  <- intersect(B, C)
ABC <- intersect(AB, C)

cat("\n========================================================\n")
cat("Set sizes:  A (MAGMA)=", length(A),
    "  B (COJO/Lead mapping)=", length(B),
    "  C(FastBAT)=", length(C), "\n")
cat("Pairwise intersections:  A and B =", length(AB),
    "  A and C =", length(AC), "  B and C =", length(BC), "\n")
cat("Three-way intersection A and B and C =", length(ABC), "\n")
cat("========================================================\n")

# --------------------------------------------------------------
# 8. Build the core-gene table with symbols and driver rsIDs.
# --------------------------------------------------------------
snp_lookup <- setNames(snp_keep$snp, snp_keep$snp)
gene_to_ind <- setNames(genes_anno$IndSigSNPs, genes_anno$symbol)

core_df <- data.frame(symbol = character(), rsIDs_from_COJO_or_Lead = character(),
                      MAGMA_P = numeric(), MAGMA_FDR = numeric(),
                      FastBAT_P = numeric(), FastBAT_FDR = numeric(),
                      chr = character(), start = integer(), end = integer(),
                      stringsAsFactors = FALSE)

if (length(ABC) > 0) {
  for (gu in sort(ABC)) {
    orig <- genes_anno$symbol[toupper(genes_anno$symbol) == gu]
    orig <- if (length(orig) > 0) orig[1] else NA_character_

    rsids <- "NA"
    if (!is.na(orig) && orig %in% names(gene_to_ind)) {
      s <- gene_to_ind[[orig]]
      if (!is.na(s) && s != "") {
        parts <- trimws(unlist(strsplit(s, "[;,]")))
        parts <- parts[parts != ""]
        # Keep only driver SNPs in the COJO/Lead union that passed the MHC filter.
        rel <- unique(parts[parts %in% snp_keep$snp])
        rsids <- if (length(rel) > 0) paste(rel, collapse = ";") else "NA"
      }
    }

    mrow <- magma_pool[toupper(magma_pool$SYMBOL) == gu, ]
    frow <- fast_clean[toupper(fast_clean$Gene) == gu, ]

    core_df <- rbind(core_df, data.frame(
      symbol = gu,
      rsIDs_from_COJO_or_Lead = rsids,
      MAGMA_P    = if (nrow(mrow) > 0) mrow$P[1]                else NA_real_,
      MAGMA_FDR  = if (nrow(mrow) > 0) mrow$FDR_MHCexcl[1]      else NA_real_,
      FastBAT_P  = if (nrow(frow) > 0) frow$Pvalue[1]           else NA_real_,
      FastBAT_FDR= if (nrow(frow) > 0) frow$FDR[1]              else NA_real_,
      chr        = if (!is.na(orig) && orig %in% genes_anno$symbol)
                     genes_anno$chr[genes_anno$symbol == orig][1]   else NA_character_,
      start      = if (!is.na(orig) && orig %in% genes_anno$symbol)
                     genes_anno$start[genes_anno$symbol == orig][1] else NA_integer_,
      end        = if (!is.na(orig) && orig %in% genes_anno$symbol)
                     genes_anno$end[genes_anno$symbol == orig][1]   else NA_integer_,
      stringsAsFactors = FALSE))
  }
}

CORE_OUT <- file.path(OUT_DIR, "IBS_core_genes_MHC_excluded.txt")
write.table(core_df, CORE_OUT, sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nCore-gene table written:", CORE_OUT, "(", nrow(core_df), "genes)\n")

# Write the individual gene sets for audit.
writeLines(sort(A), file.path(OUT_DIR, "IBS_setA_MAGMA_FDR05_MHCexcl.txt"))
writeLines(sort(B), file.path(OUT_DIR, "IBS_setB_COJO_Lead_mapped_MHCexcl.txt"))
writeLines(sort(C), file.path(OUT_DIR, "IBS_setC_FastBAT_FDR05_MHCexcl.txt"))
writeLines(sort(ABC), file.path(OUT_DIR, "IBS_core_genes_only_symbols.txt"))

# --------------------------------------------------------------
# 9. Create the four-set Venn diagram (COJO / Lead / FastBAT / MAGMA).
# --------------------------------------------------------------
# The plot uses separate COJO and Lead channels for consistency with the reference workflow.
chanA_cojo <- unique(genes_anno$symbol[
  sapply(genes_anno$IndSigSNPs, function(s) {
    if (is.na(s) || s == "") return(FALSE)
    any(trimws(unlist(strsplit(s, "[;,]"))) %in% snp_keep$snp)
  }) & genes_anno$symbol %in% {
    g <- genes_anno$symbol
    g
  }])
# Retain COJO-independent SNPs after MHC filtering.
cojo_keep <- snp_keep$snp[snp_keep$snp %in% cojo_snp$snp]
lead_keep <- snp_keep$snp[snp_keep$snp %in% lead_snp$snp]
map_snps <- function(keep) {
  out <- character(0)
  for (i in seq_len(nrow(genes_anno))) {
    s <- genes_anno$IndSigSNPs[i]
    if (is.na(s) || s == "") next
    parts <- trimws(unlist(strsplit(s, "[;,]")))
    if (any(parts %in% keep)) out <- c(out, genes_anno$symbol[i])
  }
  unique(out)
}
A_cojo <- setdiff(unique(c(map_snps(cojo_keep), genes_anno$symbol[
  genes_anno$chr == "6" & genes_anno$start <= MHC_HI & genes_anno$end >= MHC_LO])),
  genes_anno$symbol[genes_anno$chr == "6" & genes_anno$start <= MHC_HI & genes_anno$end >= MHC_LO])
A_lead <- setdiff(unique(c(map_snps(lead_keep), character(0))),
                  genes_anno$symbol[genes_anno$chr == "6" & genes_anno$start <= MHC_HI & genes_anno$end >= MHC_LO])

U <- function(x) toupper(x)
a1 <- U(A_cojo); a2 <- U(A_lead); a3 <- U(setC); a4 <- U(setA)

pdf(file.path(OUT_DIR, "IBS_4way_venn_FDR05.pdf"), width = 11, height = 9)
grid::grid.newpage()
VennDiagram::draw.quad.venn(
  area1 = length(a1), area2 = length(a2), area3 = length(a3), area4 = length(a4),
  n12 = length(intersect(a1, a2)), n13 = length(intersect(a1, a3)),
  n14 = length(intersect(a1, a4)), n23 = length(intersect(a2, a3)),
  n24 = length(intersect(a2, a4)), n34 = length(intersect(a3, a4)),
  n123 = length(Reduce(intersect, list(a1, a2, a3))),
  n124 = length(Reduce(intersect, list(a1, a2, a4))),
  n134 = length(Reduce(intersect, list(a1, a3, a4))),
  n234 = length(Reduce(intersect, list(a2, a3, a4))),
  n1234= length(Reduce(intersect, list(a1, a2, a3, a4))),
  category = c("GCTA-COJO\n(Map Genes)", "FUMA Lead SNPs\n(Map Genes)",
               "GCTA-FastBAT\n(FDR < 0.05)", "MAGMA\n(FDR < 0.05)"),
  fill = c("#FFD700", "#87CEEB", "#98FB98", "#E6E6FA"),
  alpha = 0.6, cex = 1.2, cat.cex = 1.3, cat.col = "black",
  main = "Depression-IBS Comorbidity: Four-Method Gene Set Intersection\n(MHC chr6:25-35Mb excluded)",
  main.cex = 1.4, margin = 0.08, ind = FALSE
)
invisible(dev.off())
cat("Venn diagram written:", file.path(OUT_DIR, "IBS_4way_venn_FDR05.pdf"), "\n")

cat("\n========================================================\n")
cat("Step 3.1 completed\n")
cat("Core-gene count:", length(ABC), "\n")
cat("Core genes:", paste(sort(ABC), collapse = ", "), "\n")
cat("========================================================\n")
