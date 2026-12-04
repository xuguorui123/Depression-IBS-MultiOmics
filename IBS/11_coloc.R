# ==============================================================
# Phase 5 - COLOC  (GTEx v7 signif_variant_gene_pairs + coloc.abf)
# Standard analysis pipeline: inner_join by variant ID; run when nrow >= 5.
# --------------------------------------------------------------
# NOTE (2026-10-06): The depression-IBS mechanism studied here is the
# brain-gut axis. The earlier ^(Heart|Adipose) tissue selection was
# biologically inappropriate and has been removed.
# tissue : ^(Brain|Colon|Esophagus|Small_Intestine|Stomach).*signif_variant_gene_pairs.txt.gz$
# genes : 12 core genes.
# input : Depression_IBS_MTAG_res_trait_2.txt  (N = 486601)
# output : COLOC/COLOC_Phase5_AllResults.csv
#        COLOC/IBS_Significant_Coloc_Results.csv      (PP.H4 > 0.75)
#        COLOC/IBS_Colocalization_Bubble_Heatmap.pdf
#        figures/IBS_Colocalization_Bubble_Heatmap.{pdf,png}
# ==============================================================
suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(ggplot2); library(coloc)
})

BASE <- "/path/to/project_data/ibs"
EQTL <- "/path/to/external_resources/coloc-main/GTEx_Analysis_v7_eQTL"
GWF  <- file.path(BASE, "Depression_IBS_MTAG_res_trait_2.txt")
OUT  <- file.path(BASE, "COLOC");  dir.create(OUT, showWarnings = FALSE)
FIG  <- file.path(BASE, "figures"); dir.create(FIG, showWarnings = FALSE)

# Tissues targeted by the brain-gut axis analysis.
TIS <- c(
  # --- Brain (13) ---
  "Brain_Amygdala", "Brain_Anterior_cingulate_cortex_BA24",
  "Brain_Caudate_basal_ganglia", "Brain_Cerebellar_Hemisphere",
  "Brain_Cerebellum", "Brain_Cortex", "Brain_Frontal_Cortex_BA9",
  "Brain_Hippocampus", "Brain_Hypothalamus",
  "Brain_Nucleus_accumbens_basal_ganglia", "Brain_Putamen_basal_ganglia",
  "Brain_Spinal_cord_cervical_c-1", "Brain_Substantia_nigra",
  # --- Gut / digestive (7) ---
  "Colon_Sigmoid", "Colon_Transverse",
  "Esophagus_Gastroesophageal_Junction", "Esophagus_Mucosa", "Esophagus_Muscularis",
  "Small_Intestine_Terminal_Ileum", "Stomach")

N_TOTAL   <- 486601 # Sample size specified by the study.
CASE_FRAC <- 0.15   # Case fraction retained from the original analysis.
P12       <- 1e-5   # COLOC prior probability.

cat("==================================================\n")
cat("[COLOC] Starting analysis pipeline\n")
cat("==================================================\n")

# ---------------- 1. core genes ----------------
core <- fread(file.path(BASE, "Intersect", "IBS_core_genes_with_ENSEMBL.txt"),
              data.table = FALSE)
core$ENSEMBL_BASE <- sub("\\..*$", "", core$ENSEMBL)
sym_of   <- setNames(core$symbol, core$ENSEMBL_BASE)
CORE_SYM <- core$symbol
cat("[1] core genes (", length(CORE_SYM), "): ",
    paste(CORE_SYM, collapse = ", "), "\n", sep = "")

# ---------------- 2. GWAS ----------------
# Run COLOC for each tissue.
# Original columns:
# SNP CHR BP A1 A2 Z N FRQ mtag_beta mtag_se mtag_z mtag_pval
# Using the MTAG-specific names prevents fread from silently dropping columns.
gwas <- fread(GWF, data.table = FALSE,
              select = c("SNP","CHR","BP","A1","A2","mtag_beta","mtag_se","mtag_pval"))
setnames(gwas, c("mtag_beta","mtag_se","mtag_pval"), c("b","se","p"), skip_absent = TRUE)
gwas$CHR <- as.character(gwas$CHR)
gwas$BP  <- as.integer(gwas$BP)
gwas$b   <- as.numeric(gwas$b)
gwas$se  <- as.numeric(gwas$se)
gwas$p   <- as.numeric(gwas$p)
cat("[2] GWAS SNPs: ", nrow(gwas), "  N = ", N_TOTAL,
    "  case_frac = ", CASE_FRAC, "\n", sep = "")

# 3. Loop over tissues and genes.
res <- list()

for (t in TIS) {
  fp <- file.path(EQTL, paste0(t, ".v7.signif_variant_gene_pairs.txt.gz"))
  if (!file.exists(fp)) { cat("[MISS] ", fp, "\n", sep = ""); next }

  eqtl <- fread(fp, data.table = FALSE,
                select = c("variant_id","gene_id","maf","pval_nominal","slope","slope_se"))
  eqtl$ENSEMBL_BASE <- sub("\\..*$", "", eqtl$gene_id)

  # Restrict eQTL pairs to core genes.
  sub <- eqtl[eqtl$ENSEMBL_BASE %in% core$ENSEMBL_BASE, , drop = FALSE]
  cat(sprintf("\n[%s] all pairs=%d | core-gene pairs=%d | matched genes=%d\n",
              t, nrow(eqtl), nrow(sub), length(unique(sub$ENSEMBL_BASE))))
  if (nrow(sub) == 0) next

  # Split variant_id into CHR, BP, REF, and ALT.
  p <- tstrsplit(sub$variant_id, "_", fixed = TRUE)
  sub$CHR <- p[[1]]; sub$BP <- as.integer(p[[2]])
  sub$REF <- p[[3]]; sub$ALT <- p[[4]]

  # Build matching keys on the GWAS side.
  gg <- gwas
  gg$KEY_A1A2 <- paste(gg$CHR, gg$BP, gg$A1, gg$A2, sep = "_")
  gg$KEY_A2A1 <- paste(gg$CHR, gg$BP, gg$A2, gg$A1, sep = "_")

  for (g in unique(sub$ENSEMBL_BASE)) {
    sym <- ifelse(is.na(sym_of[[g]]), g, sym_of[[g]])
    d <- sub[sub$ENSEMBL_BASE == g, , drop = FALSE]
    d <- d[!duplicated(d$variant_id), , drop = FALSE]

    # Use both allele orders to resolve REF/ALT versus A1/A2 ambiguity.
    d$KEY_A1A2 <- paste(d$CHR, d$BP, d$ALT, d$REF, sep = "_")
    d$KEY_A2A1 <- paste(d$CHR, d$BP, d$REF, d$ALT, sep = "_")

    # Inner join in both allele orientations.
    m1 <- inner_join(d, gg, by = "KEY_A2A1")   # eQTL ALT/REF == GWAS A1/A2
    m2 <- inner_join(d, gg, by = "KEY_A1A2")   # Reverse allele order.
    # The joins use different key columns, so align their column sets.
    # Zero-row results can differ in column types and names; add missing
    # columns explicitly. Do not assign a scalar to a zero-row data frame.
    fixcols <- function(x, cols) {
      for (cc in setdiff(cols, names(x))) x[[cc]] <- rep(NA, nrow(x))
      x[, cols, drop = FALSE]
    }
    keep   <- union(names(m1), names(m2))
    m1 <- fixcols(m1, keep)
    m2 <- fixcols(m2, keep)
    merged <- distinct(rbind(m1, m2))
    merged <- merged[!duplicated(merged$SNP), , drop = FALSE]

    nsnp <- nrow(merged)
    cat(sprintf("   %-10s  %-24s  merged SNPs = %d", sym, t, nsnp))

    # Apply the minimum-SNP threshold.
    if (nsnp < 5) {
      cat("   -> skip (fewer than 5 overlapping SNPs)\n")
      res[[length(res) + 1]] <- data.frame(
        Gene = sym, Gene_ID = g, Tissue = t, NSNPs = nsnp,
        PP0 = NA, PP.H1.abf = NA, PP.H2.abf = NA, PP3 = NA, PP4 = NA,
        stringsAsFactors = FALSE)
      next
    }

    merged$varbeta <- as.numeric(merged$slope_se)^2
    merged$beta    <- as.numeric(merged$slope)
    merged <- merged[!is.na(merged$varbeta) & merged$varbeta > 0 &
                     !is.na(merged$beta) & !is.na(merged$b) & !is.na(merged$se), ,
                     drop = FALSE]
    if (nrow(merged) < 5) {
      cat("   -> skip (fewer than 5 valid SNPs)\n")
      res[[length(res) + 1]] <- data.frame(
        Gene = sym, Gene_ID = g, Tissue = t, NSNPs = nrow(merged),
        PP0 = NA, PP.H1.abf = NA, PP.H2.abf = NA, PP3 = NA, PP4 = NA,
        stringsAsFactors = FALSE)
      next
    }

    D1 <- list(beta    = merged$beta,
               varbeta = merged$varbeta,
               snp     = merged$SNP,
               N       = N_TOTAL,
               type    = "quant",
               MAF     = as.numeric(merged$maf),
               sdY     = 1)

    D2 <- list(beta    = as.numeric(merged$b),
               varbeta = as.numeric(merged$se)^2,
               snp     = merged$SNP,
               N       = N_TOTAL,
               type    = "cc",
               s       = CASE_FRAC,
               MAF     = as.numeric(merged$maf))

    r <- tryCatch(suppressMessages(coloc.abf(D1, D2, p12 = P12)),
                  error = function(e) { cat("  [ERR] ", conditionMessage(e), "\n"); NULL })
    if (is.null(r)) next

    s <- as.data.frame(t(r$summary))
    cat(sprintf("   PP4 = %.4f\n", s$PP.H4.abf))
    res[[length(res) + 1]] <- data.frame(
      Gene = sym, Gene_ID = g, Tissue = t, NSNPs = s$nsnps,
      PP0 = s$PP.H0.abf, PP.H1.abf = s$PP.H1.abf, PP.H2.abf = s$PP.H2.abf,
      PP3 = s$PP.H3.abf, PP4 = s$PP.H4.abf, stringsAsFactors = FALSE)
  }
}

# ---------------- 4. Summary ----------------
if (length(res) == 0) { cat("\n[COLOC] No results were generated.\n"); quit(status = 0) }

R <- do.call(rbind, res)
R$PP4_PP3_ratio <- ifelse(!is.na(R$PP4) & !is.na(R$PP3) & R$PP3 > 0, R$PP4 / R$PP3, NA)
R <- R[order(R$Gene, R$Tissue), ]

fwrite(R, file.path(OUT, "COLOC_Phase5_AllResults.csv"))
cat("\n==================================================\n")
cat("[4] Total records: ", nrow(R), "  successful COLOC tests: ",
    sum(!is.na(R$PP4)), "  skip(<5 SNPs): ", sum(is.na(R$PP4)), "\n", sep = "")

# 5. Strong positive results.
sig <- R[!is.na(R$PP4) & R$PP4 > 0.75, , drop = FALSE]
sig <- sig[order(-sig$PP4), ]
fwrite(sig, file.path(OUT, "IBS_Significant_Coloc_Results.csv"))
cat("[5] Records with PP.H4 > 0.75: ", nrow(sig), "\n", sep = "")
if (nrow(sig) > 0) print(sig[, c("Gene","Tissue","NSNPs","PP3","PP4")], row.names = FALSE)

# 6. Bubble heatmap.
plot_dat <- R[!is.na(R$PP4), , drop = FALSE]
if (nrow(plot_dat) > 0) {
  plot_dat$Gene   <- factor(plot_dat$Gene,   levels = rev(CORE_SYM))
  plot_dat$Tissue <- factor(plot_dat$Tissue, levels = TIS)
  plot_dat$PP4_c  <- pmax(plot_dat$PP4, 0)

  pb <- ggplot(plot_dat, aes(x = Tissue, y = Gene)) +
    geom_point(aes(size = PP4_c, fill = PP4_c), shape = 21,
               colour = "grey20", stroke = 0.5) +
    geom_text(aes(label = ifelse(PP4 > 0.75, sprintf("%.2f", PP4), "")),
              size = 3, colour = "white", fontface = "bold") +
    scale_size_continuous(range = c(2, 16), name = "PP.H4",
                          limits = c(0, 1), breaks = c(0.25, 0.5, 0.75, 1)) +
    scale_fill_gradientn(colours = c("#F7F7F7","#FEE391","#FE9929","#D95F0E","#993404"),
                         limits = c(0, 1), name = "PP.H4") +
    labs(title    = "Colocalization of 12 core depression–IBS genes with GTEx v7 eQTLs",
         subtitle = sprintf("coloc.abf (p12=%.0e) | %d gene–tissue tests with >=5 overlapping SNPs | PP.H4>0.75 labelled",
                            P12, nrow(plot_dat)),
         x = NULL, y = NULL) +
    theme_bw(base_size = 12) +
    theme(plot.title    = element_text(face = "bold", size = 13.5),
          plot.subtitle = element_text(size = 8.5, colour = "grey30"),
          panel.grid.major = element_line(colour = "grey93"),
          axis.text.x  = element_text(size = 9.5, face = "bold"),
          axis.text.y  = element_text(size = 10.5),
          legend.position = "right")

  ggsave(file.path(OUT, "IBS_Colocalization_Bubble_Heatmap.pdf"), pb,
         width = 10, height = 7, device = "pdf")
  ggsave(file.path(FIG, "IBS_Colocalization_Bubble_Heatmap.pdf"), pb,
         width = 10, height = 7, device = "pdf")
  ggsave(file.path(FIG, "IBS_Colocalization_Bubble_Heatmap.png"), pb,
         width = 10, height = 7, dpi = 300)
  cat("[6] Bubble heatmap written to COLOC/ and figures/.\n")
}

cat("[DONE] COLOC Phase 5\n")
