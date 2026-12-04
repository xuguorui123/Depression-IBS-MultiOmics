#!/usr/bin/env Rscript
# =====================================================================
# Phase 8 - Brain-Gut Axis multi-omics cross-validation
#   12 core genes x 5 evidence layers (TWAS, SMR, PWAS, BLISS, COLOC)
#   Results are split by compartment: BRAIN / GUT / OTHER
#   + decoded LDSC-SEG tissue enrichment band
# =====================================================================
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr)
})

P  <- "/path/to/project_data/ibs"
FD <- file.path(P, "figures")
dir.create(FD, showWarnings = FALSE, recursive = TRUE)

CORE_ORDER <- c("DCC","DOCK9","EP300","FAM120A","FAM120AOS","NCAM1",
                "PHF2","PMFBP1","RANGAP1","RFWD2","TBC1D21","ZC3H7B")

# The 20 brain / gut GTEx v7 tissues targeted by this project
BRAIN_TIS <- c("Brain_Amygdala","Brain_Anterior_cingulate_cortex_BA24",
  "Brain_Caudate_basal_ganglia","Brain_Cerebellar_Hemisphere","Brain_Cerebellum",
  "Brain_Cortex","Brain_Frontal_Cortex_BA9","Brain_Hippocampus","Brain_Hypothalamus",
  "Brain_Nucleus_accumbens_basal_ganglia","Brain_Putamen_basal_ganglia",
  "Brain_Spinal_cord_cervical_c-1","Brain_Substantia_nigra")
GUT_TIS <- c("Colon_Sigmoid","Colon_Transverse","Esophagus_Gastroesophageal_Junction",
  "Esophagus_Mucosa","Esophagus_Muscularis","Small_Intestine_Terminal_Ileum","Stomach")

# ---- Decoded GTEx label map for LDSC-SEG (GTEx.# from multi_tissue.ldcts) ----
GTEX_MAP <- c(
  "8"="Brain_Amygdala", "9"="Brain_Anterior_cingulate_cortex_(BA24)",
  "10"="Brain_Caudate_(basal_ganglia)", "11"="Brain_Cerebellar_Hemisphere",
  "12"="Brain_Cerebellum", "13"="Brain_Cortex", "14"="Brain_Frontal_Cortex_(BA9)",
  "15"="Brain_Hippocampus", "16"="Brain_Hypothalamus",
  "17"="Brain_Nucleus_accumbens_(basal_ganglia)", "18"="Brain_Putamen_(basal_ganglia)",
  "19"="Brain_Spinal_cord_(cervical_c-1)", "20"="Brain_Substantia_nigra",
  "26"="Colon_Sigmoid", "27"="Colon_Transverse",
  "28"="Esophagus_Gastroesophageal_Junction", "29"="Esophagus_Mucosa",
  "30"="Esophagus_Muscularis", "46"="Small_Intestine_Terminal_Ileum",
  "48"="Stomach")

compartment <- function(x) {
  ifelse(x %in% BRAIN_TIS | grepl("^Brain", x), "Brain",
  ifelse(x %in% GUT_TIS   | grepl("^(Colon|Esophagus|Small_Intestine|Stomach|Ileum|Intestin)", x),
         "Gut", "Other"))
}

# =====================================================================
# 1. Gene-level layers (TWAS / SMR / PWAS / BLISS) - restrict to brain/gut
# =====================================================================
lg <- read_csv(file.path(P, "final/multiomics_core_long.csv"),
               show_col_types = FALSE) %>%
  mutate(p    = suppressWarnings(as.numeric(p)),
         stat = suppressWarnings(as.numeric(stat)),
         nlp  = -log10(pmax(p, 1e-300)),
         camp = compartment(panel))

lg_bg <- lg %>% filter(camp %in% c("Brain", "Gut"))

summ_bg <- lg_bg %>%
  group_by(gene, omics, camp) %>%
  summarise(n_panel = n(),
            n_sig   = sum(p < 0.05, na.rm = TRUE),
            min_p   = min(p, na.rm = TRUE),
            max_nlp = max(nlp, na.rm = TRUE),
            best    = stat[which.min(p)],
            .groups = "drop") %>%
  mutate(dir = ifelse(best >= 0, "(+)", "(-)"))

summ_all <- lg %>%
  group_by(gene, omics) %>%
  summarise(n_panel_all = n(), .groups = "drop")

# =====================================================================
# 2. COLOC layer (from the rebuilt 20-tissue brain/gut analysis).
#    COLOC has no p-value: strength is encoded by PP.H4
#    n_panel = tests that actually ran (>=5 overlapping SNPs)
#    n_sig   = PP.H4 > 0.75
# =====================================================================
co <- read.csv(file.path(P, "COLOC/COLOC_Phase5_AllResults.csv"),
               stringsAsFactors = FALSE) %>%
  mutate(PP4 = suppressWarnings(as.numeric(PP4)),
         camp = compartment(Tissue),
         tested = !is.na(PP4) & !is.na(NSNPs) & NSNPs >= 5)

co_gene <- co %>% filter(tested) %>%
  group_by(gene = Gene, camp) %>%
  summarise(n_panel = n(),
            n_sig   = sum(PP4 > 0.75),
            max_pp4 = max(PP4),
            best    = Tissue[which.max(PP4)],
            .groups = "drop")

# genes with brain/gut tissue pairs but <5 SNPs -> counted as "tested but underpowered"
co_skip <- co %>% filter(!tested, NSNPs > 0) %>%
  group_by(gene = Gene, camp) %>%
  summarise(n_panel = n(), .groups = "drop")

# =====================================================================
# 3. LDSC-SEG decoded enrichment (panel-level, per tissue)
# =====================================================================
seg <- read.csv(file.path(P, "figures/LDSC_SEG_MultiTissue_full_FDR.csv"),
                stringsAsFactors = FALSE)
seg$decoded <- seg$Label
gy <- sub("^GTEx_", "", seg$Label)
hit <- grepl("^[0-9]+$", gy)
seg$decoded[hit] <- ifelse(gy[hit] %in% names(GTEX_MAP),
                           GTEX_MAP[gy[hit]], seg$Label[hit])
seg$camp <- compartment(seg$decoded)
seg$is_gtex <- seg$Name %in% paste0("GTEx_", names(GTEX_MAP))

seg_bg <- seg %>% filter(is_gtex, camp %in% c("Brain", "Gut")) %>%
  mutate(tis = gsub("_", " ", gsub("[()]", "", decoded)))

seg_sig_brain <- seg %>% filter(is_gtex, camp == "Brain", FDR < 0.05)
seg_sig_gut   <- seg %>% filter(is_gtex, camp == "Gut",   FDR < 0.05)

# =====================================================================
# 4. Build the unified layer grid
# =====================================================================
L1 <- c("TWAS\n(GTEx brain/gut)", "SMR\n(GTEx brain/gut)", "COLOC\n(GTEx brain/gut)",
        "PWAS\n(plasma prot.)", "BLISS\n(pQTL)")
L2 <- c("Brain", "Gut")   # must match the values returned by compartment()

rows <- list()
for (g in CORE_ORDER) for (c1 in c("Brain","Gut")) for (lay in L1) {
  gs <- switch(lay,
    "TWAS\n(GTEx brain/gut)"   = summ_bg %>% filter(omics == "TWAS",  camp == c1, gene == g),
    "SMR\n(GTEx brain/gut)"    = summ_bg %>% filter(omics == "SMR",   camp == c1, gene == g),
    "PWAS\n(plasma prot.)"     = summ_bg %>% filter(omics == "PWAS",  camp == c1, gene == g),
    "BLISS\n(pQTL)"            = summ_bg %>% filter(omics == "BLISS", camp == c1, gene == g),
    "COLOC\n(GTEx brain/gut)"  = co_gene  %>% filter(camp == c1, gene == g))
  is_coloc <- grepl("^COLOC", lay)
  np <- if (nrow(gs)) gs$n_panel[1] else 0
  ns <- if (nrow(gs)) gs$n_sig[1]   else 0
  rows[[length(rows)+1]] <- data.frame(
    gene = g, camp = c1, layer = lay,
    n_panel = np, n_sig = ns,
    strength = if (nrow(gs)) { if (is_coloc) gs$max_pp4[1] * 10 else gs$max_nlp[1] } else NA_real_,
    strength_raw = if (nrow(gs)) { if (is_coloc) gs$max_pp4[1] else gs$max_nlp[1] } else NA_real_,
    dir = if (nrow(gs)) { if (is_coloc) "" else gs$dir[1] } else "",
    best = if (nrow(gs)) as.character(gs$best[1]) else "",
    is_coloc = is_coloc, stringsAsFactors = FALSE)
}
grid <- bind_rows(rows) %>%
  mutate(breadth = ifelse(n_panel > 0, n_sig / n_panel, NA_real_),
         lab = ifelse(n_panel > 0, sprintf("%d/%d", n_sig, n_panel), "–"),
         gene  = factor(gene,  levels = rev(CORE_ORDER)),
         layer = factor(layer, levels = L1),
         camp  = factor(camp,  levels = L2))

# =====================================================================
# 5. Figure 1 - bubble: 12 genes x (2 compartments x 5 layers)
#    size = strength; fill = replication breadth; outline colour = compartment
# =====================================================================
grid$size_v <- ifelse(is.na(grid$strength), 0, grid$strength)

p1 <- ggplot(grid, aes(x = layer, y = gene)) +
  geom_point(aes(size = size_v, fill = breadth),
             shape = 21, colour = "#2C3E50", stroke = 0.5) +
  geom_text(aes(label = lab), size = 2.6, colour = "grey15", fontface = "bold") +
  facet_grid(. ~ camp, scales = "free_x", space = "free_x") +
  scale_size_continuous(range = c(2.5, 14),
                        name = expression(atop("evidence strength", "-log[10](P)   |   PP.H4 x 10")),
                        breaks = c(0, 2, 5, 10, 20, 30)) +
  scale_fill_gradient2(low = "#F7F7F7", mid = "#FDAE61", high = "#B2182B",
                       midpoint = 0.25, na.value = "grey92",
                       name = "Replication\nbreadth") +
  labs(title = "Multi-omics cross-validation of 12 core depression-IBS genes along the Brain-Gut Axis",
       subtitle = paste0("Bubble size = strongest evidence per layer (TWAS/SMR: -log10 min P; COLOC: PP.H4 x 10); ",
                         "fill = nominally significant panels / panels tested.  ",
                         "n = ", nrow(lg_bg), " brain/gut TWAS-SMR-PWAS-BLISS panel tests + ",
                         sum(co$tested), " COLOC tests."),
       x = NULL, y = NULL) +
  theme_bw(base_size = 12) +
  theme(plot.title    = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(size = 7.6, colour = "grey30"),
        panel.grid.major = element_line(colour = "grey93"),
        strip.background = element_rect(fill = c("#D6EAF8", "#D5F5E3"), colour = "grey40"),
        strip.text = element_text(face = "bold", size = 12),
        axis.text.x = element_text(size = 8, face = "bold"),
        axis.text.y = element_text(size = 10.5),
        legend.position = "right")

ggsave(file.path(FD, "MultiOmics_crossvalidation_bubble.pdf"), p1,
       width = 12.5, height = 7.4, device = "pdf")
ggsave(file.path(FD, "MultiOmics_crossvalidation_bubble.png"), p1,
       width = 12.5, height = 7.4, dpi = 300)

# =====================================================================
# 6. Figure 2 - heatmap of strongest evidence, with significance masking
# =====================================================================
hm <- grid %>%
  mutate(nlp_plot = pmin(size_v, 30),
         dir_lab  = ifelse(n_panel > 0 & n_sig > 0, lab, ""),
         sig_star = ifelse(n_sig > 0, "*", ""))

p2 <- ggplot(hm, aes(x = layer, y = gene, fill = nlp_plot)) +
  geom_tile(colour = "white", linewidth = 0.9) +
  geom_text(aes(label = dir_lab), size = 2.7, colour = "white", fontface = "bold") +
  facet_grid(. ~ camp, scales = "free_x", space = "free_x") +
  scale_fill_gradientn(colours = c("#FFF7E6","#FEE391","#FE9929","#D95F0E","#7F2704"),
                       na.value = "grey92",
                       name = "Evidence strength\n(-log10 P; PP.H4x10)",
                       limits = c(0, 30)) +
  labs(title = "Brain-Gut Axis multi-omics evidence heatmap (12 core genes)",
       subtitle = paste0("Cell label = significant / tested panels. ",
                         "TWAS-SMR-PWAS-BLISS panels = p<0.05; COLOC panels = PP.H4>0.75. ",
                         "Grey = gene not tested in that compartment."),
       x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(plot.title    = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(size = 7.6, colour = "grey30"),
        strip.background = element_rect(fill = c("#D6EAF8", "#D5F5E3"), colour = "grey40"),
        strip.text = element_text(face = "bold", size = 12),
        axis.text.x = element_text(size = 8, face = "bold"),
        axis.text.y = element_text(size = 10.5),
        panel.grid = element_blank())

ggsave(file.path(FD, "MultiOmics_crossvalidation_heatmap.pdf"), p2,
       width = 12.5, height = 7.0, device = "pdf")
ggsave(file.path(FD, "MultiOmics_crossvalidation_heatmap.png"), p2,
       width = 12.5, height = 7.0, dpi = 300)

# =====================================================================
# 7. Figure 3 - LDSC-SEG brain vs gut tissue enrichment (decoded, per tissue)
# =====================================================================
p3 <- ggplot(seg_bg, aes(x = reorder(tis, -log10(P)), y = -log10(P), fill = camp)) +
  geom_col(width = 0.75, colour = "grey25", linewidth = 0.25) +
  geom_hline(yintercept = -log10(max(seg_bg$P[seg_bg$FDR < 0.05])),
             linetype = "dashed", colour = "grey35", linewidth = 0.4) +
  annotate("text", x = 0.6, y = -log10(max(seg_bg$P[seg_bg$FDR < 0.05])) + 0.12,
           label = sprintf("%d brain tissues at FDR<0.05; 0 gut tissues",
                           nrow(seg_sig_brain)), hjust = 0, size = 3, colour = "grey20") +
  scale_fill_manual(values = c("Brain" = "#2E86C1", "Gut" = "#28B463"), name = NULL) +
  labs(title = "LDSC-SEG tissue enrichment: the depression-IBS genetic signal is brain-specific",
       subtitle = paste0("Stratified LDSC on ", nrow(seg_bg),
                         " decoded GTEx brain/gut annotations from Multi_tissue_gene_expr_1000Gv3_ldscores."),
       x = NULL, y = expression(-log[10](italic(P)[LDSC-SEG])) ) +
  theme_bw(base_size = 11.5) +
  theme(plot.title    = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(size = 8.5, colour = "grey30"),
        axis.text.x = element_text(angle = 55, hjust = 1, size = 8.6),
        legend.position = "top")

ggsave(file.path(FD, "LDSC_SEG_brain_vs_gut_decoded.pdf"), p3,
       width = 11, height = 6.4, device = "pdf")
ggsave(file.path(FD, "LDSC_SEG_brain_vs_gut_decoded.png"), p3,
       width = 11, height = 6.4, dpi = 300)

# =====================================================================
# 8. Master summary table (brain/gut focused)
# =====================================================================
master <- grid %>%
  filter(n_panel > 0) %>%
  transmute(Gene = as.character(gene), Compartment = as.character(camp),
            Layer = as.character(layer), Panels_tested = n_panel,
            Panels_significant = n_sig, Breadth = round(breadth, 3),
            Evidence_strength = round(strength_raw, 4),
            Best_panel = best,
            Criterion = ifelse(is_coloc, "PP.H4>0.75", "P<0.05")) %>%
  arrange(Gene, Compartment, Layer)
write.csv(master, file.path(P, "final/MultiOmics_master_summary.csv"), row.names = FALSE)

# full 12 x 2 x 5 grid, including zeros, for auditability
grid_all <- grid %>%
  transmute(Gene = as.character(gene), Compartment = as.character(camp),
            Layer = as.character(layer), Panels_tested = n_panel,
            Panels_significant = n_sig, Breadth = round(breadth, 3),
            Evidence_strength = round(strength_raw, 4),
            Criterion = ifelse(is_coloc, "PP.H4>0.75", "P<0.05"))
write.csv(grid_all, file.path(P, "final/MultiOmics_brain_gut_grid.csv"), row.names = FALSE)

# =====================================================================
# 9. Console report
# =====================================================================
cat("\n================ BRAIN / GUT PANEL INVENTORY ================\n")
print(as.data.frame(lg %>% count(omics, camp) %>% arrange(omics, camp)))

cat("\n================ COLOC (rebuilt, 20 brain/gut tissues) ================\n")
cat(sprintf("total gene-tissue pairs evaluated : %d\n", nrow(co)))
cat(sprintf("tests with >=5 overlapping SNPs   : %d\n", sum(co$tested)))
cat(sprintf("skipped (<5 SNPs)                 : %d\n", sum(!co$tested)))
cat(sprintf("strong positives (PP.H4 > 0.75)   : %d\n", sum(co$PP4 > 0.75, na.rm = TRUE)))
cat("\n--- STRONG POSITIVES ---\n")
print(co %>% filter(PP4 > 0.75) %>%
        select(Gene, Tissue, NSNPs, PP4, PP3) %>% arrange(desc(PP4)))

cat("\n================ LDSC-SEG (decoded) ================\n")
cat(sprintf("brain tissues FDR<0.05 : %d / %d\n",
            nrow(seg_sig_brain), sum(seg_bg$camp == "Brain")))
cat(sprintf("gut   tissues FDR<0.05 : %d / %d\n",
            nrow(seg_sig_gut),   sum(seg_bg$camp == "Gut")))
cat("\n--- significant brain tissues ---\n")
print(seg_sig_brain %>% arrange(FDR) %>% select(decoded, Coefficient, P, FDR))
cat("\n--- best gut tissues ---\n")
print(seg_bg %>% filter(camp == "Gut") %>% arrange(P) %>%
        select(decoded, Coefficient, P, FDR) %>% head(10))

cat("\n================ TOP CELLS (n_sig>0) ================\n")
print(as.data.frame(master %>% filter(Panels_significant > 0) %>% head(40)))

cat("\n[DONE] Phase 8 brain-gut cross-validation figures\n")
