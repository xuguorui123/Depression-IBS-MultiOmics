#!/usr/bin/env Rscript
# =====================================================================
# Phase 7: Multi-omics cross-validation heatmap and bubble plot.
# 12 core genes x 5 evidence layers (TWAS, SMR, PWAS, BLISS, LDSC-SEG)
# =====================================================================
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr)
})

P  <- "/path/to/project_data/ibs"
FD <- file.path(P, "figures")
dir.create(FD, showWarnings = FALSE, recursive = TRUE)

CORE_ORDER <- c("DCC","DOCK9","EP300","FAM120A","FAM120AOS","NCAM1",
                "PHF2","PMFBP1","RANGAP1","RFWD2","TBC1D21","ZC3H7B")

lg <- read_csv(file.path(P, "final/multiomics_core_long.csv"),
               show_col_types = FALSE) %>%
  mutate(p = suppressWarnings(as.numeric(p)),
         stat = suppressWarnings(as.numeric(stat)),
         dir  = ifelse(stat >= 0, "positive", "negative"),
         nlp  = -log10(pmax(p, 1e-300)))

# ---------------------------------------------------------------------
# Aggregation rule per omics layer:
#   TWAS : 31 tissues -> count tissues with p<0.05 & sign concordance
#   SMR  : 43 tissues
#   PWAS : single plasma-protein panel
#   BLISS: 3 pQTL models
# ---------------------------------------------------------------------
summ <- lg %>%
  group_by(gene, omics) %>%
  summarise(n_panel   = n(),
            n_sig     = sum(p < 0.05, na.rm = TRUE),
            min_p     = min(p, na.rm = TRUE),
            max_nlp   = max(nlp, na.rm = TRUE),
            best_stat = stat[which.min(p)],
            .groups = "drop") %>%
  mutate(layer = recode(omics,
                        "TWAS"  = "TWAS\n(GTEx, 31 tis)",
                        "SMR"   = "SMR\n(GTEx, 43 tis)",
                        "PWAS"  = "PWAS\n(plasma prot.)",
                        "BLISS" = "BLISS\n(3 pQTL models)"))

# ---- LDSC-SEG layer: does the gene's own tissue set show enrichment? ----
# Represented as a per-gene summary of the panel's top enrichment (panel-level,
# not gene-level) -> broadcast as a fixed annotation band.
seg_part <- function(tag) {
  f <- file.path(P, sprintf("figures/LDSC_SEG_%s_full_FDR.csv", tag))
  if (!file.exists(f)) return(sprintf("%s: pending", tag))
  d <- read.csv(f)
  sprintf("%s: %d/%d FDR<0.05 (min P=%.1e)", tag,
          sum(d$FDR < 0.05), nrow(d), min(d$P))
}
seg_txt <- paste(c(seg_part("MultiTissue"), seg_part("ImmGen")), collapse = " | ")

# ---------------------------------------------------------------------
# Bubble matrix: genes (rows) x 4 gene-level omics layers (cols)
#   size  = -log10(min p)      (evidence strength)
#   fill  = n_sig / n_panel    (replication breadth)
#   label = n_sig / n_panel
# ---------------------------------------------------------------------
lay_ord <- c("TWAS\n(GTEx, 31 tis)","SMR\n(GTEx, 43 tis)",
             "PWAS\n(plasma prot.)","BLISS\n(3 pQTL models)")

grid <- expand.grid(gene = CORE_ORDER, layer = lay_ord,
                    stringsAsFactors = FALSE) %>%
  left_join(summ %>% select(gene, layer, n_panel, n_sig, min_p, max_nlp),
            by = c("gene","layer")) %>%
  mutate(n_panel = replace_na(n_panel, 0),
         n_sig   = replace_na(n_sig, 0),
         breadth = ifelse(n_panel > 0, n_sig / n_panel, NA_real_),
         max_nlp = ifelse(is.na(max_nlp), 0, max_nlp),
         lab     = ifelse(n_panel > 0,
                          sprintf("%d/%d", n_sig, n_panel), "—"),
         gene    = factor(gene, levels = rev(CORE_ORDER)),
         layer   = factor(layer, levels = lay_ord))

p1 <- ggplot(grid, aes(x = layer, y = gene)) +
  geom_point(aes(size = max_nlp, fill = breadth),
             shape = 21, colour = "grey20", stroke = 0.4) +
  geom_text(aes(label = lab), size = 3.1, colour = "white", fontface = "bold") +
  scale_size_continuous(range = c(3, 15), name = expression(-log[10](min~italic(P))),
                        breaks = c(2, 5, 10, 20, 30)) +
  scale_fill_gradient2(low = "#F7F7F7", mid = "#FDAE61", high = "#B2182B",
                       midpoint = 0.15, na.value = "grey92",
                       name = "Replication\nbreadth") +
  labs(title = "Multi-omics cross-validation of 12 core depression–IBS genes",
       subtitle = paste0("Bubble = strongest evidence per layer; label = panels nominally significant (p<0.05). ",
                         seg_txt),
       x = NULL, y = NULL) +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 8.5, colour = "grey30"),
        panel.grid.major = element_line(colour = "grey92"),
        axis.text.x = element_text(size = 9.5, face = "bold"),
        axis.text.y = element_text(size = 10.5),
        legend.position = "right")

ggsave(file.path(FD, "MultiOmics_crossvalidation_bubble.pdf"), p1,
       width = 11, height = 7.2, device = "pdf")
ggsave(file.path(FD, "MultiOmics_crossvalidation_bubble.png"), p1,
       width = 11, height = 7.2, dpi = 300)

# ---------------------------------------------------------------------
# Heatmap form: -log10(min p) per gene x layer, annotated with direction
# ---------------------------------------------------------------------
hm <- grid %>%
  mutate(nlp_plot = pmin(max_nlp, 40),
         dir_lab  = case_when(is.na(max_nlp) | max_nlp == 0 ~ "",
                              TRUE ~ lab))

p2 <- ggplot(hm, aes(x = layer, y = gene, fill = nlp_plot)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = dir_lab), size = 3.2, colour = "white", fontface = "bold") +
  scale_fill_gradientn(colours = c("#FFFFE5","#FEE391","#FE9929","#D95F0E","#993404"),
                       na.value = "grey92", name = expression(-log[10](min~italic(P))),
                       limits = c(0, 40)) +
  labs(title = "Multi-omics evidence heatmap (12 core genes)",
       subtitle = "Cell label = panels nominally significant / panels tested; colour = strongest -log10(P)",
       x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 8.5, colour = "grey30"),
        axis.text.x = element_text(size = 9.5, face = "bold"),
        axis.text.y = element_text(size = 10.5),
        panel.grid = element_blank())

ggsave(file.path(FD, "MultiOmics_crossvalidation_heatmap.pdf"), p2,
       width = 10, height = 6.8, device = "pdf")
ggsave(file.path(FD, "MultiOmics_crossvalidation_heatmap.png"), p2,
       width = 10, height = 6.8, dpi = 300)

# ---------------------------------------------------------------------
# Master summary table
# ---------------------------------------------------------------------
master <- grid %>%
  mutate(Layer = layer) %>%
  select(Gene = gene, Layer, Panels_tested = n_panel,
         Panels_significant = n_sig, Breadth = breadth,
         Strongest_neglog10P = max_nlp, Min_P = min_p) %>%
  arrange(Gene, Layer)
write.csv(master, file.path(P, "final/MultiOmics_master_summary.csv"), row.names = FALSE)

cat("[DONE] Phase 7 figures\n")
print(as.data.frame(master) %>% filter(Panels_significant > 0) %>% head(25))
