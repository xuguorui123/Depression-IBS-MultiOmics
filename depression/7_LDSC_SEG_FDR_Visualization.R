# ============================================================================
# Summarize and visualize depression LDSC-SEG enrichment.
# Panels: multi-tissue expression and ImmGen immune cell categories.
# ============================================================================

library(ggplot2)
library(dplyr)

run_ldsc_seg_analysis <- function(input_file, output_pdf, output_csv,
                                  plot_title, x_axis_label,
                                  pdf_width = 12, x_text_size = 9) {

  print(paste("Processing LDSC-SEG results:", plot_title))

  data_raw <- read.table(input_file, header = TRUE, stringsAsFactors = FALSE)
  print(paste("Input categories:", nrow(data_raw)))

  top_n <- 30
  fdr_cutoff <- 0.05

  data_all <- data_raw %>%
    mutate(p_numeric = as.numeric(Coefficient_P_value)) %>%
    mutate(fdr = p.adjust(p_numeric, method = "fdr")) %>%
    mutate(neg_log_p = -log10(p_numeric))

  data_sorted <- data_all %>%
    arrange(fdr, p_numeric)

  data_plot <- data_sorted %>%
    slice_head(n = top_n) %>%
    mutate(Unique_ID = paste0(Name, " (", row_number(), ")")) %>%
    mutate(Unique_ID = factor(Unique_ID, levels = Unique_ID))

  sig_ps <- data_plot %>% filter(fdr < fdr_cutoff)
  threshold_line <- if (nrow(sig_ps) > 0) min(sig_ps$neg_log_p) else -log10(0.05)

  data_plot$Color_Group <- ifelse(data_plot$fdr < fdr_cutoff,
                                  "Significant (FDR < 0.05)",
                                  "Non-significant")

  p <- ggplot(data_plot, aes(x = Unique_ID, y = neg_log_p, fill = Color_Group)) +
    geom_bar(stat = "identity", width = 0.7) +
    geom_hline(yintercept = threshold_line, linetype = "dashed", color = "black", linewidth = 0.8) +
    scale_fill_manual(values = c("Significant (FDR < 0.05)" = "#E41A1C",
                                 "Non-significant" = "#377EB8")) +
    scale_x_discrete(labels = data_plot$Name) +
    labs(
      x = x_axis_label,
      y = expression(-log[10](italic(P))),
      title = plot_title,
      subtitle = paste("Top", top_n, "categories (Sorted by FDR); dashed line = FDR <", fdr_cutoff)
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = x_text_size, color = "black"),
      axis.title = element_text(size = 12),
      legend.title = element_blank(),
      legend.position = "top"
    )

  ggsave(output_pdf, plot = p, width = pdf_width, height = 7)
  print(paste("Saved plot:", output_pdf))

  write.csv(data_all, file = output_csv, row.names = FALSE)
  print(paste("Saved full results:", output_csv))
  print("----------------------------------------------------------------------")
}

# Multi-tissue expression enrichment.
run_ldsc_seg_analysis(
  input_file   = "/path/to/project_data/depression_ibs/LDSC_SEG/Multi_tissue_gene_expr_1000Gv3_ldscores/Depression_MultiTissue_ALL.cell_type_results.txt",
  output_pdf   = "/path/to/project_data/depression_ibs/LDSC_SEG/Multi_tissue_gene_expr_1000Gv3_ldscores/Depression_MultiTissue_Plot.pdf",
  output_csv   = "/path/to/project_data/depression_ibs/LDSC_SEG/Multi_tissue_gene_expr_1000Gv3_ldscores/Depression_MultiTissue_Results_Full.csv",
  plot_title   = "LDSC-SEG: Depression Multi-tissue Enrichment",
  x_axis_label = "Tissues / Cell Types",
  pdf_width    = 12,
  x_text_size  = 9
)

# ImmGen immune cell enrichment.
run_ldsc_seg_analysis(
  input_file   = "/path/to/project_data/depression_ibs/LDSC_SEG/ImmGen_1000Gv3_ldscores/Depression_ImmGen_ALL.cell_type_results.txt",
  output_pdf   = "/path/to/project_data/depression_ibs/LDSC_SEG/ImmGen_1000Gv3_ldscores/Depression_ImmGen_Plot.pdf",
  output_csv   = "/path/to/project_data/depression_ibs/LDSC_SEG/ImmGen_1000Gv3_ldscores/Depression_ImmGen_Results_Full.csv",
  plot_title   = "LDSC-SEG: Depression ImmGen Immune Cell Enrichment",
  x_axis_label = "Immune Cell Types",
  pdf_width    = 13,
  x_text_size  = 8
)
