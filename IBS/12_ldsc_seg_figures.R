# ============================================================================
# Summarize IBS LDSC-SEG results for Multi_tissue and ImmGen.
# Compute FDR for all records, rank globally, plot the top 30,
# and save each result set separately.
# ============================================================================

# 1. Load packages.
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

# Create the shared figure output directory.
out_dir <- "/path/to/project_data/ibs/figures"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ============================================================================
# 2. Define the shared data-processing and plotting function.
# ============================================================================
run_ldsc_seg_analysis <- function(input_file, output_pdf, output_csv, 
                                  plot_title, x_axis_label, 
                                  pdf_width = 12, x_text_size = 9) {
  
  print(paste(">>> Starting analysis pipeline:", plot_title))
  
  # --- Read data ---
  data_raw <- read.table(input_file, header = TRUE, stringsAsFactors = FALSE)
  print(paste("    Input rows:", nrow(data_raw)))
  
  # --- Core parameters ---
  top_n <- 30
  fdr_cutoff <- 0.05
  
  # --- Step 1: Calculate FDR for all records ---
  data_all <- data_raw %>%
    mutate(p_numeric = as.numeric(Coefficient_P_value)) %>%
    mutate(fdr = p.adjust(p_numeric, method = "fdr")) %>%
    mutate(neg_log_p = -log10(p_numeric))
  
  # --- Step 2: Sort globally ---
  data_sorted <- data_all %>%
    arrange(fdr, p_numeric)
  
  # --- Step 3: Select the top 30 records for plotting ---
  data_plot <- data_sorted %>%
    slice_head(n = top_n) %>%
    mutate(Unique_ID = paste0(Name, " (", row_number(), ")")) %>%
    mutate(Unique_ID = factor(Unique_ID, levels = Unique_ID))
  
  # --- Step 4: Position the FDR threshold line ---
  sig_ps <- data_plot %>% filter(fdr < fdr_cutoff)
  threshold_line <- if (nrow(sig_ps) > 0) min(sig_ps$neg_log_p) else -log10(0.05)
  
  # --- Step 5: Assign significance colors ---
  data_plot$Color_Group <- ifelse(data_plot$fdr < fdr_cutoff,
                                  "Significant (FDR < 0.05)",
                                  "Non-significant")
  
  # --- Step 6: Draw the vertical bar chart ---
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
  
  # --- Step 7: Save outputs ---
  ggsave(output_pdf, plot = p, width = pdf_width, height = 7)
  print(paste("    [OK] Plot saved to:", output_pdf))
  
  write.csv(data_all, file = output_csv, row.names = FALSE)
  print(paste("    [OK] Full results saved to:", output_csv))
  print("----------------------------------------------------------------------")
}

# ============================================================================
# 3. Run the analysis queue.
# ============================================================================

# Task A: Multi_tissue enrichment.
run_ldsc_seg_analysis(
  input_file   = "/path/to/project_data/ibs/LDSC/IBS_MTAG_MultiTissue.cell_type_results.txt",
  output_pdf   = file.path(out_dir, "IBS_MultiTissue_Plot.pdf"),
  output_csv   = file.path(out_dir, "IBS_MultiTissue_Results_Full.csv"),
  plot_title   = "LDSC-SEG: IBS Multi-tissue Enrichment",
  x_axis_label = "Tissues / Cell Types",
  pdf_width    = 12,
  x_text_size  = 9
)

# Task B: ImmGen immune-cell enrichment.
run_ldsc_seg_analysis(
  input_file   = "/path/to/project_data/ibs/LDSC/IBS_MTAG_ImmGen.cell_type_results.txt",
  output_pdf   = file.path(out_dir, "IBS_ImmGen_Plot.pdf"),
  output_csv   = file.path(out_dir, "IBS_ImmGen_Results_Full.csv"),
  plot_title   = "LDSC-SEG: IBS ImmGen Immune Cell Enrichment",
  x_axis_label = "Immune Cell Types",
  pdf_width    = 13, # Wider canvas retained from the original script.
  x_text_size  = 8   # Smaller labels retained from the original script.
)
