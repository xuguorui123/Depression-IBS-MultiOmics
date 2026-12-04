# ==============================================================================
# Colocalization analysis of depression GWAS and GTEx v7 eQTL signals.
# Brain and gut tissues are evaluated for four-method core genes.
# ==============================================================================

library(coloc)
library(data.table)
library(tidyverse)
library(ggplot2)

# Input and output paths; replace with local absolute locations.
gwas_path <- "/path/to/project_data/depression_ibs/MTAG/Depression_IBS_MTAG_res_trait_1.txt.gz"
eqtl_dir  <- "/path/to/external_resources/coloc-main/GTEx_Analysis_v7_eQTL"
output_dir <- "/path/to/project_data/depression_ibs/coloc"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

summary_csv  <- file.path(output_dir, "Depression_BRAIN_COLOC_SUMMARY.csv")
positive_csv <- file.path(output_dir, "Significant_Positive_Coloc_Results.csv")
output_pdf   <- file.path(output_dir, "Colocalization_Bubble_Heatmap_Brain.pdf")

pp4_threshold <- 0.75

# Load the four-method core-gene list.
KEY_GENES_FILE <- "/path/to/project_data/depression_ibs/Depression_MTAG_KeyGenes_AllMethods_FDR05.txt"
if (!file.exists(KEY_GENES_FILE)) stop("Core-gene intersection file not found: ", KEY_GENES_FILE)
key_genes_df <- fread(KEY_GENES_FILE)
target_genes <- unique(key_genes_df$symbol)
cat(sprintf("Loaded %d core genes.\n", length(target_genes)))

# Analysis parameters retained from the original study.
total_N <- 494164
case_proportion <- 0.05 # Depression case proportion in the GWAS
p12_val <- 1e-5

# Select brain and gut eQTL files.
target_files <- list.files(eqtl_dir, pattern = "^(Brain|Colon|Small_Intestine).*signif_variant_gene_pairs.txt.gz$")
cat(sprintf("Selected eQTL tissue files: %d\n", length(target_files)))
cat(paste(target_files, collapse = "\n"), "\n")

# ==============================================================================
# Prepare GWAS records for allele-orientation matching.
# ==============================================================================
message("Preparing GWAS data for colocalization.\n")
gwas_raw <- fread(gwas_path)

gwas_prepared <- gwas_raw %>%
  filter(!is.na(mtag_z) & !is.na(FRQ) & FRQ > 0 & FRQ < 1) %>%
  mutate(
    CHR_clean = gsub("chr", "", as.character(CHR)),
    gtex_id1 = paste(CHR_clean, BP, A1, A2, "b37", sep = "_"),
    gtex_id2 = paste(CHR_clean, BP, A2, A1, "b37", sep = "_")
  ) %>%
  rename(beta = mtag_beta, se = mtag_se)

# ==============================================================================
# Run colocalization for each tissue and core gene.
# ==============================================================================
message(sprintf("Evaluating %d tissue files for %d core genes.\n",
                length(target_files), length(target_genes)))
final_combined_results <- list()

for (i in seq_along(target_files)) {
  tissue_file <- target_files[i]
  tissue_name <- gsub(".v7.signif_variant_gene_pairs.txt.gz", "", tissue_file)
  message(sprintf("  -> [%d/%d] Processing: %s", i, length(target_files), tissue_name))
  
  eqtl_data <- fread(file.path(eqtl_dir, tissue_file))
  egene_path <- file.path(eqtl_dir, gsub("signif_variant_gene_pairs", "egenes", tissue_file))
  egene_map <- fread(egene_path) %>% select(gene_id, gene_name)
  
  tissue_results <- list()
  
  for (gene in target_genes) {
    ens_ids <- egene_map %>% filter(gene_name == gene) %>% pull(gene_id)
    if (length(ens_ids) == 0) next
    
    for (eid in ens_ids) {
      gene_eqtl <- eqtl_data[gene_id == eid]
      if (nrow(gene_eqtl) < 5) next
      
      merged <- inner_join(gwas_prepared, gene_eqtl, by = c("gtex_id1" = "variant_id"))
      if (nrow(merged) < 5) {
        merged <- inner_join(gwas_prepared, gene_eqtl, by = c("gtex_id2" = "variant_id"))
      }
      if (nrow(merged) < 5) next
      
      d1 <- list(snp = merged$SNP, beta = merged$beta, varbeta = (merged$se)^2,
                 type = "cc", s = case_proportion, N = total_N)
      d2 <- list(snp = merged$SNP, beta = merged$slope, varbeta = (merged$slope_se)^2,
                 type = "quant", sdY = 1, N = 400)
      
      res <- tryCatch({ coloc.abf(d1, d2, p12 = p12_val) }, error = function(e) return(NULL))
      
      if (!is.null(res)) {
        res_row <- as.data.frame(t(res$summary))
        res_row$Tissue <- tissue_name
        res_row$Gene <- gene
        res_row$NSNPs <- nrow(merged)
        tissue_results[[paste(gene, eid, sep = "_")]] <- res_row
      }
    }
  }
  
  if (length(tissue_results) > 0) {
    tissue_df <- bind_rows(tissue_results)
    final_combined_results[[tissue_name]] <- tissue_df
    write.csv(tissue_df, file.path(output_dir, paste0(tissue_name, "_results.csv")), row.names = FALSE)
  }
}

# ==============================================================================
# Summarize and visualize positive colocalization signals.
# ==============================================================================
message("Summarizing colocalization results.\n")

if (length(final_combined_results) > 0) {
  all_results <- bind_rows(final_combined_results)
  write.csv(all_results, summary_csv, row.names = FALSE)
  
  positive_results <- all_results %>%
    filter(PP.H4.abf > pp4_threshold) %>%
    arrange(desc(PP.H4.abf)) %>%
    select(Tissue, Gene, NSNPs, PP.H4.abf, PP.H3.abf, everything())
  
  if (nrow(positive_results) > 0) {
    write.csv(positive_results, positive_csv, row.names = FALSE)
    message(sprintf("Positive colocalizations: %d (PP.H4 > %.2f).", nrow(positive_results), pp4_threshold))
    
    # ==========================================================================
    # Build the tissue-by-gene PP.H4 bubble heatmap.
    # ==========================================================================
    message("Plotting positive colocalization signals.\n")
    
    plot_data <- positive_results %>%
      # Remove the leading tissue-group prefix for display.
      mutate(Tissue_Clean = gsub("^(Brain|Colon|Small_Intestine)_", "", Tissue)) %>%
      group_by(Gene) %>% mutate(Mean_PP4 = mean(PP.H4.abf)) %>% ungroup() %>%
      mutate(Gene = reorder(Gene, -Mean_PP4),
             Tissue_Clean = factor(Tissue_Clean, levels = sort(unique(Tissue_Clean))))
    
    p <- ggplot(plot_data, aes(x = Gene, y = Tissue_Clean)) +
      geom_point(aes(size = PP.H4.abf, fill = PP.H4.abf), shape = 21, color = "black", stroke = 0.5) +
      scale_fill_viridis_c(option = "plasma", name = "PP.H4.abf", limits = c(0.75, 1)) +
      scale_size_continuous(range = c(3, 10), name = "PP.H4.abf") +
      theme_bw() +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, face = "bold.italic", color = "black", size = 11),
        axis.text.y = element_text(color = "black", size = 11),
        axis.title = element_blank(),
        panel.grid.major = element_line(color = "grey85", linetype = "dashed"),
        panel.grid.minor = element_blank(),
        legend.position = "right",
        legend.title = element_text(face = "bold")
      ) +
      labs(
        title = "Colocalization Signals across Brain and Gut Tissues (Depression)",
        subtitle = sprintf("Genes with strong posterior probability (PP.H4 > %s)", pp4_threshold)
      )
    
    print(p)
    ggsave(output_pdf, plot = p, width = max(9, length(unique(plot_data$Gene)) * 0.9),
           height = max(5, length(unique(plot_data$Tissue_Clean)) * 0.6), dpi = 300)
    
    message("\n=======================================================")
    message("Colocalization analysis completed.")
    message("Summary table: ", summary_csv)
    message("Positive results: ", positive_csv)
    message("Bubble heatmap: ", output_pdf)
    message("=======================================================")
    
  } else {
    message("No gene met the PP.H4 threshold; no positive-results plot was generated.")
  }
} else {
  message("No colocalization result was generated.")
}
