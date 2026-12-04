# ==========================================
# Heatmap of TWAS associations across GTEx v8 brain tissues.
# Core genes are read from the four-method intersection table.
# ==========================================

# Absolute TWAS summary directory; replace for your environment.
TWAS_DIR <- "/path/to/project_data/depression_ibs/TWAS/final_summary"
BASE_DIR <- "/path/to/project_data/depression_ibs"
setwd(TWAS_DIR)

library(dplyr)
library(tidyr)
library(ComplexHeatmap)
library(circlize)

# Load the core-gene list.
KEY_GENES_FILE <- file.path(BASE_DIR, "Depression_MTAG_KeyGenes_AllMethods_FDR05.txt")
if (!file.exists(KEY_GENES_FILE)) stop("Core-gene intersection file not found: ", KEY_GENES_FILE)
key_genes_df <- read.delim(KEY_GENES_FILE, header = TRUE)
core_genes <- unique(key_genes_df$symbol)
cat(sprintf("Loaded %d core genes.\n", length(core_genes)))

# --- load TWAS results ---
input_file <- "Depression_core_genes_results.tsv"
if (!file.exists(input_file)) stop("TWAS core-gene result file not found: ", input_file)

data <- read.delim(input_file, check.names = FALSE, stringsAsFactors = FALSE)
data$FDR <- as.numeric(as.character(data$FDR))
data$TWAS.Z <- as.numeric(as.character(data$TWAS.Z))

# Retain genes with FDR < 0.05.
sig_genes <- data %>%
  filter(FDR < 0.05) %>%
  pull(Symbol) %>%
  unique()

if (length(sig_genes) == 0) {
  message("No gene reached FDR < 0.05; displaying the first 20 genes.")
  sig_genes <- head(unique(data$Symbol), 20)
}

# ============================================================
# Select GTEx v8 brain tissues.
# ============================================================
available_tissues <- unique(data$TISSUE_SIMPLE)
brain_tissues <- grep("Brain", available_tissues, value = TRUE, ignore.case = TRUE)
cat(sprintf("Detected %d brain tissues: %s\n",
            length(brain_tissues),
            paste(brain_tissues, collapse = ", ")))

if (length(brain_tissues) == 0) {
  stop("No brain tissue was found in the TISSUE_SIMPLE column.")
}

target_tissues <- brain_tissues

# Build the TWAS Z-score matrix.
plot_df <- data %>%
  filter(toupper(Symbol) %in% toupper(sig_genes)) %>%
  filter(TISSUE_SIMPLE %in% target_tissues) %>%
  select(Symbol, TISSUE_SIMPLE, TWAS.Z) %>%
  group_by(Symbol, TISSUE_SIMPLE) %>%
  summarise(TWAS.Z = mean(TWAS.Z, na.rm = TRUE), .groups = 'drop') %>%
  pivot_wider(names_from = TISSUE_SIMPLE, values_from = TWAS.Z)

if (nrow(plot_df) == 0) stop("No TWAS record was found for the selected genes and brain tissues.")

mat <- as.matrix(plot_df[, -1])
rownames(mat) <- plot_df$Symbol
mat[is.na(mat)] <- 0

# Build the FDR matrix for significance annotation.
p_df <- data %>%
  filter(toupper(Symbol) %in% toupper(sig_genes)) %>%
  filter(TISSUE_SIMPLE %in% target_tissues) %>%
  select(Symbol, TISSUE_SIMPLE, FDR) %>%
  group_by(Symbol, TISSUE_SIMPLE) %>%
  summarise(FDR = min(FDR, na.rm = TRUE), .groups = 'drop') %>%
  pivot_wider(names_from = TISSUE_SIMPLE, values_from = FDR)

p_mat <- as.matrix(p_df[, -1])
rownames(p_mat) <- p_df$Symbol
p_mat <- p_mat[rownames(mat), colnames(mat)]

# Assign tissue-group annotation.
tissues <- colnames(mat)
tissue_cat <- rep("Brain", length(tissues))
group_colors <- c("Brain" = "#377EB8")

top_anno <- HeatmapAnnotation(
  Tissue_Group = tissue_cat,
  col = list(Tissue_Group = group_colors),
  show_annotation_name = TRUE,
  annotation_name_side = "right"
)

# Map TWAS Z-scores to a diverging color scale.
col_fun <- colorRamp2(c(-5, 0, 5), c("#313695", "white", "#a50026"))

# Write the brain-tissue TWAS heatmap.
output_name <- "Depression_brain_tissue_TWAS_results.pdf"

dynamic_height <- max(6, nrow(mat) * 0.25)
pdf(output_name, width = max(8.5, length(target_tissues) * 1.7), height = dynamic_height)

ht <- Heatmap(mat,
              name = "TWAS Z-score",
              col = col_fun,
              top_annotation = top_anno,
              column_title = "Brain Tissue Association (Depression)",
              row_names_gp = gpar(fontsize = 9, fontface = "italic"),
              column_names_gp = gpar(fontsize = 10),
              cluster_rows = TRUE,
              cluster_columns = TRUE,
              cell_fun = function(j, i, x, y, width, height, fill) {
                if (!is.na(p_mat[i, j]) && p_mat[i, j] < 0.05) {
                  grid.text("*", x, y, gp = gpar(fontsize = 12, col = "black"))
                }
              },
              rect_gp = gpar(col = "white", lwd = 0.5)
)

draw(ht, merge_legend = TRUE)
dev.off()

cat("Brain-tissue TWAS heatmap completed.\n")
cat(sprintf("Saved PDF: %s\n", output_name))
cat(sprintf("Plotted %d genes across %d tissues.\n", nrow(mat), length(target_tissues)))
