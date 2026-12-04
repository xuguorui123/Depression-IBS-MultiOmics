# ==============================================================================
# 06b - MTAG effect visualization and reviewer validation (Depression)
# Produces Miami and QQ plots, FDR evidence tables, and mean chi-square statistics.
# ==============================================================================

library(data.table)
library(ggplot2)
library(dplyr)

# Path configuration
PROJECT_DATA_DIR <- "/path/to/project_data/depression_ibs"
gwas_file <- file.path(PROJECT_DATA_DIR, "Depression_LDSC.txt")
mtag_file <- file.path(PROJECT_DATA_DIR, "MTAG", "Depression_IBS_MTAG_res_trait_1.txt")
output_dir <- file.path(PROJECT_DATA_DIR, "MTAG")

miami_pdf_out <- file.path(output_dir, "Miami_plot_Depression_MTAG.pdf")
qq_pdf_out    <- file.path(output_dir, "QQ_plot_Depression_MTAG.pdf")
output_csv    <- file.path(output_dir, "MTAG_Reviewer_Response_Table_Depression.csv")
summary_txt   <- file.path(output_dir, "MTAG_Evidence_Summary_Depression.txt")

# ==============================================================================
# Data loading and merging
# ==============================================================================
cat("Step 1: Reading and merging the original GWAS and MTAG results...\n")
gwas <- fread(gwas_file, select = c("SNP", "CHR", "BP", "P"))
setnames(gwas, "P", "P_GWAS")

mtag <- fread(mtag_file, select = c("SNP", "CHR", "BP", "mtag_pval"))
setnames(mtag, "mtag_pval", "P_MTAG")

gwas[, P_GWAS := as.numeric(P_GWAS)]
gwas[, BP := as.numeric(BP)]
mtag[, P_MTAG := as.numeric(P_MTAG)]

gwas <- gwas[!is.na(P_GWAS) & !is.na(BP)]
mtag <- mtag[!is.na(P_MTAG)]

merged_data <- merge(gwas, mtag[, .(SNP, P_MTAG)], by = "SNP")
rm(gwas, mtag); gc()

# ==============================================================================
# Miami and QQ plots
# ==============================================================================
cat("\nStep 2: Generating plots...\n")

set.seed(123)
plot_data <- merged_data[P_GWAS < 0.05 | P_MTAG < 0.05 | runif(.N) < 0.05]

chr_max <- merged_data %>%
  group_by(CHR) %>%
  summarise(BP_max = max(BP, na.rm = TRUE)) %>%
  arrange(CHR) %>%
  mutate(tot = cumsum(as.numeric(BP_max)) - BP_max)

plot_data <- plot_data %>%
  left_join(chr_max, by = "CHR") %>%
  mutate(BPcum = BP + tot)

axisdf <- plot_data %>%
  group_by(CHR) %>%
  summarize(center = (max(BPcum) + min(BPcum)) / 2)

plot_data <- plot_data %>%
  mutate(
    logP_GWAS = -log10(P_GWAS),
    logP_MTAG = log10(P_MTAG)
  )

sig_line <- -log10(5e-8)
text_x_pos <- max(plot_data$BPcum) * 0.85

# Miami plot
cat("Generating Miami plot...\n")
p_miami <- ggplot(plot_data, aes(x = BPcum)) +
  geom_hline(yintercept = sig_line, color = "#EB3B5A", linetype = "dashed", size = 0.6) +
  geom_hline(yintercept = -sig_line, color = "#EB3B5A", linetype = "dashed", size = 0.6) +
  geom_hline(yintercept = 0, color = "grey40", size = 0.6) +
  geom_point(aes(y = logP_GWAS, color = as.factor(CHR)), alpha = 0.7, size = 0.8) +
  geom_point(aes(y = logP_MTAG, color = as.factor(CHR)), alpha = 0.7, size = 0.8) +
  scale_color_manual(values = rep(c("#3c6382", "#82ccdd"), length(unique(plot_data$CHR)))) +
  scale_x_continuous(label = axisdf$CHR, breaks = axisdf$center, expand = c(0.01, 0)) +
  scale_y_continuous(labels = abs, limits = c(min(plot_data$logP_MTAG) * 1.1, max(plot_data$logP_GWAS) * 1.1)) +
  theme_classic() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 8, angle = 0, vjust = 0.5),
    axis.text.y = element_text(size = 10),
    axis.title.y = element_text(size = 12, face = "bold"),
    axis.title.x = element_text(size = 12, face = "bold")
  ) +
  labs(
    x = "Chromosome",
    y = expression(paste("-log"[10], "(", italic("P"), "-value)")),
    title = "Miami Plot: Original GWAS (Top) vs MTAG Enhanced (Bottom) - Depression"
  ) +
  annotate("text", x = text_x_pos, y = max(plot_data$logP_GWAS) * 0.8,
           label = "Original GWAS", fontface = "bold.italic", size = 4.5, color = "#3c6382") +
  annotate("text", x = text_x_pos, y = min(plot_data$logP_MTAG) * 0.8,
           label = "MTAG Result", fontface = "bold.italic", size = 4.5, color = "#e15f41")

ggsave(filename = miami_pdf_out, plot = p_miami, width = 11, height = 6.5, dpi = 300)

# Overlay QQ plot
cat("Generating overlay QQ plot...\n")
n_snps <- nrow(merged_data)
expected_p <- -log10(ppoints(n_snps))

obs_gwas <- sort(-log10(merged_data$P_GWAS), decreasing = TRUE)
obs_mtag <- sort(-log10(merged_data$P_MTAG), decreasing = TRUE)

idx <- c(1:10000, seq(10001, n_snps, by = 100))
qq_data <- data.frame(
  Expected = c(expected_p[idx], expected_p[idx]),
  Observed = c(obs_gwas[idx], obs_mtag[idx]),
  Dataset = rep(c("Original GWAS", "MTAG"), each = length(idx))
)
qq_data$Dataset <- factor(qq_data$Dataset, levels = c("Original GWAS", "MTAG"))

p_qq <- ggplot(qq_data, aes(x = Expected, y = Observed, color = Dataset)) +
  geom_abline(intercept = 0, slope = 1, color = "grey30", linetype = "dashed", size = 0.8) +
  geom_point(alpha = 0.6, size = 1.2) +
  scale_color_manual(values = c("Original GWAS" = "#38ada9", "MTAG" = "#eb2f06")) +
  theme_classic() +
  theme(
    legend.position = c(0.2, 0.85),
    legend.title = element_blank(),
    legend.text = element_text(size = 10, face = "bold"),
    legend.background = element_rect(fill = alpha("white", 0.6), color = "grey90"),
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12, face = "bold")
  ) +
  labs(
    x = expression(paste("Expected -log"[10], "(", italic("P"), "-value)")),
    y = expression(paste("Observed -log"[10], "(", italic("P"), "-value)")),
    title = "Overlay QQ Plot: Power Enhancement - Depression"
  )

ggsave(filename = qq_pdf_out, plot = p_qq, width = 5.5, height = 5.5, dpi = 300)

rm(plot_data, qq_data, obs_gwas, obs_mtag, expected_p); gc()

# ==============================================================================
# FDR and reviewer evidence comparison
# ==============================================================================
cat("\nStep 3: Calculating FDR and reviewer evidence levels...\n")

merged_data[, FDR_MTAG := p.adjust(P_MTAG, method = "fdr")]

mtag_sig_snps <- merged_data[P_MTAG < 5e-8]
cat(paste0("MTAG significant variants: ", nrow(mtag_sig_snps), "\n"))

mtag_sig_snps[, Evidence_Level := cut(P_GWAS,
                                      breaks = c(0, 5e-8, 1e-5, 0.05, 1),
                                      labels = c("Genome-wide Significant",
                                                 "Suggestive",
                                                 "Nominal",
                                                 "No Evidence"),
                                      include.lowest = TRUE)]

summary_table <- mtag_sig_snps %>%
  group_by(Evidence_Level) %>%
  summarise(
    Count = n(),
    Percentage = paste0(round(n() / nrow(mtag_sig_snps) * 100, 2), "%"),
    Mean_P_GWAS = mean(P_GWAS, na.rm = TRUE),
    Min_FDR_MTAG = min(FDR_MTAG, na.rm = TRUE)
  )

fwrite(mtag_sig_snps, output_csv)

write.table(summary_table, summary_txt, quote = FALSE, sep = "\t", row.names = FALSE)

# ==============================================================================
# Genome-wide mean chi-square statistics
# ==============================================================================
cat("\nStep 4: Calculating genome-wide mean chi-square statistics...\n")

z_gwas <- qnorm(merged_data$P_GWAS / 2, lower.tail = FALSE)
chi2_gwas <- z_gwas^2
mean_chi2_gwas <- mean(chi2_gwas[is.finite(chi2_gwas)], na.rm = TRUE)

z_mtag <- qnorm(merged_data$P_MTAG / 2, lower.tail = FALSE)
chi2_mtag <- z_mtag^2
mean_chi2_mtag <- mean(chi2_mtag[is.finite(chi2_mtag)], na.rm = TRUE)

sink(summary_txt, append = TRUE)
cat("\n\n========================================================\n")
cat("MTAG power enhancement summary (mean chi-square)\n")
cat(paste0("Original Depression GWAS Mean Chi2: ", round(mean_chi2_gwas, 4), "\n"))
cat(paste0("MTAG-enhanced Depression Mean Chi2: ", round(mean_chi2_mtag, 4), "\n"))
cat("========================================================\n")
sink()

cat("\n========================================================\n")
cat("Visualization and validation completed.\n")
cat(paste0("[1] Miami plot: ", miami_pdf_out, "\n"))
cat(paste0("[2] Overlay QQ plot: ", qq_pdf_out, "\n"))
cat(paste0("[3] Significant-variant table: ", output_csv, "\n"))
cat(paste0("[4] Summary statistics: ", summary_txt, "\n"))
cat("========================================================\n")
