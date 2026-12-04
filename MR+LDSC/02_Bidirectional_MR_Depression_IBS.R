# ==============================================================================
# 02 - Bidirectional two-sample Mendelian randomization (Depression and IBS)
# Includes clumping, harmonization, Steiger filtering, MR-PRESSO, and reporting.
# ==============================================================================

# ------------------------------------------
# Global paths and settings
# ------------------------------------------
base_path <- "/path/to/project_data/depression_ibs"
plink_exe <- "/path/to/plink"
bfile_path <- "/path/to/1000G_EUR_reference/EU1000QC"

file_exp <- file.path(base_path, "34741163-GCST90016564-EFO_0000555-Build37.f.tsv.gz")
file_out <- file.path(base_path, "Depression_LDSC.txt")

# Global R options
options(error = NULL)
options(digits = 4)

# Analysis dependencies
library(TwoSampleMR)
library(MRPRESSO)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ieugwasr)
library(gridExtra)
library(forestploter)
library(grid)
library(data.table)

# Output directories
out_dir <- file.path(base_path, "MR_Final_Report_SOP_V3")
dir_summary <- file.path(out_dir, "Summary_Results")
dir_process <- file.path(out_dir, "Process_Files")
dir_logs    <- file.path(out_dir, "Logs")

for (d in c(dir_summary, dir_process, dir_logs)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

# ------------------------------------------
# Data loading, cleaning, and column mapping
# ------------------------------------------
smart_read_and_format <- function(file_path, type = "exposure", snps_to_keep = NULL) {
  raw_df <- data.table::fread(file_path, data.table = FALSE)

  # Map variant identifiers to SNP.
  upper_cols <- toupper(colnames(raw_df))
  if (any(c("NP", "VARIANT_ID") %in% upper_cols) && !("SNP" %in% upper_cols)) {
    target_idx <- which(upper_cols %in% c("NP", "VARIANT_ID"))[1]
    colnames(raw_df)[target_idx] <- "SNP"
  }

  # Standardize IBS columns and set the sample size.
  if (grepl("34741163|GCST90016564|IBS", file_path, ignore.case = TRUE)) {
    if ("p_value"          %in% colnames(raw_df)) raw_df$P    <- raw_df$p_value
    if ("beta"             %in% colnames(raw_df)) raw_df$BETA <- raw_df$beta
    if ("standard_error"   %in% colnames(raw_df)) raw_df$SE   <- raw_df$standard_error
    if ("effect_allele"    %in% colnames(raw_df)) raw_df$A1   <- raw_df$effect_allele
    if ("other_allele"     %in% colnames(raw_df)) raw_df$A2   <- raw_df$other_allele
    if ("effect_allele_frequency" %in% colnames(raw_df)) raw_df$FRQ <- raw_df$effect_allele_frequency
    if (!"N" %in% colnames(raw_df)) raw_df$N <- 486601
  }

  # Identify the sample-size column.
  n_col_name <- "samplesize"
  if ("N" %in% toupper(colnames(raw_df))) {
    n_col_name <- colnames(raw_df)[toupper(colnames(raw_df)) == "N"][1]
  } else {
    stop(paste("Dataset", file_path, "is missing a sample-size (N) column."))
  }

  if (!is.null(snps_to_keep)) raw_df <- raw_df[raw_df$SNP %in% snps_to_keep, ]

  formatted_dat <- format_data(
    dat = raw_df, type = type,
    snp_col = "SNP", beta_col = "BETA", se_col = "SE",
    effect_allele_col = "A1", other_allele_col = "A2",
    eaf_col = "FRQ", pval_col = "P",
    samplesize_col = n_col_name
  )
  return(formatted_dat)
}

run_mr_by_count <- function(dat_input) {
  cnt <- nrow(dat_input)
  if (cnt == 0) return(NULL)

  res <- if (cnt %in% c(1, 2)) {
    mr(dat_input, method_list = c("mr_wald_ratio", "mr_ivw"))
  } else {
    mr(dat_input, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median", "mr_simple_mode", "mr_weighted_mode"))
  }

  if (is.null(res) || nrow(res) == 0) return(NULL)
  for (col in c("b", "se", "pval")) { if (!col %in% colnames(res)) res[[col]] <- NA }
  res$b    <- suppressWarnings(as.numeric(unlist(res$b)))
  res$se   <- suppressWarnings(as.numeric(unlist(res$se)))
  res$pval <- suppressWarnings(as.numeric(unlist(res$pval)))

  return(res)
}

# ------------------------------------------
# Instrument selection and bidirectional MR analysis
# ------------------------------------------
run_visual_mr <- function(exp_file, out_file, exp_name, out_name) {
  label <- paste(exp_name, "->", out_name)
  message(paste("\n=========================================\n>>> Starting analysis:", label))

  tryCatch({
    # Extract instruments and perform local clumping.
    exp_dat_raw <- smart_read_and_format(exp_file, type = "exposure")
    threshold <- 5e-8
    exp_sig <- subset(exp_dat_raw, pval.exposure < threshold)

    if (nrow(exp_sig) == 0) {
      message("No SNPs at P < 5e-8; relaxing the threshold to P < 5e-6.")
      threshold <- 5e-6
      exp_sig <- subset(exp_dat_raw, pval.exposure < threshold)
    }
    if (nrow(exp_sig) == 0) stop("No significant SNPs remain after threshold relaxation.")

    exp_clumped_ids <- ld_clump(dplyr::tibble(rsid = exp_sig$SNP, pval = exp_sig$pval.exposure),
                                clump_kb = 10000, clump_r2 = 0.001,
                                bfile = bfile_path, plink_bin = plink_exe)
    exp_clumped <- exp_sig %>% filter(SNP %in% exp_clumped_ids$rsid)

    out_dat <- smart_read_and_format(out_file, type = "outcome", snps_to_keep = exp_clumped$SNP)
    if (is.null(out_dat) || nrow(out_dat) == 0) stop("No instrumental SNPs matched the outcome data.")

    # Harmonization and quality control
    dat <- harmonise_data(exp_clumped, out_dat, action = 1)
    dat <- dat[dat$mr_keep == TRUE, ]

    dat <- dat %>%
      mutate(R2 = (2 * eaf.exposure * (1 - eaf.exposure) * beta.exposure^2),
             F_stat = (beta.exposure / se.exposure)^2) %>%
      filter(F_stat >= 10)

    if (nrow(dat) == 0) stop("No SNPs remain after F-statistic filtering.")

    # Steiger directionality filtering
    steiger_p_overall <- NA

    global_n_exp <- max(dat$samplesize.exposure, na.rm = TRUE)
    global_n_out <- max(dat$samplesize.outcome, na.rm = TRUE)
    dat$samplesize.exposure[is.na(dat$samplesize.exposure)] <- global_n_exp
    dat$samplesize.outcome[is.na(dat$samplesize.outcome)] <- global_n_out

    dat_clean_steiger <- dat %>%
      filter(!is.na(beta.exposure) & !is.na(beta.outcome) &
               !is.na(se.exposure) & !is.na(se.outcome) &
               !is.na(pval.exposure) & !is.na(pval.outcome))

    if (nrow(dat_clean_steiger) > 0) {
      dat_clean_steiger <- suppressWarnings(steiger_filtering(dat_clean_steiger))
      valid_snps <- dat_clean_steiger %>% filter(steiger_dir == TRUE) %>% pull(SNP)

      if (length(valid_snps) == 0) {
        message("Warning: Steiger filtering indicated that all SNP directions may be incorrect; retaining the original data for review.")
      } else {
        dat <- dat %>% filter(SNP %in% valid_snps)
      }

      steiger_res <- tryCatch({ directionality_test(dat) }, error = function(e) NULL)
      if (!is.null(steiger_res) && nrow(steiger_res) > 0) {
        if ("steiger_pval" %in% colnames(steiger_res)) {
          steiger_p_overall <- steiger_res$steiger_pval[1]
        } else if ("pval" %in% colnames(steiger_res)) {
          steiger_p_overall <- steiger_res$pval[1]
        }
      }
    } else {
      message("Warning: Steiger testing was skipped because required statistics are missing.")
    }

    n_snps <- nrow(dat)
    if (n_snps == 0) stop("No usable SNPs remain after cleaning.")
    mean_F <- mean(dat$F_stat, na.rm = TRUE)
    total_R2 <- sum(dat$R2, na.rm = TRUE)

    # MR method selection
    res_final <- run_mr_by_count(dat)
    if (is.null(res_final)) stop("The MR engine did not return a valid result table.")

    het_p <- NA; ple_p <- NA; presso_g_p <- NA; presso_d_p <- NA
    if (n_snps >= 3) {
      het <- mr_heterogeneity(dat)
      ple <- mr_pleiotropy_test(dat)
      het_p <- if (any(het$method == "Inverse variance weighted")) het$Q_pval[het$method == "Inverse variance weighted"][1] else NA
      ple_p <- if (nrow(ple) > 0) ple$pval[1] else NA

      if (!is.na(het_p) && het_p < 0.05 && n_snps >= 4) {
        message("Significant heterogeneity detected; running MR-PRESSO (seed 1234).")
        set.seed(1234)
        presso_res <- tryCatch({
          mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
                    SdOutcome = "se.outcome", SdExposure = "se.exposure",
                    OUTLIERtest = TRUE, DISTORTIONtest = TRUE, data = dat, NbDistribution = 10000)
        }, error = function(e) NULL)

        if (!is.null(presso_res)) {
          presso_g_p <- presso_res$`MR-PRESSO results`$`Global Test`$Pvalue
          presso_d_p_raw <- presso_res$`MR-PRESSO results`$`Distortion Test`$Pvalue
          if (length(presso_d_p_raw) > 0 && !is.na(presso_d_p_raw[1])) presso_d_p <- presso_d_p_raw[1]

          outlier_raw <- presso_res$`MR-PRESSO results`$`Distortion Test`$`Outliers Indices`
          if (!is.null(outlier_raw) && !any(is.na(outlier_raw)) && !any(as.character(outlier_raw) == "NA")) {
            dat_clean <- dat[-as.numeric(outlier_raw), ]
            res_clean_tmp <- run_mr_by_count(dat_clean)
            if (!is.null(res_clean_tmp)) {
              res_final <- res_clean_tmp
              total_R2 <- sum(dat_clean$R2, na.rm = TRUE)
              mean_F <- mean(dat_clean$F_stat, na.rm = TRUE)
              n_snps <- nrow(dat_clean)
              if (n_snps >= 3) {
                het_v2 <- mr_heterogeneity(dat_clean); ple_v2 <- mr_pleiotropy_test(dat_clean)
                het_p <- het_v2$Q_pval[het_v2$method == "Inverse variance weighted"][1]; ple_p <- ple_v2$pval[1]
              } else { het_p <- NA; ple_p <- NA }
              dat <- dat_clean
            }
          }
        }
      }
    }

    # Save intermediate results
    process_subdir <- file.path(dir_process, paste0(exp_name, "_to_", out_name))
    dir.create(process_subdir, showWarnings = FALSE)
    write.csv(dat, file.path(process_subdir, "Harmonised_Clean_Data.csv"), row.names = FALSE)
    write.csv(res_final, file.path(process_subdir, "Raw_MR_Results.csv"), row.names = FALSE)

    if (n_snps >= 3) {
      p_scatter <- mr_scatter_plot(res_final, dat)[[1]]
      res_single <- mr_singlesnp(dat)
      p_forest <- mr_forest_plot(res_single)[[1]]
      lim_bounds <- quantile(c(res_single$b - 1.96*res_single$se, res_single$b + 1.96*res_single$se),
                             probs = c(0.05, 0.95), na.rm = TRUE) * 1.5
      p_forest <- p_forest + coord_cartesian(xlim = lim_bounds) +
        labs(caption = "Note: X-axis dynamically truncated to prevent visual distortion.")

      p_funnel <- mr_funnel_plot(res_single)[[1]]
      p_loo <- mr_leaveoneout_plot(mr_leaveoneout(dat))[[1]]

      pdf(file.path(process_subdir, "Quality_Control_Plots.pdf"), width = 12, height = 10)
      grid.arrange(p_scatter, p_funnel, p_loo, nrow = 2, ncol = 2)
      print(p_forest)
      dev.off()
    }

    # Build the standardized 18-column summary
    res_summary <- res_final %>%
      mutate(Exposure_Name = exp_name, Outcome_Name = out_name,
             Direction = paste(exp_name, "->", out_name),
             nsnp = n_snps, OR = exp(b),
             `95% CI_Lower` = exp(b - 1.96 * se),
             `95% CI_Upper` = exp(b + 1.96 * se),
             Total_R2 = total_R2, Mean_F = mean_F,
             Het_P = het_p, Pleio_P = ple_p,
             Steiger_P = steiger_p_overall,
             PRESSO_Global_P = presso_g_p,
             PRESSO_Distortion_P = presso_d_p)

    write.table(data.frame(Exposure = exp_name, Outcome = out_name, Status = "Success",
                           SNPs = n_snps, Message = "OK"),
                file.path(dir_logs, "Run_Status_Log.csv"),
                append = TRUE, sep = ",", row.names = FALSE,
                col.names = !file.exists(file.path(dir_logs, "Run_Status_Log.csv")))

    return(list(summary = res_summary))

  }, error = function(e) {
    message("Analysis skipped: ", e$message)
    write.table(data.frame(Exposure = exp_name, Outcome = out_name, Status = "Failed",
                           SNPs = 0, Message = e$message),
                file.path(dir_logs, "Run_Status_Log.csv"),
                append = TRUE, sep = ",", row.names = FALSE,
                col.names = !file.exists(file.path(dir_logs, "Run_Status_Log.csv")))
    return(NULL)
  })
}

# ------------------------------------------
# Run forward and reverse analyses
# ------------------------------------------
res_pos <- run_visual_mr(file_exp, file_out, "IBS", "Depression")
res_rev <- run_visual_mr(file_out, file_exp, "Depression", "IBS")

# ------------------------------------------
# Format results and export the summary
# ------------------------------------------
final_list <- list()
if (!is.null(res_pos)) final_list[[1]] <- res_pos$summary %>%
  mutate(across(c(Het_P, Pleio_P, Steiger_P, PRESSO_Global_P, PRESSO_Distortion_P), as.character))
if (!is.null(res_rev)) final_list[[2]] <- res_rev$summary %>%
  mutate(across(c(Het_P, Pleio_P, Steiger_P, PRESSO_Global_P, PRESSO_Distortion_P), as.character))

if (length(final_list) > 0) {
  df_long <- bind_rows(final_list) %>%
    mutate(across(c(Het_P, Pleio_P, Steiger_P, PRESSO_Global_P, PRESSO_Distortion_P),
                  ~ suppressWarnings(as.numeric(gsub("<|>", "", .)))),
           Total_R2 = as.numeric(Total_R2), Mean_F = as.numeric(Mean_F))

  main_res <- df_long %>% filter(method %in% c("Inverse variance weighted", "Wald ratio"))
  pos_sig <- any(main_res$Exposure_Name == "IBS" & main_res$pval < 0.05, na.rm = TRUE)
  rev_sig <- any(main_res$Exposure_Name == "Depression" & main_res$pval < 0.05, na.rm = TRUE)
  causal_label <- case_when(
    pos_sig & !rev_sig ~ "Forward only",
    !pos_sig & rev_sig ~ "Reverse only",
    pos_sig & rev_sig ~ "Bidirectional",
    TRUE ~ "Null"
  )

  final_summary <- df_long %>%
    rename(Method = method, P_value = pval) %>%
    mutate(FDR_Adjusted_P = p.adjust(P_value, method = "fdr"),
           Causal_Direction = causal_label) %>%
    select(Exposure_Name, Outcome_Name, Direction, nsnp, Method, OR,
           `95% CI_Lower`, `95% CI_Upper`,
           P_value, FDR_Adjusted_P, Steiger_P, Het_P, Pleio_P,
           PRESSO_Global_P, PRESSO_Distortion_P,
           Total_R2, Mean_F, Causal_Direction)
  write.csv(final_summary, file.path(dir_summary, "Full_MR_Methods_Summary.csv"), row.names = FALSE)

  format_p_val <- function(p) {
    if (is.na(p) || as.character(p) == "") return("")
    p_num <- as.numeric(p)
    if (is.na(p_num)) return("")
    if (p_num < 0.001) return("< 0.001")
    return(sprintf("%.1e", p_num))
  }

  plot_data <- final_summary %>%
    group_by(Direction) %>%
    mutate(
      is_first = row_number() == 1,
      Method_Short = case_when(
        Method == "Inverse variance weighted" ~ "IVW",
        Method == "MR Egger" ~ "MR-Egger",
        Method == "Weighted median" ~ "W-Med",
        Method == "Simple mode" ~ "S-Mode",
        Method == "Weighted mode" ~ "W-Mode",
        Method == "Wald ratio" ~ "Wald",
        TRUE ~ Method
      ),
      `OR (95% CI)` = ifelse(is.na(OR), "", sprintf("%.2f (%.2f to %.2f)", OR, `95% CI_Lower`, `95% CI_Upper`)),
      P = sapply(P_value, format_p_val),
      FDR_P = sapply(FDR_Adjusted_P, format_p_val),
      `Steiger_P` = ifelse(is_first, sapply(Steiger_P, format_p_val), ""),
      `Het_P` = ifelse(is_first, sapply(Het_P, format_p_val), ""),
      `Pleio_P` = ifelse(is_first, sapply(Pleio_P, format_p_val), ""),
      `PRESSO_G` = ifelse(is_first, sapply(PRESSO_Global_P, format_p_val), ""),
      `PRESSO_D` = ifelse(is_first, sapply(PRESSO_Distortion_P, format_p_val), ""),
      `R2 (%)` = ifelse(is_first & !is.na(Total_R2), sprintf("%.2f%%", Total_R2 * 100), ""),
      `F Stat` = ifelse(is_first & !is.na(Mean_F), sprintf("%.1f", Mean_F), ""),
      nsnp_display = ifelse(is_first, as.character(nsnp), ""),
      Exposure_display = ifelse(is_first, Exposure_Name, ""),
      Outcome_display = ifelse(is_first, Outcome_Name, ""),
      Causal = ifelse(is_first, Causal_Direction, ""),
      ` ` = paste(rep(" ", 30), collapse = " "),
      low = log(OR) - 1.96 * abs((log(OR) - log(`95% CI_Lower`)) / 1.96),
      hi  = log(OR) + 1.96 * abs((log(`95% CI_Upper`) - log(OR)) / 1.96)
    ) %>% ungroup()

  cols_to_plot <- c("Exposure_display", "Outcome_display", "Method_Short", "nsnp_display",
                    "R2 (%)", "F Stat", "OR (95% CI)", " ",
                    "P", "FDR_P", "Steiger_P", "Het_P", "Pleio_P", "PRESSO_G", "PRESSO_D", "Causal")

  tm <- forest_theme(base_size = 8, ci_col = "#4575b4", refline_col = "red",
                     core = list(bg_params = list(fill = c("white", "#F7F7F7"))),
                     core_line_gp = gpar(col = "black", lwd = 0.5))

  p_final_table <- forest(
    data = plot_data[, cols_to_plot],
    est = log(plot_data$OR), lower = plot_data$low, upper = plot_data$hi,
    ci_column = 8, ref_line = 0, theme = tm,
    footnote = "Abbreviations: IVW = Inverse variance weighted; W-Med = Weighted median; W-Mode = Weighted mode; S-Mode = Simple mode; PRESSO_G = MR-PRESSO Global Test; PRESSO_D = MR-PRESSO Distortion Test; FDR_P = FDR Adjusted P-value."
  )

  pdf_width  <- max(16, length(cols_to_plot) * 1.1)
  pdf_height <- max(4, nrow(plot_data) * 0.45 + 1.5)

  pdf(file.path(dir_summary, "All_Methods_Forest_Enhanced.pdf"), width = pdf_width, height = pdf_height)
  print(p_final_table)
  dev.off()

  message(paste("\n>>> Bidirectional analysis completed. Causal classification:", causal_label))
  message(">>> Standardized summary and forest plot saved to: ", dir_summary)
} else {
  message("Fatal error: neither analysis direction produced usable results.")
}
