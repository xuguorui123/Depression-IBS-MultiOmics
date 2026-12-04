# ==============================================================================
# Bidirectional MR using eQTLGen blood cis-eQTLs for CNTN5.
# External outcomes: Depression_LDSC and IBS_LDSC.
# ==============================================================================

library(data.table)

# ==============================================================================
# Extract the target cis-eQTL records from the full eQTLGen files.
# ==============================================================================

# Absolute paths are required before setwd().
work_dir <- "/path/to/project_data/depression_ibs/cis_eQTL"
dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)

eqtl_file <- "/path/to/reference_data/ciseqtl/2019-12-11-cis-eQTLsFDR-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz"
af_file   <- "/path/to/reference_data/ciseqtl/2018-07-18_SNP_AF_for_AlleleB_combined_allele_counts_and_MAF_pos_added.txt.gz"

# Pre-filter with zgrep to avoid loading the complete eQTLGen table into R.
cat("Extracting CNTN5 cis-eQTL records with zgrep...\n")
cmd_eqtl <- paste0("zgrep -w -E 'GeneSymbol|CNTN5' ", shQuote(eqtl_file))
target_genes_data <- fread(cmd = cmd_eqtl)
cat("CNTN5 cis-eQTL rows extracted:", nrow(target_genes_data), "\n")

if (nrow(target_genes_data) > 0) {
  cat("Loading allele-frequency data...\n")
  af_data <- fread(af_file)

  cat("Merging allele frequencies with CNTN5 cis-eQTL records...\n")
  merged_data <- merge(target_genes_data, af_data, by = "SNP", all.x = TRUE)

  cat("Writing the final CNTN5 cis-eQTL table...\n")
  cntn5_final <- merged_data[GeneSymbol == "CNTN5"]
  fwrite(cntn5_final, file.path(work_dir, "CNTN5_cis_eQTLs_with_AF.csv"))
  cat(sprintf("Exported CNTN5 cis-eQTL rows: %d\n", nrow(cntn5_final)))
} else {
  cat("No CNTN5 cis-eQTL record was detected in eQTLGen blood data.\n")
  fwrite(data.table(), file.path(work_dir, "CNTN5_cis_eQTLs_with_AF.csv"))
}

# ==============================================================================
# Run bidirectional MR using eQTLGen and disease GWAS data.
# ==============================================================================

# Absolute MR output directory.
base_path <- "/path/to/project_data/depression_ibs/cis_single_gene_mr"
dir.create(base_path, recursive = TRUE, showWarnings = FALSE)

plink_exe  <- "/path/to/plink"
bfile_path <- "/path/to/1000G_EUR_reference/EU1000QC"

# eQTLGen sample size.
DICT_N_EXP <- 31684

library(TwoSampleMR)
library(ieugwasr)
library(MRPRESSO)
library(forestploter)
library(dplyr)
library(grid)
library(data.table)

# Initialize summary, processing, and log directories.
setwd(base_path)
dir.create("Summary_Results", showWarnings = FALSE)
dir.create("Process_Files", showWarnings = FALSE)
dir.create("Logs", showWarnings = FALSE)

log_file <- "Logs/Run_Status_Log.csv"
if (!file.exists(log_file)) {
  write.csv(data.frame(Exposure = character(), Outcome = character(), Direction = character(),
                       Status = character(), Available_SNPs = integer(), Note = character()),
            log_file, row.names = FALSE)
}

log_status <- function(exp, out, direction, status, nsnp, note = "") {
  log_df <- data.frame(Exposure = exp, Outcome = out, Direction = direction,
                       Status = status, Available_SNPs = nsnp, Note = note)
  write.table(log_df, log_file, append = TRUE, sep = ",", col.names = FALSE, row.names = FALSE)
}

# Locate the CNTN5 cis-eQTL exposure file.
cis_dir <- "/path/to/project_data/depression_ibs/cis_eQTL"
exposure_file <- file.path(cis_dir, "CNTN5_cis_eQTLs_with_AF.csv")

if (file.exists(exposure_file) && file.info(exposure_file)$size > 0) {
  exposure_files <- exposure_file
} else {
  cat("CNTN5 cis-eQTL input is absent or empty; MR analysis will be skipped.\n")
  cat("The brain-specific eQTL signal is evaluated in the GTEx v8 single-gene MR script.\n")
  quit(save = "no", status = 0)
}

outcome_files <- c(
  "/path/to/project_data/depression_ibs/34741163-GCST90016564-EFO_0000555-Build37.f.tsv.gz",
  "/path/to/project_data/depression_ibs/Depression_LDSC.txt"
)

# ==============================================================================
# Apply MR methods according to the number of available instruments.
# ==============================================================================
run_mr_pipeline <- function(clean_dat, nsnp_count) {
  if (nsnp_count == 1) {
    temp_res <- mr(clean_dat, method_list = c("mr_wald_ratio"))
  } else if (nsnp_count == 2) {
    temp_res <- mr(clean_dat, method_list = c("mr_ivw_fe"))
  } else {
    temp_res <- mr(clean_dat, method_list = c("mr_ivw", "mr_egger_regression",
                   "mr_weighted_median", "mr_simple_mode", "mr_weighted_mode"))
  }

  if (is.null(temp_res) || nrow(temp_res) == 0) return(list(res = NULL, het = NA, pleio = NA))

  temp_res$b    <- suppressWarnings(as.numeric(unlist(temp_res$b)))
  temp_res$se   <- suppressWarnings(as.numeric(unlist(temp_res$se)))
  temp_res$pval <- suppressWarnings(as.numeric(unlist(temp_res$pval)))

  h_p <- NA; p_p <- NA
  if (nsnp_count >= 3) {
    het   <- tryCatch({ mr_heterogeneity(clean_dat, method_list = c("mr_ivw", "mr_egger_regression")) }, error = function(e) NULL)
    pleio <- tryCatch({ mr_pleiotropy_test(clean_dat) }, error = function(e) NULL)
    if (!is.null(het) && nrow(het) > 0 && "Inverse variance weighted" %in% het$method)
      h_p <- het$Q_pval[het$method == "Inverse variance weighted"][1]
    if (!is.null(pleio) && nrow(pleio) > 0) p_p <- pleio$pval[1]
  }
  return(list(res = temp_res, het = h_p, pleio = p_p))
}

# ==============================================================================
# Process each disease outcome separately.
# ==============================================================================
for (out_file in outcome_files) {

  out_name <- gsub("_GRCh37_LDSC\\.txt|_LDSC\\.txt|\\.tsv\\.gz|-Build37.*", "", basename(out_file))
  out_name <- gsub("34741163-GCST90016564-EFO_0000555", "IBS", out_name)
  exp_name <- "CNTN5"

  cat(sprintf("Processing MR pair: %s -> %s\n", exp_name, out_name))

  process_dir <- paste0("Process_Files/", exp_name, "_to_", out_name)
  dir.create(process_dir, showWarnings = FALSE)

  # --------------------------------------------------------------------------
  # [forward MR]: Exposure (eQTL) -> Outcome (Disease)
  # --------------------------------------------------------------------------
  forward_pval <- NA
  tryCatch({
    cat("Running forward MR: eQTL -> disease...\n")
    exp_raw <- data.table::fread(exposure_files, data.table = FALSE)
    if ("NP" %in% colnames(exp_raw)) colnames(exp_raw)[colnames(exp_raw) == "NP"] <- "SNP"
    if ("variant_id" %in% colnames(exp_raw)) colnames(exp_raw)[colnames(exp_raw) == "variant_id"] <- "SNP"

    exp_raw <- exp_raw[grepl("^rs", exp_raw$SNP), ]
    if (nrow(exp_raw) == 0) stop("Exposure data contain no valid rsID.")

    exp_raw$AlleleB_all <- as.numeric(exp_raw$AlleleB_all)
    exp_raw$Zscore      <- as.numeric(exp_raw$Zscore)
    exp_raw$NrSamples   <- DICT_N_EXP

    exp_raw$Beta <- exp_raw$Zscore / sqrt(2 * exp_raw$AlleleB_all *
                    (1 - exp_raw$AlleleB_all) * (exp_raw$NrSamples + exp_raw$Zscore^2))
    exp_raw$SE <- abs(exp_raw$Beta / exp_raw$Zscore)

    exp_dat <- format_data(exp_raw, type = "exposure", snp_col = "SNP",
                           beta_col = "Beta", se_col = "SE",
                           effect_allele_col = "AssessedAllele",
                           other_allele_col = "OtherAllele",
                           eaf_col = "AlleleB_all", pval_col = "Pvalue",
                           samplesize_col = "NrSamples")

    clump_df <- data.frame(rsid = exp_dat$SNP, pval = exp_dat$pval.exposure)
    clumped_snps <- ieugwasr::ld_clump(clump_df, clump_kb = 10000, clump_r2 = 0.001,
                                       plink_bin = plink_exe, bfile = bfile_path)
    exp_dat <- exp_dat[exp_dat$SNP %in% clumped_snps$rsid, ]

    out_raw <- data.table::fread(out_file, data.table = FALSE)
    if ("NP" %in% colnames(out_raw)) colnames(out_raw)[colnames(out_raw) == "NP"] <- "SNP"

    # Standardize IBS GWAS columns for TwoSampleMR.
    if (grepl("34741163|GCST90016564", out_file)) {
      if ("variant_id" %in% colnames(out_raw)) colnames(out_raw)[colnames(out_raw) == "variant_id"] <- "SNP"
      if (!"N" %in% colnames(out_raw)) out_raw$N <- 486601
      if ("p_value" %in% colnames(out_raw)) { out_raw$P <- out_raw$p_value }
      if ("beta" %in% colnames(out_raw)) { out_raw$BETA <- out_raw$beta }
      if ("standard_error" %in% colnames(out_raw)) { out_raw$SE <- out_raw$standard_error }
      if ("effect_allele" %in% colnames(out_raw)) { out_raw$A1 <- out_raw$effect_allele }
      if ("other_allele" %in% colnames(out_raw)) { out_raw$A2 <- out_raw$other_allele }
      if ("effect_allele_frequency" %in% colnames(out_raw)) { out_raw$FRQ <- out_raw$effect_allele_frequency }
    }

    out_overlap <- out_raw[out_raw$SNP %in% exp_dat$SNP, ]
    if (nrow(out_overlap) == 0) stop("Outcome data contain no overlapping SNP.")

    out_dat <- format_data(out_overlap, type = "outcome", snp_col = "SNP",
                           beta_col = "BETA", se_col = "SE",
                           effect_allele_col = "A1", other_allele_col = "A2",
                           eaf_col = "FRQ", pval_col = "P", samplesize_col = "N")

    dat <- harmonise_data(exposure_dat = exp_dat, outcome_dat = out_dat, action = 1)
    dat$F_stat <- (dat$beta.exposure / dat$se.exposure)^2
    dat <- dat[dat$F_stat >= 10, ]
    nsnp <- nrow(dat)
    if (nsnp == 0) stop("No SNP remained after F-statistic filtering (F >= 10).")

    mr_out <- run_mr_pipeline(dat, nsnp)
    res <- mr_out$res; Het_P <- mr_out$het; Pleio_P <- mr_out$pleio
    PRESSO_Global <- NA; PRESSO_Distortion <- NA

    if (!is.na(Het_P) && Het_P < 0.05 && nsnp >= 4) {
      set.seed(1234)
      presso_run <- tryCatch({
        mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
                  SdOutcome = "se.outcome", SdExposure = "se.exposure",
                  OUTLIERtest = TRUE, DISTORTIONtest = TRUE,
                  data = dat, NbDistribution = 1000, SignifThreshold = 0.05)
      }, error = function(e) NULL)
      if (!is.null(presso_run)) {
        PRESSO_Global <- presso_run[["MR-PRESSO results"]][["Global Test"]]$Pvalue
        outliers <- presso_run[["MR-PRESSO results"]][["Distortion Test"]][["Outliers Indices"]]
        if (!is.null(outliers) && !any(is.na(outliers)) && !any(as.character(outliers) == "NA")) {
          outliers <- as.numeric(outliers)
          presso_d_raw <- presso_run[["MR-PRESSO results"]][["Distortion Test"]]$Pvalue
          if (length(presso_d_raw) > 0 && !is.na(presso_d_raw[1])) PRESSO_Distortion <- presso_d_raw[1]
          dat <- dat[-outliers, ]
          mr_out <- run_mr_pipeline(dat, nrow(dat))
          if (!is.null(mr_out$res)) { res <- mr_out$res; Het_P <- mr_out$het; Pleio_P <- mr_out$pleio }
        }
      }
    }
    if (is.null(res)) stop("MR model fitting failed.")

    # Complete Steiger directionality diagnostics.
    dat_steiger <- dat[!is.na(dat$beta.exposure) & !is.na(dat$se.exposure) &
                        !is.na(dat$pval.exposure) &
                        !is.na(dat$beta.outcome) & !is.na(dat$se.outcome) &
                        !is.na(dat$pval.outcome), ]

    steiger_p <- NA; total_r2 <- NA
    steiger_res <- tryCatch({ directionality_test(dat_steiger) }, error = function(e) {
      log_status(exp_name, out_name, "Forward", "Warning", nrow(dat), "Steiger directionality test failed.")
      return(NULL)
    })
    if (!is.null(steiger_res) && nrow(steiger_res) > 0) {
      steiger_p <- if ("steiger_pval" %in% colnames(steiger_res)) steiger_res$steiger_pval[1]
                   else steiger_res$pval[1]
      total_r2 <- steiger_res$snp_r2.exposure[1]
    }

    if (nrow(dat) >= 3) {
      pdf(paste0(process_dir, "/1_Scatter_Plot.pdf")); print(mr_scatter_plot(res, dat)); dev.off()
      pdf(paste0(process_dir, "/2_Forest_Plot.pdf")); print(mr_forest_plot(mr_singlesnp(dat))); dev.off()
      pdf(paste0(process_dir, "/3_Funnel_Plot.pdf")); print(mr_funnel_plot(mr_singlesnp(dat))); dev.off()
      pdf(paste0(process_dir, "/4_LeaveOneOut_Plot.pdf")); print(mr_leaveoneout_plot(mr_leaveoneout(dat))); dev.off()
    }

    main_method <- ifelse(nrow(dat) == 1, "Wald ratio", "Inverse variance weighted")
    main_idx <- which(res$method == main_method)
    forward_pval <- if (length(main_idx) > 0) res$pval[main_idx[1]] else res$pval[1]

    for (i in 1:nrow(res)) {
      row_res <- data.frame(
        Exposure_Name = exp_name, Outcome_Name = out_name, Direction = "Forward",
        nsnp = res$nsnp[i], Method = res$method[i], OR = exp(res$b[i]),
        `95% CI_Lower` = exp(res$b[i] - 1.96 * res$se[i]),
        `95% CI_Upper` = exp(res$b[i] + 1.96 * res$se[i]),
        P_value = res$pval[i], FDR_Adjusted_P = NA,
        Steiger_P = steiger_p, Het_P = Het_P, Pleio_P = Pleio_P,
        PRESSO_Global_P = PRESSO_Global, PRESSO_Distortion_P = PRESSO_Distortion,
        Total_R2 = total_r2, Mean_F = mean(dat$F_stat), Causal_Direction = NA,
        check.names = FALSE
      )
      fw_path <- "Summary_Results/Full_MR_Methods_Summary.csv"
      if (!file.exists(fw_path)) write.csv(row_res, fw_path, row.names = FALSE)
      else write.table(row_res, fw_path, append = TRUE, sep = ",", col.names = FALSE, row.names = FALSE)
    }
    log_status(exp_name, out_name, "Forward", "Success", nrow(dat))
  }, error = function(e) { log_status(exp_name, out_name, "Forward", "Failed", 0, e$message) })

  # --------------------------------------------------------------------------
  # [reverse MR]: Outcome (Disease) -> Exposure (eQTL)
  # --------------------------------------------------------------------------
  reverse_pval <- NA
  tryCatch({
    cat("   -> Running reverse MR: disease -> eQTL...\n")
    out_raw <- data.table::fread(out_file, data.table = FALSE)
    if ("NP" %in% colnames(out_raw)) colnames(out_raw)[colnames(out_raw) == "NP"] <- "SNP"

    if (grepl("34741163|GCST90016564", out_file)) {
      if ("variant_id" %in% colnames(out_raw)) colnames(out_raw)[colnames(out_raw) == "variant_id"] <- "SNP"
      if (!"N" %in% colnames(out_raw)) out_raw$N <- 486601
      if ("p_value" %in% colnames(out_raw)) { out_raw$P <- out_raw$p_value }
      if ("beta" %in% colnames(out_raw)) { out_raw$BETA <- out_raw$beta }
      if ("standard_error" %in% colnames(out_raw)) { out_raw$SE <- out_raw$standard_error }
      if ("effect_allele" %in% colnames(out_raw)) { out_raw$A1 <- out_raw$effect_allele }
      if ("other_allele" %in% colnames(out_raw)) { out_raw$A2 <- out_raw$other_allele }
      if ("effect_allele_frequency" %in% colnames(out_raw)) { out_raw$FRQ <- out_raw$effect_allele_frequency }
    }

    rev_thresh <- 5e-8
    rev_exp_sig <- out_raw[out_raw$P < rev_thresh, ]
    if (nrow(rev_exp_sig) == 0) {
      rev_thresh <- 5e-6
      rev_exp_sig <- out_raw[out_raw$P < rev_thresh, ]
      cat("No SNP met P < 5e-8; relaxing the reverse-MR threshold to P < 5e-6.\n")
    }
    if (nrow(rev_exp_sig) == 0) stop("No SNP remained after reverse-MR threshold relaxation.")

    rev_exp_dat <- format_data(rev_exp_sig, type = "exposure", snp_col = "SNP",
                               beta_col = "BETA", se_col = "SE",
                               effect_allele_col = "A1", other_allele_col = "A2",
                               eaf_col = "FRQ", pval_col = "P", samplesize_col = "N")

    rev_clump_df <- data.frame(rsid = rev_exp_dat$SNP, pval = rev_exp_dat$pval.exposure)
    rev_clumped <- ieugwasr::ld_clump(rev_clump_df, clump_kb = 10000, clump_r2 = 0.001,
                                      plink_bin = plink_exe, bfile = bfile_path)
    rev_exp_dat <- rev_exp_dat[rev_exp_dat$SNP %in% rev_clumped$rsid, ]

    exp_raw <- data.table::fread(exposure_files, data.table = FALSE)
    if ("NP" %in% colnames(exp_raw)) colnames(exp_raw)[colnames(exp_raw) == "NP"] <- "SNP"
    exp_raw$AlleleB_all <- as.numeric(exp_raw$AlleleB_all)
    exp_raw$Zscore      <- as.numeric(exp_raw$Zscore)
    exp_raw$NrSamples   <- DICT_N_EXP
    exp_raw$Beta <- exp_raw$Zscore / sqrt(2 * exp_raw$AlleleB_all *
                    (1 - exp_raw$AlleleB_all) * (exp_raw$NrSamples + exp_raw$Zscore^2))
    exp_raw$SE <- abs(exp_raw$Beta / exp_raw$Zscore)

    rev_out_overlap <- exp_raw[exp_raw$SNP %in% rev_exp_dat$SNP, ]
    if (nrow(rev_out_overlap) == 0) stop("No reverse-outcome SNP was found in the exposure file.")

    rev_out_dat <- format_data(rev_out_overlap, type = "outcome", snp_col = "SNP",
                               beta_col = "Beta", se_col = "SE",
                               effect_allele_col = "AssessedAllele",
                               other_allele_col = "OtherAllele",
                               eaf_col = "AlleleB_all", pval_col = "Pvalue",
                               samplesize_col = "NrSamples")

    rev_dat <- harmonise_data(exposure_dat = rev_exp_dat, outcome_dat = rev_out_dat, action = 1)
    rev_dat$F_stat <- (rev_dat$beta.exposure / rev_dat$se.exposure)^2
    rev_dat <- rev_dat[rev_dat$F_stat >= 10, ]
    if (nrow(rev_dat) == 0) stop("No reverse-MR SNP passed harmonization and F-statistic filtering.")

    rev_mr_out <- run_mr_pipeline(rev_dat, nrow(rev_dat))
    if (is.null(rev_mr_out$res)) stop("Reverse MR model fitting failed.")

    rev_dat_steiger <- rev_dat[!is.na(rev_dat$beta.exposure) & !is.na(rev_dat$se.exposure) &
                                !is.na(rev_dat$pval.exposure) &
                                !is.na(rev_dat$beta.outcome) & !is.na(rev_dat$se.outcome) &
                                !is.na(rev_dat$pval.outcome), ]

    rev_steiger_p <- NA; rev_total_r2 <- NA
    rev_steiger_res <- tryCatch({ directionality_test(rev_dat_steiger) }, error = function(e) NULL)
    if (!is.null(rev_steiger_res) && nrow(rev_steiger_res) > 0) {
      rev_steiger_p <- if ("steiger_pval" %in% colnames(rev_steiger_res)) rev_steiger_res$steiger_pval[1]
                       else rev_steiger_res$pval[1]
      rev_total_r2 <- rev_steiger_res$snp_r2.exposure[1]
    }

    rev_main_method <- ifelse(nrow(rev_dat) == 1, "Wald ratio", "Inverse variance weighted")
    rev_main_idx <- which(rev_mr_out$res$method == rev_main_method)
    reverse_pval <- if (length(rev_main_idx) > 0) rev_mr_out$res$pval[rev_main_idx[1]]
                    else rev_mr_out$res$pval[1]

    for (i in 1:nrow(rev_mr_out$res)) {
      rev_row <- data.frame(
        Exposure_Name = out_name, Outcome_Name = exp_name, Direction = "Reverse",
        nsnp = rev_mr_out$res$nsnp[i], Method = rev_mr_out$res$method[i],
        OR = exp(rev_mr_out$res$b[i]),
        `95% CI_Lower` = exp(rev_mr_out$res$b[i] - 1.96 * rev_mr_out$res$se[i]),
        `95% CI_Upper` = exp(rev_mr_out$res$b[i] + 1.96 * rev_mr_out$res$se[i]),
        P_value = rev_mr_out$res$pval[i], FDR_Adjusted_P = NA,
        Steiger_P = rev_steiger_p, Het_P = rev_mr_out$het,
        Pleio_P = rev_mr_out$pleio, PRESSO_Global_P = NA,
        PRESSO_Distortion_P = NA, Total_R2 = rev_total_r2,
        Mean_F = mean(rev_dat$F_stat), Causal_Direction = NA,
        check.names = FALSE
      )
      rv_path <- "Summary_Results/All_Reverse_Results.csv"
      if (!file.exists(rv_path)) write.csv(rev_row, rv_path, row.names = FALSE)
      else write.table(rev_row, rv_path, append = TRUE, sep = ",", col.names = FALSE, row.names = FALSE)
    }
    log_status(exp_name, out_name, "Reverse", "Success", nrow(rev_dat))
  }, error = function(e) { log_status(exp_name, out_name, "Reverse", "Failed", 0, e$message) })

  # --------------------------------------------------------------------------
  # Classify the direction supported by forward and reverse MR.
  # --------------------------------------------------------------------------
  causal_label <- "Null"
  fw_sig <- !is.na(forward_pval) && forward_pval < 0.05
  rv_sig <- !is.na(reverse_pval) && reverse_pval < 0.05
  if (fw_sig && rv_sig) causal_label <- "Bidirectional"
  if (fw_sig && !rv_sig) causal_label <- "Forward only"
  if (!fw_sig && rv_sig) causal_label <- "Reverse only"

  bi_row <- data.frame(Exposure = exp_name, Outcome = out_name,
                       Forward_P = forward_pval, Reverse_P = reverse_pval,
                       Causal_Direction = causal_label)
  bi_path <- "Summary_Results/Table_3_Bidirectional_Results.csv"
  if (!file.exists(bi_path)) write.csv(bi_row, bi_path, row.names = FALSE)
  else write.table(bi_row, bi_path, append = TRUE, sep = ",", col.names = FALSE, row.names = FALSE)
}

# ==============================================================================
# Combine results and render the publication forest plot.
# ==============================================================================
cat("Assembling the final MR summary and forest plot...\n")

if (file.exists("Summary_Results/Full_MR_Methods_Summary.csv")) {
  all_res <- read.csv("Summary_Results/Full_MR_Methods_Summary.csv",
                      check.names = FALSE, stringsAsFactors = FALSE)

  main_p_df <- all_res %>% filter(Method %in% c("Wald ratio", "Inverse variance weighted",
                                                 "Inverse variance weighted (fixed effects)"))
  main_p_df$FDR <- p.adjust(main_p_df$P_value, method = "fdr")
  all_res <- all_res %>% left_join(main_p_df %>% select(Exposure_Name, Outcome_Name, FDR),
                                   by = c("Exposure_Name", "Outcome_Name")) %>%
    mutate(FDR_Adjusted_P = FDR) %>% select(-FDR)

  if (file.exists("Summary_Results/Table_3_Bidirectional_Results.csv")) {
    bi_res <- read.csv("Summary_Results/Table_3_Bidirectional_Results.csv", stringsAsFactors = FALSE)
    bi_res <- bi_res %>% distinct(Exposure, Outcome, .keep_all = TRUE)
    all_res <- all_res %>% left_join(bi_res %>% select(Exposure, Outcome, Causal_Dir = Causal_Direction),
                                     by = c("Exposure_Name" = "Exposure", "Outcome_Name" = "Outcome")) %>%
      mutate(Causal_Direction = Causal_Dir) %>% select(-Causal_Dir)
  }

  plot_data <- all_res %>%
    group_by(Exposure_Name, Outcome_Name) %>%
    mutate(
      is_first = row_number() == 1,
      Method_Short = case_when(
        Method == "Inverse variance weighted" ~ "IVW",
        Method == "MR Egger" ~ "Egger",
        Method == "Weighted median" ~ "W-Med",
        Method == "Simple mode" ~ "S-Mode",
        Method == "Weighted mode" ~ "W-Mode",
        TRUE ~ Method
      ),
      `OR (95% CI)` = sprintf("%.2f (%.2f-%.2f)", OR, `95% CI_Lower`, `95% CI_Upper`),
      `P-value` = ifelse(is.na(P_value), "-", ifelse(P_value < 0.001, "<0.001", sprintf("%.3f", P_value))),
      nsnp_disp      = ifelse(is_first, as.character(nsnp), ""),
      Steiger_P_disp = ifelse(is_first, ifelse(is.na(Steiger_P), "-",
                              ifelse(Steiger_P < 0.001, "<0.001", sprintf("%.3f", Steiger_P))), ""),
      Het_P_disp     = ifelse(is_first, ifelse(is.na(Het_P), "-",
                              ifelse(Het_P < 0.001, "<0.001", sprintf("%.3f", Het_P))), ""),
      Pleio_P_disp   = ifelse(is_first, ifelse(is.na(Pleio_P), "-",
                              ifelse(Pleio_P < 0.001, "<0.001", sprintf("%.3f", Pleio_P))), ""),
      PRESSO_G_disp  = ifelse(is_first, ifelse(is.na(PRESSO_Global_P), "-",
                              ifelse(PRESSO_Global_P < 0.001, "<0.001", sprintf("%.3f", PRESSO_Global_P))), ""),
      PRESSO_D_disp  = ifelse(is_first, ifelse(is.na(PRESSO_Distortion_P), "-",
                              ifelse(PRESSO_Distortion_P < 0.001, "<0.001", sprintf("%.3f", PRESSO_Distortion_P))), ""),
      Mean_F_disp    = ifelse(is_first, ifelse(is.na(Mean_F), "-", sprintf("%.1f", Mean_F)), ""),
      R2_disp        = ifelse(is_first, ifelse(is.na(Total_R2), "-", sprintf("%.4f", Total_R2)), ""),
      Causal_Dir_disp = ifelse(is_first, ifelse(is.na(Causal_Direction), "Unknown", Causal_Direction), "")
    ) %>% ungroup()

  plot_data$` ` <- paste(rep(" ", 25), collapse = " ")

  display_df <- plot_data %>%
    select(Exposure = Exposure_Name, Outcome = Outcome_Name, Method = Method_Short,
           nsnp = nsnp_disp, `OR (95% CI)`, ` `, `P-value`,
           `Het P` = Het_P_disp, `Pleio P` = Pleio_P_disp,
           `PRESSO G` = PRESSO_G_disp, `PRESSO D` = PRESSO_D_disp,
           `Steiger P` = Steiger_P_disp, `Mean F` = Mean_F_disp,
           `R2` = R2_disp, `Causal Dir` = Causal_Dir_disp)

  min_x <- min(all_res$`95% CI_Lower`, na.rm = TRUE)
  max_x <- max(all_res$`95% CI_Upper`, na.rm = TRUE)
  limit_upper <- ifelse(max_x > 10, 10, max_x + 0.5)
  limit_lower <- ifelse(min_x < 0.1, 0.1, min_x * 0.8)

  tm <- forest_theme(
    base_size = 8,
    core = list(bg_params = list(fill = c("white", "#F9F9F9"))),
    ci_pch = 15, ci_col = "black", ci_fill = "black", ci_alpha = 1, ci_lty = 1, ci_lwd = 1.2,
    refline_gp = gpar(lwd = 1, lty = "dashed", col = "red"),
    colhead = list(fg_params = list(fontface = "bold", hjust = 0.5))
  )

  p <- forest(display_df, est = all_res$OR, lower = all_res$`95% CI_Lower`,
              upper = all_res$`95% CI_Upper`, sizes = 0.6,
              ci_column = 6, ref_line = 1, xlim = c(limit_lower, limit_upper), theme = tm)

  pdf_height <- max(3, 1.5 + (nrow(display_df) * 0.35))
  pdf_width  <- 18 + (ncol(display_df) * 0.3)

  pdf("Summary_Results/CNTN5_cis_eQTL_All_Methods_Forest_Enhanced.pdf",
      width = pdf_width, height = pdf_height)
  plot(p)
  dev.off()

  cat("Saved the combined MR forest plot.\n")
}

cat("CNTN5 cis-eQTL bidirectional MR analysis completed.\n")
