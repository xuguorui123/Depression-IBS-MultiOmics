# Configure absolute local paths; update these values before running the workflow.
WORK_DIR  <- "/path/to/project_data/depression_ibs/cis_single_gene_mr"
OUTPUT_DIR <- "/path/to/project_data/depression_ibs/cis_single_gene_mr"
base_path <- WORK_DIR
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

plink_exe  <- "/path/to/plink"
bfile_path <- "/path/to/1000G_EUR_reference/EU1000QC"

DICT_N_EXP <- 31684

library(TwoSampleMR)
library(ieugwasr)
library(MRPRESSO)
library(dplyr)
library(tidyr)
library(grid)
library(data.table)
library(ggplot2)

CLEAN_BEFORE_RUN <- TRUE

setwd(WORK_DIR)
if (CLEAN_BEFORE_RUN) {
  unlink("Summary_Results", recursive = TRUE)
  unlink("Process_Files", recursive = TRUE)
  unlink("Logs/Run_Status_Log.csv")
  cat("Previous run outputs cleared.\n")
}

# Create output and log directories.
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

# Configure cis-eQTL and disease summary-statistic inputs.
cis_dir   <- "/path/to/project_data/reference/ciseqtl"

gene_list <- c("DCC", "FAM120A", "EP300", "NCAM1", "ZC3H7B",
               "FAM120AOS", "PHF2", "PMFBP1", "RANGAP1")

outcome_files <- list(
  "IBS_LDSC"        = "/path/to/project_data/depression_ibs/34741163-GCST90016564-EFO_0000555-Build37.f.tsv.gz",
  "Depression_LDSC" = "/path/to/project_data/depression_ibs/Depression_LDSC.txt",
  "Depression_Rep"  = "/path/to/project_data/depression_ibs/ebi-a-GCST90018833.clean.vcf.gz",
  "IBS_Rep"         = "/path/to/project_data/depression_ibs/finn-b-K11_IBS.clean.vcf.gz"
)

DICT_N_OUT <- list(
  "IBS_LDSC"        = 486601,
  "Depression_LDSC" = 494164,
  "Depression_Rep"  = 449414,
  "IBS_Rep"         = 187028
)

# Select the MR estimator according to the number of available instruments.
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

# Read and harmonize disease summary statistics from supported formats.
load_disease_raw <- function(out_file, default_N = NA) {
  out_raw <- data.table::fread(out_file, data.table = FALSE)
  
  is_vcf <- grepl("\\.vcf\\.gz$", out_file, ignore.case = TRUE) ||
    "FORMAT" %in% colnames(out_raw)
  
  if (is_vcf) {
    data_col   <- colnames(out_raw)[ncol(out_raw)]
    format_str <- unique(out_raw$FORMAT)[1]
    n_fields   <- length(strsplit(format_str, ":")[[1]])
    into_cols  <- if (n_fields == 4) c("BETA","SE","LP","EAF") else c("BETA","SE","LP","EAF","ID_RAW")
    
    out_raw <- suppressWarnings(
      out_raw %>%
        tidyr::separate(!!sym(data_col), into = into_cols, sep = ":", extra = "drop", fill = "right") %>%
        dplyr::mutate(
          BETA = as.numeric(BETA),
          SE   = as.numeric(SE),
          P    = 10^(-as.numeric(LP)),
          EAF  = as.numeric(EAF)
        )
    )
    
    if (!"SNP" %in% colnames(out_raw)) out_raw$SNP <- out_raw$ID
    out_raw$A1  <- out_raw$ALT
    out_raw$A2  <- out_raw$REF
    out_raw$FRQ <- out_raw$EAF
    out_raw$N   <- default_N
    
  } else {
    if ("NP" %in% colnames(out_raw)) colnames(out_raw)[colnames(out_raw) == "NP"] <- "SNP"
    
    if (grepl("34741163|GCST90016564", out_file)) {
      if ("variant_id" %in% colnames(out_raw)) colnames(out_raw)[colnames(out_raw) == "variant_id"] <- "SNP"
      if ("p_value" %in% colnames(out_raw)) out_raw$P <- out_raw$p_value
      if ("beta" %in% colnames(out_raw)) out_raw$BETA <- out_raw$beta
      if ("standard_error" %in% colnames(out_raw)) out_raw$SE <- out_raw$standard_error
      if ("effect_allele" %in% colnames(out_raw)) out_raw$A1 <- out_raw$effect_allele
      if ("other_allele" %in% colnames(out_raw)) out_raw$A2 <- out_raw$other_allele
      if ("effect_allele_frequency" %in% colnames(out_raw)) out_raw$FRQ <- out_raw$effect_allele_frequency
    }
    
    if (!"N" %in% colnames(out_raw)) out_raw$N <- default_N
  }
  
  return(out_raw)
}

# Run forward and reverse MR for each gene and disease dataset.
for (gene in gene_list) {
  
  exposure_file <- file.path(cis_dir, paste0(gene, "_cis_eQTLs_with_AF.csv"))
  
  if (!file.exists(exposure_file) || file.info(exposure_file)$size == 0) {
    cat(sprintf("[SKIP] cis-eQTL file is missing or empty for %s.\n", gene))
    log_status(gene, "ALL", "N/A", "Skipped", 0, "cis-eQTL file is missing or empty")
    next
  }
  
  exp_check <- tryCatch({
    data.table::fread(exposure_file, data.table = FALSE, nrows = 1)
  }, error = function(e) NULL)
  
  if (is.null(exp_check) || nrow(exp_check) == 0) {
    cat(sprintf("[SKIP] cis-eQTL file has no valid data rows for %s.\n", gene))
    log_status(gene, "ALL", "N/A", "Skipped", 0, "cis-eQTL file has no valid data rows")
    next
  }
  
  cat(sprintf("\n##################################################\n"))
  cat(sprintf("[START] gene: %s\n", gene))
  cat(sprintf("##################################################\n"))
  
  gene_summary_dir <- file.path("Summary_Results", gene)
  gene_process_dir <- file.path("Process_Files", gene)
  dir.create(gene_summary_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(gene_process_dir, recursive = TRUE, showWarnings = FALSE)
  
  for (out_name in names(outcome_files)) {
    out_file <- outcome_files[[out_name]]
    if (!file.exists(out_file)) {
    cat(sprintf("[SKIP] Outcome file is missing: %s\n", out_file))
      log_status(gene, out_name, "N/A", "Skipped", 0, "outcome file is missing")
      next
    }
    
    exp_name <- gene
    default_out_N <- ifelse(out_name %in% names(DICT_N_OUT), DICT_N_OUT[[out_name]], NA)
    
    cat(sprintf("Processing %s -> %s.\n", exp_name, out_name))
    
    process_dir <- file.path(gene_process_dir, out_name)
    dir.create(process_dir, showWarnings = FALSE)
    
    forward_pval <- NA
    tryCatch({
      cat("   -> Running forward MR...\n")
      exp_raw <- data.table::fread(exposure_file, data.table = FALSE)
      if ("NP" %in% colnames(exp_raw)) colnames(exp_raw)[colnames(exp_raw) == "NP"] <- "SNP"
      if ("variant_id" %in% colnames(exp_raw)) colnames(exp_raw)[colnames(exp_raw) == "variant_id"] <- "SNP"
      
      exp_raw <- exp_raw[grepl("^rs", exp_raw$SNP), ]
      if (nrow(exp_raw) == 0) stop("No valid rsIDs were found in the exposure data.")
      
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
      
      out_raw <- load_disease_raw(out_file, default_N = default_out_N)
      
      out_overlap <- out_raw[out_raw$SNP %in% exp_dat$SNP, ]
      if (nrow(out_overlap) == 0) stop("No overlapping SNPs were found in the outcome data.")
      
      out_dat <- format_data(out_overlap, type = "outcome", snp_col = "SNP",
                             beta_col = "BETA", se_col = "SE",
                             effect_allele_col = "A1", other_allele_col = "A2",
                             eaf_col = "FRQ", pval_col = "P", samplesize_col = "N")
      
      dat <- harmonise_data(exposure_dat = exp_dat, outcome_dat = out_dat, action = 1)
      dat$F_stat <- (dat$beta.exposure / dat$se.exposure)^2
      dat <- dat[dat$F_stat >= 10, ]
      nsnp <- nrow(dat)
      if (nsnp == 0) stop("No SNPs remain after weak-instrument filtering.")
      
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
      
      dat_steiger <- dat[!is.na(dat$beta.exposure) & !is.na(dat$se.exposure) &
                           !is.na(dat$pval.exposure) &
                           !is.na(dat$beta.outcome) & !is.na(dat$se.outcome) &
                           !is.na(dat$pval.outcome), ]
      
      steiger_p <- NA; total_r2 <- NA
      steiger_res <- tryCatch({ directionality_test(dat_steiger) }, error = function(e) {
        log_status(exp_name, out_name, "Forward", "Warning", nrow(dat), "Steiger directionality test failed")
        return(NULL)
      })
      if (!is.null(steiger_res) && nrow(steiger_res) > 0) {
        steiger_p <- if ("steiger_pval" %in% colnames(steiger_res)) steiger_res$steiger_pval[1]
        else steiger_res$pval[1]
        total_r2 <- steiger_res$snp_r2.exposure[1]
      }
      
      if (nrow(dat) >= 3) {
        pdf(file.path(process_dir, "1_Scatter_Plot.pdf")); print(mr_scatter_plot(res, dat)); dev.off()
        pdf(file.path(process_dir, "2_Forest_Plot.pdf")); print(mr_forest_plot(mr_singlesnp(dat))); dev.off()
        pdf(file.path(process_dir, "3_Funnel_Plot.pdf")); print(mr_funnel_plot(mr_singlesnp(dat))); dev.off()
        pdf(file.path(process_dir, "4_LeaveOneOut_Plot.pdf")); print(mr_leaveoneout_plot(mr_leaveoneout(dat))); dev.off()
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
        fw_path <- file.path(gene_summary_dir, "Full_MR_Methods_Summary.csv")
        if (!file.exists(fw_path)) write.csv(row_res, fw_path, row.names = FALSE)
        else write.table(row_res, fw_path, append = TRUE, sep = ",", col.names = FALSE, row.names = FALSE)
      }
      log_status(exp_name, out_name, "Forward", "Success", nrow(dat))
    }, error = function(e) { log_status(exp_name, out_name, "Forward", "Failed", 0, e$message) })
    
    reverse_pval <- NA
    tryCatch({
      cat("   -> Running reverse MR...\n")
      out_raw <- load_disease_raw(out_file, default_N = default_out_N)
      
      rev_thresh <- 5e-8
      rev_exp_sig <- out_raw[!is.na(out_raw$P) & out_raw$P < rev_thresh, ]
      if (nrow(rev_exp_sig) == 0) {
        rev_thresh <- 5e-6
        rev_exp_sig <- out_raw[!is.na(out_raw$P) & out_raw$P < rev_thresh, ]
        cat("      No SNPs passed P < 5e-8; relaxing the threshold to P < 5e-6.\n")
      }
      if (nrow(rev_exp_sig) == 0) stop("No SNPs passed the reverse-MR significance thresholds.")
      
      rev_exp_dat <- format_data(rev_exp_sig, type = "exposure", snp_col = "SNP",
                                 beta_col = "BETA", se_col = "SE",
                                 effect_allele_col = "A1", other_allele_col = "A2",
                                 eaf_col = "FRQ", pval_col = "P", samplesize_col = "N")
      
      rev_clump_df <- data.frame(rsid = rev_exp_dat$SNP, pval = rev_exp_dat$pval.exposure)
      rev_clumped <- ieugwasr::ld_clump(rev_clump_df, clump_kb = 10000, clump_r2 = 0.001,
                                        plink_bin = plink_exe, bfile = bfile_path)
      rev_exp_dat <- rev_exp_dat[rev_exp_dat$SNP %in% rev_clumped$rsid, ]
      
      exp_raw <- data.table::fread(exposure_file, data.table = FALSE)
      if ("NP" %in% colnames(exp_raw)) colnames(exp_raw)[colnames(exp_raw) == "NP"] <- "SNP"
      exp_raw$AlleleB_all <- as.numeric(exp_raw$AlleleB_all)
      exp_raw$Zscore      <- as.numeric(exp_raw$Zscore)
      exp_raw$NrSamples   <- DICT_N_EXP
      exp_raw$Beta <- exp_raw$Zscore / sqrt(2 * exp_raw$AlleleB_all *
                                              (1 - exp_raw$AlleleB_all) * (exp_raw$NrSamples + exp_raw$Zscore^2))
      exp_raw$SE <- abs(exp_raw$Beta / exp_raw$Zscore)
      
      rev_out_overlap <- exp_raw[exp_raw$SNP %in% rev_exp_dat$SNP, ]
      if (nrow(rev_out_overlap) == 0) stop("No significant SNPs overlap the cis-eQTL outcome data.")
      
      rev_out_dat <- format_data(rev_out_overlap, type = "outcome", snp_col = "SNP",
                                 beta_col = "Beta", se_col = "SE",
                                 effect_allele_col = "AssessedAllele",
                                 other_allele_col = "OtherAllele",
                                 eaf_col = "AlleleB_all", pval_col = "Pvalue",
                                 samplesize_col = "NrSamples")
      
      rev_dat <- harmonise_data(exposure_dat = rev_exp_dat, outcome_dat = rev_out_dat, action = 1)
      rev_dat$F_stat <- (rev_dat$beta.exposure / rev_dat$se.exposure)^2
      rev_dat <- rev_dat[rev_dat$F_stat >= 10, ]
      if (nrow(rev_dat) == 0) stop("No SNPs remain after reverse-MR weak-instrument filtering.")
      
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
        rv_path <- file.path(gene_summary_dir, "All_Reverse_Results.csv")
        if (!file.exists(rv_path)) write.csv(rev_row, rv_path, row.names = FALSE)
        else write.table(rev_row, rv_path, append = TRUE, sep = ",", col.names = FALSE, row.names = FALSE)
      }
      log_status(exp_name, out_name, "Reverse", "Success", nrow(rev_dat))
    }, error = function(e) { log_status(exp_name, out_name, "Reverse", "Failed", 0, e$message) })
    
    causal_label <- "Null"
    fw_sig <- !is.na(forward_pval) && forward_pval < 0.05
    rv_sig <- !is.na(reverse_pval) && reverse_pval < 0.05
    if (fw_sig && rv_sig) causal_label <- "Bidirectional"
    if (fw_sig && !rv_sig) causal_label <- "Forward only"
    if (!fw_sig && rv_sig) causal_label <- "Reverse only"
    
    bi_row <- data.frame(Exposure = exp_name, Outcome = out_name,
                         Forward_P = forward_pval, Reverse_P = reverse_pval,
                         Causal_Direction = causal_label)
    bi_path <- file.path(gene_summary_dir, "Table_3_Bidirectional_Results.csv")
    if (!file.exists(bi_path)) write.csv(bi_row, bi_path, row.names = FALSE)
    else write.table(bi_row, bi_path, append = TRUE, sep = ",", col.names = FALSE, row.names = FALSE)
  }
  
  cat(sprintf("Summarizing results for %s.\n", gene))
  
  fw_path_gene <- file.path(gene_summary_dir, "Full_MR_Methods_Summary.csv")
  rv_path_gene <- file.path(gene_summary_dir, "All_Reverse_Results.csv")
  bi_path_gene <- file.path(gene_summary_dir, "Table_3_Bidirectional_Results.csv")
  
  if (file.exists(fw_path_gene)) {
    parts <- list()
    if (file.exists(fw_path_gene)) parts[[length(parts) + 1]] <- read.csv(fw_path_gene, check.names = FALSE, stringsAsFactors = FALSE)
    if (file.exists(rv_path_gene)) parts[[length(parts) + 1]] <- read.csv(rv_path_gene, check.names = FALSE, stringsAsFactors = FALSE)
    all_res <- do.call(rbind, parts)
    
    all_res$FDR_Adjusted_P <- p.adjust(all_res$P_value, method = "fdr")
    
    if (file.exists(bi_path_gene)) {
      bi <- read.csv(bi_path_gene, stringsAsFactors = FALSE)
      bi <- bi[!duplicated(bi[, c("Exposure", "Outcome")]), ]
      all_res$Causal_Direction <- NA
      for (i in seq_len(nrow(all_res))) {
        if (all_res$Direction[i] == "Forward") {
          idx <- which(bi$Exposure == all_res$Exposure_Name[i] & bi$Outcome == all_res$Outcome_Name[i])
        } else {
          idx <- which(bi$Outcome == all_res$Outcome_Name[i] & bi$Exposure == all_res$Exposure_Name[i])
        }
        if (length(idx) > 0) all_res$Causal_Direction[i] <- bi$Causal_Direction[idx[1]]
      }
    }
    
    plot_df <- as.data.frame(all_res)
    ci_l_col <- colnames(plot_df)[grep("95.*Lower", colnames(plot_df))][1]
    ci_u_col <- colnames(plot_df)[grep("95.*Upper", colnames(plot_df))][1]
    
    plot_df <- plot_df %>%
      mutate(
        CI_Lower = .data[[ci_l_col]],
        CI_Upper = .data[[ci_u_col]],
        OR_CI = sprintf("%.2f (%.2f, %.2f)", OR, CI_Lower, CI_Upper),
        P_val_fmt = ifelse(P_value < 0.001, "<0.001", sprintf("%.3e", P_value)),
        FDR_fmt = ifelse(FDR_Adjusted_P < 0.001, "<0.001", sprintf("%.3e", FDR_Adjusted_P)),
        Steiger_dsp = ifelse(is.na(Steiger_P), "NA", sprintf("%.3e", Steiger_P)),
        Het_dsp = ifelse(is.na(Het_P), "NA", sprintf("%.3f", Het_P)),
        Pleio_dsp = ifelse(is.na(Pleio_P), "NA", sprintf("%.3f", Pleio_P)),
        Method = gsub("Inverse variance weighted", "IVW", Method),
        Method = gsub("MR Egger", "Egger", Method),
        Method = gsub("Weighted median", "W-Med", Method),
        Method = gsub("Simple mode", "S-Mode", Method),
        Method = gsub("Weighted mode", "W-Mode", Method),
        Method = gsub("Wald ratio", "Wald", Method)
      )
    
    plot_df$comb_id  <- paste(plot_df$Exposure_Name, plot_df$Outcome_Name, plot_df$Direction, sep = "_")
    plot_df$is_first <- !duplicated(plot_df$comb_id)
    
    plot_df$Exposure_dsp <- ifelse(plot_df$is_first, plot_df$Exposure_Name, "")
    plot_df$Outcome_dsp  <- ifelse(plot_df$is_first, plot_df$Outcome_Name, "")
    plot_df$Dir_dsp      <- ifelse(plot_df$is_first, plot_df$Direction, "")
    plot_df$nsnp_dsp     <- ifelse(plot_df$is_first, as.character(plot_df$nsnp), "")
    plot_df$Causal_dsp   <- ifelse(plot_df$is_first, plot_df$Causal_Direction, "")
    
    plot_df$y_index <- nrow(plot_df):1
    
    x_pos <- c(
      Exposure = 3.2, Outcome = 4.5, Dir = 5.8, Method = 6.5,
      nsnp = 7.3, OR_CI = 8.0, P_val = 9.5, FDR = 10.3,
      Steiger = 11.2, Het = 12.0, Pleio = 12.8, Conclusion = 13.8
    )
    
    p_forest_master <- ggplot(plot_df) +
      geom_rect(aes(xmin = 0.5, xmax = 2.5, ymin = y_index - 0.5, ymax = y_index + 0.5,
                    fill = factor(y_index %% 2)), alpha = 0.2, show.legend = FALSE) +
      geom_vline(xintercept = 1, linetype = "dashed", color = "grey40", linewidth = 0.5) +
      geom_errorbarh(aes(xmin = CI_Lower, xmax = CI_Upper, y = y_index),
                     height = 0.2, color = "#1e3d59", linewidth = 0.6) +
      geom_point(aes(x = OR, y = y_index), size = 2.5, color = "#ff6e40", shape = 15) +
      geom_text(aes(x = x_pos["Exposure"], y = y_index, label = Exposure_dsp), hjust = 0, size = 3) +
      geom_text(aes(x = x_pos["Outcome"], y = y_index, label = Outcome_dsp), hjust = 0, size = 3) +
      geom_text(aes(x = x_pos["Dir"], y = y_index, label = Dir_dsp), hjust = 0, size = 3) +
      geom_text(aes(x = x_pos["Method"], y = y_index, label = Method), hjust = 0, size = 3) +
      geom_text(aes(x = x_pos["nsnp"], y = y_index, label = nsnp_dsp), hjust = 0, size = 3) +
      geom_text(aes(x = x_pos["OR_CI"], y = y_index, label = OR_CI), hjust = 0, size = 3) +
      geom_text(aes(x = x_pos["P_val"], y = y_index, label = P_val_fmt), hjust = 0, size = 3) +
      geom_text(aes(x = x_pos["FDR"], y = y_index, label = FDR_fmt), hjust = 0, size = 3) +
      geom_text(aes(x = x_pos["Steiger"], y = y_index, label = Steiger_dsp), hjust = 0, size = 3) +
      geom_text(aes(x = x_pos["Het"], y = y_index, label = Het_dsp), hjust = 0, size = 3) +
      geom_text(aes(x = x_pos["Pleio"], y = y_index, label = Pleio_dsp), hjust = 0, size = 3) +
      geom_text(aes(x = x_pos["Conclusion"], y = y_index, label = Causal_dsp), hjust = 0, size = 3) +
      annotate("text", x = x_pos["Exposure"], y = nrow(plot_df) + 1.5, label = "Exposure", fontface = "bold", hjust = 0, size = 3.5) +
      annotate("text", x = x_pos["Outcome"], y = nrow(plot_df) + 1.5, label = "Outcome", fontface = "bold", hjust = 0, size = 3.5) +
      annotate("text", x = x_pos["Dir"], y = nrow(plot_df) + 1.5, label = "Dir", fontface = "bold", hjust = 0, size = 3.5) +
      annotate("text", x = x_pos["Method"], y = nrow(plot_df) + 1.5, label = "Method", fontface = "bold", hjust = 0, size = 3.5) +
      annotate("text", x = x_pos["nsnp"], y = nrow(plot_df) + 1.5, label = "nsnp", fontface = "bold", hjust = 0, size = 3.5) +
      annotate("text", x = x_pos["OR_CI"], y = nrow(plot_df) + 1.5, label = "OR (95% CI)", fontface = "bold", hjust = 0, size = 3.5) +
      annotate("text", x = x_pos["P_val"], y = nrow(plot_df) + 1.5, label = "P value", fontface = "bold", hjust = 0, size = 3.5) +
      annotate("text", x = x_pos["FDR"], y = nrow(plot_df) + 1.5, label = "FDR P", fontface = "bold", hjust = 0, size = 3.5) +
      annotate("text", x = x_pos["Steiger"], y = nrow(plot_df) + 1.5, label = "Steiger P", fontface = "bold", hjust = 0, size = 3.5) +
      annotate("text", x = x_pos["Het"], y = nrow(plot_df) + 1.5, label = "Het P", fontface = "bold", hjust = 0, size = 3.5) +
      annotate("text", x = x_pos["Pleio"], y = nrow(plot_df) + 1.5, label = "Pleio P", fontface = "bold", hjust = 0, size = 3.5) +
      annotate("text", x = x_pos["Conclusion"], y = nrow(plot_df) + 1.5, label = "Conclusion", fontface = "bold", hjust = 0, size = 3.5) +
      scale_x_continuous(limits = c(0.5, 14.8), breaks = c(1, 1.5, 2)) +
      scale_fill_manual(values = c("0" = "white", "1" = "grey80")) +
      theme_minimal() +
      theme(
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
        plot.margin = margin(10, 10, 10, 10, "pt")
      ) +
      labs(x = "Odds Ratio (OR) & 95% CI",
           title = paste0(gene, " Enhanced Causal Effect Estimates & Multidimensional Quality Control"))
    
    out_pdf_gene <- file.path(gene_summary_dir, paste0(gene, "_All_Methods_Forest_Enhanced.pdf"))
    ggsave(out_pdf_gene, plot = p_forest_master,
           width = 18, height = max(6, nrow(plot_df) * 0.35 + 2), limitsize = FALSE)
    cat(sprintf("Saved the forest plot for %s: %s\n", gene, out_pdf_gene))
  }
  
  cat(sprintf("Completed MR analyses for %s.\n", gene))
}

# Combine results across genes and create the overall summary plot.
cat("\n==================================================\n")
cat("Generating the cross-gene summary.\n")
cat("==================================================\n")

combined_dir <- file.path(base_path, "Combined_All_Genes_Summary")
dir.create(combined_dir, recursive = TRUE, showWarnings = FALSE)

gene_dirs <- list.dirs(file.path(base_path, "Summary_Results"), recursive = FALSE)
gene_dirs <- gene_dirs[basename(gene_dirs) %in% gene_list]

combined_list <- list()
for (gd in gene_dirs) {
  gene <- basename(gd)
  fw_f <- file.path(gd, "Full_MR_Methods_Summary.csv")
  rv_f <- file.path(gd, "All_Reverse_Results.csv")
  bi_f <- file.path(gd, "Table_3_Bidirectional_Results.csv")
  
  parts <- list()
  if (file.exists(fw_f)) parts[[length(parts) + 1]] <- read.csv(fw_f, check.names = FALSE, stringsAsFactors = FALSE)
  if (file.exists(rv_f)) parts[[length(parts) + 1]] <- read.csv(rv_f, check.names = FALSE, stringsAsFactors = FALSE)
  if (length(parts) == 0) next
  
  gdf <- do.call(rbind, parts)
  gdf$Gene <- gene
  
  if (file.exists(bi_f)) {
    bi <- read.csv(bi_f, stringsAsFactors = FALSE)
    bi <- bi[!duplicated(bi[, c("Exposure", "Outcome")]), ]
    gdf$Causal_Direction <- NA
    for (i in seq_len(nrow(gdf))) {
      if (gdf$Direction[i] == "Forward") {
        idx <- which(bi$Exposure == gdf$Exposure_Name[i] & bi$Outcome == gdf$Outcome_Name[i])
      } else {
        idx <- which(bi$Outcome == gdf$Outcome_Name[i] & bi$Exposure == gdf$Exposure_Name[i])
      }
      if (length(idx) > 0) gdf$Causal_Direction[i] <- bi$Causal_Direction[idx[1]]
    }
  }
  
  combined_list[[length(combined_list) + 1]] <- gdf
}

if (length(combined_list) > 0) {
  combined_df <- do.call(rbind, combined_list)
  combined_df$FDR_Adjusted_P        <- p.adjust(combined_df$P_value, method = "fdr")
  combined_df$Global_FDR_Adjusted_P <- p.adjust(combined_df$P_value, method = "fdr")
  combined_df <- combined_df[order(combined_df$Gene, combined_df$Direction,
                                   combined_df$Outcome_Name, combined_df$Method), ]
  combined_df <- combined_df[, c("Gene", setdiff(names(combined_df), "Gene"))]
  
  total_csv <- file.path(combined_dir, "Total_All_Genes_Full_MR_Methods_Summary.csv")
  write.csv(combined_df, total_csv, row.names = FALSE)
  cat("Saved the combined results table:", total_csv, "\n")
  
  plot_df <- as.data.frame(combined_df)
  ci_l_col <- colnames(plot_df)[grep("95.*Lower", colnames(plot_df))][1]
  ci_u_col <- colnames(plot_df)[grep("95.*Upper", colnames(plot_df))][1]
  
  plot_df <- plot_df %>%
    mutate(
      CI_Lower = .data[[ci_l_col]],
      CI_Upper = .data[[ci_u_col]],
      OR_CI = sprintf("%.2f (%.2f, %.2f)", OR, CI_Lower, CI_Upper),
      P_val_fmt = ifelse(P_value < 0.001, "<0.001", sprintf("%.3e", P_value)),
      FDR_fmt = ifelse(is.na(FDR_Adjusted_P), "NA",
                       ifelse(FDR_Adjusted_P < 0.001, "<0.001", sprintf("%.3e", FDR_Adjusted_P))),
      Steiger_dsp = ifelse(is.na(Steiger_P), "NA", sprintf("%.3e", Steiger_P)),
      Het_dsp = ifelse(is.na(Het_P), "NA", sprintf("%.3f", Het_P)),
      Pleio_dsp = ifelse(is.na(Pleio_P), "NA", sprintf("%.3f", Pleio_P)),
      Method = gsub("Inverse variance weighted", "IVW", Method),
      Method = gsub("MR Egger", "Egger", Method),
      Method = gsub("Weighted median", "W-Med", Method),
      Method = gsub("Simple mode", "S-Mode", Method),
      Method = gsub("Weighted mode", "W-Mode", Method),
      Method = gsub("Wald ratio", "Wald", Method)
    )
  
  plot_df$comb_id  <- paste(plot_df$Gene, plot_df$Exposure_Name, plot_df$Outcome_Name, plot_df$Direction, sep = "_")
  plot_df$is_first <- !duplicated(plot_df$comb_id)
  
  plot_df$Gene_dsp     <- ifelse(plot_df$is_first, plot_df$Gene, "")
  plot_df$Exposure_dsp <- ifelse(plot_df$is_first, plot_df$Exposure_Name, "")
  plot_df$Outcome_dsp  <- ifelse(plot_df$is_first, plot_df$Outcome_Name, "")
  plot_df$Dir_dsp      <- ifelse(plot_df$is_first, plot_df$Direction, "")
  plot_df$nsnp_dsp     <- ifelse(plot_df$is_first, as.character(plot_df$nsnp), "")
  plot_df$Causal_dsp   <- ifelse(plot_df$is_first, plot_df$Causal_Direction, "")
  
  plot_df$y_index <- nrow(plot_df):1
  
  x_pos <- c(
    Gene = 2.8, Exposure = 3.8, Outcome = 5.0, Dir = 6.2, Method = 6.9,
    nsnp = 7.7, OR_CI = 8.4, P_val = 9.9, FDR = 10.7,
    Steiger = 12.4, Het = 13.2, Pleio = 14.0, Conclusion = 15.0
  )
  
  p_total <- ggplot(plot_df) +
    geom_rect(aes(xmin = 0.5, xmax = 2.5, ymin = y_index - 0.5, ymax = y_index + 0.5,
                  fill = factor(y_index %% 2)), alpha = 0.2, show.legend = FALSE) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "grey40", linewidth = 0.5) +
    geom_errorbarh(aes(xmin = CI_Lower, xmax = CI_Upper, y = y_index),
                   height = 0.2, color = "#1e3d59", linewidth = 0.6) +
    geom_point(aes(x = OR, y = y_index), size = 2.5, color = "#ff6e40", shape = 15) +
    geom_text(aes(x = x_pos["Gene"], y = y_index, label = Gene_dsp), hjust = 0, size = 3) +
    geom_text(aes(x = x_pos["Exposure"], y = y_index, label = Exposure_dsp), hjust = 0, size = 3) +
    geom_text(aes(x = x_pos["Outcome"], y = y_index, label = Outcome_dsp), hjust = 0, size = 3) +
    geom_text(aes(x = x_pos["Dir"], y = y_index, label = Dir_dsp), hjust = 0, size = 3) +
    geom_text(aes(x = x_pos["Method"], y = y_index, label = Method), hjust = 0, size = 3) +
    geom_text(aes(x = x_pos["nsnp"], y = y_index, label = nsnp_dsp), hjust = 0, size = 3) +
    geom_text(aes(x = x_pos["OR_CI"], y = y_index, label = OR_CI), hjust = 0, size = 3) +
    geom_text(aes(x = x_pos["P_val"], y = y_index, label = P_val_fmt), hjust = 0, size = 3) +
    geom_text(aes(x = x_pos["FDR"], y = y_index, label = FDR_fmt), hjust = 0, size = 3) +
    geom_text(aes(x = x_pos["Steiger"], y = y_index, label = Steiger_dsp), hjust = 0, size = 3) +
    geom_text(aes(x = x_pos["Het"], y = y_index, label = Het_dsp), hjust = 0, size = 3) +
    geom_text(aes(x = x_pos["Pleio"], y = y_index, label = Pleio_dsp), hjust = 0, size = 3) +
    geom_text(aes(x = x_pos["Conclusion"], y = y_index, label = Causal_dsp), hjust = 0, size = 3) +
    annotate("text", x = x_pos["Gene"], y = nrow(plot_df) + 1.5, label = "Gene", fontface = "bold", hjust = 0, size = 3.5) +
    annotate("text", x = x_pos["Exposure"], y = nrow(plot_df) + 1.5, label = "Exposure", fontface = "bold", hjust = 0, size = 3.5) +
    annotate("text", x = x_pos["Outcome"], y = nrow(plot_df) + 1.5, label = "Outcome", fontface = "bold", hjust = 0, size = 3.5) +
    annotate("text", x = x_pos["Dir"], y = nrow(plot_df) + 1.5, label = "Dir", fontface = "bold", hjust = 0, size = 3.5) +
    annotate("text", x = x_pos["Method"], y = nrow(plot_df) + 1.5, label = "Method", fontface = "bold", hjust = 0, size = 3.5) +
    annotate("text", x = x_pos["nsnp"], y = nrow(plot_df) + 1.5, label = "nsnp", fontface = "bold", hjust = 0, size = 3.5) +
    annotate("text", x = x_pos["OR_CI"], y = nrow(plot_df) + 1.5, label = "OR (95% CI)", fontface = "bold", hjust = 0, size = 3.5) +
    annotate("text", x = x_pos["P_val"], y = nrow(plot_df) + 1.5, label = "P value", fontface = "bold", hjust = 0, size = 3.5) +
    annotate("text", x = x_pos["FDR"], y = nrow(plot_df) + 1.5, label = "FDR P", fontface = "bold", hjust = 0, size = 3.5) +
    annotate("text", x = x_pos["Steiger"], y = nrow(plot_df) + 1.5, label = "Steiger P", fontface = "bold", hjust = 0, size = 3.5) +
    annotate("text", x = x_pos["Het"], y = nrow(plot_df) + 1.5, label = "Het P", fontface = "bold", hjust = 0, size = 3.5) +
    annotate("text", x = x_pos["Pleio"], y = nrow(plot_df) + 1.5, label = "Pleio P", fontface = "bold", hjust = 0, size = 3.5) +
    annotate("text", x = x_pos["Conclusion"], y = nrow(plot_df) + 1.5, label = "Conclusion", fontface = "bold", hjust = 0, size = 3.5) +
    scale_x_continuous(limits = c(0.5, 15.8), breaks = c(1, 1.5, 2)) +
    scale_fill_manual(values = c("0" = "white", "1" = "grey80")) +
    theme_minimal() +
    theme(
      axis.title.y = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      plot.margin = margin(10, 10, 10, 10, "pt")
    ) +
    labs(x = "Odds Ratio (OR) & 95% CI",
         title = "All Genes Enhanced Causal Effect Estimates & Multidimensional Quality Control")
  
  total_pdf <- file.path(combined_dir, "All_Genes_All_Methods_Forest_Enhanced.pdf")
  ggsave(total_pdf, plot = p_total,
         width = 20, height = max(8, nrow(plot_df) * 0.28 + 3), limitsize = FALSE)
  cat("Saved the combined forest plot:", total_pdf, "\n")
} else {
  cat("No gene results were available for the combined summary.\n")
}

cat("\n==================================================\n")
cat("All cis-eQTL single-gene bidirectional MR analyses are complete.\n")
cat("==================================================\n")
