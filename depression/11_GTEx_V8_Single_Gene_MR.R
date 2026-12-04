# ==============================================================================
# Two-sample Mendelian randomization for GTEx v8 single-gene eQTLs.
# Target genes: L3MBTL2, ANO10, and FAM120AOS.
# External outcomes: Depression_LDSC, IBS_LDSC, Depression_Rep, and IBS_Rep.
# ==============================================================================

# ------------------------------------------------------------------------------
# Global executable and reference paths; replace for your environment.
# ------------------------------------------------------------------------------
plink_exe    <- "/path/to/plink"
bfile_path   <- "/path/to/1000G_EUR_reference/EU1000QC"

base_path    <- "/path/to/project_data/depression_ibs"
dir_exposure <- file.path(base_path, "gtexv8_single_gene_mr")
dir_outcome  <- base_path

# Processed GTEx v8 eQTL files.
exposure_data_dir <- "/path/to/reference_data"

options(error = NULL, warn = -1)
required_packages <- c("TwoSampleMR", "dplyr", "ieugwasr", "data.table", "tidyr", "ggplot2", "grid", "scales")
for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg, quiet = TRUE)
  library(pkg, character.only = TRUE)
}
if (!requireNamespace("MRPRESSO", quietly = TRUE)) install.packages("github::onesunny79/MRPRESSO", quiet = TRUE)
library(MRPRESSO)

# ==============================================================================
# Fixed sample sizes used by the original MR analysis.
# ==============================================================================
sample_sizes <- list(
  "eQTL"                = 838,
  "Depression_LDSC"     = 494164,
  "IBS_LDSC"            = 486601,
  "Depression_Rep"      = 449414,
  "IBS_Rep"             = 187028
)

# ------------------------------------------------------------------------------
# Normalize heterogeneous columns and format TwoSampleMR input.
# ------------------------------------------------------------------------------
read_and_format_data <- function(file_path, type = "exposure", is_eqtl = FALSE, default_N = NA) {
  tryCatch({
    if (!file.exists(file_path)) return(NULL)
    df <- data.table::fread(file_path, data.table = FALSE)
    
    colnames(df)[1] <- gsub("^#CHROM$", "CHROM", colnames(df)[1], ignore.case = TRUE)
    colnames(df) <- gsub("^NP$", "SNP", colnames(df))
    colnames(df) <- gsub("^variant_id$", "SNP", colnames(df))
    colnames(df) <- gsub("^N$", "samplesize", colnames(df))
    colnames(df) <- gsub("^Weight$", "samplesize", colnames(df))
    
    if ("samplesize" %in% colnames(df)) {
      df$samplesize[is.na(df$samplesize)] <- median(df$samplesize, na.rm = TRUE)
    }
    
    if (is_eqtl) {
      df_form <- format_data(df, type = type, snp_col = "SNP", beta_col = "slope", se_col = "slope_se",
                             effect_allele_col = "effect_allele", other_allele_col = "other_allele",
                             pval_col = "pval_nominal", eaf_col = "maf")
      
    } else if ("FORMAT" %in% colnames(df)) {
      data_col <- colnames(df)[ncol(df)]
      format_str <- unique(df$FORMAT)[1]
      n_fields <- length(strsplit(format_str, ":")[[1]])
      into_cols <- if (n_fields == 4) c("BETA","SE","LP","EAF") else c("BETA","SE","LP","EAF","ID_RAW")
      
      df <- df %>%
        tidyr::separate(!!sym(data_col), into = into_cols, sep = ":", extra = "drop", fill = "right") %>%
        dplyr::mutate(
          BETA = as.numeric(BETA),
          SE   = as.numeric(SE),
          P    = 10^(-as.numeric(LP)),
          EAF  = as.numeric(EAF)
        )
      df_form <- format_data(df, type = type, snp_col = "ID", beta_col = "BETA", se_col = "SE",
                             effect_allele_col = "ALT", other_allele_col = "REF",
                             pval_col = "P", eaf_col = "EAF")
      
    } else if ("pval_SAIGE_NoSPA" %in% colnames(df) || "allele_count" %in% colnames(df)) {
      if ("n_cases" %in% colnames(df) && "n_controls" %in% colnames(df)) {
        df$samplesize <- df$n_cases + df$n_controls
      } else {
        df$samplesize <- default_N
      }
      df_form <- format_data(df, type = type, snp_col = "SNP", beta_col = "beta", se_col = "standard_error",
                             effect_allele_col = "effect_allele", other_allele_col = "other_allele",
                             pval_col = "p_value", eaf_col = "effect_allele_frequency",
                             samplesize_col = "samplesize")
      
    } else if ("FRQ" %in% colnames(df) && "A1" %in% colnames(df)) {
      df_form <- format_data(df, type = type, snp_col = "SNP", beta_col = "BETA", se_col = "SE",
                             effect_allele_col = "A1", other_allele_col = "A2",
                             pval_col = "P", eaf_col = "FRQ")
      
    } else if ("effect_allele_frequency" %in% colnames(df)) {
      if (!"SNP" %in% colnames(df) && "variant_id" %in% colnames(df)) df$SNP <- df$variant_id
      if (!"N" %in% colnames(df) && !"samplesize" %in% colnames(df)) df$N <- default_N
      df_form <- format_data(df, type = type, snp_col = "SNP", beta_col = "beta", se_col = "standard_error",
                             effect_allele_col = "effect_allele", other_allele_col = "other_allele",
                             pval_col = "p_value", eaf_col = "effect_allele_frequency")
      
    } else if ("FORMAT" %in% colnames(df) && any(grepl("UKB", colnames(df)))) {
      ukb_col <- colnames(df)[grepl("UKB", colnames(df))][1]
      df <- df %>% tidyr::separate(!!sym(ukb_col), into = c("BETA", "SE", "LP", "EAF", "SNP_RAW"), sep = ":") %>%
        mutate(BETA = as.numeric(BETA), SE = as.numeric(SE), P = 10^(-as.numeric(LP)), EAF = as.numeric(EAF), SNP = SNP_RAW)
      df_form <- format_data(df, type = type, snp_col = "SNP", beta_col = "BETA", se_col = "SE",
                             effect_allele_col = "ALT", other_allele_col = "REF",
                             pval_col = "P", eaf_col = "EAF")
      
    } else {
      snp_c  <- if ("SNP" %in% colnames(df)) "SNP" else colnames(df)[1]
      beta_c <- colnames(df)[grepl("beta|BETA|slope", colnames(df), ignore.case = TRUE)][1]
      se_c   <- colnames(df)[grepl("se|standard_error|slope_se", colnames(df), ignore.case = TRUE)][1]
      ea_c   <- colnames(df)[grepl("A1|effect_allele|ALT", colnames(df), ignore.case = TRUE)][1]
      oa_c   <- colnames(df)[grepl("A2|other_allele|REF", colnames(df), ignore.case = TRUE)][1]
      p_c    <- colnames(df)[grepl("^p$|^pval|^p_value|^p\\.value", colnames(df), ignore.case = TRUE)][1]
      eaf_c  <- colnames(df)[grepl("eaf|frq|maf|frequency", colnames(df), ignore.case = TRUE)][1]
      
      df_form <- format_data(df, type = type, snp_col = snp_c, beta_col = beta_c, se_col = se_c,
                             effect_allele_col = ea_c, other_allele_col = oa_c,
                             pval_col = p_c, eaf_col = eaf_c)
    }
    
    if (!"samplesize" %in% colnames(df_form) || all(is.na(df_form$samplesize)))
      df_form$samplesize <- default_N
    return(df_form)
  }, error = function(e) { return(NULL) })
}

# ------------------------------------------------------------------------------
# Run clumping, harmonization, MR, sensitivity, and Steiger analyses.
# ------------------------------------------------------------------------------
execute_mr_core <- function(exp_file, out_file, exp_name, out_name, direction,
                            p_threshold, default_exp_N, default_out_N,
                            is_exp_eqtl, is_out_eqtl,
                            dir_process, log_status_file) {
  pair_id <- paste0(exp_name, "_vs_", out_name)
  exp_data <- read_and_format_data(exp_file, "exposure", is_exp_eqtl, default_exp_N)
  out_data <- read_and_format_data(out_file, "outcome", is_out_eqtl, default_out_N)
  
  if (is.null(exp_data) || is.null(out_data) || nrow(exp_data) == 0) {
    cat(sprintf("%s,%s,%s,%s,Failed,0,Data load error\n",
                Sys.time(), exp_name, out_name, direction),
        file = log_status_file, append = TRUE)
    return(NULL)
  }
  
  exp_filtered <- exp_data %>% filter(pval.exposure < p_threshold)
  if (nrow(exp_filtered) == 0) {
    cat(sprintf("%s,%s,%s,%s,Failed,0,No SNPs passed P threshold\n",
                Sys.time(), exp_name, out_name, direction),
        file = log_status_file, append = TRUE)
    return(NULL)
  }
  
  clump_res <- tryCatch({
    ieugwasr::ld_clump(
      dplyr::tibble(rsid = exp_filtered$SNP, pval = exp_filtered$pval.exposure),
      clump_kb = 10000, clump_r2 = 0.001, clump_p = p_threshold,
      pop = "EUR", plink_bin = plink_exe, bfile = bfile_path)
  }, error = function(e) NULL)
  
  if (is.null(clump_res) || nrow(clump_res) == 0) {
    cat(sprintf("%s,%s,%s,%s,Failed,0,Clump yielded 0 SNPs\n",
                Sys.time(), exp_name, out_name, direction),
        file = log_status_file, append = TRUE)
    return(NULL)
  }
  exp_data <- exp_filtered %>% filter(SNP %in% clump_res$rsid)
  
  dat_raw <- harmonise_data(exposure_dat = exp_data, outcome_dat = out_data, action = 1)
  if (nrow(dat_raw) == 0) {
    cat(sprintf("%s,%s,%s,%s,Failed,0,No SNPs after harmonise\n",
                Sys.time(), exp_name, out_name, direction),
        file = log_status_file, append = TRUE)
    return(NULL)
  }
  write.csv(dat_raw, file.path(dir_process,
                               paste0(pair_id, "_", direction, "_01_Harmonized_Raw.csv")), row.names = FALSE)
  
  dat_qc <- dat_raw %>%
    mutate(R2_exp = 2 * eaf.exposure * (1 - eaf.exposure) * (beta.exposure^2),
           F_stat = (beta.exposure / se.exposure)^2) %>%
    filter(F_stat >= 10)
  
  if (nrow(dat_qc) == 0) {
    cat(sprintf("%s,%s,%s,%s,Failed,0,All SNPs weak instruments F < 10\n",
                Sys.time(), exp_name, out_name, direction),
        file = log_status_file, append = TRUE)
    return(NULL)
  }
  
  # Impute missing sample sizes from the fixed study-level values.
  if (!"samplesize.exposure" %in% colnames(dat_qc) && "samplesize.x" %in% colnames(dat_qc))
    dat_qc$samplesize.exposure <- dat_qc$samplesize.x
  if (!"samplesize.outcome" %in% colnames(dat_qc) && "samplesize.y" %in% colnames(dat_qc))
    dat_qc$samplesize.outcome <- dat_qc$samplesize.y
  
  if ("samplesize.exposure" %in% colnames(dat_qc)) {
    dat_qc$samplesize.exposure[is.na(dat_qc$samplesize.exposure)] <- default_exp_N
  } else {
    dat_qc$samplesize.exposure <- default_exp_N
  }
  
  if ("samplesize.outcome" %in% colnames(dat_qc)) {
    dat_qc$samplesize.outcome[is.na(dat_qc$samplesize.outcome)] <- default_out_N
  } else {
    dat_qc$samplesize.outcome <- default_out_N
  }
  
  dat_qc$steiger_pval <- NA
  dat_qc$correct_causal_direction <- TRUE
  
  st_dat <- dat_qc[!is.na(dat_qc$beta.exposure) & !is.na(dat_qc$se.exposure) &
                     !is.na(dat_qc$pval.exposure) &
                     !is.na(dat_qc$beta.outcome) & !is.na(dat_qc$se.outcome) &
                     !is.na(dat_qc$pval.outcome), ]
  
  if (nrow(st_dat) > 0 && "eaf.outcome" %in% colnames(st_dat) &&
      "eaf.exposure" %in% colnames(st_dat)) {
    st_test <- tryCatch(TwoSampleMR::directionality_test(st_dat), error = function(e) NULL)
    
    if (!is.null(st_test) && nrow(st_test) > 0) {
      p_col <- if ("steiger_pval" %in% colnames(st_test)) "steiger_pval" else "pval"
      dat_qc$steiger_pval <- st_test[[p_col]][1]
      dat_qc$correct_causal_direction <- st_test$correct_causal_direction[1]
      
      if (is.na(dat_qc$correct_causal_direction[1]) || !dat_qc$correct_causal_direction[1]) {
        cat(sprintf("%s,%s,%s,%s,Warning,%d,Steiger indicates reverse causal direction\n",
                    Sys.time(), exp_name, out_name, direction, nrow(dat_qc)),
            file = log_status_file, append = TRUE)
      }
    }
  } else if (nrow(st_dat) > 0) {
    cat(sprintf("%s,%s,%s,%s,Warning,%d,Steiger skipped: Missing EAF data\n",
                Sys.time(), exp_name, out_name, direction, nrow(dat_qc)),
        file = log_status_file, append = TRUE)
  }
  
  write.csv(dat_qc, file.path(dir_process,
                              paste0(pair_id, "_", direction, "_02_Harmonized_QC_Passed.csv")), row.names = FALSE)
  
  nsnp <- nrow(dat_qc)
  total_R2 <- sum(dat_qc$R2_exp, na.rm = TRUE)
  mean_F <- mean(dat_qc$F_stat, na.rm = TRUE)
  steiger_p_val <- dat_qc$steiger_pval[1]
  het_p <- NA; pleio_p <- NA; presso_g_p <- NA; presso_d_p <- NA
  
  run_full_mr <- function(data_input, count) {
    inner_list <- list()
    if (count == 1) {
      inner_list$mr <- mr(data_input, method_list = "mr_wald_ratio")
    } else if (count == 2) {
      inner_list$mr <- mr(data_input, method_list = "mr_ivw_fe")
    } else {
      inner_list$mr <- mr(data_input, method_list = c("mr_ivw", "mr_egger_regression",
                                                      "mr_weighted_median", "mr_simple_mode", "mr_weighted_mode"))
      h_test <- mr_heterogeneity(data_input)
      if (nrow(h_test) > 0) het_p <<- h_test$Q_pval[h_test$method == "Inverse variance weighted"]
      p_test <- mr_pleiotropy_test(data_input)
      if (nrow(p_test) > 0) pleio_p <<- p_test$pval
    }
    return(inner_list)
  }
  
  core_out <- run_full_mr(dat_qc, nsnp)
  
  if (nsnp >= 4 && !is.na(het_p) && het_p < 0.05) {
    set.seed(1234)
    presso_res <- tryCatch({
      mr_presso(BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
                SdOutcome = "se.outcome", SdExposure = "se.exposure",
                OUTLIERtest = TRUE, DISTORTIONtest = TRUE,
                data = dat_qc, NbDistribution = 1000, SignifThreshold = 0.05)
    }, error = function(e) NULL)
    
    if (!is.null(presso_res)) {
      presso_g_p <- presso_res[["MR-PRESSO results"]][["Global Test"]]$Pvalue
      out_idx <- presso_res[["Main MR results"]][["Distortion Test"]][["Outliers Indices"]]
      if (!is.null(out_idx) && length(out_idx) > 0 && !is.na(out_idx[1])) {
        presso_d_p <- presso_res[["MR-PRESSO results"]][["Distortion Test"]]$Pvalue
        dat_qc <- dat_qc[-out_idx, ]
        write.csv(dat_qc, file.path(dir_process,
                                    paste0(pair_id, "_", direction, "_02_Harmonized_PostPRESSO.csv")), row.names = FALSE)
        nsnp <- nrow(dat_qc)
        core_out <- run_full_mr(dat_qc, nsnp)
      }
    }
  }
  
  res_or <- generate_odds_ratios(core_out$mr)
  template_df <- data.frame(
    Exposure_Name = exp_name, Outcome_Name = out_name, Direction = direction,
    nsnp = nsnp,
    Method = res_or$method, OR = res_or$or,
    `95% CI_Lower` = res_or$or_lci95, `95% CI_Upper` = res_or$or_uci95,
    P_value = res_or$pval, FDR_Adjusted_P = NA,
    Steiger_P = steiger_p_val, Het_P = het_p, Pleio_P = pleio_p,
    PRESSO_Global_P = presso_g_p, PRESSO_Distortion_P = presso_d_p,
    Total_R2 = total_R2, Mean_F = mean_F,
    Causal_Direction = "Null", stringsAsFactors = FALSE
  )
  
  tryCatch({
    ggsave(file.path(dir_process, paste0(pair_id, "_", direction, "_Plot_Scatter.pdf")),
           mr_scatter_plot(core_out$mr, dat_qc)[[1]], width = 6, height = 6)
    if (nsnp >= 2)
      ggsave(file.path(dir_process, paste0(pair_id, "_", direction, "_Plot_Funnel.pdf")),
             mr_funnel_plot(mr_singlesnp(dat_qc))[[1]], width = 6, height = 6)
    if (nsnp >= 3)
      ggsave(file.path(dir_process, paste0(pair_id, "_", direction, "_Plot_LeaveOneOut.pdf")),
             mr_leaveoneout_plot(mr_leaveoneout(dat_qc))[[1]],
             width = 6, height = max(4, nsnp * 0.25))
    
    singlesnp_res <- mr_singlesnp(dat_qc)
    p_forest <- mr_forest_plot(singlesnp_res)[[1]]
    ci_max <- max(singlesnp_res$or + 1.96 * singlesnp_res$se, na.rm = TRUE)
    if (ci_max > 50) p_forest <- p_forest + scale_y_continuous(trans = "log10")
    ggsave(file.path(dir_process, paste0(pair_id, "_", direction, "_Plot_Single_Forest.pdf")),
           p_forest, width = 6, height = max(4, nsnp * 0.25))
  }, error = function(e) NULL)
  
  cat(sprintf("%s,%s,%s,%s,Success,%d,Execution finished\n",
              Sys.time(), exp_name, out_name, direction, nsnp),
      file = log_status_file, append = TRUE)
  return(template_df)
}

# ------------------------------------------------------------------------------
# Run forward and reverse MR for each target gene.
# ------------------------------------------------------------------------------
target_genes <- c("L3MBTL2", "ANO10", "FAM120AOS")
ext_genes    <- "_PanTissue_eQTL_Ready_b37_with_rsid.csv"

disease_files <- c("Depression_LDSC", "IBS_LDSC", "Depression_Rep", "IBS_Rep")
ext_disease   <- list(
  "Depression_LDSC" = list(ext = ".txt",    dir = dir_outcome),
  "IBS_LDSC"        = list(ext = ".tsv.gz", dir = dir_outcome),
  "Depression_Rep"  = list(ext = ".vcf.gz", dir = dir_outcome),
  "IBS_Rep"         = list(ext = ".vcf.gz", dir = dir_outcome)
)

ibs_actual     <- file.path(dir_outcome, "34741163-GCST90016564-EFO_0000555-Build37.f.tsv.gz")
dep_rep_actual <- file.path(dir_outcome, "ebi-a-GCST90018833.clean.vcf.gz")
ibs_rep_actual <- file.path(dir_outcome, "finn-b-K11_IBS.clean.vcf.gz")

for (gene in target_genes) {
  cat(sprintf("\n\n==================================================\n"))
  cat(sprintf(">>> Starting gene: %s\n", gene))
  cat(sprintf("==================================================\n"))
  
  # Create gene-specific summary, processing, and log directories.
  gene_out_dir <- file.path(dir_exposure, gene)
  dir_summary  <- file.path(gene_out_dir, "Summary_Results")
  dir_process  <- file.path(gene_out_dir, "Process_Files")
  dir_logs     <- file.path(gene_out_dir, "Logs")
  invisible(lapply(c(dir_summary, dir_process, dir_logs), dir.create, recursive = TRUE, showWarnings = FALSE))
  
  log_status_file <- file.path(dir_logs, "Run_Status_Log.csv")
  if (!file.exists(log_status_file)) cat("Time,Exposure,Outcome,Direction,Status,NSNP,Message\n", file = log_status_file)
  
  master_summary_list <- list()
  
  # ---------- 1. forward:gene (Exposure) -> outcome (Outcome) ----------
  exp_file <- file.path(exposure_data_dir, paste0(gene, ext_genes))
  if (!file.exists(exp_file)) {
    cat(sprintf("SKIP: eQTL file not found: %s\n", exp_file))
    next
  }
  
  for (dis in disease_files) {
    dis_info <- ext_disease[[dis]]
    if (dis == "IBS_LDSC") {
      out_file <- ibs_actual
    } else if (dis == "Depression_Rep") {
      out_file <- dep_rep_actual
    } else if (dis == "IBS_Rep") {
      out_file <- ibs_rep_actual
    } else {
      out_file <- file.path(dis_info$dir, paste0(dis, dis_info$ext))
    }
    if (!file.exists(out_file)) { cat(sprintf("SKIP: outcome missing: %s\n", out_file)); next }
    
    res_chunk <- tryCatch({
      chunk <- execute_mr_core(
        exp_file = exp_file, out_file = out_file,
        exp_name = gene, out_name = dis, direction = "Forward",
        p_threshold = 5e-8,
        default_exp_N = sample_sizes[["eQTL"]],
        default_out_N = ifelse(dis %in% names(sample_sizes), sample_sizes[[dis]], NA),
        is_exp_eqtl = TRUE, is_out_eqtl = FALSE,
        dir_process = dir_process, log_status_file = log_status_file
      )
      if (is.null(chunk)) {
        cat(sprintf("  -> Forward 5e-8 failed, relaxing to 5e-6 for %s -> %s\n", gene, dis))
        chunk <- execute_mr_core(
          exp_file = exp_file, out_file = out_file,
          exp_name = gene, out_name = dis, direction = "Forward",
          p_threshold = 5e-6,
          default_exp_N = sample_sizes[["eQTL"]],
          default_out_N = ifelse(dis %in% names(sample_sizes), sample_sizes[[dis]], NA),
          is_exp_eqtl = TRUE, is_out_eqtl = FALSE,
          dir_process = dir_process, log_status_file = log_status_file
        )
      }
      if (is.null(chunk)) {
        cat(sprintf("  -> Forward 5e-6 failed, relaxing to 1e-3 for %s -> %s\n", gene, dis))
        chunk <- execute_mr_core(
          exp_file = exp_file, out_file = out_file,
          exp_name = gene, out_name = dis, direction = "Forward",
          p_threshold = 1e-3,
          default_exp_N = sample_sizes[["eQTL"]],
          default_out_N = ifelse(dis %in% names(sample_sizes), sample_sizes[[dis]], NA),
          is_exp_eqtl = TRUE, is_out_eqtl = FALSE,
          dir_process = dir_process, log_status_file = log_status_file
        )
      }
      chunk
    }, error = function(e) NULL)
    if (!is.null(res_chunk))
      master_summary_list[[length(master_summary_list) + 1]] <- res_chunk
  }
  
  # ---------- 2. reverse:outcome (Exposure) -> gene (Outcome) ----------
  for (dis in disease_files) {
    if (dis == "IBS_LDSC") {
      exp_file_r <- ibs_actual
    } else if (dis == "Depression_Rep") {
      exp_file_r <- dep_rep_actual
    } else if (dis == "IBS_Rep") {
      exp_file_r <- ibs_rep_actual
    } else {
      exp_file_r <- file.path(ext_disease[[dis]]$dir, paste0(dis, ext_disease[[dis]]$ext))
    }
    out_file_r <- exp_file # GTEx eQTL file as the reverse-MR outcome.
    if (!file.exists(exp_file_r) || !file.exists(out_file_r)) next
    
    res_chunk <- tryCatch({
      chunk <- execute_mr_core(
        exp_file = exp_file_r, out_file = out_file_r,
        exp_name = dis, out_name = gene, direction = "Reverse",
        p_threshold = 5e-8,
        default_exp_N = ifelse(dis %in% names(sample_sizes), sample_sizes[[dis]], NA),
        default_out_N = sample_sizes[["eQTL"]],
        is_exp_eqtl = FALSE, is_out_eqtl = TRUE,
        dir_process = dir_process, log_status_file = log_status_file
      )
      if (is.null(chunk)) {
        chunk <- execute_mr_core(
          exp_file = exp_file_r, out_file = out_file_r,
          exp_name = dis, out_name = gene, direction = "Reverse",
          p_threshold = 5e-6,
          default_exp_N = ifelse(dis %in% names(sample_sizes), sample_sizes[[dis]], NA),
          default_out_N = sample_sizes[["eQTL"]],
          is_exp_eqtl = FALSE, is_out_eqtl = TRUE,
          dir_process = dir_process, log_status_file = log_status_file
        )
      }
      chunk
    }, error = function(e) NULL)
    if (!is.null(res_chunk))
      master_summary_list[[length(master_summary_list) + 1]] <- res_chunk
  }
  
  # ---------- 3. summary ----------
  if (length(master_summary_list) == 0) {
    cat(sprintf("No valid MR result was generated for %s; skipping summary and plotting.\n", gene))
    next
  }
  
  final_summary <- do.call(rbind, master_summary_list)
  final_summary$FDR_Adjusted_P <- p.adjust(final_summary$P_value, method = "fdr")
  
  for (i in 1:nrow(final_summary)) {
    exp_i <- final_summary$Exposure_Name[i]; out_i <- final_summary$Outcome_Name[i]
    dir_i <- final_summary$Direction[i]; p_i <- final_summary$P_value[i]
    opposite_sig <- any(final_summary$Exposure_Name == out_i &
                          final_summary$Outcome_Name == exp_i &
                          final_summary$Direction != dir_i &
                          final_summary$P_value < 0.05)
    if (p_i < 0.05) {
      final_summary$Causal_Direction[i] <- ifelse(opposite_sig, "Bidirectional",
                                                  ifelse(dir_i == "Forward", "Forward only", "Reverse only"))
    } else {
      final_summary$Causal_Direction[i] <- "Null"
    }
  }
  
  write.csv(final_summary, file.path(dir_summary, "Full_MR_Methods_Summary.csv"), row.names = FALSE)
  cat(sprintf("Saved full MR summary for %s.\n", gene))
  
  # Build the method-level forest plot.
  plot_df <- as.data.frame(final_summary)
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
      # Abbreviate MR method names for display.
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
  
  # Define x positions for the right-hand table columns.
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
    # Render the result columns aligned with each forest row.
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
    # header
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
    # Restrict the x-axis to the OR panel; table columns use fixed positions.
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
  
  ggsave(file.path(dir_summary, paste0(gene, "_All_Methods_Forest_Enhanced.pdf")),
         plot = p_forest_master,
         width = 18, height = max(6, nrow(plot_df) * 0.35 + 2), limitsize = FALSE)
  
  cat(sprintf("Saved full MR summary for %s.\n", gene))
}

