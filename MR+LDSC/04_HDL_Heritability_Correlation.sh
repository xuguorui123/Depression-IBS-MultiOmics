#!/bin/bash
# ============================================================
# 04 - HDL heritability and genetic correlation (Depression and IBS)
# ============================================================
set -e

DATA_DIR="/path/to/project_data/depression_ibs"
HDL_DIR="/path/to/external_resources/HDL-master"
LD_PATH="${HDL_DIR}/HDL-REF/UKB_imputed_SVD_eigen99_extraction"

mkdir -p "${DATA_DIR}/HDL"

# 1. Convert GWAS data to HDL RDS format.
echo "===== Preprocessing Depression data ====="
Rscript "${HDL_DIR}/HDL.data.wrangling.R" \
  gwas.file="${DATA_DIR}/Depression_LDSC.txt" \
  LD.path="${LD_PATH}" \
  output.file="${DATA_DIR}/HDL/Depression_HDL_processed" \
  log.file="${DATA_DIR}/HDL/Depression_HDL_log" \
  SNP="SNP" A1="A1" A2="A2" N="N" b="BETA" se="SE"

echo "===== Preprocessing IBS data ====="
Rscript "${HDL_DIR}/HDL.data.wrangling.R" \
  gwas.file="${DATA_DIR}/IBS_LDSC.txt" \
  LD.path="${LD_PATH}" \
  output.file="${DATA_DIR}/HDL/IBS_HDL_processed" \
  log.file="${DATA_DIR}/HDL/IBS_HDL_log" \
  SNP="SNP" A1="A1" A2="A2" N="N" b="BETA" se="SE"

# 2. Estimate single-trait heritability.
echo "===== Depression heritability ====="
Rscript "${HDL_DIR}/HDL.run.R" \
  gwas1.df="${DATA_DIR}/HDL/Depression_HDL_processed.hdl.rds" \
  LD.path="${LD_PATH}" \
  output.file="${DATA_DIR}/HDL/Depression_h2.Rout"

echo "===== IBS heritability ====="
Rscript "${HDL_DIR}/HDL.run.R" \
  gwas1.df="${DATA_DIR}/HDL/IBS_HDL_processed.hdl.rds" \
  LD.path="${LD_PATH}" \
  output.file="${DATA_DIR}/HDL/IBS_h2.Rout"

# 3. Estimate genetic correlation.
echo "===== Depression vs IBS genetic correlation ====="
Rscript "${HDL_DIR}/HDL.run.R" \
  gwas1.df="${DATA_DIR}/HDL/Depression_HDL_processed.hdl.rds" \
  gwas2.df="${DATA_DIR}/HDL/IBS_HDL_processed.hdl.rds" \
  LD.path="${LD_PATH}" \
  output.file="${DATA_DIR}/HDL/Depression_vs_IBS_HDL_Results.Rout"

echo ""
echo "HDL analysis completed; results: ${DATA_DIR}/HDL/"
