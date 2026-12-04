#!/bin/bash
# ============================================================
# 03 - LDSC genetic correlation analysis (Depression vs IBS)
# ============================================================
set -e

cd /path/to/ldsc

DATA_DIR="/path/to/project_data/depression_ibs"
OUTPUT_DIR="${DATA_DIR}/LDSC"
mkdir -p "${OUTPUT_DIR}"

# Prepare Depression summary statistics.
python munge_sumstats.py \
  --sumstats "${DATA_DIR}/Depression_LDSC.txt" \
  --a1 A1 \
  --a2 A2 \
  --p P \
  --frq FRQ \
  --N-col N \
  --out "${OUTPUT_DIR}/Depression" \
  --merge-alleles w_hm3.snplist \
  --chunksize 500000

# Prepare IBS summary statistics.
python munge_sumstats.py \
  --sumstats "${DATA_DIR}/IBS_LDSC.txt" \
  --a1 A1 \
  --a2 A2 \
  --p P \
  --frq FRQ \
  --N-col N \
  --out "${OUTPUT_DIR}/IBS" \
  --merge-alleles w_hm3.snplist \
  --chunksize 500000

# Estimate genetic correlation.
./ldsc.py \
  --rg "${OUTPUT_DIR}/Depression.sumstats.gz","${OUTPUT_DIR}/IBS.sumstats.gz" \
  --ref-ld-chr eur_w_ld_chr/ \
  --w-ld-chr eur_w_ld_chr/ \
  --out "${OUTPUT_DIR}/Depression_IBS"

echo "LDSC genetic correlation analysis completed. Results: ${OUTPUT_DIR}/Depression_IBS"
