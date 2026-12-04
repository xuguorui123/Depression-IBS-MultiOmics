#!/bin/bash
# ============================================================
# Convert MTAG summary statistics to LDSC .sumstats.gz format.
# ============================================================
set -e

# Absolute paths are required because this script changes directory.
LDSC_DIR="/path/to/ldsc"
DATA_DIR="/path/to/project_data/depression_ibs"
cd "$LDSC_DIR"

mkdir -p "$DATA_DIR/LDSC_SEG"

python munge_sumstats.py \
    --sumstats "$DATA_DIR/MTAG/Depression_IBS_MTAG_res_trait_1.txt.gz" \
    --out "$DATA_DIR/LDSC_SEG/Depression_MTAG_formatted" \
    --merge-alleles "$LDSC_DIR/eur_w_ld_chr/w_hm3.snplist" \
    --snp SNP \
    --a1 A1 \
    --a2 A2 \
    --p mtag_pval \
    --signed-sumstats mtag_beta,0 \
    --N-col N

echo "LDSC-SEG format conversion completed."
