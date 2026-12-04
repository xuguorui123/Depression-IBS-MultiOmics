#!/bin/bash
# ============================================================
# 06 - MTAG multi-trait analysis (Depression primary, IBS secondary)
# Output directory: /path/to/project_data/depression_ibs/MTAG/
# ============================================================
set -e

DATA_DIR="/path/to/project_data/depression_ibs"
MTAG_DIR="${DATA_DIR}/MTAG"
mkdir -p "$MTAG_DIR"

cd /path/to/external_resources/mtag-master

python mtag.py \
  --sumstats "${DATA_DIR}/Depression_LDSC_MTAG.txt,${DATA_DIR}/IBS_LDSC_MTAG.txt" \
  --out "${MTAG_DIR}/Depression_IBS_MTAG_res" \
  --stream_stdout \
  --snp_name snpid \
  --a1_name a1 \
  --a2_name a2 \
  --z_name z \
  --p_name pval \
  --n_name n \
  --fdr

echo ""
echo "MTAG analysis completed. Results: ${MTAG_DIR}/"
echo "Primary output files:"
echo "  - ${MTAG_DIR}/Depression_IBS_MTAG_res_trait_1.txt  (MTAG-enhanced Depression)"
echo "  - ${MTAG_DIR}/Depression_IBS_MTAG_res_trait_2.txt  (MTAG-enhanced IBS)"
