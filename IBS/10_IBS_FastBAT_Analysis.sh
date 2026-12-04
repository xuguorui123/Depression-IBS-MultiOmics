#!/bin/bash
# ============================================================
# Step 10: GCTA-FastBAT gene-set analysis for IBS comorbidity (MTAG trait_2).
# Output directory: /path/to/project_data/ibs/FastBAT
# ============================================================
set -e

BASE_DIR="/path/to/project_data/ibs"
mkdir -p "${BASE_DIR}/FastBAT"

cd /path/to/gcta/bin

echo "[$(date '+%H:%M:%S')] Starting GCTA-FastBAT ..."
./gcta64 \
  --bfile EU1000QC \
  --maf 0.01 \
  --fastBAT "${BASE_DIR}/IBS_FastBAT.ma" \
  --fastBAT-gene-list glist-hg19.txt \
  --out "${BASE_DIR}/FastBAT/IBS" \
  --thread-num 8

echo ""
echo "[$(date '+%H:%M:%S')] FastBAT analysis complete. Results: ${BASE_DIR}/FastBAT/"
