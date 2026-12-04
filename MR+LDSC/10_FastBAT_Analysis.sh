#!/bin/bash
# ============================================================
# 10 - GCTA FastBAT gene-set analysis (MTAG-enhanced Depression)
# ============================================================
set -e

DATA_DIR="/path/to/project_data/depression_ibs"
mkdir -p "${DATA_DIR}/FastBAT"

cd /path/to/gcta/bin

./gcta64 \
  --bfile EU1000QC \
  --maf 0.01 \
  --fastBAT "${DATA_DIR}/Depression_FastBAT.ma" \
  --fastBAT-gene-list glist-hg19.txt \
  --out "${DATA_DIR}/FastBAT/Depression" \
  --thread-num 8

echo ""
echo "FastBAT analysis completed. Results: ${DATA_DIR}/FastBAT/"
