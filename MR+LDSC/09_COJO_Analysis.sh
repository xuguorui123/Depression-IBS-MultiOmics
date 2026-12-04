#!/bin/bash
# ============================================================
# 09 - GCTA-COJO conditional analysis (MTAG-enhanced Depression)
# ============================================================
set -e

DATA_DIR="/path/to/project_data/depression_ibs"
mkdir -p "${DATA_DIR}/COJO"

cd /path/to/gcta

DYLD_LIBRARY_PATH=./lib ./bin/gcta64 \
  --bfile EU1000QC \
  --cojo-file "${DATA_DIR}/Depression.cojo" \
  --cojo-slct \
  --cojo-p 5e-8 \
  --out "${DATA_DIR}/COJO/Depression"

echo ""
echo "COJO analysis completed. Results: ${DATA_DIR}/COJO/"
