#!/bin/bash
# ============================================================
# Step 09: GCTA-COJO conditional analysis for IBS comorbidity (MTAG trait_2).
# Output directory: /path/to/project_data/ibs/COJO
# ============================================================
set -e

BASE_DIR="/path/to/project_data/ibs"
mkdir -p "${BASE_DIR}/COJO"

cd /path/to/gcta

echo "[$(date '+%H:%M:%S')] Starting GCTA-COJO selection ..."
DYLD_LIBRARY_PATH=./lib ./bin/gcta64 \
  --bfile EU1000QC \
  --cojo-file "${BASE_DIR}/IBS.cojo" \
  --cojo-slct \
  --cojo-p 5e-8 \
  --out "${BASE_DIR}/COJO/IBS"

echo ""
echo "[$(date '+%H:%M:%S')] COJO analysis complete. Results: ${BASE_DIR}/COJO/"
