#!/bin/bash
# Step 2.1: Select conditionally independent SNPs with GCTA-COJO.
GCTA_DIR="/path/to/gcta"
BASE_DIR="/path/to/project_data/ibs"
COJO_IN="${BASE_DIR}/MTAG/IBS.cojo"
OUT="${BASE_DIR}/COJO/IBS"

mkdir -p "${BASE_DIR}/COJO"
cd "${GCTA_DIR}" || exit 1

echo "[$(date '+%H:%M:%S')] Starting GCTA-COJO ..."
DYLD_LIBRARY_PATH=./lib ./bin/gcta64 \
  --bfile EU1000QC \
  --cojo-file "${COJO_IN}" \
  --cojo-slct \
  --cojo-p 5e-8 \
  --out "${OUT}"
echo "[$(date '+%H:%M:%S')] GCTA-COJO finished (exit=$?)"
