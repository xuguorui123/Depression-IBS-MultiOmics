#!/bin/bash
# Step 2.2: Run the gene-level GCTA-FastBAT association test.
GCTA_DIR="/path/to/gcta"
BASE_DIR="/path/to/project_data/ibs"
FASTBAT_IN="${BASE_DIR}/MTAG/IBS_FastBAT.ma"
OUT="${BASE_DIR}/FastBAT/IBS"

mkdir -p "${BASE_DIR}/FastBAT"
# glist-hg19.txt is located in the bin/ directory.
cd "${GCTA_DIR}/bin" || exit 1

echo "[$(date '+%H:%M:%S')] Starting GCTA-FastBAT ..."
./gcta64 \
  --bfile ../EU1000QC \
  --maf 0.01 \
  --fastBAT "${FASTBAT_IN}" \
  --fastBAT-gene-list glist-hg19.txt \
  --out "${OUT}" \
  --thread-num 8
echo "[$(date '+%H:%M:%S')] GCTA-FastBAT finished (exit=$?)"
