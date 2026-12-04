#!/bin/bash
# Step 2.3: Reuse the MAGMA results precomputed by FUMA.
BASE_DIR="/path/to/project_data/ibs"
SRC="${BASE_DIR}/FUMA_job776416/magma.genes.out"
DST="${BASE_DIR}/MAGMA/IBS_magma_genes.out"
MANIFEST="${BASE_DIR}/logs/04_magma_manifest.txt"

mkdir -p "${BASE_DIR}/MAGMA" "${BASE_DIR}/logs"

echo "[$(date '+%H:%M:%S')] Extracting MAGMA results ..."
if [ ! -s "${SRC}" ]; then echo "[ERROR] Source file is missing or empty: ${SRC}"; exit 1; fi
cp -p "${SRC}" "${DST}"

{
  echo "MAGMA manifest"
  echo "Generated at: $(date '+%Y-%m-%d %H:%M:%S')"
  echo "Source file: ${SRC}"
  echo "Copy: ${DST}"
  echo "Source size: $(stat -f%z "${SRC}") bytes"
  echo "Copy size: $(stat -f%z "${DST}") bytes"
  echo "row count    : $(wc -l < "${DST}")"
  echo "Gene count: $(( $(wc -l < "${DST}") - 1 ))"
  echo "Bonferroni threshold: 0.05/18770 = 2.6638252530633994e-06"
  echo "Header: $(head -1 "${DST}")"
} > "${MANIFEST}"

cat "${MANIFEST}"
echo "[$(date '+%H:%M:%S')] MAGMA extraction complete"
