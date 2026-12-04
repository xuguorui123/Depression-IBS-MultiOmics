#!/bin/bash
# ============================================================
# Step 08: MAGMA gene-level analysis for IBS comorbidity (MTAG trait_2).
# Output directory: /path/to/project_data/ibs/MAGMA
# ============================================================
set -e

MAGMA_DIR="/path/to/magma"
MTAG_FILE="/path/to/project_data/ibs/Depression_IBS_MTAG_res_trait_2.txt"
OUT_DIR="/path/to/project_data/ibs/MAGMA"
PREFIX="IBS"

mkdir -p "$OUT_DIR"
cd "$MAGMA_DIR"

echo "[$(date '+%H:%M:%S')] Starting MAGMA annotation ..."
./magma --annotate \
    --snp-loc "$MTAG_FILE" \
    --gene-loc NCBI37.3/NCBI37.3.gene.loc \
    --out "${OUT_DIR}/${PREFIX}_annot"

echo "[$(date '+%H:%M:%S')] Starting MAGMA gene analysis ..."
./magma --bfile g1000_eur/g1000_eur \
    --pval "$MTAG_FILE" use=SNP,mtag_pval ncol=N \
    --gene-annot "${OUT_DIR}/${PREFIX}_annot.genes.annot" \
    --out "${OUT_DIR}/${PREFIX}_results"

echo ""
echo "[$(date '+%H:%M:%S')] MAGMA analysis complete. Results: ${OUT_DIR}/"
