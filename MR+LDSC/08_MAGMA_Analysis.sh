#!/bin/bash
# ============================================================
# 08 - MAGMA gene-level analysis (MTAG-enhanced Depression)
# ============================================================
set -e

MAGMA_DIR="/path/to/magma"
DATA_DIR="/path/to/project_data/depression_ibs"
MTAG_FILE="${DATA_DIR}/MTAG/Depression_IBS_MTAG_res_trait_1.txt"
OUT_DIR="${DATA_DIR}/MAGMA"

mkdir -p "$OUT_DIR"

cd "$MAGMA_DIR"

# 1. Annotate SNPs to genes.
./magma --annotate \
    --snp-loc "$MTAG_FILE" \
    --gene-loc NCBI37.3/NCBI37.3.gene.loc \
    --out "${OUT_DIR}/Depression_annot"

# 2. Run gene-level association analysis.
./magma --bfile g1000_eur/g1000_eur \
    --pval "$MTAG_FILE" use=SNP,mtag_pval ncol=N \
    --gene-annot "${OUT_DIR}/Depression_annot.genes.annot" \
    --out "${OUT_DIR}/Depression_results"

echo ""
echo "MAGMA analysis completed. Results: ${OUT_DIR}/"
