#!/bin/bash
# ============================================================
# Run LDSC-SEG enrichment for multi-tissue gene expression categories.
# ============================================================
set -e

# Absolute paths are required because this script changes directory.
LDSC_DIR="/path/to/ldsc"
DATA_DIR="/path/to/project_data/depression_ibs"
cd "$LDSC_DIR"

mkdir -p "$DATA_DIR/LDSC_SEG/Multi_tissue_gene_expr_1000Gv3_ldscores"

python ldsc.py \
    --h2-cts "$DATA_DIR/LDSC_SEG/Depression_MTAG_formatted.sumstats.gz" \
    --w-ld-chr "$LDSC_DIR/eur_w_ld_chr/" \
    --ref-ld-chr "$LDSC_DIR/eur_w_ld_chr/baseline_v1.2/baseline." \
    --ref-ld-chr-cts "$LDSC_DIR/Multi_tissue_gene_expr_1000Gv3_ldscores/Multi_tissue_gene_expr.ldcts" \
    --out "$DATA_DIR/LDSC_SEG/Multi_tissue_gene_expr_1000Gv3_ldscores/Depression_MultiTissue_ALL"

echo "LDSC-SEG multi-tissue enrichment analysis completed."
