#!/usr/bin/env bash
# =====================================================================
# Script: 08b_run_ldsc_seg.sh
# Purpose: Run LDSC-SEG (--h2-cts) for tissue and cell-type enrichment.
# Target: Convert the IBS MTAG results to LDSC sumstats, then run the
#         Multi_tissue and ImmGen panels.
# Approach: Copy the LDSC package and reference data to a local temporary
#           directory to avoid ExFAT filesystem errors on external drives.
# =====================================================================

LDSC_MASTER="/path/to/ldsc"
OUT_DIR="/path/to/project_data/ibs/LDSC"
MTAG_INPUT="/path/to/project_data/ibs/MTAG/Depression_IBS_MTAG_res_trait_2.txt"

mkdir -p "${OUT_DIR}"

# Create a clean local working directory to avoid filesystem-related errors.
TMP_WORK="/tmp/ldsc_run_ibs"
echo ">>> [1/5] Removing and recreating local working directory: ${TMP_WORK}"
rm -rf "${TMP_WORK}"
mkdir -p "${TMP_WORK}"

# Copy the LDSC package and MTAG input while excluding AppleDouble files.
echo ">>> [2/5] Copying LDSC scripts and reference panels to local storage..."
rsync -a --exclude '._*' "${LDSC_MASTER}/" "${TMP_WORK}/"
rsync -a --exclude '._*' "${MTAG_INPUT}" "${TMP_WORK}/"

MTAG_TMP="${TMP_WORK}/$(basename "${MTAG_INPUT}")"
cd "${TMP_WORK}" || exit 1

# =====================================================================
# Convert MTAG results to LDSC sumstats format.
# =====================================================================
echo ">>> [3/5] Converting MTAG results to LDSC sumstats format..."
python munge_sumstats.py \
    --sumstats "${MTAG_TMP}" \
    --out "${TMP_WORK}/IBS_MTAG_formatted" \
    --merge-alleles "${TMP_WORK}/eur_w_ld_chr/w_hm3.snplist" \
    --snp SNP \
    --a1 A1 \
    --a2 A2 \
    --p mtag_pval \
    --signed-sumstats mtag_beta,0 \
    --N-col N

# =====================================================================
# Run LDSC-SEG analyses.
# =====================================================================
echo ">>> [4/5] Running LDSC-SEG: Multi_tissue panel (205 tissues)..."
python ldsc.py \
    --h2-cts "${TMP_WORK}/IBS_MTAG_formatted.sumstats.gz" \
    --w-ld-chr "${TMP_WORK}/eur_w_ld_chr/" \
    --ref-ld-chr "${TMP_WORK}/eur_w_ld_chr/baseline_v1.2/baseline." \
    --ref-ld-chr-cts "${TMP_WORK}/Multi_tissue_gene_expr_1000Gv3_ldscores/Multi_tissue_gene_expr.ldcts" \
    --out "${TMP_WORK}/IBS_MTAG_MultiTissue"

echo ">>> [4/5] Running LDSC-SEG: ImmGen panel (292 cell types)..."
python ldsc.py \
    --h2-cts "${TMP_WORK}/IBS_MTAG_formatted.sumstats.gz" \
    --w-ld-chr "${TMP_WORK}/eur_w_ld_chr/" \
    --ref-ld-chr "${TMP_WORK}/eur_w_ld_chr/baseline_v1.2/baseline." \
    --ref-ld-chr-cts "${TMP_WORK}/ImmGen_1000Gv3_ldscores/ImmGen.ldcts" \
    --out "${TMP_WORK}/IBS_MTAG_ImmGen"

# =====================================================================
# Copy results back and clean up.
# =====================================================================
echo ">>> [5/5] Copying results to ${OUT_DIR}..."
cp "${TMP_WORK}"/IBS_MTAG_MultiTissue.cell_type_results.txt "${OUT_DIR}/"
cp "${TMP_WORK}"/IBS_MTAG_MultiTissue.log "${OUT_DIR}/"
cp "${TMP_WORK}"/IBS_MTAG_ImmGen.cell_type_results.txt "${OUT_DIR}/"
cp "${TMP_WORK}"/IBS_MTAG_ImmGen.log "${OUT_DIR}/"
cp "${TMP_WORK}"/IBS_MTAG_formatted.sumstats.gz "${OUT_DIR}/" # Keep the generated sumstats.

rm -rf "${TMP_WORK}"
echo ">>> LDSC-SEG complete. Results saved to: ${OUT_DIR}"
