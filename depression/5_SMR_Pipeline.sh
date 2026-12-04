#!/bin/bash
# ============================================================
# Run GTEx v8 tissue-level SMR for depression summary statistics.
# ============================================================
set -e

SMR_BIN="/path/to/smr/smr-1.3.1-macos-arm64"
ENSEMBLE_FILE="/path/to/smr/ensemble.txt"
GENE_LIST_FILE="/path/to/smr/ensemble_gene_ids.txt"
REFERENCE_PREFIX="/path/to/smr/EU1000QC/EU1000QC"
EQTL_BASE_DIR="/path/to/smr/smrdata/GTEx_V8_cis_eqtl_summary_lite/eQTL_besd_lite"
GWAS_DEP="/path/to/smr/out_Depression_gwas.ma"
OUTPUT_DIR="/path/to/project_data/depression_ibs/SMR/result" # Replace with your local absolute path.

mkdir -p "$OUTPUT_DIR"
exec > >(tee -i "${OUTPUT_DIR}/pipeline_run.log") 2>&1

echo "======================================================="
echo "Starting depression GTEx v8 tissue-level SMR analysis..."
echo "Results will be saved to: $OUTPUT_DIR"
echo "======================================================="

# Extract the target Ensembl gene list.
if [ ! -f "$ENSEMBLE_FILE" ]; then
    echo "Error: Ensemble mapping file not found: $ENSEMBLE_FILE"
    exit 1
fi

echo "Extracting gene IDs from: $ENSEMBLE_FILE"
awk 'NR>1 {print $2}' "$ENSEMBLE_FILE" > "$GENE_LIST_FILE"

ID_COUNT=$(wc -l < "$GENE_LIST_FILE" | tr -d ' ')
echo "Genes extracted: $ID_COUNT"

# Enumerate available tissue eQTL models.
TISSUES=()
while IFS= read -r line; do
    TISSUES+=("$line")
done < <(find "$EQTL_BASE_DIR" -maxdepth 1 -name "*.lite.besd" -exec basename {} .lite.besd \; | sort)

TISSUE_COUNT=${#TISSUES[@]}
echo "Tissue eQTL models detected: $TISSUE_COUNT"

if [ $TISSUE_COUNT -eq 0 ]; then
    echo "Error: No .lite.besd file was found in $EQTL_BASE_DIR"
    exit 1
fi

# Run SMR for each tissue.
COUNT=0
for tissue in "${TISSUES[@]}"; do
    COUNT=$((COUNT+1))
    echo "-------------------------------------------------------"
    echo "[$COUNT/$TISSUE_COUNT] Processing tissue: $tissue"

    eqtl_prefix="${EQTL_BASE_DIR}/${tissue}.lite"

    if [ ! -f "${eqtl_prefix}.besd" ]; then
        echo "Warning:${eqtl_prefix}.besd does not exist,skip $tissue" >> "$OUTPUT_DIR/skip.log"
        continue
    fi

    $SMR_BIN --bfile "$REFERENCE_PREFIX" \
             --gwas-summary "$GWAS_DEP" \
             --beqtl-summary "$eqtl_prefix" \
             --extract-probe "$GENE_LIST_FILE" \
             --thread-num 10 \
             --out "${OUTPUT_DIR}/${tissue}_smr" \
             --peqtl-smr 1e-5 \
             --diff-freq 0.2
done

# Aggregate tissue-level SMR outputs.
echo "======================================================="
echo "SMR analysis completed; aggregating tissue outputs."

SUMMARY_FILE="${OUTPUT_DIR}/all_tissues_summary.txt"
FIRST_FILE=$(ls ${OUTPUT_DIR}/*_smr.smr 2>/dev/null | head -n 1)

if [ -n "$FIRST_FILE" ]; then
    awk 'NR==1 {print "Tissue\t" $0}' "$FIRST_FILE" > "$SUMMARY_FILE"
    for res_file in ${OUTPUT_DIR}/*_smr.smr; do
        tissue_name=$(basename "$res_file" _smr.smr)
        awk -v t="$tissue_name" 'NR>1 {print t "\t" $0}' "$res_file" >> "$SUMMARY_FILE"
    done
    echo "Tissue outputs aggregated: $SUMMARY_FILE"
else
    echo "No successful SMR output file was found."
fi

echo "======================================================="
echo "Depression tissue-level SMR analysis finished."
