#!/bin/bash
# ============================================================
# Run FUSION TWAS across GTEx v8 tissues.
# The input summary statistics use mtag_z as the TWAS Z score.
# ============================================================
set -e

RAW_SUMSTATS="/path/to/project_data/depression_ibs/MTAG/Depression_IBS_MTAG_res_trait_1.txt"
RESULTS_BASE_DIR="/path/to/project_data/depression_ibs/TWAS/TWAS_results" # Replace with your local path.

FUSION_DIR="/path/to/fusion_twas"
WEIGHTS_V8_DIR="$FUSION_DIR/WEIGHTS/v8"
LDREF="$FUSION_DIR/LDREF/1000G.EUR."
RSCRIPT_PATH="$FUSION_DIR/FUSION.assoc_test.R"

THREADS=4

echo "Start time: $(date)"
mkdir -p "$RESULTS_BASE_DIR"

# Format summary statistics for FUSION.
FORMATTED_SUMSTATS="$RESULTS_BASE_DIR/Depression_formatted.sumstats"
if [[ ! -s "$FORMATTED_SUMSTATS" ]]; then
    echo "Formatting MTAG results using mtag_z as the TWAS Z score..."
    awk 'BEGIN {OFS="\t"} NR==1 {print "SNP","A1","A2","Z"} NR>1 {print $1,$4,$5,$11}' "$RAW_SUMSTATS" > "$FORMATTED_SUMSTATS"
    echo "Formatting completed: $FORMATTED_SUMSTATS"
else
    echo "Formatted summary statistics already exist; skipping."
fi

pos_files=($(ls "$WEIGHTS_V8_DIR"/*.pos | grep -v "nofilter"))
WGT_DIR_ROOT="$WEIGHTS_V8_DIR"

for POS_FILE in "${pos_files[@]}"; do
    TISSUE_NAME=$(basename "$POS_FILE" .pos)
    TISSUE_OUTPUT_DIR="$RESULTS_BASE_DIR/$TISSUE_NAME"
    mkdir -p "$TISSUE_OUTPUT_DIR"

    (
        echo "Processing tissue: $TISSUE_NAME"
        for CHR in {1..22}; do
            OUT_FILE="$TISSUE_OUTPUT_DIR/chr${CHR}.dat"
            LOG_FILE="$TISSUE_OUTPUT_DIR/chr${CHR}.log"

            if [[ -s "$OUT_FILE" ]]; then continue; fi

            Rscript "$RSCRIPT_PATH" \
                --sumstats "$FORMATTED_SUMSTATS" \
                --weights "$POS_FILE" \
                --weights_dir "$WGT_DIR_ROOT" \
                --ref_ld_chr "$LDREF" \
                --chr "$CHR" \
                --out "$OUT_FILE" > "$LOG_FILE" 2>&1
        done
        echo ">>> Tissue processing completed: $TISSUE_NAME"
    ) &

    if [[ $(jobs -r | wc -l) -ge $THREADS ]]; then
        wait
    fi
done

wait
echo "--------------------------------------"
echo "Tissue-based FUSION TWAS analysis completed."
echo "Results directory: $RESULTS_BASE_DIR"
