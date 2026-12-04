#!/bin/bash
# ============================================================
# Run chromosome-level PWAS using depression MTAG summary statistics.
# ============================================================
set -e

echo "========================================"
echo "Starting PWAS analysis for depression"
echo "========================================"

PWAS_DIR="/path/to/pwas"
SCRIPTS_DIR="$PWAS_DIR/scripts"
OUTPUT_BASE="/path/to/project_data/depression_ibs/PWAS"
INPUT_FILE="/path/to/project_data/depression_ibs/MTAG/Depression_IBS_MTAG_res_trait_1.txt.gz" # Replace paths with local absolute locations.

analyze_phenotype() {
    PHENO=$1
    SUMFILE_RAW=$2

    echo ""
    echo "Starting phenotype: $PHENO"
    echo "========================================"

    RESULT_DIR="$OUTPUT_BASE/result/$PHENO"
    mkdir -p "$RESULT_DIR"

    TMP_SUM=$(mktemp)
    echo "Creating temporary summary-statistics file: $TMP_SUM"

    gzip -dc "$SUMFILE_RAW" | awk 'BEGIN{FS="\t"; OFS="\t"}
         NR==1 {print "SNP", "A1", "A2", "Z"}
         NR>1  {print $1, $4, $5, $11}' > "$TMP_SUM"

    for CHR in {1..22}; do
        echo "Analyzing $PHENO, chromosome $CHR"
        OUTPUT_FILE="$RESULT_DIR/chr${CHR}.out"

        Rscript $SCRIPTS_DIR/PWAS.assoc_test.R \
            --sumstats "$TMP_SUM" \
            --weights $PWAS_DIR/PWAS_EA/Plasma_Protein_EA_hg19.pos \
            --weights_dir $PWAS_DIR/PWAS_EA/Plasma_Protein_weights_EA/ \
            --ref_ld_chr $PWAS_DIR/LDref/EUR/chr \
            --force_model enet \
            --chr $CHR \
            --out "$OUTPUT_FILE"

        if [ $? -eq 0 ]; then echo "  completed"; else echo "  failed"; fi
    done

    # Run the MHC-region model separately.
    echo "Analyzing $PHENO, MHC region"
    MHC_OUTPUT="$RESULT_DIR/chr6.out.MHC"
    Rscript $SCRIPTS_DIR/PWAS.assoc_test.R \
        --sumstats "$TMP_SUM" \
        --weights $PWAS_DIR/PWAS_EA/Plasma_Protein_EA_hg19.pos \
        --weights_dir $PWAS_DIR/PWAS_EA/Plasma_Protein_weights_EA/ \
        --ref_ld_chr $PWAS_DIR/LDref/EUR/chr \
        --force_model enet \
        --chr 6 \
        --out "$MHC_OUTPUT"

    rm -f "$TMP_SUM"
    echo "$PHENO analysis completed"
    echo ""
}

TOTAL_START=$(date +%s)
analyze_phenotype "Depression" "$INPUT_FILE"
TOTAL_END=$(date +%s)
TOTAL_DURATION=$((TOTAL_END - TOTAL_START))

echo "========================================"
echo "PWAS analysis completed."
echo "Elapsed time: $((TOTAL_DURATION/3600)) hours $(((TOTAL_DURATION%3600)/60)) minutes $((TOTAL_DURATION%60)) seconds"
echo "PWAS results: $OUTPUT_BASE/result/Depression/"
echo "========================================"
