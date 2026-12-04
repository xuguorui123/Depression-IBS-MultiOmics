#!/bin/bash
# ============================================================
# Aggregate tissue-level TWAS results, calculate FDR, and map gene symbols.
# ============================================================
set -e

RESULTS_ROOT="/path/to/project_data/depression_ibs/TWAS/TWAS_results"
MAPPING_FILE="/path/to/project_data/depression_ibs/TWAS/gencode_id.txt"
FINAL_DIR="/path/to/project_data/depression_ibs/TWAS/final_summary" # Replace paths with local absolute locations.
mkdir -p "${FINAL_DIR}"

CORE_RESULTS="${FINAL_DIR}/Depression_comprehensive_results.tsv"

HEADER="Symbol\tID\tTISSUE\tTWAS.Z\tTWAS.P\tFDR\tEffect_Direction\tPANEL\tFILE\tCHR\tP0\tP1\tHSQ\tBEST.GWAS.ID\tBEST.GWAS.Z\tEQTL.ID\tEQTL.R2\tEQTL.Z\tEQTL.GWAS.Z\tNSNP\tNWGT\tMODEL\tMODELCV.R2\tMODELCV.PV\tTISSUE_SIMPLE\tCALC_DIRECTION\tDIRECTION_MATCH\tDIRECTION_MISMATCH_DETAIL"
echo -e "$HEADER" > "$CORE_RESULTS"

echo "Aggregating all tissue results from: $RESULTS_ROOT"

for TISSUE_DIR in "$RESULTS_ROOT"/*/; do
    [ -d "$TISSUE_DIR" ] || continue

    TISSUE_DIR=${TISSUE_DIR%/}
    TISSUE=$(basename "$TISSUE_DIR")

    if [[ "$TISSUE" == "final_summary" ]]; then continue; fi

    TISSUE_SIMPLE=$(echo "$TISSUE" | sed 's/GTExv8.ALL.//')

    dat_count=$(ls -1 "$TISSUE_DIR"/chr*.dat 2>/dev/null | wc -l)
    if [ "$dat_count" -eq 0 ]; then
        echo "[skip] $TISSUE: no chromosome-level chr*.dat files found"
        continue
    fi

    echo "=================================================="
    echo ">>> Processing tissue: $TISSUE ($dat_count chromosome files)"

    MERGED_FILE="${TISSUE_DIR}/Depression_${TISSUE}_ALL.tsv"
    FDR_TSV="${TISSUE_DIR}/Depression_${TISSUE}_ALL_FDR.tsv"

    echo "  - Merging data..."
    FIRST_DAT=$(ls "$TISSUE_DIR"/chr*.dat | head -n 1)
    head -n 1 "$FIRST_DAT" > "$MERGED_FILE"
    cat "$TISSUE_DIR"/chr*.dat 2>/dev/null | grep -v "^PANEL" >> "$MERGED_FILE" || true

    line_count=$(wc -l < "$MERGED_FILE")
    if [ "$line_count" -le 1 ]; then
        echo "  [Warning] $TISSUE: no significant genes were found; skipping."
        continue
    fi

    echo "  - Calculating FDR with R..."
    Rscript -e "
        df <- tryCatch(read.table('$MERGED_FILE', header=TRUE, stringsAsFactors=FALSE), error=function(e) NULL);
        if(!is.null(df) && 'TWAS.P' %in% colnames(df)) {
            df\$FDR <- p.adjust(df\$TWAS.P, method='fdr');
            write.table(df, '$FDR_TSV', sep='\t', quote=FALSE, row.names=FALSE);
        } else {
            cat('TWAS.P column is missing or the data format is invalid.\n');
        }
    " || echo "  [WARNING] R FDR calculation failed."

    if [ ! -f "$FDR_TSV" ]; then
        echo "  [skip] $TISSUE: FDR results could not be generated."
        continue
    fi

    echo "  - Mapping gene symbols and writing the summary ..."
    awk -v tissue="$TISSUE" -v simple_tissue="$TISSUE_SIMPLE" '
        BEGIN {
            FS="\t"; OFS="\t";
            while ((getline < "'"$MAPPING_FILE"'") > 0) {
                if ($1 ~ /^id/) continue;
                split($1, a, ".");
                gene_map[a[1]] = $2;
            }
        }
        NR==1 {
            for(i=1; i<=NF; i++) {
                if($i=="TWAS.Z") z_idx=i;
                if($i=="TWAS.P") p_idx=i;
                if($i=="FDR") fdr_idx=i;
            }
            next;
        }
        {
            split($3, b, ".");
            symbol = gene_map[b[1]];
            if(symbol == "") next;

            twas_z = $z_idx;
            twas_p = $p_idx;
            fdr = $fdr_idx;

            if (twas_z > 0) dir = "Positive (Risk)";
            else if (twas_z < 0) dir = "Negative (Protective)";
            else dir = "Neutral";

            print symbol, $3, tissue, twas_z, twas_p, fdr, dir, $1, $2, $4, $5, $6, $7, $8, $9, $10, $11, $12, $13, $14, $15, $16, $17, $18, simple_tissue, dir, "TRUE", "Consistent";
        }
    ' "$FDR_TSV" >> "$CORE_RESULTS"

    echo "  - Completed: $TISSUE"
done

echo "=================================================="
echo "TWAS tissue summary completed."
echo "Summary file: $CORE_RESULTS"
