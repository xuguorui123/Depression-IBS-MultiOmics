#!/bin/bash
# ============================================================
# Run BLISS plasma-proteome association analysis with three models.
# ============================================================
set -e

# Absolute paths are required because this script changes directory.
DATA_DIR="/path/to/project_data/depression_ibs"
BLISS_DIR="/path/to/bliss"
mkdir -p "$DATA_DIR/BLISS/intermediate"

# Prepare BLISS summary statistics from MTAG results.
echo "Preparing BLISS summary statistics..."
gunzip -c "$DATA_DIR/MTAG/Depression_IBS_MTAG_res_trait_1.txt.gz" | awk '
NR==1 {
    for(i=1;i<=NF;i++) {
        if($i=="SNP") s=i;
        if($i=="CHR") c=i;
        if($i=="BP") p=i;
        if($i=="A1") a1=i;
        if($i=="A2") a2=i;
        if($i=="N") n=i;
        if($i=="mtag_z") z=i
    };
    print "SNP", "CHR", "BP", "A1", "A2", "N", "Z"
}
NR>1 {
    print $s, $c, $p, $a1, $a2, int($n), $z
}' > "$DATA_DIR/BLISS/intermediate/ready_final.sumstats"
echo "Summary-statistics preparation completed."

# Run the three BLISS proteome models.
cd "$BLISS_DIR"

echo "Starting ARIC_EA analysis..."
Rscript BLISS_Association.R \
  --path_sumstats "$DATA_DIR/BLISS/intermediate/ready_final.sumstats" \
  --n 494164 \
  --model ARIC_EA \
  --output_dir "$DATA_DIR/BLISS" \
  --output_name "Depression_MTAG_BLISS_ARIC_EA" \
  --output_augmented TRUE

echo "Starting deCODE analysis..."
Rscript BLISS_Association.R \
  --path_sumstats "$DATA_DIR/BLISS/intermediate/ready_final.sumstats" \
  --n 494164 \
  --model deCODE \
  --output_dir "$DATA_DIR/BLISS" \
  --output_name "Depression_MTAG_BLISS_deCODE" \
  --output_augmented TRUE

echo "Starting UKBPPP_EUR analysis..."
Rscript BLISS_Association.R \
  --path_sumstats "$DATA_DIR/BLISS/intermediate/ready_final.sumstats" \
  --n 494164 \
  --model UKBPPP_EUR \
  --output_dir "$DATA_DIR/BLISS" \
  --output_name "Depression_MTAG_BLISS_UKBPPP_EUR" \
  --output_augmented TRUE

echo "All BLISS analyses completed. Results: $DATA_DIR/BLISS"
