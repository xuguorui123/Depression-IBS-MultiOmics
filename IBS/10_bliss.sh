#!/bin/bash
# ==============================================================
# Phase 5: BLISS with three pQTL models (UKBPPP_EUR, deCODE, ARIC_EA).
#   Working directory: /path/to/bliss, because model/$M/.manifest
#   is resolved relative to the current directory.
#   Input must contain CHR, SNP, A1, A2, and Z (case-sensitive column names).
#   Models run serially, one at a time.
# ==============================================================
set -uo pipefail
ulimit -v $((12*1024*1024)) 2>/dev/null || true
BASE="/path/to/project_data/ibs"
BL="/path/to/bliss"
SUM="$BASE/BLISS/IBS_MTAG_ready.sumstats"
OUT="$BASE/BLISS/results"; LOG="$BASE/logs"
mkdir -p "$OUT" "$LOG"
cd "$BL"
for M in UKBPPP_EUR deCODE ARIC_EA; do
  [ -d "model/$M" ] || { echo "[MISS] model/$M"; continue; }
  D="$OUT/${M}.IBS_MTAG"
  if [ -s "$D.finished" ]; then echo "[$(date +%H:%M:%S)] [SKIP] $M finished"; continue; fi
  echo "[$(date +%H:%M:%S)] [RUN] $M"
  Rscript BLISS_Association.R \
    --path_sumstats "$SUM" \
    --n 494164 \
    --model "$M" \
    --output_dir "$OUT" \
    --output_name "${M}.IBS_MTAG" \
    --output_augmented TRUE \
    > "$LOG/bliss_${M}.log" 2>&1
  rc=$?
  echo "[$(date +%H:%M:%S)] [DONE] $M rc=$rc"
done
echo "[$(date +%H:%M:%S)] == BLISS analysis completed =="
