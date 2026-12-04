#!/bin/bash
# ==============================================================
# Phase 5B: PWAS using the EA plasma-protein panel.
#   Panel: PWAS_EA/Plasma_Protein_EA_hg19.pos (1,348 proteins).
#   Weights: PWAS_EA/Plasma_Protein_weights_EA/.
#   Scope: chromosomes 1-22, run serially (one chromosome at a time).
# ==============================================================
set -uo pipefail
ulimit -v $((12*1024*1024)) 2>/dev/null || true
BASE="/path/to/project_data/ibs"
PDIR="/path/to/pwas"
SUM="$BASE/PWAS/IBS_MTAG_PWAS.txt"
POS="$PDIR/PWAS_EA/Plasma_Protein_EA_hg19.pos"
WDIR="$PDIR/PWAS_EA/Plasma_Protein_weights_EA/"
LD_REF="$PDIR/LDref/EUR/chr"
OUT="$BASE/PWAS/results"; LOG="$BASE/logs"
mkdir -p "$OUT" "$LOG"
for CHR in $(seq 1 22); do
  o="$OUT/Plasma_Protein_chr${CHR}.out"
  if [ -s "$o" ]; then echo "[$(date +%H:%M:%S)] [SKIP] chr$CHR"; continue; fi
  echo "[$(date +%H:%M:%S)] PWAS chr$CHR start"
  Rscript "$PDIR/scripts/PWAS.assoc_test.R" \
    --sumstats "$SUM" --weights "$POS" --weights_dir "$WDIR" \
    --ref_ld_chr "$LD_REF" --force_model enet --chr "$CHR" --out "$o" \
    > "$LOG/pwas_plasma_chr${CHR}.log" 2>&1
  rc=$?
  sz=$( [ -s "$o" ] && wc -l < "$o" || echo 0 )
  echo "[$(date +%H:%M:%S)] chr$CHR rc=$rc rows=$sz"
done
echo "[$(date +%H:%M:%S)] == Plasma PWAS chr1-22 completed =="
