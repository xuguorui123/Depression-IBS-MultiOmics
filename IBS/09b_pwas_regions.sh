#!/bin/bash
# ==============================================================
# Phase 5B: PWAS by tissue and chromosome for the eight chromosomes
# containing core genes.
#   - Single-threaded and serial; no xargs -P.
#   - Weight .pos file: WEIGHTS/v7/GTEx.TISSUE.P01/GTEx.TISSUE.P01.pos
# ==============================================================
set -uo pipefail
BASE="/path/to/project_data/ibs"
PDIR="/path/to/pwas"
SUM="$BASE/PWAS/IBS_MTAG_PWAS.txt"
LD_REF="$PDIR/LDref/EUR/chr"
WGT_ROOT="/path/to/fusion_twas/WEIGHTS/v7"
OUT="$BASE/PWAS/results"; LOG="$BASE/logs"
mkdir -p "$OUT" "$LOG"
CORE_CHRS="1 9 11 13 15 16 18 22"

RUN=0; SKIP=0
for d in "$WGT_ROOT"/GTEx.*.P01/; do
  t=$(basename "$d")
  core=$(echo "$t" | sed -E 's/^GTEx\.//; s/\.P01$//')
  pos="${d%/}/${t}.pos"
  if [ ! -s "$pos" ]; then echo "[MISS-POS] $t"; continue; fi
  wdir="${d%/}/"
  mkdir -p "$OUT/$core"
  for CHR in $CORE_CHRS; do
    o="$OUT/$core/chr${CHR}.out"
    if [ -s "$o" ]; then SKIP=$((SKIP+1)); continue; fi
    Rscript "$PDIR/scripts/PWAS.assoc_test.R" \
      --sumstats "$SUM" --weights "$pos" --weights_dir "$wdir" \
      --ref_ld_chr "$LD_REF" --force_model enet --chr "$CHR" --out "$o" \
      > "$LOG/pwas_${core}_chr${CHR}.log" 2>&1
    rc=$?
    sz=$( [ -s "$o" ] && wc -c < "$o" || echo 0 )
    echo "[$(date +%H:%M:%S)] $core chr$CHR rc=$rc bytes=$sz"
    RUN=$((RUN+1))
  done
done
echo "[$(date +%H:%M:%S)] == PWAS complete: $RUN new slices run, $SKIP skipped =="
