#!/bin/bash
# ==============================================================
# Phase 5: PWAS with GTEx v7 weights (elastic net) across all 26 tissues.
# input: PWAS/IBS_MTAG_PWAS.txt (SNP A1 A2 Z N)
# weights: /path/to/fusion_twas/WEIGHTS/v7/GTEx.TISSUE.P01
# ==============================================================
set -uo pipefail
BASE="/path/to/project_data/ibs"
PDIR="/path/to/pwas"
SCRIPTS_DIR="$PDIR/scripts"
SUM="$BASE/PWAS/IBS_MTAG_PWAS.txt"
LD_REF="$PDIR/LDref/EUR/chr"
WGT_ROOT="/path/to/fusion_twas/WEIGHTS/v7"
OUT="$BASE/PWAS/results"; LOG="$BASE/logs"
mkdir -p "$OUT" "$LOG"

run_tissue(){
  d=$1
  t=$(basename "$d")
  core=$(echo "$t" | sed -E 's/^GTEx\.//; s/\.P01$//')
  pos=$(ls "$d"/*.pos 2>/dev/null | grep -v '\._' | head -1)
  [ -z "$pos" ] && { echo "[SKIP] $t no pos"; return; }
  wdir=$(dirname "$pos")
  mkdir -p "$OUT/$core"
  for CHR in $(seq 1 22); do
    o="$OUT/$core/chr${CHR}.out"
    [ -s "$o" ] && continue
    Rscript "$SCRIPTS_DIR/PWAS.assoc_test.R" \
      --sumstats "$SUM" --weights "$pos" --weights_dir "$wdir/" \
      --ref_ld_chr "$LD_REF" --force_model enet --chr "$CHR" --out "$o" \
      > "$LOG/pwas_${core}_chr${CHR}.log" 2>&1
  done
  # Merge chromosome-level results.
  comb="$OUT/${core}_combined.out"
  rm -f "$comb"
  for CHR in $(seq 1 22); do
    f="$OUT/$core/chr${CHR}.out"
    if [ -s "$f" ]; then
      if [ -s "$comb" ]; then tail -n +2 "$f" >> "$comb"; else cat "$f" > "$comb"; fi
    fi
  done
  [ -s "$comb" ] && awk 'NR==1||$19<0.05' "$comb" > "$OUT/${core}_significant.out"
  echo "[DONE] $core"
}
export -f run_tissue; export SCRIPTS_DIR SUM LD_REF OUT LOG

NPROC=3
ls -d "$WGT_ROOT"/GTEx.*/ | xargs -P $NPROC -I{} bash -c 'run_tissue "$@"' _ {}
echo "== PWAS completed =="
ls "$OUT"/*_combined.out 2>/dev/null | wc -l
