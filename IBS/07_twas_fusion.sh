#!/bin/bash
# ==============================================================
# Phase 5: TWAS with FUSION across GTEx v8 tissues for 12 core genes.
# v2 (2026-10-05): Fix the --chr 1-22 path-collapse bug.
#   - FUSION.assoc_test.R accepts one chromosome at a time.
#   - Run once per chromosome present in the tissue's core.pos file.
#   - Run strictly serially; each chromosome completes before the next starts.
# ==============================================================
set -uo pipefail
BASE="/path/to/project_data/ibs"
FUS="/path/to/fusion_twas"
LDREF="$FUS/LDREF/1000G.EUR."
WGT="$FUS/WEIGHTS/v8"
SUM="$BASE/TWAS/depression_IBS.sumstats"
OUT="$BASE/TWAS/results"; LOG="$BASE/logs"
mkdir -p "$OUT" "$LOG"

# 1. Build each tissue's core-gene weight list unless it already exists.
if [ -z "$(ls -A "$OUT"/*.core.pos 2>/dev/null)" ]; then
python3 - "$WGT" "$OUT" <<'PY'
import os,sys
wgt,out=sys.argv[1],sys.argv[2]
core={'ENSG00000187323','ENSG00000088387','ENSG00000100393','ENSG00000048828',
      'ENSG00000188938','ENSG00000149294','ENSG00000197724','ENSG00000118557',
      'ENSG00000100401','ENSG00000143207','ENSG00000167139','ENSG00000100403'}
ts=sorted([t for t in os.listdir(wgt)
           if t.startswith('GTExv8.ALL.') and os.path.isdir(os.path.join(wgt,t))])
os.makedirs(out,exist_ok=True)
for t in ts:
    pos=os.path.join(wgt,t+'.pos')
    if not os.path.exists(pos): continue
    rows=[]
    with open(pos) as f:
        hdr=f.readline(); rows.append(hdr)
        for line in f:
            pid=line.split('\t')[2].split('.')[0]
            if pid in core: rows.append(line)
    if len(rows)>1:
        with open(os.path.join(out,t+'.core.pos'),'w') as g: g.writelines(rows)
    print(t, len(rows)-1)
PY
fi
N_TIS=$(ls "$OUT"/*.core.pos 2>/dev/null | wc -l | tr -d ' ')
echo "[$(date +%H:%M:%S)] Core-gene weight lists ready; tissue count = $N_TIS"

# 2. Run serially by tissue, then chromosome.
# Each tissue-chromosome pair produces a separate .dat file; merge by tissue afterward.
TIS_LIST=$(ls "$OUT"/*.core.pos 2>/dev/null | xargs -n1 basename | sed 's/\.core\.pos$//')
for t in $TIS_LIST; do
  sub="$OUT/${t}.core.pos"
  part="$OUT/_parts/${t}"
  mkdir -p "$part"
  # Chromosomes represented by this tissue's core genes.
  CHRS=$(tail -n +2 "$sub" | cut -f4 | sort -un)
  echo "[$(date +%H:%M:%S)] === tissue $t | chromosome: $(echo $CHRS | tr '\n' ' ') ==="
  first=1
  for c in $CHRS; do
    o="$part/chr${c}"
    if [ -s "$o" ]; then
      echo "[$(date +%H:%M:%S)]    chr${c} already exists; skipping"
    else
      Rscript "$FUS/FUSION.assoc_test.R" \
        --sumstats "$SUM" --weights "$sub" \
        --weights_dir "$WGT/" --ref_ld_chr "$LDREF" \
        --chr "$c" --out "$o" \
        > "$LOG/twas_${t}_chr${c}.log" 2>&1
      rc=$?
      echo "[$(date +%H:%M:%S)]    chr${c} rc=${rc} $( [ -s "$o" ] && echo OK || echo FAIL )"
    fi
    first=0
  done
  # Merge chromosome-level results for this tissue.
  merged="$OUT/${t}.core.dat"
  hdr=$(head -1 "$part"/chr* 2>/dev/null | head -1)
  if [ -n "$hdr" ]; then
    { echo "$hdr"; tail -n +2 -q "$part"/chr* ; } > "$merged"
  fi
  echo "[$(date +%H:%M:%S)] tissue $t summary -> $(basename "$merged") row count=$( [ -s "$merged" ] && wc -l < "$merged" || echo 0 )"
done

echo "[$(date +%H:%M:%S)] == TWAS complete =="
ls "$OUT"/*.core.dat 2>/dev/null | wc -l
