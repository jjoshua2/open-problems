#!/bin/bash
set -u
# fresh exact witness replay, compare raw Fraction bit-for-bit (no new solver)
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 100 python -u exact_finite.py 6 8 18 ext12 L6_U8_nf18.npz L6_U8_nf18.replay.json > L6_U8_nf18.replay.log 2>&1 || exit 1
python - <<'PY'
import json
x=json.load(open('L6_U8_nf18.exact.json'));y=json.load(open('L6_U8_nf18.replay.json'));assert x==y;print('Fresh 6x6 U8 exact witness replay identical',x['decimal'])
PY
for spec in '4 8 7 ext12' '4 4 8 ext12_ph'; do
 read L U nf variant <<< "$spec";p=cal_L${L}_U${U}_nf${nf}_${variant}
 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 140 python -u finite_solve.py "$L" "$U" "$nf" "$variant" 1200 "$p" > "$p.solve.log" 2>&1 || { echo "$p failed screen";continue; }
 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 100 python -u exact_finite.py "$L" "$U" "$nf" "$variant" "$p.npz" "$p.exact.json" > "$p.exact.log" 2>&1 || { echo "$p failed exact";continue; }
 echo "$p $(tail -2 "$p.exact.log" | tr '\n' ' ')"
done
