#!/bin/bash
set -u
for U in 6 4 2; do
 p=L6_U${U}_nf18
 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 100 python -u exact_finite.py 6 "$U" 18 ext12 "$p.npz" "$p.replay.json" > "$p.replay.log" 2>&1 || { echo "$p fresh replay failed"; continue; }
 python - "$p" <<'PY'
import sys,json
p=sys.argv[1];x=json.load(open(p+'.exact.json'));y=json.load(open(p+'.replay.json'));assert x==y;print(p,'fresh exact replay identical',x['decimal'])
PY
done
for spec in '8 8 32 ext12_ph 1800' '8 8 25 ext12 2000' '8 4 28 ext12 1800'; do
 read L U nf variant it <<< "$spec";p=L${L}_U${U}_nf${nf}_${variant}
 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 360 python -u finite_solve.py "$L" "$U" "$nf" "$variant" "$it" "$p" > "$p.solve.log" 2>&1 || { echo "$p solve failed";continue; }
 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 140 python -u exact_finite.py "$L" "$U" "$nf" "$variant" "$p.npz" "$p.exact.json" > "$p.exact.log" 2>&1 || { echo "$p exact failed";continue; }
 echo "$p $(tail -2 "$p.exact.log" | tr '\n' ' ')"
done
