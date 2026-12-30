#!/bin/bash
set -euo pipefail
ulimit -v 2097152
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
/usr/bin/time -v ./trial propose > propose.log 2>&1
sha256sum q.tsv > candidate.sha256
/usr/bin/time -v ./trial exact > exact.log 2>&1
python - <<'PY'
import json
from fractions import Fraction
m=json.load(open('moments.json')); e=Fraction(int(m['M']),800*int(m['N']))
s=10**12; up=-((-s*e.numerator)//e.denominator)
print(e,float(e),up,e<Fraction(-334,1000))
json.dump(dict(exact_numerator=str(e.numerator),exact_denominator=str(e.denominator),upper_scaled_1e12=up,strict_gate=e<Fraction(-334,1000)),open('score.json','w'),indent=2)
PY
