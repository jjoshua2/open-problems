#!/bin/bash
set -euo pipefail
ulimit -v 2097152
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
python3 measure.py propose propose.log
sha256sum q.tsv > candidate.sha256
python3 measure.py exact exact.log
python - <<'PY'
import json
from fractions import Fraction
m=json.load(open('moments.json')); e=Fraction(int(m['M']),800*int(m['N']))
s=10**12; up=-((-s*e.numerator)//e.denominator)
print(e,float(e),up,e<Fraction(-334,1000))
json.dump(dict(exact_numerator=str(e.numerator),exact_denominator=str(e.denominator),upper_scaled_1e12=up,strict_gate=e<Fraction(-334,1000)),open('score.json','w'),indent=2)
PY
