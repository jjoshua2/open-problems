#!/bin/bash
cd /workspace/x_sc54_dense/claude_gpa/research/gas-pair-amplitude/engine
/workspace/hubbard/venv/bin/python -c "
import numpy as np
x=np.random.default_rng(3).random((40,162)); open('/tmp/pos.txt','w').write('\n'.join(' '.join('%.17g'%a for a in r) for r in x))
"
for rs in 0.5 1 2; do for R in "24 24 6 6 3 4" "59 59 12 12 7 4" "74 74 12 12 7 4" "90 90 14 14 9 5"; do
  tag=${R// /_}
  OMP_NUM_THREADS=1 nice -n 19 timeout 200 ./value sc 27 27 $rs $R ../states/theory/sc54_rs$rs.txt < /tmp/pos.txt > /workspace/x_sc54_dense/theory_eval/v_${rs}_${tag}.txt 2>&1
done; done
cd /workspace/x_sc54_dense/theory_eval
/workspace/hubbard/venv/bin/python - <<'PY'
import numpy as np
for rs in ['0.5','1','2']:
    a=np.loadtxt(f'v_{rs}_74_74_12_12_7_4.txt')
    for R in ["24_24_6_6_3_4","59_59_12_12_7_4","74_74_12_12_7_4","90_90_14_14_9_5"]:
        b=np.loadtxt(f'v_{rs}_{R}.txt')
        d=a[:,0]-b[:,0]
        print(rs, R, 'rows', len(b), 'max |dlogpsi| vs 74-range: %.3g' % np.abs(d-np.median(d)).max())
PY
