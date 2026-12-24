#!/bin/bash
# range check: engine ln|psi| and local energy on 40 random positions at several engine ranges; positions in rs units
D=/workspace/x_sc54_mid/wt/research/x-sc54-mid-pair-motion; O=/workspace/x_sc54_mid/runs/rangecheck; mkdir -p $O
cd $D/gas-pair-amplitude/engine; export OMP_NUM_THREADS=1; echo 1000 > /proc/self/oom_score_adj
/workspace/hubbard/venv/bin/python -c "
import numpy as np
x=np.random.default_rng(3).random((40,162)); open('$O/pos.txt','w').write('\n'.join(' '.join('%.17g'%a for a in r) for r in x))
"
for rs in 5 10 20; do for R in "24 24 6 6 3 4" "59 59 12 12 7 4" "74 74 12 12 7 4" "90 90 14 14 9 5" "120 120 16 16 12 6"; do
  tag=${R// /_}
  OMP_NUM_THREADS=1 nice -n 19 timeout 300 ./value sc 27 27 $rs $R $D/states/sc54_rs$rs.txt < $O/pos.txt > $O/v_${rs}_${tag}.txt 2>&1
done; done
cd $O
/workspace/hubbard/venv/bin/python - <<'PY'
import numpy as np
for rs in ['5','10','20']:
    a=np.loadtxt(f'v_{rs}_120_120_16_16_12_6.txt')
    for R in ["24_24_6_6_3_4","59_59_12_12_7_4","74_74_12_12_7_4","90_90_14_14_9_5","120_120_16_16_12_6"]:
        b=np.loadtxt(f'v_{rs}_{R}.txt')
        d=a[:,0]-b[:,0]; e=a[:,2]-b[:,2]
        print(rs, R, 'rows', len(b), 'max |dlogpsi| vs 120-range: %.3g' % np.abs(d-np.median(d)).max(), ' max |dE_loc|: %.3g'%np.abs(e).max(), 'signs differ:', int((a[:,1]!=b[:,1]).sum()))
PY
