#!/bin/bash
# usage: diag110.sh snapdir
cd /workspace/c01_58_90
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
P="nice -n 19 /workspace/hubbard/venv/bin/python"; D=$1
date; echo "snap $D"; $P lag90.py $D | tail -6; $P slope90.py $D
for rng in "75 -" "85 -" "90 -" "95 -" "100 -"; do $P rhat90.py $D $rng; done
$P crowd90.py $D | tail -5
$P - $D <<'PY'
import numpy as np, sys
from scipy.stats import linregress, spearmanr
D=sys.argv[1]; lp=np.load(D+'/samples.npz')['lp_s']; nb=len(lp)
b8=np.array([np.sort(l)[:8].mean() for l in lp]); t24=np.array([np.sort(l)[8:].mean() for l in lp])
for b in range(max(0,nb-18),nb): print(b+1,'mean %.2f bottom8 %.2f top24 %.2f'%(lp[b].mean(),b8[b],t24[b]))
for lo in [nb-20,nb-15,nb-10,nb-5]:
    x=np.arange(lo+1,nb+1)
    for nm,y in [('bottom8',b8),('top24',t24)]:
        r=linregress(x,y[lo:nb]); print('%s fit %d - %d slope %.4f +- %.4f'%(nm,lo+1,nb,r.slope,r.stderr))
for lo in range(nb-60,nb-9,10):
    hi=lo+10; m=lp[lo:hi].mean(0); s=np.sort(m)
    print('window %d-%d: chain-mean sd %.2f bottom8 %.2f top24 %.2f gap %.2f ens mean %.2f'%(lo+1,hi,m.std(),s[:8].mean(),s[8:].mean(),s[8:].mean()-s[:8].mean(),lp[lo:hi].mean()))
for lag in [10,20,30]:
    if nb>=2*lag+0: print('spearman chain means last %d vs previous: '%lag, '%.3f'%spearmanr(lp[nb-lag:].mean(0),lp[nb-2*lag:nb-lag].mean(0))[0])
print('last sorted', np.round(np.sort(lp[-1]),2).tolist())
PY
