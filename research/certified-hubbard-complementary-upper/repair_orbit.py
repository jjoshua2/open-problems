"""Repair compressed dual rounding through untrusted affine/cone projections; exact check later."""
import os
for e in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[e]='1'
from pathlib import Path
import sys,time,json
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'lts_hubbard_finite_broad'))
from exact_finite import orig,operator_extra
import numpy as np
p=Path(__file__).resolve().parent
w=np.load(p/'orbit_30.npz');R=orig.Relaxation(8,8.,56,operator_extra(8,'ext28'));t=time.time();S=orig.Solver(R);print('solver ready',time.time()-t,flush=True)
X=w['X'];F=S.reduce([w[f'F{i}'] for i in range(4)])
best=-1e9
# 22 is original stopping schedule; extra cheap projections to maximize compressed candidate.
for i,(X,F,mu) in enumerate(S.certificate(X,F,stops=(0,3,6,10,15,22,32,48))):
 v=orig.certified_lower(R,X,F,mu);print(i,v,flush=True)
 if v>best:
  best=v;np.savez_compressed(p/'orbit_30_repaired.npz',X=X,mu=mu,**{f'F{i}':x for i,x in enumerate(F)},lower=v)
print('winner proposal',best,flush=True)
