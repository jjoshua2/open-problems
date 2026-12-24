"""Numerical repair of compact exact-coordinate warm seeds. These are only dual proposals."""
import os
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[v]='1'
import time,json,resource
from pathlib import Path
import numpy as np
from exact_finite import orig,operator_extra
P=Path(__file__).resolve().parent;T=time.time()
R=orig.Relaxation(8,8.,56,operator_extra(8,'ext36'));S=orig.Solver(R)
print('solver built',time.time()-T,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,flush=True)
out=[]
for tag in ('27','29','30'):
 w=np.load(P/f'orbit_{tag}.npz');F0=S.reduce([w[f'F{i}'] for i in range(4)])
 best=-10;bestit=None
 for i,(X,F,mu) in enumerate(S.certificate(w['X'],F0,stops=tuple(range(21))+(24,28,32,48))):
  v=orig.certified_lower(R,X,F,mu)
  print('repair',tag,i,v,'time',time.time()-T,flush=True)
  if v>best:
   best=v;bestit=i;np.savez_compressed(P/f'orbit_{tag}_repaired.npz',X=X,mu=mu,**{f'F{i}':x for i,x in enumerate(F)},lower=v)
 out.append((tag,best,bestit))
 (P/'repair_screen.json').write_text(json.dumps(out,indent=2))
print('best',out,flush=True)
