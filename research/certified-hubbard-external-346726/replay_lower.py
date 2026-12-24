"""Audited local replay of detochenko PR #346726 lower branch; save dual witness."""
import run as original
import numpy as np,time,resource,json
from pathlib import Path
L,U,N=8,8.,56
far=[(x,y) for x in range(-2,3) for y in range(-2,3) if 2<=x*x+y*y<=5]
extra=[p for d in far for p in ((d,d),((0,0),d),(d,(0,0)))]
t=time.time();R=original.Relaxation(L,U,N,extra);original.log(f'{R.mx}+{R.nz} variables, {len(R.f)} equalities, blocks {R.no}');S=original.Solver(R);best=-1e10
for i,(X,F,mu) in enumerate(S.certificate(*S.run(original.ITERATIONS,0.03,original.log))):
 val=original.certified_lower(R,X,F,mu,original.log)
 print('candidate',i,val,flush=True)
 if val>best:
  best=val;np.savez_compressed('dual_witness.npz',X=X,mu=mu,**{f'F{i}':x for i,x in enumerate(F)},lower=val)
print(json.dumps({'lower':original.decimal(best,False),'raw':best,'seconds':time.time()-t,'rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}),flush=True)
