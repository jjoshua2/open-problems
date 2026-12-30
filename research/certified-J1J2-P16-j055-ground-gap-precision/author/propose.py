import numpy as np
from common import *
for name in ('A1','B1'):
 m,g=matrices(name);w=np.sqrt(np.array(g,dtype=np.float64));H=np.asarray(m,dtype=np.float64)*w[:,None]/w[None,:]/80
 assert np.allclose(H,H.T,rtol=0,atol=1e-13)
 vals,vec=np.linalg.eigh(H);c=vec[:,0]
 assert np.all(np.isfinite(c)) and np.isfinite(vals[0])
 if c[np.flatnonzero(c)[0]]<0:c=-c
 q=c/w;q=q/np.max(np.abs(q))
 native=[float(x) for x in q];tsv(name+'-native.tsv',[(s,format(v,'.17g')) for s,v in zip(reps[name],native)])
 out=[]
 for s,x in zip(reps[name],native):
  y=F(x)*10**12;sgn=-1 if y<0 else 1;y=abs(y)
  z=sgn*((2*y.numerator+y.denominator)//(2*y.denominator))
  out.append((s,z))
 assert len(out)==len(g) and max(abs(z) for s,z in out)==10**12
 tsv(name+'-q.tsv',out)
 print(name,'frozen q only (no exact score)',sha(name+'-q.tsv'),flush=True)
Path('CANDIDATE.sha256').write_text(''.join(f'{sha(name+"-q.tsv")}  {name}-q.tsv\n' for name in ('A1','B1')))
