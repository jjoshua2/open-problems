"""Independent replay of attributed competitor upper only; log exact intervals separately."""
import os
for e in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[e]='1'
import time,resource,json
from fractions import Fraction as F
import numpy as np
import run as orig
pair=orig.certify_pair_higham
pairs=[]
def capture(*a,**k):
 t=time.time();r=pair(*a,**k);pairs.append(list(r));print('pair',len(pairs),list(r),'s',time.time()-t,flush=True);return r
orig.certify_pair_higham=capture
t=time.time();bound,sr,hr=orig.certify_ub_dmrg_krylov()
# Independently choose exact rational trial weights from captured central matrices.
S=np.zeros((2,2));H=np.zeros((2,2));srad=np.zeros((2,2));hrad=np.zeros((2,2))
for (i,j),r in zip([(0,0),(0,1),(1,1)],pairs):
 sm,sr,hm,hr=r;S[i,j]=S[j,i]=sm;H[i,j]=H[j,i]=hm;srad[i,j]=srad[j,i]=sr;hrad[i,j]=hrad[j,i]=hr
L=np.linalg.cholesky(S);Li=np.linalg.inv(L);_,v=np.linalg.eigh(Li@H@Li.T);c=Li.T@v[:,0];c/=np.linalg.norm(c)
w=[F(float(x)).limit_denominator(100000) for x in c]
def enclosure(mult=1):
 dm=sum(w[i]*w[j]*F(float(S[i,j])) for i in range(2) for j in range(2))
 de=sum(abs(w[i]*w[j])*F(float(srad[i,j])) for i in range(2) for j in range(2))*mult
 nm=sum(w[i]*w[j]*F(float(H[i,j])) for i in range(2) for j in range(2))
 ne=sum(abs(w[i]*w[j])*F(float(hrad[i,j])) for i in range(2) for j in range(2))*mult
 assert dm>de and nm+ne<0
 return dict(den_lo=str(dm-de),den_hi=str(dm+de),num_lo=str(nm-ne),num_hi=str(nm+ne),upper=str((nm+ne)/(64*(dm+de))),lower_trial=str((nm-ne)/(64*(dm-de))),upper_decimal=orig.frac_ceil_dec((nm+ne)/(64*(dm+de)),8))
out=dict(raw_upper=str(bound),upper_decimal=orig.frac_ceil_dec(bound,8),weights=list(map(str,w)),pairs=pairs,exact=enclosure(),inflated2=enclosure(2),inflated16=enclosure(16),seconds=time.time()-t,rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
assert F(out['exact']['upper'])==bound
print(json.dumps(out,indent=2),flush=True);open('replay_upper.json','w').write(json.dumps(out,indent=2)+'\n')
