import numpy as np, sys
from scipy.sparse import csr_matrix
sys.path.insert(0,'/workspace/x_j1j2_open144_p400/work/research/x-j1j2-open144-p400/code')
import obcs2
L=4; N=16
Bb=[]
for x in range(L):
  for y in range(L):
    i=x*L+y
    if x+1<L: Bb.append((i,(x+1)*L+y))
    if y+1<L: Bb.append((i,x*L+y+1))
states=[s for s in range(1<<N) if bin(s).count('1')==N//2]
idx={s:k for k,s in enumerate(states)}
DD=len(states)
rows,cols,vals=[],[],[]
for k,s in enumerate(states):
  dg=0.0
  for i,j in Bb:
    si=1 if s>>i&1 else -1; sj=1 if s>>j&1 else -1
    dg+=0.25*si*sj
    if si!=sj:
      rows.append(idx[s^(1<<i)^(1<<j)]); cols.append(k); vals.append(0.5)
  rows.append(k); cols.append(k); vals.append(dg)
H=csr_matrix((vals,(rows,cols)),shape=(DD,DD))
ups=[[i for i in range(N) if s>>i&1] for s in states]
dns=[[i for i in range(N) if not (s>>i&1)] for s in states]
marsh=np.array([-1 if (sum(1 for i in range(N) if ((i//L+i%L)&1)==0 and not (s>>i&1))&1) else 1 for s in states],float)
spins=np.array([[1.0 if s>>i&1 else -1.0 for i in range(N)] for s in states])
def energy(psi):
  return float(psi@(H@psi)/(psi@psi)/N)
for d in [0.2,0.4,0.8]:
  F,_=obcs2.fbcs(L,L,False,d=d)
  psi=np.zeros(DD)
  for k in range(DD):
    sign,ld=np.linalg.slogdet(np.asarray(F)[np.ix_(ups[k],dns[k])])
    psi[k]=np.exp(ld)
  psi=np.abs(psi)*marsh
  base=energy(psi)
  best=(base,0.0,0.0)
  nn=np.zeros(DD); nnn=np.zeros(DD)
  for k in range(DD):
    s=spins[k]
    for i in range(N):
      for j in range(i+1,N):
        dx=abs(i//L-j//L); dy=abs(i%L-j%L); d2=dx*dx+dy*dy
        if d2==1: nn[k]+=s[i]*s[j]
        elif d2==2: nnn[k]+=s[i]*s[j]
  for v1 in np.linspace(-0.2,0.8,21):
    for v2 in np.linspace(-0.2,0.5,15):
      e=energy(psi*np.exp(v1*nn+v2*nnn))
      if e<best[0]: best=(e,float(v1),float(v2))
  print('d',d,'bare',base,'best',best, flush=True)
