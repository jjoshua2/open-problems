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
F,_=obcs2.fbcs(L,L,False,d=0.4)
psi=np.zeros(DD)
for k in range(DD):
  sign,ld=np.linalg.slogdet(np.asarray(F)[np.ix_(ups[k],dns[k])])
  psi[k]=np.exp(ld)
psi=np.abs(psi)*marsh
def energy(v):
  return float(v@(H@v)/(v@v)/N)
print('base', energy(psi))
Hpsi=H@psi
# Lanczos: psi1 = H psi - <E> psi, optimize alpha in psi + a psi1
E=float(psi@Hpsi/(psi@psi))
for a in np.linspace(-0.4,0.2,13):
  v=psi + a*(Hpsi - E*psi)
  print(f'a {a:.3f} E {energy(v):.8f}')
