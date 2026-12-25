from itertools import product,combinations
from math import comb,prod
import numpy as np
from scipy.sparse import coo_matrix,csr_matrix,eye
from scipy.linalg import eigvalsh,eigh
from scipy.optimize import minimize_scalar
from fractions import Fraction as F
U=F('-1.462948907');MU=4*(U+2)
B=[k for k in product(range(3),repeat=7)if sum(k)==7];n=len(B);idx={k:i for i,k in enumerate(B)};G=np.array([prod(comb(2,k)for k in ks)for ks in B],dtype=np.int64)
I=eye(n,dtype=np.int64,format='csr')
def cas(inds):
 rows=[];cols=[];v=[]
 for i,ks in enumerate(B):
  diag=sum(2 for p in inds)
  for p,q in combinations(inds,2):
   diag+=2*(ks[p]-1)*(ks[q]-1)
   for r,s in ((p,q),(q,p)):
    if ks[r]<2 and ks[s]>0:
     k=list(ks);k[r]+=1;k[s]-=1
     rows.append(idx[tuple(k)]);cols.append(i);v.append((ks[r]+1)*(3-ks[s]))
  rows.append(i);cols.append(i);v.append(diag)
 return coo_matrix((np.array(v,dtype=np.int64),(rows,cols)),shape=(n,n)).tocsr()
C=cas((0,1,2,3))+cas((0,4,5,6))
def project(T,s,last):
 N=I.copy();d=1
 for k in range(last+1):
  if k!=s:N=N@(T-k*(k+1)*I);d*=s*(s+1)-k*(k+1)
 return N,d
# all triple projections denominators same across subsets; no need outer triple decomposition.
Qs=[csr_matrix((n,n),dtype=np.int64)for _ in range(4)];den=[0]*4
for tetra in [(0,1,2,3),(0,4,5,6)]:
 for tri in combinations(tetra,3):
  T=cas(tri)
  for s in range(4):
   N,d=project(T,s,3);Qs[s]+=N;den[s]=4*d
g=np.sqrt(G.astype(float));Cs=C.toarray()*g[:,None]/g[None,:];P=[q.toarray()*g[:,None]/g[None,:]/d for q,d in zip(Qs,den)]
print('n',n)

for t in [0,.05,.1,.15,.2,.25,.3,.35,.4,.45,.5,.55,.6,.65,.7]:
 def muf(b):return (float(MU)+t*np.log(sum(d*np.exp(-b*j*(j+1))for j,d in enumerate([3,18,30,21,9]))))/(1-t*b)
 r=minimize_scalar(muf,bounds=(0,min(2,.95/max(t,.01))),method='bounded')
 b=round(r.x,3);mu=muf(b)
 def f(l):return eigvalsh(P[2]+l*Cs,subset_by_index=[0,0])[0]/2-l*mu
 o=minimize_scalar(lambda l:-f(l),bounds=(0,.04),method='bounded',options=dict(xatol=1e-7))
 l=round(o.x,6);m=2*(f(l)+l*mu);print('T',t,'b',b,'mu',mu,'lam',l,'m',m,'q2',f(l),flush=True)
