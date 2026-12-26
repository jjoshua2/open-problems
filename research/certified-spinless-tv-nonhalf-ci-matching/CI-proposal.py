import numpy as np,itertools as it,json
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from collections import defaultdict
from fractions import Fraction as F
L=6;N=36;NF=13
ks=list(it.product(range(L),repeat=2));cos=[2,1,-1,-2,-1,1]
def vb(i,j):a,b=ks[i];c,d=ks[j];return cos[(a-c)%L]+cos[(b-d)%L]
eps=[-cos[x]-cos[y]for x,y in ks];occ=[i for i in range(N)if eps[i]<0];assert len(occ)==NF
base=sum(1<<i for i in occ);full=(1<<N)-1
def ptotal(i,j):a,b=ks[i];c,d=ks[j];return ((a+c)%L,(b+d)%L)
pairs=defaultdict(list)
for i,j in it.combinations(range(N),2):pairs[ptotal(i,j)].append((i,j))
def signhop(s,from0,from1,to0,to1):
 t=s;sg=1
 for i in (from0,from1,to1,to0):
  sg*=(-1)**((t&((1<<i)-1)).bit_count());t^=1<<i
 return t,sg
def conn(s):
 o=[i for i in range(N)if s>>i&1]
 for i,j in it.combinations(o,2):
  for a,b in pairs[ptotal(i,j)]:
   if (s>>a&1)or(s>>b&1):continue
   x=vb(a,i)-vb(a,j)
   if x:
    t,sg=signhop(s,i,j,a,b)
    yield t,x*sg
def diagonal(s):
 o=[i for i in range(N)if s>>i&1]
 return sum(eps[i]for i in o)*N,sum(4-vb(i,j)for i,j in it.combinations(o,2))
def matrices(basis):
 ix={s:i for i,s in enumerate(basis)};r=[];c=[];v=[];K=[]
 for j,s in enumerate(basis):
  k,d=diagonal(s);K.append(k);r.append(j);c.append(j);v.append(d)
  for t,x in conn(s):
   if t in ix:r.append(ix[t]);c.append(j);v.append(x)
 I=coo_matrix((v,(r,c)),shape=(len(basis),len(basis))).tocsr();assert (I-I.T).nnz==0
 return np.array(K),I,ix
basis=sorted(set([base]+[t for t,x in conn(base)]));print('N initial',len(basis),flush=True)
def solve(V,basis):
 K,I,ix=matrices(basis);A=I*float(V);A.setdiag(A.diagonal()+K)
 e,x=eigsh(A,k=1,which='SA',tol=1e-11);v=x[:,0]
 return e[0]/N/N,v,K,I,ix
res=[]
for V in map(F,['1/100','1/10','1','10']):
 e,v,K,I,ix=solve(V,basis);print('INITIAL',V,e,flush=True)
 if V==1:
  residual=defaultdict(float)
  for s,c in zip(basis,v):
   for t,x in conn(s):
    if t not in ix:residual[t]+=float(V)*x*c
  adds=sorted(residual,key=lambda t:-abs(residual[t]))[:800];B=sorted(basis+adds);e,v,K,I,ix=solve(V,B)
  print('EXTENDED',V,len(B),e,flush=True)
 else:B=basis
 w=np.rint(v*10**8).astype(np.int64);norm=sum(int(c)**2 for c in w)
 T=sum(int(a)**2*int(k)for a,k in zip(w,K));co=I.tocoo();D=sum(int(x)*int(w[i])*int(w[j])for i,j,x in zip(co.row,co.col,co.data))
 E=(F(T)+V*D)/(N*N*norm)
 res.append(dict(V=str(V),basis=B,q=w.tolist(),norm=str(norm),Kscaled=str(T),Iscaled=str(D),U=str(E)))
 print('EXACT',V,float(E),flush=True)
print('ROWS',json.dumps(res,separators=(',',':')))
