from itertools import product,combinations
from fractions import Fraction as F
from collections import defaultdict,Counter
import numpy as np
L=4;N=L*L;NF=5;ks=list(product(range(L),repeat=2));ix={k:i for i,k in enumerate(ks)};c=[2,0,-2,0]
ep=[-c[x]-c[y]for x,y in ks];occ=[i for i,x in enumerate(ep)if x<0];s=sum(1<<i for i in occ)
print('free',occ,sum(ep[i]for i in occ),tuple(sum(ks[i][a]for i in occ)%L for a in (0,1)))
def op(s,i,create):
 if bool(s>>i&1)==create:return None
 return s^(1<<i),(-1)**((s&((1<<i)-1)).bit_count())
def Wcol(s):
 col=defaultdict(int);o=[i for i in range(N)if s>>i&1]
 for i,j in combinations(o,2):
  x,sg=op(s,i,False);x,t=op(x,j,False);sg*=t
  for u,v in ks:
   a,b=ix[((ks[i][0]+u)%L,(ks[i][1]+v)%L)],ix[((ks[j][0]-u)%L,(ks[j][1]-v)%L)]
   z=op(x,b,True)
   if z is None:continue
   y,t=z;z=op(y,a,True)
   if z is None:continue
   y,tt=z;col[y]+=sg*t*tt*(c[u]+c[v])
 return col
B={k:[]for k in ks}
for p in combinations(range(N),NF):
 k=tuple(sum(ks[i][a]for i in p)%L for a in (0,1));B[k].append(sum(1<<i for i in p))
for V in [1,10]:
 out=[]
 for k,st in B.items():
  idx={x:i for i,x in enumerate(st)};K=np.array([sum(ep[i]for i in range(N)if x>>i&1)for x in st]);W=np.zeros((len(st),len(st)))
  for j,x in enumerate(st):
   for y,z in Wcol(x).items():
    if z:W[idx[y],j]=z
  H=np.diag(K)+V/N*W;E=np.linalg.eigvalsh(H);out.extend((float(E[i]),k,i)for i in range(min(2,len(E))))
 print(V,sorted(out)[:8])
