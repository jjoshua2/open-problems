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
B=[sum(1<<i for i in p)for p in combinations(range(N),NF)if all(sum(ks[i][a]for i in p)%L==0 for a in (0,1))]
idx={x:i for i,x in enumerate(B)};K=np.array([sum(ep[i]for i in range(N)if x>>i&1)for x in B],dtype=np.int64);W=np.zeros((len(B),len(B)),dtype=np.int64)
for j,x in enumerate(B):
 for y,z in Wcol(x).items():
  if z:W[idx[y],j]=z
assert np.array_equal(W,W.T);print('dim',len(B),'min/max free',K.min(),K.max(),'Q gap',sorted(K)[1])
col=Wcol(s);hist=Counter()
for y,z in col.items():
 if y!=s and z:hist[sum(ep[i]for i in range(N)if y>>i&1)+12]+=z*z
D=F(col[s],N);var=F(sum(hist.values()),N*N);print('D,var,hist',D,var,hist)
for V in [F('.01'),F('.1'),F(1),F(10)]:
 H=np.diag(K)+float(V)/N*W;eval,Q=np.linalg.eigh(H)
 q=np.rint(Q[:,0]*10**9).astype(np.int64);qi=list(map(int,q));norm=sum(x*x for x in qi)
 kr=sum(int(k)*x*x for k,x in zip(K,qi));wr=sum(x*y*int(W[i,j])for i,x in enumerate(qi)for j,y in enumerate(qi)if W[i,j]);U=F(kr,norm)+V*F(wr,N*norm)
 print(V,'U total',float(U),'ground second in mom0',eval[:3])
 E0=-12+V*D;g=-10-U
 if g>0:
  S=sum(F(n,N*N)/(F(-12+d)-U) for d,n in hist.items())
  lb=E0-V*V*S;fid=1/(1+V*V*S/(g+2))
  print('weighted lower',float(lb/N),'fidelity',float(fid),'gap',float(g))
