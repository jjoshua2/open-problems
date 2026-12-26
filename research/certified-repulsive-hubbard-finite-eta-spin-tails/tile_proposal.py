import numpy as np, scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from itertools import combinations
from hashlib import sha256
from fractions import Fraction as F
import zlib,base64,json,struct
rows=[]
E=[(i,i+1)for i in range(8)if i%4<3]+[(i,i+4)for i in range(4)]
for p in (1,2,3,4):
 w=[sum(1<<i for i in c)for c in combinations(range(8),p)];m=len(w);idx={v:i for i,v in enumerate(w)}
 X=[];Y=[];V=[]
 for i,a in enumerate(w):
  for l,h in E:
   if ((a>>l)^(a>>h))&1:
    b=a^(1<<l)^(1<<h);X.append(i);Y.append(idx[b]);V.append(-(-1)**((a&(((1<<h)-1)^((1<<(l+1))-1))).bit_count()))
 K=sp.coo_matrix((V,(X,Y)),shape=(m,m)).tocsr()
 A=sp.kron(K,sp.eye(m))+sp.kron(sp.eye(m),K)
 ds=np.array([(a&b).bit_count() for a in w for b in w])
 for u in (2,4,6,8):
  en,vec=eigsh(A+sp.diags(u*ds),k=1,which='SA',v0=np.random.default_rng(4321+p).normal(size=m*m),tol=1e-11)
  q=np.rint(vec[:,0]*1e6).astype('<i4'); raw=q.tobytes();q=list(map(int,q))
  norm=sum(v*v for v in q);num=u*sum(int(d)*v*v for d,v in zip(ds,q))
  for i,a in enumerate(w):
   for j,b in enumerate(w):
    v=q[i*m+j]
    for l,h in E:
     mask=((1<<h)-1)^((1<<(l+1))-1)
     if a>>l&1 and not(a>>h&1):num-=2*(-1)**((a&mask).bit_count())*v*q[idx[a^(1<<l)^(1<<h)]*m+j]
     if b>>l&1 and not(b>>h&1):num-=2*(-1)**((b&mask).bit_count())*v*q[i*m+idx[b^(1<<l)^(1<<h)]]
  rows.append(dict(p=p,u=u,norm=norm,num=num,energy=str(F(num,norm)),sha256=sha256(raw).hexdigest(),armor=base64.b64encode(zlib.compress(raw,9)).decode()))
  print("energy",p,u,float(F(num,norm)),flush=True)
print("ROWS",json.dumps(rows,separators=(',',':')))
