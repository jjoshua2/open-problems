import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from itertools import combinations
from fractions import Fraction as F
import json
N=8;coords=[(i,j)for i in range(2)for j in range(4)];ix={x:i for i,x in enumerate(coords)};E=[(i,ix[x+dx,y+dy])for i,(x,y)in enumerate(coords)for dx,dy in [(1,0),(0,1)]if(x+dx,y+dy)in ix]
def trial(u,p):
 # Separate spin ordering (first all up, then down) fixed sectors, exact hopping parity per species.
 W=[sum(1<<j for j in q)for q in combinations(range(N),p)];idx={s:i for i,s in enumerate(W)};n=len(W)
 R=[];C=[];A=[]
 for i,a in enumerate(W):
  for j,b in enumerate(W):
   k=i*n+j;R.append(k);C.append(k);A.append(u*(p-(a&b).bit_count()))
   for x,y in E:
    for m,l in [(x,y),(y,x)]:
     mask=((1<<max(m,l))-1)^((1<<(min(m,l)+1))-1)
     if (a>>m&1)and not(a>>l&1):
      aa=a^(1<<m)^(1<<l);R.append(idx[aa]*n+j);C.append(k);A.append(-(-1)**((a&mask).bit_count()))
     if (b>>m&1)and not(b>>l&1):
      bb=b^(1<<m)^(1<<l);R.append(i*n+idx[bb]);C.append(k);A.append(-(-1)**((b&mask).bit_count()))
 H=coo_matrix((A,(R,C)),shape=(n*n,n*n),dtype=np.int64).tocsr()
 val,v=eigsh(H.astype(float),k=1,which='SA',tol=1e-11,v0=np.linspace(1,2,n*n))
 q=np.rint(v[:,0]*10**6).astype(np.int64)
 assert np.max(np.abs(q))<10**6+1
 # exact int64 bound <= (max degree +maxdiag)*norm <2^63
 norm=sum(int(x)**2 for x in q);assert norm>0 and (u*p+4*len(E))*norm<2**63
 num=sum(int(x)*int(y)for x,y in zip(q,H@q))
 import base64,zlib,hashlib
 raw=q.astype('<i4').tobytes();armor=base64.b64encode(zlib.compress(raw)).decode()
 return dict(u=u,p=p,norm=norm,num=num,E=str(F(num,norm)),site=str(F(num,8*norm)),sha256=hashlib.sha256(raw).hexdigest(),armor=armor)
R=[trial(u,p)for u in [4,8]for p in [3,4]]
print('ROWS',json.dumps(R,separators=(',',':')))
for r in R:print(r['u'],r['p'],float(F(r['site'])))
