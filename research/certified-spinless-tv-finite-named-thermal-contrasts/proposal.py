import numpy as np,scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from itertools import combinations
from fractions import Fraction as F
import json,struct,base64,zlib,hashlib
N=16;k=N//2
W=sorted(sum(1<<i for i in x)for x in combinations(range(N),k));ix={p:i for i,p in enumerate(W)};sz=len(W)
r=[];c=[];data=[];diag=[]
for i,p in enumerate(W):
 diag.append(sum((2*(p>>j&1)-1)*(2*(p>>(j+1)&1)-1)for j in range(N-1)))
 for j in range(N-1):
  if (p>>j&1)!=(p>>(j+1)&1):
   r.append(ix[p^(3<<j)]);c.append(i);data.append(-4)
K=sp.csr_matrix((data,(r,c)),shape=(sz,sz),dtype=np.float64)
out=[]
for V in [1,2,4]:
 H=K+sp.diags(V*np.asarray(diag));ev,v=eigsh(H,k=1,which='SA',v0=np.ones(sz),tol=1e-12)
 w=v[:,0];w=w+w[::-1]
 if sum(w)<0:w=-w
 q=np.rint(w/max(abs(w))*10**6).astype(np.int64);assert np.array_equal(q,q[::-1])
 nn=sum(int(x)**2 for x in q)
 raw=sum(int(q[i])**2*V*d for i,d in enumerate(diag))+sum(val*int(q[i])*int(q[j])for i,j,val in zip(r,c,data))
 # physical unshifted ring per site from centered product of two blocks.
 norm=nn;U=F(raw,4*N*nn)+F(V,4)
 half=q[:len(q)//2].astype('<i4').tobytes()
 out.append(dict(V=V,N=N,n=k,half=base64.b64encode(zlib.compress(half,9)).decode(),half_sha256=hashlib.sha256(half).hexdigest(),norm=norm,Hraw=raw,site=str(U)))
 print(V,float(U),flush=True)
print('FINAL',json.dumps(out,separators=(',',':')))
