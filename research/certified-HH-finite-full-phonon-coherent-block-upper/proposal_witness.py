import numpy as np
from itertools import combinations,product
from math import factorial,comb,sqrt,exp
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
def comps(m,K):
 if m==1:
  for k in range(K+1):yield (k,)
 else:
  for k in range(K+1):
   for s in comps(m-1,K-k):yield (k,)+s
def build(L,U,w,g,K):
 A=g/w
 Es=[sum(1<<i for i in x)+sum(1<<(L+j)for j in y) for x in combinations(range(L),L//2)for y in combinations(range(L),L//2)]
 edi={v:i for i,v in enumerate(Es)}
 ps=list(comps(L,K));pid={p:i for i,p in enumerate(ps)}
 N=len(ps);dim=N*len(Es)
 P=[np.empty((K+1,K+1)) for _ in range(2)]
 for sign in [1,-1]:
  M=P[sign==-1]
  for p in range(K+1):
   for q in range(K+1):
    M[p,q]=exp(-A*A/2)*sum(comb(q,k)*(-sign*A)**k/factorial(p-q+k)*(sign*A)**(p-q+k) for k in range(max(0,q-p),q+1))*sqrt(factorial(p)/factorial(q))
 rr=[];cc=[];vv=[]
 for ei,e in enumerate(Es):
  diag=U*sum((e>>i&1)*(e>>(L+i)&1)for i in range(L))-g*g/w*sum(((e>>i&1)+(e>>(L+i)&1))**2 for i in range(L))
  for j,p in enumerate(ps):rr.append(ei*N+j);cc.append(ei*N+j);vv.append(diag+w*sum(p))
 for b in range(L-1):
  u,v=b,b+1
  # same spectator phonons, possible pair p' totals <=K
  trans=[]
  for j,p in enumerate(ps):
   budget=K-sum(p)-0+p[u]+p[v]
   for x in range(budget+1):
    for y in range(budget-x+1):
     q=list(p);q[u]=x;q[v]=y;dest=pid[tuple(q)]
     trans.append((j,dest,P[0][x,p[u]]*P[1][y,p[v]],P[1][x,p[u]]*P[0][y,p[v]]))
  for eix,e in enumerate(Es):
   for s in range(2):
    # one orientation, hermitian completion
    i=s*L+u;j=s*L+v
    if (e>>j&1) and not (e>>i&1):
     f=e^(1<<i)^(1<<j);fi=edi[f]
     # nearest ordered within spin, sign +.
     for p,q,h,hrev in trans:
      rr.extend([fi*N+q,eix*N+p]);cc.extend([eix*N+p,fi*N+q]);vv.extend([-h,-h])
 H=coo_matrix((vv,(rr,cc)),shape=(dim,dim)).tocsr()
 z,q=eigsh(H,k=1,which='SA',tol=1e-10)
 print('RES',L,U,w,g,K,dim,z[0]/L,flush=True)
 return z[0]/L,q[:,0],Es,ps
import hashlib,base64,zlib,json
out=[]
for L,K in [(2,12),(6,4)]:
 E,q,Es,ps=build(L,1,5,4,K)
 norm=np.array([sqrt(np.prod([factorial(k)for k in p]))for p in ps])
 v=np.rint(q.reshape((len(Es),len(ps)))/norm[None,:]*2**30).astype('<i4').ravel()
 data=v.tobytes();out.append(dict(L=L,K=K,E=E,n=len(v),sha=hashlib.sha256(data).hexdigest(),armor=base64.b64encode(zlib.compress(data,9)).decode()))
print(json.dumps(out,separators=(',',':')))
