import numpy as np
from itertools import product, combinations
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from math import comb

def build(k):
 ss=[1]*4+[3]*k+[1]*(4-k)
 basis=[ns for ns in product(*(range(s+1) for s in ss)) if 2*sum(ns)==sum(ss)];ix={s:i for i,s in enumerate(basis)}
 parts=[]
 for bonds in [[(i,j) for i,j in combinations(range(4),2)],[(i,4+i) for i in range(4)]]:
  row=[];col=[];data=[]
  for c,ns in enumerate(basis):
   for i,j in bonds:
    row.append(c);col.append(c);data.append((2*ns[i]-ss[i])*(2*ns[j]-ss[j])/4)
    for a,b in [(i,j),(j,i)]:
     if ns[a]<ss[a] and ns[b]>0:
      ms=list(ns);ms[a]+=1;ms[b]-=1
      row.append(ix[tuple(ms)]);col.append(c);data.append(np.sqrt((ss[a]-ns[a])*(ns[a]+1)*ns[b]*(ss[b]-ns[b]+1))/2)
  A=coo_matrix((data,(row,col)),shape=(len(basis),len(basis))).tocsr();parts.append(A)
 return parts
m=[build(k) for k in range(5)]
for w in np.linspace(1.0,6,51):
 es=[eigsh(w*A+B,k=1,which='SA',tol=1e-10,return_eigenvectors=False)[0]-3+1.5*k for k,(A,B) in enumerate(m)]
 print(f'{w:.4f}',min(es)/(2*(w+4)),np.argmin(es),es,flush=True)
