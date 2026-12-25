
import numpy as np,json
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh
from itertools import combinations
def mats(tris,signs):
 n=max(max(t) for t in tris)+1
 basis=[x for x in range(1<<n) if x.bit_count()==n//2];idx={x:i for i,x in enumerate(basis)};d=len(basis)
 H=np.zeros((d,d),dtype=np.int8);A=np.zeros_like(H)
 def swap(x,a,b):return x^((1<<a)|(1<<b)) if ((x>>a)&1)!=((x>>b)&1) else x
 for t,sg in zip(tris,signs):
  a,b,c=t
  for i,x in enumerate(basis):
   H[i,i]-=3
   for j,k in combinations(t,2):H[idx[swap(x,j,k)],i]+=2
   y=swap(swap(x,b,c),a,b);z=swap(swap(x,a,b),b,c)
   A[idx[y],i]+=sg;A[idx[z],i]-=sg
 return H,A
shapes={
'bow':[(0,1,2),(0,3,4)],
'path3':[(0,1,2),(0,3,4),(3,5,6)],
'path4':[(0,1,2),(0,3,4),(3,5,6),(5,7,8)],
'star4':[(0,1,2),(0,3,4),(1,5,6),(2,7,8)],
'path5':[(0,1,2),(0,3,4),(3,5,6),(5,7,8),(7,9,10)],
'tree5':[(0,1,2),(0,3,4),(1,5,6),(2,7,8),(3,9,10)]
}
U=-.4339677;out={}
for name,tris in shapes.items():
 nt=len(tris);N=max(max(t) for t in tris)+1
 # bipartite sign from triangle adjacency
 stag=[1]
 for t in tris[1:]:
  parent=next(i for i,p in enumerate(tris[:len(stag)]) if set(p)&set(t))
  stag.append(-stag[parent])
 rows=[]
 for sg in [[1]*nt,stag]:
    H,A=mats(tris,sg)
    H=csr_matrix(H/4);A=1j*csr_matrix(A,dtype=complex)
    norm=eigsh(A,k=1,which='LA',return_eigenvectors=False)[0]/nt
    best=(1e9,None,None)
    for lam in [.1,.2,.3,.5,.75,1,1.5,2,3,4,5,8,12,20]:
        b=eigsh(H-lam*A,k=1,which='SA',return_eigenvectors=False,tol=1e-10)[0]
        val=(nt*1.5*U-b)/(nt*lam)
        best=min(best,(val,lam,b))
    rows.append([sg,norm,best])
 out[name]=rows
print(json.dumps(out))
