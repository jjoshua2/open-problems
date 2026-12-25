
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

from itertools import product
U=-.4339677
tris=[(0,1,2),(0,3,4),(3,5,6),(5,7,8),(7,9,10)]
for s2,s3 in product([1,-1],repeat=2):
 sg=[1,1,s2,s3,1];H,A=mats(tris,sg);H=csr_matrix(H/4);A=1j*csr_matrix(A,dtype=complex)
 b=eigsh(H-A,k=1,which='SA',return_eigenvectors=False,tol=1e-11)[0]
 print('pattern',sg,'floor',b,'cap',1.5*U-b/5)
H,A1=mats([(0,1,2),(0,3,4)],[1,0]);_,A2=mats([(0,1,2),(0,3,4)],[0,1])
C=-(A1.astype(int)@A2.astype(int)+A2.astype(int)@A1.astype(int))/2
for sign in [1,-1]:
 vals=[]
 for lam in [.05,.1,.2,.3,.5,1,2,3,4,8]:
    b=np.linalg.eigvalsh(H/4-lam*sign*C)[0]
    vals.append(((3*U-b)/lam,lam,b))
 print('adj',sign,min(vals),np.linalg.eigvalsh(C)[[0,-1]])
