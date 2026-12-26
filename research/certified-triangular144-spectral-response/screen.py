import numpy as np,itertools
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
NN={(1,0),(0,1),(1,-1),(-1,0),(0,-1),(-1,1)}
NNN={(1,1),(2,-1),(1,-2),(-1,-1),(-2,1),(-1,2)}
shapes={
 'star7':[(0,0)]+sorted(NN),
 '3x3':list(itertools.product(range(3),repeat=2)),
 '4x3':list(itertools.product(range(4),range(3))),
 '4x4':list(itertools.product(range(4),repeat=2)),
 'hex12':[(x,y)for x in range(-2,3) for y in range(-2,3) if max(abs(x),abs(y),abs(x+y))<=2 and (x,y)!=(0,0)][:12],
}
def matrices(P):
 n=len(P);k=n//2;s=[sum(1<<i for i in p) for p in itertools.combinations(range(n),k)];idx={x:i for i,x in enumerate(s)}
 mats=[];N=[]
 for D in [NN,NNN]:
  e=[(i,j)for i,p in enumerate(P)for j,q in enumerate(P)if i<j and(tuple(q[k]-p[k]for k in range(2)))in D];N.append(len(e))
  r=[];c=[];v=[]
  for a,x in enumerate(s):
   d=0
   for i,j in e:
    p,q=(1-2*(x>>i&1),1-2*(x>>j&1));d+=p*q
    if p!=q:r.append(idx[x^(1<<i)^(1<<j)]);c.append(a);v.append(2)
   r.append(a);c.append(a);v.append(d)
  mats.append(coo_matrix((np.array(v,float)/4,(r,c)),shape=(len(s),)*2).tocsr())
 return [M*3/c for M,c in zip(mats,N)],N
for name,P in shapes.items():
 if name=='hex12':continue
 (a,b),e=matrices(P)
 print(name,len(P),e,flush=True)
 for j in [.25,.375,.5,.625,.75,1.0]:
  l=eigsh(a+j*b,k=1,which='SA',return_eigenvectors=False,tol=1e-8)[0]
  e2=(l+.479631)/(j-.125)
  print(j,round(l,6),round(e2,6),flush=True)
