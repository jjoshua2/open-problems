import numpy as np
from itertools import product
def geometry(L,M,kind):
 if kind=='hex':
  n=12;key=lambda x,y:((4*x+2*y)%12,(-2*x+2*y)%12)
 else:
  n=L*M;key=lambda x,y:(x%L,y%M)
 reps={key(x,y):(x,y)for x,y in product(range(n),repeat=2)}
 assert len(reps)==n
 X=sorted(reps);ix={s:i for i,s in enumerate(X)}
 bonds=[]
 for i,k in enumerate(X):
  x,y=reps[k]
  for col,(dx,dy) in enumerate(((1,0),(0,1),(0,0))):
   j=ix[key(x-dx,y-dy)]
   bonds.append((i,j,col))
 assert len(set((i,j)for i,j,c in bonds))==3*n
 # tree gauge fix spanning connected 2n graph
 parent=list(range(2*n))
 def root(i):
  while i!=parent[i]:i=parent[i]
  return i
 tree=[];extra=[]
 for i,j,c in bonds:
  a,b=root(i),root(n+j)
  if a!=b:parent[a]=b;tree.append((i,j,c))
  else:extra.append((i,j,c))
 assert len(tree)==2*n-1 and len(extra)==n+1
 # plaquette cycle: A(x,y)->B(x-1,y)->A(x-1,y+1)->B(x-1,y+1)->A(x,y+1)->B(x,y)-> A(x,y)
 pla=[]
 # use 6-step distinct cycles from graph; short winding loops in 3x4 need explicit hex coordinates.
 for k in X:
  x,y=reps[k]
  a=[ix[key(x,y)],ix[key(x-1,y+1)],ix[key(x,y+1)]]
  b=[ix[key(x-1,y)],ix[key(x-1,y+1)],ix[key(x,y)]]
  edges=[(a[t],b[t])for t in range(3)]+[(a[(t+1)%3],b[t])for t in range(3)]
  # actual chosen displacement: A(x-1,y+1) -> B(x-1,y) yes.
  assert len(set(a))==len(set(b))==3 and all((i,j)in set((u,v)for u,v,c in bonds)for i,j in edges)
  pla.append(edges)
 # local D ordering, gauge pair orientation A then B, c final pairs A_i B_i.
 order=[4*i+c for i,j,c in bonds for _ in (0,)] # build actual permutation separately
 order=[k for i,j,c in bonds for k in (4*i+c,4*(n+j)+c)]+[k for i in range(n) for k in (4*i+3,4*(n+i)+3)]
 assert sorted(order)==list(range(8*n))
 sign=(-1)**sum(a>b for t,a in enumerate(order)for b in order[t+1:])
 return n,bonds,tree,extra,pla,sign
def screen(L,M,kind):
 n,bonds,tree,extra,pla,sgn=geometry(L,M,kind);best=[];M0=np.zeros((n,n),dtype=np.int64)
 for i,j,c in bonds:M0[i,j]=1
 other=0.; allbest=0.; physbest=0.; zero=[]
 for start in range(0,1<<len(extra),512):
  masks=np.arange(start,min(start+512,1<<len(extra)),dtype=np.int64)
  B=np.repeat(M0[None,:,:],len(masks),axis=0)
  for k,(i,j,c)in enumerate(extra):B[:,i,j]=1-2*((masks>>k)&1)
  u,s,v=np.linalg.svd(B.astype(float));tr=s.sum(axis=1);det=np.linalg.det(B.astype(float))
  target=sgn*np.prod(B[:,tuple(i for i,j,c in bonds),tuple(j for i,j,c in bonds)],axis=1)
  # for K<0, H = +u i cA cB. physical product c-pairs must equal target.
  parity=(-1)**n*np.sign(det)
  phys=tr-np.where((det!=0)&(parity!=target),2*s[:,-1],0)
  flux=np.array([np.prod(B[:,tuple(i for i,j in E),tuple(j for i,j in E)],axis=1)for E in pla]).T
  vcount=np.sum(flux<0,axis=1)
  if np.any(vcount):other=max(other,max(tr[vcount>0]))
  allbest=max(allbest,max(tr));physbest=max(physbest,max(phys))
  for k in range(len(masks)):
   if vcount[k]==0:zero.append((int(masks[k]),float(tr[k]),float(phys[k]),float(det[k]),int(target[k]),float(s[k,-1])))
 print(kind,L,M,"n",n,"gauge",1<<len(extra),"all",allbest,"physical",physbest,"vortex",other,"zero",zero,flush=True)
for l,m,k in [(3,4,'rect'),(4,4,'rect'),(2,2,'hex')]:screen(l,m,k)
