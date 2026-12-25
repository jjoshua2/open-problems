import itertools,collections,numpy as np
from functools import lru_cache
D=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
def nb(v):
 x,y,i=v;out={(x,y,(i+1)%6),(x,y,(i-1)%6)}
 for k in (i,(i-1)%6):
  dx,dy=D[k];out|={(x+dx,y+dy,(k+3)%6),(x+dx,y+dy,(k+4)%6)}
 assert len(out)==6;return out
def canonical(shape):
 n=len(shape);sites=sorted(shape);adj=[{j for j,u in enumerate(sites)if u in nb(v)}for v in sites];ds=sorted(set(map(len,adj)));groups=[[i for i,v in enumerate(adj)if len(v)==d]for d in ds]
 # label by sorted degrees, exhaust every within-degree permutation.
 code=min(sum((perm[j] in adj[perm[i]])<<(i*n+j)for i in range(n)for j in range(i+1,n))for g in itertools.product(*(itertools.permutations(v)for v in groups))for perm in [sum(g,())])
 return n,code
shapes={frozenset({(0,0,0)})};classes={}
for n in range(1,7):
 for sh in shapes:
  k=canonical(sh)
  if k not in classes:classes[k]=sorted(sh)
 print(n,'rooted shapes',len(shapes),'classes',sum(k[0]==n for k in classes),flush=True)
 if n<6:shapes={s|{v}for s in shapes for x in s for v in nb(x)-s}
def mat(n,code,dim):
 digits=[d for d in itertools.product(range(dim),repeat=n)if sum(d)==(n*(dim-1))//2];idx={d:i for i,d in enumerate(digits)};H=np.zeros((len(digits),len(digits)),np.int64)
 bonds=[(i,j)for i in range(n)for j in range(i+1,n)if code>>(i*n+j)&1]
 for i,d in enumerate(digits):
  for a,b in bonds:
   H[i,i]+=(2*d[a]-1)*(2*d[b]-1)if dim==2 else(d[a]-1)*(d[b]-1)
   for delta in(-1,1):
    if 0<=d[a]+delta<dim and 0<=d[b]-delta<dim:
     w=list(d);w[a]+=delta;w[b]-=delta;H[idx[tuple(w)],i]+=2 if dim==2 else 1
 assert np.array_equal(H,H.T);return H
for dim in(2,3):
 best=[]
 for n,code in classes:
  H=mat(n,code,dim);e=np.linalg.eigvalsh(H.astype(float))[0]/n/(4 if dim==2 else 1)
  best.append((e,n,code,classes[n,code]))
 print('worst',dim,sorted(best)[:5],flush=True)
