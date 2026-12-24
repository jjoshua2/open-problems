"""Exact particle-hole symmetry equalities at half filling on even square PBC.
The transformation c_(r,sigma)->(-1)^(x+y)c^dag_(r,sigma) preserves H in N=V sector.
Average an energy eigenstate with its PH image (also within fixed equal spin populations).
"""
import numpy as np

def rows(lat):
 assert lat.L%2==0
 V,m,nn=lat.V,lat.m,lat.nn;mx=m+nn;Q=int(lat.f(lat.L//2,lat.L//2));a=lat.a;out=[];seen=set()
 def add(entries,rhs):
  z={}
  for i,c in entries:z[int(i)]=z.get(int(i),0)+int(c)
  z={i:v for i,v in z.items() if v}
  if not z:assert rhs==0;return
  sign=1 if z[min(z)]>0 else -1;key=(tuple(sorted((i,sign*c) for i,c in z.items())),sign*rhs)
  if key in seen:return
  seen.add(key);x=np.zeros(mx,np.int64)
  for i,c in key[0]:x[i]=c
  out.append((x,key[1]))
 # n_k + n_(Q-k) = 1, all momentum stars.
 for k in lat.reps:add([(m+lat.nidx[k],1),(m+lat.nidx[lat.sub[Q,k]],1)],1)
 # W(K;k,k') = W(-K;Q-k',Q-k) + delta_(k,k')*(1-n_(Q-k)-n_(Q-K+k)).
 # Include all diagonal and one-momentum-step off-diagonal entries, deduplicated by exact row symmetry.
 nnshift=[int(lat.f(1,0)),int(lat.f(-1,0)),int(lat.f(0,1)),int(lat.f(0,-1))]
 for K in lat.reps:
  for k in a:
   for kp in [int(k)]+[int(lat.add[k,d]) for d in nnshift]:
    i=int(lat.idx[K,k,kp]);j=int(lat.idx[lat.sub[0,K],lat.sub[Q,kp],lat.sub[Q,k]])
    z=[(i,1),(j,-1)];rhs=int(k==kp)
    if rhs:z += [(m+lat.nidx[lat.sub[Q,k]],1),(m+lat.nidx[lat.sub[Q,lat.sub[K,k]]],1)]
    add(z,rhs)
 return out

def extend(model):
 assert model.N==model.lat.V and model.lat.L%2==0
 ph=rows(model.lat);mx=model.mx;nx=model.nx;n=len(ph)
 model.Ex=np.r_[model.Ex,np.array([x for x,r in ph],float)]
 model.f=np.r_[model.f[:nx],np.array([r for x,r in ph],float),model.f[nx:]]
 r,v,c=model.Ez;r=r.copy();r[r>=nx]+=n;model.Ez=(r,v,c)
 model.nx+=n;model.link=slice(model.lat.nn+1,model.nx)
 model.ph=ph
 return model
