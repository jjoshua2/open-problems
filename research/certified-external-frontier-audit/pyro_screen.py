"""Screen rescaling of externally attributed local dual components. Floating screens only."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
from pathlib import Path
import runpy, inspect
import numpy as np
from scipy.linalg import eigh
from scipy.sparse.linalg import eigsh, LinearOperator
from scipy.optimize import minimize
p=Path('../qmbl_external_pyro333166/run.py').resolve(); m=runpy.run_path(str(p))
s=inspect.getsource(m['witness']).replace('out = [[], []]','out = [[], [], [], []]').replace('out[0].append(A + transfer + diff + 2 * avg(C))\n        out[1].append(-transfer)','out[0].append(A)\n        out[1].append(transfer)\n        out[2].append(diff)\n        out[3].append(2*avg(C))').split('    errors = []')[0]+'    return out\n'
exec(s,m);parts=m['witness'](); DEN=m['DEN']
print('all component max:',[max(np.max(abs(a)) for a in part) for part in parts],flush=True)
# Build projected symmetric matrix for each component as a dense float64. Exact original source used for definitive proof; this is only a screen.
def matrices(n, locals):
 x=m['bits'](n,n//2);lookup=np.zeros(1<<n,np.int32);lookup[x]=np.arange(len(x));maps=[]
 for p in m['orders'](n):
  y=sum((x>>j&1)<<i for i,j in enumerate(p));low=y%1024;a=np.arange(1024);repl=sum((a>>i&1)<<j for i,j in enumerate(p[:10]));maps.append((x^repl[low],low,repl))
 counts=np.array([i.bit_count() for i in range(1024)])
 for ix,cols,vals in m['sectors'](n,x):
  dim=len(ix); mats=[np.zeros((dim,dim)) for _ in locals]
  G=np.zeros((dim,dim));
  for col,val in zip(cols,vals):G[np.arange(dim),col[ix]]+=val[ix]
  assert np.array_equal(G,G.T)
  for rest,low,repl in maps:
   k=counts[low[ix]]
   for i in range(1,10):
    z=np.flatnonzero(k==i)
    if not len(z):continue
    b=m['bits'](10,i);y=lookup[rest[ix[z],None]+repl[b]]
    for A,local in zip(mats,locals):
     W=local[i][b.searchsorted(low[ix[z]])].astype(float)/DEN/6
     for col,val in zip(cols,vals):
      for j in range(0,len(z),192):
       w=slice(j,j+192);C=col[y[w]]+dim*np.arange(len(z[w]))[:,None]
       A[z[w]]+=np.bincount(C.ravel(),(W[w]*val[y[w]]).ravel(),minlength=dim*len(z[w])).reshape(-1,dim)
  assert all(np.max(abs(A-A.T))<1e-11 for A in mats)
  yield dim,G,mats
# Evaluate baseline low eigenspace, sensitivities and small subspace-surrogate. Keep only k=8 vectors from each sector.
res={}
for n,local in [(16,[[ -x for x in parts[1]]]),(18,parts)]:
 res[n]=[]
 for j,(dim,G,mats) in enumerate(matrices(n,local)):
  A=sum(mats);k=min(8,dim)
  e,V=eigh(A,G,subset_by_index=(0,k-1),driver='gvx',check_finite=False)
  T=np.stack([V.T@a@V for a in mats]);res[n].append(T)
  print('sector',n,j,dim,'eig',e[:3], 'grad',T[:,0,0],flush=True)
  del A,G,mats,V
# Star scales B; crown H + v1 B + v2 D + v3 comm. Lower = 1/2(sum min). Limited subspace yields optimistic model.
np.savez('rescale_small_subspaces.npz',**{f'n{n}_{i}':v for n,L in res.items() for i,v in enumerate(L)})
def f(p):
 star=min(np.linalg.eigvalsh(p[0]*t[0])[0] for t in res[16]);crown=min(np.linalg.eigvalsh(np.einsum('k,kij->ij',[1,*p],t))[0] for t in res[18]);return (star+crown)/2
print('screen baseline',f([1,1,1]),flush=True)
r=minimize(lambda x:-f(x),np.ones(3),method='Nelder-Mead',options={'maxiter':300,'xatol':1e-8,'fatol':1e-10});print('screen opt',r.x,f(r.x),r.success,flush=True)
