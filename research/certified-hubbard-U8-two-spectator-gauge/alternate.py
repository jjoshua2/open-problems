import itertools as it
from collections import defaultdict,Counter
import numpy as np
from scipy.sparse import coo_matrix,diags
from gauges_plaquette import build as oldbuild
from prior_cluster import basis,pos
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize
from fractions import Fraction as F
import json,time,sys
# D4 symmetrized orbit contrast: pair and spectator roles distinguished.
def image(p,x):
 a,b=p
 if x&1:a,b=b,a
 if x&2:a=-a
 if x&4:b=-b
 return a,b
def can(k,a,b,trans):
 out=[]
 for x in range(8):
  h=[image(pos[i],x) for i in a];z=[image(pos[i],x) for i in b];s=h+z
  t=(min(i for i,j in s),min(j for i,j in s)) if trans else (min(i for i,j in [image(p,x)for p in pos]),min(j for i,j in [image(p,x)for p in pos]))
  out.append((k,tuple(sorted((i-t[0],j-t[1]) for i,j in h)),tuple(sorted((i-t[0],j-t[1]) for i,j in z))))
 return min(out)
terms=[]
for k in ['Kzz','zzzz']:
 for h in it.combinations(range(9),2) if k=='Kzz' else [()]:
  if h and sum(abs(a-b)for a,b in zip(pos[h[0]],pos[h[1]]))!=1:continue
  for z in it.combinations([i for i in range(9)if i not in h],4-len(h)):
   p=[pos[i] for i in h+z]
   # compact support; 3x3; at most 2x3 or 3x2
   ext=[max(a)-min(a)for a in zip(*p)]
   if min(ext)>1:continue
   terms.append((k,h,z))
G=defaultdict(lambda:defaultdict(list))
for k,h,z in terms:G[can(k,h,z,True)][can(k,h,z,False)].append((k,h,z))
gauges=[]
from math import gcd
for g in G.values():
 l=list(g.values())
 for a in l[1:]:
  b=l[0];d=gcd(len(a),len(b));gauges.append([(k,h,z,len(b)//d)for k,h,z in a]+[(k,h,z,-len(a)//d)for k,h,z in b])
print('new gauge count',len(gauges),flush=True)
for L,M in [(5,5),(8,10),(4,4)]:
 for g in gauges:
  c=Counter()
  for a,b in it.product(range(L),range(M)):
   for k,h,z,v in g:
    def s(ix):return tuple(sorted(((a+pos[i][0])%L,(b+pos[i][1])%M)for i in ix))
    c[k,s(h),s(z)]+=v
  assert all(v==0 for v in c.values())
def build(ne):
 T=oldbuild(ne); b=basis(ne);N=len(b);a,d=np.array(b,dtype=np.int64).T
 ix=np.full(512*512,-1,np.int64);ix[a*512+d]=np.arange(N);pop=np.array([i.bit_count()for i in range(512)])
 A=np.array([(a>>i)&1 for i in range(9)]);B=np.array([(d>>i)&1 for i in range(9)]);z=A+B-1;ar=np.arange(N)
 for g in gauges:
  diag=np.zeros(N,np.int64);R=[];C=[];V=[]
  for k,h,s,v in g:
   fac=v*np.prod(z[list(s)],axis=0)
   if k=='zzzz':diag+=fac;continue
   i,j=h;mm=(1<<i)|(1<<j);between=((1<<j)-1)^((1<<(i+1))-1)
   for mask,u,w,spin in ((A[i]!=A[j],a^mm,d,a),(B[i]!=B[j],a,d^mm,d)):
    dest=ix[u[mask]*512+w[mask]];assert np.all(dest>=0)
    val=-(-1)**pop[spin[mask]&between]*fac[mask];keep=val!=0
    R.append(dest[keep]);C.append(ar[mask][keep]);V.append(val[keep])
  if R:X=coo_matrix((np.concatenate(V),(np.concatenate(R),np.concatenate(C))),shape=(N,N),dtype=np.int64).tocsr()
  else:X=diags(diag,dtype=np.int64,format='csr')
  X.eliminate_zeros();assert (X-X.T).nnz==0
  T.append(X)
 return T

if __name__=='__main__':
 # independent spin-interleaved action, transform to original spin-major basis with inversion parity.
 for ne in range(19):
  T=build(ne);b=basis(ne);N=len(b);a,d=np.array(b,dtype=np.int64).T
  inter=np.zeros(N,np.int64);par=np.zeros(N,np.int64)
  for i in range(9):
   inter|=((a>>i)&1)<<(2*i);inter|=((d>>i)&1)<<(2*i+1)
   for j in range(i+1,9):par+=((d>>i)&1)*((a>>j)&1)
  phase=1-2*(par%2);ix=np.full(1<<18,-1,np.int64);ix[inter]=np.arange(N)
  pc=np.array([i.bit_count()for i in range(1<<18)])
  n=[((inter>>(2*i))&1)+((inter>>(2*i+1))&1)-1 for i in range(9)]
  for g,X in zip(gauges,T[30:]):
   rr=[];cc=[];vv=[]
   for k,e,z,w in g:
    v=w*np.prod(np.array([n[i]for i in z]),axis=0)
    if k=='zzzz':rr.append(np.arange(N));cc.append(np.arange(N));vv.append(v);continue
    for spin in range(2):
     i,j=[2*x+spin for x in e]
     assert i<j
     idx=np.flatnonzero(((inter>>i)^(inter>>j))&1);old=inter[idx]
     new=old^((1<<i)|(1<<j));dst=ix[new];assert np.all(dst>=0)
     sign=1-2*(pc[old&((1<<j)-(1<<(i+1)))]%2)
     vv.append(-v[idx]*sign*phase[idx]*phase[dst]);rr.append(dst);cc.append(idx)
   Y=coo_matrix((np.concatenate(vv),(np.concatenate(rr),np.concatenate(cc))),shape=X.shape,dtype=np.int64).tocsr()
   assert (X-Y).nnz==0
  print('alternate literal interleaved CAR',ne,N,len(gauges),'PASS',flush=True)
