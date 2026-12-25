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


# Local uniform nearest-neighbor density product. Each edge appears six times.
from prior_cluster import geometry
def density(ne):
 b=basis(ne);a,d=np.array(b,np.int64).T
 n=np.array([((a>>i)&1)+((d>>i)&1)for i in range(9)])
 return diags(sum(n[i]*n[j]for i,j,_ in geometry()[0]),dtype=np.int64,format='csr')

if __name__=='__main__':
 P=json.load(sys.stdin);n=P['n'];K={float(F(z['n'])):float(F(z['lower']))for z in json.load(open('kinetic_floors.json'))};rng=np.random.default_rng(717)
 T=[build(ne)for ne in range(19)];D=[density(ne)for ne in range(19)];starts=[rng.normal(size=A[0].shape[0])for A in T]
 for sign,w in [(1,P['pos']),(-1,P['neg'])]:
  for U in (0,1,2,3):
   v=sign*(4-U)/4;p=np.array(w['p'],float)/w['q'];p[2:5]*=U/4
   alpha=(4*p[0]+8*p[1])/12;mu=(4*p[5]+4*p[6]+p[7])/6;e=[]
   for ne,A in enumerate(T):
    H=v*D[ne]+sum(k*B for k,B in zip(p,A)if k)
    e.append(float(H[0,0])if H.shape[0]==1 else eigsh(H,k=1,which='SA',tol=1e-8,v0=starts[ne],ncv=20,return_eigenvectors=False)[0])
   x=9*n;L,a,b=min((e[i]if i==j else((j-x)*e[i]+(x-i)*e[j])/(j-i),i,j)for i in range(19)for j in range(i,19)if i<=x<=j)
   E=L/6+mu*n+(1-alpha)*K[n];z=(E-P['upper'])/v
   print('joint-screen',U,v,E,z,'hull',a,b,flush=True)
