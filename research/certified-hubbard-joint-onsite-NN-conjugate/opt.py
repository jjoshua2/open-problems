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
 label=sys.argv[1] if len(sys.argv)>1 else 'low'
 P=json.load(sys.stdin);u=P['U'];vvf=P['v']
 p=np.array(P['p'],float)/P['q']
 nlist=[P['n']]
 K={float(F(z['n'])):float(F(z['lower'])) for z in json.load(open('kinetic_floors.json'))}
 groups=list(range(19));rng=np.random.default_rng(45);T={h:[a.astype(float)for a in build(h)]for h in groups};starts={h:rng.normal(size=T[h][0].shape[0])for h in groups};Dfix={h:density(h).astype(float)*vvf for h in groups}
 best=(-1e9,None);cnt=0
 # preserve all previously optimized coefficients; optimize new directions, then allow limited retune of base.
 def eval(p):
  global cnt,best
  e=[];g=[]
  for h in groups:
   M=Dfix[h]+sum(k*A for k,A in zip(p,T[h])if k)
   ll,vv=(np.array([M[0,0]]),np.ones((1,1))) if M.shape[0]==1 else eigsh(M,k=1,which='SA',tol=3e-8,v0=starts[h],maxiter=5000,ncv=20);v=vv[:,0]
   starts[h]=v+1e-4*rng.normal(size=len(v));e.append(ll[0]);g.append(np.array([v@(A@v)for A in T[h]]))
  alpha=(4*p[0]+8*p[1])/12;mu=(4*p[5]+4*p[6]+p[7])/6
  vals=[];grad=[]
  for n in nlist:
   x=9*n;z=[]
   for i,a in enumerate(groups):
    for j,b in enumerate(groups):
     if a<=x<=b:
      w=1. if a==b else (b-x)/(b-a);z.append((w*e[i]+(1-w)*e[j],w*g[i]+(1-w)*g[j],a,b))
   h=min(z,key=lambda a:a[0]);v=h[0]/6+n*mu+(1-alpha)*K[n];d=h[1]/6;d[0]-=K[n]/3;d[1]-=K[n]*2/3;d[5:8]+=n*np.array([4,4,1])/6
   vals.append(v);grad.append(d)
  f=float(np.mean(vals));gg=np.mean(grad,axis=0)
  if f>best[0]:best=(f,p.copy()); print('BEST',cnt,f,vals,json.dumps(p.tolist()),flush=True)
  cnt+=1;return -f,-gg
 w=np.zeros(len(p));w[2:5]=[4,4,1];v=np.zeros(len(p));v[:2]=[4,8];m=np.zeros(len(p));m[5:8]=1
 cons=[{'type':'eq','fun':lambda p:w@p-6*u,'jac':lambda p:w},{'type':'ineq','fun':lambda p:12-v@p,'jac':lambda p:-v},{'type':'eq','fun':lambda p:m@p,'jac':lambda p:m}]
 bounds=[(.001,3),(.001,1.5)]+[(-4,max(4,6*u))]*3+[(-15,15)]*3+[(-2,2)]*(len(p)-8)
 r=minimize(eval,p,jac=True,method='SLSQP',bounds=bounds,constraints=cons,options={'maxiter':26,'ftol':2e-8})
 print('FINAL',r.message,best[0],json.dumps(best[1].tolist()),flush=True)
