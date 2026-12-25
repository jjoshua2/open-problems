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
 label=sys.argv[1] if len(sys.argv)>1 else 'low'
 u=8
 P=json.load(open('certified_U8_'+label+'.json'))
 p=np.r_[np.array(P['p'],float)/P['q'],np.zeros(len(gauges))]
 nlist=[.6]
 K={float(F(z['n'])):float(F(z['lower'])) for z in json.load(open('kinetic_floors.json'))}
 groups=list(range(2,12));rng=np.random.default_rng(45);T={h:[a.astype(float)for a in build(h)]for h in groups};starts={h:rng.normal(size=T[h][0].shape[0])for h in groups}
 p=np.array([1.38283,0.726735,2.887445,5.299395,15.25264,-0.045335,-0.134385,0.17972,0.10664,0.15084,-0.02578,0.021975,0.039595,0.04728,0.32407,-0.231055,0.108075,0.191095,-0.0777,-0.15983,0.139855,-0.15851,-0.36854,-0.21707,0.289055,0.03376,0.013845,-0.11093,-0.044775,0.434165,-0.03959073352106056,-0.0064004773975930955,0.053562383256213826,0.03606427027440492,0.002132293652784446,0.052831205022204404,-0.004138958334923264,0.01841640998289134,0.004302746828224543,-0.06836349000245033,0.037936871404652864,0.006127225895589354]);best=(-1e9,None);cnt=0
 # preserve all previously optimized coefficients; optimize new directions, then allow limited retune of base.
 def eval(p):
  global cnt,best
  e=[];g=[]
  for h in groups:
   M=sum(k*A for k,A in zip(p,T[h])if k)
   ll,vv=eigsh(M,k=1,which='SA',tol=3e-8,v0=starts[h],maxiter=5000,ncv=20);v=vv[:,0]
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
 cons=[{'type':'eq','fun':lambda p:w@p-48,'jac':lambda p:w},{'type':'ineq','fun':lambda p:12-v@p,'jac':lambda p:-v},{'type':'eq','fun':lambda p:m@p,'jac':lambda p:m}]
 bounds=[(.001,3),(.001,1.5)]+[(-4,48)]*3+[(-15,15)]*3+[(-2,2)]*(len(p)-8)
 r=minimize(eval,p,jac=True,method='SLSQP',bounds=bounds,constraints=cons,options={'maxiter':25,'ftol':2e-8})
 print('FINAL',r.message,best[0],json.dumps(best[1].tolist()),flush=True)
