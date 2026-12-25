from fractions import Fraction as F
from collections import Counter,defaultdict
from itertools import product,combinations
from math import factorial
import numpy as np,hashlib,json,time
assert __debug__
# Actual graph geometry, enumerate every elementary six-cycle by direct simple path growth.
for L in (7,11,14):
 pts=list(product(range(L),range(L),range(3)));V=list(product(range(L),range(L),range(2)));gl=defaultdict(set);incident=defaultdict(list)
 for x,y,s in pts:
  dx,dy=((0,0),(-1,0),(0,-1))[s];a=(x,y,0);b=((x+dx)%L,(y+dy)%L,1)
  gl[a].add(b);gl[b].add(a);incident[a].append((x,y,s));incident[b].append((x,y,s))
 faces=set()
 def grow(path):
  if len(path)==6:
   if path[0]in gl[path[-1]]:faces.add(frozenset(path))
  else:
   for v in gl[path[-1]]:
    if v not in path:grow(path+[v])
 for v in V:grow([v])
 assert len(faces)==L*L and Counter(v for F_ in faces for v in F_)==Counter({v:3 for v in V})
 verts=Counter();bonds=Counter()
 for face in faces:
  sites=set(p for v in face for p in incident[v]);assert len(sites)==12
  local=[tuple(sorted(e))for v in face for e in combinations(incident[v],2)];assert len(set(local))==18
  assert all(len(gl[v]&face)==2 for v in face)
  verts.update(sites);bonds.update(local)
 E=Counter(tuple(sorted(e))for v in V for e in combinations(incident[v],2))
 assert len(E)==6*L*L and all(m==1 for m in E.values())
 assert verts==Counter({p:4 for p in pts}) and bonds==Counter({e:3 for e in E})
 print('STAR incidence PASS',L,len(faces),len(pts),len(E),flush=True)
# Abstract 6-cycle with one stub per underlying face vertex. Label 0..5 cycle edges, 6..11 stubs.
edges=[]
for i in range(6):edges.extend(tuple(sorted(e))for e in combinations(((i-1)%6,i,i+6),2))
assert len(edges)==len(set(edges))==18
# Every physical face patch is isomorphic: selected vertices degree2 within cycle, each has unique stub.
# Full 12-spin trace; fixed-Mz sectors paired by flip symmetry, exact integer spectral lower enclosure per sector.
scale=1<<24
alllower=[];receipt=[]
for m in range(7):
 ss=np.array([i for i in range(4096)if i.bit_count()==m],np.int64);idx={int(a):j for j,a in enumerate(ss)};n=len(ss)
 H=np.zeros((n,n),np.int64);trans=[]
 for i,j in edges:
  f=((ss>>i)^(ss>>j))&1;tar=np.array([idx[int(x)]for x in ss^(f*((1<<i)|(1<<j)))],np.int64)
  H[np.arange(n),np.arange(n)]+=1-2*f;H[tar,np.arange(n)]+=2*f;trans.append((f,tar))
 assert np.array_equal(H,H.T)and int(np.max(np.abs(H).sum(axis=1)))<=54
 ev,V=np.linalg.eigh(H.astype(float));assert np.isfinite(V).all()and np.max(np.abs(V))<=2
 q=np.rint(V*scale).astype(np.int64);qmax=int(np.max(abs(q)));assert 54*qmax<2**60
 Hq=np.zeros_like(q)
 for f,tar in trans:
  Hq+=(1-2*f)[:,None]*q+2*f[:,None]*q[tar]
 # Bound every dot's absolute partial sum by Cauchy from max exact column squared norms.
 qnorm=max(sum(int(x)**2 for x in q[:,i])for i in range(n));hnorm=max(sum(int(x)**2 for x in Hq[:,i])for i in range(n))
 assert qnorm<2**61 and qnorm*hnorm<2**122
 G=q.T@q-scale**2*np.eye(n,dtype=np.int64);K=q.T@Hq
 assert np.array_equal(G,G.T)and np.array_equal(K,K.T)
 assert n*(qnorm+scale**2)<2**63 and n*(max(abs(int(x))for x in K.ravel()))<2**63
 eps=F(int(np.max(np.abs(G).sum(axis=1))),scale**2);assert eps<1
 # polar Q=O sqrt(Q^TQ), ||Q-O||<=eps, ||Q||<sqrt2<2.
 off=F(int(np.max(np.abs(K).sum(axis=1)-np.abs(np.diag(K)))),scale**2)
 delta=off+162*eps
 # Sorted diagonals of Q^T H4 Q and ordered H4 eigenvalues differ by <=delta.
 lower=[F(int(v),scale**2)-delta for v in np.diag(K)]
 # round physical eigenvalue lower outward to 1e-6; count multiplicities exact.
 lo=[int((x/4*10**6).numerator//(x/4*10**6).denominator)for x in lower]
 alllower+=lo*(1 if m==6 else 2)
 r=dict(m=m,n=n,eps=str(eps),deltaH4=str(delta),Qsha=hashlib.sha256(q.astype('<i8').tobytes()).hexdigest(),lo=lo);receipt.append(r)
 print('SPECTRAL PASS',m,n,'eps',float(eps),'deltaH4',float(delta),'evals',len(lo),flush=True)
assert len(alllower)==4096
# Exact directed rational exp upper. |x|/64<1, Taylor 18 terms, tail geometric.
S=10**12
def floor(x):return F(x.numerator*S//x.denominator,S)
def ceil(x):return -floor(-x)
def expup(x):
 z=abs(x)/64;assert z<1
 p=sum(z**k/factorial(k)for k in range(19))
 if x<0:
  y=floor(p)
  for _ in range(6):y=floor(y*y)
  return ceil(1/y)
 y=ceil(p+z**19/factorial(19)/(1-z/20))
 for _ in range(6):y=ceil(y*y)
 return y
def lninterval(x,n=32):
 assert x>=1
 sh=0
 while x>=2:x/=2;sh+=1
 def step(z):
  z=(z-1)/(z+1);v=2*sum(z**(2*k+1)/F(2*k+1)for k in range(n))
  return v,v+2*z**(2*n+1)/F(2*n+1)/(1-z*z)
 lo,hi=step(x);a,b=step(F(2));return lo+sh*a,hi+sh*b
U=F(-4339677,10**7)
for C,b,t in [(F(-429,1000),F(273,100),F('.011385')),(F(-4218,10000),F(249,100),F('.027020')),(F(-41,100),F(219,100),F('.050902'))]:
 cnt=Counter(alllower);Z=sum(F(m)*expup(-b*F(x,10**6))for x,m in cnt.items())
 loglo,loghi=lninterval(Z)
 # entropy/site <= ln Z / 12 + (3b/4)e, because patches N/3 with site4 and bond3.
 s=(loghi+9*b*C)/12;assert s>0 and 1-F(3,4)*b*t>0
 margin=C-U-t*s;assert margin>0,(float(s),float(margin))
 print('THERMAL STAR',C,'b',b,'Zup',str(Z),'entropy_up',float(s),'tau',t,'margin',float(margin),'certmax',float((C-U)/s),flush=True)
print('RECEIPT',json.dumps(receipt,separators=(',',':')),flush=True)
