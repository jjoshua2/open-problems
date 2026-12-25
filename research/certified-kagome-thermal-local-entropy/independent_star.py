from fractions import Fraction as F
from collections import Counter,defaultdict
from itertools import product,combinations
from math import factorial
import numpy as np,hashlib,json,time
assert __debug__
# Independent explicit infinite-space face translation, no six-cycle search
from itertools import combinations
from collections import Counter,defaultdict
F0=((0,0,0),(0,0,1),(1,0,0),(1,-1,1),(1,-1,0),(0,-1,1))
D=((0,0),(-1,0),(0,-1))
def inc(x,y,s):
 return {(x,y,k)for k in range(3)} if s==0 else {(x-dx,y-dy,k)for k,(dx,dy)in enumerate(D)}
S=set().union(*(inc(*v)for v in F0))
assert len(S)==12 and Counter(p[2]for p in S)=={0:4,1:4,2:4}
b=[(v[2],tuple(sorted((p[2],q[2]))))for v in F0 for p,q in combinations(inc(*v),2)]
assert Counter(b)=={(s,t):3 for s in (0,1)for t in ((0,1),(0,2),(1,2))}
P=[inc(*v)&inc(*F0[(i+1)%6])for i,v in enumerate(F0)]
assert all(len(p)==1 for p in P)
assert len(set().union(*P))==6
Q=[inc(*v)-P[(i-1)%6]-P[i]for i,v in enumerate(F0)]
assert all(len(q)==1 for q in Q) and len(set().union(*P,*Q))==12
print('EXPLICIT infinite face type multiplicities site4/bond3 PASS')
for L in (5,8,13):
 V=Counter();B=Counter()
 def p(v,x,y):return ((v[0]+x)%L,(v[1]+y)%L,v[2])
 for x in range(L):
  for y in range(L):
   V.update(p(v,x,y)for v in S)
   B.update(tuple(sorted((p(a,x,y),p(b,x,y))))for v in F0 for a,b in combinations(inc(*v),2))
 assert len(V)==3*L*L and set(V.values())=={4}
 assert len(B)==6*L*L and set(B.values())=={3}
 print('INDEPENDENT periodic incidence',L,len(V),len(B))
# Abstract 6-cycle with one stub per underlying face vertex. Label 0..5 cycle edges, 6..11 stubs.
edges=[]
for i in range(6):edges.extend(tuple(sorted(e))for e in combinations(((i-1)%6,i,i+6),2))
assert len(edges)==len(set(edges))==18
# Every physical face patch is isomorphic: selected vertices degree2 within cycle, each has unique stub.
# Full 12-spin trace; fixed-Mz sectors paired by flip symmetry, exact integer spectral lower enclosure per sector.
scale=1<<25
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
 assert qnorm+scale**2<2**63 and qnorm*hnorm<2**126
 eps=F(max(sum(abs(int(x))for x in row)for row in G),scale**2);assert eps<1
 # polar Q=O sqrt(Q^TQ), ||Q-O||<=eps, ||Q||<sqrt2<2.
 off=F(max(sum(abs(int(x))for k,x in enumerate(row)if k!=j)for j,row in enumerate(K)),scale**2)
 delta=off+54*(2+eps)*eps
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
for C,b,t in [(F(-429,1000),F(273,100),F('.011389')),(F(-4218,10000),F(249,100),F('.027027')),(F(-41,100),F(219,100),F('.050911'))]:
 cnt=Counter(alllower);Z=sum(F(m)*expup(-b*F(x,10**6))for x,m in cnt.items())
 loglo,loghi=lninterval(Z)
 # entropy/site <= ln Z / 12 + (3b/4)e, because patches N/3 with site4 and bond3.
 s=(loghi+9*b*C)/12;assert s>0 and 1-F(3,4)*b*t>0
 margin=C-U-t*s;assert margin>0,(float(s),float(margin))
 print('THERMAL STAR',C,'b',b,'Zup',str(Z),'entropy_up',float(s),'tau',t,'margin',float(margin),'certmax',float((C-U)/s),flush=True)
print('SPECTRAL INTEGER ARRAY SHA',hashlib.sha256(str(alllower).encode()).hexdigest())
