from itertools import product,combinations
from collections import Counter,defaultdict
from fractions import Fraction as F
from math import isqrt
import numpy as np
from scipy.linalg import cholesky
import time
R,S,O,LAM,ZETA=2836,2000,1164,-632,366
# Opposite-parity translated crossed squares, explicit side-index convention.
for L in [6,8,10,12,16]:
 p=lambda x,y:(x%L,y%L)
 V=list(product(range(L),repeat=2));N=L*L
 def edge(a,b):return tuple(sorted((a,b)))
 E={edge(p(x,y),p(x+dx,y+dy)) for x,y in V for dx,dy in [(1,0),(0,1)]}
 for x,y in V:
  if (x+y)%2:
   E|={edge(p(x,y),p(x+1,y+1)),edge(p(x+1,y),p(x,y+1))}
 assert len(E)==3*N
 cover=Counter();supports=Counter()
 for x,y in V:
  if (x+y)%2:continue
  core=[p(x,y),p(x+1,y),p(x+1,y+1),p(x,y+1)]
  outer=[(p(x,y-1),p(x+1,y-1)),(p(x+2,y),p(x+2,y+1)),(p(x+1,y+2),p(x,y+2)),(p(x-1,y+1),p(x-1,y))]
  assert len(set(core)|{v for pair in outer for v in pair})==12
  for a,b in enumerate(outer):
   c=(core[a],core[(a+1)%4]);o=b
   supports[(tuple(sorted(c)),tuple(sorted(o)))]+=1
   cover[edge(*c)]+=R;cover[edge(*o)]+=O
   for i,j in product(c,o):cover[edge(i,j)]+=S
 assert len(supports)==2*N and all(v==1 and supports[(o,c)]==v for(c,o),v in supports.items())
 assert cover=={e:4*S for e in E}
 print("literal translated checkerboard",L,len(E),len(supports),"cover/cancellation PASS")
# derive exact spin1 Casimir projectors from X via primitive S operations, not singlet formula
states=list(product(range(-1,2),repeat=2));idx={s:i for i,s in enumerate(states)}
X=np.zeros((9,9),np.int64);Swap=np.zeros_like(X);Id=np.eye(9,dtype=np.int64)
for j,(a,b) in enumerate(states):
 X[j,j]=a*b;Swap[idx[b,a],j]=1
 for d in [-1,1]:
  aa=a+d;bb=b-d
  if abs(aa)<=1 and abs(bb)<=1:X[idx[aa,bb],j]=1
P0=X@X-Id;P1=Id-Swap
assert np.array_equal(P0@P0,3*P0)and np.array_equal(P1@P1,2*P1)and not np.any(P0@P1)
G6=np.kron(P0,P1)-np.kron(P1,P0);SwapPair=np.eye(81,dtype=np.int64)[[j*9+i for i in range(9)for j in range(9)]]
assert np.array_equal(SwapPair@G6@SwapPair.T,-G6)
print("pair Casimir exact, full81 conditional gauge antisymmetry PASS")
# alternate D4 census via explicit ring index permutation on edge labels
def orbit(x):
 return {tuple(x[(k+sgn*j)%4]for j in range(4))for k in range(4)for sgn in [-1,1]}
reps=sorted({min(orbit(x))for x in product(range(3),repeat=4)})
assert len(reps)==21 and sum(len(orbit(x))for x in reps)==81
Q=1<<17;D=Q*Q;target=F(-4089,2500);shift=-8*S*target
# independent full matrix exact intervals, reversed-sector basis enumeration
def make(abc):
 spins=[1]*4+list(abc);ss=[x for x in product(*(range(-a,a+1)for a in spins))if sum(x)==0][::-1];idx2={x:i for i,x in enumerate(ss)};n=len(ss)
 E=defaultdict(lambda:[0,0])
 def put(i,j,l,u=None):
  E[i,j][0]+=l;E[i,j][1]+=l if u is None else u
 const=O*sum(a*(a+1)//2-2 for a in abc)+LAM*abc.count(1)+shift
 for j,m in enumerate(ss):
  x=const*D;put(j,j,x.numerator//x.denominator,-((-x.numerator)//x.denominator))
  for a,s in enumerate(abc):
   b=(a+1)%4
   # exact physical two-site Casimir polynomial rather than hand singlet swap formula
   A=R*X-(LAM//2)*P1
   if s==0:A=A-(ZETA//2)*P1
   if s==1:A=A+(ZETA//3)*P0
   c=idx[m[a],m[b]]
   for q in np.flatnonzero(A[:,c]):
    v=list(m);v[a],v[b]=states[q];put(idx2[tuple(v)],j,int(A[q,c])*D)
   for k in [a,b]:
    l=4+a;u,v=m[k],m[l]
    put(j,j,S*u*v*D)
    for sig in [-1,1]:
     up=u+sig;vp=v-sig
     if abs(up)>1 or abs(vp)>s:continue
     t=list(m);t[k]=up;t[l]=vp
     # ladder rad factored into 4 exact positive factors
     r=(1-sig*u)*(2+sig*u)*(s+sig*v)*(s-sig*v+1)
     assert r>0
     x=(S*D//2)**2*r;f=isqrt(x);h=f+(f*f<x);put(idx2[tuple(t)],j,f,h)
 assert all(v==E.get((j,i))for(i,j),v in E.items())
 return n,E
# compare source all interval matrices under opposite basis indexing, exact dict values.
from pathlib import Path
src=Path("certify.py").read_text().split("reps=orbits()")[0];ns={};exec(src,ns)
def cert(abc,n,E):
 A=np.zeros((n,n),dtype=np.float64,order='F')
 for(i,j),(l,u)in E.items():A[i,j]=(l+u)/(2*D)
 A.flat[::n+1]-=1.5
 F0=cholesky(A,lower=True,overwrite_a=True,check_finite=True);del A
 P=np.rint(F0*(2*Q)).astype(np.int64);del F0
 mx=int(np.max(abs(P)));assert 64*mx*mx<2**63
 norms=[0]*n
 for q0 in range(0,n,64):
  block=P[:,q0:q0+64];partial=np.sum(block*block,axis=1,dtype=np.int64);assert np.min(partial)>=0
  norms=[a+int(b) for a,b in zip(norms,partial)]
 mnorm=max(norms);assert mnorm<2**53
 # exact all Gram products in binary64 by Cauchy absolute partial sum bound. Independent block order reversed.
 Pf=P.astype(float);margin=2**63-1
 # source intervals in independent ordered sparse row format.
 rows=[[]for _ in range(n)]
 for(i,j),(l,u)in E.items():rows[i].append((j,4*l,4*u))
 assert 4*max(abs(x)for v in E.values()for x in v)+mnorm<2**62
 for en in range(n,0,-128):
  st=max(0,en-128);G=Pf[st:en]@Pf.T
  assert np.all(G==np.rint(G))
  H=G.astype(np.int64)
  # selected full rows alternate split-limb exact arithmetic with actual signed int64 products
  if st==0 or en==n:
   inds=[0,en-st-1]
   for i in sorted(set(inds)):
    # numerator row products directly all column vectors via exact int64 (entire absolute sum <2^53)
    direct=np.sum(P[st+i,None,:]*P,axis=1,dtype=np.int64)
    assert np.array_equal(direct,H[i])
  U=np.abs(H)
  for a in range(st,en):
   diag=None
   for j,l,u in rows[a]:
    g=int(H[a-st,j])
    if j==a:diag=l-g;U[a-st,j]=0
    else:U[a-st,j]=max(abs(l-g),abs(u-g))
   assert diag is not None
   assert (n*int(np.max(U[a-st]))+abs(diag))<2**63
   margin=min(margin,diag-int(np.sum(U[a-st],dtype=np.int64)))
 assert margin>0,(abc,margin)
 print("alternate",abc,n,"margin",F(margin,4*D),"row norm",mnorm,flush=True)
 return margin
for abc in reps:
 n,E=make(abc);m,r,c,l,u=ns['build'](abc);assert n==m
 expected={(n-1-int(i),n-1-int(j)):[int(x),int(y)]for i,j,x,y in zip(r,c,l,u)}
 assert E==expected
 cert(abc,n,E)
print("PASS alternate all81 sectors via21 reverse basis exact assembly and PSD proof",target)
