# Spin1 checkerboard closed four-tetra loop, translated-zero P1(outer)-P1(ring) gauge.
from fractions import Fraction as F
from itertools import product
from math import isqrt
from collections import defaultdict
import numpy as np,time
from scipy.sparse import coo_matrix
from scipy.linalg import cholesky
RING,SPOKE,OUTER,LAM=2762,2000,1238,-466
assert RING+OUTER==2*SPOKE and LAM%2==0
TARGET=F(-3279,2000) # −1.6395
assert TARGET>F(-3293,2000)
NORM=8*SPOKE; Q=1<<17; S=Q*Q
def orbits():
 def orb(a):
  return {a[k:]+a[:k]for k in range(4)}|{a[::-1][k:]+a[::-1][:k]for k in range(4)}
 reps=sorted({min(orb(a))for a in product(range(3),repeat=4)})
 assert sum(len(orb(a))for a in reps)==81
 return reps
def build(abc):
 sp=[1]*4+list(abc)
 ss=[x for x in product(*(range(-a,a+1)for a in sp))if sum(x)==0];ix={x:i for i,x in enumerate(ss)};n=len(ss)
 E=defaultdict(lambda:[0,0])
 def add(i,j,l,h):
  E[i,j][0]+=l;E[i,j][1]+=h
 const=OUTER*sum(a*(a+1)//2-2 for a in abc)+LAM*(abc.count(1)-2)
 for i,m in enumerate(ss):
  # spin1 core ring X, integer diag and ladder; P1=(I-swap)/2,
  # gauge +lambda/2*sum ring swaps with const −2lambda.
  diag=const
  for a in range(4):
   b=(a+1)%4
   diag+=RING*m[a]*m[b]
   for d in (-1,1):
    z=list(m);z[a]+=d;z[b]-=d
    if abs(z[a])<=1 and abs(z[b])<=1:add(ix[tuple(z)],i,RING*S,RING*S)
   z=list(m);z[a],z[b]=z[b],z[a]
   add(ix[tuple(z)],i,(LAM//2)*S,(LAM//2)*S)
   for q in (a,b):
    diag+=SPOKE*m[q]*m[4+a]
    for d in (-1,1):
     z=list(m);z[q]+=d;z[4+a]-=d
     if abs(z[q])<=sp[q] and abs(z[4+a])<=sp[4+a]:
      rad=(sp[q]*(sp[q]+1)-m[q]*(m[q]+d))*(sp[4+a]*(sp[4+a]+1)-m[4+a]*(m[4+a]-d))
      u=S*SPOKE//2;assert rad>0 and 2*u==S*SPOKE
      sq=u*u*rad;l=isqrt(sq);h=l+(l*l<sq)
      add(ix[tuple(z)],i,l,h)
  z=F((diag-NORM*TARGET)*S);l=z.numerator//z.denominator;h=-(-z.numerator//z.denominator)
  add(i,i,l,h)
 assert all(E.get((j,i))==v for(i,j),v in E.items())
 r,c=map(np.array,zip(*E));lo,hi=map(lambda x:np.array(x,dtype=np.int64),zip(*E.values()))
 return n,r,c,lo,hi
def cert(abc):
 start=time.monotonic();n,r,c,lo,hi=build(abc);diag=r==c
 # Fixed slack 2, no numerical eigenvalue used. Failure means this proposal unqualified.
 mid=(lo.astype(float)+hi.astype(float))/(2*S)
 A=coo_matrix((mid,(r,c)),shape=(n,n)).toarray(order='F')
 A.flat[::n+1]-=2
 X=cholesky(A,lower=True,check_finite=True,overwrite_a=True);del A
 np.multiply(X,Q,out=X);np.rint(X,out=X)
 assert np.isfinite(X).all() and np.max(np.abs(X))<2**62
 mx=int(np.max(np.abs(X)));assert n*mx*mx<2**63
 maxnorm=0
 for st in range(0,n,128):
  V=X[st:st+128].astype(np.int64);maxnorm=max(maxnorm,int((V*V).sum(axis=1,dtype=np.int64).max()))
 assert maxnorm<2**53
 maxentry=max(int(np.max(np.abs(lo))),int(np.max(np.abs(hi))))
 assert maxnorm+maxentry<2**62
 margin=2**63-1
 for st in range(0,n,128):
  en=min(st+128,n);P=X[st:en]@X.T
  assert np.isfinite(P).all() and np.array_equal(P,np.rint(P))
  R=P.astype(np.int64);del P
  take=(r>=st)&(r<en);rr=r[take]-st;cc=c[take];p0=R[rr,cc].copy();dd=diag[take]
  ld=np.empty(en-st,dtype=np.int64);ld[rr[dd]]=lo[take][dd]-p0[dd]
  assert dd.sum()==en-st and set(rr[dd])==set(range(en-st))
  np.abs(R,out=R);R[rr[~dd],cc[~dd]]=np.maximum(np.abs(lo[take][~dd]-p0[~dd]),np.abs(hi[take][~dd]-p0[~dd]))
  R[np.arange(en-st),np.arange(st,en)]=0
  assert n*int(R.max())<2**63
  row=R.sum(axis=1,dtype=np.int64);assert int(row.max())+int(np.abs(ld).max())<2**63
  margin=min(margin,int((ld-row).min()))
 assert margin>0,(abc,n,margin/S)
 print('exact',abc,n,'Gersh margin',F(margin,S),'Cauchy',maxnorm,'seconds',round(time.monotonic()-start,3),flush=True)
 return n,margin
reps=orbits()
assert len(reps)==21
for abc in reps:cert(abc)
print('all 81 outer labels via 21 dihedral reps PASS',TARGET,'raw',4*TARGET,'gain',TARGET-F(-3293,2000))
