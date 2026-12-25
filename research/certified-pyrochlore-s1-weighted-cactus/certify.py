# Weighted four-hourglass/cactus spin1 certificate. Exact sector-wise three-arm bounds reduce direct work.
from fractions import Fraction as F
from itertools import product,combinations,combinations_with_replacement
from math import isqrt,floor
import numpy as np,time
from scipy.linalg import cholesky
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
W,U,V=1364,438,200
assert (F(W,V),F(U,V))==(F(341,50),F(219,100))
TARGET=F(-3293,2000); assert TARGET>F(-413,250)
NORM=2*(W+2*U+2*V)
Q=1<<18; S=Q*Q
def build(abc):
 k=len(abc); w=W if k==4 else 3*W//4
 assert k in (3,4) and 4*w==3*W if k==3 else w==W
 sp=[1]*4+list(abc);E=[(i,j,w)for i,j in combinations(range(4),2)]+[(i,4+i,U)for i in range(k)]
 const=sum(V*(a*(a+1)//2-3)for a in abc)
 ss=[t for t in product(*(range(-a,a+1)for a in sp))if sum(t)==0];ix={m:i for i,m in enumerate(ss)}
 n=len(ss);r=[];c=[];l=[];h=[]
 for i,m in enumerate(ss):
  diag=const
  for a,b,w in E:
   diag+=w*m[a]*m[b]
   for d in(-1,1):
    z=list(m);z[a]+=d;z[b]-=d
    if abs(z[a])<=sp[a] and abs(z[b])<=sp[b]:
     rad=(sp[a]*(sp[a]+1)-m[a]*(m[a]+d))*(sp[b]*(sp[b]+1)-m[b]*(m[b]-d))
     un=S*w//2;assert 2*un==S*w and rad>0
     sq=un*un*rad;z0=isqrt(sq)
     r.append(ix[tuple(z)]);c.append(i);l.append(z0);h.append(z0+(z0*z0<sq))
  r.append(i);c.append(i);l.append(diag*S);h.append(diag*S)
 a=dict(((i,j),(u,v))for i,j,u,v in zip(r,c,l,h));assert len(a)==len(r) and all(a[j,i]==v for (i,j),v in a.items())
 return n,np.array(r,dtype=int),np.array(c,dtype=int),np.array(l,dtype=np.int64),np.array(h,dtype=np.int64)
def cert(abc,lower=None):
 start=time.monotonic();n,r,c,lo,hi=build(abc);diag=r==c
 # Numerical proposals may be wrong; exact residual independently rejects.
 A0=coo_matrix(((lo.astype(float)+hi.astype(float))/(2*S),(r,c)),shape=(n,n)).tocsc()
 approx=float(eigsh(A0,k=1,which='SA',return_eigenvectors=False,tol=1e-9,v0=np.ones(n))[0])
 if lower is None:lower=F(floor(approx)-1)
 lower=F(lower)
 shiftl=lower.numerator*S//lower.denominator;shifth=-(-lower.numerator*S//lower.denominator)
 lo[diag]-=shifth;hi[diag]-=shiftl
 # propose stable positive factor shifted by slack; don't rely on floating solver result.
 delta=min(50.,(approx-float(lower))/2)
 assert delta>0
 A=A0.toarray(order='F');del A0
 A.flat[::n+1]-=float(lower)+delta
 X=cholesky(A,lower=True,check_finite=True,overwrite_a=True);del A
 np.multiply(X,Q,out=X);np.rint(X,out=X)
 assert np.isfinite(X).all() and np.max(np.abs(X))<2**62
 # exact int64 row norm; no overflow in sum, <2^53 guard gives exact binary64 integer matmul.
 mx=int(np.max(np.abs(X)));assert n*mx*mx<2**63
 maxnorm=0
 for st in range(0,n,128):
  V0=X[st:st+128].astype(np.int64);maxnorm=max(maxnorm,int((V0*V0).sum(axis=1,dtype=np.int64).max()))
 assert maxnorm<2**53
 maxentry=int(max(np.max(np.abs(lo)),np.max(np.abs(hi))))
 assert maxnorm+maxentry<2**62
 margin=2**63-1
 for st in range(0,n,128):
  en=min(st+128,n);P=X[st:en]@X.T
  assert np.isfinite(P).all() and np.array_equal(P,np.rint(P))
  R=P.astype(np.int64);del P
  select=(r>=st)&(r<en);rr=r[select]-st;cc=c[select];a0=R[rr,cc].copy();dd=diag[select]
  ld=np.empty(en-st,dtype=np.int64)
  ld[rr[dd]]=lo[select][dd]-a0[dd]
  assert dd.sum()==en-st and set(rr[dd])==set(range(en-st))
  np.abs(R,out=R)
  R[rr[~dd],cc[~dd]]=np.maximum(np.abs(lo[select][~dd]-a0[~dd]),np.abs(hi[select][~dd]-a0[~dd]))
  R[np.arange(en-st),np.arange(st,en)]=0
  m=int(R.max());assert n*m<2**63
  sums=R.sum(axis=1,dtype=np.int64)
  assert int(sums.max())+int(np.abs(ld).max())<2**63
  margin=min(margin,int((ld-sums).min()))
 assert margin>0,(abc,n,approx,lower,delta,margin/S)
 print('exact',abc,n,'lower',lower,'residual',F(margin,S),'Cauchy',maxnorm,'seconds',round(time.monotonic()-start,3),flush=True)
 return lower
if __name__=='__main__':
 a={abc:cert(abc) for abc in combinations_with_replacement(range(4),3)}
 direct=[];transferred=[]
 for abc in combinations_with_replacement(range(4),4):
  lb=sum(a[abc[:i]+abc[i+1:]]for i in range(4))/3
  if lb>=NORM*TARGET:
   transferred.append(abc);print('subset exact',abc,lb/NORM,flush=True)
  else:
   cert(abc,NORM*TARGET);direct.append(abc)
 assert len(a)==20 and len(transferred)+len(direct)==35
 print('all sectors PASS target',TARGET,'raw',4*TARGET,'subset',len(transferred),'direct',len(direct),flush=True)
