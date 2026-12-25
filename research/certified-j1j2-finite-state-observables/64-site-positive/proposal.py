
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.linalg import eigh
from itertools import product,combinations
from fractions import Fraction as F
N=16;L=4;P=list(product(range(L),repeat=2));I={p:i for i,p in enumerate(P)}
ss=np.array([sum(1<<i for i in c) for c in combinations(range(N),8)],np.int64);ix={int(s):j for j,s in enumerate(ss)}
def K(w,sector=False):
 n=16;s=ss if sector else np.arange(2**n,dtype=np.int64)
 r=[];c=[];v=[];d=np.zeros(len(s),np.int64)
 for (i,j),a in w.items():
  f=((s>>i)^(s>>j))&1;ii=np.flatnonzero(f);ts=s[ii]^(1<<i)^(1<<j);jj=[ix[int(t)] for t in ts] if sector else ts
  r.extend(ii);c.extend(jj);v.extend([2*a]*len(ii));d+=a*(1-2*f)
 r.extend(range(len(s)));c.extend(range(len(s)));v.extend(d);return coo_matrix((v,(r,c)),shape=(len(s),)*2).tocsr()
B1={};B2={}
for i,(x,y) in enumerate(P):
 for dx,dy in [(1,0),(0,1),(1,1),(1,-1)]:
  if (x+dx,y+dy) in I:
   (B1 if dx*dy==0 else B2)[i,I[x+dx,y+dy]]=1
k1=K(B1,True);k2=K(B2,True);K1=K(B1);K2=K(B2)
def local(p):
 x,y=p;return (x//4)*2+y//4,I[x%4,y%4]
V=[]
for x,y in product(range(8),repeat=2):
 for dx,dy in [(1,0),(0,1),(1,1),(1,-1)]:
  b,i=local((x,y));c,j=local(((x+dx)%8,(y+dy)%8));d=1 if dx*dy==0 else 2
  if b!=c:
   if b>c:b,c,i,j=c,b,j,i
   V.append((b,c,i,j,d))
assert len(V)==88 and len(set(V))==len(V)
# basis: 0 block ground, 1+i X_i, 17+i (iY)_i, 33+i Z_i, all real.
s=np.arange(2**16,dtype=np.int64)
def apply(q,i,a):
 f=((s>>i)&1);r=s^(1<<i)
 if a==0:return q[r]
 if a==1:return (1-2*f)*q[r] # iY convention rows: [[0,1],[-1,0]]
 return (1-2*f)*q
def qs(J):
 e,v=eigsh(k1+J*k2,k=1,which="SA",tol=1e-11,v0=np.random.default_rng(123).normal(size=len(ss)))
 q=np.zeros(2**16);q[ss]=v[:,0]
 B=np.column_stack([q]+[apply(q,i,a) for a in range(3) for i in range(16)])
 return q,B
terms=[(0,0,0,0)];bondterm=[]
for b,c,i,j,d in V:
 for a in range(3):
  t=[0]*4;t[b]=1+a*16+i;t[c]=1+a*16+j;t=tuple(t);assert t not in terms;terms.append(t);bondterm.append((len(terms)-1,d,(-1 if a==1 else 1)))
T=np.array(terms);M=len(T);print("basis",M,flush=True)

import hashlib,base64,zlib,json
J=F(2,5);nJ=J.numerator;dJ=J.denominator
weights=np.zeros(M,dtype=np.int64);weights[0]=2000
for k,d,sgn in bondterm:weights[k]=(-165 if d==1 else -66)*sgn
q,_=qs(float(J));q=np.rint(q*2**16).astype(np.int64);assert np.count_nonzero(q)>0
assert np.count_nonzero(q[np.setdiff1d(s,ss)])==0
Z=list(product(range(8),repeat=2));ex=set()
for p,r in combinations(Z,2):
 x,y=p;u,v=r;dx=min((u-x)%8,(x-u)%8);dy=min((v-y)%8,(y-v)%8)
 if dx+dy==1 or dx==dy==1:ex.add((tuple(sorted((p,r))),1 if dx+dy==1 else 2))
orig={(tuple(sorted(((x,y),((x+dx)%8,(y+dy)%8)))),1 if dx*dy==0 else 2) for x,y in Z for dx,dy in [(1,0),(0,1),(1,1),(1,-1)]}
assert ex==orig and len(ex)==256
actual=set()
for (p,r),a in ex:
 b,i=local(p);c,j=local(r)
 if b==c:assert (min(i,j),max(i,j)) in (B1 if a==1 else B2)
 else:
  if b>c:b,c,i,j=c,b,j,i
  actual.add((b,c,i,j,a))
assert actual==set(V) and len(V)==88 and len(B1)==24 and len(B2)==18
B=np.column_stack([q]+[apply(q,i,a) for a in range(3) for i in range(16)])
def dprod(A,C):
 assert A.dtype==np.int64 and C.dtype==np.int64
 assert int(np.max(abs(A)))**2*len(A)<2**62 and int(np.max(abs(C)))**2*len(C)<2**62
 na=int(np.max(np.sum(A*A,axis=0)));nc=int(np.max(np.sum(C*C,axis=0)));assert na*nc<2**104
 D=A.T.astype(float)@C.astype(float);assert np.array_equal(D,np.rint(D)) and np.max(abs(D))<2**52
 R=D.astype(np.int64)
 rng=np.random.default_rng(817)
 for i,j in [(0,0),(1,1),(17,17),(33,33),(0,C.shape[1]-1)]+[(int(i),int(j))for i,j in rng.integers(0,A.shape[1],size=(8,2))]:
  assert int(np.dot(A[:,i],C[:,j]))==int(R[i,j])
 return R
G=dprod(B,B);H=dprod(B,(dJ*K1+nJ*K2)@B)
assert np.array_equal(G,G.T) and np.array_equal(H,H.T)
Pm=[]
for a in range(3):
 arr=[]
 for i in range(16):
  X=np.column_stack([apply(B[:,k],i,a) for k in range(B.shape[1])])
  S=dprod(B,X);assert np.array_equal(S,(-S.T if a==1 else S.T));arr.append(S)
 Pm.append(arr)
gs=[G[T[:,b,None],T[None,:,b]] for b in range(4)]
hs=[H[T[:,b,None],T[None,:,b]] for b in range(4)]
def form(mats):
 nonzero=np.ones((M,M),bool)
 for a in mats:nonzero&=a!=0
 i,j=np.nonzero(np.triu(nonzero));ans=0
 for x,y in zip(i,j):
  v=int(weights[x])*int(weights[y])*(1 if x==y else 2)
  for a in mats:v*=int(a[x,y])
  ans+=v
 return ans
Norm=form(gs);assert Norm>0
E0=sum(form([hs[b] if b==a else gs[b]for b in range(4)])for a in range(4))
E1=0
for b,c,i,j,d in V:
 for a in range(3):
  X=Pm[a][i][T[:,b,None],T[None,:,b]];Y=Pm[a][j][T[:,c,None],T[None,:,c]]
  E1+=form([X if k==b else Y if k==c else gs[k] for k in range(4)])*(dJ if d==1 else nJ)*(-1 if a==1 else 1)
Energy=F(E0+E1,4*dJ*64*Norm)
Floor=F(-499018278541,10**12)
CD=(Floor-Energy)/(6*(F(11,20)-J));assert CD>0
out=dict(N=64,J=str(J),t="-33/400",floor_at_J55=str(Floor),norm=str(Norm),E_internal_num=str(E0),E_interblock_num=str(E1),upper=str(Energy),upper_decimal=float(Energy),Cdiag_lower=str(CD),Cdiag_lower_decimal=float(CD),q_hash=hashlib.sha256(q.astype('<i8').tobytes()).hexdigest(),local_Gram_sha=hashlib.sha256(G.astype('<i8').tobytes()).hexdigest(),local_H_sha=hashlib.sha256(H.astype('<i8').tobytes()).hexdigest(),local_S_sha=hashlib.sha256(np.array(Pm,dtype='<i8').tobytes()).hexdigest(),basis=M,actual_bonds=len(ex),seam_bonds=len(V))
print("CERT",json.dumps(out),flush=True)
print("QWITNESS",base64.b85encode(zlib.compress(q[ss].astype('<i8').tobytes(),9)).decode(),flush=True)
