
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

q,_=qs(0);q=(np.rint(q*2**16)).astype(np.int64);q=q+q[s^65535]
norm=sum(int(z)**2 for z in q);assert norm>0
energy=F(sum(int(a)*int(b)for a,b in zip(q,K1@q)),4*16*norm)

import hashlib,base64,zlib,json
part={};B1set={tuple(sorted((P[i],P[j]))) for i,j in B1}
for parity in [0,1]:
 for u in range(8):
  for v in range(4):
   x=(parity+u+v)%8;y=(u-v)%8;p=(x,y)
   assert p not in part and (x+y)%2==parity
   part[p]=(2*parity+u//4,(u%4,v))
assert len(part)==64
cnt={1:0,2:0};internal={b:set()for b in range(4)}
for a,b in combinations(part,2):
 dx=min((a[0]-b[0])%8,(b[0]-a[0])%8);dy=min((a[1]-b[1])%8,(b[1]-a[1])%8)
 if dx+dy==1:k=1
 elif dx==dy==1:k=2
 else:continue
 cnt[k]+=1
 c,i=part[a];d,j=part[b]
 if c==d:assert k==2;internal[c].add(tuple(sorted((i,j))))
assert cnt=={1:128,2:128}and all(s==B1set for s in internal.values())
assert np.array_equal(q,q[s^65535]) and np.count_nonzero(q[np.setdiff1d(s,ss)])==0
# Fixed Sz=0 and complement invariance imply all one-site X/Y/Z expectations zero.
for i in range(16):
 assert sum(int(a)*int(b)for a,b in zip(q,apply(q,i,2)))==0
 assert not np.any(q*apply(q,i,0)) and not np.any(q*apply(q,i,1))
def dot(a,b):return sum(int(x)*int(y)for x,y in zip(a,b))
# independent exact direct bond summation equals sparse K1 matrix.
tot=sum(dot(q,apply(apply(q,i,0),j,0))-dot(q,apply(apply(q,i,1),j,1))+dot(q,apply(apply(q,i,2),j,2))for i,j in B1)
assert tot==dot(q,K1@q)
rows=[]
for j,l,k in [(F(9,10),F(-102231992549,200000000000),F(13,20)),(F(1),F(-106772222457,200000000000),F(7,10))]:
 U=j*energy;C=(U-l)/(6*(j-k));assert C<0
 rows.append(dict(J=str(j),upper=str(U),upper_decimal=float(U),lower_dependency=str(l),dependency_J=str(k),Cdiag_upper=str(C),Cdiag_upper_decimal=float(C)))
print("CERT",json.dumps(dict(rows=rows,local_E=str(energy),norm=norm,local_K_num=tot,q_sha=hashlib.sha256(q.astype('<i8').tobytes()).hexdigest(),internal_diagonal_bonds=96,seam_diagonal_bonds=32,cross_NN=128)),flush=True)
print("WITNESS",base64.b85encode(zlib.compress(q[ss].astype('<i8').tobytes(),9)).decode(),flush=True)
