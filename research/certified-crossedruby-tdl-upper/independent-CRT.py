
import numpy as np
from fractions import Fraction as F
from itertools import product,combinations
from pathlib import Path
from math import isqrt,prod
import json,hashlib
ROOT=Path("qmbl_crossedruby_upper")
D=[(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)]
# Independent triangular ring geometry from published Fig1 b,d.
# Enumerate undirected neighbors by axial displacement, no forward-stencil reuse.
def geom(R,L=12):
 R=list(map(tuple,R));assert set(R)==set(product(range(2),repeat=2))
 rings=list(product(range(L),repeat=2));loc={tuple(x):i for i,x in enumerate(R)}
 site=lambda p,k:(p[0],p[1],k)
 def direction(a,b):
  z=tuple((x-y)%L for x,y in zip(b,a))
  ds=[k for k,t in enumerate(D) if tuple(x%L for x in t)==z]
  assert len(ds)<=1
  return ds[0] if ds else None
 H=set();B=set();Lk=[]
 for p in rings:
  for a,b in combinations(range(6),2):
   if (b-a)%6 in [1,5]:H.add((site(p,a),site(p,b)))
 for p,q in combinations(rings,2):
  k=direction(p,q)
  if k is None:continue
  for a,b in product([k,(k+1)%6],[(k+3)%6,(k+4)%6]):
   e=tuple(sorted((site(p,a),site(q,b))));assert e not in H;H.add(e)
   if (p[0]//2,p[1]//2)==(q[0]//2,q[1]//2):B.add(e)
 for p,q in combinations(R,2):
  k=direction(p,q)
  if k is not None:Lk.append((loc[p],loc[q],k))
 from collections import Counter
 deg=Counter(a for e in H for a in e)
 assert len(H)==18*L*L and len(B)==20*(L//2)**2 and len(Lk)==5 and len(deg)==6*L*L and set(deg.values())=={6}
 print("GEOM",L,len(H),len(B),len(Lk),flush=True)
 return Lk
# Independent direct spin operator matrices on full ring states; reverse-digit
# storage convention check by actual base-d least-significant site indexing.
def matrices(V,d):
 N=d**6;ids=range(N);powers=[d**k for k in range(6)];digits=np.array([[x//p%d for p in powers]for x in ids])
 H=np.zeros((N,N),dtype=np.int64)
 ZZ=[];PP=[]
 for i in range(6):
  y=np.zeros((N,N),dtype=np.int64);z=np.zeros_like(y)
  for j in ids:
   z[j,j]=2*int(digits[j,i])-1 if d==2 else int(digits[j,i])-1
   if digits[j,i]<d-1:y[j+powers[i],j]=1
  ZZ.append(V.T@z@V);PP.append(V.T@y@V)
 for j in ids:
  for i in range(6):
   a=i;b=(i+1)%6;u=int(digits[j,a]);v=int(digits[j,b])
   H[j,j]+=(2*u-1)*(2*v-1)if d==2 else(u-1)*(v-1)
   for s in [-1,1]:
    if 0<=u+s<d and 0<=v-s<d:H[j+s*(powers[a]-powers[b]),j]+=2 if d==2 else 1
 assert np.array_equal(H,H.T) and np.max(np.abs(H).sum(axis=1))<=24
 assert N*24*int(np.max(abs(V)))**2<2**63
 return V.T@V,V.T@H@V,ZZ,PP
def isprime(p):
 if p%2==0:return False
 return all(p%q for q in range(3,isqrt(p)+1,2))
def primes():
 p=2**23-1
 while True:
  if isprime(p):yield p
  p-=2
def crt(v,m,r,p):return v+m*((r-v)*pow(m,-1,p)%p)
def calc_res(C,Ms,p):
 # All operands are non-negative exact integer residues <p. A BLAS dot
 # length <=32 has exact product AND every partial sum <2^53.
 assert len(Ms)==4 and C.ndim==4 and C.shape[0]*(p-1)**2<2**53
 T=C%p
 for a,M in enumerate(Ms):
  A=(M%p).astype(np.float64);X=np.moveaxis(T,a,0)
  Y=A@X.reshape(A.shape[1],-1).astype(np.float64)
  assert np.max(Y)<2**53 and np.array_equal(Y,np.rint(Y))
  T=np.moveaxis((Y.astype(np.int64)%p).reshape(X.shape),0,a)
 # Final dot modulo per term, safely sum in chunks of <=1024.
 x=C.ravel()%p;y=T.ravel()
 r=0
 assert 1024*(p-1)**2<2**63
 for i in range(0,len(x),1024):r=(r+int(np.dot(x[i:i+1024],y[i:i+1024])))%p
 return r
def check(fname):
 f=np.load(ROOT/fname);V=f['v'].astype(np.int64);C=f['c'].astype(np.int64);d=int(f['dim']);K=len(f['j']);assert C.shape==(K,)*4 and K<=32
 # Independent explicit nonzero support: physical basis magnetic sum, signed flip, coefficient total M.
 assert int(f['scale'])==2**20 and int(f['parity']) in (-1,1)
 j=f['j'];sgn=f['sgn'];M=f['M'];assert np.array_equal(np.sort(j),np.arange(K)) and set(sgn)=={-1,1} and np.array_equal(M[j],-M)
 dM=np.array([sum(x//d**r%d for r in range(6))-3*(d-1)for x in range(d**6)])
 for a in range(K):
  assert np.all(V[dM!=M[a],a]==0)
  assert np.array_equal(V[:,j[a]],sgn[a]*V[::-1,a])
 for a,b,c,e in zip(*np.nonzero(C)):
  assert M[a]+M[b]+M[c]+M[e]==0
  assert C[j[a],j[b],j[c],j[e]]==int(f['parity'])*C[a,b,c,e]*sgn[a]*sgn[b]*sgn[c]*sgn[e]
 G,H,Z,P=matrices(V,d);links=geom(f['R'])
 terms=[]
 for i in range(4):ms=[G]*4;ms[i]=H;terms.append((1,ms))
 for i,j,k in links:
  a,b=k,(k+1)%6;y,z=(k+3)%6,(k+4)%6
  ms=[G]*4;ms[i]=Z[a]+Z[b];ms[j]=Z[y]+Z[z];terms.append((1,ms))
  for swap in [False,True]:
   A=P[a]+P[b];B=P[y]+P[z]
   ms=[G]*4;ms[i]=A.T if swap else A;ms[j]=B if swap else B.T;terms.append(((2 if d==2 else 1),ms))
 denbound=sum(abs(int(x))for x in C.ravel())**2*int(np.max(abs(G)))**4
 numbound=sum(abs(int(x))for x in C.ravel())**2*sum(fac*prod(int(np.max(abs(M)))for M in ms)for fac,ms in terms)
 assert denbound>0 and numbound>0
 mod=1;N=0;Q=0;npr=0
 for p in primes():
  a=calc_res(C,[G]*4,p)
  b=sum(fac*calc_res(C,ms,p)for fac,ms in terms)%p
  Q=crt(Q,mod,a,p);N=crt(N,mod,b,p);mod*=p;npr+=1
  if mod>2*max(denbound,numbound):break
 if N>mod//2:N-=mod
 assert 0<Q<=denbound and abs(N)<=numbound
 E=F(N,Q*24*(4 if d==2 else 1))
 expect=json.loads((ROOT/'exact_replay.json').read_text());r=[a for a in expect if int(a['dim'])==d][0];assert E==F(r['physical_hi'])==F(r['physical_lo'])
 dd=json.loads((ROOT/'directed_replay.json').read_text());r2=[a for a in dd if int(a['dim'])==d][0];assert F(r2['physical_lo'])<=E<=F(r2['physical_hi'])
 print("CRT PASS",fname,npr,mod.bit_length(),denbound.bit_length(),numbound.bit_length(),str(N),str(Q),str(E),float(E),hashlib.sha256((ROOT/fname).read_bytes()).hexdigest(),flush=True)
for fname in ["witness_one.npz","witness_half.npz"]:check(fname)
# Independent exact Marshall row floor using frozen q (not a regenerated eigensolve).
for r in json.loads((ROOT/"ring_floors.json").read_text()):
 d=r["dim"];q=np.asarray(r["q"],dtype=np.int64);basis=[v for v in product(range(d),repeat=6)if sum(v)==3*(d-1)]
 assert len(q)==len(basis) and int(min(q))>0
 lookup={v:i for i,v in enumerate(basis)};A=np.zeros((len(q),)*2,dtype=np.int64)
 for i,v in enumerate(basis):
  for a in range(6):
   b=(a+1)%6;x=v[a];y=v[b];A[i,i]+=(2*x-1)*(2*y-1)if d==2 else (x-1)*(y-1)
   for s in [-1,1]:
    if 0<=x+s<d and 0<=y-s<d:
     t=list(v);t[a]+=s;t[b]-=s
     # each bond flips one bipartite sublattice digit by ±1, Marshall sign -=1.
     A[i,lookup[tuple(t)]]-=2 if d==2 else 1
 assert np.array_equal(A,A.T) and np.max(A-np.diag(np.diag(A)))<=0
 assert len(q)*int(np.max(abs(A)))*int(np.max(q))<2**63
 ratios=[F(int(x),int(y))for x,y in zip(A@q,q)]
 L=min(ratios)/6/(4 if d==2 else 1);assert L==F(r["ratio_min"])
 floor=F((10**9*L)//1,10**9);assert floor==F(r["physical_per_site_floor"])
 # Positivity: scaled symmetric diag dominance by positive exact witness.
 print("RING FLOOR PASS",d,str(floor),str(L),flush=True)
