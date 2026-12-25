import numpy as np
from scipy.sparse import coo_matrix,diags,csr_matrix
from scipy.sparse.linalg import eigsh
from itertools import product,combinations
from fractions import Fraction as F
from collections import Counter
from math import isqrt
import hashlib,json
L=4;N=16;P=list(product(range(L),repeat=2));I={p:i for i,p in enumerate(P)}
ss=np.array([sum(1<<i for i in c)for c in combinations(range(N),8)],np.int64);ix={int(s):i for i,s in enumerate(ss)}
# Full K=4H spin-1/2 exact integer Pauli matrix on all 12,870 Sz=0 basis words.
def mat(w):
 r=[];c=[];v=[];diag=np.zeros(len(ss),dtype=np.int64)
 for (i,j),a in w.items():
  assert int(a)==a
  if not a:continue
  f=((ss>>i)^(ss>>j))&1;ii=np.flatnonzero(f);jj=[ix[int(ss[k]^(1<<i)^(1<<j))]for k in ii]
  r.extend(ii);c.extend(jj);v.extend([2*a]*len(ii));diag+=a*(1-2*f)
 r.extend(range(len(ss)));c.extend(range(len(ss)));v.extend(diag)
 K=coo_matrix((v,(r,c)),shape=(len(ss),)*2,dtype=np.int64).tocsr();assert (K-K.T).nnz==0
 return K
def bonds(dx,dy):
 out={}
 for i,(x,y)in enumerate(P):
  j=I[((x+dx)%L,(y+dy)%L)];k=tuple(sorted((i,j)));assert k not in out;out[k]=1
 return out
B1=bonds(1,0)|bonds(0,1);B2=bonds(1,1)|bonds(1,-1);assert len(B1)==len(B2)==2*N and set(B1).isdisjoint(B2)
K1=mat(B1);K2=mat(B2)
# Independent geometry by unordered coordinate differences modulo L.
for i,j in combinations(range(N),2):
 x,y=P[i];u,v=P[j];dx=min((x-u)%L,(u-x)%L);dy=min((y-v)%L,(v-y)%L)
 assert ((i,j)in B1)==(dx+dy==1) and ((i,j)in B2)==(dx==dy==1)
def perm(f):
 p=[I[f(x,y)]for x,y in P];assert sorted(p)==list(range(N))
 out=np.zeros(len(ss),np.int64)
 for i,j in enumerate(p):out|=((ss>>i)&1)<<j
 return np.array([ix[int(t)]for t in out])
gs=[perm(lambda x,y:((x+2)%4,y)),perm(lambda x,y:(x,(y+2)%4)),perm(lambda x,y:((-x)%4,y)),perm(lambda x,y:(x,(-y)%4)),np.array([ix[int(s^65535)]for s in ss])]
id0=np.arange(len(ss));G=[id0]
for g in gs:
 assert np.array_equal(g[g],id0)and all(np.array_equal(g[h],h[g])for h in G)
 assert all((K[g,:][:,g]-K).nnz==0 for K in [K1,K2])
 G+= [g[h]for h in G]
assert len({g.tobytes()for g in G})==32
def proj(char):
 signs=[(-1)**((char&i).bit_count())for i in range(32)];seen=set();r=[];c=[];v=[];n=0
 for i in range(len(ss)):
  if i in seen:continue
  orb=[int(g[i])for g in G];seen.update(orb);z=Counter()
  for t,s in zip(orb,signs):z[t]+=s
  z={k:v for k,v in z.items()if v}
  if z:
   d=abs(next(iter(z.values())));assert all(abs(v)==d for v in z.values())
   for k,w in z.items():r.append(k);c.append(n);v.append(w//d)
   n+=1
 V=coo_matrix((v,(r,c)),shape=(len(ss),n),dtype=np.int64).tocsr()
 assert all((V[g,:]-(-1)**((char>>j)&1)*V).nnz==0 for j,g in enumerate(gs))
 D=V.T@V;assert D.nnz==n and np.min(D.diagonal(),initial=1)>0
 return V,D.diagonal()
blocks=[proj(c)for c in range(32)]
assert sum(V.shape[1]for V,d in blocks)==len(ss);print("BLOCK DIMS",[V.shape[1]for V,d in blocks],flush=True)
# Exact symmetry congruence of both Hamiltonian terms; independent reconstruction
# of each entry from original K and group orbit support is already V.T K V.
small=[(V,d,(V.T@K1@V).toarray(),(V.T@K2@V).toarray())for V,d in blocks]
def gram(A):
 assert A.dtype==np.int64 and np.array_equal(A,A.T);d=int(np.max(np.diag(A)));S=2**14
 while d*S*S>=2**51:S//=2
 assert S>0
 X=A.astype(float);buffer=max(1,float(np.min(np.diag(X)))*1e-5)
 for buf in [buffer*2**k for k in range(28)]:
  try:R=np.rint(np.linalg.cholesky(X-np.eye(len(A))*buf)*S).astype(np.int64)
  except np.linalg.LinAlgError:continue
  # Guard all partial dot products and R^2 row totals in exact binary64 integer range.
  sums=np.zeros(len(R),dtype=np.int64)
  for k in range(0,len(R),128):
   t=R[:,k:k+128];assert int(np.max(abs(t)))**2*t.shape[1]<2**63;v=np.sum(t*t,axis=1);assert int(np.max(v))<2**53 and int(np.max(sums))<2**53;sums+=v
  assert int(np.max(sums))<2**53
  rr=R.astype(float);Q=rr@rr.T;assert np.array_equal(Q,np.rint(Q))and np.max(abs(Q))<2**53
  assert int(np.max(abs(A)))*S*S+int(np.max(sums))<2**63
  D=A*S*S-Q.astype(np.int64);assert np.array_equal(D,D.T)and int(np.max(abs(D)))*len(D)*2<2**63
  m=int(np.min(2*np.diag(D)-np.sum(abs(D),axis=1)))
  if m>0:return m,S
 raise AssertionError(("Gram residual not PSD",A.shape,d,S))
def dot(a,b):return sum(int(x)*int(y)for x,y in zip(a,b,strict=True))
def Q(a,b):
 signs=[(-1)**(a*x+b*y)for x,y in P];return mat({(i,j):2*signs[i]*signs[j]for i,j in combinations(range(N),2)})+diags(np.full(len(ss),3*N,dtype=np.int64),dtype=np.int64)
def D(a,b):
 out={}
 for i,(x,y)in enumerate(P):
  j=I[((x+a)%4,(y+b)%4)];k=tuple(sorted((i,j)));out[k]=(-1)**(a*x+b*y)
 return mat(out)
ops=[Q(1,1),Q(1,0),Q(0,1),D(1,0),D(0,1),Q(0,0)]
def ceil_sqrt(r,scale=10**12):
 x=(r.numerator*scale*scale+r.denominator-1)//r.denominator
 z=isqrt(x);z+=z*z<x
 return F(z,scale)
def dec_lower(x,scale=10**9):return F(x.numerator*scale//x.denominator,scale)
def dec_upper(x,scale=10**9):return -dec_lower(-x,scale)
for J in map(F,[".4",".48",".5",".52",".55",".6"]):
 den=J.denominator;num=J.numerator;K=(K1*den+K2*num).tocsr();scale=4*den
 e,v=eigsh(K.astype(float)/scale,k=3,which="SA",tol=1e-11,v0=np.random.default_rng(123).normal(size=len(ss)));u=v[:,0]
 order=u@u;char=sum((int(u@u[g]<0)<<j)for j,g in enumerate(gs))
 assert all(abs(abs(u@u[g])-1)<1e-7 for g in gs)
 V,gd=blocks[char];r=(V.T@u)/gd
 # floor of 75% of numerical spectral gap, on exact scale, then certify.
 muint=int(np.floor((e[0]+.75*(e[1]-e[0]))*scale));mu=F(muint,scale)
 # q0 low precision rank-one lifting vector; no need normalized or exact ground
 # candidate. Positive rank-one lift on full sector by 2*q0 q0^T /2^24.
 r0=np.rint(r*2**12).astype(np.int64);q0=V@r0;d0=dot(q0,q0);assert d0>0
 margins=[]
 for c,(T,g,A,B)in enumerate(small):
  C=A*den+B*num-np.diag(g*muint)
  if c==char:
   t=g*r0
   # exact integer congruence scaled 2^24.
   assert int(np.max(abs(C)))*2**24+2*scale*int(np.max(abs(t)))**2<2**62
   C=C*2**24+2*scale*np.outer(t,t)
  m,S=gram(C);margins.append((m,S))
 # H+rank1 >= mu on Sz=0, so lambda2>=mu by variational min-max.
 r1=np.rint(r*2**28).astype(np.int64);q=V@r1;D0=dot(q,q)
 assert D0>0 and all(int(x)==0 or s.bit_count()==8 for s,x in zip(map(int,ss),q))
 Kq=K@q;nrg=dot(q,Kq);Eq=F(nrg,scale*D0);assert Eq<mu
 R=sum((int(x)*D0-int(y)*nrg)**2for x,y in zip(Kq,q))
 res2=F(R,scale*scale*D0**3)
 trace=ceil_sqrt(res2/(mu-Eq)**2);assert trace<1
 values=[]
 for k,O in enumerate(ops):
  Oq=O@q
  if k in (3,4):x=F(dot(Oq,Oq),16*N*N*D0);radius=F(9,16)*trace
  else:x=F(dot(q,Oq),4*N*N*D0);radius=F(5,16)*trace
  low=max(F(0),dec_lower(x-radius));up=dec_upper(x+radius)
  values.append(dict(lo=str(low),hi=str(up),rayleigh=str(x)))
 assert F(values[-1]["hi"])<F(2,N*N) # all ground multiplets have integer total spin, cert singlet.
 out=dict(J=str(J),n=16,mu=str(mu),Etrial=str(Eq),gap_to_second_at_least=str(mu-Eq),norm=D0,residual2=str(res2),trace=str(trace),char=char,q0norm=d0,gram_min=min(m for m,s in margins),block_margins=margins,obs=values,trial_hash=hashlib.sha256(q.astype("<i8").tobytes()).hexdigest(),lift_hash=hashlib.sha256(q0.astype("<i8").tobytes()).hexdigest())
 print("CERT",json.dumps(out),flush=True)
 print("DECIMAL",float(J),[tuple(float(F(a[k]))for k in ("lo","hi"))for a in values],flush=True)
 # compact exact integer data: only nonzero orbit coefficients, in deterministic order
 import base64,zlib
 witness=base64.b85encode(zlib.compress(np.stack((r0,r1)).astype("<i8").tobytes(),9)).decode()
 print("WITNESS",str(J),len(r0),witness,flush=True)
