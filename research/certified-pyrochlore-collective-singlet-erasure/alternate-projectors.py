from itertools import product,combinations
from fractions import Fraction as F
from math import lcm
import numpy as np,sympy as sy
# independent local singlet construction as kernel of total raising in local Mz=0.
def local_projector(d,n):
 S=list(product(range(d),repeat=n));at={x:i for i,x in enumerate(S)}
 m0=n*(d-1)//2;zero=[x for x in S if sum(x)==m0];up=[x for x in S if sum(x)==m0+1];ix={x:i for i,x in enumerate(up)}
 R=sy.zeros(len(up),len(zero))
 for j,x in enumerate(zero):
  for i in range(n):
   if x[i]<d-1:
    y=list(x);y[i]+=1;R[ix[tuple(y)],j]+=1
 # all nonzero raising amplitudes common for d2 and d3.
 V=sy.Matrix.hstack(*R.nullspace());P=V*(V.T*V).inv()*V.T;Full=sy.zeros(d**n)
 for i,x in enumerate(zero):
  for j,y in enumerate(zero):Full[at[x],at[y]]=P[i,j]
 assert Full*Full==Full and Full==Full.T
 return S,at,Full
def raw_matrix(P):
 D=lcm(*(int(x.q)for x in P));return np.array([[int(x*D)for x in row]for row in P.tolist()],dtype=np.int64),D
P4={}
for d in (2,3):
 S,at,P=local_projector(d,4);assert P.trace()==d
 for i in range(4):
  for a,b in product(range(d),repeat=2):
   X=sy.zeros(len(S))
   for j,x in enumerate(S):
    if x[i]==b:
     y=list(x);y[i]=a;X[at[tuple(y)],j]=1
   assert P*X*P==(P/d if a==b else 0*P)
 P4[d]=raw_matrix(P)
 print('independent raising kernel tetra erasure',d,'den',P4[d][1],flush=True)
def make_states(d,n,M):
 S=[x for x in product(range(d),repeat=n)if sum(x)==M];return S,{x:i for i,x in enumerate(S)}
def embed(d,S,at,P,sites):
 local=list(product(range(d),repeat=len(sites)));lr={x:i for i,x in enumerate(local)}
 B=np.zeros((len(S),len(S)),dtype=np.int64)
 for j,x in enumerate(S):
  k=lr[tuple(x[i]for i in sites)]
  for l in np.flatnonzero(P[:,k]):
   y=list(x)
   for a,b in zip(sites,local[int(l)]):y[a]=b
   B[at[tuple(y)],j]+=int(P[l,k])
 return B
def Hmat(d,S,at,sites):
 N=len(S);H=np.zeros((N,N),dtype=np.int64)
 for i,j in combinations(sites,2):
  for k,x in enumerate(S):
   if d==2:
    H[k,k]+=(2*x[i]-1)*(2*x[j]-1)
    if x[i]!=x[j]:
     y=list(x);y[i],y[j]=y[j],y[i];H[at[tuple(y)],k]+=2
   else:
    H[k,k]+=(x[i]-1)*(x[j]-1)
    for z in (-1,1):
     if 0<=x[i]+z<3 and 0<=x[j]-z<3:
      y=list(x);y[i]+=z;y[j]-=z;H[at[tuple(y)],k]+=1
 return H,4 if d==2 else 1
def pairP(d):
 S=list(product(range(d),repeat=2));v=np.array([(-1)**x if x+y==d-1 else 0 for x,y in S],dtype=np.int64);return np.outer(v,v),d
# exact split-limb Gram DD with proposal reserve 1e-4 and fixed scale2^30. All decisions int.
def check(A,D):
 n=A.shape[0];assert np.array_equal(A,A.T);scale=1<<40;base=1<<20
 for eps in (.0001,.00001,.000001,.0000001,.00000001):
  try:
   R=np.rint(np.linalg.cholesky(A.astype(float)/D-eps*np.eye(n))*scale).astype(np.int64);break
  except np.linalg.LinAlgError:continue
 else:raise RuntimeError('proposal failed')
 hi=R//base;lo=R-hi*base;mx=int(np.max(np.abs(hi)));my=int(np.max(np.abs(lo)))
 assert n*mx*mx<2**62 and n*my*my<2**62 and n*mx*my<2**62
 hh=hi@hi.T;ll=lo@lo.T;hl=hi@lo.T
 mn=None
 for i in range(n):
  diag=0;radius=0
  for j in range(n):
   g=int(hh[i,j])*base*base+(int(hl[i,j])+int(hl[j,i]))*base+int(ll[i,j])
   e=int(A[i,j])*scale**2-D*g
   if i==j:diag=e
   else:radius+=abs(e)
  v=diag-radius;assert v>0,(n,i,v)
  mn=v if mn is None else min(mn,v)
 return str(F(mn,D*scale*scale))
for d in (2,3):
 t,L,m,c=(F(8,5),F('-3.218345'),F('.943833'),F(1,2))if d==2 else(F(23,4),F('-10.79515'),F('.983'),F(3))
 pp,pden=P4[d];rp,rden=pairP(d);Ms=range(9)if d==2 else [8]
 for mz in Ms:
  S,at=make_states(d,8,mz);I=np.eye(len(S),dtype=np.int64)
  P=embed(d,S,at,pp,range(4));R=sum((embed(d,S,at,rp,(i,i+4))for i in range(4)),np.zeros_like(I));H,hden=Hmat(d,S,at,range(4));rd=4*rden
  D=lcm(m.denominator,pden,rd)
  A=int(m*D)*I-D//rd*R+D//pden*P
  DD=lcm(hden,(c+L).denominator,((1+t)/rd).denominator,(t/pden).denominator)
  B=DD//hden*H-int((c+L)*DD)*I-int((1+t)*DD/rd)*R+int(t*DD/pden)*P
  print('independent encoded PSD',d,mz,len(S),check(A,D),check(B,DD),flush=True)
# pair comparator d=2, two literal adjacent tetra; independent projector embedding.
d=2;pp,pden=P4[d];t=F(13,2);L=F('-7.381460')
for mz in range(8):
 S,at=make_states(d,7,mz);I=np.eye(len(S),dtype=np.int64)
 H1,h=Hmat(d,S,at,(0,1,2,3));H2,_=Hmat(d,S,at,(0,4,5,6))
 P=embed(d,S,at,pp,(0,1,2,3))-embed(d,S,at,pp,(0,4,5,6));assert len(S)*int(np.max(np.abs(P)))**2<2**55
 P2=P@P;D=lcm(h,L.denominator,(t/(pden*pden)).denominator)
 A=D//h*(H1+H2)-int(t*D/(pden*pden))*P2-int(L*D)*I
 print('independent physical pair PSD',mz,len(S),check(A,D),flush=True)
print('all independent projectors and operator PSD PASS')
