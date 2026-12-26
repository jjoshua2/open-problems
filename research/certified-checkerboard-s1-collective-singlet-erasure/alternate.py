from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter
from math import lcm,isqrt,factorial
import numpy as np, sympy as sy, json
# Build singlet projectors from raising-map nullspace, independent of author's H polynomial.
def projector(n):
 S=list(product((-1,0,1),repeat=n)); Z=[x for x in S if sum(x)==0]; P=[x for x in S if sum(x)==1]; at={x:i for i,x in enumerate(P)}
 R=sy.zeros(len(P),len(Z))
 for j,v in enumerate(Z):
  for k in range(n):
   if v[k]<1:
    u=list(v);u[k]+=1;R[at[tuple(u)],j]+=1
 V=sy.Matrix.hstack(*R.nullspace()); J=V*(V.T*V).inv()*V.T
 d=lcm(*map(int,[x.q for x in J])); M=sy.zeros(3**n)
 inds=[S.index(x) for x in Z]
 for i,j in product(range(len(Z)),repeat=2): M[inds[i],inds[j]]=J[i,j]*d
 assert M*M==d*M and M.trace()==V.cols*d
 return S,M,d,V.cols
S,P,d,r=projector(4); assert r==3
Pint=np.array(P.tolist(),dtype=np.int64); assert 81*int(abs(Pint).max())**2<2**50
for k,a,b in product(range(4),range(3),range(3)):
 X=np.zeros((81,81),np.int64);ix={v:j for j,v in enumerate(S)}
 for j,v in enumerate(S):
  if v[k]==b-1:
   u=list(v);u[k]=a-1;X[ix[tuple(u)],j]=1
 assert np.array_equal(3*Pint@X@Pint,d*Pint if a==b else np.zeros_like(Pint))
_,Q,d3,r3=projector(3);assert r3==1
print('rank and exact matrix units',r,d,r3,d3,flush=True)
# Independent exact geometry: direct bond construction, opposite covers and double commutator count.
for n in (6,10,14):
 for p in (0,1):
  A=[];B=[];sites=list(product(range(n),repeat=2))
  for x,y in sites:
   if (x+y)%2==p:
    (A if x%2==0 else B).append(frozenset(((x+i)%n,(y+j)%n)for i,j in product((0,1),repeat=2)))
  for c in (A,B): assert Counter(v for t in c for v in t)==Counter(sites)
  bonds=Counter(tuple(sorted(e)) for t in A+B for e in combinations(t,2));assert len(bonds)==3*n*n and set(bonds.values())=={1}
  for X,Y in ((A,B),(B,A)):
   adj=[[a for a in X if a&b]for b in Y];assert all(len(a)==4 and all(len(x&b)==1 for x in a) for a,b in zip(adj,Y));assert set(Counter(x for a in adj for x in a).values())=={4}
  for e in bonds:
   inn=[t for t in A+B if t.intersection(e)]
   assert len(inn)<=4
   outer=sum(sum(bool(t.intersection(set(e)|set(u)))for t in A+B)for u in inn)
   assert outer<=48
 print('geometry and commutator',n,flush=True)
# Direct literal pair singlet embedding plus integer central spin1 matrix, enumerated Mz0 in reverse order.
V=[v for v in product((1,0,-1),repeat=8) if sum(v)==0]; at={v:i for i,v in enumerate(V)};n=len(V);assert n==1107
idx={s:i for i,s in enumerate(S)}
D=lcm(d,12,1000);H=np.zeros((n,n),np.int64); R=np.zeros_like(H); B=np.zeros_like(H)
# H integer, B scaled by d, R scaled by 12.
for j,v in enumerate(V):
 for a,b in combinations(range(4),2):
  H[j,j]+=v[a]*v[b]
  for z in (-1,1):
   u=list(v);u[a]+=z;u[b]-=z
   if -1<=u[a]<=1 and -1<=u[b]<=1:H[at[tuple(u)],j]+=1
 for a in range(4):
  if v[a]+v[a+4]==0:
   for m in (-1,0,1):
    u=list(v);u[a],u[a+4]=m,-m
    R[at[tuple(u)],j]+=(-1)**(m-v[a]) if m>=v[a] else (-1)**(v[a]-m)
 k=idx[v[:4]]
 for i,s in enumerate(S):
  q=int(P[i,k])
  if q:
   B[at[s+v[4:]],j]+=q
    # complete all Mz0: outside ancilla fixed
assert np.array_equal(H,H.T) and np.array_equal(R,R.T) and np.array_equal(B,B.T)
I=np.eye(n,dtype=np.int64)
A=983*D//1000*I-D//12*R+D//d*B
C=D*H+6331*D//1000*I-5*D//12*R+4*D//d*B
def certified(X):
 # Different proposal and scaling. Reverse ordering; exact integer check only.
 sc=1<<25
 q=np.rint(np.linalg.cholesky(X.astype(float)/D-.00015*I)*sc).astype(np.int64)
 nm=max(sum(int(x)**2 for x in rr)for rr in q);assert nm<2**62
 g=q@q.T;assert np.array_equal(g,g.T)
 minn=None
 for i in range(n):
  diag=int(X[i,i])*sc**2-D*int(g[i,i])
  rad=sum(abs(int(X[i,j])*sc**2-D*int(g[i,j]))for j in range(n)if j!=i)
  m=diag-rad;assert m>0
  minn=m if minn is None else min(minn,m)
 return minn,nm
print('alternate exact DD',D,certified(A),certified(C),flush=True)
# Independent directed endpoint quadratic test on decimal grid via exact integer binary search, no sqrt routine.
U=F('-1.526695408');b=(4*U+F('9.331'))/8;G=F('.983')**2/4
assert b==F(12594603,31250000) and 4*U+7>0
assert sum(F(11,10)**j/factorial(j)for j in range(6))>3
rows=[];M=10**12
for T in map(F,['.005','.01','.02','.03','.05','.08','.1','.12','.14','.16','.18','.2','.25','.3','.4']):
 e=F('1.1')*T;a=b+e/2;c=G*e/2
 def f(x):return x*x-a*b*x-a*c
 win=f(G)>0
 if not win:z=G
 else:
  lo=0;hi=M//4
  while hi-lo>1:
   x=(lo+hi)//2
   if f(F(x,M))>=0:hi=x
   else:lo=x
  z=F(hi,M)
 rows.append([str(T),str(z),win])
print('ground',str(b*b),'geometry',str(G));print('ROWS',json.dumps(rows))
