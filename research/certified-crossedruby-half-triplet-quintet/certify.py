from fractions import Fraction as F
from itertools import product,combinations,combinations_with_replacement
from math import comb,prod,factorial
from collections import Counter
import sympy as sp,json
U=F('-0.493540241');L=F('-0.541');MU=4*(U+F(3,4));ML=4*(L+F(3,4))
def block(js,sets):
 B=[k for k in product(*(range(j+1)for j in js))if 2*sum(k)==sum(js)+1]
 n=len(B);idx={k:i for i,k in enumerate(B)}
 G=sp.diag(*(prod(comb(j,k)for j,k in zip(js,ks))for ks in B))
 def cas(ind):
  C=sp.zeros(n)
  for i,ks in enumerate(B):
   d=sum(F(js[p]*(js[p]+2),4)for p in ind)
   for p,q in combinations(ind,2):
    d+=F((2*ks[p]-js[p])*(2*ks[q]-js[q]),2)
    for r,s in ((p,q),(q,p)):
     if ks[r]<js[r] and ks[s]>0:
      z=list(ks);z[r]+=1;z[s]-=1
      C[idx[tuple(z)],i]=(ks[r]+1)*(js[s]-ks[s]+1)
   assert d.denominator==1
   C[i,i]=int(d)
  assert G*C==C.T*G
  return C
 I=sp.eye(n);Csum=sp.zeros(n);Psum=[sp.zeros(n)for _ in range(3)]
 for ind in sets:
  C=cas(ind)
  P=[(C-2*I)*(C-6*I)/12,C*(6*I-C)/8,C*(C-2*I)/24]
  assert sum(P,sp.zeros(n))==I
  assert 2*P[1]+6*P[2]==C
  for j,v in enumerate(P):
   assert v*v==v and G*v==v.T*G and C*v==j*(j+1)*v
  Csum+=C
  for j,v in enumerate(P):Psum[j]+=v
 return G,Csum,Psum
tri={abc:block((1,1,1)+tuple(2*a for a in abc),[(i,(i+1)%3,3+i)for i in range(3)])for abc in combinations_with_replacement(range(2),3)}
pair={ab:block((1,)+tuple(2*a+1 for a in ab),[(0,1),(0,2)])for ab in combinations_with_replacement(range(2),2)}
assert sum(G.rows*factorial(3)//prod(factorial(n)for n in Counter(abc).values())for abc,(G,C,P)in tri.items())==comb(9,5)
# outer triples j=1/2 twice, j=3/2 once
assert sum(G.rows*factorial(2)//prod(factorial(n)for n in Counter(ab).values())*prod(2 if a==0 else 1 for a in ab)for ab,(G,C,P)in pair.items())==comb(7,4)
print('complete triangle and pair Mz=1/2 census',[(k,G.rows)for k,(G,C,P)in tri.items()],[(k,G.rows)for k,(G,C,P)in pair.items()])
def psd(A):
 assert A==A.T
 n=A.rows;A=[[F(x)for x in row]for row in A.tolist()]
 piv=[]
 for i in range(n):
  d=A[i][i];assert d>=0,(i,d)
  piv.append(d)
  if d==0:
   assert all(A[i][j]==0 for j in range(i+1,n));continue
  for j in range(i+1,n):
   for k in range(j,n):
    A[j][k]-=A[i][j]*A[i][k]/d;A[k][j]=A[j][k]
 return {'zero_pivots':sum(x==0 for x in piv),'min_positive':str(min((x for x in piv if x>0),default=F(0)))}
def cert(blocks,w,lam,c):
 out=[]
 for k,(G,C,P)in blocks.items():
  n=G.rows
  res=psd(G*(sp.Rational(c)*sp.eye(n)+sp.Rational(lam)*C-sum((sp.Rational(x)*v for x,v in zip(w,P)),sp.zeros(n))))
  out.append(dict(sector=k,n=n,**res))
 return out
def up(x,S=10**12):return -F((-x).numerator*S//(-x).denominator,S)
def lo(x,S=10**12):return -up(-x,S)
# For w·p <=c/n + λ μ. use upper MU if λ>=0, lower ML if λ<0.
tests=[
 ('triangle p1 lower',tri,3,(0,-1,0),F(1,12),F(-7,6)),
 ('triangle p2 upper',tri,3,(0,0,1),F(7,36),F(-7,18)),
 ('triangle p0 upper universal',tri,3,(1,0,0),F(0),F(2)),
 ('triangle p0 upper refined',tri,3,(1,0,0),F(-1,9),F(20,9)),
 ('triangle p0 <=8/3 p1',tri,3,(1,F(-8,3),0),F(0),F(0)),
 ('triangle p1 all-T support',tri,3,(0,-1,0),F('.059'),F('-1.0038433')),
 ('pair p1 lower',pair,2,(0,-1,0),F(1,16),F(-9,16)),
 ('pair p2 upper',pair,2,(0,0,1),F(3,16),F(-3,16)),
 ('basic p0 lower',tri,3,(-1,0,0),F(1,2),F(-3)),
 ('basic p1 upper',tri,3,(0,1,0),F(1,2),F(0)),
]
rows=[]
for name,blocks,n,w,l,c in tests:
 V=up(c/n+l*(MU if l>=0 else ML))
 r=cert(blocks,w,l,c)
 rows.append(dict(name=name,w=list(map(str,w)),n=n,lambda_=str(l),c=str(c),ground_upper=str(V),cert=r))
 print(name,V,float(V),flush=True)
# Confirm one unconditional no-P2 local witness: (0,0,0) entire triplet-core sector has P2sum=0 and eigenvalue Csum3.
G,C,P=tri[0,0,0];assert P[2]==sp.zeros(G.rows) and (C-3*sp.eye(G.rows)).nullspace()
# No P1 local support proof via exact kernel of P1sum, check P0 annihilation and Csum18.
kernel=[]
for abc,(G,C,P)in tri.items():
 K=P[1].nullspace()
 if K:
  Q=sp.Matrix.hstack(*K)
  assert P[0]*Q==sp.zeros(G.rows,Q.cols) and (C-18*sp.eye(G.rows))*Q==sp.zeros(G.rows,Q.cols)
 kernel.append(dict(sector=abc,dimension=len(K)))
print('joint no-P1 kernel',kernel)
print('RESULT',json.dumps(dict(U=str(U),L=str(L),MU=str(MU),ML=str(ML),rows=rows,kernel=kernel),separators=(',',':')))
