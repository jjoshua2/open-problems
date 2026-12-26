from itertools import product
from collections import defaultdict
# Exact Gaussian integer Pauli word algebra at L4, all phases roots of unity.
L=4;N=16;zero=(0,)*N;coords=list(product(range(L),repeat=2))
def addz(a,b):return(a[0]+b[0],a[1]+b[1])
def negz(a):return(-a[0],-a[1])
def mulz(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def conj(a):return(a[0],-a[1])
phase=[(1,0),(0,1),(-1,0),(0,-1)]
def clean(d):return {w:z for w,z in d.items()if z!=(0,0)}
def add(A,B):
 d=defaultdict(lambda:(0,0),A)
 for w,v in B.items():d[w]=addz(d[w],v)
 return clean(d)
def scale(A,c):return clean({w:mulz(v,c)for w,v in A.items()})
def wordmul(w,v):
 p=0;u=[]
 for a,b in zip(w,v):
  if a==0:u.append(b)
  elif b==0:u.append(a)
  elif a==b:u.append(0)
  else:
   u.append(6-a-b)
   p+=(1 if (a,b)in [(1,2),(2,3),(3,1)]else -1)
 return tuple(u),phase[p%4]
def mul(A,B):
 D=defaultdict(lambda:(0,0))
 for w,a in A.items():
  for v,b in B.items():
   u,c=wordmul(w,v);D[u]=addz(D[u],mulz(mulz(a,b),c))
 return clean(D)
def comm(A,B):return add(mul(A,B),scale(mul(B,A),(-1,0)))
def dagger(A):return {w:conj(v)for w,v in A.items()}
def local(i,a):
 w=list(zero);w[i]=a;return tuple(w)
def mode(a,k):
 return {local(i,a):phase[sum(x*y for x,y in zip(k,r))%4]for i,r in enumerate(coords)}
def subk(a,b):return tuple(x-y for x,y in zip(a,b))
def bond(i,j,a):
 w=list(zero);w[i]=w[j]=a;return tuple(w)
# full actual literal L4 ordinary periodic distinct edges with J2=1/2
E={}
for x,y in coords:
 i=coords.index((x,y))
 for dx,dy,J in [(1,0,2),(0,1,2),(1,1,1),(1,-1,1)]:
  j=coords.index(((x+dx)%L,(y+dy)%L));e=tuple(sorted((i,j)));assert e not in E;E[e]=J
assert len(E)==64 and sum(v==2 for v in E.values())==32
H8={bond(i,j,a):(J,0)for (i,j),J in E.items()for a in (1,2,3)}
for Q in [(2,2),(2,0),(0,2)]:
 Y=mode(2,tuple(-x for x in Q));assert Y==dagger(Y)
 for k in [(1,0),(1,1),(2,1),(2,2),(3,1)]:
  C=mode(3,k);X=mode(1,subk(Q,k));A=mul(X,Y)
  assert comm(C,A)==scale(add(mul(Y,Y),scale(mul(X,dagger(X)),(-1,0))),(0,2))
  assert comm(Y,dagger(X))==scale(mode(3,k),(0,-2))
  lhs=comm(comm(C,H8),dagger(C));rhs={}
  for (i,j),J in E.items():
   a=phase[sum(x*y for x,y in zip(k,coords[i]))%4];b=phase[sum(x*y for x,y in zip(k,coords[j]))%4]
   d=addz(a,negz(b));norm=d[0]**2+d[1]**2
   for spin in (1,2):
    if norm:rhs[bond(i,j,spin)]=(-4*J*norm,0)
  assert lhs==rhs
 # parseval for X†X and XX† full sum of raw σ_q = N² I
 LHS={};RHS={}
 for k in product(range(4),repeat=2):
  X=mode(1,subk(Q,k));LHS=add(LHS,mul(dagger(X),X));RHS=add(RHS,mul(X,dagger(X)))
 assert LHS==RHS=={zero:(N*N,0)}
print("L4 exact Gaussian integer Pauli: 15 operator commutator controls, 3 full Parseval controls, actual 64 bonds PASS")
