from collections import defaultdict
from itertools import product
# Literal integer mode operators in spin-first order.
def act(x,i,dag):
 on=(x>>i)&1
 if on==dag:return None
 return x^(1<<i),(-1)**((x&((1<<i)-1)).bit_count())
def mon(x,ops):
 s=1
 for i,d in reversed(ops):
  y=act(x,i,d)
  if y is None:return None
  x,t=y;s*=t
 return x,s
def add(A,B,scale=1):
 R=defaultdict(int,A)
 for x,v in B.items():R[x]+=scale*v
 return {x:v for x,v in R.items()if v}
def apply(L,r):
 R=defaultdict(int)
 for x,v in r.items():
  for y,w in L(x).items():R[y]+=v*w
 return {x:v for x,v in R.items()if v}
def comm(A,B,x):return add(apply(A,B(x)),apply(B,A(x)),-1)
def funcs(n,E,sg,u):
 def K(x):
  R=defaultdict(int)
  for i,j in E:
   for k in (0,n):
    for a,b in [(i+k,j+k),(j+k,i+k)]:
     y=mon(x,[(a,1),(b,0)])
     if y:R[y[0]]-=y[1]
  return {x:v for x,v in R.items()if v}
 def H(x):return add(K(x),{x:u*((x&((1<<n)-1))&(x>>n)).bit_count()})
 def C(x):return add(H(x),{x:-u*x.bit_count()//2}) if u%2==0 else (_ for _ in ()).throw(Exception())
 def P(x):
  R=defaultdict(int)
  for i,s in enumerate(sg):
   y=mon(x,[(i,1),(n+i,1)])
   if y:R[y[0]]+=s*y[1]
  return {x:v for x,v in R.items()if v}
 def M(x):
  R=defaultdict(int)
  for i,s in enumerate(sg):
   y=mon(x,[(n+i,0),(i,0)])
   if y:R[y[0]]+=s*y[1]
  return {x:v for x,v in R.items()if v}
 def z2(x):return {x:x.bit_count()-n} if x.bit_count()!=n else {}
 def Sz2(x):
  v=(x&((1<<n)-1)).bit_count()-(x>>n).bit_count()
  return {x:v}if v else {}
 return H,C,P,M,z2,Sz2
def scaled(A,k):return {x:v*k for x,v in A.items()if v*k}
for n,E,sg in [(4,[(0,1),(0,2),(1,3),(2,3)],[1,-1,-1,1]),(6,[(0,1),(1,2),(3,4),(4,5),(0,3),(1,4),(2,5)],[1,-1,1,-1,1,-1])]:
 for u in (2,4,6,8):
  H,C,P,M,z,Sz=funcs(n,E,sg,u)
  for x in range(1<<(2*n)):
   assert comm(P,M,x)==z(x)
   assert comm(z,P,x)==scaled(P(x),2) and comm(z,M,x)==scaled(M(x),-2)
   assert comm(Sz,P,x)==comm(Sz,M,x)=={}
   assert comm(H,P,x)==scaled(P(x),u) and comm(H,M,x)==scaled(M(x),-u)
   assert comm(C,P,x)==comm(C,M,x)=={}
  print("PASS",n,u,1<<(2*n),"columns")
# Non-bipartite triangle and wrong staggering fail the commuting relation.
for n,E,sg in [(3,[(0,1),(1,2),(2,0)],[1,-1,1]),(4,[(0,1),(0,2),(1,3),(2,3)],[1,1,1,1])]:
 H,C,P,M,z,Sz=funcs(n,E,sg,4)
 fails=sum(bool(comm(C,P,x))for x in range(1<<(2*n)))
 assert fails>0;print("negative geometry/staggering fails",n,fails)
# Actual square periodic NN bipartite seam census.
E={tuple(sorted(((x,y),((x+dx)%8,(y+dy)%8))))for x,y in product(range(8),repeat=2)for dx,dy in [(1,0),(0,1)]}
assert len(E)==128 and all((sum(a)+sum(b))%2==1 for a,b in E)
print("actual P8x8 exact128 NN valid bipartition; AP real signs also preserve algebra but no AP transfer claimed")
