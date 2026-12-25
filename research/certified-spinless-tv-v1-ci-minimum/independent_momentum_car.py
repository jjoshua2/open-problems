from fractions import Fraction as F
from itertools import combinations
from random import Random
L=8;N=64;X=[(i,j)for i in range(L)for j in range(L)];idx={x:i for i,x in enumerate(X)}
# exact twice cosine coefficients (a+b sqrt2)
C=[(2,0),(0,1),(0,0),(0,-1),(-2,0),(0,-1),(0,0),(0,1)]
def plus(a,b):return tuple(x+y for x,y in zip(a,b))
def neg(a):return tuple(-x for x in a)
def lam(k,l):
 a,b=X[k];c,d=X[l];return plus(C[(a-c)%L],C[(b-d)%L])
def apply(w,i,create):
 bit=(w>>i)&1
 if bit==create:return None,0
 return w^(1<<i),(-1 if (w&((1<<i)-1)).bit_count()%2 else 1)
def sign(w,i,j,a,b):
 z=1
 for k,c in [(i,False),(j,False),(b,True),(a,True)]:
  w,t=apply(w,k,c)
  if not t:return None,0
  z*=t
 return w,z
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def momentum(k,l):
 a,b=X[k];c,d=X[l];return ((a+c)%L,(b+d)%L)
rng=Random(20261225)
for _ in range(200):
 occ=rng.sample(range(N),32);w=sum(1<<i for i in occ)
 i,j=sorted(rng.sample(occ,2));holes=sorted(set(range(N))-set(occ));a,b=sorted(rng.sample(holes,2))
 if momentum(i,j)!=momentum(a,b):continue
 # direct ordered pairs p,r and transfer q normal-ordered; coefficient 1/(2N) times λ
 res=(0,0);target=w^((1<<i)|(1<<j)|(1<<a)|(1<<b))
 for p,r in [(i,j),(j,i)]:
  for u,v in [(a,b),(b,a)]:
   ww,z=sign(w,p,r,u,v);assert ww==target
   res=add(res,tuple(z*x for x in lam(u,p)))
 _,z=sign(w,i,j,a,b);expect=tuple(2*z*x for x in plus(lam(a,i),neg(lam(b,i))))
 assert res==expect
# explicit test every momentum-conserving pair for one half-filled config
occ=rng.sample(range(N),32);w=sum(1<<i for i in occ);holes=sorted(set(range(N))-set(occ));count=0
for i,j in combinations(sorted(occ),2):
 for a,b in combinations(holes,2):
  if momentum(i,j)!=momentum(a,b):continue
  res=(0,0)
  for p,r in [(i,j),(j,i)]:
   for u,v in [(a,b),(b,a)]:
    ww,z=sign(w,p,r,u,v);res=add(res,tuple(z*x for x in lam(u,p)))
  _,z=sign(w,i,j,a,b);expect=tuple(2*z*x for x in plus(lam(a,i),neg(lam(b,i))))
  assert res==expect;count+=1
print("literal ordered CAR vs antisymmetrized momentum all",count,"half-filled two-particle transitions PASS")
# diagonal ordered identity direct all pair contractions
for occ in [sorted(occ),list(range(32))]:
 w=sum(1<<i for i in occ);d=(0,0);e=(0,0)
 for i,j in combinations(occ,2):
  d=add(d,plus(lam(i,i),neg(lam(i,j))))
  for p,r in [(i,j),(j,i)]:
   for u,v in [(i,j),(j,i)]:
    ww,z=sign(w,p,r,u,v);assert ww==w;e=add(e,tuple(z*x for x in lam(u,p)))
 assert tuple(2*x for x in d)==e
print("diagonal exchange contraction exact signs/normalization PASS")
