
from itertools import product
from fractions import Fraction as F
from collections import defaultdict
N=64
def clean(A):return {k:v for k,v in A.items()if v}
def add(*As):
 d=defaultdict(F)
 for A in As:
  for k,v in A.items():d[k]+=v
 return clean(d)
def mul(A,B):
 d=defaultdict(F)
 for (i,j),a in A.items():
  for (u,k),b in B.items():
   if j==u:d[i,k]+=a*b
 return clean(d)
def sm(A,t):return clean({k:t*v for k,v in A.items()})
def act(w,i,c):
 b=1<<i
 if bool(w&b)==c:return None
 return w^b,(-1)**((w&(b-1)).bit_count())
def hop(i,j):
 A={}
 for w in range(N):
  z=act(w,j,False)
  if z:
   t=act(z[0],i,True)
   if t:A[t[0],w]=t[1]*z[1]
 return A
# interleaved mode order intentionally noncontiguous channel supports
V=[add(sm(add(hop(0,2),hop(2,0)),3),sm(add(hop(0,4),hop(4,0)),4)),add(sm(add(hop(1,3),hop(3,1)),5),sm(add(hop(1,5),hop(5,1)),12))]
I={(i,i):F(1)for i in range(N)}
P=[sm(mul(v,v),F(1,h*h)) for v,h in zip(V,[5,13])]
for v,p,h in zip(V,P,[5,13]):
 assert mul(p,p)==p and mul(mul(v,v),v)==sm(v,h*h)
assert mul(V[0],V[1])==mul(V[1],V[0])
def nB(w):return ((w>>2&1)+(w>>4&1),(w>>3&1)+(w>>5&1))
def dephase(A):return {k:v for k,v in A.items()if nB(k[0])==nB(k[1])}
for v,p in zip(V,P):assert not dephase(v) and dephase(p)==p
E=[add(I,sm(p,a),sm(v,b))for v,p,a,b in zip(V,P,[F(3,2),F(7,3)],[F(5,7),F(2,9)])]
assert dephase(mul(*E))==mul(*[dephase(e)for e in E])
for A in [*V,*P,*E,dephase(mul(*E))]:assert all(i.bit_count()==j.bit_count()for i,j in A)
print('literal noncontiguous CAR, spectral polynomial, independent channel projection and fixed-total preservation PASS')
